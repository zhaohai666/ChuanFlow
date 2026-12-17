// chflow-3d-fsi (5.501 S3): partitioned two-way fluid-structure coupling of a
// steady incompressible channel flow with an elastic clamped wall strip
// (Euler-Bernoulli beam). Each coupling iteration morphs the mesh with the
// current wall deflection, solves the flow, turns the wall pressure into a
// beam load and solves the beam; the loop stops when the deflection stops
// moving. See Fsi.h for the discrete beam/load/morph formulas.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/Fsi.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/SimpleSolver.h"
#include "cf/fvm/VtkWriter.h"

#include "caseInit.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-fsi <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("fsi"))
            cfFatal("fsiApp: needs an fsi{} declaration");
        const Dictionary& fd = caseDict.getDict("fsi");
        FsiControls fc;
        fc.wall = fd.getWordOr("wall", fc.wall);
        fc.intervals = static_cast<int>(fd.getScalarOr("intervals", fc.intervals));
        fc.rigidity = fd.getScalarOr("EI", fc.rigidity);
        fc.pRef = fd.getScalarOr("pRef", fc.pRef);
        fc.relax = fd.getScalarOr("relax", fc.relax);
        fc.tol = fd.getScalarOr("tol", fc.tol);
        fc.maxIterations = static_cast<int>(fd.getScalarOr("maxIterations", fc.maxIterations));
        if (fc.intervals < 3) cfFatal("fsi: intervals must be at least 3");
        if (!(fc.rigidity > 0) || !std::isfinite(fc.rigidity))
            cfFatal("fsi: EI must be finite and positive");
        if (!(fc.relax > 0) || fc.relax > 1)
            cfFatal("fsi: relax must be in (0, 1]");
        if (!(fc.tol > 0) || !std::isfinite(fc.tol))
            cfFatal("fsi: tol must be positive");
        if (fc.maxIterations < 1) cfFatal("fsi: maxIterations must be >= 1");

        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        const scalar nu = caseDict.getScalar("nu");
        if (!(nu > 0)) cfFatal("fsi: nu must be positive");

        volVectorField U(mesh, "U");
        volScalarField p(mesh, "p");
        surfaceScalarField phi(mesh, "phi", 0.0);
        if (caseDict.has("patches"))
        {
            const Dictionary& ps = caseDict.getDict("patches");
            for (const auto& name : ps.keys())
            {
                const Dictionary& pd = ps.getDict(name);
                const label patch = mesh.patchIdByName(name);
                if (pd.has("U"))
                {
                    const auto ul = pd.getScalarList("U");
                    U.setPatchValue(patch, pd.getWordOr("UType", "fixedValue"),
                                    Vector{ul[0], ul[1], ul[2]});
                }
                else
                {
                    U.setPatchValue(patch, pd.getWordOr("UType", "zeroGradient"),
                                    Vector::zero());
                }
                if (pd.has("p"))
                    p.setPatchValue(patch, pd.getWordOr("pType", "fixedValue"),
                                    pd.getScalar("p"));
                else
                    p.setPatchValue(patch, "zeroGradient", 0.0);
            }
        }
        phi.correctBoundaryFlux(U);
        app::seedInitialVelocity(caseDict, mesh, U, phi);

        const Schemes schemes = loadSchemes(caseDict);
        SimpleControls ctl;
        if (caseDict.has("simple"))
        {
            const Dictionary& sd = caseDict.getDict("simple");
            ctl.maxIterations = static_cast<int>(sd.getScalarOr("maxIterations", ctl.maxIterations));
            ctl.continuityTol = sd.getScalarOr("continuityTol", ctl.continuityTol);
            ctl.pcorrTol = sd.getScalarOr("pcorrTol", ctl.pcorrTol);
            ctl.momentumTol = sd.getScalarOr("momentumTol", ctl.momentumTol);
            ctl.relaxU = sd.getScalarOr("relaxU", ctl.relaxU);
            ctl.relaxP = sd.getScalarOr("relaxP", ctl.relaxP);
            ctl.pRelaxStart = sd.getScalarOr("pRelaxStart", ctl.pRelaxStart);
            ctl.nonOrthCorrectors =
                static_cast<int>(sd.getScalarOr("nonOrthCorrectors", ctl.nonOrthCorrectors));
        }

        const label wallPatch = mesh.patchIdByName(fc.wall);
        const scalar x0 = mesh.minX().x;
        const scalar yBottom = mesh.minX().y;
        const scalar yTop = mesh.maxX().y;
        const scalar length = mesh.maxX().x - x0;
        if (!(length > 0)) cfFatal("fsi: the mesh has no streamwise extent");
        const Field<Vector> basePoints = mesh.points();
        scalar initialVolume = 0;
        for (scalar v : mesh.cellVolumes()) initialVolume += v;

        log::info("FSI config: wall ", fc.wall, " intervals ", fc.intervals,
                  " nodes ", fc.intervals + 1, " EI ", num(fc.rigidity),
                  " pRef ", num(fc.pRef), " relax ", num(fc.relax),
                  " tol ", num(fc.tol), " maxIterations ", fc.maxIterations);

        std::vector<scalar> w(static_cast<std::size_t>(fc.intervals + 1), 0.0);
        std::vector<scalar> wSolve(static_cast<std::size_t>(fc.intervals + 1), 0.0);
        std::vector<scalar> q(static_cast<std::size_t>(fc.intervals + 1), 0.0);
        bool converged = false;
        int iterationsUsed = 0;
        int lastFlowIterations = 0;
        scalar lastDelta = 0;
        for (int iter = 1; iter <= fc.maxIterations; ++iter)
        {
            mesh.movePoints(wallMorphedPoints(basePoints, w, x0, length, yBottom, yTop));
            const SimpleResult flow =
                solveIncompressibleSimple(mesh, U, p, phi, nu, schemes, ctl);
            if (!flow.converged)
                cfFatal("fsi: flow did not converge at coupling iteration "
                        + std::to_string(iter));
            lastFlowIterations = flow.iterations;
            q = beamNodalLoad(mesh, p.internalField(), wallPatch, fc.intervals,
                              x0, length, fc.pRef);
            wSolve = solveClampedBeam(fc.intervals, length, fc.rigidity, q);
            scalar maxW = 0, delta = 0, maxQ = 0;
            for (int i = 0; i <= fc.intervals; ++i)
            {
                const std::size_t k = static_cast<std::size_t>(i);
                maxW = std::max(maxW, std::abs(wSolve[k]));
                maxQ = std::max(maxQ, std::abs(q[k]));
                delta = std::max(delta, std::abs(wSolve[k] - w[k]));
            }
            lastDelta = delta;
            iterationsUsed = iter;
            log::info("FSI iter ", iter, ": flowIterations ", flow.iterations,
                      " maxQ ", num(maxQ), " maxW ", num(maxW), " maxDelta ", num(delta));
            if (delta <= fc.tol)
            {
                converged = true;
                break;
            }
            for (int i = 0; i <= fc.intervals; ++i)
            {
                const std::size_t k = static_cast<std::size_t>(i);
                w[k] += fc.relax * (wSolve[k] - w[k]);
            }
        }
        if (!converged)
        {
            cfFatal("fsi: coupling did not reach tol " + std::to_string(fc.tol)
                    + " in " + std::to_string(fc.maxIterations) + " iterations");
        }

        // Final state: wSolve is the deflection the last flow solve produced;
        // the final mesh carries it (differences from the iterated mesh are
        // bounded by tol).
        mesh.movePoints(wallMorphedPoints(basePoints, wSolve, x0, length,
                                          yBottom, yTop));
        scalar finalVolume = 0;
        for (scalar v : mesh.cellVolumes()) finalVolume += v;
        scalar maxWall = 0;
        for (const scalar v : wSolve) maxWall = std::max(maxWall, std::abs(v));
        log::info("FSI converged: iterations ", iterationsUsed,
                  " flowIterations ", lastFlowIterations, " maxW ", num(maxWall),
                  " maxDelta ", num(lastDelta));
        log::info("FSI mesh: cells ", mesh.nCells(), " initialVolume ",
                  num(initialVolume), " finalVolume ", num(finalVolume),
                  " x0 ", num(x0), " length ", num(length),
                  " yBottom ", num(yBottom), " yTop ", num(yTop));

        const auto& wp = mesh.patches()[static_cast<std::size_t>(wallPatch)];
        for (label f = wp.start; f < wp.start + wp.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const Vector& xf = mesh.faceCentres()[u];
            const scalar area = mesh.faceAreas()[u];
            const scalar pf = p.internalField()[static_cast<std::size_t>(mesh.owner()[u])];
            log::info("FSI face ", f - wp.start, ": x ", num(xf.x), " y ", num(xf.y),
                      " area ", num(area), " p ", num(pf));
        }
        const scalar h = length / static_cast<scalar>(fc.intervals);
        for (int i = 0; i <= fc.intervals; ++i)
        {
            const std::size_t k = static_cast<std::size_t>(i);
            log::info("FSI beam ", i, ": x ", num(x0 + static_cast<scalar>(i) * h),
                      " w ", num(wSolve[k]), " q ", num(q[k]));
        }

        if (caseDict.has("output"))
        {
            const std::string vtk = caseDict.getDict("output").getWordOr("vtk", "");
            if (!vtk.empty())
            {
                VtkWriter writer(mesh);
                writer.addCellVector("U", U.internalField());
                writer.addCellScalar("p", p.internalField());
                writer.write(vtk);
            }
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("fsiApp: ", e.what());
        return 1;
    }
}
