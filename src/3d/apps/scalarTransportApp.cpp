#include <cmath>
#include <cstdlib>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/CgnsWriter.h"
#include "cf/fvm/EnSightWriter.h"
#include "cf/fvm/FluentWriter.h"
#include "cf/fvm/Reconstruction.h"
#include "cf/fvm/VtkWriter.h"
#include "cf/fvm/WedgeSource.h"

using namespace cf;

namespace
{

void usage()
{
    std::cerr << "usage: chflow-scalar-transport <case.dict>\n";
    std::exit(2);
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2) usage();

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);

        // ---- mesh ----
        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        log::info("mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces, ",
                  mesh.nPatches(), " patches");

        // ---- velocity-driven flux ----
        const auto vlist = caseDict.getScalarList("velocity");
        const Vector U0{vlist[0], vlist[1], vlist[2]};
        surfaceScalarField phi(mesh, "phi", 0.0);
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
        {
            phi.values()[static_cast<std::size_t>(f)] =
                dot(U0, mesh.faceSf()[static_cast<std::size_t>(f)]);
        }
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            // find patch of this boundary face
            std::string ptype;
            for (const auto& pa : mesh.patches())
            {
                if (f >= pa.start && f < pa.start + pa.size) { ptype = pa.type; break; }
            }
            scalar val = 0.0;
            if (ptype != "wall" && ptype != "symmetry" && ptype != "empty")
            {
                val = dot(U0, mesh.faceSf()[u]);
            }
            phi.values()[u] = val;
        }

        // ---- scalar field ----
        volScalarField T(mesh, "T", caseDict.getScalarOr("initialValue", 0.0));
        if (caseDict.has("patches"))
        {
            const Dictionary& ps = caseDict.getDict("patches");
            for (const auto& name : ps.keys())
            {
                const Dictionary& pd = ps.getDict(name);
                const label patch = mesh.patchIdByName(name);
                T.setPatchValue(patch, pd.getWord("type"), pd.getScalarOr("value", 0.0));
            }
        }

        // ---- equation ----
        const Schemes schemes = loadSchemes(caseDict);
        const scalar D = caseDict.getScalar("diffusivity");

        const WedgeSource wedge = WedgeSource::fromDict(caseDict);
        if (wedge.active())
            log::info("scalarTransport: axisymmetric wedge source on, origin (",
                      wedge.origin().x, " ", wedge.origin().y, " ", wedge.origin().z,
                      ") axis (", wedge.axis().x, " ", wedge.axis().y, " ", wedge.axis().z, ")");

        fvMatrix::Controls ctl;
        ctl.tol = caseDict.getScalarOr("solverTol", 1e-8);
        ctl.maxIter = static_cast<int>(caseDict.getScalarOr("solverMaxIter", 5000));
        ctl.nonOrth = 2;

        // 5.427 (T30): a limited convection scheme is a DEFERRED correction -- the
        // anti-diffusive face value is explicit and must be re-evaluated against the
        // solution it is refining. A single linear assembly would build it from the
        // flat initial guess (zero correction = plain upwind), so a limited scheme
        // iterates the assembly until the field stops moving. The two-point schemes
        // (upwind/linear/blend) take exactly one assembly, so their result is bit
        // for bit the pre-5.427 single solve.
        const bool limitedDiv = reconstruction::isDeferredDivScheme(schemes.div);
        const int outerMax = limitedDiv
            ? static_cast<int>(caseDict.getScalarOr("correctionIters", 50.0)) : 1;

        SolverReport rep;
        for (int outer = 0; outer < outerMax; ++outer)
        {
            fvMatrix eqn(mesh, viewOf(T), "TEqn");
            eqn.schemes() = schemes;
            if (schemes.ddt == "Euler")
            {
                const scalar dt = caseDict.getScalar("deltaT");
                fvm::ddt(eqn, T.internalField(), dt);
            }
            fvm::div(eqn, phi.values(), schemes.div);
            fvm::laplacian(eqn, D, schemes.laplacian, -1);
            if (wedge.active())
                wedge.addScalarDiffusion(eqn, viewOf(T), D);

            const Field<scalar> tOld = T.internalField();
            rep = eqn.solve(ctl);
            T.internalField() = eqn.solution()[0];
            if (!limitedDiv) break;

            scalar dmax = 0;
            for (std::size_t c = 0; c < T.internalField().size(); ++c)
                dmax = std::max(dmax, std::abs(T.internalField()[c] - tOld[c]));
            if (dmax <= caseDict.getScalarOr("correctionTol", 1e-10))
            {
                log::info("limited correction: settled after ", outer + 1,
                          " assembly passes, dT ", dmax);
                break;
            }
            if (outer + 1 == outerMax)
                log::info("limited correction: NOT settled in ", outerMax,
                          " passes, dT ", dmax);
        }

        log::info("T solved: ", rep.iterations, " iters, residual ", rep.finalResidual,
                  (rep.converged ? " (converged)" : " (NOT converged)"));
        log::info("T min/max: ", T.min(), " / ", T.max());

        // ---- output ----
        if (caseDict.has("output"))
        {
            const Dictionary& od = caseDict.getDict("output");
            const std::string vtk = od.getWordOr("vtk", "");
            const std::string cgns = od.getWordOr("cgns", "");
            const std::string ensight = od.getWordOr("ensight", "");
            const std::string fluent = od.getWordOr("fluent", "");
            if (!vtk.empty())
            {
                VtkWriter w(mesh);
                w.addCellScalar("T", T.internalField());
                w.write(vtk);
            }
            if (!cgns.empty())
            {
                CgnsWriter w(mesh);
                w.addCellScalar("T", T.internalField());
                w.write(cgns);
            }
            if (!ensight.empty())
            {
                EnSightWriter w(mesh);
                w.addCellScalar("T", T.internalField());
                w.write(ensight);
            }
            if (!fluent.empty())
            {
                FluentWriter w(mesh);
                w.addCellScalar("T", T.internalField());
                w.write(fluent);
            }
        }

        if (caseDict.has("reportMaxCell"))
        {
            // sampling helper for regression tests: report T at cell index
            const label c = caseDict.getInt("reportMaxCell");
            log::info("T[cell ", c, "] = ", T.internalField()[static_cast<std::size_t>(c)]);
        }

        return rep.converged ? 0 : 1;
    }
    catch (const std::exception& e)
    {
        log::error("scalarTransport: ", e.what());
        return 1;
    }
}
