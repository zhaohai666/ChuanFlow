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

        // 5.667 (P2): Crank-Nicolson theta-method transient. Opt-in via
        // `ddt CrankNicolson` + `transient { steps N; deltaT dt; }`. The spatial
        // operator L(T)=div(phi,T)-lap(D,T) is off-centred: an implicit weight
        // theta=1-offCentering on the new time level plus an explicit
        // offCentering on the old. offCentering=0.5 is pure Crank-Nicolson
        // (second order, A-stable); 0 is backward Euler. The implicit spatial
        // part rides the linearity of div in phi and laplacian in D (scale the
        // flux and diffusivity by theta); the explicit old-time part is an
        // independent fvc evaluation added to the RHS. Without this word the
        // single-step path below is byte-identical to before.
        if (schemes.ddt == "CrankNicolson")
        {
            if (!caseDict.has("transient"))
                cfFatal("scalarTransport: ddt CrankNicolson needs transient { steps;"
                        " deltaT; }");
            const Dictionary& tr = caseDict.getDict("transient");
            for (const auto& k : tr.keys())
                if (k != "steps" && k != "deltaT" && k != "offCentering")
                    cfFatal("scalarTransport: unknown transient key '" + k + "'");
            const int nSteps = static_cast<int>(tr.getScalar("steps"));
            const scalar dt = tr.getScalar("deltaT");
            const scalar oc = tr.getScalarOr("offCentering", 0.5);
            if (nSteps <= 0 || dt <= 0.0)
                cfFatal("scalarTransport: transient steps and deltaT must be positive");
            if (oc < 0.0 || oc > 0.5)
                cfFatal("scalarTransport: offCentering must lie in [0,0.5] (theta>=0.5"
                        " for A-stability; 0.5 is pure Crank-Nicolson, 0 is Euler)");
            const scalar theta = 1.0 - oc;
            log::info("scalarTransport: CrankNicolson theta ", theta, " (offCentering ",
                      oc, "), ", nSteps, " steps, dt ", dt);

            // Opt-in smooth initial mode for the order witness: a half-cosine
            // along one axis with zero-gradient ends, whose pure-diffusion decay
            // is analytic, T(x,t)=cos(pi xi/L) exp(-D (pi/L)^2 t).
            if (caseDict.has("initialMode"))
            {
                const Dictionary& im = caseDict.getDict("initialMode");
                const std::string type = im.getWord("type");
                if (type != "cosine")
                    cfFatal("scalarTransport: initialMode type must be 'cosine'");
                const std::string axis = im.getWordOr("axis", "x");
                const int ai = axis == "x" ? 0 : axis == "y" ? 1 : axis == "z" ? 2 : -1;
                if (ai < 0) cfFatal("scalarTransport: initialMode axis must be x|y|z");
                const scalar lo = mesh.minX()[ai];
                const scalar hi = mesh.maxX()[ai];
                const scalar L = hi - lo;
                const scalar amp = im.getScalarOr("amplitude", 1.0);
                const scalar pi = 3.14159265358979323846;
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const scalar xc = mesh.cellCentres()[static_cast<std::size_t>(c)][ai];
                    T.internalField()[static_cast<std::size_t>(c)] =
                        amp * std::cos(pi * (xc - lo) / L);
                }
                log::info("scalarTransport: cosine initial mode, axis ", axis,
                          ", L ", L, ", decay rate ", D * (pi / L) * (pi / L));
            }

            // explicit old-time diffusion lap(D,Told): compact transmissibility
            // (Sf.d)/|d|^2 times the neighbour jump, plus the corrected non-orth
            // part D*gradT_f.(Sf - coeff*d); zero flux at walls. Matches the
            // implicit fvm::laplacian face formula on the same mesh.
            auto explicitLap = [&](const Field<scalar>& Told)
            {
                Field<scalar> lap(Told.size(), 0.0);
                const Field<Vector> gradT = fvc::grad(mesh, Told,
                    makeFaceValueFn(mesh, viewOf(T), 0), schemes.grad);
                for (label f = 0; f < mesh.nInternalFaces(); ++f)
                {
                    const std::size_t u = static_cast<std::size_t>(f);
                    const label o = mesh.owner()[u], n = mesh.neighbour()[u];
                    const Vector d = mesh.deltaCoeffVec()[u];
                    const scalar d2 = mag2(d);
                    const scalar coeff = dot(mesh.faceSf()[u], d) / d2;
                    const Vector gradF = 0.5 * (gradT[static_cast<std::size_t>(o)]
                                              + gradT[static_cast<std::size_t>(n)]);
                    const Vector nonOrth = mesh.faceSf()[u] - coeff * d;
                    const scalar flux = D * (coeff * (Told[static_cast<std::size_t>(n)]
                                                    - Told[static_cast<std::size_t>(o)])
                                             + dot(gradF, nonOrth));
                    // volume-integrated, matching fvm::laplacian / fvc::div (no /V)
                    lap[static_cast<std::size_t>(o)] += flux;
                    lap[static_cast<std::size_t>(n)] -= flux;
                }
                return lap;
            };

            SolverReport repCn;
            for (int step = 0; step < nSteps; ++step)
            {
                const Field<scalar> Told = T.internalField();
                // explicit old-time spatial operator L(Told)=div(phi,Told)-lap(D,Told)
                volScalarField ToldF = T;          // copy BCs, replace internal level
                ToldF.internalField() = Told;
                const Field<scalar> divOld = fvc::div(ToldF, phi.values());
                const Field<scalar> lapOld = explicitLap(Told);
                fvMatrix eqn(mesh, viewOf(T), "TEqn");
                eqn.schemes() = schemes;
                fvm::ddt(eqn, Told, dt);
                Field<scalar> thetaPhi(phi.values().size());
                for (std::size_t f = 0; f < thetaPhi.size(); ++f)
                    thetaPhi[f] = theta * phi.values()[f];
                fvm::div(eqn, thetaPhi, schemes.div);
                fvm::laplacian(eqn, theta * D, schemes.laplacian, -1);
                if (wedge.active()) wedge.addScalarDiffusion(eqn, viewOf(T), theta * D);
                for (label c = 0; c < mesh.nCells(); ++c)
                {
                    const std::size_t u = static_cast<std::size_t>(c);
                    eqn.addRhs(c, 0, -oc * (divOld[u] - lapOld[u]));
                }
                repCn = eqn.solve(ctl);
                T.internalField() = eqn.solution()[0];
                if (!repCn.converged)
                    cfFatal("scalarTransport: CrankNicolson step " + std::to_string(step)
                            + " did not converge");
            }
            log::info("T solved: CrankNicolson ", nSteps, " steps (converged)");
            log::info("T min/max: ", T.min(), " / ", T.max());
            if (caseDict.has("reportMaxCell"))
            {
                const label c = caseDict.getInt("reportMaxCell");
                log::info("T[cell ", c, "] = ", T.internalField()[static_cast<std::size_t>(c)]);
            }
            if (caseDict.has("output"))
            {
                const Dictionary& od = caseDict.getDict("output");
                const std::string vtk = od.getWordOr("vtk", "");
                if (!vtk.empty())
                {
                    VtkWriter w(mesh);
                    w.addCellScalar("T", T.internalField());
                    w.write(vtk);
                }
            }
            return 0;
        }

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
