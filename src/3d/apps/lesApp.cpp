// chflow-3d-les: large-eddy simulation with the algebraic Smagorinsky or WALE
// sub-grid viscosity, advanced by the transient incompressible PISO coupling.
//
// Opt-in case keys:
//   les { model smagorinsky | wale; Cs 0.17; Cw 0.325; }
//   profile { type linearShear | cosineShear | uniaxialStrain; rate ...; }
//           - an analytic starting field instead of the uniform `initial U`:
//             linearShear   U = (G y, 0, 0)
//             cosineShear   U = (A cos(pi y / H), 0, 0)
//             uniaxialStrain U = (a x, -a y/2, -a z/2)
//
// Reports, per `piso{ reportEvery }` steps and at the end:
//   time, nut min/max/mean, |S| max, filter width, and the volume-averaged
//   kinetic energy E = <0.5 |U|^2>, which is what the decay regressions read.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/SyntheticEddyInflow.h"
#include "cf/turbulence/LesModel.h"
#include "case3dTurb.h"

using namespace cf;

static int appRun(int argc, char** argv)
{
    if (argc < 2)
    {
        std::fprintf(stderr, "usage: chflow-3d-les <case.dict>\n");
        return 1;
    }
    const Dictionary caseDict = Dictionary::parseFile(argv[1]);

    polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
    const scalar nu = app3dturb::caseNu(caseDict);

    volVectorField U(mesh, "U");
    volScalarField p(mesh, "p");
    surfaceScalarField phi(mesh, "phi", 0.0);
    app3dturb::applyPatches(caseDict, mesh, U, p);

    // 5.664 (P1): opt-in synthetic-eddy inflow turbulence. Absent, the inlet
    // keeps the plug the patches declared and every step is byte-identical.
    std::unique_ptr<SyntheticEddyInflow> inflow;
    label inflowPatch = -1;
    if (caseDict.has("inflowTurbulence"))
    {
        const Dictionary& id = caseDict.getDict("inflowTurbulence");
        const std::string model = id.getWordOr("model", "syntheticEddy");
        if (model != "syntheticEddy")
            cfFatal("inflowTurbulence: model '" + model
                    + "' is unknown; it understands 'syntheticEddy'");
        for (const std::string& k : id.keys())
            if (k != "model" && k != "referenceVelocity" && k != "intensity"
                && k != "lengthScale" && k != "seed" && k != "eddyCount")
                cfFatal("inflowTurbulence: unknown key '" + k + "'");
        SyntheticEddyInflow::Config ic;
        ic.enabled = true;
        const std::vector<double> rv = id.getScalarList("referenceVelocity");
        if (rv.size() != 3)
            cfFatal("inflowTurbulence: referenceVelocity needs three components");
        ic.referenceVelocity = Vector{rv[0], rv[1], rv[2]};
        ic.intensity = id.getScalar("intensity");
        ic.lengthScale = id.getScalar("lengthScale");
        ic.seed = static_cast<int>(id.getScalarOr("seed", 1.0));
        ic.eddyCount = static_cast<int>(id.getScalarOr("eddyCount", 200.0));
        for (label pa = 0; pa < mesh.nPatches(); ++pa)
            if (mesh.patches()[static_cast<std::size_t>(pa)].type == "inlet")
            { inflowPatch = pa; break; }
        if (inflowPatch < 0)
            cfFatal("inflowTurbulence: needs a patch of type inlet");
        // The mean inlet becomes the reference velocity the fluctuation rides.
        U.setPatchValue(inflowPatch, "fixedValue", ic.referenceVelocity);
        inflow = std::make_unique<SyntheticEddyInflow>(mesh, inflowPatch, ic);
        log::info("les inflow: syntheticEddy intensity ", app3dturb::num(ic.intensity),
                  " lengthScale ", app3dturb::num(ic.lengthScale),
                  " eddies ", ic.eddyCount, " inletFaces ", inflow->faceCount());
    }

    Schemes schemes = loadSchemes(caseDict);
    // 5.401 (N1): the second-order time scheme lives in the PISO step, which
    // carries the two previous levels. This solver steps from one level only, so
    // a case that asks for `backward` here is refused instead of being run at
    // first order under a name it did not choose.
    // 5.412 (T12): unlocked. The loop below now carries the two previous
    // velocity levels, so `backward` is honoured in this solver instead of being
    // refused for want of a third level. The words that have always meant "take
    // the first-order step" (steady, unset) are still normalised to Euler, and
    // anything else is still refused rather than silently downgraded.
    if (schemes.ddt.empty() || schemes.ddt == "steady") schemes.ddt = "Euler";
    if (schemes.ddt != "Euler" && schemes.ddt != "backward")
    {
        log::error("les: schemes ddt '", schemes.ddt,
                   "' is not a transient scheme: this solver honours"
                     " Euler and backward (BDF2)");
        std::exit(2);
    }

    // analytic starting profile
    if (caseDict.has("profile"))
    {
        const Dictionary& pd = caseDict.getDict("profile");
        const std::string type = pd.getWord("type");
        const scalar rate = pd.getScalarOr("rate", 1.0);
        const scalar amp = pd.getScalarOr("amplitude", 1.0);
        const Vector lo = mesh.minX(), hi = mesh.maxX();
        const scalar H = hi.y - lo.y;
        for (std::size_t c = 0; c < U.internalField().size(); ++c)
        {
            const Vector& x = mesh.cellCentres()[c];
            if (type == "linearShear")
            {
                U.internalField()[c] = Vector{rate * (x.y - lo.y), 0, 0};
            }
            else if (type == "cosineShear")
            {
                U.internalField()[c] =
                    Vector{amp * std::cos(M_PI * (x.y - lo.y) / H), 0, 0};
            }
            else if (type == "uniaxialStrain")
            {
                U.internalField()[c] = Vector{rate * (x.x - lo.x),
                                              -0.5 * rate * (x.y - lo.y),
                                              -0.5 * rate * (x.z - lo.z)};
            }
            else
            {
                cfFatal("profile: unknown type '" + type + "'");
            }
        }
    }

    phi.correctBoundaryFlux(U);
    const LesModel::Config lesCfg = LesModel::Config::fromCase(caseDict);
    LesModel les(mesh, U, phi, nu, schemes, lesCfg);

    scalar endTime = 1.0;
    int reportEvery = 10;
    PisoControls ctl = app3dturb::pisoControls(caseDict, endTime, reportEvery);
    if (caseDict.has("piso"))
    {
        const Dictionary& sd = caseDict.getDict("piso");
        endTime = sd.getScalarOr("endTime", endTime);
    }

    log::info("les model ", les.name(), " cells ", mesh.nCells());

    scalar t = 0;
    int step = 0;
    auto report = [&](bool final)
    {
        const auto& nut = les.nut();
        const auto& s = les.strainRate();
        scalar nutMin = 1e300, nutMax = 0, nutSum = 0, sMax = 0;
        scalar energy = 0, volSum = 0;
        for (std::size_t c = 0; c < nut.size(); ++c)
        {
            nutMin = std::min(nutMin, nut[c]);
            nutMax = std::max(nutMax, nut[c]);
            nutSum += nut[c];
            sMax = std::max(sMax, s[c]);
            energy += 0.5 * mag2(U.internalField()[c]) * mesh.cellVolumes()[c];
            volSum += mesh.cellVolumes()[c];
        }
        std::printf("t %s nutMin %s nutMax %s nutMean %s strainMax %s E %s\n",
                    app3dturb::num(t).c_str(), app3dturb::num(nutMin).c_str(),
                    app3dturb::num(nutMax).c_str(),
                    app3dturb::num(nutSum / static_cast<scalar>(nut.size())).c_str(),
                    app3dturb::num(sMax).c_str(),
                    app3dturb::num(energy / volSum).c_str());
        if (final)
        {
            const auto& delta = les.filterWidth();
            std::printf("filterWidth %s\n", app3dturb::num(delta[0]).c_str());
        }
    };

    // evaluate the algebraic viscosity on the seeded field once, so a case
    // that runs zero steps still reports the nut the profile implies
    if (inflow)
    {
        inflow->apply(U, 0.0);
        phi.correctBoundaryFlux(U);
    }
    les.correctTurbulence(0.0);
    report(false);
    // 5.412 (T12): the third time level BDF2 needs. The first iteration carries
    // none, which is the Euler start-up every second-order scheme wants.
    Field<Vector> levelBeforeOld;
    scalar dtPrev = 0.0;
    int bdfSteps = 0;
    while (t < endTime - 1e-12 * std::max(1.0, endTime))
    {
        const scalar dt = std::min(ctl.dt, endTime - t);
        PisoControls stepCtl = ctl;
        stepCtl.dt = dt;
        // 5.664 (P1): refresh the synthetic-eddy inlet at this time level so the
        // resolved flow is fed turbulence, not a plug. Absent inflow, untouched.
        if (inflow)
        {
            inflow->apply(U, t);
            phi.correctBoundaryFlux(U);
        }
                const Field<Vector> levelOld = U.internalField();
        // 5.412 (T12): the level BEFORE levelOld is the third time level of the
        // step about to be taken, and dtPrev the step that separated them.
        if (!levelBeforeOld.empty() && dtPrev > 0.0
            && schemes.ddtFor("U") == "backward")
        {
            stepCtl.uTimeOldOld = &levelBeforeOld;
            stepCtl.dtPrev = dtPrev;
            ++bdfSteps;
        }
        solveTransientIncompressiblePiso(mesh, U, p, phi, nu, schemes, stepCtl, &les);
        levelBeforeOld = levelOld;
        dtPrev = dt;
        t += dt;
        ++step;
        if (step % reportEvery == 0) report(false);
    }
    report(true);

    // 5.664 (P1): report the inlet fluctuation the synthetic eddies wrote, so a
    // checker rebuilds the RMS / mean from the face values against the declared
    // intensity. The fluctuation is u_face - referenceVelocity.
    if (inflow)
    {
        const Dictionary& id = caseDict.getDict("inflowTurbulence");
        const std::vector<double> rv = id.getScalarList("referenceVelocity");
        const Vector ref{rv[0], rv[1], rv[2]};
        const polyMesh::Patch& pa =
            mesh.patches()[static_cast<std::size_t>(inflowPatch)];
        scalar ms = 0;
        Vector mean = Vector::zero();
        for (label j = 0; j < pa.size; ++j)
        {
            const label f = pa.start + j;
            const Vector uf = U.faceValue(f);
            const Vector fluc = uf - ref;
            mean = mean + fluc;
            ms += mag2(fluc);
            std::printf("les inflow face %d: u (%s %s %s)\n", static_cast<int>(j),
                        app3dturb::num(uf.x).c_str(), app3dturb::num(uf.y).c_str(),
                        app3dturb::num(uf.z).c_str());
        }
        const scalar n = static_cast<scalar>(pa.size);
        mean = mean * (1.0 / n);
        ms /= n;
        std::printf("les inflow stats: inletRms %s targetRms %s meanX %s meanY %s"
                    " meanZ %s faces %d\n",
                    app3dturb::num(std::sqrt(ms)).c_str(),
                    app3dturb::num(inflow->targetMagnitudeRms()).c_str(),
                    app3dturb::num(mean.x).c_str(), app3dturb::num(mean.y).c_str(),
                    app3dturb::num(mean.z).c_str(), static_cast<int>(pa.size));
    }


    if (schemes.ddt == "backward")
        log::info("time scheme backward: BDF2 momentum steps ", bdfSteps,
                      " of ", step, " (LES adds no transported field; the first step is Euler by construction)");
    if (caseDict.has("output"))
    {
        const Dictionary& od = caseDict.getDict("output");
        const std::string vtk = od.getWordOr("vtk", "");
        if (!vtk.empty())
        {
            VtkWriter w(mesh);
            w.addCellVector("U", U.internalField());
            w.addCellScalar("p", p.internalField());
            w.addCellScalar("nut", les.nut());
            w.addCellScalar("strainRate", les.strainRate());
            w.addCellScalar("filterWidth", les.filterWidth());
            w.write(vtk);
        }
    }
    return 0;
}

// Uncaught cfFatal dies silently on MSVC (fail-fast, nothing on the pipe the
// checkers read); catch and report, the adaptiveRefineApp convention.
int main(int argc, char** argv)
{
    try
    {
        return appRun(argc, argv);
    }
    catch (const std::exception& e)
    {
        log::error("cf::Error: ", e.what());
        return 1;
    }
}
