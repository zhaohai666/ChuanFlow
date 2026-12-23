// chflow-3d-melting: enthalpy-porosity melting/solidification (F12).
//
// The energy equation carries the latent heat as an apparent heat capacity
// (declared through energy{ phaseChange{ latentHeat; solidusT; liquidusT;
// mushyConstant; mushyEpsilon; } }), and the momentum equation gets the
// Darcy term of the porous-medium formulation,
//
//   f_Darcy = -A_mush (1 - f_l)^2 / (f_l^3 + eps) U,
//
// recomputed from the current liquid fraction every step: the solid offers
// infinite resistance, the mushy zone a resistance that diverges as f_l -> 0,
// and the melt flows freely.
//
// Reports per `piso{ reportEvery }` steps and at the end:
//   t, front position yF (f_l = 0.5 crossing along y), total enthalpy H,
//   cumulative boundary heat input Qin, max |U| in the melt and in the solid,
//   f_l min/max.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/EnergySolver.h"
#include "cf/fvm/MeshLoader.h"
#include "case3dTurb.h"

using namespace cf;

static int appRun(int argc, char** argv)
{
    if (argc < 2)
    {
        std::fprintf(stderr, "usage: chflow-3d-melting <case.dict>\n");
        return 1;
    }
    const Dictionary caseDict = Dictionary::parseFile(argv[1]);

    polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
    const scalar nu = app3dturb::caseNu(caseDict);

    volVectorField U(mesh, "U");
    volScalarField p(mesh, "p");
    surfaceScalarField phi(mesh, "phi", 0.0);
    app3dturb::applyPatches(caseDict, mesh, U, p);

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
        log::error("melting: schemes ddt '", schemes.ddt,
                   "' is not a transient scheme: this solver honours"
                     " Euler and backward (BDF2)");
        std::exit(2);
    }

    if (!caseDict.has("energy")) cfFatal("melting: case needs an energy{} block");
    const EnergyProps props = EnergyProps::fromCase(caseDict);
    if (!props.phase.enabled)
        cfFatal("melting: energy{} needs a phaseChange sub-block");

    // 5.588 (MELTSTRESS): opt-in constrained plane-stress thermal stress scaled
    // by the solid/mushy strength factor (1 - (1 - residualStrength) f_l).
    struct PhaseStressCfg
    {
        bool enabled = false;
        scalar E = 0, nu = 0.3, alpha = 0, referenceT = 0, residual = 0;
    } stressCfg;
    if (caseDict.has("phaseStress"))
    {
        const Dictionary& sd = caseDict.getDict("phaseStress");
        for (const std::string& key : sd.keys())
            if (key != "youngModulus" && key != "poissonRatio"
                && key != "thermalExpansion" && key != "referenceT"
                && key != "residualStrength")
                cfFatal("melting: phaseStress (youngModulus, poissonRatio,"
                        " thermalExpansion, referenceT, residualStrength)"
                        " declares unknown key '" + key + "'");
        auto need = [&](const char* key) -> scalar
        {
            if (!sd.has(key))
                cfFatal(std::string("melting: phaseStress needs ") + key);
            return sd.getScalar(key);
        };
        stressCfg.enabled = true;
        stressCfg.E = need("youngModulus");
        stressCfg.nu = need("poissonRatio");
        stressCfg.alpha = need("thermalExpansion");
        stressCfg.referenceT = need("referenceT");
        stressCfg.residual = sd.getScalarOr("residualStrength", 0.0);
        if (!std::isfinite(stressCfg.E) || !(stressCfg.E > 0))
            cfFatal("melting: phaseStress youngModulus must be finite and positive");
        if (!std::isfinite(stressCfg.nu) || !(stressCfg.nu > -1)
            || !(stressCfg.nu < 0.5))
            cfFatal("melting: phaseStress poissonRatio must be in (-1, 0.5)");
        if (!std::isfinite(stressCfg.alpha) || stressCfg.alpha < 0)
            cfFatal("melting: phaseStress thermalExpansion must be finite and nonnegative");
        if (!std::isfinite(stressCfg.referenceT))
            cfFatal("melting: phaseStress referenceT must be finite");
        if (!std::isfinite(stressCfg.residual) || stressCfg.residual < 0
            || stressCfg.residual > 1)
            cfFatal("melting: phaseStress residualStrength must be in [0, 1]");
    }

    phi.correctBoundaryFlux(U);

    EnergyModel energy(mesh, phi, schemes, props, nu);
    // Thermal BCs come from the same patches{} block as the flow ones; without
    // them every patch stays adiabatic and no heat can enter the slab.
    if (caseDict.has("patches"))
    {
        const Dictionary& ps = caseDict.getDict("patches");
        volScalarField& t = energy.temperature();
        for (const std::string& name : ps.keys())
        {
            const Dictionary& pd = ps.getDict(name);
            const label patch = mesh.patchIdByName(name);
            if (pd.has("T"))
            {
                t.setPatchValue(patch, pd.getWordOr("TType", "fixedValue"), pd.getScalar("T"));
            }
            else if (pd.has("heatFlux"))
            {
                t.setPatchValue(patch, "fixedGradient", pd.getScalar("heatFlux") / props.kappa);
            }
            else if (pd.has("TType"))
            {
                t.setPatchValue(patch, pd.getWord("TType"), pd.getScalarOr("TValue", 0.0));
            }
        }
    }
    energy.initialize();

    scalar endTime = 1.0;
    int reportEvery = 10;
    // 5.196: per-cell T / f_l readout, opt-in so old frames stay identical
    const bool reportCells = caseDict.has("reportCells")
                           && caseDict.getBool("reportCells");
    PisoControls ctl = app3dturb::pisoControls(caseDict, endTime, reportEvery);

    const std::size_t nC = static_cast<std::size_t>(mesh.nCells());
    Field<Vector> darcy(nC, Vector::zero());
    ctl.cellForce = &darcy;

    // cell order by y for the front tracker
    std::vector<std::size_t> order(nC);
    for (std::size_t c = 0; c < nC; ++c) order[c] = c;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b)
              { return mesh.cellCentres()[a].y < mesh.cellCentres()[b].y; });

    const scalar A = props.phase.mushyConstant;
    const scalar eps = props.phase.mushyEpsilon;

    scalar t = 0;
    scalar qCum = 0;
    scalar qPrev = 0;
    const scalar h0 = energy.totalEnthalpy();

    auto patchHeat = [&]()
    {
        scalar q = 0;
        for (label pt = 0; pt < mesh.nPatches(); ++pt) q += energy.patchHeatRate(pt);
        return q;
    };

    auto report = [&]()
    {
        const auto& fl = energy.liquidFraction();
        // front: f_l crosses 0.5 upward from the bottom of the column
        scalar yF = mesh.minX().y;
        for (std::size_t i = 1; i < nC; ++i)
        {
            const std::size_t a = order[i - 1], b = order[i];
            if (fl[a] < 0.5 && fl[b] >= 0.5)
            {
                const scalar ya = mesh.cellCentres()[a].y, yb = mesh.cellCentres()[b].y;
                yF = ya + 0.5 * (yb - ya); // fl is linear in the mushy band
                break;
            }
        }
        scalar uLiquid = 0, uSolid = 0, flMin = 1, flMax = 0;
        for (std::size_t c = 0; c < nC; ++c)
        {
            flMin = std::min(flMin, fl[c]);
            flMax = std::max(flMax, fl[c]);
            const scalar um = mag(U.internalField()[c]);
            if (fl[c] > 0.9) uLiquid = std::max(uLiquid, um);
            if (fl[c] < 0.1) uSolid = std::max(uSolid, um);
        }
        // 5.196: opt-in per-cell readout (`reportCells true`), off by default
        // so the pre-5.196 frames are byte-identical. It exists because the
        // latent-heat bookkeeping is a PER-CELL enthalpy statement, which the
        // global H line cannot witness.
        if (reportCells)
        {
            for (std::size_t c = 0; c < nC; ++c)
                std::printf("cell %zu T %s fl %s\n", c,
                            app3dturb::num(energy.temperature().internalField()[c]).c_str(),
                            app3dturb::num(fl[c]).c_str());
        }
        std::printf("t %s yF %s H %s Qin %s uLiquid %s uSolid %s flMin %s flMax %s\n",
                    app3dturb::num(t).c_str(), app3dturb::num(yF).c_str(),
                    app3dturb::num(energy.totalEnthalpy() - h0).c_str(),
                    app3dturb::num(qCum).c_str(), app3dturb::num(uLiquid).c_str(),
                    app3dturb::num(uSolid).c_str(), app3dturb::num(flMin).c_str(),
                    app3dturb::num(flMax).c_str());
        if (stressCfg.enabled)
        {
            scalar maxVm = 0, sumVm = 0, maxSxx = 0, minSxx = 0;
            const auto& Tc = energy.temperature().internalField();
            for (std::size_t c = 0; c < nC; ++c)
            {
                const scalar strength = std::max<scalar>(0.0,
                    std::min<scalar>(1.0, 1.0 - (1.0 - stressCfg.residual) * fl[c]));
                const scalar sxx = -stressCfg.E * stressCfg.alpha
                    * (Tc[c] - stressCfg.referenceT)
                    / (1.0 - stressCfg.nu) * strength;
                const scalar svm = std::abs(sxx);
                if (c == 0) { maxSxx = minSxx = sxx; }
                maxVm = std::max(maxVm, svm);
                sumVm += svm;
                maxSxx = std::max(maxSxx, sxx);
                minSxx = std::min(minSxx, sxx);
            }
            std::printf("phaseStress: maxVm %s meanVm %s maxSxx %s minSxx %s\n",
                        app3dturb::num(maxVm).c_str(),
                        app3dturb::num(sumVm / static_cast<scalar>(nC)).c_str(),
                        app3dturb::num(maxSxx).c_str(),
                        app3dturb::num(minSxx).c_str());
            if (reportCells)
            {
                for (std::size_t c = 0; c < nC; ++c)
                {
                    const scalar strength = std::max<scalar>(0.0,
                        std::min<scalar>(1.0, 1.0 - (1.0 - stressCfg.residual) * fl[c]));
                    const scalar sxx = -stressCfg.E * stressCfg.alpha
                        * (Tc[c] - stressCfg.referenceT)
                        / (1.0 - stressCfg.nu) * strength;
                    std::printf("stressCell %zu sxx %s syy %s szz %s svm %s\n",
                                c, app3dturb::num(sxx).c_str(),
                                app3dturb::num(0.0).c_str(),
                                app3dturb::num(sxx).c_str(),
                                app3dturb::num(std::abs(sxx)).c_str());
                }
            }
        }
    };

    qPrev = patchHeat();
    report();
    int step = 0;
    // 5.412 (T12): the third time level BDF2 needs for the momentum. The first
    // iteration carries none, which is the Euler start-up every second-order
    // scheme wants; the energy equation keeps its own history inside EnergyModel.
    Field<Vector> levelBeforeOld;
    scalar dtPrev = 0.0;
    int bdfSteps = 0;
    while (t < endTime - 1e-12 * std::max(1.0, endTime))
    {
        const scalar dt = std::min(ctl.dt, endTime - t);
        // Darcy momentum damping from the current liquid fraction. The term
        // is explicit in U, so the damping rate is capped at half the step
        // rate: the solid still loses half its velocity per step and reaches
        // rest in a handful of them, and the scheme cannot oscillate.
        const auto& fl = energy.liquidFraction();
        const scalar cap = 0.5 / dt;
        for (std::size_t c = 0; c < nC; ++c)
        {
            const scalar damp = std::min(A * (1.0 - fl[c]) * (1.0 - fl[c])
                                         / (fl[c] * fl[c] * fl[c] + eps), cap);
            darcy[c] = U.internalField()[c] * (-damp);
        }
        PisoControls stepCtl = ctl;
        stepCtl.dt = dt;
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
        solveTransientIncompressiblePiso(mesh, U, p, phi, nu, schemes, stepCtl,
                                         nullptr, &energy);
        levelBeforeOld = levelOld;
        dtPrev = dt;
        t += dt;
        ++step;

        const scalar qNow = patchHeat();
        qCum += 0.5 * dt * (qPrev + qNow);
        qPrev = qNow;
        if (step % reportEvery == 0) report();
    }
    report();


    if (schemes.ddt == "backward")
        log::info("time scheme backward: BDF2 momentum steps ", bdfSteps,
                  " of ", step, "; temperature quadratic ",
                  energy.thermalQuadraticSteps(), " of ", energy.thermalSteps(),
                  " (the first step is Euler by construction)");
    if (caseDict.has("output"))
    {
        const Dictionary& od = caseDict.getDict("output");
        const std::string vtk = od.getWordOr("vtk", "");
        if (!vtk.empty())
        {
            VtkWriter w(mesh);
            w.addCellVector("U", U.internalField());
            w.addCellScalar("p", p.internalField());
            w.addCellScalar("T", energy.temperature().internalField());
            w.addCellScalar("liquidFraction", energy.liquidFraction());
            if (stressCfg.enabled)
            {
                Field<scalar> sxx(nC, 0.0), szz(nC, 0.0), svm(nC, 0.0);
                const auto& Tc = energy.temperature().internalField();
                const auto& flv = energy.liquidFraction();
                for (std::size_t c = 0; c < nC; ++c)
                {
                    const scalar strength = std::max<scalar>(0.0,
                        std::min<scalar>(1.0, 1.0 - (1.0 - stressCfg.residual) * flv[c]));
                    const scalar s = -stressCfg.E * stressCfg.alpha
                        * (Tc[c] - stressCfg.referenceT)
                        / (1.0 - stressCfg.nu) * strength;
                    sxx[c] = s;
                    szz[c] = s;
                    svm[c] = std::abs(s);
                }
                w.addCellScalar("stressXX", sxx);
                w.addCellScalar("stressZZ", szz);
                w.addCellScalar("stressVM", svm);
            }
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
