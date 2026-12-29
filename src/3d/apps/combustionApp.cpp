// chflow-3d-combustion: steady multispecies transport with one irreversible
// global step F + s O -> products, closed by the published Arrhenius rate
// (D8 increment 5). Temperature is a declared one-way field; chemistry does
// not feed energy back yet. Two regimes: with `fixedOxidiser` the fuel equation
// is linear and has a closed form the checker reconstructs; without it both
// species are solved by Picard sweeps.
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Combustion.h"
#include "cf/fvm/CombustionDetailed.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/MeshLoader.h"
#include "cf/fvm/NoxKernel.h"
#include "cf/fvm/SootKernel.h"
#include "cf/fvm/VtkWriter.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

void applyFluxBC(surfaceScalarField& phi, const polyMesh& mesh, const Vector& U0)
{
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
        phi.values()[static_cast<std::size_t>(f)] =
            dot(U0, mesh.faceSf()[static_cast<std::size_t>(f)]);
    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        std::string type;
        for (const auto& pa : mesh.patches())
            if (f >= pa.start && f < pa.start + pa.size) { type = pa.type; break; }
        phi.values()[u] = (type == "wall" || type == "symmetry" || type == "empty")
                              ? 0.0
                              : dot(U0, mesh.faceSf()[u]);
    }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-combustion <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const CombustionConfig cfg = readCombustionConfig(caseDict);
        if (!cfg.enabled) cfFatal("combustionApp: needs a combustion{} declaration");

        polyMesh mesh = MeshLoader::fromCase(caseDict, argv[1]);
        log::info("combustion mesh: ", mesh.nCells(), " cells, ", mesh.nFaces(), " faces");

        const auto vl = caseDict.getScalarList("velocity");
        const Vector U0{vl[0], vl[1], vl[2]};
        surfaceScalarField phi(mesh, "phi", 0.0);
        applyFluxBC(phi, mesh, U0);

        volScalarField Yf(mesh, "Yf", 0.0);
        volScalarField Yo(mesh, "Yo", 0.0);
        volScalarField T(mesh, "T", cfg.temperature);
        bool anyTempFixed = false;
        if (caseDict.has("patches"))
        {
            const Dictionary& ps = caseDict.getDict("patches");
            for (const auto& name : ps.keys())
            {
                const Dictionary& pd = ps.getDict(name);
                const label patch = mesh.patchIdByName(name);
                Yf.setPatchValue(patch, pd.has("fuelValue") ? "fixedValue" : "zeroGradient",
                                 pd.getScalarOr("fuelValue", 0.0));
                Yo.setPatchValue(patch, pd.has("oxValue") ? "fixedValue" : "zeroGradient",
                                 pd.getScalarOr("oxValue", 0.0));
                if (pd.has("temperatureValue"))
                {
                    const scalar Tv = pd.getScalar("temperatureValue");
                    if (!std::isfinite(Tv) || !(Tv > 0))
                        cfFatal("combustion: temperatureValue must be finite and positive");
                    T.setPatchValue(patch, "fixedValue", Tv);
                    anyTempFixed = true;
                }
                else
                    T.setPatchValue(patch, "zeroGradient", 0.0);
            }
        }
        if (cfg.thermal.enabled && !anyTempFixed)
            cfFatal("combustion: thermal needs at least one patch temperatureValue");

        const bool fixedOx = cfg.fixedOxidiser >= 0;
        log::info("combustion model: ", cfg.model, " k(T) ", num(cfg.rateConstant()),
                  " 1/s, D ", num(cfg.diffusivity), " s ", num(cfg.stoich), " T ",
                  num(cfg.temperature), " fixedOx ", fixedOx ? num(cfg.fixedOxidiser) : "no");

        const Schemes schemes = loadSchemes(caseDict);
        CombustionThermalResult thermalRes;
        CombustionResult res;
        if (cfg.model == "detailed")
        {
            const DetailedChemistryConfig dc = readDetailedChemistryConfig(caseDict);
            if (!dc.enabled)
                cfFatal("combustion: model detailed needs a detailedChemistry{} block");
            volScalarField Yr(mesh, "Yr", dc.Yr0);
            for (const auto& name : [&]() {
                     std::vector<std::string> v;
                     for (const auto& pa : mesh.patches()) v.push_back(pa.name);
                     return v;
                 }())
            {
                const label id = mesh.patchIdByName(name);
                const bool inlet = (Yf.patchBcType(id) == "fixedValue"
                                    && Yf.patchValue(id) > 0.0);
                Yr.setPatchValue(id, inlet ? "fixedValue" : "zeroGradient",
                                 inlet ? dc.Yr0 : 0.0);
            }
            res = solveCombustionDetailed3D(mesh, phi, Yf, Yr, cfg, dc, schemes);
            res.Yr = Yr.internalField();
            scalar yrMax = 0;
            for (scalar v : res.Yr) yrMax = std::max(yrMax, v);
            log::info("combustion detailed3D: A1 ", num(dc.A1), " E1 ", num(dc.E1),
                      " A2 ", num(dc.A2), " E2 ", num(dc.E2), " YrMax ", num(yrMax));
        }
        else if (cfg.thermal.enabled)
            res = solveCombustionThermal(mesh, phi, Yf, Yo, T, cfg, schemes, fixedOx,
                                         thermalRes);
        else
            res = solveCombustion(mesh, phi, Yf, Yo, cfg, schemes, fixedOx);
        if (cfg.model == "edc")
            log::info("combustion edc: gammaFine ", num(res.edcGammaFine));
        if (cfg.model == "flamelet" && !res.Z.empty())
        {
            scalar zmin = 1e30, zmax = -1e30, pmax = 0;
            for (std::size_t c = 0; c < res.Z.size(); ++c)
            {
                zmin = std::min(zmin, res.Z[c]);
                zmax = std::max(zmax, res.Z[c]);
                pmax = std::max(pmax, res.pdfAtSt[c]);
            }
            log::info("combustion flamelet: Zmin ", num(zmin), " Zmax ", num(zmax),
                      " pdfMax ", num(pmax), " zSt ", num(cfg.flameletZSt > 0 ? cfg.flameletZSt : cfg.stoich / (1.0 + cfg.stoich)));
        }
        if (cfg.thermal.enabled)
        {
            log::info("combustion thermal: rho ", num(cfg.thermal.rho), " cp ",
                      num(cfg.thermal.cp), " conductivity ",
                      num(cfg.thermal.conductivity), " heatRelease ",
                      num(cfg.thermal.heatRelease), " alpha ", num(thermalRes.alpha),
                      " Tmin ", num(thermalRes.Tmin), " Tmax ", num(thermalRes.Tmax),
                      " Tmean ", num(thermalRes.Tmean), " source ",
                      num(thermalRes.sourceTotal), " iters ", thermalRes.iterations,
                      " converged ", thermalRes.converged ? 1 : 0);
        }

        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            if (cfg.thermal.enabled)
                log::info("combustion cell ", c, ": Yf ", num(res.Yf[u]), " Yo ",
                          num(res.Yo[u]), " rate ", num(res.reactionRate[u]), " T ",
                          num(thermalRes.T[u]), " source ", num(thermalRes.source[u]));
            else if (cfg.model == "detailed")
                log::info("combustion cell ", c, ": Yf ", num(res.Yf[u]), " Yr ",
                          num(res.Yr[u]), " rate ", num(res.reactionRate[u]));
            else
                log::info("combustion cell ", c, ": Yf ", num(res.Yf[u]), " Yo ",
                          num(res.Yo[u]), " rate ", num(res.reactionRate[u]));
        }

        // Boundary fluxes from the face BC linearisation, mirroring the P1 app.
        scalar fuelIn = 0, fuelOut = 0, oxIn = 0, oxOut = 0;
        const auto& sf = mesh.faceSf();
        const auto& dc = mesh.deltaCoeffVec();
        const auto& vol = mesh.cellVolumes();
        scalar fuelSrc = 0, oxSrc = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            fuelSrc += vol[u] * res.reactionRate[u];
            oxSrc += cfg.stoich * vol[u] * res.reactionRate[u];
        }
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const label owner = mesh.owner()[u];
            const Vector& d = dc[u];
            const scalar d2 = dot(d, d);
            if (!(d2 > 0)) continue;
            const scalar oc = dot(sf[u], d) / d2;
            // advective + diffusive flux of fuel through this face
            scalar cf = 0, kf = 0, co = 0, ko = 0;
            Yf.linearise(f, cf, kf);
            Yo.linearise(f, co, ko);
            const scalar yfOwner = res.Yf[static_cast<std::size_t>(owner)];
            const scalar yoOwner = res.Yo[static_cast<std::size_t>(owner)];
            const scalar phiF = phi.values()[u];
            const scalar fFace = cf * yfOwner + kf;
            const scalar oFace = co * yoOwner + ko;
            const scalar fuelFlux = phiF * fFace
                                    - cfg.diffusivity * oc * (fFace - yfOwner);
            const scalar oxFlux = phiF * oFace
                                  - cfg.diffusivity * oc * (oFace - yoOwner);
            if (fuelFlux < 0) fuelIn += -fuelFlux; else fuelOut += fuelFlux;
            if (oxFlux < 0) oxIn += -oxFlux; else oxOut += oxFlux;
        }
        log::info("combustion flux: fuelIn ", num(fuelIn), " fuelOut ", num(fuelOut),
                  " oxIn ", num(oxIn), " oxOut ", num(oxOut));
        log::info("combustion sink: fuel ", num(fuelSrc), " ox ", num(oxSrc));
        // With a pinned oxidiser the oxygen is an infinite reservoir: it is not
        // a solved field and its flux is intentionally not in balance. Only the
        // fuel (the solved species) obeys in - out = consumed.
        log::info("combustion balance: fuel ", num(fuelIn - fuelOut - fuelSrc),
                  fixedOx ? " ox pinned (reservoir, no balance expected)"
                          : (" ox " + num(oxIn - oxOut - oxSrc)));
        log::info("combustion summary: cells ", mesh.nCells(), " fuelIters ",
                  res.fuelIters, " oxIters ", res.oxIters, " solved ",
                  res.solved ? 1 : 0);

        // Arrhenius temperature scan: the checker grades exp(-Ea/RT) against an
        // independent math.exp at these temperatures, not against the solver.
        for (scalar fac : {0.8, 1.0, 1.25})
        {
            const scalar T = cfg.temperature * fac;
            log::info("combustion arrhenius: T ", num(T), " k ",
                      num(arrheniusRate(cfg.preExp, cfg.activationE, cfg.gasConstant, T)));
        }

        // 5.662 (P1): field-level thermal-NO post-processing. Opt-in `nox{}`
        // integrates the quasi-steady extended Zeldovich kernel (the SAME
        // analytic formula as the chflow-3d-nox point app, NoxKernel.h) over
        // the SOLVED temperature field, cell by cell, with a declared radical
        // pool and residence time. The combustion app does not solve radical
        // transport, so O/OH/O2/N2 are declared inputs; the NO field is a
        // post-pass on the thermal T field, not a coupled species. Absent
        // `nox{}`, nothing here runs and every printed number is the old one.
        Field<scalar> noField;
        if (caseDict.has("nox"))
        {
            if (!cfg.thermal.enabled)
                cfFatal("combustion nox: the thermal-NO post-pass needs the solved"
                        " temperature field; declare thermal{} with a patch"
                        " temperatureValue (nox without thermal is refused)");
            const Dictionary& nd = caseDict.getDict("nox");
            for (const auto& key : nd.keys())
                if (key != "O" && key != "OH" && key != "O2" && key != "N2"
                    && key != "NO0" && key != "dt" && key != "steps")
                    cfFatal("combustion nox: unknown key '" + key + "'");
            auto need = [&](const char* k) {
                if (!nd.has(k)) cfFatal(std::string("combustion nox: needs ") + k);
                return nd.getScalar(k);
            };
            const double O = need("O"), OH = need("OH"), O2 = need("O2");
            const double N2 = need("N2"), dt = need("dt");
            const double NO0 = nd.getScalarOr("NO0", 0.0);
            const double stepsF = need("steps");
            if (O < 0 || OH < 0 || O2 < 0 || N2 < 0 || NO0 < 0 || !(dt > 0)
                || !std::isfinite(O + OH + O2 + N2 + NO0 + dt))
                cfFatal("combustion nox: dt must be > 0; O/OH/O2/N2/NO0 must be"
                        " finite and >= 0");
            if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF)
                || stepsF < 1 || stepsF > 1e8)
                cfFatal("combustion nox: steps must be a positive integer");
            const nox::ZeldovichRates probe = nox::rates(1.0, O, OH, O2, N2);
            if (!(probe.lambda > 0))
                cfFatal("combustion nox: degenerate radical pool"
                        " (k2*O2 + k3*OH must be > 0)");
            const double tEnd = dt * stepsF;
            noField.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
            scalar noMax = 0, noSum = 0, vSum = 0, tAtMax = 0;
            const auto& vol = mesh.cellVolumes();
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const double Tc = thermalRes.T[u];
                if (!(Tc > 0) || !std::isfinite(Tc))
                    cfFatal("combustion nox: cell temperature must be finite"
                            " and positive");
                const double no = nox::noFinal(Tc, O, OH, O2, N2, NO0, tEnd);
                noField[u] = std::max(0.0, no);
                if (noField[u] > noMax) { noMax = noField[u]; tAtMax = Tc; }
                noSum += vol[u] * noField[u];
                vSum += vol[u];
                log::info("combustion nox cell ", c, ": T ", num(Tc),
                          " NO ", num(noField[u]));
            }
            const double noMean = vSum > 0 ? noSum / vSum : 0.0;
            log::info("combustion nox: O ", num(O), " OH ", num(OH), " O2 ",
                      num(O2), " N2 ", num(N2), " NO0 ", num(NO0), " tEnd ",
                      num(tEnd), " NOMax ", num(noMax), " NOMean ", num(noMean),
                      " TAtMax ", num(tAtMax), " NOIntegral ", num(noSum));
        }

        // 5.700 (P1 soot): optional field-level soot post-pass. Same declared
        // acetylene two-equation kernel as chflow-3d-soot (SootKernel.h), run
        // cell by cell over the SOLVED temperature field. Absent `soot{}`,
        // every legacy output line is unchanged.
        Field<scalar> sootMassField, sootFvField, sootNumberField;
        if (caseDict.has("soot"))
        {
            if (!cfg.thermal.enabled)
                cfFatal("combustion soot: the soot post-pass needs the solved"
                        " temperature field; declare thermal{} (soot without"
                        " thermal is refused)");
            const Dictionary& sd = caseDict.getDict("soot");
            for (const auto& key : sd.keys())
                if (key != "p" && key != "XC2H2" && key != "XO2"
                    && key != "rhoSoot" && key != "dPrimary" && key != "A_nuc"
                    && key != "E_nuc" && key != "A_sg" && key != "E_sg"
                    && key != "A_ox" && key != "E_ox" && key != "initialMassConc"
                    && key != "initialNumber" && key != "dt" && key != "steps")
                    cfFatal("combustion soot: unknown key '" + key + "'");
            auto needS = [&](const char* k) {
                if (!sd.has(k)) cfFatal(std::string("combustion soot: needs ") + k);
                return sd.getScalar(k);
            };
            soot::SootKinetics sk;
            const double pS = needS("p"), XC2 = needS("XC2H2"), XO2 = needS("XO2");
            sk.rhoSoot = sd.getScalarOr("rhoSoot", sk.rhoSoot);
            sk.dPrimary = sd.getScalarOr("dPrimary", sk.dPrimary);
            sk.A_nuc = needS("A_nuc"); sk.E_nuc = needS("E_nuc");
            sk.A_sg = needS("A_sg");   sk.E_sg = needS("E_sg");
            sk.A_ox = needS("A_ox");   sk.E_ox = needS("E_ox");
            const double dtS = needS("dt"), stepsSF = needS("steps");
            soot::SootState s0;
            s0.massConc = sd.getScalarOr("initialMassConc", 0.0);
            s0.number = sd.getScalarOr("initialNumber", 0.0);
            if (!(pS > 0) || !(sk.rhoSoot > 0) || !(sk.dPrimary > 0)
                || !(dtS > 0) || XC2 < 0 || XO2 < 0 || sk.A_nuc < 0 || sk.A_sg < 0
                || sk.A_ox < 0 || s0.massConc < 0 || s0.number < 0
                || !std::isfinite(pS + XC2 + XO2 + sk.rhoSoot + sk.dPrimary
                                  + sk.A_nuc + sk.E_nuc + sk.A_sg + sk.E_sg
                                  + sk.A_ox + sk.E_ox + s0.massConc + s0.number
                                  + dtS))
                cfFatal("combustion soot: p/rhoSoot/dPrimary/dt must be > 0;"
                        " mole fractions, pre-exponentials and initial state"
                        " must be finite and >= 0");
            if (!std::isfinite(stepsSF) || stepsSF != std::floor(stepsSF)
                || stepsSF < 1 || stepsSF > 1e8)
                cfFatal("combustion soot: steps must be a positive integer");
            const auto& volS = mesh.cellVolumes();
            sootMassField.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
            sootFvField.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
            sootNumberField.assign(static_cast<std::size_t>(mesh.nCells()), 0.0);
            scalar massMax = 0, massSum = 0, fvMax = 0, nSum = 0, vSumS = 0;
            label cAtMax = 0;
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const double Tc = thermalRes.T[u];
                if (!(Tc > 0) || !std::isfinite(Tc))
                    cfFatal("combustion soot: cell temperature must be finite"
                            " and positive");
                const soot::SootState fin =
                    soot::integrate(Tc, pS, XC2, XO2, s0, sk, dtS,
                                    static_cast<int>(stepsSF));
                const soot::SootDiagnostics dg =
                    soot::diagnose(Tc, pS, XC2, XO2, fin.massConc, fin.number, sk);
                sootMassField[u] = fin.massConc;
                sootFvField[u] = dg.fv;
                sootNumberField[u] = fin.number;
                if (fin.massConc > massMax) { massMax = fin.massConc; cAtMax = c; }
                massSum += volS[u] * fin.massConc;
                fvMax = std::max(fvMax, dg.fv);
                nSum += volS[u] * fin.number;
                vSumS += volS[u];
                log::info("combustion soot cell ", c, ": T ", num(Tc),
                          " massConc ", num(fin.massConc), " number ",
                          num(fin.number), " volumeFraction ", num(dg.fv));
            }
            log::info("combustion soot: p ", num(pS), " XC2H2 ", num(XC2),
                      " XO2 ", num(XO2), " tEnd ", num(dtS * stepsSF),
                      " massMax ", num(massMax), " massMean ",
                      num(vSumS > 0 ? massSum / vSumS : 0.0), " fvMax ",
                      num(fvMax), " numberMean ",
                      num(vSumS > 0 ? nSum / vSumS : 0.0), " cellAtMax ",
                      cAtMax);
        }

        if (caseDict.has("output"))
        {
            const std::string vtk = caseDict.getDict("output").getWordOr("vtk", "");
            if (!vtk.empty())
            {
                VtkWriter w(mesh);
                w.addCellScalar("Yf", res.Yf);
                w.addCellScalar("Yo", res.Yo);
                if (!res.Yr.empty()) w.addCellScalar("Yr", res.Yr);
                if (!res.Z.empty()) w.addCellScalar("Z", res.Z);
                if (cfg.thermal.enabled)
                {
                    w.addCellScalar("T", thermalRes.T);
                    w.addCellScalar("thermalSource", thermalRes.source);
                }
                if (!noField.empty()) w.addCellScalar("NO", noField);
                if (!sootMassField.empty())
                {
                    w.addCellScalar("sootMass", sootMassField);
                    w.addCellScalar("sootVolumeFraction", sootFvField);
                    w.addCellScalar("sootNumber", sootNumberField);
                }
                w.write(vtk);
            }
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("combustionApp: ", e.what());
        return 1;
    }
}
