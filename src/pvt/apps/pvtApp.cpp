#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Log.h"
#include "cf/pvt/ApiSrk.h"
#include "cf/pvt/Bwr.h"
#include "cf/pvt/Bwrs.h"
#include "cf/pvt/ComponentData.h"
#include "cf/pvt/Costald.h"
#include "cf/pvt/Cpa.h"
#include "cf/pvt/Enthalpy.h"
#include "cf/pvt/GasPvtCorr.h"
#include "cf/pvt/Gerg.h"
#include "cf/pvt/HydratePWHc.h"
#include "cf/pvt/Iapws95.h"
#include "cf/pvt/LeeKesler.h"
#include "cf/pvt/PsatCorrelations.h"
#include "cf/pvt/Psrk.h"
#include "cf/pvt/Lcvm.h"
#include "cf/pvt/PvtCase.h"
#include "cf/pvt/HydrateEquilibrium.h"
#include "cf/pvt/PvtTable.h"
#include "cf/pvt/Srk.h"
#include "cf/pvt/SurfaceTension.h"
#include "cf/pvt/ThermalConductivity.h"
#include "cf/pvt/Unifac.h"
#include "cf/pvt/Virial.h"
#include "cf/pvt/Viscosity.h"
#include "cf/pvt/VolumeShift.h"
#include "cf/pvt/blackOilGen1.h"
#include "cf/pvt/blackOilGen2.h"
#include "cf/pvt/blackOilGen3.h"
#include "cf/pvt/blackOilGen4.h"
#include "cf/pvt/activityModels.h"
#include "cf/pvt/Lle.h"
#include "cf/pvt/ThreePhase.h"
#include "cf/pvt/CorrosionDeWaard.h"
#include "cf/pvt/brine.h"
#include "cf/pvt/lbcViscosity.h"
#include "cf/pvt/lbcFit.h"
#include "cf/pvt/pvtiRegress.h"
#include "cf/pvt/whitsonC7plus.h"

using namespace cf;
using namespace cf::pvt;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}

// 5.238: the prAlpha echo needs round-trip precision -- the checker compares
// kappa/alpha/a/dadT against the published PR76/PR78 closed forms at 1e-14,
// which a 12-digit print cannot carry.
std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

void reportOne(const FlashCase& c, double p, const Dictionary* viscosityDict,
               const std::vector<double>* parachors)
{
    const FlashResult r = tpFlash(c.feed, c.temperature, p, c.controls);
    log::info("pvt flash T ", num(c.temperature), " p ", num(p),
              " beta ", num(r.vaporFraction), " single ", r.singlePhase ? 1 : 0,
              " iterations ", r.iterations,
              " converged ", r.converged ? 1 : 0, " residual ", num(r.residual));

    // §11: declarative per-component volume translation. The read-out molar
    // volume becomes v' = v - sum_i x_i c_i (phase composition x), so the
    // reported density is the translated one; the flash itself (beta, x, y,
    // K) and the fugacities are untouched, which is the published
    // VLE-invariance of Peneloux-type translations. With no component
    // declaring shiftC/zra the two rho lines are byte-identical to before.
    const auto& comps = c.feed.components();
    bool anyShift = false;
    for (const Component& comp : comps)
        if (comp.shiftC != 0.0) anyShift = true;
    auto translatedRho = [&](const std::vector<scalar>& x, scalar M, scalar rho,
                             scalar& cMix, scalar& vUnshifted)
    {
        cMix = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) cMix += x[i] * comps[i].shiftC;
        vUnshifted = M / rho;
        const scalar vShifted = vUnshifted - cMix;
        if (!(vShifted > 0.0))
            cfFatal("pvt: volume translation produced non-positive molar volume");
        return M / vShifted;
    };
    if (anyShift)
    {
        scalar cL = 0.0, vL = 0.0, cV = 0.0, vV = 0.0;
        const scalar rhoL = translatedRho(r.liquidComposition,
                                         r.liquidMolarMass,
                                         r.liquidMassDensity, cL, vL);
        const scalar rhoV = translatedRho(r.vapourComposition,
                                         r.vapourMolarMass,
                                         r.vapourMassDensity, cV, vV);
        log::info("pvt liquid rho ", num(rhoL), " M ", num(r.liquidMolarMass),
                  " cMix ", num17(cL), " vEos ", num17(vL));
        log::info("pvt vapour rho ", num(rhoV), " M ", num(r.vapourMolarMass),
                  " cMix ", num17(cV), " vEos ", num17(vV));
    }
    else
    {
        log::info("pvt liquid rho ", num(r.liquidMassDensity), " M ", num(r.liquidMolarMass));
        log::info("pvt vapour rho ", num(r.vapourMassDensity), " M ", num(r.vapourMolarMass));
    }
    for (std::size_t i = 0; i < c.feed.size(); ++i)
    {
        log::info("pvt x ", c.feed.components()[i].name, " ", num(r.liquidComposition[i]));
        log::info("pvt y ", c.feed.components()[i].name, " ", num(r.vapourComposition[i]));
    }
    if (!r.converged) log::warn("flash: ", r.message);

    // D7 (5.93): LBC residual viscosity of each flashed phase, gated on a
    // `viscosity` block so untouched cases keep their exact report. Vm comes
    // from the phase molar mass / density ( = PR molar volume). Vc comes from
    // the DECLARED `criticalVolumes` list (m3/mol, feed order) when present;
    // absent one the historical PR-Zc fallback is kept bit-for-bit. The
    // `model` word is now loud instead of a dead field.
    if (viscosityDict)
    {
        const Dictionary& vd = *viscosityDict;
        const std::string vm = vd.getWordOr("model", "lbc");
        if (vm != "lbc")
            cfFatal("pvt: unknown viscosity model '" + vm + "' (only lbc)");
        const std::vector<Component>& comps = c.feed.components();
        std::vector<double> MWs(comps.size()), Tcs(comps.size()), Pcs(comps.size());
        std::vector<double> Vcs;
        if (vd.has("criticalVolumes"))
        {
            Vcs = vd.getScalarList("criticalVolumes");
            if (Vcs.size() != comps.size())
                cfFatal("pvt: viscosity criticalVolumes must give one value"
                        " per component (" + std::to_string(Vcs.size()) + " given,"
                        " " + std::to_string(comps.size()) + " expected)");
            for (const double vc : Vcs)
                if (!(vc > 0.0))
                    cfFatal("pvt: viscosity criticalVolumes must be positive");
        }
        else
        {
            Vcs.resize(comps.size());
            for (std::size_t i = 0; i < comps.size(); ++i)
                Vcs[i] = 0.3074 * kGasConstant * comps[i].Tc / comps[i].Pc;
        }
        for (std::size_t i = 0; i < comps.size(); ++i)
        {
            MWs[i] = comps[i].molarMass * 1.0e3;
            Tcs[i] = comps[i].Tc;
            Pcs[i] = comps[i].Pc;
        }
        auto phaseMu = [&](const std::vector<scalar>& zs, scalar M, scalar rho)
        {
            if (!(rho > 0.0)) return 0.0;
            return lbcViscosity(c.temperature, M / rho, zs, MWs, Tcs, Pcs, Vcs);
        };
        log::info("pvt viscosity liquid ",
                  num(phaseMu(r.liquidComposition, r.liquidMolarMass,
                              r.liquidMassDensity)),
                  " vapour ",
                  num(phaseMu(r.vapourComposition, r.vapourMolarMass,
                              r.vapourMassDensity)));
    }

    // D7 (5.94): Weinaug-Katz parachor surface tension of the liquid-vapour
    // interface, gated on a `surfaceTension` block. Vml/Vmg come from the phase
    // molar mass / density (= PR molar volume); a single-phase flash has no
    // interface and reports 0.
    if (parachors)
    {
        scalar sigma = 0.0;
        if (!r.singlePhase && r.liquidMassDensity > 0.0 && r.vapourMassDensity > 0.0)
            sigma = weinaugKatzSurfaceTension(
                *parachors, r.liquidMolarMass / r.liquidMassDensity,
                r.vapourMolarMass / r.vapourMassDensity,
                r.liquidComposition, r.vapourComposition);
        log::info("pvt surfaceTension ", num(sigma));
    }
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-pvt <case.dict>\n";
        return 2;
    }

    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        const FlashCase c = loadFlashCase(caseDict);
        const Dictionary* viscosityDict = caseDict.has("viscosity")
            ? &caseDict.getDict("viscosity") : nullptr;

        const bool wantSigma = caseDict.has("surfaceTension");
        std::vector<double> parachors;
        if (wantSigma)
        {
            const Dictionary& st = caseDict.getDict("surfaceTension");
            const std::string model = st.getWordOr("model", "weinaugKatz");
            if (model != "weinaugKatz")
                cfFatal("pvt: unknown surfaceTension model '" + model + "'");
            const Dictionary::Node& pn = st.find("parachors");
            if (pn.kind == Dictionary::Kind::word
                && st.getWord("parachors") == "fromTable")
            {
                // Opt-in built-in Weinaug-Katz (1943) parachors. Explicit
                // declaration (the list branch below) is untouched and stays
                // byte-identical; a table lookup is only ever requested by the
                // `fromTable` token.
                parachors = parachorsFromTableSi(c.feed.components());
                log::info("pvt surfaceTension parachors fromTable (Weinaug-Katz 1943)");
            }
            else if (pn.kind == Dictionary::Kind::list)
            {
                parachors = st.getScalarList("parachors");
            }
            else
            {
                cfFatal("pvt: surfaceTension parachors must be a list or 'fromTable'");
            }
            if (parachors.size() != c.feed.size())
                cfFatal("pvt: surfaceTension parachors must give one value per component");
        }
        const std::vector<double>* paraPtr = wantSigma ? &parachors : nullptr;

        log::info("pvt: ", c.feed.size(), " components, feed ", c.feed.describe(),
                  " molarMass ", num(c.feed.molarMass()));

        // §11: provenance of the declarative volume translation: the EFFECTIVE
        // per-component c (m3/mol), i.e. the declared shiftC or the Peneloux
        // estimate derived from zra at parse time. Only echoed when at least
        // one component declares a shift, so untouched cases stay byte-identical.
        {
            bool anyShift = false;
            for (const Component& comp : c.feed.components())
                if (comp.shiftC != 0.0) anyShift = true;
            if (anyShift)
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                {
                    const Component& comp = c.feed.components()[i];
                    if (comp.shiftC == 0.0) continue;
                    if (comp.zra > 0.0)
                        log::info("pvt shiftC comp ", comp.name,
                                  " c ", num17(comp.shiftC),
                                  " peneloux zra ", num17(comp.zra));
                    else
                        log::info("pvt shiftC comp ", comp.name,
                                  " c ", num17(comp.shiftC), " declared");
                }
        }

        for (const double p : c.pressures) reportOne(c, p, viscosityDict, paraPtr);

        // 5.238: the alpha-function echo, gated on a `prAlpha{}` block. It
        // prints the ACTUAL per-component kappa/alpha/a the kernel built at
        // the declared temperature (mixtureParameters, not a re-evaluation),
        // plus the prDaDT the enthalpy departure consumes, so the checker can
        // pin the PR76 / PR1978 branch (threshold omega = 0.491) against the
        // published closed forms and confirm a and dadT share one kappa.
        // Absent the block, this app's report is byte-identical to before.
        if (caseDict.has("prAlpha"))
        {
            const Dictionary& pa = caseDict.getDict("prAlpha");
            const scalar tAlpha = pa.getScalar("temperature");
            if (!(tAlpha > 0.0))
                cfFatal("pvt: prAlpha temperature must be positive");
            const PengRobinsonParams prm =
                mixtureParameters(c.feed, tAlpha, c.pressures.front());
            const auto& comps = c.feed.components();
            for (std::size_t i = 0; i < comps.size(); ++i)
            {
                log::info("pvt prAlpha comp ", comps[i].name,
                          " T ", num17(tAlpha),
                          " omega ", num17(comps[i].acentric),
                          " kappa ", num17(prm.kappaI[i]),
                          " alpha ", num17(prm.alphaI[i]),
                          " a ", num17(prm.aI[i]),
                          " b ", num17(prm.bI[i]),
                          " dadT ", num17(prDaDT(comps[i], tAlpha)),
                          " mc ", comps[i].mcAlpha.size() == 3 ? 1 : 0,
                          " twu ", comps[i].twuAlpha.size() == 3 ? 1 : 0);
                if (comps[i].mcAlpha.size() == 3)
                    log::info("pvt prAlphaMc comp ", comps[i].name,
                              " c1 ", num17(comps[i].mcAlpha[0]),
                              " c2 ", num17(comps[i].mcAlpha[1]),
                              " c3 ", num17(comps[i].mcAlpha[2]));
                if (comps[i].twuAlpha.size() == 3)
                    log::info("pvt prAlphaTwu comp ", comps[i].name,
                              " L ", num17(comps[i].twuAlpha[0]),
                              " M ", num17(comps[i].twuAlpha[1]),
                              " K ", num17(comps[i].twuAlpha[2]));
            }
        }

        // §11: the SRK alpha echo, the twin of prAlpha for the Soave/Twu arm
        // the SRK family (and PSRK/LCVM through mixtureParametersSrk) prices.
        // Gated on `srkAlpha{}`; absent the block this report is untouched.
        if (caseDict.has("srkAlpha"))
        {
            const Dictionary& sa = caseDict.getDict("srkAlpha");
            const scalar tSrk = sa.getScalar("temperature");
            if (!(tSrk > 0.0))
                cfFatal("pvt: srkAlpha temperature must be positive");
            const SrkParams prm =
                mixtureParametersSrk(c.feed, tSrk, c.pressures.front());
            const auto& comps = c.feed.components();
            for (std::size_t i = 0; i < comps.size(); ++i)
            {
                const scalar w = comps[i].acentric;
                const scalar mSoave = 0.480 + 1.574 * w - 0.176 * w * w;
                log::info("pvt srkAlpha comp ", comps[i].name,
                          " T ", num17(tSrk),
                          " omega ", num17(w),
                          " m ", num17(mSoave),
                          " alpha ", num17(prm.alphaI[i]),
                          " a ", num17(prm.aI[i]),
                          " b ", num17(prm.bI[i]),
                          " dadT ", num17(prm.daIdT[i]),
                          " twu ", comps[i].twuAlpha.size() == 3 ? 1 : 0);
                if (comps[i].twuAlpha.size() == 3)
                    log::info("pvt srkAlphaTwu comp ", comps[i].name,
                              " L ", num17(comps[i].twuAlpha[0]),
                              " M ", num17(comps[i].twuAlpha[1]),
                              " K ", num17(comps[i].twuAlpha[2]));
            }
        }

        // 5.508: API SRK (API Technical Data Book Procedure 8D1.1; Graboski &
        // Daubert 1978/1979). Gated on `apiSrk {}`: echoes the per-component
        // S1/S2/alpha/a/b/dadT actually priced (generalized S1(omega), optional
        // declared `s1 { comp value; }` / `s2 { comp value; }` overrides, and
        // optional `hydrogen ( name ... );` for the 1979 special alpha), then
        // the root-selected state and ln phi at each declared pressure.
        if (caseDict.has("apiSrk"))
        {
            const Dictionary& ad = caseDict.getDict("apiSrk");
            for (const std::string& key : ad.keys())
                if (key != "temperature" && key != "pressures" && key != "s1"
                    && key != "s2" && key != "hydrogen")
                    cfFatal("pvt: apiSrk has an unknown entry '" + key + "'");
            const scalar Ta = ad.getScalar("temperature");
            if (!(Ta > 0.0)) cfFatal("pvt: apiSrk temperature must be positive");
            const std::vector<double> pa = ad.getScalarList("pressures");
            if (pa.empty()) cfFatal("pvt: apiSrk needs a pressures ( ... ) list");
            for (const double p : pa)
                if (!(p > 0.0) || !std::isfinite(p))
                    cfFatal("pvt: apiSrk pressures must be positive");

            const auto& comps = c.feed.components();
            const std::size_t n = comps.size();
            std::vector<ApiSrkComponent> ov(n);
            auto apiIndex = [&](const std::string& key) -> std::size_t
            {
                for (std::size_t i = 0; i < n; ++i)
                    if (comps[i].name == key) return i;
                cfFatal("pvt: apiSrk entry '" + key
                        + "' is not declared in the composition");
                return 0;
            };
            if (ad.has("s1"))
            {
                const Dictionary& d = ad.getDict("s1");
                for (const std::string& key : d.keys())
                {
                    const scalar v = d.getScalar(key);
                    if (!std::isfinite(v))
                        cfFatal("pvt: apiSrk s1 entry '" + key
                                + "' must be finite");
                    const std::size_t i = apiIndex(key);
                    ov[i].hasS1 = true;
                    ov[i].s1 = v;
                }
            }
            if (ad.has("s2"))
            {
                const Dictionary& d = ad.getDict("s2");
                for (const std::string& key : d.keys())
                {
                    const scalar v = d.getScalar(key);
                    if (!std::isfinite(v))
                        cfFatal("pvt: apiSrk s2 entry '" + key
                                + "' must be finite");
                    const std::size_t i = apiIndex(key);
                    ov[i].hasS2 = true;
                    ov[i].s2 = v;
                }
            }
            if (ad.has("hydrogen"))
            {
                for (const std::string& key : ad.getWordList("hydrogen"))
                    ov[apiIndex(key)].hydrogen = true;
            }

            const ApiSrkParams prm =
                mixtureParametersApiSrk(c.feed, Ta, pa.front(), ov);
            for (std::size_t i = 0; i < n; ++i)
                log::info("pvt apiSrk comp ", comps[i].name, " T ", num17(Ta),
                          " omega ", num17(comps[i].acentric),
                          " s1 ", num17(prm.s1I[i]),
                          " s2 ", num17(prm.s2I[i]),
                          " alpha ", num17(prm.alphaI[i]),
                          " a ", num17(prm.aI[i]),
                          " b ", num17(prm.bI[i]),
                          " dadT ", num17(prm.daIdT[i]),
                          " hydrogen ", ov[i].hydrogen ? 1 : 0);
            for (const double p : pa)
            {
                const EosState st = apiSrkState(c.feed, Ta, p, ov);
                log::info("pvt apiSrk mix T ", num17(Ta), " p ", num17(p),
                          " Z ", num17(st.Z), " v ", num17(st.molarVolume),
                          " rho ", num17(st.massDensity),
                          " aMix ", num17(prm.aMix),
                          " bMix ", num17(prm.bMix),
                          " twoRoots ", st.hadTwoRoots ? 1 : 0);
                for (std::size_t i = 0; i < n; ++i)
                    log::info("pvt apiSrk phi ", comps[i].name, " T ", num17(Ta),
                              " p ", num17(p), " lnPhi ", num17(st.lnPhi[i]));
            }
        }

        // Multiflash-anchor batch (batch-olga-pvt): the gas PVT package.
        // `gasPvt { }` echoes Sutton pseudo-criticals, the Wichert-Aziz
        // correction and the Lee-Gonzalez-Eakin viscosity at the declared
        // state, so the checker re-derives each published closed form.
        if (caseDict.has("gasPvt"))
        {
            const Dictionary& gd = caseDict.getDict("gasPvt");
            const scalar g = gd.getScalar("specificGravity");
            const scalar Tg = gd.getScalar("temperature");
            const scalar rhoG = gd.getScalar("gasDensity");
            const scalar yH2S = gd.getScalarOr("h2s", 0.0);
            const scalar yCO2 = gd.getScalarOr("co2", 0.0);
            if (!(Tg > 0.0) || !(rhoG > 0.0))
                cfFatal("pvt: gasPvt needs positive temperature and gasDensity");
            const PseudoCritical pc = suttonPseudoCritical(g);
            const PseudoCritical pca = wichertAzizCorrection(pc, yH2S, yCO2);
            const scalar MW = 28.964 * g;
            log::info("pvt gasPvt sutton Tpc ", num17(pc.Tpc),
                      " Ppc ", num17(pc.Ppc));
            log::info("pvt gasPvt wichertAziz Tpc ", num17(pca.Tpc),
                      " Ppc ", num17(pca.Ppc));
            log::info("pvt gasPvt lge MW ", num17(MW),
                      " T ", num17(Tg), " rho ", num17(rhoG),
                      " mu ", num17(lgeGasViscosity(Tg, rhoG, MW)));
        }

        // `costald { }` echoes the Hankinson-Thomson saturated volumes: a
        // pure arm and a mixture arm with the published corresponding-states
        // mixing rules (kij = 0).
        if (caseDict.has("costald"))
        {
            const Dictionary& cd = caseDict.getDict("costald");
            const scalar Tc_ = cd.getScalar("temperature");
            if (!(Tc_ > 0.0)) cfFatal("pvt: costald temperature must be positive");
            if (cd.has("pure"))
            {
                const Dictionary& pd = cd.getDict("pure");
                const CostaldResult r = costaldSaturatedVolume(
                    Tc_, pd.getScalar("Tc"), pd.getScalar("omega"),
                    pd.getScalar("Vstar"));
                log::info("pvt costald pure Vr0 ", num17(r.Vr0),
                          " Vr1 ", num17(r.Vr1), " Vs ", num17(r.Vs));
            }
            if (cd.has("mixture"))
            {
                const Dictionary& md = cd.getDict("mixture");
                const CostaldResult r = costaldMixture(
                    Tc_, md.getScalarList("fractions"), md.getScalarList("Tc"),
                    md.getScalarList("omega"), md.getScalarList("Vstar"));
                log::info("pvt costald mixture Vr0 ", num17(r.Vr0),
                          " Vr1 ", num17(r.Vr1), " Vs ", num17(r.Vs));
            }
        }

        // `psatCorr { }` echoes the pure-component vapour-pressure
        // correlations (Antoine mmHg/degC form, Wagner 2.5-5 form).
        if (caseDict.has("psatCorr"))
        {
            const Dictionary& sd = caseDict.getDict("psatCorr");
            const scalar Ts = sd.getScalar("temperature");
            if (!(Ts > 0.0)) cfFatal("pvt: psatCorr temperature must be positive");
            if (sd.has("antoine"))
            {
                const Dictionary& ad = sd.getDict("antoine");
                log::info("pvt psatCorr antoine P ", num17(antoinePsat(
                    Ts, ad.getScalar("A"), ad.getScalar("B"), ad.getScalar("C"))));
            }
            if (sd.has("wagner"))
            {
                const Dictionary& wd = sd.getDict("wagner");
                log::info("pvt psatCorr wagner P ", num17(wagnerPsat(
                    Ts, wd.getScalar("Tc"), wd.getScalar("Pc"),
                    wd.getScalar("a1"), wd.getScalar("a2"), wd.getScalar("a3"),
                    wd.getScalar("a4"), wd.getScalar("a5"), wd.getScalar("a6"))));
            }
        }

        if (c.computeBubblePoint)
        {
            const double pb = bubblePressure(c.feed, c.temperature);
            log::info("pvt bubble T ", num(c.temperature), " p ", num(pb));
            reportOne(c, pb, viscosityDict, paraPtr);
        }

        // 5.290: UNIFAC / modified-Dortmund activity coefficients. Gated on a
        // `unifac { }` block; the kernel holds no group table -- every R/Q,
        // every main-group interaction and every per-component group
        // assignment is declared in-case.
        if (caseDict.has("unifac"))
        {
            const Dictionary& ud = caseDict.getDict("unifac");
            const UnifacModel model = loadUnifacModel(ud, c.feed);
            const scalar Tu = ud.getScalar("temperature");
            if (!(Tu > 0.0)) cfFatal("pvt: unifac temperature must be positive");
            log::info("pvt unifac model ",
                      model.dortmund ? "dortmund"
                                     : (model.lyngby ? "lyngby" : "original"),
                      " T ", num17(Tu));
            if (!ud.has("points")) cfFatal("pvt: unifac needs a points { } block");
            const Dictionary& pd = ud.getDict("points");
            for (const std::string& pt : pd.keys())
            {
                const std::vector<double> x = pd.getScalarList(pt);
                if (x.size() != c.feed.size())
                    cfFatal("pvt: unifac point '" + pt
                            + "' needs one fraction per component");
                const UnifacResult r = unifacActivity(model, x, Tu);
                for (std::size_t i = 0; i < x.size(); ++i)
                    log::info("pvt unifac point ", pt, " comp ",
                              c.feed.components()[i].name,
                              " x ", num17(x[i]),
                              " lnGammaC ", num17(r.lnGammaC[i]),
                              " lnGammaR ", num17(r.lnGammaR[i]),
                              " lnGamma ", num17(r.lnGamma[i]),
                              " gamma ", num17(r.gamma[i]),
                              " r ", num17(r.r[i]), " q ", num17(r.q[i]));
                log::info("pvt unifac point ", pt, " gE_RT ", num17(r.gE_RT));
            }
        }

        // 5.291: Lee-Kesler corresponding-states Z. Gated on `leeKesler`; the
        // reduced BWR is solved per component (each component's own Tc/Pc/
        // omega) at the declared (T, p).
        if (caseDict.has("leeKesler"))
        {
            const Dictionary& ld = caseDict.getDict("leeKesler");
            const scalar Tlk = ld.getScalar("temperature");
            if (!(Tlk > 0.0)) cfFatal("pvt: leeKesler temperature must be positive");
            const std::vector<double> plk = ld.getScalarList("pressures");
            if (plk.empty()) cfFatal("pvt: leeKesler needs a pressures ( ... ) list");
            for (const double p : plk)
            {
                if (!(p > 0.0)) cfFatal("pvt: leeKesler pressures must be positive");
                for (const Component& comp : c.feed.components())
                {
                    if (!(comp.Tc > 0.0) || !(comp.Pc > 0.0))
                        cfFatal("pvt: leeKesler component '" + comp.name
                                + "' needs positive Tc and Pc");
                    const LeeKeslerResult r =
                        leeKeslerZ(Tlk / comp.Tc, p / comp.Pc, comp.acentric);
                    log::info("pvt leeKesler comp ", comp.name,
                              " T ", num17(Tlk), " p ", num17(p),
                              " Tr ", num17(Tlk / comp.Tc), " Pr ", num17(p / comp.Pc),
                              " Z0 ", num17(r.Z0), " Z1 ", num17(r.Z1),
                              " Z ", num17(r.Z), " Vr0 ", num17(r.Vr0),
                              " Vr1 ", num17(r.Vr1),
                              " residual0 ", num17(r.residual0),
                              " residual1 ", num17(r.residual1),
                              " iterations ", r.iterations,
                              " converged ", r.converged ? 1 : 0);
                }
            }
        }

        // 5.292: GERG-2008 subset (Helmholtz engine). Gated on `gerg`; pure
        // p(rho) closed-form arms plus the mixture density solve.
        if (caseDict.has("gerg"))
        {
            const Dictionary& gd = caseDict.getDict("gerg");
            const GergMixture g = loadGergMixture(gd, c.feed);
            for (const double T : gd.getScalarList("temperatures"))
            {
                if (!(T > 0.0)) cfFatal("pvt: gerg temperatures must be positive");
                for (const double rho : gd.getScalarList("densities"))
                {
                    if (!(rho > 0.0)) cfFatal("pvt: gerg densities must be positive");
                    for (std::size_t i = 0; i < g.fluids.size(); ++i)
                    {
                        const std::vector<double> xi(g.fluids.size(), 0.0);
                        std::vector<double> x1 = xi;
                        x1[i] = 1.0;
                        log::info("pvt gerg pure ", g.fluids[i].name,
                                  " T ", num17(T), " rho ", num17(rho),
                                  " p ", num17(gergPressure(g, x1, T, rho)));
                    }
                }
            }
            for (const double T : gd.getScalarList("temperatures"))
                for (const double p : gd.getScalarList("pressures"))
                {
                    double residual = 0;
                    int iterations = 0;
                    bool converged = false;
                    const scalar rho = gergDensity(g, c.feed.fractions(), T, p,
                                                  residual, iterations, converged);
                    log::info("pvt gerg mix T ", num17(T), " p ", num17(p),
                              " rho ", num17(rho), " iterations ", iterations,
                              " residual ", num17(residual),
                              " converged ", converged ? 1 : 0);
                }
        }

        // 5.293: CPA. Gated on `cpa`; a1/eta declared per component, SRK arm
        // from the published Soave alpha. a1 = 0 is the SRK twin.
        if (caseDict.has("cpa"))
        {
            const Dictionary& cd = caseDict.getDict("cpa");
            const scalar Tc = cd.getScalar("temperature");
            if (!(Tc > 0.0)) cfFatal("pvt: cpa temperature must be positive");
            const scalar Tref = cd.getScalarOr("Tref", 298.15);
            if (!(Tref > 0.0)) cfFatal("pvt: cpa Tref must be positive");
            const std::vector<double> a1 = cd.getScalarList("a1");
            const std::vector<double> eta = cd.getScalarList("eta");
            if (a1.size() != c.feed.size() || eta.size() != c.feed.size())
                cfFatal("pvt: cpa a1/eta need one value per component");
            for (const double p : cd.getScalarList("pressures"))
            {
                const CpaParams r = cpaState(c.feed, Tc, p, Tref, a1, eta);
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                    log::info("pvt cpa comp ", c.feed.components()[i].name,
                              " T ", num17(Tc), " p ", num17(p),
                              " aSRK ", num17(r.aSRK[i]), " bSRK ", num17(r.bSRK[i]),
                              " aAssoc ", num17(r.aAssoc[i]), " X ", num17(r.X[i]));
                log::info("pvt cpa T ", num17(Tc), " p ", num17(p),
                          " v ", num17(r.v), " aMix ", num17(r.aMix),
                          " bMix ", num17(r.bMix), " iterations ", r.iterations,
                          " residual ", num17(r.residual),
                          " converged ", r.converged ? 1 : 0);
            }
        }

        // 5.294: truncated virial. Gated on `virial`; Tsonopoulos B(T) closed
        // form per component, linear mixture blend, Z at the declared states.
        if (caseDict.has("virial"))
        {
            const Dictionary& vd = caseDict.getDict("virial");
            const scalar Tv = vd.getScalar("temperature");
            if (!(Tv > 0.0)) cfFatal("pvt: virial temperature must be positive");
            const std::vector<double> Cdecl =
                vd.has("C") ? vd.getScalarList("C") : std::vector<double>{};
            const double Cmix = Cdecl.empty() ? 0.0 : Cdecl.front();
            for (const double p : vd.getScalarList("pressures"))
            {
                if (!(p > 0.0)) cfFatal("pvt: virial pressures must be positive");
                const VirialState r = virialState(c.feed, Tv, p, Cmix);
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                    log::info("pvt virial comp ", c.feed.components()[i].name,
                              " T ", num17(Tv), " B0 ", num17(r.perComponent[i].B0),
                              " B1 ", num17(r.perComponent[i].B1),
                              " B ", num17(r.perComponent[i].B),
                              " Bp ", num17(r.perComponent[i].Bp));
                log::info("pvt virial T ", num17(Tv), " p ", num17(p),
                          " Bmix ", num17(r.Bmix), " Z ", num17(r.Z),
                          " v ", num17(r.v), " rho ", num17(r.rho));
            }
        }

        // 5.470: BWR (1940) eight-constant pure form. Gated on `bwr`; the
        // density Newton runs in the published unit system (p kPa, rho
        // kmol/m3) per component and echoes rho in mol/m3, residual in Pa.
        // An optional `coefficients { name (A0 B0 C0 a b c alpha gamma); }`
        // sub-block overrides or extends the built-in Cengel Table 3-4(b)
        // rows, in the same published units.
        if (caseDict.has("bwr"))
        {
            const Dictionary& bd = caseDict.getDict("bwr");
            const scalar Tb = bd.getScalar("temperature");
            if (!(Tb > 0.0)) cfFatal("pvt: bwr temperature must be positive");
            const std::vector<double> pb = bd.getScalarList("pressures");
            if (pb.empty()) cfFatal("pvt: bwr needs a pressures ( ... ) list");
            std::map<std::string, BwrCoeffs> bwrDeclared;
            if (bd.has("coefficients"))
            {
                const Dictionary& bcd = bd.getDict("coefficients");
                for (const std::string& key : bcd.keys())
                {
                    const Dictionary::Node& node = bcd.find(key);
                    if (node.kind != Dictionary::Kind::list
                        || node.numbers.size() != 8)
                        cfFatal("pvt: bwr coefficient entry '" + key
                                + "' must be a list of exactly 8 values"
                                  " (A0 B0 C0 a b c alpha gamma)");
                    for (const double v : node.numbers)
                        if (!std::isfinite(v))
                            cfFatal("pvt: bwr coefficient entry '" + key
                                    + "' values must be finite");
                    bool inFeed = false;
                    for (const Component& comp : c.feed.components())
                        if (comp.name == key) inFeed = true;
                    if (!inFeed)
                        cfFatal("pvt: bwr coefficient entry '" + key
                                + "' is not declared in the composition");
                    BwrCoeffs k;
                    k.A0 = node.numbers[0]; k.B0 = node.numbers[1];
                    k.C0 = node.numbers[2]; k.a = node.numbers[3];
                    k.b = node.numbers[4];  k.c = node.numbers[5];
                    k.alpha = node.numbers[6]; k.gamma = node.numbers[7];
                    k.declared = true;
                    bwrDeclared[key] = k;
                }
            }
            for (const double p : pb)
            {
                if (!(p > 0.0)) cfFatal("pvt: bwr pressures must be positive");
                for (const Component& comp : c.feed.components())
                {
                    bool found = false;
                    BwrCoeffs k;
                    const auto dit = bwrDeclared.find(comp.name);
                    if (dit != bwrDeclared.end())
                    {
                        k = dit->second;
                        found = true;
                    }
                    else
                    {
                        k = bwrCoefficients(comp, found);
                    }
                    if (!found)
                        cfFatal("pvt: bwr has no published coefficient row for"
                                " component '" + comp.name
                                + "' (declare it in bwr coefficients { })");
                    const BwrState s = bwrDensitySolve(k, Tb, p / 1000.0);
                    log::info("pvt bwr comp ", comp.name, " T ", num17(Tb),
                              " p ", num17(p),
                              " rho ", num17(s.rho * 1000.0), " Z ",
                              num17(s.Z), " residual ",
                              num17(s.residual * 1000.0), " iterations ",
                              s.iterations, " converged ",
                              s.converged ? 1 : 0);
                }
            }
        }

        // 5.506: BWRS (Starling 1973) eleven-constant EOS with the Starling
        // mixing rules. Gated on `bwrs`; optional `coefficients { name
        // (B0 A0 C0 D0 E0 b a c d alpha gamma); }` rows in the kernel SI
        // unit system and optional `kij { ni { nj value; } }` symmetric
        // binary-interaction pairs. Echoes pure rows, mixture coefficients,
        // per-component and mixture density states (rho mol/m3, residual Pa).
        if (caseDict.has("bwrs"))
        {
            const Dictionary& bd = caseDict.getDict("bwrs");
            for (const std::string& key : bd.keys())
                if (key != "temperature" && key != "pressures"
                    && key != "coefficients" && key != "kij")
                    cfFatal("pvt: bwrs has an unknown entry '" + key
                            + "' (allowed: temperature, pressures,"
                              " coefficients, kij)");
            const scalar Tb = bd.getScalar("temperature");
            if (!(Tb > 0.0)) cfFatal("pvt: bwrs temperature must be positive");
            const std::vector<double> pb = bd.getScalarList("pressures");
            if (pb.empty()) cfFatal("pvt: bwrs needs a pressures ( ... ) list");
            for (const double p : pb)
                if (!(p > 0.0)) cfFatal("pvt: bwrs pressures must be positive");
            const std::size_t nc = c.feed.size();
            std::map<std::string, BwrsCoeffs> bwrsDeclared;
            if (bd.has("coefficients"))
            {
                const Dictionary& bcd = bd.getDict("coefficients");
                for (const std::string& key : bcd.keys())
                {
                    const Dictionary::Node& node = bcd.find(key);
                    if (node.kind != Dictionary::Kind::list
                        || node.numbers.size() != 11)
                        cfFatal("pvt: bwrs coefficient entry '" + key
                                + "' must be a list of exactly 11 values"
                                  " (B0 A0 C0 D0 E0 b a c d alpha gamma)");
                    for (const double v : node.numbers)
                        if (!std::isfinite(v))
                            cfFatal("pvt: bwrs coefficient entry '" + key
                                    + "' values must be finite");
                    bool inFeed = false;
                    for (const Component& comp : c.feed.components())
                        if (comp.name == key) inFeed = true;
                    if (!inFeed)
                        cfFatal("pvt: bwrs coefficient entry '" + key
                                + "' is not declared in the composition");
                    BwrsCoeffs k;
                    k.B0 = node.numbers[0]; k.A0 = node.numbers[1];
                    k.C0 = node.numbers[2]; k.D0 = node.numbers[3];
                    k.E0 = node.numbers[4]; k.b = node.numbers[5];
                    k.a = node.numbers[6]; k.c = node.numbers[7];
                    k.d = node.numbers[8]; k.alpha = node.numbers[9];
                    k.gamma = node.numbers[10];
                    k.declared = true;
                    bwrsDeclared[key] = k;
                }
            }
            std::vector<std::vector<scalar>> kij(
                nc, std::vector<scalar>(nc, 0.0));
            std::vector<std::vector<bool>> kijSet(
                nc, std::vector<bool>(nc, false));
            if (bd.has("kij"))
            {
                const Dictionary& kd = bd.getDict("kij");
                for (const std::string& ni : kd.keys())
                {
                    const std::size_t i = c.feed.index(ni);
                    const Dictionary::Node& nodeI = kd.find(ni);
                    if (nodeI.kind != Dictionary::Kind::block)
                        cfFatal("pvt: bwrs kij entry '" + ni
                                + "' must be a block of { component value; }"
                                  " pairs");
                    const Dictionary& row = *nodeI.block;
                    for (const std::string& nj : row.keys())
                    {
                        const std::size_t j = c.feed.index(nj);
                        if (i == j)
                            cfFatal("pvt: bwrs kij self-pair '" + ni + "'/'"
                                    + nj + "' is not allowed");
                        const Dictionary::Node& nodeJ = row.find(nj);
                        if (nodeJ.kind != Dictionary::Kind::scalar)
                            cfFatal("pvt: bwrs kij pair '" + ni + "'/'" + nj
                                    + "' must be a scalar");
                        const scalar v = nodeJ.scalar;
                        if (!std::isfinite(v))
                            cfFatal("pvt: bwrs kij pair '" + ni + "'/'" + nj
                                    + "' must be finite");
                        if (!(v > -1.0 && v < 1.0))
                            cfFatal("pvt: bwrs kij pair '" + ni + "'/'" + nj
                                    + "' must lie strictly between -1 and 1");
                        if (kijSet[i][j] && kij[i][j] != v)
                            cfFatal("pvt: bwrs kij pair '" + ni + "'/'" + nj
                                    + "' is declared twice with different"
                                      " values");
                        kij[i][j] = v;
                        kij[j][i] = v;
                        kijSet[i][j] = true;
                        kijSet[j][i] = true;
                    }
                }
            }
            std::vector<BwrsCoeffs> pure;
            pure.reserve(nc);
            for (const Component& comp : c.feed.components())
            {
                bool found = false;
                BwrsCoeffs k;
                const auto dit = bwrsDeclared.find(comp.name);
                if (dit != bwrsDeclared.end())
                {
                    k = dit->second;
                    found = true;
                }
                else
                {
                    k = bwrsCoefficients(comp, found);
                }
                if (!found)
                    cfFatal("pvt: bwrs has no Starling coefficient row for"
                            " component '" + comp.name
                            + "' (declare it in bwrs coefficients { })");
                pure.push_back(k);
            }
            const BwrsCoeffs mixk = bwrsMix(pure, c.feed.fractions(), kij);
            for (std::size_t i = 0; i < nc; ++i)
            {
                const BwrsCoeffs& k = pure[i];
                log::info("pvt bwrs pure ", c.feed.components()[i].name,
                          " B0 ", num17(k.B0), " A0 ", num17(k.A0),
                          " C0 ", num17(k.C0), " D0 ", num17(k.D0),
                          " E0 ", num17(k.E0), " b ", num17(k.b),
                          " a ", num17(k.a), " c ", num17(k.c),
                          " d ", num17(k.d), " alpha ", num17(k.alpha),
                          " gamma ", num17(k.gamma));
            }
            log::info("pvt bwrs coef B0 ", num17(mixk.B0), " A0 ",
                      num17(mixk.A0), " C0 ", num17(mixk.C0), " D0 ",
                      num17(mixk.D0), " E0 ", num17(mixk.E0), " b ",
                      num17(mixk.b), " a ", num17(mixk.a), " c ",
                      num17(mixk.c), " d ", num17(mixk.d), " alpha ",
                      num17(mixk.alpha), " gamma ", num17(mixk.gamma));
            for (const double p : pb)
            {
                for (std::size_t i = 0; i < nc; ++i)
                {
                    const BwrsState s = bwrsDensitySolve(pure[i], Tb, p / 1000.0);
                    log::info("pvt bwrs comp ", c.feed.components()[i].name,
                              " T ", num17(Tb), " p ", num17(p),
                              " rho ", num17(s.rho * 1000.0), " Z ",
                              num17(s.Z), " residual ",
                              num17(s.residual * 1000.0), " iterations ",
                              s.iterations, " converged ",
                              s.converged ? 1 : 0);
                }
                const BwrsState sm = bwrsDensitySolve(mixk, Tb, p / 1000.0);
                log::info("pvt bwrs mix T ", num17(Tb), " p ", num17(p),
                          " rho ", num17(sm.rho * 1000.0), " Z ", num17(sm.Z),
                          " residual ", num17(sm.residual * 1000.0),
                          " iterations ", sm.iterations, " converged ",
                          sm.converged ? 1 : 0);
            }
        }

        // 5.295: PSRK (SRK + UNIFAC g^E via Michelsen's simplified HV).
        // Gated on `psrk`; the unifac sub-block declares the g^E arm.
        if (caseDict.has("psrk"))
        {
            const Dictionary& pd = caseDict.getDict("psrk");
            if (!pd.has("unifac"))
                cfFatal("pvt: psrk needs a unifac { } sub-block (the gE arm)");
            const UnifacModel model = loadUnifacModel(pd.getDict("unifac"), c.feed);
            const scalar Tps = pd.getScalar("temperature");
            if (!(Tps > 0.0)) cfFatal("pvt: psrk temperature must be positive");
            const PsrkParams r = psrkParameters(c.feed, model, Tps,
                                                c.pressures.front());
            log::info("pvt psrk T ", num17(Tps), " p ", num17(c.pressures.front()),
                      " aVdw ", num17(r.aVdw), " aMix ", num17(r.aMix),
                      " bMix ", num17(r.bMix), " gE_RT ", num17(r.gE_RT),
                      " lambda ", num17(r.lambda));
        }

        // 5.296: LCVM (linear combination of the HV and MHV1 arms).
        if (caseDict.has("lcvm"))
        {
            const Dictionary& ld = caseDict.getDict("lcvm");
            if (!ld.has("unifac"))
                cfFatal("pvt: lcvm needs a unifac { } sub-block (the gE arm)");
            const UnifacModel model = loadUnifacModel(ld.getDict("unifac"), c.feed);
            const scalar Tlc = ld.getScalar("temperature");
            if (!(Tlc > 0.0)) cfFatal("pvt: lcvm temperature must be positive");
            const scalar Cw = ld.getScalar("weight");
            const LcvmParams r = lcvmParameters(c.feed, model, Tlc,
                                                c.pressures.front(), Cw);
            log::info("pvt lcvm T ", num17(Tlc), " p ", num17(c.pressures.front()),
                      " weight ", num17(r.weight), " aVdw ", num17(r.aVdw),
                      " aMHV1 ", num17(r.aMHV1), " aHV ", num17(r.aHV),
                      " aMix ", num17(r.aMix), " bMix ", num17(r.bMix),
                      " gE_RT ", num17(r.gE_RT), " lambda ", num17(r.lambda));
        }

        // 5.297a: Peneloux volume translation on the PR state. Gated on
        // `volumeShift`; the VLE-invariance witness is the liquid/vapour
        // lnPhi difference being bit-identical before and after the shift.
        if (caseDict.has("volumeShift"))
        {
            const Dictionary& sd = caseDict.getDict("volumeShift");
            const scalar Tvs = sd.getScalar("temperature");
            if (!(Tvs > 0.0)) cfFatal("pvt: volumeShift temperature must be positive");
            // Optional `method zudkevitchJoffe; eos pr|srk;`: the c list is
            // derived from each component's declared criticalCompressibility
            // (batch-5). Absent the method word the explicit `c` list is the
            // historical path, byte-identical; the two are mutually exclusive.
            std::vector<double> cc;
            const std::string vsMethod = sd.getWordOr("method", "");
            if (vsMethod == "zudkevitchJoffe")
            {
                if (sd.has("c"))
                    cfFatal("pvt: volumeShift method zudkevitchJoffe derives"
                            " c; do not declare c as well");
                const std::string vsEos = sd.getWordOr("eos", "pr");
                scalar omegaC = 0.3074; // PR (1976) critical compressibility
                if (vsEos == "srk")
                    omegaC = 1.0 / 3.0; // Soave (1972)
                else if (vsEos != "pr")
                    cfFatal("pvt: volumeShift eos must be pr or srk");
                cc = zudkevitchJoffeC(c.feed, omegaC);
                log::info("pvt volumeShift method zudkevitchJoffe eos ", vsEos,
                          " omegaC ", num17(omegaC));
            }
            else if (vsMethod == "linearT")
            {
                // 5.471: c_i(T) = c0_i + c1_i (T - tRef), the published linear
                // temperature arm (Ungerer & Batut 1997, eqs. (6)-(7)); the
                // coefficients are DECLARED, nothing is embedded.
                if (sd.has("c"))
                    cfFatal("pvt: volumeShift method linearT derives"
                            " c; do not declare c as well");
                const double tRef = sd.getScalar("tRef");
                if (!(tRef > 0.0))
                    cfFatal("pvt: volumeShift tRef must be positive");
                const std::vector<double> c0 = sd.getScalarList("c0");
                const std::vector<double> c1 = sd.getScalarList("c1");
                cc = linearShiftC(Tvs, tRef, c0, c1);
                log::info("pvt volumeShift method linearT tRef ", num17(tRef),
                          " T ", num17(Tvs));
                if (cc.size() != c.feed.size() || c0.size() != c1.size())
                    cfFatal("pvt: volumeShift linearT needs one c0 and c1 value"
                            " per component");
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                    log::info("pvt volumeShift cT comp ",
                              c.feed.components()[i].name,
                              " c0 ", num17(c0[i]), " c1 ", num17(c1[i]),
                              " cT ", num17(cc[i]));
            }
            else if (vsMethod == "tableT")
            {
                // 5.471: table-driven c_i(T), piecewise linear through declared
                // nodes, no extrapolation (the PSRK/VTPR c(T) data convention,
                // DDBST Regression Pure section 10).
                if (sd.has("c"))
                    cfFatal("pvt: volumeShift method tableT derives"
                            " c; do not declare c as well");
                const std::vector<double> Ts = sd.getScalarList("temperatures");
                const Dictionary& ct = sd.getDict("cTable");
                for (const std::string& k : ct.keys())
                {
                    bool known = false;
                    for (std::size_t i = 0; i < c.feed.size(); ++i)
                        if (k == c.feed.components()[i].name) known = true;
                    if (!known)
                        cfFatal("pvt: volumeShift cTable name '" + k
                                + "' is not in the composition");
                }
                std::vector<std::vector<double>> rows(c.feed.size());
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                {
                    const std::string& nm = c.feed.components()[i].name;
                    if (!ct.has(nm))
                        cfFatal("pvt: volumeShift cTable is missing component '"
                                + nm + "'");
                    rows[i] = ct.getScalarList(nm);
                }
                cc = tableShiftC(Tvs, Ts, rows);
                log::info("pvt volumeShift method tableT nodes ",
                          static_cast<int>(Ts.size()), " T ", num17(Tvs));
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                    log::info("pvt volumeShift cT comp ",
                              c.feed.components()[i].name,
                              " cT ", num17(cc[i]));
            }
            else if (vsMethod.empty())
            {
                cc = sd.getScalarList("c");
            }
            else
            {
                cfFatal("pvt: unknown volumeShift method '" + vsMethod
                        + "' (only zudkevitchJoffe, linearT, tableT)");
            }
            if (cc.size() != c.feed.size())
                cfFatal("pvt: volumeShift c needs one value per component");
            const double pvs = sd.getScalar("pressure");
            if (!(pvs > 0.0)) cfFatal("pvt: volumeShift pressure must be positive");
            const EosState liq = pengRobinsonState(c.feed, Tvs, pvs,
                                                   RootPreference::Liquid);
            const EosState vap = pengRobinsonState(c.feed, Tvs, pvs,
                                                   RootPreference::Vapor);
            const VolumeShiftResult lsh = volumeShift(liq, c.feed, Tvs, pvs, cc);
            const VolumeShiftResult vsh = volumeShift(vap, c.feed, Tvs, pvs, cc);
            for (std::size_t i = 0; i < c.feed.size(); ++i)
                log::info("pvt volumeShift comp ", c.feed.components()[i].name,
                          " c ", num17(cc[i]),
                          " lnPhiL ", num17(liq.lnPhi[i]),
                          " lnPhiLshift ", num17(lsh.lnPhiShifted[i]),
                          " lnPhiV ", num17(vap.lnPhi[i]),
                          " lnPhiVshift ", num17(vsh.lnPhiShifted[i]));
            // The shift term c_i p/(R T) is the SAME operand in both phases,
            // so lnPhiShifted = lnPhi - shift reproduces exactly and the
            // liquid/vapour lnPhi difference (the K exponent) is unchanged to
            // round-off: VLE is translation-invariant.
            for (std::size_t i = 0; i < c.feed.size(); ++i)
                log::info("pvt volumeShift arm ", c.feed.components()[i].name,
                          " shift ", num17(cc[i] * pvs / (kGasConstant * Tvs)),
                          " lnPhiDiff ", num17(liq.lnPhi[i] - vap.lnPhi[i]),
                          " lnPhiDiffShifted ",
                          num17(lsh.lnPhiShifted[i] - vsh.lnPhiShifted[i]));
            log::info("pvt volumeShift cMix ", num17(lsh.cMix),
                      " v ", num17(liq.molarVolume), " vShifted ", num17(lsh.vShifted),
                      " rhoShifted ", num17(lsh.rhoShifted));
        }

        // 5.297b: IAPWS-95 Helmholtz engine. Gated on `iapws95`; coefficients
        // declared in-case in the published reduced units (tau = 647.096/T,
        // delta = rho/17873.736).
        if (caseDict.has("iapws95"))
        {
            const Dictionary& id = caseDict.getDict("iapws95");
            const Iapws95Fluid f = loadIapws95Fluid(id);
            for (const double T : id.getScalarList("temperatures"))
            {
                if (!(T > 0.0)) cfFatal("pvt: iapws95 temperatures must be positive");
                for (const double p : id.getScalarList("pressures"))
                {
                    double residual = 0;
                    int iterations = 0;
                    bool converged = false;
                    const scalar rho = iapws95Density(f, T, p, residual,
                                                      iterations, converged);
                    log::info("pvt iapws95 T ", num17(T), " p ", num17(p),
                              " rho ", num17(rho),
                              " Z ", num17(p / (rho * kGasConstant * T)),
                              " iterations ", iterations,
                              " residual ", num17(residual),
                              " converged ", converged ? 1 : 0);
                }
                // low-density (ideal-gas) limit: Z -> 1
                const scalar rhoLow = 1e-4;
                const scalar pLow = iapws95Pressure(f, T, rhoLow);
                log::info("pvt iapws95 ideal T ", num17(T), " rho ", num17(rhoLow),
                          " Z ", num17(pLow / (rhoLow * kGasConstant * T)));
            }
        }

        // D13 increment 4: Prandtl thermal-conductivity closure. Gated on a
        // `thermalConductivity{}` block; absent means this report is untouched.
        if (caseDict.has("thermalConductivity"))
        {
            const Dictionary& tc = caseDict.getDict("thermalConductivity");
            const scalar mu = tc.getScalar("mu");
            const scalar cp = tc.getScalar("cp");
            const scalar Pr = tc.getScalar("Pr");
            log::info("pvt thermalConductivity k ",
                      num(thermalConductivityFromPr(mu, cp, Pr)));
        }

        // D13 increment 4: hydrate Clausius–Clapeyron dissociation line about
        // a declared reference point; gated, all constants declared in-case.
        if (caseDict.has("hydrateEquilibrium"))
        {
            const Dictionary& he = caseDict.getDict("hydrateEquilibrium");
            const scalar Tref = he.getScalar("Tref");
            const scalar pRef = he.getScalar("pRef");
            const scalar dH = he.getScalar("dH");
            for (const scalar T : he.getScalarList("temperatures"))
            {
                log::info("pvt hydrateEquilibrium T ", num(T), " p ",
                          num(hydrateEquilibriumPressure(T, Tref, pRef, dH)));
            }
        }

        // D13 increment 5: non-isothermal (PH) flash. Gated on `nonIsothermal`;
        // all heat-capacity coefficients are declared in-case (cp = a + b T),
        // departure enthalpy uses only the declared PR constants via da/dT.
        if (caseDict.has("nonIsothermal"))
        {
            const Dictionary& ni = caseDict.getDict("nonIsothermal");
            EnthalpyModel em;
            em.cpA = ni.getScalarList("cpA");
            em.cpB = ni.getScalarList("cpB");
            if (em.cpA.size() != c.feed.size() || em.cpB.size() != c.feed.size())
                cfFatal("pvt: nonIsothermal cpA/cpB need one value per component");
            em.referenceT = ni.getScalarOr("referenceT", em.referenceT);

            const scalar pIso = ni.getScalar("pressure");
            for (const scalar T : ni.getScalarList("enthalpyT"))
            {
                const FlashResult fl = tpFlash(c.feed, T, pIso);
                log::info("pvt enthalpyAt T ", num(T), " p ", num(pIso),
                          " h ", num(mixtureEnthalpy(c.feed, fl, T, pIso, em)));
            }
            const PhResult ph = phFlash(c.feed, pIso, ni.getScalar("hTarget"), em,
                                        ni.getScalar("Tmin"), ni.getScalar("Tmax"));
            if (!ph.converged) cfFatal("pvt: nonIsothermal phFlash failed: " + ph.message);
            log::info("pvt phFlash T ", num(ph.T), " p ", num(pIso),
                      " h ", num(ph.enthalpy), " residual ", num(ph.residual),
                      " converged ", ph.converged ? 1 : 0,
                      " iterations ", ph.iterations,
                      " beta ", num(ph.flash.vaporFraction));
        }

        // E8: simplified van der Waals - Platteeuw hydrate equilibrium, gated
        // on a `hydratePWHc{}` block and mutually exclusive with the
        // Clausius-Clapeyron `hydrateEquilibrium{}` block. Every constant is
        // declared in-case (Langmuir in 1/MPa, converted to 1/Pa here); the
        // kernel holds no tabulated data.
        if (caseDict.has("hydratePWHc"))
        {
            if (caseDict.has("hydrateEquilibrium"))
                cfFatal("pvt: hydratePWHc and hydrateEquilibrium are mutually "
                        "exclusive equilibrium closures; declare one only");
            const Dictionary& hp = caseDict.getDict("hydratePWHc");

            HydratePWHcSpec spec;
            spec.structure = hp.getWord("structure");
            if (spec.structure != "sI" && spec.structure != "sII")
                cfFatal("pvt: hydratePWHc structure must be 'sI' or 'sII', got '"
                        + spec.structure + "'");

            spec.guests = hp.getWordList("guests");
            if (spec.guests.empty())
                cfFatal("pvt: hydratePWHc needs a non-empty guests ( ... ) list");
            for (std::size_t g = 0; g < spec.guests.size(); ++g)
            {
                c.feed.index(spec.guests[g]); // fatal unless declared in composition
                for (std::size_t h = 0; h < g; ++h)
                    if (spec.guests[h] == spec.guests[g])
                        cfFatal("pvt: hydratePWHc guest '" + spec.guests[g]
                                + "' is declared twice");
                // Declared as langmuir<Guest> ( ... ); one value per cage type
                // (small, large), in 1/MPa.
                const std::string key = "langmuir" + spec.guests[g];
                if (!hp.has(key))
                    cfFatal("pvt: hydratePWHc is missing the '" + key
                            + "' Langmuir constants for guest '" + spec.guests[g] + "'");
                const std::vector<double> cList = hp.getScalarList(key);
                if (cList.size() != 2)
                    cfFatal("pvt: hydratePWHc '" + key
                            + "' needs exactly two values (small cage, large cage)");
                for (const double cv : cList)
                    if (!(cv > 0.0))
                        cfFatal("pvt: hydratePWHc Langmuir constants must be "
                                "positive (1/MPa), guest '" + spec.guests[g] + "'");
                // 1/MPa -> 1/Pa: a value of C [1/MPa] equals C*1e-6 [1/Pa].
                spec.langmuir.push_back({cList[0] * 1.0e-6, cList[1] * 1.0e-6});
            }

            spec.referenceTemperature = hp.getScalar("referenceTemperature");
            spec.referencePressure = hp.getScalar("referencePressure");
            spec.enthalpyOfDissociation = hp.getScalar("enthalpyOfDissociation");
            spec.muRef = hp.getScalar("muRef");
            spec.muSlopeA = hp.getScalar("muSlopeA");
            if (!(spec.referenceTemperature > 0.0))
                cfFatal("pvt: hydratePWHc needs a positive referenceTemperature");
            if (!(spec.referencePressure > 0.0))
                cfFatal("pvt: hydratePWHc needs a positive referencePressure");
            if (!(spec.enthalpyOfDissociation > 0.0))
                cfFatal("pvt: hydratePWHc needs a positive enthalpyOfDissociation");
            if (!(spec.muRef > 0.0))
                cfFatal("pvt: hydratePWHc needs a positive muRef");
            if (!(spec.muSlopeA > 0.0))
                cfFatal("pvt: hydratePWHc needs a positive muSlopeA");

            const std::vector<double> temps = hp.getScalarList("temperatures");
            if (temps.empty())
                cfFatal("pvt: hydratePWHc needs a non-empty temperatures ( ... ) list");
            for (const double T : temps)
                if (!(T > 0.0))
                    cfFatal("pvt: hydratePWHc temperatures must be positive");

            const scalar nuSmall = hydratePWHcCagePerWater(spec.structure, 0);
            const scalar nuLarge = hydratePWHcCagePerWater(spec.structure, 1);
            log::info("pvt hydratePWHc structure ", spec.structure,
                      " guests ", spec.guests.size(),
                      " cagesSmall ", num(nuSmall), " cagesLarge ", num(nuLarge));

            bool monotonic = true;
            double previous = 0.0;
            for (const double T : temps)
            {
                const HydratePWHcPoint pt = hydratePWHcEquilibrium(c.feed, T, spec);
                if (previous > 0.0 && !(pt.pEq > previous)) monotonic = false;
                previous = pt.pEq;
                log::info("pvt hydratePWHc T ", num(T), " pEq ", num(pt.pEq),
                          " thetaSmall ", num(pt.thetaSmall),
                          " thetaLarge ", num(pt.thetaLarge));
            }
            log::info("pvt hydratePWHc curve monotonic ", monotonic ? 1 : 0);
        }

        // 5.255 (D7): LBC density power law as a declared-input closure, gated
        // on `lbcViscosity{}` / `lbcDiluteGas{}`. Absent, the report is
        // byte-identical to before.
        if (caseDict.has("lbcViscosity"))
        {
            const Dictionary& lv = caseDict.getDict("lbcViscosity");
            const scalar xi = lv.getScalar("xi");
            const scalar mu0Cp = lv.getScalar("mu0Cp");
            log::info("pvt lbcViscosity diluteResidualCp ",
                      num17(lbcDiluteResidualCp(xi)));
            for (const scalar rr : lv.getScalarList("reducedDensities"))
                log::info("pvt lbcViscosity rr ", num17(rr),
                          " residualCp ", num17(lbcResidualViscosityCp(rr, xi)),
                          " totalCp ", num17(lbcViscosityCp(mu0Cp, rr, xi)),
                          " totalPaS ", num17(lbcViscosityPaS(mu0Cp, rr, xi)));
        }
        if (caseDict.has("lbcDiluteGas"))
        {
            const Dictionary& ld = caseDict.getDict("lbcDiluteGas");
            const scalar T = ld.getScalar("temperature");
            const std::vector<double> zs = ld.getScalarList("fractions");
            const std::vector<double> MWs = ld.getScalarList("molarMasses");
            const std::vector<double> Tcs = ld.getScalarList("Tcs");
            const std::vector<double> Pcs = ld.getScalarList("Pcs");
            if (zs.size() != MWs.size() || zs.size() != Tcs.size()
                || zs.size() != Pcs.size())
                cfFatal("pvt: lbcDiluteGas lists must have equal length");
            for (std::size_t i = 0; i < zs.size(); ++i)
                log::info("pvt lbcDiluteGas comp ", i, " stielThodosPaS ",
                          num17(stielThodosViscosity(T, Tcs[i], Pcs[i], MWs[i])));
            log::info("pvt lbcDiluteGas mu0Cp ",
                      num17(lbcDiluteGasViscosityCp(T, zs, MWs, Tcs, Pcs)));
        }

        // 5.473 (Regress): LBCFIT -- weighted least-squares regression of the
        // LBC viscosity parameters, gated on `lbcFit{}`. Absent, the report is
        // byte-identical to before. The convergence report (iterations,
        // conditioning, per-parameter values/sigma, points, weighted Jacobian)
        // is echoed so the Python checker can re-derive every number.
        if (caseDict.has("lbcFit"))
        {
            const LbcFitSpec spec = loadLbcFitSpec(caseDict.getDict("lbcFit"));
            const LbcFitResult res = fitLbcViscosity(spec);
            const RegressResult& rr = res.regress;
            log::info("pvt lbcFit gradient ", rr.gradient, " components ",
                      spec.components.size(), " parameters ",
                      spec.parameters.size(), " points ", spec.points.size());
            for (std::size_t i = 0; i < res.initialModel.size(); ++i)
                log::info("pvt lbcFit initialModel ", i, " ",
                          num17(res.initialModel[i]));
            for (const RegressIteration& it : rr.history)
                log::info("pvt lbcFit iter ", it.k, " lambda ", num17(it.lambda),
                          " chi2 ", num17(it.chi2), " accepted ",
                          it.accepted ? 1 : 0);
            log::info("pvt lbcFit summary converged ", rr.converged ? 1 : 0,
                      " stop ", rr.stopReason, " iterations ", rr.iterations,
                      " chi2 ", num17(rr.chi2), " dof ", rr.dof, " chi2Dof ",
                      num17(rr.chi2Dof), " rank ", rr.rank, " cond ",
                      num17(rr.cond), " verdict ", rr.verdict);
            for (std::size_t j = 0; j < rr.params.size(); ++j)
            {
                const RegressParamReport& pr = rr.params[j];
                log::info("pvt lbcFit param ", pr.name, " kind ",
                          spec.parameters[j].kind, " value ", num17(pr.value),
                          " init ", num17(pr.init), " lo ", num17(pr.lo),
                          " hi ", num17(pr.hi), " activeBound ",
                          pr.activeBound ? 1 : 0, " sens ", num17(pr.sens),
                          " sigma ", num17(pr.sigma));
            }
            for (std::size_t i = 0; i < res.vcFinal.size(); ++i)
                log::info("pvt lbcFit vc ", spec.components[i].name, " ",
                          num17(res.vcFinal[i]));
            for (std::size_t i = 0; i < rr.model.size(); ++i)
                log::info("pvt lbcFit point ", i, " modelPaS ",
                          num17(rr.model[i]), " obsPaS ",
                          num17(spec.points[i].muObs), " sigmaPaS ",
                          num17(spec.points[i].sigma), " resid ",
                          num17(rr.resid[i]));
            for (std::size_t i = 0; i < rr.jac.size(); ++i)
                for (std::size_t j = 0; j < rr.jac[i].size(); ++j)
                    log::info("pvt lbcFit jac ", i, " ", j, " ",
                              num17(rr.jac[i][j]));
        }

        // 5.473 (Regress): PVTi fluid-model regression framework (parameterize
        // + objective + LM/adjoint gradient + convergence report), gated on
        // `pvtiRegress{}`. Absent, the report is byte-identical to before.
        if (caseDict.has("pvtiRegress"))
        {
            const PvtiRegressSpec spec = loadPvtiRegressSpec(
                caseDict.getDict("pvtiRegress"), c.feed);
            const PvtiRegressResult res = runPvtiRegression(c.feed, spec);
            const RegressResult& rr = res.regress;
            log::info("pvt pvtiRegress gradient ", rr.gradient, " parameters ",
                      spec.parameters.size(), " observations ",
                      spec.observations.size());
            for (std::size_t i = 0; i < res.initialModel.size(); ++i)
                log::info("pvt pvtiRegress initialModel ", i, " ",
                          spec.observations[i].name, " ",
                          num17(res.initialModel[i]));
            for (const RegressIteration& it : rr.history)
                log::info("pvt pvtiRegress iter ", it.k, " lambda ",
                          num17(it.lambda), " chi2 ", num17(it.chi2),
                          " accepted ", it.accepted ? 1 : 0);
            log::info("pvt pvtiRegress summary converged ",
                      rr.converged ? 1 : 0, " stop ", rr.stopReason,
                      " iterations ", rr.iterations, " chi2 ", num17(rr.chi2),
                      " dof ", rr.dof, " chi2Dof ", num17(rr.chi2Dof),
                      " rank ", rr.rank, " cond ", num17(rr.cond), " verdict ",
                      rr.verdict);
            for (std::size_t j = 0; j < rr.params.size(); ++j)
            {
                const RegressParamReport& pr = rr.params[j];
                log::info("pvt pvtiRegress param ", pr.name, " kind ",
                          spec.parameters[j].kind, " value ", num17(pr.value),
                          " init ", num17(pr.init), " lo ", num17(pr.lo),
                          " hi ", num17(pr.hi), " activeBound ",
                          pr.activeBound ? 1 : 0, " sens ", num17(pr.sens),
                          " sigma ", num17(pr.sigma));
            }
            for (std::size_t i = 0; i < rr.model.size(); ++i)
            {
                const PvtiObservation& o = spec.observations[i];
                log::info("pvt pvtiRegress obs ", i, " ", o.name, " kind ",
                          o.kind, " model ", num17(rr.model[i]), " value ",
                          num17(o.value), " sigma ", num17(o.sigma), " resid ",
                          num17(rr.resid[i]));
            }
            for (std::size_t i = 0; i < rr.jac.size(); ++i)
                for (std::size_t j = 0; j < rr.jac[i].size(); ++j)
                    log::info("pvt pvtiRegress jac ", i, " ", j, " ",
                              num17(rr.jac[i][j]));
        }

        // 5.256 (D7): thermal-conductivity family (declared-coefficient
        // Stiel-Thodos low-pressure gas Tr power + Eucken + modified Eucken),
        // gated on `thermalConductivityFamily{}`.
        if (caseDict.has("thermalConductivityFamily"))
        {
            const Dictionary& tf = caseDict.getDict("thermalConductivityFamily");
            log::info("pvt thermalConductivityFamily k0 ",
                      num17(stielThodosGasThermalConductivity(
                          tf.getScalar("temperature"), tf.getScalar("Tc"),
                          tf.getScalar("Pc"), tf.getScalar("MW"),
                          tf.getScalar("c"), tf.getScalar("m"))),
                      " kEucken ",
                      num17(euckenThermalConductivity(
                          tf.getScalar("mu"), tf.getScalar("cp"),
                          tf.getScalar("molarMass"))),
                      " kModEucken ",
                      num17(modifiedEuckenThermalConductivity(
                          tf.getScalar("muModEucken"),
                          tf.getScalar("cvm"), tf.getScalar("MWgPerMol"))));
        }

        // 5.257 (D7): Macleod-Sugden parachor surface tension (cgs, dyn/cm),
        // gated on `surfaceTensionMS{}`. Echoes the per-component terms so the
        // checker can pin the linear additivity of sigma^(1/4).
        if (caseDict.has("surfaceTensionMS"))
        {
            const Dictionary& ms = caseDict.getDict("surfaceTensionMS");
            const std::vector<double> pch = ms.getScalarList("parachorsCgs");
            const std::vector<double> xs = ms.getScalarList("xs");
            const std::vector<double> ys = ms.getScalarList("ys");
            const scalar rhoL = ms.getScalar("rhoLcm3");
            const scalar rhoV = ms.getScalar("rhoVcm3");
            if (pch.size() != xs.size() || pch.size() != ys.size() || pch.empty())
                cfFatal("pvt: surfaceTensionMS lists must be non-empty"
                        " and equal length");
            for (std::size_t i = 0; i < pch.size(); ++i)
                log::info("pvt surfaceTensionMS term ", i, " ",
                          num17(pch[i] * (xs[i] * rhoL - ys[i] * rhoV)));
            const scalar sig = macleodSugdenSurfaceTensionCgs(pch, rhoL, rhoV,
                                                              xs, ys);
            log::info("pvt surfaceTensionMS sigmaDynCm ", num17(sig),
                      " sigmaNm ", num17(sig * 1.0e-3), " pureSigmaDynCm ",
                      num17(macleodSugdenPureSurfaceTensionCgs(pch[0], rhoL)));
        }

        // 5.258 (D7): black-oil table generation, family 1 (Beal / Glaso /
        // Vazquez-Beggs / Beggs-Robinson), gated on `blackOilGen1{}`.
        if (caseDict.has("blackOilGen1"))
        {
            const Dictionary& g1 = caseDict.getDict("blackOilGen1");
            const BlackOilTable1 t = blackOilTableGen1(
                g1.getScalar("gasGravity"), g1.getScalar("api"),
                g1.getScalar("temperatureF"), g1.getScalar("rsBubble"),
                g1.getScalarList("pressures"));
            log::info("pvt blackOilGen1 pbPsia ", num17(t.pbPsia));
            for (const BlackOilTable1Row& r : t.rows)
                log::info("pvt blackOilGen1 row p ", num17(r.pPsia),
                          " rsGlaso ", num17(r.rsGlaso),
                          " rsVB ", num17(r.rsVB), " boVB ", num17(r.boVB),
                          " muodBeal ", num17(r.muodBeal),
                          " muodBR ", num17(r.muodBR),
                          " muoBR ", num17(r.muoBR));
        }

        // 5.259 (D7): black-oil table generation, family 2 (Chew-Connally /
        // Petrosky-Farshad / Al-Marhoun), gated on `blackOilGen2{}`.
        if (caseDict.has("blackOilGen2"))
        {
            const Dictionary& g2 = caseDict.getDict("blackOilGen2");
            const BlackOilTable2 t = blackOilTableGen2(
                g2.getScalar("gasGravity"), g2.getScalar("api"),
                g2.getScalar("temperatureF"), g2.getScalar("temperatureR"),
                g2.getScalar("rsBubble"), g2.getScalar("muodCp"),
                g2.getScalarList("pressures"));
            for (const BlackOilTable2Row& r : t.rows)
                log::info("pvt blackOilGen2 row p ", num17(r.pPsia),
                          " rsPF ", num17(r.rsPF), " rsAM ", num17(r.rsAM),
                          " pbPF ", num17(r.pbPF), " pbAM ", num17(r.pbAM),
                          " muosCC ", num17(r.muosCC));
        }

        // 5.315 (D7): black-oil table generation, family 3 (ElSharkawy /
        // Hossain / Bergman / Kartoatmodjo / Egbogah / Labedi /
        // Vazquez-Beggs / Beggs-Robinson / Khan / Kouzel / De Ghetto),
        // gated on `blackOilGen3{}`.
        if (caseDict.has("blackOilGen3"))
        {
            const Dictionary& g3 = caseDict.getDict("blackOilGen3");
            const BlackOilTable3 t = blackOilTableGen3(
                g3.getScalar("gasGravity"), g3.getScalar("api"),
                g3.getScalar("temperatureF"), g3.getScalar("rsBubble"),
                g3.getScalarList("pressures"));
            log::info("pvt blackOilGen3 pbESPsia ", num17(t.pbESPsia),
                      " pbLabediPsia ", num17(t.pbLabediPsia),
                      " pbVazquezBeggsPsia ", num17(t.pbVazquezBeggsPsia));
            for (const BlackOilTable3Row& r : t.rows)
                log::info("pvt blackOilGen3 row p ", num17(r.pPsia),
                          " rsES ", num17(r.rsES), " boES ", num17(r.boES),
                          " muodES ", num17(r.muodES),
                          " muosES ", num17(r.muosES),
                          " muodHossain ", num17(r.muodHossain),
                          " muosHossain ", num17(r.muosHossain),
                          " muouHossain ", num17(r.muouHossain),
                          " muouBergman ", num17(r.muouBergman),
                          " muodKartoatmodjo ", num17(r.muodKartoatmodjo),
                          " muodEgbogah ", num17(r.muodEgbogah),
                          " muodLabedi ", num17(r.muodLabedi),
                          " muodBeggsRobinson ", num17(r.muodBeggsRobinson),
                          " muosBeggsRobinson ", num17(r.muosBeggsRobinson),
                          " muouKhan ", num17(r.muouKhan),
                          " muouKouzel ", num17(r.muouKouzel),
                          " muouJoghetti ", num17(r.muouJoghetti));
        }

        // 5.469 (D8): black-oil table generation, family 4 — the De Ghetto
        // (Joghetti) heavy-oil Rs/pb pair (SPE-30316, 1995), gated on
        // `blackOilGen4{}`.
        if (caseDict.has("blackOilGen4"))
        {
            const Dictionary& g4 = caseDict.getDict("blackOilGen4");
            const BlackOilTable4 t = blackOilTableGen4(
                g4.getScalar("gasGravity"), g4.getScalar("api"),
                g4.getScalar("temperatureF"), g4.getScalar("rsBubble"),
                g4.getScalar("separatorPressure"), g4.getScalar("separatorTemperatureF"),
                g4.getScalarList("pressures"));
            log::info("pvt blackOilGen4 gammaGcorr ", num17(t.gammaGcorr),
                      " pbDGPsia ", num17(t.pbDGPsia));
            for (const BlackOilTable4Row& r : t.rows)
                log::info("pvt blackOilGen4 row p ", num17(r.pPsia),
                          " rsDG ", num17(r.rsDG));
        }

        // 5.316: NRTL / UNIQUAC / WILSON local-composition activity models.
        // Gated on `activityModels{}`; every parameter is declared in-case.
        if (caseDict.has("activityModels"))
        {
            const Dictionary& ad = caseDict.getDict("activityModels");
            const ActivityModels am = loadActivityModels(ad, c.feed);
            const scalar Ta = ad.getScalar("temperature");
            if (!(Ta > 0.0))
                cfFatal("pvt: activityModels temperature must be positive");
            const bool needPoints = am.hasNrtl || am.hasUniquac || am.hasWilson
                                 || am.hasFloryHuggins || am.hasRegular
                                 || am.hasFloryFv || am.hasEntropicFv;
            if (!ad.has("points") && needPoints)
                cfFatal("pvt: activityModels needs a points { } block");
            if (ad.has("points"))
            {
            const Dictionary& pd = ad.getDict("points");
            for (const std::string& pt : pd.keys())
            {
                const std::vector<double> x = pd.getScalarList(pt);
                if (x.size() != c.feed.size())
                    cfFatal("pvt: activityModels point '" + pt
                            + "' needs one fraction per component");
                const auto emit = [&](const char* name,
                                      const ActivityResult& r)
                {
                    for (std::size_t i = 0; i < x.size(); ++i)
                        log::info("pvt activityModels model ", name,
                                  " point ", pt, " comp ",
                                  c.feed.components()[i].name,
                                  " x ", num17(x[i]),
                                  " lnGammaC ", num17(r.lnGammaC[i]),
                                  " lnGammaR ", num17(r.lnGammaR[i]),
                                  " lnGamma ", num17(r.lnGamma[i]),
                                  " gamma ", num17(r.gamma[i]));
                    log::info("pvt activityModels model ", name, " point ",
                              pt, " gE_RT ", num17(r.gE_RT));
                };
                if (am.hasNrtl) emit("nrtl", nrtlActivity(am.nrtl, x, Ta));
                if (am.hasUniquac)
                    emit("uniquac", uniquacActivity(am.uniquac, x, Ta));
                if (am.hasWilson)
                    emit("wilson", wilsonActivity(am.wilson, x, Ta));
                // 5.472: the remaining PIPESIM activity-family arms; every
                // parameter is declared in-case, the kernels hold no tables.
                if (am.hasFloryHuggins)
                    emit("floryHuggins",
                         floryHugginsActivity(am.floryHuggins, x, Ta));
                if (am.hasRegular)
                    emit("regular", regularActivity(am.regular, x, Ta));
                if (am.hasFloryFv)
                    emit("floryFv", freeVolumeActivity(am.floryFv, x, Ta));
                if (am.hasEntropicFv)
                    emit("entropicFv", freeVolumeActivity(am.entropicFv, x, Ta));
            }
            }
            if (am.hasElectrolyte)
            {
                const ElectrolyteParams& ep = am.electrolyte;
                for (std::size_t s = 0; s < ep.stateNames.size(); ++s)
                {
                    const ElectrolyteResult er
                        = electrolyteActivity(ep, ep.molality[s], Ta);
                    log::info("pvt activityModels model electrolyte state ",
                              ep.stateNames[s], " ionicStrength ",
                              num17(er.ionicStrength), " A ", num17(er.A),
                              " B ", num17(er.B));
                    for (std::size_t i = 0; i < ep.names.size(); ++i)
                        log::info("pvt activityModels model electrolyte state ",
                                  ep.stateNames[s], " species ", ep.names[i],
                                  " m ", num17(ep.molality[s][i]),
                                  " z ", num17(ep.z[i]),
                                  " lnGammaDH ", num17(er.lnGammaDH[i]),
                                  " lnGammaBorn ", num17(er.lnGammaBorn[i]),
                                  " lnGamma ", num17(er.lnGamma[i]),
                                  " gamma ", num17(er.gamma[i]));
                }
            }
        }

        // Batch-9 (LLE): the isoactivity two-liquid split on top of the
        // declared activity family. Gated on `lle{}`; it reuses the case's
        // `activityModels{}` block (exactly one model must be present) and the
        // feed component order, and reports the converged split with its
        // isoactivity + material-balance residuals so a checker can pin the
        // defining equations directly.
        if (caseDict.has("lle"))
        {
            if (!caseDict.has("activityModels"))
                cfFatal("pvt: lle needs an activityModels block");
            const Dictionary& ld = caseDict.getDict("lle");
            const ActivityModels am =
                loadActivityModels(caseDict.getDict("activityModels"), c.feed);
            const scalar Tl = ld.getScalar("temperature");
            if (!(Tl > 0.0)) cfFatal("pvt: lle temperature must be positive");
            const std::vector<double> zl = ld.getScalarList("feed");
            const std::vector<double> gI = ld.getScalarList("guessI");
            const std::vector<double> gII = ld.getScalarList("guessII");
            if (zl.size() != c.feed.size() || gI.size() != c.feed.size()
                || gII.size() != c.feed.size())
                cfFatal("pvt: lle feed/guessI/guessII must give one value per"
                        " component");
            const LleResult r = lleFlash(am, zl, Tl, gI, gII);
            log::info("pvt lle converged ", r.converged ? 1 : 0, " trivial ",
                      r.trivial ? 1 : 0, " iterations ", r.iterations, " beta ",
                      num17(r.beta), " iso ", num17(r.isoactivityResidual),
                      " mb ", num17(r.massBalanceResidual));
            for (std::size_t i = 0; i < c.feed.size(); ++i)
                log::info("pvt lle comp ", c.feed.components()[i].name,
                          " xI ", num17(r.xI[i]), " xII ", num17(r.xII[i]),
                          " gI ", num17(r.gammaI[i]), " gII ", num17(r.gammaII[i]),
                          " lnK ", num17(r.lnK[i]));
        }

        // 5.458 (C1): the three-phase (vapour - hydrocarbon liquid - aqueous liquid)
        // TP flash, assembled from the two published primitives above: the PR VLE leg
        // of batch 2 and the isoactivity liquid split of batch 9. Gated on
        // `threePhase{}`. The case's `activityModels{}` block is used when present;
        // when absent the result is the two-phase flash EXACTLY (and says so), which
        // is what lets this arm stay switched on.
        if (caseDict.has("threePhase"))
        {
            const Dictionary& td = caseDict.getDict("threePhase");
            const scalar Tt = td.getScalar("temperature");
            if (!(Tt > 0.0)) cfFatal("pvt: threePhase temperature must be positive");
            const std::vector<double> zf = td.getScalarList("feed");
            const std::vector<double> pgrid = td.getScalarList("pressures");
            if (zf.size() != c.feed.size())
                cfFatal("pvt: threePhase feed must give one value per component");
            if (pgrid.empty())
                cfFatal("pvt: threePhase needs a pressures ( ) list");
            const std::string waterName = td.getWord("water");
            std::size_t wi = c.feed.size();
            for (std::size_t i = 0; i < c.feed.size(); ++i)
                if (c.feed.components()[i].name == waterName) wi = i;
            if (wi == c.feed.size())
                cfFatal("pvt: threePhase water component '" + waterName
                        + "' is not in the declared composition");
            ActivityModels am;
            const ActivityModels* amp = nullptr;
            if (caseDict.has("activityModels"))
            {
                am = loadActivityModels(caseDict.getDict("activityModels"), c.feed);
                amp = &am;
            }
            ThreePhaseControls tc;
            tc.tol = td.getScalarOr("tol", 1.0e-10);
            tc.aqueousPurity = td.getScalarOr("aqueousPurity", 1.0 - 1.0e-12);
            tc.maxOuter = td.getInt("guessTrials");
            if (tc.maxOuter < 1)
                cfFatal("pvt: threePhase guessTrials must be at least one");
            if (!(tc.tol > 0.0)) cfFatal("pvt: threePhase tol must be positive");
            if (!(tc.aqueousPurity > 0.0 && tc.aqueousPurity <= 1.0))
                cfFatal("pvt: threePhase aqueousPurity must be in (0,1]");
            Mixture f = c.feed;
            f.setFractions(zf);
            for (std::size_t i = 0; i < c.feed.size(); ++i)
                for (std::size_t j = 0; j < c.feed.size(); ++j)
                {
                    const scalar k = c.feed.binaryInteraction(i, j);
                    if (k != 0.0) f.setBinaryInteraction(i, j, k);
                    // 5.471: carry the declared Stryjek slope too.
                    const scalar kT = c.feed.binaryInteractionSlope(i, j);
                    if (kT != 0.0) f.setBinaryInteractionSlope(i, j, kT);
                }
            for (const scalar pp : pgrid)
            {
                if (!(pp > 0.0)) cfFatal("pvt: threePhase pressures must be positive");
                const ThreePhaseResult r = threePhaseFlash(f, wi, Tt, pp, amp, tc);
                const ThreePhaseConsistency cs = threePhaseConsistency(f, Tt, pp, r);
                log::info("pvt threePhase T ", num17(Tt), " p ", num17(pp), " route ",
                          r.aqueousRoute, " conv ", r.converged ? 1 : 0, " trials ",
                          r.outerIterations, " betaV ", num17(r.betaV), " betaO ",
                          num17(r.betaO), " betaW ", num17(r.betaW), " bL ",
                          num17(r.aqueousFractionOfLiquid), " bal ",
                          num17(r.balanceResidual), " iso ",
                          num17(r.isoactivityResidual), " vle ", num17(r.vleResidual),
                          " gapVO ", num17(cs.vapourOil), " gapVW ",
                          num17(cs.vapourAqueous), " nVO ", cs.vapourOilCount, " nVW ",
                          cs.vapourAqueousCount, " wV ", num17(r.massFractionVapour),
                          " wO ", num17(r.massFractionOil), " wW ",
                          num17(r.massFractionWater), " MW ",
                          num17(r.aqueousMolarMass), " MO ", num17(r.liquidMolarMass),
                          " MV ", num17(r.vapourMolarMass),
                          // 5.458 (C1): the three PR liquid/vapour-root mass densities,
                          // reported because a flow model prices volume, not moles: the
                          // aqueous leg's density in particular is NOT an output of the
                          // activity-model LLE solve (which is composition-only) but a
                          // fresh PR evaluation on xW, and with no volume translation it
                          // is the least accurate number on this line. Reporting it is
                          // what lets a checker keep it visible instead of inherited.
                          " rhoO ", num17(r.liquidMassDensity), " rhoV ",
                          num17(r.vapourMassDensity), " rhoW ",
                          num17(r.aqueousMassDensity), " water ", waterName);
                for (std::size_t i = 0; i < c.feed.size(); ++i)
                    log::info("pvt threePhase comp ", c.feed.components()[i].name,
                              " z ", num17(i < zf.size() ? zf[i] : 0.0), " y ",
                              num17(i < r.y.size() ? r.y[i] : 0.0), " xO ",
                              num17(i < r.xO.size() ? r.xO[i] : 0.0), " xW ",
                              num17(i < r.xW.size() ? r.xW[i] : 0.0), " gO ",
                              num17(i < r.gammaO.size() ? r.gammaO[i] : 1.0), " gW ",
                              num17(i < r.gammaW.size() ? r.gammaW[i] : 1.0), " lnK ",
                              num17(i < r.lnKll.size() ? r.lnKll[i] : 0.0));
                log::info("pvt threePhase message ", r.message);
            }
        }

        // 5.260 (D7): Whitson C7+ gamma-distribution characterisation, gated
        // on `whitsonC7plus{}`; an infinite cut top prints as -1.
        if (caseDict.has("whitsonC7plus"))
        {
            const Dictionary& wc = caseDict.getDict("whitsonC7plus");
            const WhitsonC7plusSplit s = whitsonC7plusGammaSplit(
                wc.getScalar("fraction"), wc.getScalar("eta"),
                wc.getScalar("alpha"), wc.getScalar("beta"),
                static_cast<std::size_t>(wc.getInt("components")));
            for (std::size_t i = 0; i < s.moleFractions.size(); ++i)
                log::info("pvt whitsonC7plus comp ", i,
                          " lower ", num17(s.lowerMWs[i]),
                          " upper ", std::isinf(s.upperMWs[i]) ? "-1"
                                                               : num17(s.upperMWs[i]),
                          " z ", num17(s.moleFractions[i]),
                          " MW ", num17(s.numberAverageMWs[i]));
        }

        // 5.471 (PVT): n/C/S three-family splitting of the C7+, gated on
        // `whitsonC7plusFamilies{}`. The three family fractions are DECLARED
        // (sum = 1 enforced by the kernel) and each family is split on its own
        // shifted gamma distribution by the verified 5.260 equal-mole kernel;
        // an infinite cut top prints as -1. 5.542: when the family fractions
        // are omitted and the overall C7+ `Mn` and `Mw` are declared with the
        // shapes, the fractions are recovered by the 3x3 moment inverse (and
        // the fit residual is printed on a `momentFit` line).
        if (caseDict.has("whitsonC7plusFamilies"))
        {
            const Dictionary& wf = caseDict.getDict("whitsonC7plusFamilies");
            for (const std::string& k : wf.keys())
            {
                if (k == "fraction" || k == "Mn" || k == "Mw" || k == "families")
                    continue;
                cfFatal("pvt: whitsonC7plusFamilies has an unknown entry '" + k
                        + "' (allowed: fraction, Mn, Mw, families)");
            }
            if (!wf.has("families"))
                cfFatal("pvt: whitsonC7plusFamilies declares no families block");
            const bool hasMn = wf.has("Mn"), hasMw = wf.has("Mw");
            if (hasMn != hasMw)
                cfFatal("pvt: whitsonC7plusFamilies moment inverse needs both"
                        " Mn and Mw (the overall C7+ number- and weight-average"
                        " MW)");
            const bool inverse = hasMn && hasMw;
            const Dictionary& fd = wf.getDict("families");
            std::vector<WhitsonC7plusFamilySpec> specs;
            int declaredFrac = 0;
            std::string missingFraction;
            for (const std::string& fn : fd.keys())
            {
                const Dictionary& fbd = fd.getDict(fn);
                for (const std::string& k : fbd.keys())
                {
                    static const char* const allowed[] = {
                        "fraction", "alpha", "beta", "eta", "components" };
                    bool known = false;
                    for (const char* a : allowed)
                        if (k == a) { known = true; break; }
                    if (!known)
                        cfFatal("pvt: whitsonC7plusFamilies family '" + fn
                                + "' has an unknown entry '" + k
                                + "' (allowed: fraction, alpha, beta, eta,"
                                  " components)");
                }
                WhitsonC7plusFamilySpec s;
                s.name = fn;
                if (fbd.has("fraction"))
                {
                    ++declaredFrac;
                    s.fraction = fbd.getScalar("fraction");
                }
                else
                {
                    s.fraction = 0.0;
                    if (missingFraction.empty()) missingFraction = fn;
                }
                s.alpha = fbd.getScalar("alpha");
                s.beta = fbd.getScalar("beta");
                s.eta = fbd.getScalar("eta");
                s.components = static_cast<std::size_t>(fbd.getInt("components"));
                specs.push_back(s);
            }
            if (inverse && declaredFrac > 0)
                cfFatal("pvt: whitsonC7plusFamilies declares both Mn/Mw and a"
                        " family fraction: the fractions are recovered from the"
                        " moments, not declared");
            if (!inverse && declaredFrac == 0)
                cfFatal("pvt: whitsonC7plusFamilies declares no family fraction"
                        " and no Mn/Mw moments to recover them from");
            if (!inverse && declaredFrac != static_cast<int>(specs.size()))
                cfFatal("pvt: whitsonC7plusFamilies family '" + missingFraction
                        + "' declares no fraction: declare all three fractions,"
                          " or give Mn/Mw for the moment inverse");
            WhitsonC7plusFamilySplit fs = inverse
                ? whitsonC7plusGammaSplitFamiliesFromMoments(
                      wf.getScalar("fraction"), wf.getScalar("Mn"),
                      wf.getScalar("Mw"), specs)
                : whitsonC7plusGammaSplitFamilies(wf.getScalar("fraction"),
                                                  specs);
            if (inverse)
            {
                scalar fitMn = 0.0, fitM2 = 0.0;
                for (const WhitsonC7plusFamilyEntry& e : fs.families)
                {
                    fitMn += e.fraction * e.numberAverageMW;
                    fitM2 += e.fraction * e.numberAverageMW * e.weightAverageMW;
                }
                const scalar fitMw = fitM2 / fitMn;
                log::info("pvt whitsonC7plusFamilies momentFit Mn ", num17(fitMn),
                          " Mw ", num17(fitMw),
                          " residualMn ", num17(fitMn - wf.getScalar("Mn")),
                          " residualMw ", num17(fitMw - wf.getScalar("Mw")));
            }
            scalar sumF = 0.0, sumZ = 0.0;
            for (const WhitsonC7plusFamilyEntry& e : fs.families)
            {
                sumF += e.fraction;
                for (std::size_t i = 0; i < e.split.moleFractions.size(); ++i)
                {
                    sumZ += e.split.moleFractions[i];
                    log::info("pvt whitsonC7plusFamilies cut ", e.name, " ", i,
                              " lower ", num17(e.split.lowerMWs[i]),
                              " upper ", std::isinf(e.split.upperMWs[i]) ? "-1"
                                  : num17(e.split.upperMWs[i]),
                              " z ", num17(e.split.moleFractions[i]),
                              " MW ", num17(e.split.numberAverageMWs[i]));
                }
                log::info("pvt whitsonC7plusFamilies family ", e.name,
                          " fraction ", num17(e.fraction),
                          " components ",
                          static_cast<int>(e.split.moleFractions.size()),
                          " Mn ", num17(e.numberAverageMW),
                          " Mw ", num17(e.weightAverageMW));
            }
            log::info("pvt whitsonC7plusFamilies sum fraction ", num17(sumF),
                      " sum z ", num17(sumZ));
        }

        // 5.471 (PVT): temperature-dependent binary interactions, gated on
        // `binaryInteractionT{}`. Echo per declared pair: the constant k0, the
        // Stryjek slope kT and the evaluated kij(T) at the case temperature,
        // all at round-trip precision for the checker's independent re-derivation.
        if (caseDict.has("binaryInteractionT"))
        {
            const Dictionary& bt = caseDict.getDict("binaryInteractionT");
            for (const std::string& ni : bt.keys())
            {
                const std::size_t i = c.feed.index(ni);
                const Dictionary& row = bt.getDict(ni);
                for (const std::string& nj : row.keys())
                {
                    const std::size_t j = c.feed.index(nj);
                    if (j <= i) continue; // symmetric: echo each pair once
                    log::info("pvt binaryInteractionT pair ", ni, " ", nj,
                              " k0 ", num17(c.feed.binaryInteraction(i, j)),
                              " kT ", num17(c.feed.binaryInteractionSlope(i, j)),
                              " T ", num17(c.temperature),
                              " kijT ", num17(c.feed.binaryInteractionAt(
                                  i, j, c.temperature)));
                }
            }
        }

        // 5.261 (D7): Palliser-type quadratic dissociation line + Hammerschmidt
        // inhibitor depression, gated on `hydrateEquilibriumQ{}` /
        // `hydrateInhibitor{}`.
        if (caseDict.has("hydrateEquilibriumQ"))
        {
            const Dictionary& hq = caseDict.getDict("hydrateEquilibriumQ");
            const scalar A = hq.getScalar("A"), B = hq.getScalar("B"),
                         C = hq.getScalar("C");
            for (const scalar T : hq.getScalarList("temperatures"))
                log::info("pvt hydrateEquilibriumQ T ", num17(T), " p ",
                          num17(hydrateEquilibriumPressureQuadratic(T, A, B, C)));
            const scalar Tguess = hq.getScalar("Tguess");
            for (const scalar p : hq.getScalarList("pressures"))
                log::info("pvt hydrateEquilibriumQ p ", num17(p), " T ",
                          num17(hydrateEquilibriumTemperatureQuadratic(p, A, B,
                                                                      C, Tguess)));
        }
        if (caseDict.has("hydrateInhibitor"))
        {
            const Dictionary& hi = caseDict.getDict("hydrateInhibitor");
            const scalar kMeoh = hi.getScalar("methanolK"),
                         mMeoh = hi.getScalar("methanolM"),
                         kMeg = hi.getScalar("megK"), mMeg = hi.getScalar("megM");
            if (hi.has("weightPercents"))
                for (const scalar w : hi.getScalarList("weightPercents"))
                    log::info("pvt hydrateInhibitor w ", num17(w),
                              " dTMeOH ", num17(hydrateInhibitorTemperatureDepression(w, kMeoh, mMeoh)),
                              " dTMEG ", num17(hydrateInhibitorTemperatureDepression(w, kMeg, mMeg)));
            // Batch-7 (methanol dosage): the INVERSE Hammerschmidt arm. Given a
            // target depression dT (subcooling + margin), report the required
            // aqueous wt% for methanol and MEG; with an optional declared
            // waterMassRate (kg/s) also report the inhibitor mass rate.
            if (hi.has("requiredDepressions"))
            {
                const scalar waterRate = hi.getScalarOr("waterMassRate", 0.0);
                if (!(waterRate >= 0.0))
                    cfFatal("pvt: hydrateInhibitor waterMassRate must be non-negative");
                for (const scalar dT : hi.getScalarList("requiredDepressions"))
                {
                    const scalar wMeoh = hydrateInhibitorWeightPercent(dT, kMeoh, mMeoh);
                    const scalar wMeg = hydrateInhibitorWeightPercent(dT, kMeg, mMeg);
                    log::info("pvt hydrateInhibitorReq dT ", num17(dT),
                              " wMeOH ", num17(wMeoh), " wMEG ", num17(wMeg));
                    if (waterRate > 0.0)
                        log::info("pvt hydrateInhibitorDose dT ", num17(dT),
                                  " rateMeOH ", num17(hydrateInhibitorMassRate(waterRate, wMeoh)),
                                  " rateMEG ", num17(hydrateInhibitorMassRate(waterRate, wMeg)));
                }
            }
        }

        // Batch-10 (low priority): the de Waard & Milliams (1975) CO2 corrosion
        // RATE, gated on `corrosionDeWaard{}`. Echoes mm/yr at each declared
        // (T, pCO2) point; an optional declared velocity correction exponent +
        // reference rides on top (the case owns the coefficient, no vendor
        // constant invented). Absent the block, nothing changes.
        if (caseDict.has("corrosionDeWaard"))
        {
            const Dictionary& cd = caseDict.getDict("corrosionDeWaard");
            const scalar Tc = cd.getScalar("temperature");
            if (!(Tc > 0.0)) cfFatal("pvt: corrosionDeWaard temperature must be positive");
            const scalar vExp = cd.getScalarOr("velocityExponent", 0.0);
            const scalar vRef = cd.getScalarOr("velocityRef", 1.0);
            const bool hasVel = cd.has("velocities");
            for (const scalar pco2 : cd.getScalarList("pCo2Pa"))
            {
                if (hasVel)
                {
                    for (const scalar vel : cd.getScalarList("velocities"))
                        log::info("pvt corrosionDeWaard T ", num17(Tc), " pCo2 ",
                                  num17(pco2), " v ", num17(vel), " mmYr ",
                                  num17(deWaardCo2CorrosionRate(Tc, pco2, vel, vExp, vRef)));
                }
                else
                    log::info("pvt corrosionDeWaard T ", num17(Tc), " pCo2 ",
                              num17(pco2), " mmYr ",
                              num17(deWaardCo2CorrosionRate(Tc, pco2)));
            }
        }

        // 5.262 (D7): brine properties (McCain density/viscosity, Osif
        // compressibility), gated on `brine{}`; the compressibility salinity
        // is the weight-based ppm conversion S[mg/L] = 1e4 * S[wt%].
        if (caseDict.has("brine"))
        {
            const Dictionary& br = caseDict.getDict("brine");
            const scalar TF = br.getScalar("temperatureF");
            const scalar pPsia = br.getScalar("pressurePsia");
            for (const scalar S : br.getScalarList("salinitiesWtPct"))
                log::info("pvt brine S ", num17(S),
                          " rhoLbFt3 ", num17(brineDensityStdLbFt3(S)),
                          " rhoKgM3 ", num17(brineDensityStdKgM3(S)),
                          " muW1Cp ", num17(brineViscosityAtmCp(TF, S)),
                          " muWCp ", num17(brineViscosityCp(TF, S, pPsia)),
                          " cwPsiInv ",
                          num17(brineCompressibilityPsiInv(pPsia, S * 1.0e4, TF)));
        }

        // A coarse table shows interpolation and EOS agree; the regression
        // script samples it back through the same keys.
        if (caseDict.has("table"))
        {
            const Dictionary& tbl = caseDict.getDict("table");
            const std::vector<double> pGrid = tbl.getScalarList("pressures");
            const std::vector<double> tGrid = tbl.getScalarList("temperatures");
            const std::string prop = tbl.getWordOr("property", "liquidDensity");
            std::optional<BilinearTable> table;
            if (prop == "liquidDensity") table = liquidDensityTable(c.feed, pGrid, tGrid);
            else if (prop == "vapourDensity") table = vapourDensityTable(c.feed, pGrid, tGrid);
            else if (prop == "vapourFraction") table = vapourFractionTable(c.feed, pGrid, tGrid);
            else cfFatal("pvt: unknown table property '" + prop + "'");

            for (const double p : pGrid)
                for (const double t : tGrid)
                    log::info("pvt table ", prop, " T ", num(t), " p ", num(p),
                              " value ", num(table->sample(p, t)));
        }
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error(e.what());
        return 1;
    }
}
