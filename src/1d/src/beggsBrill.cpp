#include "cf/1d/BeggsBrill.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"
#include "XiaoHorizontal.h"

namespace cf
{

namespace
{

constexpr double kGravity = 9.80665;

// 5.143 (G4) law 1: the Hagedorn-Brown liquid holdup as restated by Whitson,
// Brule & Stephenson, "Revisiting Hagedorn-Brown Correlation for Vertical
// Two-Phase Flow" (JPT 69(6), 2017; SPE 169350), Appendix E. SI inputs; the
// four dimensionless groups, the two y3 branches and the psi rational fit
// are quoted there and were transcribed against the paper's worked example.
// psi is the paper's rational fit to its own chart over
// Ngv Nmu^0.38 / Nd^2.14 - clamped at 0.088 above and set to 1 below 0.01;
// the chart-reading caveat is the paper's, not ours. The law is bounded
// below by the no-slip content lambda (a holdup cannot undercut what the
// mixture actually carries) and above by 1.
// 5.269 (batch I3): variant 2 (noFloor) drops the >= lambda lower bound,
// which is the kernel's declared clamp on the Whitson restatement, not the
// paper's own bound. Default false keeps every existing number bit for bit.
double hagedornBrownHoldup(double vsl, double vsg, double lambda,
                           double rhoL, double muL, double sigma,
                           double d, double pPa, bool noFloor = false)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return 0.0; // no liquid: nothing to hold
    const double rhoSig = rhoL / (kGravity * sigma);
    const double nlv = vsl * std::pow(rhoSig, 0.25);
    const double ngv = vsg * std::pow(rhoSig, 0.25);
    const double nd = d * std::sqrt(kGravity * rhoL / sigma);
    const double nmu = muL
        * std::pow(kGravity / (rhoL * sigma * sigma * sigma), 0.25);

    const double x1 = std::min(std::max(nmu, 0.002), 0.5);
    const double nmuC = 9.0950e-2 * x1 * x1 * x1 - 1.2183e-1 * x1 * x1
                      + 5.6348e-2 * x1 + 1.9122e-3;
    const double x2 = ngv * std::pow(nmu, 0.380) / std::pow(nd, 2.14);
    double psi = 1.0;
    if (x2 >= 0.01)
    {
        const double x = std::min(x2, 0.088);
        const double num = 3.6917e-1 * x * x * x + 1.0029e-2 * x * x
                         - 1.2769e-3 * x + 1.8089e-5;
        const double den = x * x * x * x - 4.894e-2 * x * x * x
                         + 2.7058e-2 * x * x - 1.2769e-3 * x + 1.9585e-5;
        psi = num / den;
    }
    const double x3 = (nlv / std::pow(ngv, 0.575))
                    * std::pow(pPa / 1.0e5, 0.10) * (nmuC / nd);
    double y3;
    if (x3 <= 4.6423e-5)
    {
        // the low-x3 asymptote of the published quadratic ratio, floored so
        // the denominator stays away from its root
        const double xx = std::max(x3, 2.1e-6);
        y3 = (-3.7902e-5 * xx + 4.326e-11)
           / (xx * xx - 1.9323e-4 * xx - 3.752e-10);
    }
    else if (x3 <= 5.0e-3)
    {
        y3 = (-18.53 * x3 * x3 + 1.147 * x3 + 6.4898e-5) / (x3 + 4.5319e-4);
    }
    else y3 = 0.98;
    return noFloor ? psi * y3 : std::max(psi * y3, lambda);
}

// 2026-11-25: the Griffith bubble / mist branches of the classic vertical
// Hagedorn-Brown method, which the Whitson 2017 restatement above does NOT
// carry (it only transcribes the middle holdup chart). Transcription from
// Orkiszewski (1967, JPT) and the Standard Handbook of Petroleum & Natural
// Gas Engineering, Sec. 4.6: bubble when the gas content lambda_g is below
// L_B = max(1.071 - 0.2218 v_m^2/D, 0.13) [v_m ft/s, D ft], with the
// Griffith & Wallis (1961) bubble holdup
//   H_g = 0.5[(1 + v_m/v_s) - sqrt((1+v_m/v_s)^2 - 4 v_sg/v_s)], v_s = 0.8 ft/s
// and H_L = 1 - H_g; mist above the Duns-Ros L_M = 75 + 84 N_LV^0.75 boundary
// takes the Region-III no-slip holdup H_L = lambda. In between, return -1 to
// keep the Whitson chart. All inputs SI; the published correlations are field
// unit, so the exact ft conversions are applied here. The friction / elevation
// coupling remains Beggs-Brill's (the G4 architecture replaces ONLY the holdup
// block) - that boundary is stated, not papered over.
double griffithBranchHoldup(double vsl, double vsg, double lambda,
                            double rhoL, double sigma, double d)
{
    if (!(vsg > 0.0) || !(vsl > 0.0)) return -1.0;
    const double vm = vsl + vsg;
    const double ft = 3.28083989501312;
    const double vmFt = vm * ft, dFt = d * ft, vsgFt = vsg * ft;
    const double gasContent = vsg / vm;
    const double lb = std::max(1.071 - 0.2218 * vmFt * vmFt / dFt, 0.13);
    if (gasContent < lb)
    {
        const double vs = 0.8; // ft/s, Griffith & Wallis bubble slip velocity
        const double r = vmFt / vs;
        const double disc = (1.0 + r) * (1.0 + r) - 4.0 * vsgFt / vs;
        if (!(disc > 0.0)) return lambda;
        const double hg = 0.5 * ((1.0 + r) - std::sqrt(disc));
        return std::min(std::max(1.0 - hg, lambda), 1.0);
    }
    // the Duns-Ros liquid / gas velocity groups in the published field units
    const double rhoLb = rhoL / 16.0184634;
    const double sigDyn = sigma * 1000.0;
    const double nlv = 1.938 * vsl * ft * std::pow(rhoLb / sigDyn, 0.25);
    const double ngv = 1.938 * vsgFt * std::pow(rhoLb / sigDyn, 0.25);
    const double lm = 75.0 + 84.0 * std::pow(nlv, 0.75);
    if (ngv > lm) return lambda; // mist: Duns-Ros Region III no-slip
    return -1.0;                 // the middle chart prices everything else
}

// 5.143 (G4) law 2: the Duns & Ros liquid holdup region skeleton (API
// Bulletin 34, Vol I, Section C; Duns & Ros, BRP 1963). PROVENANCE WARNING:
// this is a transcription of the PUBLISHED SKELETON - the no-slip multiplier
// RL1 = 1 + 0.3 (Vsl + Vsg) below the L1 boundary, the linear blend to the
// no-slip value across the L1..L2 band, no-slip above L2 - and it has NOT
// been re-validated against the Bulletin's worked examples. The regression
// checker re-derives the SAME formula, so it proves the code matches the
// transcription, not the transcription matches the API. Treat numbers from
// this law as engineering estimates until the Bulletin tables are anchored.
// The Bulletin is written in field units (cp, lb/ft3, dynes/cm, ft/s, ft);
// the conversions below are exact, and the dimensionless groups NL, NLV, ND
// are the published ones.
// 5.269 (batch I3): variant 3 (noRl1) prices Region I with the bare no-slip
// content instead of the 1 + 0.3 (v_sl + v_sg) multiplier skeleton. Default
// false keeps every existing number bit for bit.
DunsRosPattern dunsRosPatternImpl(double vsl, double vsg, double lambda,
                                  double rhoL, double muL, double sigma,
                                  double d)
{
    DunsRosPattern p;
    if (!(vsg > 0.0) || !(vsl > 0.0)) return p;
    const double muCp = muL * 1000.0;
    const double rhoLb = rhoL / 16.0184634;
    const double sigDyn = sigma * 1000.0;
    const double ft = 3.28083989501312;
    const double vslFt = vsl * ft;
    const double vsgFt = vsg * ft;
    const double dFt = d * ft;
    const double nl = 0.15726 * muCp
                    / std::pow(rhoLb * sigDyn * sigDyn * sigDyn, 0.25);
    const double nlv = 1.938 * vslFt * std::pow(rhoLb / sigDyn, 0.25);
    const double nd = 120.872 * dFt * std::sqrt(rhoLb / sigDyn);
    p.l1 = 13.2 * (1.0 - lambda);
    p.l2 = p.l1 + 0.42 * std::pow(nlv, 0.25) * std::pow(nl, 0.10)
                * std::pow(nd, 0.25);
    p.vslFt = vslFt;
    p.vsgFt = vsgFt;
    // The same three regions the holdup law below prices. This is a lifted
    // dispatch surface, not a second published map: the boundaries are the
    // Bulletin's own L1 / L2, copied exactly so no holdup branch drifts.
    p.regime = vsgFt < p.l1 ? 0 : (vsgFt <= p.l2 ? 1 : 2);
    return p;
}

double dunsRosHoldup(double vsl, double vsg, double lambda,
                    double rhoL, double muL, double sigma, double d,
                    bool noRl1 = false)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return 0.0; // no liquid: nothing to hold
    const DunsRosPattern pat = dunsRosPatternImpl(vsl, vsg, lambda, rhoL, muL,
                                                   sigma, d);
    const double rl1 = noRl1 ? 1.0
                             : 1.0 + 0.3 * (pat.vslFt + pat.vsgFt);
    double hl;
    if (pat.regime == 0)
        hl = lambda * rl1;
    else if (pat.regime == 1)
        hl = lambda * (rl1 + (pat.vsgFt - pat.l1)
                          / (pat.l2 - pat.l1) * (1.0 - rl1));
    else
        hl = lambda;
    return std::min(std::max(hl, 0.0), 1.0);
}

// 5.245 (P0): the Gray (1978, "Vertical Flow Correlation - Gas Wells", API
// 14B SSCSV sizing manual App. B; routinely cited as Gray 1974) vertical
// wet-gas skeleton. Gray's own flow-pattern map is the Govier-Radford-Dunn
// CHART. What this kernel carries is the two content laws the literature
// publishes in closed form plus one published pivot:
//   - non-mist (bubble/slug): the Aziz-Govier-Fogarasi (1972) law Gray
//     adopted verbatim,
//       H_L = 1 - v_sg/(1.2 v_m + V_b),  V_b = C sqrt(g D (rhoL-rhoG)/rhoL)
//       C = 0.345 [1 - exp(-0.029 N_v)] [1 - exp((3.37 - N_E)/m)]
//       N_v = sqrt(g D^3 (rhoL-rhoG) rhoL)/muL, N_E = g D^2 (rhoL-rhoG)/sigma
//       m = 10 (N_v >= 250), 69 N_v^-0.35 (18 < N_v < 250), 25 (N_v <= 18)
//   - mist: Gray's in-situ liquid fraction
//       E_L = 1 - [1 - exp(-2.314 [N1 (1 + 205/N2)]^N3)]/(R_v + 1)
//       N1 = rho_NS^2 v_m^2/(g sigma (rhoL-rhoG)), N2 = g D^2(rhoL-rhoG)/sigma
//       N3 = 0.0814 [1 - 0.0554 ln(1 + 730 R_v/(R_v+1))],  R_v = v_sl/v_sg
//   - the pivot: V_i = 5.99 sqrt(sigma (rhoL-rhoG)/(0.441 rhoG^2)), the
//     published froth-to-mist terminal velocity Gray used to cut the chart.
// PROVENANCE WARNING: the chart itself is not reproduced - only that one
// cutting line is; the friction term stays Beggs-Brill's S(y) (Gray's own
// gas-phase friction factor is not adopted); and the answer has NOT been
// checked against API 14B's 108-well set. Vertical upflow only; downhill
// segments fall back to the no-slip content.
double grayHoldup(double vsl, double vsg, double lambda, double rhoL,
                  double rhoG, double muL, double sigma, double d,
                  double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return 0.0; // no liquid: nothing to hold
    if (!(d > 0.0) || !(rhoL > 0.0) || !(sigma > 0.0)) return lambda;
    if (!(sinTheta > 0.0)) return lambda; // downhill: outside the law
    const double vm = vsl + vsg;
    const double dRho = std::max(rhoL - rhoG, 1e-9);
    const double g = 9.80665;

    // froth -> mist pivot (published terminal velocity, C_D = 0.441)
    const double vi = 5.99 * std::sqrt(sigma * dRho / (0.441 * rhoG * rhoG));
    if (!(vi > 0.0) || !std::isfinite(vi)) return lambda;
    if (vsg <= vi)
    {
        // Aziz-Govier-Fogarasi bubble / slug content
        const double nv = std::sqrt(g * d * d * d * dRho * rhoL)
                        / std::max(muL, 1e-12);
        const double ne = g * d * d * dRho / sigma;
        double m;
        if (nv >= 250.0) m = 10.0;
        else if (nv > 18.0) m = 69.0 * std::pow(nv, -0.35);
        else m = 25.0;
        const double c = 0.345 * (1.0 - std::exp(-0.029 * nv))
                       * (1.0 - std::exp((3.37 - ne) / m));
        const double vb = std::max(c, 0.0)
                        * std::sqrt(g * d * dRho / rhoL);
        const double den = 1.2 * vm + vb;
        if (!(den > 0.0)) return lambda;
        return 1.0 - vsg / den;
    }

    // Gray mist content
    const double rhoNs = rhoL * lambda + rhoG * (1.0 - lambda);
    const double rv = vsl / vsg;
    const double n1 = rhoNs * rhoNs * vm * vm / (g * sigma * dRho);
    const double n2 = g * d * d * dRho / sigma;
    const double n3 = 0.0814
        * (1.0 - 0.0554 * std::log(1.0 + 730.0 * rv / (rv + 1.0)));
    const double base = n1 * (1.0 + 205.0 / std::max(n2, 1e-9));
    double core;
    if (!(base > 0.0)) core = 0.0;
    else
    {
        const double lg = std::log(base);
        const double e = std::exp(-2.314 * std::exp(n3 * lg));
        core = 1.0 - e;
    }
    core = std::min(std::max(core, 0.0), 1.0);
    return 1.0 - core / (rv + 1.0);
}

// 5.247 (P0): the Ansari (1994) upstream mechanistic skeleton - bubble and
// slug closed on published closures, annular declared out of scope.
//   - bubble: the drift-flux content
//       H_L = 1 - v_sg/(C0 v_m + v_b),  C0 = 1.2 (vertical),
//       v_b = 1.53 [sigma g (rhoL - rhoG)/rhoL^2]^(1/4)  (Harmathy 1960,
//       the drift velocity of a dispersed bubble);
//     the pattern gives way to slug once that content's void fraction
//     passes alpha = 0.25, Taitel's critical gas fraction (small bubbles
//     coalesce into Taylor bubbles above it).
//   - slug: the unit-cell balance
//       E_L = [E_s V_t + V_gdb (1 - E_s) - v_sg]/V_t
//     with E_s = 1/[1 + (v_m/8.66)^1.39], bounded to [0.48, 1] (Gregory,
//     Scott & Shoham 1978), V_t = C0 v_m + v_TB and
//     v_TB = 0.35 sqrt(g D (rhoL - rhoG)/rhoL) (Bendiksen 1984, vertical),
//     V_gdb = C0 v_m + v_b E_s^0.1 (Ansari's dispersed-bubble velocity in
//     the slug body);
//   - annular: OUT OF SCOPE this increment. The published Ansari annular
//     branch needs a film-thickness / entrainment triangle (Wallis drag on
//     the core, film shear at the wall) whose closure constants this
//     kernel has not verified against the paper, so the segment falls back
//     to the no-slip content - the same declaration Duns-Ros's Region III
//     and Orkiszewski's mist branch already carry. The cut is the published
//     churn-to-annular gas velocity v_sg = 3.1 [sigma g (rhoL-rhoG)/rhoG^2]^0.25.
// PROVENANCE WARNING: the four-regime map itself is a text-book composite -
// bubble/slug genuinely come from the paper's closures, the annular cut is
// the Kaya-Sarica-Brill boundary, and the annular CONTENT is not the paper's.
// Friction stays the caller's Beggs-Brill S(y). Vertical upflow only; the
// result has NOT been checked against the paper's 1,712-well data bank.
double ansariHoldup(double vsl, double vsg, double lambda, double rhoL,
                    double rhoG, double sigma, double d, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0) || !(rhoG > 0.0) || !(sigma > 0.0))
        return lambda;
    if (!(sinTheta > 0.0)) return lambda;      // downhill: outside the law
    const double g = 9.80665;
    const double vm = vsl + vsg;
    const double dRho = std::max(rhoL - rhoG, 1e-9);

    // churn -> annular cut (published); content out of scope -> no-slip
    const double vAnn = 3.1 * std::pow(sigma * g * dRho / (rhoG * rhoG), 0.25);
    if (vAnn > 0.0 && std::isfinite(vAnn) && vsg > vAnn) return lambda;

    const double c0 = 1.2;
    const double vb = 1.53 * std::pow(sigma * g * dRho / (rhoL * rhoL), 0.25);
    // bubble branch: drift flux, void fraction
    const double den = c0 * vm + vb;
    double hl = den > 0.0 ? 1.0 - vsg / den : lambda;
    if (hl < 0.75)                  // alpha > 0.25 -> the slug unit cell
    {
        const double vTB = 0.35 * std::sqrt(g * d * dRho / rhoL);
        double es = 1.0 / (1.0 + std::pow(vm / 8.66, 1.39));
        es = std::min(std::max(es, 0.48), 1.0);
        const double vt = c0 * vm + vTB;
        const double vGdb = c0 * vm + vb * std::pow(es, 0.1);
        if (vt > 0.0)
            hl = (es * vt + vGdb * (1.0 - es) - vsg) / vt;
    }
    if (!std::isfinite(hl)) return lambda;
    return std::min(std::max(hl, 0.0), 1.0);
}

// 5.155 (G4 family): the OLGAS-steady liquid holdup - a transcription of the
// PUBLISHED MECHANISTIC SKELETON of the steady OLGA family (the Taitel-Dukler
// regime-dispatched steady mechanistic holdup, Taitel & Dukler, AIChE J. 22:47,
// 1976, in the lineage of the unified steady models), NOT the proprietary
// OLGA/PIPESIM model. PROVENANCE WARNING: this skeleton has NOT been
// re-validated against OLGA-steady or PIPESIM output. The regression checker
// re-derives the SAME formula, so it proves the code matches the
// transcription, not the transcription matches OLGA. Treat numbers from this
// law as engineering estimates, exactly as 5.143 declares for Duns-Ros.
// The dispatch reads the SELECTED map's own verdict (which may now be the
// Taitel-Dukler map through `flowPatternMap`) and replaces only the
// horizontal + inclination holdup block:
//   - intermittent (the map's plug/slug band): the section-average is the
//     slug-body content weighted by the distance to the Taitel-Dukler
//     intermittent -> dispersed locus, HL = beta*HLS + (1-beta)*HLTB with the
//     DECLARED simplifications HLS = 1 (the slug body is a full liquid column;
//     the dynamic 1 - rhoL/rhoS correction is dropped) and HLTB = lambda (the
//     train between slugs carries its liquid at the no-slip content). beta is
//     read off the published locus U*GS = 3.1 sqrt(101 - 50 U*SL) on the
//     dimensionless velocities U*G = U_GS sqrt(rho_G / (g D (rhoL - rhoG)))
//     (and liquid analogue): deep in the band (low gas) beta -> 1, at the
//     locus beta -> 0, and the locus pinches to zero gas velocity at
//     U*SL = 2.02, beyond which the blend is fully dispersed-weighted;
//   - segregated (stratified): the no-slip circular-segment geometry of the
//     horizontal bore (the interface LEVEL whose segment area equals lambda,
//     inverted from the closed-form segment area) taken as the holdup proxy,
//     times the DECLARED inclination gravity factor (1 + sin theta): uphill
//     backs liquid up, downhill drains it;
//   - distributed (dispersed bubble / mist): homogeneous no-slip plus the
//     Zuber-Findlay / Zuber-Hill drift correction, HL = 1 - vsg/(C0 vm) with
//     the published bubbly distribution parameter C0 = 1.2 and zero drift
//     velocity (declared engineering transcription), floored at lambda;
//   - the map's transition band blends segregated and intermittent with the
//     map's own published weight, mirroring Beggs-Brill's blend structure.
double segmentAreaFraction(double level)
{
    // area fraction below the depth level*D of a circular bore (closed form)
    const double x = std::min(std::max(level, 0.0), 1.0);
    const double c = 1.0 - 2.0 * x;
    return (std::acos(c) - c * std::sqrt(std::max(4.0 * x * (1.0 - x), 0.0)))
           / M_PI;
}

double olgasSteadyHoldup(double vsl, double vsg, double lambda, double rhoL,
                         double rhoG, double d, double sinTheta, int regime,
                         double transitionWeight)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return 0.0; // no liquid: nothing to hold
    const double vm = vsl + vsg;
    const double drho = std::max(rhoL - rhoG, 1e-6);

    // segregated: invert the horizontal segment geometry for the level whose
    // area fraction equals lambda (f is monotone, 60 bisections land inside
    // any double the march can read)
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 60; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (segmentAreaFraction(mid) < lambda) lo = mid;
        else hi = mid;
    }
    const double hlSeg = std::clamp(0.5 * (lo + hi) * (1.0 + sinTheta),
                                    0.0, 1.0);

    // intermittent: Taitel-Dukler slug-content weight against the locus
    const double ugs = vsg * std::sqrt(rhoG / (kGravity * d * drho));
    const double usl = vsl * std::sqrt(rhoL / (kGravity * d * drho));
    const double ugsb = 3.1 * std::sqrt(std::max(101.0 - 50.0 * usl, 0.0));
    const double beta = ugsb > 0.0
        ? std::clamp(1.0 - ugs / ugsb, 0.0, 1.0)
        : 0.0;
    const double hlInt = std::clamp(beta + (1.0 - beta) * lambda, 0.0, 1.0);

    // distributed: Zuber-Hill family drift correction on the no-slip mix
    const double hlDist = std::clamp(1.0 - vsg / (1.2 * vm), lambda, 1.0);

    double hl;
    if (regime == 0) hl = hlSeg;
    else if (regime == 3) hl = hlDist;
    else if (regime == 2) hl = hlInt;
    else hl = transitionWeight * hlSeg + (1.0 - transitionWeight) * hlInt;
    return std::min(std::max(hl, 0.0), 1.0);
}

} // namespace

// The public surface declared in BeggsBrill.h is a thin wrapper over the
// internal Duns-Ros boundary evaluation so the holdup law and the standalone
// map axis share ONE set of L1/L2 numbers and cannot drift apart.
DunsRosPattern dunsRosPattern(double vsl, double vsg, double lambda,
                              double rhoL, double muL, double sigma, double d)
{
    return dunsRosPatternImpl(vsl, vsg, lambda, rhoL, muL, sigma, d);
}

// 5.144 (G6): the one thermal segment step, defined here so the black-oil
// march and the pvt-table march (network.cpp) share it and cannot drift.
double steadyThermalAdvance(const SteadyThermal& th, double t,
                            double pOld, double pNew, int segment,
                            double ds, double sinTheta, double massRate)
{
    // 5.189: the EOS coefficient, when the fluid can price it, is taken at
    // the segment INLET state - the same state the explicit march is holding.
    const double jt = th.jtOfState ? (*th.jtOfState)(t, pOld) : th.jouleThomson;
    t += jt * (pNew - pOld);
    const double u = th.segmentU ? (*th.segmentU)[segment]
                                 : th.wallHeatTransfer;
    if (u > 0.0 && massRate > 0.0)
    {
        const double depth = -(segment + 0.5) * sinTheta * ds;
        const double tw = th.wallModel == 1
            ? th.surfaceTemperature + th.geothermalGradient * depth
            : th.wallTemperature;
        t = tw + (t - tw) * std::exp(-u * ds / (massRate * th.heatCapacity));
    }
    // 5.476 (OLGA-keys / WALL group): the distributed electric wall source,
    // a per-unit-length power booked on the same m c_p dT = Q the wall
    // relaxation integrates. It sits after the wall relaxation and before any
    // point heat exchanger, the fixed order the checker replays. Zero leaves
    // the march 5.144 bit for bit.
    if (th.powerPerLength > 0.0 && massRate > 0.0 && th.heatCapacity > 0.0)
        t += th.powerPerLength * ds / (massRate * th.heatCapacity);
    // 5.299 (G6e): the heat exchanger duty, a point source on this segment.
    // It needs a convective stream (massRate > 0) and a c_p to convert the
    // booked watts into a temperature step, exactly like the wall term. A
    // controlled card books its signed capacity directly; a setpoint card
    // takes the duty that reaches the target, capped by the capacity's sign
    // and magnitude (capacity == 0 leaves the target unbounded). With no
    // exchangers declared this loop is skipped and the march is 5.144 bit
    // for bit.
    if (th.exchangers && massRate > 0.0 && th.heatCapacity > 0.0)
    {
        for (const HeatExchangerSpec& hx : *th.exchangers)
        {
            if (hx.segment != segment) continue;
            double duty;
            if (hx.controlled)
            {
                duty = hx.capacity;
            }
            else
            {
                duty = massRate * th.heatCapacity * (hx.setpoint - t);
                if (hx.capacity > 0.0)
                {
                    if (duty > hx.capacity) duty = hx.capacity;
                    if (duty < 0.0) duty = 0.0; // a heating card cannot cool
                }
                else if (hx.capacity < 0.0)
                {
                    if (duty < hx.capacity) duty = hx.capacity;
                    if (duty > 0.0) duty = 0.0; // a cooling card cannot heat
                }
            }
            t += duty / (massRate * th.heatCapacity);
        }
    }
    return t;
}

// Mukherjee & Brill (1985) inclined flow-pattern map, the published transition
// equations restated in Brill & Mukherjee (1999):
//   (4.130) N_gv,SM = 10^(1.401 - 2.694 N_L + 0.521 N_lv^0.329)   slug / annular-mist
//   (4.128) N_lv,BS = 10^(log10 N_gv + 0.940 + 0.074 sin t
//                         - 0.855 sin^2 t + 3.695 N_L)              upflow bubble / slug
//   (4.131) N_gv,BS = 10^(0.431 - 3.003 N_L - 1.138 log10(N_lv) sin t
//                         - 0.429 log10(N_lv)^2 sin t + 1.132 sin t) downflow bubble / slug
//   (4.133) N_lv,ST = 10^(0.321 - 0.017 N_gv - 4.267 sin t - 2.972 N_L
//                         - 0.033 log10(N_gv)^2 - 3.925 sin^2 t)     downflow stratified
// N_gv > N_gv,SM is annular; otherwise uphill is bubble above N_lv,BS and slug
// below it; downhill splits at |t| = 30 deg (steeper: bubble below N_gv,BS,
// else slug / stratified on N_lv,ST; shallower: stratified below N_lv,ST, else
// slug / bubble on N_gv,BS). VERIFIED against the book's worked example
// (vsG 3.86 ft/s, vsL 3.97 ft/s, rhoL 47.61 lb/ft3, muL 0.97 cP, sigma 8.41
// dyn/cm, 90 deg): N_lv 11.87, N_gv 11.54, N_gv,SM 350.8, N_lv,BS 18.40,
// N_L 0.0118 -- the five values the book prints.
// PROVENANCE NOTE:the vendor model carries 1.400575 / 0.521084
// for the two leading coefficients of (4.130) (which give 350.55 on the same
// example), i.e. the vendor kept more digits than the book prints; this kernel
// uses the book's printed values because they are the ones a reader can check.
MukherjeeBrillPattern mukherjeeBrillPattern(double vsl, double vsg, double rhoL,
                                            double sigma, double muL,
                                            double theta)
{
    MukherjeeBrillPattern p;
    if (!(vsg > 0.0) || !(vsl > 0.0) || !(rhoL > 0.0) || !(sigma > 0.0)
        || !(muL > 0.0))
        return p; // no two-phase content: the declared slug default
    const double lv = std::pow(rhoL / (kGravity * sigma), 0.25);
    p.nlv = vsl * lv;
    p.ngv = vsg * lv;
    p.nl = muL * std::pow(kGravity / (rhoL * sigma * sigma * sigma), 0.25);
    const double s = std::sin(theta);
    const double lgNlv = std::log10(p.nlv);
    const double lgNgv = std::log10(p.ngv);
    p.ngvSm = std::pow(10.0, 1.401 - 2.694 * p.nl
                              + 0.521 * std::pow(p.nlv, 0.329));
    p.nlvBsUp = std::pow(10.0, lgNgv + 0.940 + 0.074 * s
                                - 0.855 * s * s + 3.695 * p.nl);
    p.ngvBs = std::pow(10.0, 0.431 - 3.003 * p.nl - 1.138 * lgNlv * s
                              - 0.429 * lgNlv * lgNlv * s + 1.132 * s);
    p.nlvSt = std::pow(10.0, 0.321 - 0.017 * p.ngv - 4.267 * s - 2.972 * p.nl
                              - 0.033 * lgNgv * lgNgv - 3.925 * s * s);
    if (p.ngv > p.ngvSm)
        p.regime = 1; // annular / mist
    else if (theta > 0.0)
        p.regime = p.nlv > p.nlvBsUp ? 3 : 2;
    else if (std::abs(theta) > 30.0 * M_PI / 180.0)
        p.regime = p.ngv > p.ngvBs ? (p.nlv > p.nlvSt ? 2 : 0) : 3;
    else
        p.regime = p.nlv > p.nlvSt ? (p.ngv > p.ngvBs ? 2 : 3) : 0;
    return p;
}

// Govier & Aziz (1972) vertical flow-pattern chart, following the vendor's
// `the GA chart routine` branch order, an exact match for
// the published transition lines: N1 = 0.51 (100 Ny)^0.172 (bubble/slug),
// N2 = 8.6 + 3.8 Ny (slug/froth), N3 = 70 (100 Ny)^-0.152 (froth/mist), with
// the chart's Ny >= 4 cut taking slug straight to mist at Nx = 26.5. Ny is the
// liquid velocity number; Nx additionally carries (rho_g/0.0764)^0.33. All
// field-unit conversions are exact. The 13 numeric constants below follow
// the vendor's implementation:
// the vendor uses 0.33 / 1.154 where the paper prints 1/3 / 72/62.4.
GovierAzizPattern govierAzizPattern(double vsl, double vsg, double rhoL,
                                    double rhoG, double sigma)
{
    GovierAzizPattern p;
    if (!(vsg > 0.0) || !(vsl > 0.0) || !(rhoL > 0.0) || !(rhoG > 0.0)
        || !(sigma > 0.0))
        return p; // no two-phase content: the declared bubble default
    const double ft = 3.28083989501312;
    const double rhoLb = rhoL / 16.0184634;
    const double rhoGb = rhoG / 16.0184634;
    const double sigDyn = sigma * 1000.0;
    const double group = std::pow(1.154 * rhoLb / sigDyn, 0.25);
    p.nlv = vsl * ft * group;
    p.ngv = vsg * ft * std::pow(rhoGb / 0.0764, 0.33) * group;
    p.n1 = 0.51 * std::pow(100.0 * p.nlv, 0.172);
    p.n2 = 8.6 + 3.8 * p.nlv;
    p.n3 = 70.0 * std::pow(100.0 * p.nlv, -0.152);
    if (p.ngv < p.n1)
        p.regime = 0; // bubble
    else if (p.nlv >= 4.0)
        p.regime = p.ngv < 26.5 ? 1 : 3; // slug, or annular-mist
    else
        p.regime = p.ngv < p.n2 ? 1 : (p.ngv < p.n3 ? 2 : 3);
    return p;
}

// 5.241 (P0): Mukherjee & Brill (1983) inclined-pipe liquid holdup, the
// published single correlation for all flow regimes:
//   H_L = exp[(C1 + C2 sin t + C3 sin^2 t + C4 N_mu^2)
//             (N_gv^C5 / N_lv^C6)]
// with the dimensionless groups N_lv = v_sl (rho_L/(g sigma))^1/4,
// N_gv = v_sg (rho_L/(g sigma))^1/4 and N_mu = mu_L (g/(rho_L sigma^3))^1/4
// (all SI; the groups are dimensionless so no field-unit conversion enters),
// and the three coefficient sets of the published table (Table E-2, after
// Mukherjee and Brill 1983, in Nodal Analysis of Oil and Gas Production
// Systems). VERIFIED against the Brill & Mukherjee (1999) worked example
// (vsG 3.86 ft/s, vsL 3.97 ft/s, 6-in bore, 90 deg, air-kerosene,
// p 1700 psia): this law returns H_L = 0.560, the book's published value.
// The third published set, "downhill stratified" (C1..C6 = -1.330282,
// 4.808139, 4.171584, 56.262268, 0.079951, 0.504887), is selected ONLY when
// the caller hands in the Mukherjee-Brill map's stratified verdict (regime 0)
// through `mbRegime`. With mbRegime < 0 (the default, and every pre-map path)
// a downhill segment is priced with the "other downhill" set exactly as
// before, so the declared simplification stays bit for bit until the case
// declares `flowPatternMap mukherjeeBrill`. The result is bounded below by
// the no-slip content lambda and above by 1.
double mukherjeeBrillHoldup(double vsl, double vsg, double lambda, double rhoL,
                            double sigma, double muL, double theta,
                            int mbRegime = -1)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return lambda;
    if (!(sigma > 0.0) || !(rhoL > 0.0)) return lambda;
    const double lv = std::pow(rhoL / (kGravity * sigma), 0.25);
    const double nl = vsl * lv;
    const double ng = vsg * lv;
    const double nmu =
        muL * std::pow(kGravity / (rhoL * sigma * sigma * sigma), 0.25);
    const double s = std::sin(theta);
    double c1, c2, c3, c4, c5, c6;
    if (theta >= 0.0)
    {
        // uphill or horizontal
        c1 = -0.380113; c2 = 0.129875; c3 = -0.119788;
        c4 = 2.343227;  c5 = 0.475686; c6 = 0.288657;
    }
    else if (mbRegime == 0)
    {
        // downhill STRATIFIED: the third published set, reachable only with
        // the Mukherjee-Brill map declared (see the note above)
        c1 = -1.330282; c2 = 4.808139; c3 = 4.171584;
        c4 = 56.262268; c5 = 0.079951; c6 = 0.504887;
    }
    else
    {
        // other downhill (see the declared simplification above)
        c1 = -0.516644; c2 = 0.789805; c3 = 0.551627;
        c4 = 15.519214; c5 = 0.371771; c6 = 0.393952;
    }
    const double base = c1 + c2 * s + c3 * s * s + c4 * nmu * nmu;
    double exponent = base * std::pow(ng, c5) / std::pow(nl, c6);
    // the exponential is monotone; clamp the exponent so a pathological
    // group ratio cannot overflow before the [lambda, 1] bound is applied
    exponent = std::min(std::max(exponent, -60.0), 60.0);
    const double h = std::exp(exponent);
    return std::min(std::max(h, lambda), 1.0);
}

// 5.241 (P0): the shared Martinelli parts of the LM-family friction methods:
// the liquid-alone gradient (dp/ds)_L and the published Martinelli parameter
// X = sqrt((dp/ds)_L / (dp/ds)_G), each phase priced alone at its own
// superficial velocity and its own Darcy-Colebrook factor. A single-phase
// stream has no X (xOut stays -1), so the caller returns the bare gradient.
double martinelliParts(const BeggsBrillIn& in, double& xOut)
{
    xOut = -1.0;
    if (!(in.vsl > 0.0) || !(in.vsg > 0.0)) return 0.0;
    if (!(in.muL > 0.0) || !(in.muG > 0.0)) return 0.0;
    const double rel = in.rhoL * in.vsl * in.diameter / in.muL;
    const double reg = in.rhoG * in.vsg * in.diameter / in.muG;
    const double fl =
        pvt::colebrookDarcyFriction(rel, in.roughness / in.diameter);
    const double fg =
        pvt::colebrookDarcyFriction(reg, in.roughness / in.diameter);
    const double dpl =
        fl * in.rhoL * in.vsl * in.vsl / (2.0 * in.diameter);
    const double dpg =
        fg * in.rhoG * in.vsg * in.vsg / (2.0 * in.diameter);
    if (!(dpg > 0.0) || !(dpl > 0.0)) return dpl;
    xOut = std::sqrt(dpl / dpg);
    return dpl;
}

// 5.241 (P0): the Lockhart-Martinelli / Chisholm two-phase FRICTION
// multiplier on the liquid-alone gradient:
//   phi_L^2 = 1 + C/X + 1/X^2
// uses C = 20 (both phases turbulent), 5 (both laminar), 12 (liquid laminar,
// gas turbulent) and 10 (liquid turbulent, gas laminar), the published four
// values. The two-phase frictional gradient is phi_L^2 times the liquid-alone
// gradient. A single-phase stream has no X (the other gradient is zero), so
// the caller's no-phase branch returns the bare liquid gradient.
double lockhartMartinelliFriction(const BeggsBrillIn& in)
{
    if (!(in.vsl > 0.0) || !(in.vsg > 0.0)) return 0.0;
    if (!(in.muL > 0.0) || !(in.muG > 0.0)) return 0.0;
    const double rel = in.rhoL * in.vsl * in.diameter / in.muL;
    const double reg = in.rhoG * in.vsg * in.diameter / in.muG;
    double x = -1.0;
    const double dpl = martinelliParts(in, x);
    if (!(x > 0.0)) return dpl;
    const bool lamL = rel < 2300.0;
    const bool lamG = reg < 2300.0;
    const double c = (lamL && lamG) ? 5.0
                   : (!lamL && !lamG) ? 20.0
                   : (lamL ? 12.0 : 10.0);
    const double phi2 = 1.0 + c / x + 1.0 / (x * x);
    return phi2 * dpl;
}

// 5.266 (batch I3): the two horizontal Lockhart-Martinelli-FAMILY friction
// multipliers that ride the code-5 architecture (holdup = the declared no-slip
// content, the friction term priced by phi_L^2 (dp/ds)_L):
//   oliemans:           phi_L^2 = (1 + 0.28 X^-0.71)^2
//   baxendellThompson:  phi_L^2 =  1 + 0.28 X^-0.71
// X is the same Martinelli parameter as above. Closed-form anchors: X = 1
// gives 1.6384 / 1.28 exactly, and X -> infinity gives 1 (the multiplier
// degenerates to the bare liquid gradient).
double oliemansFriction(const BeggsBrillIn& in)
{
    double x = -1.0;
    const double dpl = martinelliParts(in, x);
    if (!(x > 0.0)) return dpl;
    const double phi = 1.0 + 0.28 * std::pow(x, -0.71);
    return phi * phi * dpl;
}

double baxendellThompsonFriction(const BeggsBrillIn& in)
{
    double x = -1.0;
    const double dpl = martinelliParts(in, x);
    if (!(x > 0.0)) return dpl;
    return (1.0 + 0.28 * std::pow(x, -0.71)) * dpl;
}

// 5.242 (P0): the Orkiszewski (1967) VERTICAL-pipe regime-dispatched holdup,
// transcribed along the published TEXTBOOK FORMULA path. The paper's own
// slug answer reads C1 / C2 off two CHARTS and iterates them by hand; the
// textbook publishes an explicit FORMULA substitute for the slug slip
// velocity, and that substitute is what this kernel carries:
//   - regime boundaries: N_gv against L_B = max(1.071 - 0.2218 vm^2/D, 0.13)
//     (bubble), L_S = 50 + 36 N_LV (slug) and L_M = 75 + 84 N_LV^0.75
//     (transition), mist above L_M - the Duns-Ros groups in published field
//     units;
//   - bubble: Griffith-Wallis H_g = 0.5[(1+vm/vs) - sqrt((1+vm/vs)^2 -
//     4 vsg/vs)] with v_s = 0.8 ft/s, the published bubble slip velocity;
//   - slug: v_s = (k + 8.74e-6 N_Re) sqrt(g D) with k = 0.546 below
//     N_Re = 3000 and k = 0.350 above N_Re = 8000, and the holdup inverted
//     from the slip definition v_s = vsg/(1-HL) - vsl/HL (the quadratic
//     root), which is the textbook's own route around the C1/C2 charts;
//   - transition: the published linear blend of the slug and mist answers,
//     weighted by (N_gv - L_S)/(L_M - L_S);
//   - mist: the Duns-Ros Region-III no-slip content lambda.
// PROVENANCE WARNING: across 3000 < N_Re < 8000 the paper's answer is a
// chart trial-and-error and this kernel DECLARES a linear blend of the two
// published formula branches; the friction term stays Beggs-Brill's S(y)
// (Orkiszewski's continuous-phase friction factor is not adopted); and the
// result has NOT been checked against the paper's 148-well data. Treat the
// numbers as engineering estimates, exactly as Duns-Ros declares. Downhill
// segments are outside the law (vertical upflow only) and fall back to the
// no-slip content.
OrkiszewskiPattern orkiszewskiPattern(double vsl, double vsg, double d,
                                      double rhoL, double muL, double sigma,
                                      double sinTheta)
{
    OrkiszewskiPattern p;
    if (!(vsg > 0.0) || !(vsl > 0.0) || !(d > 0.0) || !(rhoL > 0.0)
        || !(muL > 0.0) || !(sigma > 0.0) || !(sinTheta > 0.0))
        return p;
    const double ft = 3.28083989501312;
    const double vslFt = vsl * ft;
    const double vsgFt = vsg * ft;
    const double vmFt = (vsl + vsg) * ft;
    const double dFt = d * ft;
    const double rhoLb = rhoL / 16.0184634;
    const double sigDyn = sigma * 1000.0;
    const double nlv = 1.938 * vslFt * std::pow(rhoLb / sigDyn, 0.25);
    const double ngv = 1.938 * vsgFt * std::pow(rhoLb / sigDyn, 0.25);
    p.lb = std::max(1.071 - 0.2218 * vmFt * vmFt / dFt, 0.13);
    p.ls = 50.0 + 36.0 * nlv;
    p.lm = 75.0 + 84.0 * std::pow(nlv, 0.75);
    p.ngv = ngv;
    p.vslFt = vslFt;
    p.vsgFt = vsgFt;
    p.vmFt = vmFt;
    p.dFt = dFt;
    p.regime = ngv < p.lb ? 0
             : ngv < p.ls ? 1
             : ngv < p.lm ? 2 : 3;
    return p;
}

double orkiszewskiHoldup(double vsl, double vsg, double lambda,
                         double rhoL, double muL, double sigma, double d,
                         double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0; // no gas: the column is all liquid
    if (!(vsl > 0.0)) return 0.0; // no liquid: nothing to hold
    if (!(d > 0.0) || !(rhoL > 0.0) || !(muL > 0.0) || !(sigma > 0.0))
        return lambda;
    if (!(sinTheta > 0.0)) return lambda; // downhill: outside the law

    const OrkiszewskiPattern pat = orkiszewskiPattern(vsl, vsg, d, rhoL, muL,
                                                      sigma, sinTheta);
    const double ft = 3.28083989501312;
    const double vm = vsl + vsg;

    auto bubble = [&]() -> double
    {
        const double vs = 0.8; // ft/s, Griffith & Wallis bubble slip velocity
        const double r = 1.0 + pat.vmFt / vs;
        const double disc = r * r - 4.0 * pat.vsgFt / vs;
        const double hg = 0.5 * (r - std::sqrt(std::max(disc, 0.0)));
        return 1.0 - hg;
    };
    auto slug = [&]() -> double
    {
        const double re = rhoL * vm * d / muL; // dimensionless, SI consistent
        const double gFt = 32.2;               // published formula is field unit
        // the two published branches, with the DECLARED linear blend across
        // the 3000 < N_Re < 8000 chart band (see the PROVENANCE note above)
        const double w = std::clamp((re - 3000.0) / 5000.0, 0.0, 1.0);
        const double k = 0.546 + w * (0.350 - 0.546);
        const double vsFt = (k + 8.74e-6 * re) * std::sqrt(gFt * pat.dFt);
        const double vsb = vsFt / ft;
        if (!(vsb > 1e-12)) return lambda;
        // invert v_s = vsg/(1-HL) - vsl/HL: the quadratic
        // vs HL^2 + (vm - vs) HL - vsl = 0, physical root HL = [-(vm-vs) +
        // sqrt((vm-vs)^2 + 4 vs vsl)] / (2 vs)
        const double b = vm - vsb;
        const double disc = b * b + 4.0 * vsb * vsl;
        return (std::sqrt(std::max(disc, 0.0)) - b) / (2.0 * vsb);
    };

    double hl;
    if (pat.regime == 0)
        hl = bubble();
    else if (pat.regime == 1)
        hl = slug();
    else if (pat.regime == 2)
    {
        const double w = (pat.ngv - pat.ls)
                       / std::max(pat.lm - pat.ls, 1e-12);
        hl = (1.0 - w) * slug() + w * lambda; // published linear blend
    }
    else
        hl = lambda; // mist: Duns-Ros Region-III no-slip
    return std::min(std::max(hl, lambda), 1.0);
}

// 5.264 (batch I3): the Taitel-Dukler (1976) horizontal regime map, public
// (see BeggsBrill.h for the declared curve set). SI inputs; the published
// single-phase gradients price X and Y with Darcy-Colebrook friction at each
// phase's own superficial velocity.
TaitelDuklerMap taitelDuklerPattern(double rhoL, double rhoG, double muL,
                                    double muG, double vsl, double vsg,
                                    double d, double roughness,
                                    double sinTheta)
{
    TaitelDuklerMap m;
    const double vm = vsl + vsg;
    if (!(vm > 0.0) || !(d > 0.0) || !(rhoL > 0.0) || !(rhoG > 0.0)
        || !(muL > 0.0) || !(muG > 0.0))
    {
        m.regime = 0;
        m.hOverD = vsg <= 0.0 ? 1.0 : 0.0;
        return m;
    }
    const double ed = roughness / d;
    const double rel = rhoL * vsl * d / muL;
    const double reg = rhoG * vsg * d / muG;
    const double fl = pvt::colebrookDarcyFriction(rel, ed);
    const double fg = pvt::colebrookDarcyFriction(reg, ed);
    const double dpl = fl * rhoL * vsl * vsl / (2.0 * d);
    const double dpg = fg * rhoG * vsg * vsg / (2.0 * d);
    const double drho = std::max(rhoL - rhoG, 1e-9);
    const double cosT = std::sqrt(std::max(1.0 - sinTheta * sinTheta, 1e-9));
    m.y2 = dpg / (kGravity * drho * cosT);
    m.x = (dpg > 0.0) ? std::sqrt(std::max(dpl, 0.0) / dpg) : 1e300;

    // the stratified equilibrium level h*/D (geometry closed form, D = 1):
    //   alpha = 2 acos(1 - 2h), A_L = (alpha - sin alpha)/8, S_L = alpha/2,
    //   S_i = sqrt(4h(1-h)), A = pi/4
    //   g(h) = (dp/dx)_LS [ S_L/4 - A_L ] - tau_i S_i,  tau_i = f_GS rhoG vG^2/8
    //   vG = vsg/(1 - A_L/A)
    // g(0+) > 0 and g(1-) -> -inf, so 80 bisections land the root.
    auto geom = [&](double h, double& aL, double& sL, double& si)
    {
        const double alpha = 2.0 * std::acos(std::min(std::max(1.0 - 2.0 * h, -1.0), 1.0));
        aL = (alpha - std::sin(alpha)) / 8.0;
        sL = alpha / 2.0;
        si = std::sqrt(std::max(4.0 * h * (1.0 - h), 0.0));
    };
    auto balance = [&](double h) -> double
    {
        double aL, sL, si;
        geom(h, aL, sL, si);
        const double frac = aL / (M_PI / 4.0);
        const double gap = std::max(1.0 - frac, 1e-12);
        const double vg = vsg / gap;
        const double taui = fg * rhoG * vg * vg / 8.0;
        return dpl * (sL / 4.0 - aL) - taui * si;
    };
    double lo = 1e-9, hi = 1.0 - 1e-9;
    if (balance(lo) <= 0.0) m.hOverD = 0.0;          // no stratified root: gas-full
    else if (balance(hi) >= 0.0) m.hOverD = 1.0;     // liquid-full
    else
    {
        for (int it = 0; it < 80; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            if (balance(mid) > 0.0) lo = mid;
            else hi = mid;
        }
        m.hOverD = 0.5 * (lo + hi);
    }
    const double hg = std::min(std::max(m.hOverD, 0.0), 1.0 - 1e-12);
    m.f2 = rhoG * vsg * vsg
         / (kGravity * d * drho * std::max((1.0 - hg) * (1.0 - hg), 1e-12));

    // the declared curve dispatch
    const double ft = 3.28083989501312;
    const double rhoGl = rhoG / 16.0184634;
    const bool mist = std::sqrt(std::max(rhoGl, 0.0)) * vsg * ft >= 15.0;
    if (mist) m.regime = 4;
    else if (m.hOverD >= 0.5)
        m.regime = (m.f2 * m.hOverD * (1.0 - m.hOverD) >= 1.0) ? 3 : 2;
    else
        m.regime = (m.f2 >= 4.0) ? 1 : 0;
    return m;
}

int taitelDuklerToBeggsBrillRegime(int tdRegime)
{
    // The two maps enumerate different physical patterns. Only the three
    // Beggs-Brill holdup laws (and the OLGAS-steady skeleton that dispatches
    // on the same set) can price a regime, so the TD verdict is TRANSLATED
    // into that set at the axis boundary and the original number is kept in
    // BeggsBrillOut::mapRegime. No threshold is invented here: this is a
    // relabelling, not a new correlation. An unexpected input falls back to
    // stratified -- the map's own default before any curve is evaluated.
    switch (tdRegime)
    {
    case 1: return 0; // wavy is the segregated family's upper branch
    case 2: return 2; // intermittent is the same physical slug/plug band
    case 3:           // dispersed bubble and annular-mist both fall in the
    case 4: return 3; // Beggs-Brill distributed family
    default: return 0;
    }
}

int flowPatternMapToBeggsBrillRegime(int map, int rawRegime)
{
    // Only the four Beggs-Brill regime laws can be priced by a holdup that
    // reads a map, so every independent map's verdict is RELABELLED into that
    // set here. This is a dispatch translation, never a new threshold; the
    // untranslated number stays in BeggsBrillOut::mapRegime.
    switch (map)
    {
    case FLOW_MAP_TD:
        return taitelDuklerToBeggsBrillRegime(rawRegime);
    case FLOW_MAP_DR:
        // Duns-Ros regions I/II are the bubble/slug family, III the annular /
        // dispersed family (the same no-slip fallback the holdup law uses).
        return rawRegime >= 2 ? 3 : 2;
    case FLOW_MAP_ORK:
        // bubble -> intermittent, slug -> intermittent, published transition
        // blend -> Beggs-Brill transition, mist -> distributed.
        return rawRegime == 3 ? 3 : (rawRegime == 2 ? 1 : 2);
    case FLOW_MAP_EATON:
        // stratified / transition / plug / slug / annular, in that order.
        {
            static const int bb[] = {0, 1, 2, 2, 3};
            return rawRegime >= 0 && rawRegime <= 4 ? bb[rawRegime] : 0;
        }
    case FLOW_MAP_MB:
        // Mukherjee-Brill stratified / annular / slug / bubble: stratified is
        // the segregated family, annular-mist and dispersed bubble both the
        // distributed family, slug the intermittent band.
        {
            static const int bb[] = {0, 3, 2, 3};
            return rawRegime >= 0 && rawRegime <= 3 ? bb[rawRegime] : 0;
        }
    case FLOW_MAP_GA:
        // Govier-Aziz bubble / slug are the intermittent family, froth the
        // transition band, annular-mist the distributed family.
        {
            static const int bb[] = {2, 2, 1, 3};
            return rawRegime >= 0 && rawRegime <= 3 ? bb[rawRegime] : 2;
        }
    default:
        return rawRegime; // the BB map already speaks the dispatch set
    }
}

const char* flowPatternMapRegimeName(int map, int rawRegime)
{
    static const char* bb[] = {"segregated", "transition", "intermittent",
                               "distributed"};
    static const char* td[] = {"stratified", "wavy", "intermittent",
                               "dispersed", "annular-mist"};
    static const char* dr[] = {"region1", "region2", "region3"};
    static const char* ork[] = {"bubble", "slug", "transition", "mist"};
    static const char* eaton[] = {"stratified", "transition", "plug", "slug",
                                  "annular"};
    static const char* mb[] = {"stratified", "annular", "slug", "bubble"};
    static const char* ga[] = {"bubble", "slug", "transition", "annular-mist"};
    const int n = map == FLOW_MAP_TD ? 5
                : map == FLOW_MAP_DR ? 3
                : map == FLOW_MAP_ORK ? 4
                : map == FLOW_MAP_EATON ? 5
                : map == FLOW_MAP_MB ? 4
                : map == FLOW_MAP_GA ? 4 : 4;
    if (rawRegime < 0 || rawRegime >= n) return "none";
    switch (map)
    {
    case FLOW_MAP_TD: return td[rawRegime];
    case FLOW_MAP_DR: return dr[rawRegime];
    case FLOW_MAP_ORK: return ork[rawRegime];
    case FLOW_MAP_EATON: return eaton[rawRegime];
    case FLOW_MAP_MB: return mb[rawRegime];
    case FLOW_MAP_GA: return ga[rawRegime];
    default: return bb[rawRegime];
    }
}

namespace
{

// 5.263 / 5.264 (batch I3): the shared Griffith-Wallis bubble content (the
// published H_g quadratic root, v_s = 0.8 ft/s), factored out of the
// hbGriffith arm so the zhang / eaton / griffithWallis bubble branches and
// the hagedornBrown+hbGriffith twin price it BIT-IDENTICALLY.
double griffithBubbleHoldup(double vsl, double vsg, double lambda)
{
    const double ft = 3.28083989501312;
    const double vmFt = (vsl + vsg) * ft;
    const double vsgFt = vsg * ft;
    const double vs = 0.8; // ft/s, the published bubble slip velocity
    const double r = 1.0 + vmFt / vs;
    const double disc = r * r - 4.0 * vsgFt / vs;
    if (!(disc > 0.0)) return lambda;
    const double hg = 0.5 * (r - std::sqrt(disc));
    return std::min(std::max(1.0 - hg, lambda), 1.0);
}

// 5.263 (batch I3): Zhang, Wang, Sarica & Brill (2003) unified steady model,
// the Taitel-Dukler map (5.264) dispatching the four content branches:
//   - stratified / wavy: the TD equilibrium level h*/D;
//   - intermittent: the slug-body content H_L = 1 - v_sg/(1.6 sqrt(g D drho/
//     rhoL) + 1.2 v_m) clamped to [lambda, 1] (the ZWS Taylor-bubble rise);
//   - dispersed: the Zuber-Findlay bubbly drift-flux H_L = 1 - v_sg/(1.2 v_m)
//     floored at lambda;
//   - annular-mist: the no-slip content (declared out of scope, the same
//     fallback Duns-Ros Region III / Orkiszewski mist / Ansari annular carry).
// PROVENANCE: the full ZWS model iterates a slug frequency, a film length and
// a entrained-fraction triangle; this kernel carries the published CONTENT
// branches on the published map dispatch, the friction stays Beggs-Brill's
// S(y), and the result has NOT been checked against the paper's data bank.
double zhangEtAlHoldup(double vsl, double vsg, double lambda, double rhoL,
                       double rhoG, double muL, double muG, double d,
                       double roughness, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    const TaitelDuklerMap m = taitelDuklerPattern(rhoL, rhoG, muL, muG,
                                                  vsl, vsg, d, roughness,
                                                  sinTheta);
    const double vm = vsl + vsg;
    const double drho = std::max(rhoL - rhoG, 1e-9);
    if (m.regime == 0 || m.regime == 1)
        return std::min(std::max(m.hOverD, 0.0), 1.0);
    if (m.regime == 2)
    {
        const double utb = 1.6 * std::sqrt(kGravity * d * drho / rhoL)
                         + 1.2 * vm;
        if (!(utb > 0.0)) return lambda;
        return std::clamp(1.0 - vsg / utb, lambda, 1.0);
    }
    if (m.regime == 3)
        return std::clamp(1.0 - vsg / (1.2 * vm), lambda, 1.0);
    return lambda; // annular-mist: declared no-slip
}

// 5.264 (batch I3): the Taitel-Dukler holdup - stratified / wavy carry the
// equilibrium level h*/D, intermittent carries the DECLARED blend
// beta H_LS + (1 - beta) lambda with beta = lambda (the slug fraction read as
// the no-slip content) and H_LS = 1 - v_sg/(1.6 sqrt(g D drho/rhoL) + 1.2 v_m),
// dispersed / annular-mist fall back to the no-slip content.
double taitelDuklerHoldup(double vsl, double vsg, double lambda, double rhoL,
                          double rhoG, double muL, double muG, double d,
                          double roughness, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    const TaitelDuklerMap m = taitelDuklerPattern(rhoL, rhoG, muL, muG,
                                                  vsl, vsg, d, roughness,
                                                  sinTheta);
    if (m.regime == 0 || m.regime == 1)
        return std::min(std::max(m.hOverD, 0.0), 1.0);
    if (m.regime == 2)
    {
        const double vm = vsl + vsg;
        const double drho = std::max(rhoL - rhoG, 1e-9);
        const double utb = 1.6 * std::sqrt(kGravity * d * drho / rhoL)
                         + 1.2 * vm;
        const double hls = utb > 0.0 ? 1.0 - vsg / utb : lambda;
        return std::clamp(lambda * hls + (1.0 - lambda) * lambda, lambda, 1.0);
    }
    return lambda;
}

// 5.265 (batch I3): Govier & Aziz (1972) vertical slug unit cell. `gaRegime`
// is the chart's own verdict when `flowPatternMap govierAziz` is declared;
// the annular-mist band takes the no-slip content, exactly as the Duns-Ros
// and Gray mist fallbacks do. With gaRegime < 0 (the default and every
// pre-map path) the unit-cell law is bit for bit unchanged.
double govierAzizHoldup(double vsl, double vsg, double lambda, double rhoL,
                        double rhoG, double d, double sinTheta,
                        int gaRegime = -1)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0) || !(sinTheta > 0.0)) return lambda;
    if (gaRegime == 3) return lambda; // annular-mist: published no-slip branch
    const double vm = vsl + vsg;
    const double drho = std::max(rhoL - rhoG, 1e-9);
    const double ub = 0.5 * std::sqrt(kGravity * d * drho / rhoL) + 1.2 * vm;
    if (!(ub > 0.0)) return lambda;
    return std::clamp(1.0 - vsg / ub, lambda, 1.0);
}

// 5.267 (batch I3): Dukler & Kagan (1972) vertical annular film. The film
// thickness delta* solves the declared balance
//   tau_i S_i = rhoL g A_f,  tau_i = f_i rhoG v_core^2 / 8,
//   f_i = 0.005 + 0.015/delta* (Wallis interface friction),
//   A_f = pi D^2 delta*(1-delta*) (exact annulus), S_i = pi D (1-2 delta*),
//   v_core = v_sg/(1 - 4 delta*(1-delta*)) (the core carries all the gas).
// g(0+) -> +inf, g(0.5-) -> rhoL g A_f < 0, so the root is unique; the
// content is H_L = A_f/A = 4 delta*(1-delta*) clamped to [lambda, 1]. Outside
// the annular cut (the published Wallis flooding form sqrt(rhoG) v_sg >= 15,
// field units) and outside vertical upflow the content is the no-slip lambda.
double duklerKaganHoldup(double vsl, double vsg, double lambda, double rhoL,
                         double rhoG, double d, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0) || !(rhoG > 0.0) || !(sinTheta > 0.0))
        return lambda;
    const double ft = 3.28083989501312;
    const double rhoGl = rhoG / 16.0184634;
    if (!(std::sqrt(rhoGl) * vsg * ft >= 15.0)) return lambda; // not annular
    auto resid = [&](double ds) -> double
    {
        const double af = ds * (1.0 - ds);              // A_f/(pi D^2)
        const double core = std::max(0.25 - af, 1e-12); // A_c/(pi D^2)... see kit
        const double vcore = vsg * 0.25 / core;         // A_c = pi D^2 core
        const double fi = 0.005 + 0.015 / ds;
        const double taui = fi * rhoG * vcore * vcore / 8.0;
        const double si = 1.0 - 2.0 * ds;               // S_i/(pi D)
        return taui * si - rhoL * kGravity * d * af;
    };
    double lo = 1e-9, hi = 0.5 - 1e-9;
    if (resid(lo) <= 0.0) return lambda;
    if (resid(hi) >= 0.0) return 1.0;
    for (int it = 0; it < 80; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (resid(mid) > 0.0) lo = mid;
        else hi = mid;
    }
    const double ds = 0.5 * (lo + hi);
    return std::clamp(4.0 * ds * (1.0 - ds), lambda, 1.0);
}

// 5.267 (batch I3): the Fan & Brill (1990) LINEAGE drift-flux asymptotic.
double fanBrillHoldup(double vsl, double vsg, double lambda, double rhoL,
                      double rhoG, double d, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0) || !(sinTheta > 0.0)) return lambda;
    const double vm = vsl + vsg;
    const double drho = std::max(rhoL - rhoG, 1e-9);
    const double vd = 0.35 * std::sqrt(kGravity * d * drho / rhoL);
    const double den = 1.2 * vm + vd;
    if (!(den > 0.0)) return lambda;
    return std::clamp(1.0 - vsg / den, lambda, 1.0);
}

// 5.268 (batch I3): Salama (2021) inclined Taylor-bubble content: the
// Govier-Aziz cell with the buoyancy drift scaled by sqrt(cos theta).
double salamaHoldup(double vsl, double vsg, double lambda, double rhoL,
                    double rhoG, double d, double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0)) return lambda;
    const double vm = vsl + vsg;
    const double drho = std::max(rhoL - rhoG, 1e-9);
    const double cosT = std::sqrt(std::max(1.0 - sinTheta * sinTheta, 0.0));
    const double ub = 0.5 * std::sqrt(kGravity * d * drho * cosT / rhoL)
                    + 1.2 * vm;
    if (!(ub > 0.0)) return lambda;
    return std::clamp(1.0 - vsg / ub, lambda, 1.0);
}

// 5.268 (batch I3): Eaton (1972) velocity-line horizontal map (published ft/s
// lines): annular v_sg >= 50; slug 1 <= v_sg < 50 & v_SL < 0.1; plug
// 1 <= v_sg < 50 & v_SL >= 0.1; stratified v_sg < 1 & v_SL < 0.1; transition
// v_sg < 1 & v_SL >= 0.1. Holdup: plug/slug carry the Griffith-Wallis bubble
// content (declared), the other three the no-slip content.
EatonPattern eatonPatternImpl(double vsl, double vsg)
{
    EatonPattern p;
    const double ft = 3.28083989501312;
    p.vslFt = vsl * ft;
    p.vsgFt = vsg * ft;
    p.regime = p.vsgFt >= 50.0 ? 4
             : p.vsgFt < 1.0 ? (p.vslFt < 0.1 ? 0 : 1)
             : (p.vslFt < 0.1 ? 3 : 2);
    return p;
}

double eatonHoldup(double vsl, double vsg, double lambda)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    const EatonPattern pat = eatonPatternImpl(vsl, vsg);
    if (pat.regime == 4) return lambda; // annular: no-slip (declared)
    if (pat.regime == 0 || pat.regime == 1)
        return lambda;                  // stratified / transition
    return griffithBubbleHoldup(vsl, vsg, lambda); // plug / slug
}

// 5.271 (batch I3): Griffith & Wallis (1961) bubble / slug / mist composite.
//   - bubble (gas content lambda_g < L_B): the published 0.8 ft/s bubble root
//     (the same helper the hbGriffith arm uses);
//   - slug: u_B = 0.5 sqrt(g D drho/rhoL) + 1.2 v_m, H_L = 1 - v_sg/u_B;
//   - mist (v_sg >= 5.99 sqrt(sigma drho/(0.441 rhoG^2)), the published
//     froth-to-mist terminal velocity): the no-slip content.
double griffithWallisHoldup(double vsl, double vsg, double lambda, double rhoL,
                            double rhoG, double sigma, double d,
                            double sinTheta)
{
    if (!(vsg > 0.0)) return 1.0;
    if (!(vsl > 0.0)) return 0.0;
    if (!(d > 0.0) || !(rhoL > 0.0) || !(sigma > 0.0) || !(sinTheta > 0.0))
        return lambda;
    const double ft = 3.28083989501312;
    const double vm = vsl + vsg;
    const double gasContent = vsg / vm;
    const double lb = std::max(1.071 - 0.2218 * vm * vm * ft / d, 0.13);
    if (gasContent < lb) return griffithBubbleHoldup(vsl, vsg, lambda);
    const double drho = std::max(rhoL - rhoG, 1e-9);
    const double vi = 5.99 * std::sqrt(sigma * drho / (0.441 * rhoG * rhoG));
    if (vi > 0.0 && std::isfinite(vi) && vsg >= vi) return lambda; // mist
    const double ub = 0.5 * std::sqrt(kGravity * d * drho / rhoL) + 1.2 * vm;
    if (!(ub > 0.0)) return lambda;
    return std::clamp(1.0 - vsg / ub, lambda, 1.0);
}

// P3 (batch-olga-driftflux): the TUFFP-steady drift-flux family, ported from
// the batch-1dsteady increment and renumbered to correlation 21 (the OLGAS-
// steady half of that commit already lives here as 5.155's independently
// transcribed skeleton). Like every member of the family it replaces ONLY
// the holdup block of the gradient: the flow-pattern map stays evaluated and
// reported, the friction multiplier S(y), the elevation and Ek terms and the
// 24-segment march read the same numbers. The closure is the Nicklin drift-
// flux fraction HL = 1 - lambda/(C0 + Vgj/vm) floored at the no-slip content
// and capped at 1 -- settling can only hold the column UP, never below it.
struct TuffpDriftFluxClosure
{
    int pattern = 0;
    double c0 = 1.0;   // distribution parameter
    double vgj = 0.0;  // drift (settling) velocity, m/s
};

double tuffpDriftFluxHoldup(double lambda, double vm,
                            const TuffpDriftFluxClosure& d)
{
    const double alpha = lambda / (d.c0 + d.vgj / vm);
    const double hl = 1.0 - alpha;
    return std::min(std::max(hl, 1.0 - lambda), 1.0);
}

double tuffpRiseVelocityScale(double rhoL, double rhoG, double sigma, double d)
{
    const double dr = std::max(rhoL - rhoG, 0.0);
    return std::sqrt(kGravity * d * dr / std::max(rhoL, 1e-9));
}

// TUFFP-steady: the Tait-Duckler unified two-fluid steady closure. Vertical
// transitions on the published loci: bubbly -> slug when
// vsg > 0.2 (g sigma dRho / rhoL^2)^{1/4}; slug -> annular-mist at the
// flooding point vsg (rhoG / (g sigma dRho))^{1/4} >= 3.1. Horizontal /
// deviated: stratified below mixture Froude 0.3, intermittent below 1,
// dispersed above.
TuffpDriftFluxClosure tuffpSteadyClosure(double vsl, double vsg, double vm,
                                         double lambda, double rhoL,
                                         double rhoG, double sigma, double d,
                                         double angleDeg)
{
    TuffpDriftFluxClosure c;
    const double sg = std::max(sigma, 1e-6);
    const double dr = std::max(rhoL - rhoG, 1e-9);
    const double u = tuffpRiseVelocityScale(rhoL, rhoG, sg, d);
    if (std::abs(angleDeg) >= 45.0)
    {
        const double vbs = 0.2 * std::pow(kGravity * sg * dr
                                          / (rhoL * rhoL), 0.25);
        const double vsgStar = vsg * std::pow(rhoG / (kGravity * sg * dr),
                                              0.25);
        if (vsg < vbs)
        {
            // bubbly: discrete rises at the Tait-Duckler bubbly velocity
            c.pattern = 0; c.c0 = 1.2;
            c.vgj = 1.53 * std::pow(kGravity * sg * dr
                                    / (rhoG * rhoG), 0.25);
        }
        else if (vsgStar < 3.1)
        {
            c.pattern = 1; c.c0 = 1.2; c.vgj = 0.35 * u;
        }
        else
        {
            // annular-mist past flooding: no relative settling left
            c.pattern = 2; c.c0 = 1.0; c.vgj = 0.0;
        }
    }
    else
    {
        const double fr = vm / std::sqrt(kGravity * d);
        if (fr < 0.3)
        {
            c.pattern = 3; c.c0 = 1.0;
            c.vgj = 0.25 * u * std::cos(angleDeg * M_PI / 180.0);
        }
        else if (fr < 1.0)
        {
            c.pattern = 4; c.c0 = 1.2; c.vgj = 0.35 * u;
        }
        else
        {
            c.pattern = 5; c.c0 = 1.0; c.vgj = 0.0;
        }
    }
    (void)vsl; (void)lambda;
    return c;
}

// PIPESIM batch 4 (correlation 23 = dukler): the vendor's DUKHL holdup,
// re-derived VERBATIM from the
// digitized chart (the 11 G breakpoints, the 10 x 8
// (lambdaL, HL) node curves, the group constant
// 1488, the 0.01 relative tolerance). The chart
// is indexed by the DIMENSIONAL group G = 1488 * VM * Qtot * bracket / rho_ns
// (VM ft/s, Qtot ft3/s - PIPESIM's internal field units, which the 1488
// binds), bracket = lambdaL^2 rhoL / HL + (1 - lambdaL)^2 rhoG / (1 - HL) and
// rho_ns = lambdaL rhoL + (1 - lambdaL) rhoG, so bracket / rho_ns is the only
// dimensionless part and the density units cancel. The vendor's fixed point
// HL <- chart(G, lambdaL) starts at HL = lambdaL, interpolates log-log on
// lambdaL inside a curve and linearly in ln G between curves, and clamps the
// converged answer from below at lambdaL. BOUNDARY: the vendor's the vendor friction routine
// friction ratio ((0.5 G^-0.32 + 0.0056) * rational(-ln lambdaL))
// is NOT adopted here;
// like families 4 / 6 / 7 / 8 the correlation replaces the holdup block only
// and the gradient keeps the kernel's S(y) friction + in-situ elevation
// architecture, because the vendor's elevation term reads a runtime-built
// Flanigan table (flagr8) whose per-case values are not
// reproducible from the published model.
struct DukhlCurve
{
    double lam[8];
    double hl[8];
};

// curves 1..10 of the vendor chart (G = 100 .. 2e5); curve 11 (G >= 1e7) is
// the no-slip identity and is priced separately.
const DukhlCurve kDukhlCurves[10] = {
    {{0.001, 0.002, 0.004, 0.01, 0.02, 0.04, 0.1, 1.0},
     {0.35, 0.44, 0.5, 0.57, 0.6, 0.62, 0.67, 1.0}},
    {{0.001, 0.002, 0.005, 0.01, 0.03, 0.1, 0.3, 1.0},
     {0.14, 0.205, 0.29, 0.355, 0.44, 0.53, 0.7, 1.0}},
    {{0.001, 0.002, 0.003, 0.008, 0.02, 0.1, 0.3, 1.0},
     {0.075, 0.125, 0.161, 0.26, 0.33, 0.46, 0.64, 1.0}},
    {{0.001, 0.002, 0.006, 0.013, 0.025, 0.06, 0.2, 1.0},
     {0.041, 0.073, 0.163, 0.23, 0.275, 0.33, 0.5, 1.0}},
    {{0.001, 0.002, 0.005, 0.01, 0.02, 0.06, 0.2, 1.0},
     {0.024, 0.05, 0.11, 0.172, 0.23, 0.32, 0.5, 1.0}},
    {{0.001, 0.002, 0.004, 0.01, 0.02, 0.07, 0.2, 1.0},
     {0.016, 0.034, 0.07, 0.14, 0.2, 0.3, 0.45, 1.0}},
    {{0.001, 0.002, 0.004, 0.01, 0.02, 0.07, 0.3, 1.0},
     {0.01, 0.031, 0.08, 0.123, 0.175, 0.28, 0.49, 1.0}},
    {{0.0011, 0.003, 0.008, 0.015, 0.03, 0.1, 0.3, 1.0},
     {0.01, 0.026, 0.059, 0.098, 0.16, 0.225, 0.44, 1.0}},
    {{0.0017, 0.004, 0.01, 0.02, 0.05, 0.1, 0.3, 1.0},
     {0.01, 0.026, 0.048, 0.08, 0.12, 0.17, 0.385, 1.0}},
    {{0.0029, 0.0072, 0.015, 0.03, 0.06, 0.1, 0.44, 1.0},
     {0.01, 0.017, 0.032, 0.056, 0.087, 0.22, 0.44, 1.0}}
};
const double kDukhlG[11] = {100.0, 500.0, 1000.0, 2500.0, 5000.0, 10000.0,
                            25000.0, 50000.0, 100000.0, 200000.0,
                            10000000.0};

// dukhlChartCurve: log-log interpolation of one curve at lambdaL, with the
// vendor's node-exact and out-of-range branches.
double dukhlChartCurve(int curve, double lambdaL)
{
    if (curve >= 11) return lambdaL; // identity curve
    const DukhlCurve& cv = kDukhlCurves[curve - 1];
    if (!(cv.lam[0] < lambdaL)) return cv.hl[0];
    if (!(lambdaL < cv.lam[7])) return cv.hl[7];
    for (int n = 2; n <= 8; ++n)
    {
        if (lambdaL <= cv.lam[n - 1] && cv.lam[n - 1] != lambdaL)
        {
            const double lnY0 = std::log(cv.hl[n - 2]);
            const double lnY1 = std::log(cv.hl[n - 1]);
            const double lnX0 = std::log(cv.lam[n - 2]);
            const double lnX1 = std::log(cv.lam[n - 1]);
            return std::exp(lnY0 + (lnY1 - lnY0)
                * ((std::log(lambdaL) - lnX0) / (lnX1 - lnX0)));
        }
    }
    return cv.hl[7];
}

// dukhlChart: the chart over the G axis, linear in ln G between curves.
double dukhlChart(double g, double lambdaL)
{
    if (g <= kDukhlG[0]) return dukhlChartCurve(1, lambdaL);
    if (g >= kDukhlG[10]) return dukhlChartCurve(11, lambdaL);
    for (int j = 1; j < 11; ++j)
    {
        if (g == kDukhlG[j]) return dukhlChartCurve(j + 1, lambdaL);
        if (g < kDukhlG[j])
        {
            const double lo = dukhlChartCurve(j, lambdaL);
            const double hi = dukhlChartCurve(j + 1, lambdaL);
            const double ln0 = std::log(kDukhlG[j - 1]);
            const double ln1 = std::log(kDukhlG[j]);
            return lo + (hi - lo) * ((std::log(g) - ln0) / (ln1 - ln0));
        }
    }
    return dukhlChartCurve(11, lambdaL);
}

// The DUKHL fixed point. vmFt / qtotFt3 are the vendor's field-unit mixture
// velocity and total volumetric rate; the densities cancel in the ratio.
double duklerHoldup(double lambdaL, double rhoL, double rhoG,
                    double vmFt, double qtotFt3, const char*& warn)
{
    warn = nullptr;
    if (!(lambdaL > 0.0)) return 0.0;
    if (lambdaL >= 1.0) return 1.0;
    const double oneMinus = 1.0 - lambdaL;
    const double rhoNs = lambdaL * rhoL + oneMinus * rhoG;
    if (!(rhoNs > 0.0)) return lambdaL;
    double hl = lambdaL;
    for (int iter = 0; iter < 40; ++iter)
    {
        double bracket = lambdaL * lambdaL * rhoL;
        if (hl != 1.0)
            bracket = bracket / hl + oneMinus * oneMinus * rhoG / (1.0 - hl);
        const double g = 1488.0 * vmFt * qtotFt3 * bracket / rhoNs;
        const double next = dukhlChart(g, lambdaL);
        const double rel = (next - hl) / hl;
        if (!(rel > 0.01 || rel < -0.01))
            return next < lambdaL ? lambdaL : next;
        hl = next;
    }
    // the vendor prints " NO CONVERGENCE ON DUKLER HOLDUP IN SUBROUTINE
    // DUKHL" and returns the no-slip content lambdaL; the kernel mirrors that
    // fallback exactly (the bounded chart makes this path unreachable in
    // practice, so it is not surfaced as a hard refusal).
    warn = "DUKHL fixed point did not converge in 40 iterations";
    return lambdaL;
}

} // namespace

// Same single-source rule as Duns-Ros: the public Eaton map surface wraps the
// internal velocity lines the holdup law already dispatches on.
EatonPattern eatonPattern(double vsl, double vsg)
{
    return eatonPatternImpl(vsl, vsg);
}

BeggsBrillPattern beggsBrillPattern(double lambda, double nfr)
{
    BeggsBrillPattern pat;
    pat.l1 = 316.0 * std::pow(lambda, 0.302);
    pat.l2 = 0.0009252 * std::pow(lambda, -2.4684);
    pat.l3 = 0.1 * std::pow(lambda, -1.4516);
    pat.l4 = 0.5 * std::pow(lambda, -6.738);

    // regime precedence exactly as published; the last matching rule wins
    if ((lambda < 0.01 && nfr < pat.l1) || (lambda >= 0.01 && nfr < pat.l2))
        pat.regime = 0;
    else if (lambda >= 0.01 && nfr >= pat.l2 && nfr <= pat.l3)
        pat.regime = 1;
    else if ((0.01 <= lambda && lambda < 0.4 && nfr > pat.l3 && nfr <= pat.l1)
             || (lambda >= 0.4 && nfr > pat.l3 && nfr <= pat.l4))
        pat.regime = 2;
    else
        pat.regime = 3;

    if (pat.regime == 1)
        pat.transitionWeight = (pat.l3 - nfr) / (pat.l3 - pat.l2);
    return pat;
}

BeggsBrillOut beggsBrillDpDs(const BeggsBrillIn& in)
{
    BeggsBrillOut out;
    const double vm = in.vsl + in.vsg;
    if (!(vm > 1e-9) || !(in.diameter > 0))
    {
        // no flow: beggsBrillDpDs is about the flowing gradient; the static
        // column is the caller's (the march evaluates the no-slip mixture)
        return out;
    }

    const double lambda = in.vsl / vm;
    const double fr = vm * vm / (kGravity * in.diameter);
    out.lambdaL = lambda;

    // 5.85 (D4 increment 1): the flow-pattern map is a standalone dispatch
    // surface; the gradient reads its regime and boundaries from that single
    // source rather than re-deriving the map inline.
    const double theta = in.angleDeg * M_PI / 180.0;
    const BeggsBrillPattern pat = beggsBrillPattern(lambda, fr);
    // PIPESIM-style orthogonal axes: `flowPatternMap` chooses the MAP,
    // `correlation` chooses the holdup LAW, and `forcedRegime` may still name
    // one regime by hand. With the BB map (the absent / 0 path) every number
    // below is exactly what 5.85 / 5.88 priced, bit for bit. Every other map
    // is evaluated independently of the holdup law and translated into the
    // Beggs-Brill regime set only at the dispatch boundary: the raw verdict
    // stays readable in mapRegime. The maps below are the published criteria
    // already present inside the matching holdup families, lifted to
    // standalone surfaces; no new threshold is introduced here.
    int mapRegimeRaw = pat.regime;
    int mbRegime = -1; // the MB map's own verdict, for the MB holdup law only
    int gaRegime = -1; // the GA map's own verdict, for the GA holdup law only
    switch (in.flowPatternMap)
    {
    case FLOW_MAP_TD:
        mapRegimeRaw = taitelDuklerPattern(
            in.rhoL, in.rhoG, in.muL, in.muG, in.vsl, in.vsg, in.diameter,
            in.roughness, std::sin(theta)).regime;
        break;
    case FLOW_MAP_DR:
        // The Duns-Ros L1/L2 boundaries are lambda- and velocity-group based,
        // so they are evaluated with the same lambda the holdup law uses.
        mapRegimeRaw = dunsRosPattern(in.vsl, in.vsg, lambda, in.rhoL,
                                      in.muL, in.sigma, in.diameter).regime;
        break;
    case FLOW_MAP_ORK:
        // Orkiszewski is a vertical-upflow map; outside that scope the
        // pattern function returns its declared bubble default, exactly as
        // the matching holdup law falls back to the no-slip content.
        mapRegimeRaw = orkiszewskiPattern(in.vsl, in.vsg, in.diameter,
                                          in.rhoL, in.muL, in.sigma,
                                          std::sin(theta)).regime;
        break;
    case FLOW_MAP_EATON:
        mapRegimeRaw = eatonPattern(in.vsl, in.vsg).regime;
        break;
    case FLOW_MAP_MB:
        // Mukherjee-Brill's own map. Its raw verdict is also what selects the
        // published "downhill stratified" coefficient set inside the MB
        // holdup law (see mukherjeeBrillHoldup); every other law reads the
        // relabelled BB regime below.
        mapRegimeRaw = mukherjeeBrillPattern(in.vsl, in.vsg, in.rhoL,
                                             in.sigma, in.muL, theta).regime;
        mbRegime = mapRegimeRaw;
        break;
    case FLOW_MAP_GA:
        // Govier-Aziz's own chart. Its annular-mist verdict also selects the
        // no-slip branch inside the GA holdup family; every other law reads
        // the relabelled BB regime below.
        mapRegimeRaw = govierAzizPattern(in.vsl, in.vsg, in.rhoL, in.rhoG,
                                         in.sigma).regime;
        gaRegime = mapRegimeRaw;
        break;
    default:
        break; // BB / absent: pat.regime already speaks the dispatch set
    }
    const int mapRegimeBb = flowPatternMapToBeggsBrillRegime(
        in.flowPatternMap, mapRegimeRaw);
    const int regime = in.forcedRegime >= 0 ? in.forcedRegime : mapRegimeBb;
    out.regime = regime;
    out.regimeFromMap = mapRegimeBb;
    out.mapRegime = mapRegimeRaw;
    out.l1 = pat.l1;
    out.l2 = pat.l2;
    out.l3 = pat.l3;
    out.l4 = pat.l4;
    out.transitionWeight = pat.transitionWeight;

    double hl;
    // 5.241 (P0): Lockhart-Martinelli is a FRICTION method, not a holdup law.
    // Its holdup is the declared no-slip content lambda, and it prices the
    // friction term itself through its published phi_L^2 multiplier instead
    // of Beggs-Brill's S(y). The elevation head still rides the slippage
    // density and the Ek term still rides the no-slip density, the same
    // energy bookkeeping every steady gradient carries.
    // 5.266 / 5.268 / 5.269 (batch I3): the same architecture carries the
    // Oliemans and Baxendell-Thompson multipliers (12 / 13) and the two
    // no-slip friction methods (16 shippen / 19 noslip), whose friction is
    // the bare mixture gradient f_ns rho_m v_m^2 / 2D.
    if (in.correlation == 5 || in.correlation == 12 || in.correlation == 13
        || in.correlation == 16 || in.correlation == 19)
    {
        hl = lambda;
        out.holdup = std::min(std::max(hl, 0.0), 1.0);
        const double rhoM = in.rhoL * lambda + in.rhoG * (1.0 - lambda);
        const double muLapp = wallRateApparentViscosityPaS(
            in.liquidRheology, 8.0 * vm / in.diameter, in.muL);
        const double muM = muLapp * lambda + in.muG * (1.0 - lambda);
        const double re = rhoM * vm * in.diameter / muM;
        out.fNs = pvt::colebrookDarcyFriction(re, in.roughness / in.diameter);
        double friction;
        if (in.correlation == 5) friction = lockhartMartinelliFriction(in);
        else if (in.correlation == 12) friction = oliemansFriction(in);
        else if (in.correlation == 13) friction = baxendellThompsonFriction(in);
        else friction = out.fNs * rhoM * vm * vm / (2.0 * in.diameter);
        const double sinTheta = std::sin(theta);
        const double pEk = std::max(in.pPa, 1000.0);
        const double ek = in.vsg * vm * rhoM / pEk;
        const double ele = kGravity * sinTheta * rhoM; // HL == lambda, so rhoS == rhoM
        out.dpPerMeter = (ele + friction) / std::max(1.0 - ek, 0.1);
        out.fTp = (rhoM > 0.0 && vm > 0.0)
            ? friction * 2.0 * in.diameter / (rhoM * vm * vm)
            : 0.0;
        return out;
    }
    // PIPESIM batch 3 (correlation 22 = xiao): the X-model is a COMPLETE
    // mechanistic model, not a holdup law that rides the S(y) architecture.
    // It carries its own regime map (segregated stratified smooth/wavy,
    // intermittent, annular, dispersed bubble, single phase) and prices the
    // holdup AND every gradient term from its own force balances, so it
    // returns early exactly as the friction families do. The re-derivation
    // (formulas, g = 9.81, the +/-15 deg effective band) follows the published
    // Xiao model; a segment the
    // vendor's root solvers cannot close is a loud refusal, never a silent
    // fallback to another law.
    if (in.correlation == 22)
    {
        const double muLapp = wallRateApparentViscosityPaS(
            in.liquidRheology, 8.0 * vm / in.diameter, in.muL);
        const XiaoOut x = xiaoModel(in.angleDeg, in.diameter,
                                    in.roughness / in.diameter,
                                    std::max(in.pPa, 1000.0), vm, lambda,
                                    in.rhoL, in.rhoG, muLapp, in.muG,
                                    in.sigma);
        if (x.status == 1)
            cfFatal("beggsBrill: the xiao (the X-model) mechanistic model cannot "
                    "price this segment: the vendor's level / film root "
                    "solver does not close, and a model that cannot price a "
                    "segment is a broken declaration, not a flow regime");
        hl = std::min(std::max(x.hl, 0.0), 1.0);
        out.holdup = hl;
        out.xiaoRegime = x.regime;
        const double rhoM = in.rhoL * lambda + in.rhoG * (1.0 - lambda);
        const double muM = muLapp * lambda + in.muG * (1.0 - lambda);
        out.fNs = pvt::colebrookDarcyFriction(rhoM * vm * in.diameter / muM,
                                              in.roughness / in.diameter);
        out.dpPerMeter = x.total;
        out.fTp = (rhoM > 0.0 && vm > 0.0)
            ? x.fric * 2.0 * in.diameter / (rhoM * vm * vm)
            : 0.0;
        return out;
    }
    // the two branch holdups of the published transition (regime 1): each
    // neighbouring regime's law, each lifted with its OWN inclination set,
    // so each branch can be priced as a complete gradient below
    double hlSeg = 0.0, hlInt = 0.0;
    if (in.correlation == 0)
    {
    // horizontal holdup with the >= lambda clamp; index 1 (transition) has
    // no law of its own - the published transition blends the neighbouring
    // regimes' branch answers
    const double ab[4] = {0.98, 0.0, 0.845, 1.065};
    const double bb[4] = {0.4846, 0.0, 0.5351, 0.5824};
    const double cb[4] = {0.0868, 0.0, 0.0173, 0.0609};
    auto hl0 = [&](int r)
    {
        const double v = ab[r] * std::pow(lambda, bb[r]) * std::pow(fr, -cb[r]);
        return std::max(v, lambda);
    };
    // the published inclination C sets, applied per regime r: uphill
    // segregated and uphill intermittent carry their own sets, uphill
    // distributed none, and one downhill set prices every regime
    auto lifted = [&](double h, int r) -> double
    {
        if (std::abs(in.angleDeg) > 1e-12 && lambda > 1e-9)
        {
            double d, e, f, hExp;
            if (in.angleDeg > 0 && r != 3)
            {
                if (r == 0) { d = 0.011; e = -3.768; f = 3.539; hExp = -1.614; }
                else { d = 2.96; e = 0.305; f = -0.4473; hExp = 0.0978; }
            }
            else if (in.angleDeg < 0)
            {
                d = 4.70; e = -0.3692; f = 0.1244; hExp = -0.5056;
            }
            else
            {
                return h; // uphill distributed: no correction
            }
            const double nlv =
                in.vsl * std::sqrt(std::sqrt(in.rhoL / (kGravity * in.sigma)));
            double c = (1.0 - lambda)
                     * std::log(d * std::pow(lambda, e) * std::pow(nlv, f)
                                * std::pow(fr, hExp));
            c = std::max(c, 0.0);
            const double s1 = std::sin(1.8 * theta);
            h *= 1.0 + c * (s1 - s1 * s1 * s1 / 3.0);
        }
        return h;
    };
    if (regime == 1)
    {
        // the published transition (Beggs & Brill 1973): the gradient is
        // the blend of the two NEIGHBOURING regimes' complete branch
        // answers, not one branch priced on a blended holdup. Each branch
        // carries its own horizontal holdup (segregated HL0(0) /
        // intermittent HL0(2)), its own inclination C set and therefore its
        // own full dp/ds below; the reported holdup blends the branch
        // holdups, which makes the L2 / L3 boundaries continuous with the
        // segregated and intermittent regimes.
        const double w = pat.regime == 1
            ? pat.transitionWeight
            : (pat.l3 - fr) / (pat.l3 - pat.l2);
        hlSeg = lifted(hl0(0), 0);
        hlInt = lifted(hl0(2), 2);
        hl = w * hlSeg + (1.0 - w) * hlInt;
    }
    else
    {
        hl = lifted(hl0(regime), regime);
    }
    }
    else if (in.correlation == 1)
    {
        // 5.143 (G4): the Hagedorn-Brown / Whitson holdup REPLACES the
        // horizontal + inclination block above and nothing else: the map,
        // the friction multiplier, the elevation and Ek terms and the march
        // read the same numbers. These laws price the holdup from the local
        // superficial velocities and properties directly; the inclination
        // correction above is Beggs-Brill's own, so it does not apply, and
        // the liquid viscosity read here is the PVT one - the rheology
        // increment (5.76) reprices the friction term only, exactly as it
        // does on the Beggs-Brill path.
        if (in.griffithBranches)
        {
            // Opt-in classic vertical method: Griffith bubble / mist branches
            // before (or instead of) the Whitson middle chart. -1 means
            // neither branch applies and the chart stays in force.
            const double gb = griffithBranchHoldup(
                in.vsl, in.vsg, lambda, in.rhoL, in.sigma, in.diameter);
            hl = gb < 0.0
                ? hagedornBrownHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.muL,
                                      in.sigma, in.diameter, in.pPa,
                                      in.variant == 2)
                : gb;
        }
        else
        {
            hl = hagedornBrownHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.muL,
                                     in.sigma, in.diameter, in.pPa,
                                     in.variant == 2);
        }
    }
    else if (in.correlation == 2)
    {
        hl = dunsRosHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.muL,
                           in.sigma, in.diameter, in.variant == 3);
    }
    else if (in.correlation == 4)
    {
        // 5.241 (P0): Mukherjee-Brill holdup replaces the horizontal +
        // inclination block and nothing else, exactly as laws 1..3 do; the
        // friction multiplier, elevation and Ek terms stay Beggs-Brill's.
        // With `flowPatternMap mukherjeeBrill` declared, the map's own
        // verdict reaches the law so a downhill STRATIFIED segment prices
        // with the third published coefficient set; otherwise the law keeps
        // its declared downhill simplification, bit for bit.
        hl = mukherjeeBrillHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.sigma,
                                  in.muL, theta, mbRegime);
    }
    else if (in.correlation == 6)
    {
        // 5.242 (P0): the Orkiszewski vertical regime skeleton replaces the
        // holdup block only, exactly as the other replacement laws do; the
        // vertical-only domain is enforced inside the kernel.
        hl = orkiszewskiHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.muL,
                               in.sigma, in.diameter, std::sin(theta));
    }
    else if (in.correlation == 8)
    {
        // 5.247 (P0): the Ansari (1994) upstream skeleton - bubble and slug
        // from the paper's own closures, annular declared out of scope and
        // falling back to the no-slip content.
        hl = ansariHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                          in.sigma, in.diameter, std::sin(theta));
    }
    else if (in.correlation == 7)
    {
        // 5.245 (P0): the Gray wet-gas skeleton replaces the holdup block
        // only, exactly as the other replacement laws do; the vertical-only
        // domain is enforced inside the kernel.
        hl = grayHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                        in.muL, in.sigma, in.diameter, std::sin(theta));
    }
    else if (in.correlation == 9)
    {
        // 5.263 (batch I3): the Zhang et al. (2003) unified model.
        hl = zhangEtAlHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                             in.muL, in.muG, in.diameter, in.roughness,
                             std::sin(theta));
    }
    else if (in.correlation == 10)
    {
        // 5.264 (batch I3): the Taitel-Dukler (1976) map + stratified level.
        hl = taitelDuklerHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                                in.muL, in.muG, in.diameter, in.roughness,
                                std::sin(theta));
    }
    else if (in.correlation == 11)
    {
        // 5.265 (batch I3): the Govier-Aziz (1972) vertical slug unit cell.
        // Declaring its own map sends the annular-mist verdict here so the
        // mist band uses the no-slip content; without the map the unit-cell
        // law is unchanged bit for bit.
        hl = govierAzizHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                              in.diameter, std::sin(theta), gaRegime);
    }
    else if (in.correlation == 14)
    {
        // 5.267 (batch I3): the Dukler-Kagan (1972) vertical annular film.
        hl = duklerKaganHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                               in.diameter, std::sin(theta));
    }
    else if (in.correlation == 15)
    {
        // 5.267 (batch I3): the Fan-Brill-lineage drift-flux asymptotic.
        hl = fanBrillHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                            in.diameter, std::sin(theta));
    }
    else if (in.correlation == 17)
    {
        // 5.268 (batch I3): the Salama (2021) inclined Taylor-bubble content.
        hl = salamaHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                          in.diameter, std::sin(theta));
    }
    else if (in.correlation == 18)
    {
        // 5.268 (batch I3): the Eaton (1972) velocity-line map.
        hl = eatonHoldup(in.vsl, in.vsg, lambda);
    }
    else if (in.correlation == 20)
    {
        // 5.271 (batch I3): the Griffith-Wallis (1961) bubble/slug/mist
        // composite.
        hl = griffithWallisHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                                  in.sigma, in.diameter, std::sin(theta));
    }
    else if (in.correlation == 21)
    {
        // P3 (batch-olga-driftflux): the TUFFP-steady drift-flux family.
        // No gas: the column is all liquid; no liquid: nothing to hold (the
        // same degenerate bounds the other alternative laws use).
        if (!(in.vsg > 0.0)) hl = (in.vsl > 0.0) ? 1.0 : 0.0;
        else if (!(in.vsl > 0.0)) hl = 0.0;
        else
        {
            const TuffpDriftFluxClosure c = tuffpSteadyClosure(
                in.vsl, in.vsg, vm, lambda, in.rhoL, in.rhoG, in.sigma,
                in.diameter, in.angleDeg);
            hl = tuffpDriftFluxHoldup(lambda, vm, c);
        }
    }
    else if (in.correlation == 23)
    {
        // PIPESIM batch 4: the Dukler (AGA) DUKHL holdup, re-derived from the
        // published chart. It replaces ONLY the holdup block (the vendor's own the vendor friction routine
        // friction / elevation assembly is not adopted - see the header
        // comment); the S(y) friction
        // multiplier, the in-situ elevation and the Ek correction below stay
        // exactly as every other holdup family leaves them.
        const double ft = 3.28083989501312;
        const double area = 0.25 * M_PI * in.diameter * in.diameter;
        const double vmFt = vm * ft;
        const double qtotFt3 = vm * area * ft * ft * ft;
        const char* warn = nullptr;
        hl = duklerHoldup(lambda, in.rhoL, in.rhoG, vmFt, qtotFt3, warn);
        (void)warn;
    }
    else if (in.correlation >= 100)
    {
        // 5.270 (batch I3): the USER correlation. The parser resolved the
        // library (a null here is a parse-time refusal, never reachable on a
        // marched pipe); the plug-in prices the holdup block and nothing else.
        if (!in.userHoldup)
            cfFatal("beggsBrill: a user correlation (code >= 100) has no "
                    "loaded library: the parser must resolve correlationLibrary "
                    "before the gradient runs");
        CfUserCorrelationIn uin;
        uin.rhoL = in.rhoL;
        uin.rhoG = in.rhoG;
        uin.muL = in.muL;
        uin.muG = in.muG;
        uin.sigma = in.sigma;
        uin.vsl = in.vsl;
        uin.vsg = in.vsg;
        uin.pPa = in.pPa;
        uin.diameter = in.diameter;
        uin.roughness = in.roughness;
        uin.lambda = lambda;
        uin.sinTheta = std::sin(theta);
        hl = in.userHoldup(&uin);
        if (!std::isfinite(hl))
            cfFatal("beggsBrill: the user correlation returned a non-finite "
                    "holdup: a plug-in that cannot price the segment is a "
                    "broken declaration, not a flow regime");
    }
    else
    {
        // 5.155 (G4 family): the OLGAS-steady public mechanistic skeleton
        // REPLACES the horizontal + inclination block and nothing else: the
        // map, the friction multiplier, the elevation and Ek terms and the
        // march read the same numbers. The selected map's verdict dispatches
        // the branch; a manually forced regime still wins on the families
        // that consume one, exactly as it does on the Beggs-Brill family.
        // The liquid viscosity and surface
        // tension do not enter this law; the inclination physics is the
        // branch-local gravity term declared in olgasSteadyHoldup above.
        hl = olgasSteadyHoldup(in.vsl, in.vsg, lambda, in.rhoL, in.rhoG,
                               in.diameter, std::sin(theta), regime,
                               pat.transitionWeight);
    }
    hl = std::min(std::max(hl, 0.0), 1.0);
    out.holdup = hl;

    const double rhoM = in.rhoL * lambda + in.rhoG * (1.0 - lambda);
    // 5.76 (A5 increment 2): the liquid phase's apparent viscosity priced
    // on the mixture wall rate. The same lambda (no-slip) weighting the
    // correlation has always used is kept, and nothing else in the
    // holdup / flow-pattern / inclination correlations reads a viscosity,
    // so a declaration moves the friction term and only the friction term.
    // Zero declaration returns in.muL bit for bit.
    const double muL = wallRateApparentViscosityPaS(
        in.liquidRheology, 8.0 * vm / in.diameter, in.muL);
    const double muM = muL * lambda + in.muG * (1.0 - lambda);
    const double re = rhoM * vm * in.diameter / muM;
    const double fNs = pvt::colebrookDarcyFriction(re, in.roughness / in.diameter);
    out.fNs = fNs;

    // the published single-branch gradient at one holdup (BB 1973): the
    // two-phase friction multiplier S on y = lambda / HL^2, the elevation
    // head on the slippage (in-situ) density, the Darcy-Weisbach friction on
    // the no-slip mixture density and the Ek acceleration correction, all
    // evaluated on THIS branch's holdup. Both transition branches and every
    // single-regime path price through it, so the branches cannot drift
    // from the regimes they blend with.
    const double sinTheta = std::sin(theta);
    const double pEk = std::max(in.pPa, 1000.0);
    auto branchGradient = [&](double hlB, double& fTpB)
    {
        hlB = std::min(std::max(hlB, 0.0), 1.0);
        const double rhoS = in.rhoL * hlB + in.rhoG * (1.0 - hlB);
        double s;
        if (lambda < 1e-9 || hlB < 1e-9)
        {
            s = 0.0; // single-phase degenerate: no slippage correction
        }
        else
        {
            const double y = lambda / (hlB * hlB);
            const double ly = std::log(y);
            if (y > 1.0 && y < 1.2) s = std::log(2.2 * y - 1.2);
            else s = ly / (ly * (ly * (0.01853 * ly * ly - 0.8725) + 3.182) - 0.0523);
            s = std::min(s, 7.0);
        }
        fTpB = fNs * std::exp(s);
        const double ele = kGravity * sinTheta * rhoS;
        const double fric = fTpB * rhoM * vm * vm / (2.0 * in.diameter);
        // E_k uses the NO-SLIP density rho_n = rho_m, the same density as the
        // friction term - NOT the in-situ/slip density rho_s used by the
        // elevation head (Standard Handbook of Petroleum & Natural Gas
        // Engineering Eq. 4.52-4.54; Brill & Beggs 1991). Using rho_s here is
        // a common secondary simplification (PIPESIM rewrite) that mixes the
        // two density definitions; the published correlation keeps them apart.
        // 5.269 (batch I3): variant 1 (rhoSInEk) opts into that simplification
        // explicitly; the default (variant 0) is the published rho_m form, bit
        // for bit.
        const double ekRho = (in.correlation == 0 && in.variant == 1)
            ? rhoS : rhoM;
        const double ek = in.vsg * vm * ekRho / pEk;
        return (ele + fric) / std::max(1.0 - ek, 0.1);
    };

    double fTp = 0.0;
    if (regime == 1 && in.correlation == 0)
    {
        // the published transition gradient: (dp/dz)_t = w (dp/dz)_seg
        // + (1 - w) (dp/dz)_int, each branch a COMPLETE gradient (its own
        // holdup, inclination set, S multiplier, slippage density and Ek).
        // The reported fTp is the same blend, which is exactly the
        // multiplier consistent with the blended friction term.
        const double w = pat.regime == 1
            ? pat.transitionWeight
            : (pat.l3 - fr) / (pat.l3 - pat.l2);
        double fSeg = 0.0, fInt = 0.0;
        const double dpSeg = branchGradient(hlSeg, fSeg);
        const double dpInt = branchGradient(hlInt, fInt);
        out.dpPerMeter = w * dpSeg + (1.0 - w) * dpInt;
        fTp = w * fSeg + (1.0 - w) * fInt;
    }
    else
    {
        out.dpPerMeter = branchGradient(hl, fTp);
    }
    out.fTp = fTp;
    return out;
}

BeggsBrillMarchOut marchBeggsBrillPipe(const pvt::BlackOilFluid& fluid,
                                       double qoStd, double pInPa,
                                       double length, double diameter,
                                       double roughness, double sinTheta,
                                       int segments,
                                       const Rheology& liquidRheology,
                                       int forcedRegime,
                                       const std::function<double(double)>* sigmaOfP,
                                       int correlation,
                                       const SteadyThermal* thermal,
                                       bool griffithBranches,
                                       const std::vector<double>* segSin,
                                       int variant,
                                       CfUserHoldupFn userHoldup,
                                       int flowPatternMap)
{
    BeggsBrillMarchOut out;
    if (thermal && thermal->segmentU
        && static_cast<int>(thermal->segmentU->size()) != std::max(segments, 1))
        cfFatal("beggsBrill: SteadyThermal segmentU needs exactly one entry "
                "per march segment");
    // 5.193 (G9): a survey hands one sin(theta) per segment; a length that
    // disagrees with the grid would silently price some segments with the
    // wrong gravity, so it is refused rather than sampled loosely.
    if (segSin && static_cast<int>(segSin->size()) != std::max(segments, 1))
        cfFatal("beggsBrill: segSin needs exactly one entry per march segment");
    const double pFloor = std::max(0.02 * pInPa, 1000.0);
    const double ds = length / static_cast<double>(std::max(segments, 1));
    const double area = 0.25 * M_PI * diameter * diameter;
    const double wor =
        fluid.waterCut > 0 && fluid.waterCut < 0.999
            ? fluid.waterCut / (1.0 - fluid.waterCut)
            : (fluid.waterCut >= 0.999 ? 999.0 : 0.0);
    out.massRate = qoStd * pvt::blackOilMassPerOilSm3(fluid);

    double p = pInPa;
    // 5.144 (G6): the passive temperature state; 0 when no thermal march
    // was declared, and nothing below reads it in that case.
    double t = thermal ? thermal->temperatureIn : 0.0;
    // 5.459 (K1): the march's thermal state may now price the fluid. Captured once,
    // outside the segment loop, because the invariant mass below must stay booked on
    // the stream's own declared standard state - re-pricing the standard-condition
    // densities at the marched T would silently change the conserved quantity.
    const bool priceFromT = thermal && thermal->propertiesFromTemperature;
    double lastHoldup = 0, lastLambda = 0, lastVm = 0, lastFTp = 0;
    int lastRegime = 0;
    int lastRegimeMap = 0;
    int lastMapRegimeRaw = 0;
    double lastL1 = 0, lastL2 = 0, lastL3 = 0, lastL4 = 0;
    for (int i = 0; i < segments; ++i)
    {
        // 5.193 (G9): the segment's own inclination when a survey supplied
        // one, the pipe's single slope otherwise. Everything below -- the
        // Beggs-Brill angle, the static branch and the thermal step -- reads
        // this one value, so a surveyed pipe cannot price gravity one way in
        // the gradient and another way in the march.
        const double sinI = segSin ? (*segSin)[static_cast<std::size_t>(i)]
                                   : sinTheta;
        const double angleDeg = std::asin(std::clamp(sinI, -1.0, 1.0))
                              * 180.0 / M_PI;
        // 5.459 (K1): with the switch the state is answered at the temperature this
        // segment has reached; without it the very same function is called with the
        // very same object, so the arithmetic cannot drift.
        const pvt::BlackOilFluid priced
            = (priceFromT && t > 0.0) ? pvt::blackOilAtTemperature(fluid, t) : fluid;
        const pvt::BlackOilState st = pvt::evaluateBlackOil(priced, p);
        double rhoL = 0, muL = 0;
        pvt::blackOilLiquid(priced, st, rhoL, muL);
        // in-situ volumetric rates at p: oil Bo, water 1, free gas bg
        const double ql = qoStd * st.bo + qoStd * wor;
        const double qg = qoStd * st.freeGas * st.bg;
        const double vsl = ql / area;
        const double vsg = qg / area;

        BeggsBrillIn in;
        in.rhoL = rhoL;
        in.rhoG = st.rhoGas;
        in.muL = muL;
        in.muG = st.muGas;
        // D10/D7: a caller may hand the march a per-pressure surface-tension
        // provider (e.g. live-flash Weinaug-Katz). Absent, this is exactly
        // the original constant-sigma black-oil path, bit for bit.
        in.sigma = (sigmaOfP && *sigmaOfP) ? (*sigmaOfP)(p)
                                           : fluid.surfaceTension;
        in.vsl = vsl;
        in.vsg = vsg;
        in.pPa = p;
        in.diameter = diameter;
        in.roughness = roughness;
        in.angleDeg = angleDeg;
        in.liquidRheology = liquidRheology;
        in.forcedRegime = forcedRegime;
        in.flowPatternMap = flowPatternMap;
        in.correlation = correlation;
        in.griffithBranches = griffithBranches;
        in.variant = variant;
        in.userHoldup = userHoldup;

        BeggsBrillOut g;
        double staticRhoM = 0.0; // only the dead-line branch fills this
        if (vsl + vsg > 1e-9)
        {
            g = beggsBrillDpDs(in);
        }
        else
        {
            // static column on the local no-slip mixture density
            const double vT = st.bo + wor;
            const double rhoM = (st.rhoOil * st.bo + fluid.waterDensity * wor)
                              / vT;
            staticRhoM = rhoM;
            BeggsBrillOut s;
            s.dpPerMeter = kGravity * sinI * rhoM;
            s.holdup = st.bo / vT;
            s.lambdaL = st.bo / vT;
            s.regime = 3;
            s.regimeFromMap = 3; // no flow, no dispatch to override
            s.mapRegime = 3;
            s.fNs = 0;
            s.fTp = 0;
            g = s;
        }
        // 5.158 / 5.159: the per-segment readout profile, pushed before the
        // pressure and temperature of the segment are stepped. Pure report:
        // nothing on the march's own numbers reads it back.
        out.segPressure.push_back(p);
        out.segHoldup.push_back(g.holdup);
        out.segLambda.push_back(g.lambdaL);
        out.segVm.push_back(vsl + vsg);
        out.segRhoM.push_back(vsl + vsg > 1e-9
                                  ? rhoL * g.lambdaL
                                        + st.rhoGas * (1.0 - g.lambdaL)
                                  : staticRhoM);
        out.segRegime.push_back(g.regime);
        out.segTemperature.push_back(t);
        if (priceFromT)
        {
            out.segRhoL.push_back(rhoL);
            out.segMuL.push_back(muL);
            out.segRs.push_back(st.rs);
            out.segBo.push_back(st.bo);
        }
        // 5.188 (G6b): absolute position of this point, filled only on a
        // thermal march so the isothermal path keeps an empty vector.
        if (thermal) out.segX.push_back(static_cast<double>(i) * ds);
        lastVm = vsl + vsg;
        lastFTp = g.fTp;
        lastRegime = g.regime;
        lastRegimeMap = g.regimeFromMap;
        lastMapRegimeRaw = g.mapRegime;
        lastL1 = g.l1;
        lastL2 = g.l2;
        lastL3 = g.l3;
        lastL4 = g.l4;

        out.holdupMax = std::max(out.holdupMax, g.holdup);
        out.regimeMin = std::min(out.regimeMin, g.regime);
        out.regimeMax = std::max(out.regimeMax, g.regime);
        lastHoldup = g.holdup;
        lastLambda = g.lambdaL;
        const double pOld = p;
        p -= g.dpPerMeter * ds;
        const bool hitFloor = !(p > pFloor);
        if (hitFloor) p = pFloor;
        // 5.144 (G6): the passive thermal step on the ACTUAL segment dp
        // (the floor clamp included), after the hydraulics of the segment
        // are done. With thermal null this is the isothermal march, bit
        // for bit - the pressure numbers above never saw t.
        if (thermal)
            t = steadyThermalAdvance(*thermal, t, pOld, p, i, ds, sinI,
                                     out.massRate);
        if (hitFloor)
        {
            out.pOutlet = p;
            out.dpTotal = pInPa - p;
            out.holdupOutlet = lastHoldup;
            out.lambdaOutlet = lastLambda;
            out.vmOutlet = lastVm;
            out.fTpOutlet = lastFTp;
            out.regimeOutlet = lastRegime;
            out.regimeMapOutlet = lastRegimeMap;
            out.mapRegimeOutlet = lastMapRegimeRaw;
            out.nfrOutlet = lastVm * lastVm / (kGravity * diameter);
            out.l1Outlet = lastL1;
            out.l2Outlet = lastL2;
            out.l3Outlet = lastL3;
            out.l4Outlet = lastL4;
            out.temperature = t;
            out.ok = false;
            return out;
        }
    }
    out.temperature = t;
    out.pOutlet = p;
    out.dpTotal = pInPa - p;
    out.holdupOutlet = lastHoldup;
    out.lambdaOutlet = lastLambda;
    out.vmOutlet = lastVm;
    out.fTpOutlet = lastFTp;
    out.regimeOutlet = lastRegime;
    out.regimeMapOutlet = lastRegimeMap;
    out.mapRegimeOutlet = lastMapRegimeRaw;
    out.nfrOutlet = lastVm * lastVm / (kGravity * diameter);
    out.l1Outlet = lastL1;
    out.l2Outlet = lastL2;
    out.l3Outlet = lastL3;
    out.l4Outlet = lastL4;
    out.ok = true;
    return out;
}

} // namespace cf
