#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.469 (D8): black-oil table generation, family 4 — the last missing
/// published arm of the vendor's JOGHETTI family. The vendor model name
/// JOGHETTI/GHETTO stands for De Ghetto, Paone & Villa, "Pressure-Volume-
/// Temperature Correlations for Heavy and Extra Heavy Oils", SPE-30316 (Intl.
/// Thermal Operations & Heavy Oil Symposium, Calgary, June 1995). The family's
/// undersaturated-viscosity arm was carried in family 3; this pass adds the
/// heavy-oil (10 < API < 22.3) solution-GOR / bubble-point pair, a modified
/// Vasquez-Beggs form with a separator-corrected gas gravity:
///
///   gamma_g(p_sp) = gamma_g [1 + 0.5912 API T_sp log10(p_sp / 114.7) 1e-4]
///   Rs   = gamma_g(p_sp) p^1.2057 10^(10.9267 API / (T + 459.67)) / 56.434
///   pb   = (56.434 Rs / (gamma_g(p_sp) 10^(10.9267 API / (T + 459.67))))^1/1.2057
///
/// (p psia, T degF, Rs scf/STB; 1/1.2057 = 0.829393713195654 bitwise inverse
/// pair). Verified against three independent public transcriptions that agree
/// on every constant: the paper's own Appendix A (SPE-30316), and the IHS
/// Harmony and IHS WellTest reference documentation of the vendor correlation.
/// The heavy-oil pair is self-consistent as exact inverses and reduces to the
/// Vasquez-Beggs API>30 branch structure (1/56.434 = 0.01772 vs C1 = 0.0178,
/// 1.2057 vs C2 = 1.1870, ln10*10.9267 = 25.17 vs C3 = 23.931) — the paper's
/// declared starting model.
///
/// Arms deliberately NOT implemented (honest boundary, recorded per the
/// verification pass of 2026-12):
///   BEGROB bubble point: Beggs & Robinson 1975 (JPT 27:1140, "Estimating the
///   Viscosity of Crude Oil Systems", OnePetro) publishes dead-oil and
///   gas-saturated viscosity only — no bubble-point arm exists in the paper or
///   in any vendor correlation list. The Beggs-Robinson viscosity arms are
///   already carried (BlackOil.h primitives, family-1/3 rows). The recalled
///   formula "pb = (18.2[log(Rs/(6.221 gamma_g T^0.18 gamma_o^0.36)) - 1.4])
///   ^1.2048" is a garbled Standing bubble point (18.2 / -1.4 / 1/0.83 =
///   1.2048 are Standing's constants; standingBubblePointPsia already lives in
///   BlackOil.h) and is numerically impossible as written (~10 psia for a
///   typical 800 scf/STB oil).
///   JOGHETTI saturated Bo: SPE-30316 explicitly adopted the Vasquez-Beggs
///   oil FVF unchanged (IHS: "no further modification was needed"), which the
///   repo already carries (BlackOil.h vazquezBeggsBoRbStb); no separate De
///   Ghetto Bo arm exists. The recalled "Bo = 1.9796[1.056 + Rs/(gamma_g
///   rho_o/rho_w + 12.461)]^0.39" appears in no public source and is
///   non-physical (it returns Bo >= 2.0 even at Rs = 0).
///   GHETTO extra-heavy (API <= 10) Rs/pb: the two public transcriptions
///   disagree (0.00156 vs 0.0156 on the temperature coefficient) and their
///   pb/Rs pair is not an exact inverse, so the published coefficient table
///   still cannot be verified to the repo's two-source bar; the arm stays
///   unimplemented (same boundary family 3 recorded for GHETTO Rs/pb).

/// De Ghetto et al. (SPE-30316, 1995) separator-corrected gas gravity for the
/// heavy-oil arm (gamma_g air=1, API stock-tank gravity, T_sp degF, p_sp
/// psia):
///   gamma_g(p_sp) = gamma_g [1 + 0.5912 API T_sp log10(p_sp / 114.7) 1e-4]
/// p_sp = 114.7 psia is the reference separator pressure at which the
/// correction vanishes exactly (log10 1 = 0).
double deGhettoHeavyGammaGcorr(double gasGravity, double api, double tSepF,
                               double pSepPsia);

/// De Ghetto et al. (SPE-30316, 1995) heavy-oil (10 < API < 22.3) solution
/// GOR, scf/STB (p psia, T degF, gamma_gcorr the separator-corrected gas
/// gravity):
///   Rs = gamma_gcorr p^1.2057 10^(10.9267 API / (T + 459.67)) / 56.434
double deGhettoHeavyRsScfStb(double gammaGcorr, double pPsia, double api,
                             double TF);

/// De Ghetto et al. (SPE-30316, 1995) heavy-oil bubble point, psia — the
/// exact inverse of the Rs form above (Rs scf/STB, T degF):
///   pb = (56.434 Rs / (gamma_gcorr 10^(10.9267 API / (T + 459.67))))^0.829393713195654
double deGhettoHeavyBubblePointPsia(double gammaGcorr, double rsScfStb,
                                    double api, double TF);

/// One row of the generated family-4 table.
struct BlackOilTable4Row
{
    double pPsia = 0;
    double rsDG = 0;   // scf/STB, De Ghetto heavy (clamped at rsBubble above pb)
};

/// Generated table plus the separator-corrected gas gravity and the De Ghetto
/// heavy-oil bubble point of the declared bubble GOR.
struct BlackOilTable4
{
    double gammaGcorr = 0;
    double pbDGPsia = 0;
    std::vector<BlackOilTable4Row> rows;
};

/// Build the family-4 table over a declared pressure grid. rsBubbleScfStb is
/// the saturated solution GOR at the bubble point (declared input);
/// pSepPsia/tSepF are the separator pressure and temperature the published
/// arm requires. The published validity band is 10 < API < 22.3 (heavy oils);
/// outside it the correlation extrapolates and the caller is responsible.
/// Non-positive or out-of-math-domain inputs are refused loudly.
BlackOilTable4 blackOilTableGen4(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb, double pSepPsia,
                                 double tSepF,
                                 const std::vector<double>& pressuresPsia);

} // namespace cf::pvt
