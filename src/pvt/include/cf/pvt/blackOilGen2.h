#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.259 (D7): black-oil PVT table generation, family 2 — Chew & Connally
/// (1959, Trans. AIME 216:23) gas-saturated oil viscosity, Petrosky & Farshad
/// (1993, SPE 26610) bubble point / solution GOR pair, and Al-Marhoun (1988,
/// SPE 13718) bubble point / solution GOR pair. Published oilfield units;
/// every closed form is re-derived independently by the checker at 1e-12.
/// (The task brief's "Abkian" is transcribed here as the documented
/// Al-Marhoun (1988) pair of the same family.)

/// Chew & Connally (1959) saturated oil viscosity, cp:
///   mu_os = A muod^B,  A = 10.715 (Rs+100)^-0.515,  B = 5.44 (Rs+150)^-0.338
/// Rs scf/STB >= 0, muod > 0.
double chewConnallySaturatedViscosityCp(double muodCp, double rsScfStb);

/// Petrosky & Farshad (1993) bubble point, psia (T degF):
///   X  = 7.916e-4 API^1.5410 - 4.561e-5 T^1.3911
///   pb = 112.727 Rs^0.577421 / (gamma_g^0.8439 10^X) - 1391.051
double petroskyFarshadBubblePointPsia(double rsScfStb, double gasGravity,
                                      double api, double TF);

/// Petrosky & Farshad (1993) saturated solution GOR, scf/STB (T degF):
///   Rs = [ (p/112.727 + 12.340) gamma_g^0.8439 10^X ]^1.73184
/// The published exponent pair (1.73184, 0.577421) is a rounded inverse
/// (1/1.73184 = 0.5774208...), so the round-trip is consistent to ~1e-6
/// rather than bitwise exact.
double petroskyFarshadRsScfStb(double pPsia, double gasGravity, double api,
                               double TF);

/// Al-Marhoun (1988) bubble point, psia (T degR, gamma_o = 141.5/(131.5+API)):
///   pb = 5.38088e-3 Rs^0.715082 gamma_g^-1.87784 gamma_o^3.1437 T^1.32657
double alMarhounBubblePointPsia(double rsScfStb, double gasGravity, double api,
                                double TR);

/// Al-Marhoun (1988) saturated solution GOR, scf/STB (T degR), the published
/// inverse of the bubble-point form (1/0.715082 ~ 1.3984):
///   Rs = (185.843208 gamma_g^1.87784 gamma_o^-3.1437 T^-1.32657 p)^1.3984
double alMarhounRsScfStb(double pPsia, double gasGravity, double api, double TR);

/// One row of the generated family-2 table.
struct BlackOilTable2Row
{
    double pPsia = 0;
    double rsPF = 0;   // scf/STB, Petrosky-Farshad
    double rsAM = 0;   // scf/STB, Al-Marhoun
    double pbPF = 0;   // psia, Petrosky-Farshad at the declared bubble GOR
    double pbAM = 0;   // psia, Al-Marhoun at the declared bubble GOR
    double muosCC = 0; // cp, Chew-Connally at rsPF
};

struct BlackOilTable2
{
    std::vector<BlackOilTable2Row> rows;
};

/// Build the family-2 table over a declared pressure grid; rsBubbleScfStb and
/// muodCp are declared inputs. T is degF for the PF pair and degR for the
/// Al-Marhoun pair (TR = TF + 459.67 is computed by the caller).
BlackOilTable2 blackOilTableGen2(double gasGravity, double api, double TF,
                                 double TR, double rsBubbleScfStb,
                                 double muodCp,
                                 const std::vector<double>& pressuresPsia);

} // namespace cf::pvt
