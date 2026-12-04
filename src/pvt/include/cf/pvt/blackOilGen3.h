#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.315 (D7): black-oil table generation, family 3 — the remaining PIPESIM
/// black-oil generation model arms from the capability-gap list:
/// ElSharkawy (Rs/pb/BoB/VOD/VOS), Hossain
/// (VOD/VOS/VOU), Bergman (VOU), Kartoatmodjo (VOD), Egbogah (VOD), Labedi
/// (PB/VOD). Every constant follows the vendor's published model arms;
/// argument semantics are pinned by the
/// bo_subset_dead_oil_vis / bo_ofvfrn2 dispatchers (model-name table, clamp
/// ranges, Vazquez-Beggs constant match) and by exact inverse-pair
/// consistency (ElSharkawy Rs <-> pb: 1/0.94776 = 1.0551194395205536 and
/// 1/1.18026 = 0.8472709403012895 bitwise). Native oilfield units
/// (psia, degF, scf/STB, rb/STB, cp); the checker re-derives every cell at
/// 1e-12.
///
/// Arms deliberately NOT transcribed (honest boundary, see docs):
///   GHETTO (Rs/pb/CO are 3.9 kB multi-branch routines whose pseudocode
///   truncates; VOD/VOS provenance unknown), ElSharkawy CO/VOU and Labedi
///   PB-adjacent VOS/VPU (caller evidence absent), Kartoatmodjo Rs/pb
///   (no named arm inthe vendor model), BERGMAN dead/saturated (no arms),
///   KOUZEL/KHAN (names exist as dispatcher strings only).

/// ElSharkawy solution GOR, scf/STB (p psia, T degF). Piecewise at API 30:
///   API > 30:  Rs = gamma_g^0.04439 p^0.94776 API^1.1394 10^(0.0008392 T - 2.188)
///   API <= 30: Rs = gamma_g p^1.18026 10^(0.4636 API/T - 1.2179)
double elSharkawyRsScfStb(double api, double gasGravity, double pPsia,
                          double TF);

/// ElSharkawy bubble point, psia — the exact inverse of the Rs form above
/// (Rs scf/STB, T degF):
///   API > 30:  pb = (Rs / (gamma_g^0.04439 API^1.1394 10^(0.0008392 T - 2.188)))^1.0551194395205536
///   API <= 30: pb = (Rs / (gamma_g 10^(0.4636 API/T - 1.2179)))^0.8472709403012895
double elSharkawyBubblePointPsia(double api, double gasGravity,
                                 double rsScfStb, double TF);

/// ElSharkawy saturated oil formation volume factor, rb/STB (T degF):
///   Bo = 1 + 4.0428e-4 Rs + 6.3802e-4 (T-60) + 7.8e-6 Rs (T-60) gamma_g/API
double elSharkawySaturatedOilFvfRbStb(double gasGravity, double api,
                                       double TF, double rsScfStb);

/// ElSharkawy dead oil viscosity, cp (API, T degF):
///   muod = 10^(10^(2.16924 - 0.68875 log10 T - 0.02525 API)) - 1
double elSharkawyDeadOilViscosityCp(double api, double TF);

/// ElSharkawy gas-saturated oil viscosity, cp:
///   muos = 1241.932 (Rs+641.026)^-1.1241 muod^(1768.841 (Rs+1180.335)^-1.06622)
double elSharkawySaturatedViscosityCp(double rsScfStb, double muodCp);

/// Hossain dead oil viscosity, cp (vendor validity band API 10-22.3):
///   muod = 10^(22.13766 - 0.71523 API) T^(0.269024 API - 8.268047)
double hossainDeadOilViscosityCp(double api, double TF);

/// Hossain gas-saturated oil viscosity, cp:
///   muos = [(1.58031e-6 Rs - 1.718831e-3) Rs + 1]
///          * muod^[(3.47559e-6 Rs - 2.052461e-3) Rs + 1]
double hossainSaturatedViscosityCp(double rsScfStb, double muodCp);

/// Hossain undersaturated oil viscosity, cp. X is the saturated viscosity,
/// (p - pb) the drawdown above the bubble point (returned unchanged below):
///   muou = X + (p-pb) 0.004481 [0.555955 X^1.068099 - 0.527737 X^1.063547]
double hossainUndersaturatedViscosityCp(double muosCp, double pPsia,
                                        double pbPsia);

/// Bergman undersaturated oil viscosity, cp (vendor BO_VOU_BERGMAN; no
/// Bergman dead/saturated arm exists, so the reference viscosity is supplied
/// by the caller). L = ln(X), X the reference viscosity:
///   muou = X exp{ [6.5698e-7 L^2 - 1.48211e-5 L + 2.27877e-4]
///                  * (p-pb)^(0.873204 + 0.0224623 L) }
double bergmanUndersaturatedViscosityCp(double muRefCp, double pPsia,
                                        double pbPsia);

/// Kartoatmodjo dead oil viscosity, cp (vendor validity band API 14.4-58.95):
///   muod = 1.6e9 T^-2.8177 (log10 API)^(5.7526 log10 T - 26.9718)
double kartoatmodjoDeadOilViscosityCp(double api, double TF);

/// Egbogah dead oil viscosity, cp (T degF; the Celsius conversion floors
/// T-32 at 1 exactly as the vendor arm does):
///   Tc   = max(T-32, 1) 5/9
///   e    = 389.45/(131.5+API) - 1.7095
///          + (138.585/(131.5+API) - 1.2943) log10 Tc
///   muod = 10^(10^e) - 1
double egbogahDeadOilViscosityCp(double api, double TF);

/// Labedi bubble point, psia (Rs scf/STB, T degF):
///   pb = 21.38 [(Rs/gamma_g)^0.83 10^(0.00091 T - 0.0125 API)]^0.9653
double labediBubblePointPsia(double api, double gasGravity, double rsScfStb,
                             double TF);

/// Labedi dead oil viscosity, cp:
///   muod = 1.6749428760264382e9 / (API^4.7013 T^0.6739)
double labediDeadOilViscosityCp(double api, double TF);

/// One row of the generated family-3 table.
struct BlackOilTable3Row
{
    double pPsia = 0;
    double rsES = 0;      // scf/STB, ElSharkawy (clamped at rsBubble above pb)
    double boES = 0;      // rb/STB, ElSharkawy Bob at the row Rs
    double muodES = 0;    // cp
    double muosES = 0;    // cp, ElSharkawy saturated at rsES
    double muodHossain = 0;
    double muosHossain = 0;
    double muouHossain = 0;
    double muouBergman = 0; // cp, anchored on muosES
    double muodKartoatmodjo = 0;
    double muodEgbogah = 0;
    double muodLabedi = 0;
};

/// Generated table plus the ElSharkawy and Labedi bubble points of the
/// declared bubble GOR.
struct BlackOilTable3
{
    double pbESPsia = 0;
    double pbLabediPsia = 0;
    std::vector<BlackOilTable3Row> rows;
};

/// Build the family-3 table over a declared pressure grid. rsBubbleScfStb is
/// the saturated solution GOR at the bubble point (declared input). The
/// undersaturated viscosity columns anchor on the ElSharkawy bubble point
/// (the vendor model carries no Hossain/Bergman bubble-point arm). Non-positive or
/// out-of-math-domain inputs are refused loudly.
BlackOilTable3 blackOilTableGen3(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb,
                                 const std::vector<double>& pressuresPsia);

} // namespace cf::pvt
