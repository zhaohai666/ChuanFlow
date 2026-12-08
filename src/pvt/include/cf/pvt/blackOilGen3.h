#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.315 (D7): black-oil table generation, family 3 — the remaining
/// black-oil generation model arms from the capability-gap list:
/// ElSharkawy (Rs/pb/BoB/VOD/VOS), Hossain
/// (VOD/VOS/VOU), Bergman (VOU), Kartoatmodjo (VOD), Egbogah (VOD), Labedi
/// (PB/VOD), Vazquez-Beggs (PB), Beggs-Robinson (VOD/VOS), Khan (VOU),
/// Kouzel (VOU) and De Ghetto (VOU). Every constant is the published
/// correlation constant; argument semantics follow the published variable
/// lists and validity bands, and exact inverse-pair
/// consistency (ElSharkawy Rs <-> pb: 1/0.94776 = 1.0551194395205536 and
/// 1/1.18026 = 0.8472709403012895 bitwise; Vazquez-Beggs Rs <-> pb to the
/// published rounded precision). Native oilfield units
/// (psia, degF, scf/STB, rb/STB, cp); the checker re-derives every cell at
/// 1e-12.
///
/// Published-model arms added in this pass (all from public literature,
/// native published units):
///   Vazquez-Beggs (JPT 32:968, 1980) bubble point; Beggs-Robinson (SPE
///   4696, 1975) dead/saturated viscosity (the BlackOil.h primitives, which
///   the published constants reproduce exactly); Khan et al. (1987)
///   undersaturated viscosity; Kouzel (Hydroc. Process. 44:120, March 1965)
///   undersaturated viscosity; De Ghetto et al. (1991/1994) undersaturated
///   viscosity bands (the family listed as JOGHETTI/GHETTO).
///
/// Arms deliberately NOT implemented (honest boundary, see docs):
///   GHETTO Rs/pb/CO (multi-branch forms whose published coefficient tables
///   could not be verified; VOD/VOS provenance unknown), ElSharkawy CO/VOU
///   and Labedi PB-adjacent VOS/VPU (no published arm), Kartoatmodjo Rs/pb
///   (no published arm in the model set), BERGMAN dead/saturated (no arms),
///   Khan et al. at-bubble-point equation (published only as a figure; the
///   undersaturated arm anchors on a caller-supplied reference viscosity),
///   De Ghetto heavy-oil band (the open-literature transcription carries a
///   negative intercept that returns non-physical values; the arm is inert
///   there and above the published API 31.1 ceiling).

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

/// Vazquez-Beggs (Vazquez & Beggs, JPT 32:968-970, 1980; SPE 9252) bubble
/// point, psia (Rs scf/STB, T degF, T+459.67 degR as in the published Rs
/// arm). Published branch constants (API <= 30 / API > 30):
///   pb = a1 (Rs/gamma_g)^a2 exp(a3 API / T[degR])
///   a1 = 20.7880 / 29.7818, a2 = 0.9143 / 0.8425, a3 = -23.5202 / -20.1609
/// These are the published rounded inverse of the Vazquez-Beggs solution-GOR
/// arm Rs = C1 gamma_g p^C2 exp(C3 API/T): a2 = 1/C2, a3 = -C3/C2 and
/// a1 = (1/C1)^a2 hold to the printed precision.
double vazquezBeggsBubblePointPsia(double api, double gasGravity,
                                   double rsScfStb, double TF);

/// Khan et al. (1987, Saudi Arabian crude oils) undersaturated oil
/// viscosity, cp. muos is the saturated (bubble-point) reference viscosity,
/// (p - pb) the drawdown above the bubble point (returned unchanged below);
/// p psia. The at-bubble-point equation is published only as a figure, so
/// the reference viscosity is supplied by the caller.
///   muou = muos exp[9.6e-5 (p - pb)]
double khanUndersaturatedViscosityCp(double muosCp, double pPsia,
                                     double pbPsia);

/// Kouzel (Hydrocarbon Processing 44:120, March 1965) undersaturated oil
/// viscosity, cp, Barus exponential with the exponent correlated on the
/// bubble-point viscosity (95 data points); p psia, returned unchanged
/// below pb:
///   muou = muos exp[alpha (p - pb)],
///   alpha = 5.50318e-5 + 3.77163e-5 muos^0.278   [1/psi]
double kouzelUndersaturatedViscosityCp(double muosCp, double pPsia,
                                       double pbPsia);

/// De Ghetto et al. (1991/1994, heavy/extra-heavy Mediterranean Basin,
/// Africa and Persian Gulf oils; the family listed as JOGHETTI/GHETTO)
/// undersaturated oil viscosity, cp; p psia, returned unchanged below pb
/// and outside the published bands. muos the saturated, muod the dead-oil
/// reference viscosity:
///   API <= 10:
///     muou = muos + 10^-2.19 muod^1.055 pb^0.3132 10^(-0.0099 API)
///            (p/pb - 1)
///   22.3 < API <= 31.1:
///     muou = muos + 10^-3.8055 muod^1.4131 pb^0.6957 10^(-0.00288 API)
///            (p/pb - 1)
/// The heavy-oil band (10 < API <= 22.3) is inert: its open-literature
/// transcription carries a negative intercept (the original table could not
/// be verified) that returns non-physical values.
double joghettiUndersaturatedViscosityCp(double api, double muodCp,
                                         double muosCp, double pPsia,
                                         double pbPsia);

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
    double muodBeggsRobinson = 0; // cp
    double muosBeggsRobinson = 0; // cp, saturated at the row Rs
    double muouKhan = 0;          // cp, anchored on muosES
    double muouKouzel = 0;        // cp, anchored on muosES
    double muouJoghetti = 0;      // cp, anchored on muosES/muodES
};

/// Generated table plus the ElSharkawy, Labedi and Vazquez-Beggs bubble
/// points of the declared bubble GOR.
struct BlackOilTable3
{
    double pbESPsia = 0;
    double pbLabediPsia = 0;
    double pbVazquezBeggsPsia = 0;
    std::vector<BlackOilTable3Row> rows;
};

/// Build the family-3 table over a declared pressure grid. rsBubbleScfStb is
/// the saturated solution GOR at the bubble point (declared input). The
/// undersaturated viscosity columns anchor on the ElSharkawy bubble point
/// (the Hossain/Bergman/Khan/Kouzel/De Ghetto families publish no
/// bubble-point arm). Non-positive or out-of-math-domain inputs are refused
/// loudly.
BlackOilTable3 blackOilTableGen3(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb,
                                 const std::vector<double>& pressuresPsia);

} // namespace cf::pvt
