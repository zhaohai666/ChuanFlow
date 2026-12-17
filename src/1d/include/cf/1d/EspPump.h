#pragma once

namespace cf
{

/// An electrical submersible pump (ESP) as a steady point element: a
/// centrifugal machine whose head curve is anchored at a declared best-
/// efficiency point and whose off-design behaviour follows the
/// affinity laws. The multiphase arm treats the mixture as a
/// homogeneous fluid whose density is the GVF-weighted sum of the
/// liquid and gas densities -- no slip, no correlation, just the
/// mixture density that prices the pressure rise.
///
/// The head curve at the rated speed is the same quadratic family the
/// compressor's pressure-ratio curve carries in 5.156, read in metres
/// of head instead of ratio:
///     H_rated(q) = H_shutoff - (H_shutoff - H_bep) (q / Q_bep)^2
/// The BEP is the anchor: H_rated(Q_bep) = H_bep, H_rated(0) = H_shutoff.
///
/// The affinity laws map the rated curve to any operating speed:
///     q' = r q,  H' = r^2 H,  P' = r^3 P,
/// with r = n / n_rated. The head at the operating speed is therefore
///     H(q; n) = r^2 H_rated(q / r),
/// and the BEP moves to (r Q_bep, r^2 H_bep) with shaft power r^3 of
/// the rated BEP shaft power. The three exponents 1/2/3 are the
/// affinity triple the checker re-derives independently.
///
/// The multiphase arm: the mixture density is
///     rho_mix = rho_L (1 - GVF) + rho_G GVF,
/// and the pressure rise the machine delivers is rho_mix g H. The
/// hydraulic power is the product dp * q, the shaft power is that
/// divided by the declared BEP efficiency. The efficiency is not
/// re-priced off the BEP -- that is a curve fit, not a closed form,
/// and the task asks for the BEP point alone.
///
/// 5.504 advanced lifts (all opt-in; every default leaves the base
/// solve bit-identical):
///
/// Gas handling -- a rotary gas separator at the pump intake removes a
/// declared fraction eps_sep of the free gas. With q_G = GVF q_tot and
/// q_L = (1 - GVF) q_tot the gas left is (1 - eps_sep) q_G, so the GVF
/// the stages see is
///     GVF_p = (1 - eps_sep) GVF / (1 - eps_sep GVF).
/// eps_sep = 0 reproduces GVF exactly (the operation is skipped).
///
/// Viscosity correction -- ANSI/HI 9.6.7-2010 (metric form), applied
/// when viscosityCSt > 0. The parameter
///     B = 16.5 nu^0.5 H_bep^0.0625 / (Q_bep^0.375 N^0.25)
/// takes nu in cSt, H_bep in m, Q_bep in m3/h and N = ratedSpeed in rpm
/// (the speed at which the declared BEP is quoted). B <= 1 is the
/// negligible-viscosity branch (all factors exactly 1); B > 40 is
/// outside the standard's empirical basis and is refused. For
/// 1 < B <= 40:
///     C_Q = 2.71^(-0.165 (log10 B)^3.15)
///     C_H = 1 - (1 - C_Q) (Q_w / Q_BEP,w)^0.75   (x = q / (r Q_bep))
///     C_eta = B^(-0.0547 B^0.69)
/// and the viscous duty is Q_v = C_Q Q_w, H_v = C_H H_w,
/// eta_v = C_eta eta_bep. The flow ratio in C_H is the water-basis
/// duty fraction at the operating speed, so at BEP C_H = C_Q.
///
/// Motor-cable thermal check -- declared as one consistent block (any
/// of the keys present requires all). Motor input P_in = P_shaft/eta_m;
/// three-phase line current I = P_in/(sqrt(3) U pf); cable copper loss
/// with a temperature-dependent resistance R(T) = R20 (1 + alpha (T -
/// 293.15)), alpha = 0.00393 1/K, R20 = r_per_km L/1000:
///     P_cu = P0 [1 + alpha (T_w - 293.15)] / [1 - P0 alpha R_th,c],
///     P0 = 3 I^2 R20,   T_c = T_w + R_th,c P_cu,
///     T_m = T_w + R_th,m (P_in - P_shaft).
/// The denominator is the electro-thermal stability margin; a
/// non-positive value is refused as a thermal runaway. Temperatures and
/// limits are in K.
struct EspPump
{
    double ratedSpeed = 0;      // rpm, the speed at which the curve is
                                // declared
    double operatingSpeed = 0;  // rpm, the speed the duty point runs at
    double bepFlow = 0;         // m3/s at rated speed
    double bepHead = 0;         // m at rated speed
    double shutoffHead = 0;     // m at rated speed, >= bepHead
    double bepEfficiency = 0;   // (0,1], the BEP efficiency
    double operatingFlow = 0;   // m3/s at operating speed (the duty)
    double gasVolumeFraction = 0; // GVF at suction, [0,1)
    double liquidDensity = 0;   // kg/m3
    double gasDensity = 0;      // kg/m3 (required when GVF > 0)

    // 5.504 gas separator: fraction of free gas removed at the intake.
    double gasSeparatorEfficiency = 0; // [0,1]

    // 5.504 ANSI/HI 9.6.7 viscosity correction (0 disables; ignored <= 1 cSt
    // through the B <= 1 branch).
    double viscosityCSt = 0;

    // 5.504 motor-cable thermal block (active iff hasThermal).
    bool hasThermal = false;
    double motorEfficiency = 0;        // (0,1]
    double motorVoltage = 0;           // V, line-to-line RMS
    double powerFactor = 0;            // (0,1]
    double cableLength = 0;            // m
    double cableResistancePerKm = 0;   // ohm/km per conductor at 20 C
    double cableThermalResistance = 0; // K/W conductor to well fluid
    double cableTemperatureLimit = 0;  // K
    double motorThermalResistance = 0; // K/W motor losses to well fluid
    double motorTemperatureLimit = 0;  // K
    double wellTemperature = 0;        // K
};

struct EspPumpSolution
{
    double speedRatio = 0;       // r = n / n_rated
    double head = 0;             // m at (q, n), water curve
    double mixtureDensity = 0;   // kg/m3 (after gas separation)
    double pressureRise = 0;     // Pa: rho_mix g H
    double hydraulicPower = 0;   // W: dp * q
    double shaftPower = 0;       // W: / eta_bep
    double bepFlowAtSpeed = 0;   // r Q_bep
    double bepHeadAtSpeed = 0;   // r^2 H_bep
    double bepPowerAtSpeed = 0;  // r^3 P_bep_rated (shaft power at BEP)
    double ratedBepShaftPower = 0;

    // 5.504 gas separator arm.
    double pumpGasVolumeFraction = 0; // GVF seen by the stages
    double removedGasFraction = 0;    // eps_sep * GVF (of suction volume)

    // 5.504 viscosity arm: water values are the base fields above; the
    // viscous duty is the corrected set.
    double viscosityParameter = 0;    // B
    double flowCorrection = 1;        // C_Q
    double headCorrection = 1;        // C_H
    double efficiencyCorrection = 1;  // C_eta
    double viscousFlow = 0;           // m3/s
    double viscousHead = 0;           // m
    double viscousEfficiency = 0;     // (0,1]
    double viscousPressureRise = 0;   // Pa
    double viscousHydraulicPower = 0; // W
    double viscousShaftPower = 0;     // W

    // 5.504 motor-cable thermal arm (zero when inactive).
    double motorInputPower = 0;   // W
    double lineCurrent = 0;       // A
    double cableLoss = 0;         // W
    double cableTemperature = 0;  // K
    double motorLoss = 0;         // W
    double motorTemperature = 0;  // K
};

EspPumpSolution espPumpSolve(const EspPump& pump);

} // namespace cf
