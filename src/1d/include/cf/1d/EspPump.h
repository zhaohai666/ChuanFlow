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
};

struct EspPumpSolution
{
    double speedRatio = 0;       // r = n / n_rated
    double head = 0;             // m at (q, n)
    double mixtureDensity = 0;   // kg/m3
    double pressureRise = 0;     // Pa: rho_mix g H
    double hydraulicPower = 0;   // W: dp * q
    double shaftPower = 0;       // W: / eta_bep
    double bepFlowAtSpeed = 0;   // r Q_bep
    double bepHeadAtSpeed = 0;   // r^2 H_bep
    double bepPowerAtSpeed = 0;  // r^3 P_bep_rated (shaft power at BEP)
    double ratedBepShaftPower = 0;
};

EspPumpSolution espPumpSolve(const EspPump& pump);

} // namespace cf
