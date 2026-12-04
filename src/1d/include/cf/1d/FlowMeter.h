#pragma once

namespace cf
{

/// 5.283: the differential-pressure flow meter -- the orifice plate law
/// as the closed form it is, with the diameter ratio's own envelope.
///
/// The mass rate through a concentric orifice in a circular pipe is the
/// Bernoulli flux through the throat corrected for the approach velocity
/// and (in gas) the expansion of the fluid through the plate:
///     q_m = Cd / sqrt(1 - beta^4) * eps * (pi/4) d^2 sqrt( 2 rho_1 dp ),
/// with beta = d / D the diameter ratio, d the bore, D the pipe, rho_1
/// the upstream density and dp = p_1 - p_2 the measured differential.
/// The 1/sqrt(1-beta^4) is the velocity-of-approach factor -- Bernoulli
/// between the pipe and the throat with continuity, nothing fitted.
///
/// The expansibility eps is 1 for an incompressible fill; for a gas it
/// is the ISO 5167-2 form priced on the measured pressures,
///     eps = 1 - (0.351 + 0.256 beta^4 + 0.93 beta^8)
///               (1 - (p_2/p_1)^(1/kappa)),
/// which tends to 1 as dp -> 0 and to the full expansion as the gas
/// drops through the plate. The coefficients of that bracket are the
/// published Reader-Harris/Gallagher expansion approximation -- the one
/// place in this increment where a published constant is adopted, and it
/// is the standard the meter is sold against.
///
/// The envelope: beta must lie in (0,1). A beta of 1 divides the
/// approach factor by zero -- a plate that is the whole pipe is not a
/// meter -- and past it the throat is larger than the pipe, which is
/// the geometry the kernel refuses loudly. dp < 0 (the taps read
/// backwards) is refused; dp = 0 passes zero.
struct FlowMeter
{
    double pipeDiameter = 0;      // D, m
    double beta = 0;              // d/D, must be in (0,1)
    double dischargeCoeff = 0;    // Cd > 0 (an orifice runs ~0.6)
    double upstreamPressure = 0;  // Pa abs
    double downstreamPressure = 0; // Pa abs, in [0, p_1)
    double upstreamDensity = 0;   // kg/m3 at the upstream tap
    double kappa = 0;             // > 1 switches the gas expansibility on;
                                  // 0 leaves the liquid eps = 1
};

struct FlowMeterReading
{
    double differentialPressure = 0; // dp, Pa
    double expansibility = 1;        // eps
    double massRate = 0;             // kg/s
    double volumetricRate = 0;       // q_m / rho_1, m3/s at pipe conditions
};

FlowMeterReading flowMeterSolve(const FlowMeter& m);

} // namespace cf
