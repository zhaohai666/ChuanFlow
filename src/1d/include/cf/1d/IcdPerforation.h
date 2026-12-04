#pragma once

namespace cf
{

/// 5.282: the inflow control device and the perforation set -- the two
/// completion elements that price the flow entering the wellbore.
///
/// ICD (inflow control device): the pressure drop is the superposition of
/// a linear (laminar, Poiseuille) arm and a quadratic (turbulent,
/// Chézy/Bernoulli) arm,
///     dp = a q + b q^2,   q >= 0,
/// and because the superposition is a quadratic in q it INVERTS in closed
/// form -- the flow an imposed drop drives is
///     q = ( -a + sqrt(a^2 + 4 b dp) ) / (2 b),
/// the positive root, with the b -> 0 limit q = dp / a. Both directions
/// are printed and the checker closes them on each other: the forward
/// evaluated at the inverted rate must return the declared drop to
/// round-off. That closure, not a fit, is the whole verification.
///
/// AICD (autonomous ICD): the gas-selective arm. When the arriving fluid
/// carries more free gas than the declared switch GVF, the quadratic arm
/// is multiplied by a declared factor -- the nozzle's gas behaviour --
///     b' = b * (gvf > gvf_switch ? gasQuadraticFactor : 1),
/// and the device is the plain ICD below the switch. One declared number
/// moves one coefficient; the checker arms it and disarms it against the
/// same closed forms.
///
/// Perforation set: the flow through the shaped-charge holes is pure
/// Bernoulli -- kinetic, quadratic, no linear arm -- over the total
/// open-hole area
///     A_p = n_holes * (pi/4) d_hole^2,
/// the bore each charge leaves in the casing and the cement, so
///     dp = rho q^2 / ( 2 (Cd A_p)^2 ),   q = Cd A_p sqrt( 2 dp / rho ).
/// Same closed-form pair, same round-trip closure.
struct InflowControlDevice
{
    double linearCoeff = 0;     // a, Pa per (m3/s) -- the laminar arm
    double quadraticCoeff = 0;  // b, Pa per (m3/s)^2 -- the turbulent arm
    // AICD arm -- off until the switch is declared:
    double gasSwitchGvf = 0;    // (0,1]: above this GVF the nozzle acts
    double gasQuadraticFactor = 1; // >= 0: multiplier on b when switched
    double flowingGvf = 0;      // [0,1]: the GVF of the arriving fluid
};

struct IcdSolution
{
    double quadraticUsed = 0;      // b' after the AICD arm
    double pressureDropFromRate = 0; // a q + b' q^2 at the declared rate
    double rateFromDrop = 0;         // the inverted closed form at the
                                     // declared drop
    double closure = 0;              // dp(q(dp)) - dp, the round trip
};

/// Price one device. Exactly one duty is declared: a `rate` (the drop is
/// the answer) or a `pressureDrop` (the rate is the answer); the other
/// reads 0. Both are refused when both are declared -- the quadratic has
/// one answer per direction, but a case that states both is stating two.
IcdSolution inflowControlDeviceSolve(const InflowControlDevice& d,
                                     double rate, double pressureDrop);

struct PerforationSet
{
    double holeDiameter = 0; // m, the tunnel bore d
    double holeCount = 0;    // total holes across the interval
    double dischargeCoeff = 0; // Cd, in (0,1]
    double fluidDensity = 0;   // kg/m3
};

struct PerforationSolution
{
    double totalArea = 0;            // n pi d L, m2
    double pressureDropFromRate = 0; // the Bernoulli dp at the declared rate
    double rateFromDrop = 0;         // the inverted closed form
    double closure = 0;              // dp(q(dp)) - dp
};

PerforationSolution perforationSetSolve(const PerforationSet& p, double rate,
                                        double pressureDrop);

} // namespace cf
