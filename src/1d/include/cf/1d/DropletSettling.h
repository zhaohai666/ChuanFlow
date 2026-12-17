#pragma once

#include <vector>

namespace cf
{

/// 5.510 (DRPSET): droplet free-settling (terminal) velocity and gravity
/// separation in a horizontal gas space -- the droplet physics behind the
/// Souders-Brown separator sizing already carried by the P10 separator
/// (5.156), the three-phase rating (5.502) and the slug catcher (5.465),
/// which only take the K factor as a declared number.
///
/// (A) Terminal velocity of a spherical droplet of diameter d falling under
/// gravity through gas of density rho_g, viscosity mu_g:
///
///   drag balance:  (pi/6) d^3 (rho_l - rho_g) g
///                    = C_D (pi/4) d^2 rho_g u_t^2 / 2
///   hence          u_t = sqrt( 4 g d (rho_l - rho_g) / (3 rho_g C_D) ),
///                  Re  = rho_g u_t d / mu_g,
///   drag law:      C_D = (24/Re) (1 + 0.15 Re^0.687)   for Re <= 1000
///                  C_D = 0.44                         for Re > 1000.
/// (Schiller, L. & Naumann, Z. (1933), "Ueber die grundlegenden
/// Berechnungen bei der Schwerkraft-Aufbereitung", VDI-Zeitschrift 77,
/// 318-320; Clift, Grace & Weber (1978), "Bubbles, Drops and Particles";
/// the 24/Re (1+0.15 Re^0.687) / 0.44 pair is also the drag law printed in
/// the NeqSim DropletSettlingCalculator javadoc, the NovaSolver sphere-drag
/// verification note and standard two-phase lecture notes.) The Stokes
/// limit u_s = g d^2 (rho_l - rho_g)/(18 mu_g) is reported beside the drag
/// solution; because C_D >= 24/Re on both branches, u_s is an upper bound
/// of u_t and the drag ratio u_t/u_s lies in (0,1].
///
/// The implicit pair (u_t, C_D(Re)) is solved by bracketed bisection on
/// [0, u_hi] with u_hi = sqrt(4 g d (rho_l-rho_g)/(3 rho_g * 0.44)): the
/// Schiller-Naumann C_D is strictly decreasing on (0, 1000] from infinity
/// to about 0.4385, and the Newton branch is the constant 0.44, so the
/// residual u - sqrt(.../C_D(Re(u))) is negative below the root and
/// non-negative at u_hi (where C_D <= 0.44 either way); the bracket cannot
/// miss the root.
///
/// (B) Gravity separation in a horizontal gas space (declared gas rate
/// Q_g, gas cross area A_g, effective length L_eff, gas height H_g):
///
///   u_g = Q_g / A_g,  t_res = L_eff / u_g,
///   settling demand   u_set = H_g / t_res = H_g u_g / L_eff,
///   cut diameter      d_cut: u_t(d_cut) = u_set,
///   grade efficiency  eta(d) = min(1, u_t(d) t_res / H_g),
///   overall           eta_bar = sum f_i eta_i / sum f_i.
///
/// (the criterion "settling distance H in the gas residence time L/v" is
/// the GPSA Section 7 separator-sizing relation printed by the Enground
/// horizontal separator sizing sheet as Length/V_g >= H/V_t and the
/// gravity-separation window criterion; the grade-efficiency formula is the
/// ideal plug-flow settling fraction of that criterion.) d_cut is bracketed
/// from below by the Stokes diameter d_s = sqrt(18 mu u_set/(g (rho_l -
/// rho_g))) (u_t(d_s) <= u_set because u_t <= u_s) and above by doubling
/// until u_t >= u_set, then bisected. The efficiency of the cut diameter is
/// exactly 1 by construction.
///
/// Everything outside the envelope is refused loudly: non-positive or
/// non-finite densities/viscosity/gravity, a liquid not heavier than the
/// gas, no droplets, non-positive/non-finite droplet diameters, a declared
/// separation with non-positive/non-finite rate/area/length/height,
/// fractions missing or not matching the droplets, negative/non-finite
/// fractions or a zero fraction sum, and a cut diameter that leaves the
/// 10 m envelope.
struct DropletSettlingCase
{
    double gasDensity = 0;    // rho_g, kg/m3
    double gasViscosity = 0;  // mu_g, Pa s
    double liquidDensity = 0; // rho_l, kg/m3
    double gravity = 9.80665; // g, m/s2
    std::vector<double> diameters; // droplets, m, > 0

    // Gravity-separation arm (optional).
    bool separationOn = false;
    double gasRate = 0;        // Q_g, m3/s at operating conditions
    double gasArea = 0;        // A_g, m2 cross-section available to gas
    double effectiveLength = 0; // L_eff, m
    double gasHeight = 0;      // H_g, m settling height
    std::vector<double> fractions; // one per droplet, >= 0, sum > 0
};

struct DropletSettlingPoint
{
    double diameter = 0;       // d, m
    double velocity = 0;       // u_t, m/s
    double reynolds = 0;       // Re at u_t
    double drag = 0;           // C_D at Re
    double stokes = 0;         // g d^2 (rho_l - rho_g)/(18 mu_g), m/s
    double ratio = 0;          // u_t / stokes, in (0, 1]
    double efficiency = 0;     // eta(d), 0 when separation is off
};

struct DropletSettlingSolution
{
    std::vector<DropletSettlingPoint> points; // one per declared diameter

    bool separationOn = false;
    double gasVelocity = 0;      // u_g = Q_g/A_g, m/s
    double residenceTime = 0;    // t_res = L_eff/u_g, s
    double requiredVelocity = 0; // u_set = H_g/t_res, m/s
    double cutDiameter = 0;      // d_cut, m
    double overallEfficiency = 0; // fraction in [0,1]
};

/// Terminal velocity of one spherical droplet under the declared drag law.
/// Returns the velocity and fills Re, C_D and the Stokes reference. Valid
/// for positive d, positive densities with rho_l > rho_g, positive mu and g;
/// callers validate first.
double dropletTerminalVelocity(double d, double gasDensity,
                               double gasViscosity, double liquidDensity,
                               double gravity, double& reynolds,
                               double& drag);

/// Price one droplet-settling case. See the envelope above.
DropletSettlingSolution dropletSettlingSolve(const DropletSettlingCase& c);

} // namespace cf
