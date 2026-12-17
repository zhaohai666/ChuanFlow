#pragma once

#include <string>
#include <vector>

namespace cf
{

/// 5.513 (DEMISTER): explicit wire-mesh demister pad internals -- pressure
/// drop across the knitted mesh and per-droplet inertial capture efficiency
/// (the internals the separator K-factor sizing in 5.156 / 5.502 / 5.465
/// leaves out).
///
/// (A) Gas-side pressure drop, SI form of the standard correlation
/// (HG/T 21586 Appendix B.1-1; 化工工艺设计手册 eq. (48-8); the wire-mesh
/// demister manuals of Shenghui (2008) and jdzj.com; Boegger brochure
/// printed in mmH2O as f V^2 H rho (1-eps)/(g_c D_w) x 9.81):
///
///   V_g  = Q / S,                  Q actual gas rate, S effective area
///   Re_w = rho_g V_g D_w / mu_g,   wire Reynolds number
///   f    = 5.3 Re_w^(-0.32),       default friction correlation
///   dP   = f V_g^2 H rho_g (1 - eps) / D_w      [Pa]
///
/// with two documented alternatives on the same geometric form: a constant
/// f = 1.5 for metal pads (Boegger brochure; jdzj.com manual) and the
/// sulfuric-acid-plant fit f = 2.3 - 0.16 V_g for D_w = 0.16 mm flat wire
/// (HG/T 21586 B.1-1; 化工工艺设计手册). The sulfuric law is refused when
/// it turns non-positive (V_g >= 14.375 m/s).
///
/// (B) Capture efficiency -- Landahl & Hermann (1949, J. Colloid Sci. 4,
/// 103) single-wire inertial impaction efficiency coupled to the
/// Kleinschmidt multi-layer penetration law:
///
///   Psi   = rho_l d^2 V_g / (18 mu_g D_w)          inertial parameter
///   eta_I = Psi^3 / (Psi^3 + 0.77 Psi^2 + 0.22)    single-wire target
///   alpha = 1 - eps                                 solid volume fraction
///   f_s   = 4 alpha H / (pi D_w (1 - alpha))        swept-fibre fraction
///   eta   = 1 - exp(-f_s eta_I)                     pad grade efficiency
///   eta_bar = sum f_i eta(d_i) / sum f_i            weighted overall
///
/// (eta_I: Landahl & Hermann 1949; UW CEE 490 York Model 421 worksheet;
/// Advances in Mechanical Engineering 2019 eq. (14); the same
/// Psi^3/(Psi^3+0.77 Psi^2+0.22) target with the interception branch in
/// 河北工程大学学报 eq. (17). The 1 - exp(-4 alpha H eta /(pi D (1-alpha)))
/// penetration law: University of Washington demister worksheet
/// (Kleinschmidt equation); Advances in Mechanical Engineering 2019 eq.
/// (11); KONA 32 (2015) eq. (1); 河北工程大学学报 eq. (18).) Interception
/// and Brownian diffusion are deliberately not modelled: the interception
/// formula seen in one vendor brochure could not be confirmed by a second
/// independent source, and both mechanisms are negligible for demister
/// droplets (>= 5 um at ambient conditions). No Cunningham slip correction
/// (Cc = 1, droplets far larger than the gas mean free path).
///
/// The declared droplet distribution is re-used in the same style as 5.510
/// (droplet diameters with one mass fraction each, positive sum). The pad
/// is sized dry: liquid loading, holdup, flooding/re-entrainment and
/// coalescer-plate (vane) internals are outside this model's boundary.
struct DemisterPad
{
    double gasRate = 0;        // Q, m3/s at operating conditions
    double gasArea = 0;        // S, m2 effective mesh cross-section
    double gasDensity = 0;     // rho_g, kg/m3
    double gasViscosity = 0;   // mu_g, Pa s
    double liquidDensity = 0;  // rho_l, kg/m3
    double padThickness = 0;   // H, m in the gas flow direction
    double wireDiameter = 0;   // D_w, m
    double voidage = 0;        // eps, void fraction in (0, 1)
    std::string frictionLaw = "correlation"; // correlation | metal | sulfuric
    std::vector<double> diameters; // droplets, m, > 0
    std::vector<double> fractions; // one per droplet, >= 0, sum > 0
};

struct DemisterPoint
{
    double diameter = 0;    // d, m
    double stokes = 0;      // Psi, inertial impaction parameter
    double target = 0;      // eta_I, single-wire inertial target efficiency
    double efficiency = 0;  // eta(d), pad grade efficiency in [0, 1)
};

struct DemisterSolution
{
    std::string frictionLaw;
    double gasVelocity = 0;      // V_g = Q/S, m/s
    double wireReynolds = 0;     // Re_w
    double frictionFactor = 0;   // f
    double pressureDrop = 0;     // dP, Pa
    double solidFraction = 0;    // alpha = 1 - eps
    double sweep = 0;            // f_s = 4 alpha H/(pi D_w (1-alpha))
    double overallEfficiency = 0; // eta_bar in [0, 1]
    std::vector<DemisterPoint> points; // one per declared diameter
};

/// Price a wire-mesh demister pad. See the envelope above.
DemisterSolution demisterSolve(const DemisterPad& c);

} // namespace cf
