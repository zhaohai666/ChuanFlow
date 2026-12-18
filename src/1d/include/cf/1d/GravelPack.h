#pragma once

#include <string>

namespace cf
{

/// 5.529 (GPACK): gravel-pack completion hydraulics -- packed-bed pressure
/// drop through the gravel-filled annulus of a cased/gravel-packed well
/// completion, from the Ergun (1952) packed-bed law and the Kozeny-Carman
/// permeability. The audit's "complex wellbore / completion" row lists a
/// gravel pack among the missing completion models: the tree has IPR forms,
/// perforation and ICD point elements, but no packed-bed pressure drop.
///
/// Packed-bed acoustics-free closure (Ergun, S. (1952), "Fluid flow through
/// packed columns", Chem. Eng. Prog. 48, 89-94):
///
///   -dp/dx = 150 mu (1-eps)^2 / (eps^3 d_p^2) * v_s
///          + 1.75 rho (1-eps) / (eps^3 d_p) * v_s^2
///
/// with v_s the superficial velocity (flow rate over the open cross-section),
/// d_p the gravel particle diameter and eps the bed voidage. The same pair is
/// printed by every packed-bed reference (McCabe, Smith & Harriott, Unit
/// Operations of Chemical Engineering ch. 7; Bird, Stewart & Lightfoot,
/// Transport Phenomena ch. 6; Dullien, Porous Media ch. 3). Its viscous
/// constant 150 and its inertial constant 1.75 are the published values.
///
/// The permeability follows from the same viscous term,
///   k_Ergun  = d_p^2 eps^3 / (150 (1-eps)^2),
/// and sits beside the Kozeny-Carman reading
///   k_KC     = d_p^2 eps^3 / (180 (1-eps)^2)
/// (Kozeny 1927; Carman 1937; Bear, Dynamics of Fluids in Porous Media ch. 5;
/// McCabe et al. ch. 7). The two differ only by 150/180 = 5/6 -- the Ergun
/// 150 is the same Kozeny constant calibrated with the 1.75 inertial term --
/// so both are reported and the pressure drop uses the Ergun pair.
///
/// The Ergun inertial coefficient beta = 1.75 (1-eps)/(eps^3 d_p) [1/m]
/// gives the Forchheimer form of the same law:
///   -dp/dx = mu v_s / k_Ergun + beta rho v_s^2.
///
/// Two geometries are closed:
///
///   linear: constant cross-section A and packed length L, v_s = Q/A,
///           dp = [150 mu (1-eps)^2/(eps^3 d_p^2) v_s
///                 + 1.75 rho (1-eps)/(eps^3 d_p) v_s^2] L.
///   radial: gravel-filled annulus between the screen/casing inner radius
///           r_i and the open-hole outer radius r_o over the packed height h.
///           Integrating the same law with v_s(r) = Q/(2 pi r h) from r_i to
///           r_o gives the two closed forms
///             dp_visc  = A1 Q/(2 pi h) ln(r_o/r_i),
///             dp_inert = A2 (Q/(2 pi h))^2 (1/r_i - 1/r_o),
///           with A1, A2 the Ergun coefficients above.
///
/// Everything outside the physical envelope is refused loudly: non-positive
/// d_p, mu, rho or height/length/area, voidage outside (0, 1), a negative
/// rate, an unknown geometry word, innerRadius <= 0, outerRadius <=
/// innerRadius, and geometry keys that belong to the other shape. Rate 0 is
/// legal and prices to dp = 0.
struct GravelPack
{
    double particleDiameter = 0; // d_p, m
    double voidage = 0;          // eps, in (0, 1)
    double viscosity = 0;        // mu, Pa s
    double density = 0;          // rho, kg/m3
    double rate = 0;             // Q, m3/s, >= 0
    std::string geometry = "radial"; // "radial" or "linear"
    double innerRadius = 0;      // radial: r_i, m
    double outerRadius = 0;      // radial: r_o, m
    double height = 0;           // radial: h, m
    double length = 0;           // linear: L, m
    double area = 0;             // linear: A, m2
};

struct GravelPackSolution
{
    std::string geometry; // "radial" or "linear"
    double kKozeny = 0; // d_p^2 eps^3/(180 (1-eps)^2), m2
    double kErgun = 0;  // d_p^2 eps^3/(150 (1-eps)^2), m2
    double beta = 0;    // 1.75 (1-eps)/(eps^3 d_p), 1/m
    double velocity = 0; // radial: superficial at r_i; linear: Q/A, m/s
    double reynolds = 0; // rho velocity d_p / mu
    double dpVisc = 0;   // Pa
    double dpInert = 0;  // Pa
    double dp = 0;       // Pa, dpVisc + dpInert
};

/// Solve one gravel-pack element; throws cf::Error (cfFatal) on any
/// out-of-envelope input.
GravelPackSolution gravelPackSolve(const GravelPack& c);

} // namespace cf
