#pragma once

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h" // kGasConstant

namespace cf::pvt
{

/// Gas-hydrate dissociation equilibrium line in the Clausius–Clapeyron
/// (constant-enthalpy) limit, written about a declared reference point:
///
///   ln(p / pRef) = -(dH / R) (1/T - 1/Tref)
///   p_eq(T)      = pRef * exp[-(dH / R) (1/T - 1/Tref)]
///
/// with pRef the dissociation pressure (Pa) at Tref (K), dH the molar
/// dissociation enthalpy (J/mol) and R = kGasConstant. This is the same
/// integrated van't Hoff / Clausius–Clapeyron form used by WaxSolubility,
/// applied to the solid hydrate <-> water + gas equilibrium; it assumes ideal
/// gas and temperature-independent dH. p_eq = pRef at T = Tref and rises
/// steeply with T for positive dH.
///
/// Nothing is tabulated: Tref, pRef and dH are declared by the caller, so a
/// checker can reproduce the curve with nothing but math.exp and the three
/// declared constants. Distinct from the 1D kinetic hydrate model
/// (`TwoFluidHydrate`, which stores a curveA/curveB ln(p) line): this is a
/// standalone pvt-layer equilibrium function usable by any caller.
///
/// @param T     absolute temperature, K (must be > 0)
/// @param Tref  reference temperature, K (must be > 0)
/// @param pRef  reference dissociation pressure, Pa (must be > 0)
/// @param dH    molar dissociation enthalpy, J/mol
/// @return      equilibrium dissociation pressure, Pa
scalar hydrateEquilibriumPressure(scalar T, scalar Tref, scalar pRef, scalar dH);

/// Inverse: equilibrium temperature at a given pressure (same closed form),
/// useful for a temperature-driven kinetic model.
///   T_eq(p) = 1 / (1/Tref - (R/dH) ln(p/pRef))
scalar hydrateEquilibriumTemperature(scalar p, scalar Tref, scalar pRef, scalar dH);

/// 5.261 (D7): Palliser-type hydrate dissociation line, quadratic in 1/T with
/// fully declared coefficients (Palliser & Sloan-style log10 form used for
/// drilling-fluid hydrate windows; the case pins the line through published
/// pure-CH4 equilibrium points):
///
///   log10(p / Pa) = A + B/T + C/T^2
///
///   p_eq(T) = 10^(A + B/T + C/T^2)
///
/// The inverse T_eq(p) solves C x^2 + B x + (A - log10 p) = 0 for x = 1/T and
/// returns the root closest to the declared guess 1/Tguess, so both branches
/// of the quadratic are addressable without ambiguity. T [K] positive;
/// p > 0; the discriminant must be non-negative (loudly refused otherwise).
scalar hydrateEquilibriumPressureQuadratic(scalar T, scalar A, scalar B, scalar C);
scalar hydrateEquilibriumTemperatureQuadratic(scalar p, scalar A, scalar B,
                                              scalar C, scalar Tguess);

/// 5.261 (D7): Hammerschmidt (1934) thermodynamic-inhibitor temperature
/// depression of the hydrate equilibrium line, in K (and degF identically):
///
///   dT = KH * w / (M * (100 - w))
///
/// w = inhibitor weight percent in the aqueous phase (0 <= w < 100), M the
/// inhibitor molar mass (g/mol), KH the published cryoscopic constant:
/// methanol KH = 2335 (M = 32.04), MEG KH = 2222 (M = 62.07). The depression
/// is positive, strictly increasing and convex in w — the checker pins the
/// direction and the closed-form magnitude at 1e-12.
scalar hydrateInhibitorTemperatureDepression(scalar w, scalar KH, scalar M);

/// Batch-7 (methanol dosage): the INVERSE of the Hammerschmidt line — the
/// aqueous weight percent w (0..100) that delivers a target depression dT
/// (K, the subcooling plus any declared safety margin):
///
///   w = 100 M dT / (KH + M dT)
///
/// exactly inverts dT = KH w / (M (100 - w)); the checker round-trips it
/// against the forward function. dT >= 0 (dT = 0 -> w = 0); KH, M > 0.
scalar hydrateInhibitorWeightPercent(scalar dT, scalar KH, scalar M);

/// Batch-7: the inhibitor MASS RATE (kg/s) to hold weight percent w in an
/// aqueous stream flowing at waterMassRate (kg/s). w is the fraction of the
/// FINAL aqueous phase (inhibitor + water), so
///
///   rate = waterMassRate * w / (100 - w)
///
/// — w = 0 -> 0, w -> 100 diverges (loudly refused at w >= 100). The vapor
/// -phase loss, when a case wants it, is a DECLARED extra fraction on top of
/// this aqueous rate, never a fabricated vendor constant.
scalar hydrateInhibitorMassRate(scalar waterMassRate, scalar w);

} // namespace cf::pvt
