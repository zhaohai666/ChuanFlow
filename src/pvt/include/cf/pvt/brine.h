#pragma once

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.262 (D7): brine (formation water) properties, McCain (1991, J. Can. Pet.
/// Technol. 30(5)) family, in the published oilfield units with an SI adapter.
/// The defining consistency anchor: at salinity S = 0 every property reduces
/// EXACTLY to the pure-water closed form (the polynomial terms drop out), so a
/// checker can prove the S = 0 twin bitwise against the pure-water expressions.

/// lb/ft3 -> kg/m3 conversion used by the SI adapter (declared constant).
inline constexpr scalar kLbFt3ToKgM3 = 16.018463374;

/// McCain (1991) formation-water density at standard conditions (14.7 psia,
/// 60 degF), lb/ft3, S = total dissolved solids in weight percent (0..30):
///   rho_w = 62.368 + 0.438603 S + 1.60074e-3 S^2
/// S = 0 gives the pure-water 62.368 lb/ft3 exactly.
scalar brineDensityStdLbFt3(scalar salinityWtPct);

/// SI adapter: kg/m3 (multiplies the declared constant kLbFt3ToKgM3).
scalar brineDensityStdKgM3(scalar salinityWtPct);

/// McCain (1991) brine viscosity at 1 atm, cp (T degF, S wt% 0..26):
///   mu_w1 = A T^-B
///   A = 109.574 - 8.40564 S + 0.313314 S^2 + 8.72213e-3 S^3
///   B = 1.12166 - 2.63951e-2 S + 6.79461e-4 S^2
///       + 5.47119e-5 S^3 - 1.55586e-6 S^4
/// S = 0 reduces to the pure-water A = 109.574, B = 1.12166 closed form.
scalar brineViscosityAtmCp(scalar TF, scalar salinityWtPct);

/// McCain (1991) pressure correction, p psia (0..10000, within 4%):
///   mu_w / mu_w1 = 0.9994 + 4.0295e-5 p + 3.1062e-9 p^2
/// (salinity-independent, so the S = 0 twin is the pure-water pressure
/// correction). Returns mu_w at reservoir pressure, cp.
scalar brineViscosityCp(scalar TF, scalar salinityWtPct, scalar pPsia);

/// Osif (1988) undersaturated water compressibility, 1/psi:
///   Cw = 1 / (7.033 p + 0.5415 S - 537.0 T + 403300)
/// p psia, T degF, S in mg/L (0..200000; note the different salinity unit).
/// S = 0 is the pure-water line. The denominator must be positive.
scalar brineCompressibilityPsiInv(scalar pPsia, scalar salinityMgL, scalar TF);

} // namespace cf::pvt
