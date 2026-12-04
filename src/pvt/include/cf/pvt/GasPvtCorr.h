#pragma once

#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// Multiflash anchor (the vendor PVT model's keyword list): sutton::SuttonCorrelation.
/// The Sutton package the industry uses for sweet/sour natural gas:
/// pseudo-critical constants, the acid-gas correction and a density-based
/// viscosity. All three arms are published closed forms; the API is SI and
/// the field-unit conversion lives inside each function.

/// Sutton (1985, SPE 14265) pseudo-critical point from the gas specific
/// gravity relative to air:
///   Tpc [degR] = 169 + 314 g - 71.3 g^2
///   Ppc [psia] = 787 - 147 g - 7.5 g^2
/// Returned in SI: Tpc [K], Ppc [Pa]. g must be positive.
struct PseudoCritical
{
    scalar Tpc = 0; // K
    scalar Ppc = 0; // Pa
};
PseudoCritical suttonPseudoCritical(scalar specificGravity);

/// Wichert & Aziz (1972, Hydrocarbon Processing 51(5):119) sour-gas shift of
/// a pseudo-critical point, given the H2S and CO2 mole fractions (A = both,
/// B = H2S only):
///   eps   = 120 (A^0.9 - A^1.6) + 15 (B^0.5 - B^4.0)      [degR]
///   Tpc'  = Tpc - eps
///   Ppc'  = Ppc Tpc' / (Tpc + B (1 - B) eps)
/// Returns the corrected point in SI; the input is in SI and the arithmetic
/// runs in degR/psia exactly as published (eps is a temperature OFFSET, so
/// the degR value is applied directly). Fractions must lie in [0, 1] with
/// A <= 1.
PseudoCritical wichertAzizCorrection(const PseudoCritical& pc,
                                     scalar yH2S, scalar yCO2);

/// Lee, Gonzalez & Eakin (1966, SPE 1340-PA) natural-gas viscosity:
///   mu [cP]  = 1e-4 kv exp( xv (rho/62.4)^yv )
///   kv       = (9.4 + 0.02 MW) T^1.5 / (209 + 19 MW + T)
///   xv       = 3.5 + 986.4/T + 0.01 MW
///   yv       = 2.4 - 0.2 xv
/// with T [degR], rho [lbm/ft3], MW the apparent molecular weight
/// [g/mol]. Inputs SI (T [K], rho [kg/m3]); returns mu [Pa s]. The kernel
/// feeds this the EOS gas-phase density, which is why the correlation takes
/// density directly instead of (T, p, Z).
scalar lgeGasViscosity(scalar T, scalar rho, scalar MW);

} // namespace cf::pvt
