#pragma once

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// Thermal conductivity from the Prandtl-number closure:
///
///   k = mu * cp / Pr
///
/// with mu the dynamic viscosity (Pa.s), cp the specific heat at constant
/// pressure (J/(kg.K)) and Pr the (molecular) Prandtl number (dimensionless).
/// The result k has SI units W/(m.K): (Pa.s)(J/kg/K) = (kg/m/s)(m2/s2/kg/K)
/// = m kg s^-3 K^-1 = W/(m.K). This is the standard turbulent/transport
/// relation k = rho*nu*cp/Pr written with mu = rho*nu.
///
/// All three inputs are declared by the caller (nothing is tabulated inside
/// the library, matching the project's "declare, never invent constants"
/// policy). The function is pure and stateless, so a checker can reproduce it
/// with a single multiply and divide.
///
/// @param mu   dynamic viscosity, Pa.s (must be > 0)
/// @param cp   specific heat, J/(kg.K) (must be > 0)
/// @param Pr   molecular Prandtl number (must be > 0)
/// @return     thermal conductivity k, W/(m.K)
scalar thermalConductivityFromPr(scalar mu, scalar cp, scalar Pr);

/// 5.256 (D7): Stiel & Thodos (1964, AIChE J. 10:266) low-pressure gas
/// thermal conductivity in its reduced-state POWER-LAW form, W/(m.K):
///   Xi = 210 Tc^(1/6) / (sqrt(MW) Pc[atm]^(2/3))   (MW [g/mol], Pc [Pa])
///   k0 = c Tr^m / Xi
/// The reducing parameter is the published one; the branch coefficients
/// (c, m) are DECLARED inputs, not baked-in table values — the project's
/// "declare, never invent constants" policy, since the published c/m pairs
/// could not be pinned to a verifiable source. The low-pressure limit is a
/// pure Tr power law, so a checker re-derives it with math.pow alone at
/// 1e-12. All inputs must be positive.
scalar stielThodosGasThermalConductivity(scalar T, scalar Tc, scalar Pc,
                                         scalar MW, scalar c, scalar m);

/// 5.256 (D7): Eucken kinetic-theory closure, exact for a monatomic ideal gas:
///   k = mu (cp + 5/4 R/M),  mu [Pa.s], cp [J/(kg.K)] MASS basis,
///   M [kg/mol], R = kGasConstant. (Monatomic: cp = 5/2 R/M -> k = 3.75 mu R/M,
///   the Eucken factor k M/(mu R) = 3.75.) Algebraically identical to the
///   `chemicals` library Eucken() in molar form k = mu (Cv + 9/4 R)/MW.
///   All inputs declared, positive.
scalar euckenThermalConductivity(scalar mu, scalar cp, scalar molarMass);

/// 5.256 (D7): Modified Eucken closure (Herb; as transcribed by the
/// MIT-licensed `chemicals` library Eucken_modified), W/(m.K):
///   k = mu Cv / MW * (1.32 + 1.77 R / Cv)
/// mu [Pa.s], Cv molar heat capacity [J/(mol.K)], MW [g/mol]. Verified
/// against the library's worked example (2-methylbutane, 373.15 K) in the
/// checker at 1e-12. Inputs positive.
scalar modifiedEuckenThermalConductivity(scalar mu, scalar cvm, scalar MWgPerMol);

} // namespace cf::pvt
