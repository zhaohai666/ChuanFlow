#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.255 (D7): the Lohrenz-Bray-Clark density power law as a DECLARED-INPUT
/// closure, complementary to the EOS-consistent `lbcViscosity` of 5.93.
/// Everything LBC needs beyond the reduced density rr = Vc/Vm and the mixing
/// parameter xi is supplied by the caller, so a checker can re-derive the
/// liquid and gas branch with nothing but multiply/add:
///
///   poly(rr)   = 0.1023 + 0.023364 rr + 0.058533 rr^2
///                - 0.040758 rr^3 + 0.0093324 rr^4      (SPE-915 Eq. 14)
///   residual   = (poly^4 - 1e-4) / xi                  [cP]
///   mu[cp]     = mu0[cp] + residual
///
/// The dilute limit rr -> 0 collapses the quartic to its constant term, so
///   residual(0) = (0.1023^4 - 1e-4) / xi
/// and mu -> mu0 + residual(0): the viscosity of the component dilute-gas
/// closed form (Stiel-Thodos per component, Herning-Zipperer sqrt(MW) mix)
/// plus a known constant. `lbcDiluteGasViscosityCp` exposes exactly that mu0
/// from declared per-component constants.
///
/// Units: rr, xi, mu0 and the return are in the native LBC cP system (xi =
/// Tc^(1/6)/(sqrt(MW) Pc[atm]^(2/3)), MW [g/mol]); `lbcViscosityPaS` converts
/// the total to Pa s (x 1e-3). Inputs are refused loudly when non-physical
/// (xi <= 0, rr < 0, mu0Cp <= 0, array length mismatch).

/// The LBC reduced-density residual (poly^4 - 1e-4)/xi, in cP.
scalar lbcResidualViscosityCp(scalar rr, scalar xi);

/// The dilute-limit residual (0.1023^4 - 1e-4)/xi, in cP.
scalar lbcDiluteResidualCp(scalar xi);

/// Total LBC viscosity mu = mu0 + residual, in cP.
scalar lbcViscosityCp(scalar mu0Cp, scalar rr, scalar xi);

/// Total LBC viscosity in Pa s.
scalar lbcViscosityPaS(scalar mu0Cp, scalar rr, scalar xi);

/// Herning-Zipperer sqrt(MW)-weighted mix of the per-component Stiel-Thodos
/// dilute-gas viscosities, returned in cP. zs mole fractions, MWs [g/mol],
/// Tcs [K], Pcs [Pa]; T [K]. This is the mu0 the LBC residual is added to.
scalar lbcDiluteGasViscosityCp(scalar T, const std::vector<scalar>& zs,
                               const std::vector<scalar>& MWs,
                               const std::vector<scalar>& Tcs,
                               const std::vector<scalar>& Pcs);

} // namespace cf::pvt
