#pragma once

#include <vector>

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.506: Benedict-Webb-Rubin-Starling (BWRS, Starling 1973) eleven-constant
/// equation of state and its Starling mixing rules.
///
///   p = Ru T rho
///     + (B0 Ru T - A0 - C0 / T^2 + D0 / T^3 - E0 / T^4) rho^2
///     + (b Ru T - a - d / T) rho^3
///     + alpha (a + d / T) rho^6
///     + (c rho^3 / T^2) (1 + gamma rho^2) exp(-gamma rho^2)
///
/// Kernel unit system (the same published SI system as the 5.470 BWR kernel):
/// rho kmol/m3, p kPa, T K, Ru = 8.314462618 kPa m3/(kmol K). Coefficient
/// dimensions:
///   B0 [m3/kmol]            A0 [kPa (m3/kmol)^2]
///   C0 [kPa K^2 (m3/kmol)^2] D0 [kPa K^3 (m3/kmol)^2]
///   E0 [kPa K^4 (m3/kmol)^2] b [(m3/kmol)^2]
///   a [kPa (m3/kmol)^3]      c [kPa K^2 (m3/kmol)^3]
///   d [kPa K (m3/kmol)^3]    alpha [(m3/kmol)^3]
///   gamma [(m3/kmol)^2]
///
/// Built-in pure-fluid rows: Starling, "Fluid Properties for Light Petroleum
/// Systems" (Gulf Publishing, 1973), as transcribed verbatim in the original
/// imperial units (psi, ft3/lbmol, degR) by the open-source pychemqt project
/// (lib/EoS/BWRS.py dat{} table, cross-checked there against McFee, Mueller &
/// Lielmezs, Thermochimica Acta 54 (1982) 9-25). The table is kept in the
/// original imperial numbers and converted inside bwrsCoefficients() with
///   kV = 0.028316846592 / 0.45359237  (ft3/lbmol -> m3/kmol)
///   kP = 6.894757293                  (psi -> kPa)
///   kT = 1.8                          (K per degR interval)
/// so the provenance stays traceable to the printed table. Six rows ship:
/// methane, ethane, propane, nButane, nitrogen, carbonDioxide. Any other
/// fluid must declare its 11 coefficients in-case (bwrs coefficients {});
/// there is no invented fallback correlation.
///
/// Starling mixing rules (all i, j over the feed; kij = 0 when undeclared):
///   A0 = sum_ij xi xj sqrt(A0i A0j) (1 - kij)
///   C0 = sum_ij xi xj sqrt(C0i C0j) (1 - kij)^3
///   D0 = sum_ij xi xj sqrt(D0i D0j) (1 - kij)^4
///   E0 = sum_ij xi xj sqrt(E0i E0j) (1 - kij)^5
///   B0 = sum_i xi B0i
///   a, b, c, d, alpha = (sum_i xi X_i^(1/3))^3
///   gamma = (sum_i xi sqrt(gamma_i))^2
/// (Benedict-Webb-Rubin-Starling equation, as restated in Starling 1973 and
/// in Wu & Chen, Oil & Gas Storage and Transportation 22(10) (2003) 16-21,
/// Eqs. (1)-(3).) The same reference's worked CH4 (0.755) / CO2 (0.245)
/// example at 370.8 K / 17.48 MPa is a golden anchor in verify.pvtBwrs.
///
/// BOUNDARY (recorded, not papered over): the density solve is a local
/// damped Newton from the ideal-gas start, not a phase-stability solver.
/// For compressed-liquid pure states whose vapor branch lies behind the van
/// der Waals loop the line search can stall at the vapor-branch local
/// maximum of p(rho); the state is returned with converged = false loudly
/// and the caller must not treat it as a valid density. Depending on where
/// the damped Newton lands, a subcritical isotherm may return either the
/// dense root or the stalled vapor-branch state; Z and rho are meaningful
/// only when converged == true.

struct BwrsCoeffs
{
    scalar B0 = 0, A0 = 0, C0 = 0, D0 = 0, E0 = 0;
    scalar b = 0, a = 0, c = 0, d = 0, alpha = 0, gamma = 0;
    bool declared = false;
};

struct BwrsState
{
    scalar rho = 0;       // kmol/m3
    scalar Z = 0;         // -
    scalar residual = 0;  // kPa, p(rho) - p at the accepted iterate
    int iterations = 0;
    bool converged = false;
};

/// Built-in Starling (1973) table lookup by component name (methane, ethane,
/// propane, nButane, nitrogen, carbonDioxide). found = false for every other
/// fluid: the caller decides between a loud refusal and an in-case row.
BwrsCoeffs bwrsCoefficients(const Component& comp, bool& found);

/// Starling mixing rules. pure.size() == x.size() >= 1; x finite, >= 0 and
/// summed to 1 within 1e-9; kij empty means all zero, otherwise it must be an
/// n x n symmetric matrix with zero diagonal and -1 < kij < 1 for every pair.
/// Pure rows must be finite with A0, C0, D0, E0, gamma >= 0. Anything else
/// is a cfFatal, never a silent repair.
BwrsCoeffs bwrsMix(const std::vector<BwrsCoeffs>& pure,
                   const std::vector<scalar>& x,
                   const std::vector<std::vector<scalar>>& kij = {});

/// p [kPa] from the closed form at T (K), rho (kmol/m3). cfFatal on non-
/// positive T or rho, or non-finite coefficients.
scalar bwrsPressure(const BwrsCoeffs& k, scalar T, scalar rho);

/// Local damped Newton on rho from the ideal-gas start p/(Ru T):
/// central-difference slope, full Newton step with backtracking (lambda
/// halved up to 40 times) until |residual| strictly decreases; floor
/// 1e-9 kmol/m3, absolute residual tolerance 1e-10 kPa, iteration cap
/// maxIter (default 100). If the slope is zero/non-finite or no backtracking
/// step decreases the residual, the iteration stops and reports the state
/// as-is with converged = false.
BwrsState bwrsDensitySolve(const BwrsCoeffs& k, scalar T, scalar pKPa,
                           int maxIter = 100);

} // namespace cf::pvt
