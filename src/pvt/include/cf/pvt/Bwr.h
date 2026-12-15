#pragma once

#include <string>

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.470: Benedict-Webb-Rubin (1940) eight-constant pure-fluid equation of
/// state in its published SI form (Cengel & Boles, "Thermodynamics: An
/// Engineering Approach", Eq. 3-26 with the Table 3-4(b) coefficient set;
/// the table's own provenance chain, printed there: Wark, Thermodynamics
/// 4th ed. Table A-21M <- Cooper & Goldfrank, Hydrocarbon Processing
/// 46(12), 1967, p.141, a public reprint of the BWR 1940 values):
///
///   p = Ru T rho + (B0 Ru T - A0 - C0 / T^2) rho^2
///       + (b Ru T - a) rho^3 + a alpha rho^6
///       + (c rho^3 / T^2) (1 + gamma rho^2) exp(-gamma rho^2)
///
/// The kernel works in the PUBLISHED unit system: rho kmol/m3, p kPa, T K,
/// Ru = 8.314462618 kPa m3/(kmol K). Constant units:
///   A0 [kPa (m3/kmol)^2]  B0 [m3/kmol]  C0 [kPa K^2 (m3/kmol)^2]
///   a  [kPa (m3/kmol)^3]  b [(m3/kmol)^2]  c [kPa K^2 (m3/kmol)^3]
///   alpha [(m3/kmol)^3]   gamma [(m3/kmol)^2]
/// (alpha carries (m3/kmol)^3 so that a*alpha*rho^6 is a pressure; the
/// English-unit JPT-era reprint converts it by (16.018)^3, which is exactly
/// how the row cross-checks against the SI table.)
///
/// Verification evidence (checker verify.pvtBwr): the book's own worked
/// example (nitrogen, 175 K, v = 0.10505 m3/kmol -> 10,009 kPa) reproduces
/// to < 1 kPa, and the methane density follows the NIST webbook
/// Setzmann-Wagner values at 300 K to +0.0034 % / +0.1314 % / +0.1154 % at
/// 0.1 / 5.05 / 10 MPa.
///
/// BOUNDARY (recorded, not papered over): the density Newton starts from the
/// ideal-gas value; a subcritical liquid root hidden behind the van der Waals
/// loop (n-butane at 300 K above ~1 MPa) is NOT reached by the damped
/// iteration and the kernel reports converged = false loudly. PIPESIM's BWR
/// initialisation is not public, so no restart heuristic is invented here.
/// The PIPESIM "12 coefficient" BWR label could not be matched to a public
/// 12-constant table; what ships is the verified published 1940 eight-
/// constant pure form (same equation family), with no Lee-Kesler split.

struct BwrCoeffs
{
    scalar A0 = 0, B0 = 0, C0 = 0; // published units, see above
    scalar a = 0, b = 0, c = 0;
    scalar alpha = 0, gamma = 0;
    bool declared = false;         // false == no coefficient row available
};

struct BwrState
{
    scalar rho = 0;       // kmol/m3 (published system)
    scalar Z = 0;         // -
    scalar residual = 0;  // kPa, p(rho) - p at the accepted iterate
    int iterations = 0;
    bool converged = false;
};

/// Built-in Cengel Table 3-4(b) lookup by component name (methane,
/// nitrogen, carbonDioxide, nButane). found = false for every other fluid:
/// the caller must decide between a loud refusal and an in-case declared
/// row, never guess coefficients.
BwrCoeffs bwrCoefficients(const Component& comp, bool& found);

/// p [kPa] from the closed form at T (K) and rho (kmol/m3). cfFatal on
/// non-positive T or rho, or non-finite coefficients.
scalar bwrPressure(const BwrCoeffs& k, scalar T, scalar rho);

/// Damped Newton on rho from the ideal-gas start p/(Ru T): central-
/// difference slope, step clamped to +/-0.5 rho, floor 1e-9 kmol/m3,
/// absolute residual tolerance 1e-10 kPa, iteration cap maxIter (default
/// 100, the PIPESIM-aligned bound). The residual / iterations / converged
/// triple is the convergence witness; a non-converged state is returned
/// as-is, never silently "fixed".
BwrState bwrDensitySolve(const BwrCoeffs& k, scalar T, scalar pKPa,
                         int maxIter = 100);

} // namespace cf::pvt
