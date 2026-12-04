#pragma once

#include <vector>

#include "cf/pvt/Srk.h"

namespace cf::pvt
{

/// 5.293: Cubic Plus Association (CPA, Kontogeorgis et al. 1996) -- SRK with
/// the Wertheim 1A-site association term. The state function is
///   p = RT/(v - b) - a/(v(v + b))
///     - (RT / 2 v^2) sum_i x_i^2 (4 X_i - 2 X_i^2 - 1) a_i^A
/// where a_i^A is the declared association strength and the monomer fraction
/// X_i is the closed-form root of the Wertheim mass-action equation for a
/// 1A site,
///   X_i = (-1 + sqrt(1 + 8 rho a_i^A)) / (4 rho a_i^A),
/// with the pure-SRK twin (a_i^A = 0 -> X_i = 1, the association bracket
/// 4 - 2 - 1 = 1, but multiplied by a_i^A = 0) collapsing to the plain SRK
/// cubic bit-for-bit.
///
/// The case declares per-component SRK constants (Tc, Pc, omega) plus the
/// association parameters a1 (m3/mol) and eta (K^-1):
///   a_i^A = a1 exp(eta (1/T - 1/Tref))
/// with Tref declared in-case.

struct CpaParams
{
    std::vector<scalar> aSRK;       // per-component SRK a(T)
    std::vector<scalar> bSRK;       // per-component SRK b
    std::vector<scalar> aAssoc;     // per-component a_i^A(T)
    std::vector<scalar> X;          // monomer fractions
    scalar aMix = 0;                // vdW one-fluid a_mix
    scalar bMix = 0;
    scalar v = 0;                   // molar volume m3/mol
    scalar p = 0;                   // Pa
    scalar residual = 0;            // p - p_target
    int iterations = 0;
    bool converged = false;
};

CpaParams cpaState(const Mixture& mix, scalar T, scalar p,
                   scalar Tref, const std::vector<scalar>& a1,
                   const std::vector<scalar>& eta);

} // namespace cf::pvt
