#pragma once

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.292: GERG-2008 subset -- the published Helmholtz-energy functional form
/// of the GERG-2008 mixture model (Kunz & Wagner 2012) implemented as an
/// engine. Following the project's no-tabulated-data paradigm (5.203), the
/// kernel holds NO coefficient table: every fluid's critical constants,
/// ideal-gas terms n tau^J and residual terms n delta^d tau^t exp(-delta^l),
/// plus the linear-in-x mixture architecture
///   alpha^r_mix = sum_i x_i alpha^r_i(tau_i, delta_i),  delta_i = x_i rho/rho_c_i
/// (the GERG reducing functions with all beta/gamma = 1) and an optional
/// declared binary excess sum x1 x2 n delta^d tau^t exp(-delta^l) are given
/// in the case. Pressure follows from the exact Helmholtz identity
///   p = rho R T (1 + delta alpha^r_delta).
/// The subset is the engine + a declared coefficient subset; the checker
/// re-derives p in closed form from the declared terms.

struct HelmholtzTerm
{
    scalar n = 0;
    double d = 0; // delta exponent (may be fractional/negative)
    double t = 0; // tau exponent
    double l = 0; // exponential gate exp(-delta^l); l = 0 means no gate
};

struct GergFluid
{
    std::string name;
    scalar Tc = 0;   // K
    scalar rhoc = 0; // mol/m3
    std::vector<scalar> idealN; // a_i of ln delta + a1 + a2 tau + sum n tau^J
    std::vector<double> idealJ;
    std::vector<HelmholtzTerm> residual;
};

struct GergMixture
{
    std::vector<GergFluid> fluids;
    std::vector<HelmholtzTerm> excess; // binary subset: x_first * x_second
    scalar excessTc = 0;  // reducing T for the excess arm
    scalar excessRhoc = 0;
};

/// p (Pa) at molar density rho (mol/m3), T, mole fractions (feed order).
scalar gergPressure(const GergMixture& g, const std::vector<scalar>& x,
                    scalar T, scalar rho);

/// Solve rho (mol/m3) at (T, p) by Newton on gergPressure; the analytic
/// d p / d rho is used. residual/iterations are the convergence witness.
scalar gergDensity(const GergMixture& g, const std::vector<scalar>& x,
                   scalar T, scalar p, double& residual, int& iterations,
                   bool& converged);

/// Parse a `gerg { ... }` block. Grammar:
///   temperatures ( ... ); pressures ( ... );
///   fluids { <name> { Tc ..; rhoc ..; idealN ( ... ); idealJ ( ... );
///                      residual ( n d t l n d t l ... ); } ... }
///   excess { Tc ..; rhoc ..; terms ( n d t l ... ); }
GergMixture loadGergMixture(const Dictionary& gd, const Mixture& mix);

} // namespace cf::pvt
