#pragma once

#include <vector>

#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// Peng-Robinson (1976) cubic equation of state with van der Waals one-fluid
/// mixing rules, implemented from the published defining equations:
///   p = RT/(v-b) - a(T) / (v(v+b) + b(v-b))
/// Everything downstream (density, fugacity coefficients, flash) is derived
/// from this single state function, so the 1D and 3D kernels share one set of
/// thermodynamic properties.

enum class RootPreference
{
    LowestGibbs, // stable root: minimise sum(x_i ln phi_i)
    Liquid,      // smallest real root > B
    Vapor        // largest real root
};

struct PengRobinsonParams
{
    scalar aMix = 0;              // Pa m6/mol2
    scalar bMix = 0;              // m3/mol
    std::vector<scalar> aI;       // per component
    std::vector<scalar> bI;
    // 5.238: the alpha-function ingredients, published per component so a
    // case can check the branch it got (prKappa) against the closed form
    // without re-deriving it from the roots.
    std::vector<scalar> kappaI;   // per-component kappa of the alpha function
    std::vector<scalar> alphaI;   // per-component alpha(T)
    std::vector<std::vector<scalar>> aIJ; // cross terms (symmetric)
    scalar A = 0;                 // dimensionless a p /(RT)^2
    scalar B = 0;                 // dimensionless b p /(RT)
};

struct EosState
{
    scalar Z = 0;
    scalar molarVolume = 0; // m3/mol
    scalar numberDensityMolar = 0; // mol/m3
    scalar massDensity = 0; // kg/m3
    scalar molarVolumeOverB = 0; // v/b: PR's critical value is Zc/Bc = 3.951
    std::vector<scalar> lnPhi;
    scalar gibbs = 0;       // sum(x_i ln phi_i), dimensionless residual
    bool hadTwoRoots = false;
    scalar lowestRoot = 0;  // smallest physical root at this state
    scalar highestRoot = 0; // largest physical root at this state
};

/// Wilson (1966) K-value estimate, K = (Pc/p) exp[5.373 (1+w)(1 - Tc/T)]:
/// the standard initial guess for a flash iteration.
scalar wilsonK(const Component& c, scalar T, scalar p);

/// 5.238: the alpha-function slope parameter kappa(omega), the single source
/// of the branch for BOTH a(T) (mixtureParameters) and da/dT (prDaDT), so the
/// enthalpy departure can never price a different alpha than the EOS does.
/// Peng & Robinson (1976) Eq 17 gives kappa = 0.37464 + 1.54226 w - 0.26992 w^2
/// for omega <= 0.491; Robinson & Peng (1978, GPA RR-28) extend it for the
/// heavier fractions with the cubic kappa = 0.379642 + 1.48503 w - 0.164423 w^2
/// + 0.016666 w^3, the published branch threshold being omega = 0.491. The
/// PR76 expression is evaluated with its original operation order below, so a
/// component at or under the threshold is bit-identical to the pre-5.238 code.
scalar prKappa(scalar omega);

/// alpha(T) and its exact derivative for one component -- the SINGLE source
/// shared by mixtureParameters (a(T)), prDaDT (the enthalpy departure) and
/// the prAlpha echo, so the three can never disagree. A declared Twu (1995)
/// triple (Component::twuAlpha) takes the published exponential form (see
/// twuAlpha1995). Without declared Mathias-Copeman coefficients the
/// PR76/PR78 kappa branch is evaluated in the historical operation order
/// (bit-identical to the pre-MC kernel).
/// With c1/c2/c3 declared (Component::mcAlpha) the published Mathias-Copeman
/// (1983, Fluid Phase Equilib. 13:91) extrapolation replaces it:
///   Tr <= 1: alpha = [1 + c1 u + c2 u^2 + c3 u^3]^2,  u = 1 - sqrt(Tr)
///   Tr >  1: alpha = 1, dalpha/dT = 0
/// (Multiflash anchor: cubiceos::MathiasCopemanpGenericExtrapolation).
void prAlphaDerivative(const Component& c, scalar T,
                       scalar& alpha, scalar& dAlphaDT);

/// Twu (1995) three-parameter alpha, the SINGLE source for both the PR and
/// the SRK family (Twu, Coon & Cunningham, Fluid Phase Equilibria 105:49):
///   ln alpha = L (1-Tr) + M (1-Tr^2) + K (1-Tr^3)
///            = (1-Tr) (L + M (1+Tr) + K (1+Tr+Tr^2))
///   dalpha/dT = -alpha (L + 2 M Tr + 3 K Tr^2) / Tc
/// alpha(Tr=1) = 1 exactly (exp of zero), and the form is smooth and positive
/// for every Tr > 0, so there is no separate supercritical arm. Returns false
/// when the component declares no twuAlpha, leaving the caller's Soave-type
/// arm untouched and bit-identical.
bool twuAlpha1995(const Component& c, scalar T, scalar& alpha,
                  scalar& dAlphaDT);

/// 5.554 (REALTRANS): analytical SECOND temperature derivative of the SAME
/// alpha(T) branch prAlphaDerivative prices -- Twu (1995) ->
/// Mathias-Copeman (1983) -> PR76/PR78 kappa. The first two outputs are
/// computed with the exact expressions (operation order included) of
/// prAlphaDerivative, so alpha and dAlphaDT stay bit-identical to that single
/// source; d2AlphaDT2 closes the cv departure
///   cv = cp_ig - R + T a''(T) L / (2 sqrt2 b),   a(T) = aC alpha(T)
/// in closed form for all three arms (never finite-differenced):
///   PR kappa : alpha'' = kappa^2/(2 T Tc) + kappa f/(2 T sqrt(T Tc))
///   MC (Tr<=1): alpha = f(u)^2, u = 1 - sqrt(Tr),
///               u' = -1/(2 sqrt(T Tc)), u'' = 1/(4 T sqrt(T Tc)),
///               alpha'' = 2 [ (f_u u')^2 + f (f_uu u'^2 + f_u u'') ]
///               Tr > 1: the published alpha = 1 arm, both derivatives 0.
///   Twu (1995): alpha = exp(F), alpha'' = alpha (F'^2 + F''),
///               F' = -(L + 2 M Tr + 3 K Tr^2)/Tc,
///               F'' = -(2 M + 6 K Tr)/Tc^2.
void prAlphaSecondDerivative(const Component& c, scalar T,
                             scalar& alpha, scalar& dAlphaDT,
                             scalar& d2AlphaDT2);

/// 5.554 (REALTRANS): the temperature dependence of the PR mixture cubic in
/// one call, aMix(T) and its first two temperature derivatives plus bMix.
/// Derived from the same single-source alpha (prAlphaSecondDerivative) on the
/// van der Waals one-fluid rule with the declared kij (constant, or the 5.471
/// Stryjek linear slope kij(T) = kij0 + kT (T - 273.15)):
///   aMix = sum_ij x_i x_j s_ij (1 - kij(T)),   s_ij = sqrt(a_i a_j)
///   s'   = s/2 (ai'/ai + aj'/aj)
///   s''  = s [ 1/2 (ai''/ai - (ai'/ai)^2 + aj''/aj - (aj'/aj)^2)
///              + 1/4 (ai'/ai + aj'/aj)^2 ]
///   a_ij'  = s' (1 - k) - s kT
///   a_ij'' = s'' (1 - k) - 2 s' kT
/// bMix = sum_i x_i b_i. The i-j accumulation runs in the same order as
/// mixtureParameters, and the constant-kij arm evaluates the same
/// s_ij * (1 - kij) product, so aMix agrees to round-off.
struct PrMixtureATemperature
{
    scalar aMix = 0;        // Pa m6 / mol2
    scalar daMixDT = 0;     // Pa m6 / (mol2 K)
    scalar d2aMixDT2 = 0;   // Pa m6 / (mol2 K^2)
    scalar bMix = 0;        // m3 / mol
};
PrMixtureATemperature mixtureATemperatureDerivatives(const Mixture& mix, scalar T);

/// a_i(T), b_i and the mixture parameters for mix.components()/fractions().
PengRobinsonParams mixtureParameters(const Mixture& mix, scalar T, scalar p);

/// Full state (Z, v, rho, fugacity coefficients) at T, p for the composition
/// stored in `mix`.
EosState pengRobinsonState(const Mixture& mix, scalar T, scalar p,
                           RootPreference pref = RootPreference::LowestGibbs);

/// Real roots > B of the compressibility cubic; `params` must already hold A,B.
std::vector<scalar> compressibilityRoots(const PengRobinsonParams& params);

/// Pure-component saturation pressure from PR fugacity equality
/// (ln phi_liquid = ln phi_vapour). Returns 0 when T >= Tc.
scalar pureVaporPressure(const Component& c, scalar T);

} // namespace cf::pvt
