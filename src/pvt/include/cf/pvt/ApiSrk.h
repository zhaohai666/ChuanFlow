#pragma once

#include <vector>

#include "cf/pvt/Components.h"
#include "cf/pvt/PengRobinson.h" // EosState / RootPreference are the shared shapes

namespace cf::pvt
{

/// API SRK -- the "API EoS" of the API Technical Data Book, Procedure 8D1.1
/// (Graboski & Daubert, Ind. Eng. Chem. Process Des. Dev. 17(4), 1978, 443-448
/// and 18(2), 1979, 300-306), recommended by API for petroleum fractions.
/// It is the SRK cubic with the same volume dependence as Soave (1972):
///   p = RT/(v - b) - a(T) / (v (v + b))
/// but the API/Graboski-Daubert alpha function and the published constants:
///   a_i = 0.42747 (R Tc)^2/Pc * alpha_i(T),  b_i = 0.08664 R Tc/Pc
///   alpha_i = [1 + S1 (1 - sqrt(Tr)) + S2 (1 - sqrt(Tr))/sqrt(Tr)]^2
///   S1 = 0.48508 + 1.55171 w - 0.15613 w^2   (generalized, Table 8D1.1-7)
///   S2 = 0                                    (no declared override)
/// Hydrogen takes the Graboski & Daubert (1979) special relation instead:
///   alpha = 1.202 exp(-0.30288 Tr).
/// The per-component entries of the API tables (8D1.2 S1 / 8D1.3 S2) are keyed
/// by the API compound list, which has no portable public transcription, so
/// they are NOT embedded here: a caller declares overrides explicitly
/// (ApiSrkComponent::hasS1/s1, hasS2/s2) and undeclared components keep the
/// generalized S1 with S2 = 0. Mixing is van der Waals one-fluid with the same
/// (1 - kij) geometric cross term the SRK kernel uses, kij read at T from the
/// mixture (so constant and Stryjek-slope interactions both apply).
///
/// Everything is derived from the state function: Cardano roots, Gibbs root
/// selection, fugacity coefficients and the analytic d(alpha)/dT.

/// Per-component declarative overrides for the API alpha arm. The default
/// value is the generalized S1(omega), S2 = 0, non-hydrogen alpha.
struct ApiSrkComponent
{
    bool hydrogen = false; // Graboski & Daubert (1979) H2 alpha
    bool hasS1 = false;    // explicit S1 (API TDB 8D1.2 entry) instead of S1(omega)
    scalar s1 = 0;
    bool hasS2 = false;    // explicit S2 (API TDB 8D1.3 entry), default 0
    scalar s2 = 0;
};

/// The alpha arm actually priced for one component at temperature T.
struct ApiSrkAlpha
{
    scalar s1 = 0;        // S1 evaluated/declared (inert when hydrogen)
    scalar s2 = 0;        // S2 declared (0 default; inert when hydrogen)
    scalar alpha = 0;     // alpha(T)
    scalar dAlphaDT = 0;  // d(alpha)/dT
    bool hydrogen = false;
};

struct ApiSrkParams
{
    scalar aMix = 0;              // Pa m6/mol2
    scalar bMix = 0;              // m3/mol
    std::vector<scalar> aI;       // per component
    std::vector<scalar> bI;
    std::vector<std::vector<scalar>> aIJ; // symmetric cross terms
    std::vector<scalar> daIdT;    // per component, Pa m6/(mol2 K)
    std::vector<scalar> alphaI;   // per-component alpha(T) actually used
    std::vector<scalar> s1I;      // S1 actually used
    std::vector<scalar> s2I;      // S2 actually used
    scalar daMixdT = 0;           // Pa m6/(mol2 K)
    scalar A = 0;                 // dimensionless a p / (RT)^2
    scalar B = 0;                 // dimensionless b p / (RT)
};

/// The API/Graboski-Daubert alpha of one component at T, with the published
/// generalized S1(omega) or a declared S1/S2 override, or the hydrogen special
/// relation. Refuses a component that is both hydrogen and S1/S2 overridden,
/// and non-finite overrides. T must be positive.
ApiSrkAlpha apiSrkAlphaOf(const Component& comp, scalar T,
                          const ApiSrkComponent& ov);

/// a_i(T), b_i, the mixture parameters and their T-derivatives. `overrides`
/// must carry one entry per component of `mix`.
ApiSrkParams mixtureParametersApiSrk(const Mixture& mix, scalar T, scalar p,
                                     const std::vector<ApiSrkComponent>& overrides);

/// Full state at T, p for the composition stored in `mix`, with the same
/// root-selection contract as pengRobinsonState / srkState.
EosState apiSrkState(const Mixture& mix, scalar T, scalar p,
                     const std::vector<ApiSrkComponent>& overrides,
                     RootPreference pref = RootPreference::LowestGibbs);

} // namespace cf::pvt
