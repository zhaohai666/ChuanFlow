#pragma once

#include <string>
#include <utility>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.290: UNIFAC group-contribution activity-coefficient model (Fredenslund,
/// Jones & Prausnitz 1975; modified-Dortmund combinatorial/residual arm of
/// Weidlich & Gmehling 1987), implemented from the published defining
/// equations. The kernel holds NO tabulated group data: every subgroup R/Q,
/// every main-group interaction a (+ b T + c T^2 for Dortmund) and every
/// per-component group assignment is declared in the case, exactly like the
/// hydratePWHc closure (5.203). An undeclared subgroup or a composition
/// component without a group assignment is a loud cfFatal.
///
///   original combinatorial:
///     ln gC = ln(Phi/x) + 5 q ln(theta/Phi) + l - (Phi/x) sum(x l),
///     l = 5 (r - q) - (r - 1),  z = 10
///   Dortmund combinatorial:
///     ln gC = 1 - V' + ln V' - 5 q (1 - V/F + ln(V/F)),  V' on r^(3/4)
///   residual (all variants): ln gR_i = sum_k nu_k (ln GAMMA_k - ln GAMMA_k^(i)),
///     Psi_mn = exp(-(a_mn + b_mn T + c_mn T^2)/T)
/// With b = c = 0 the Dortmund residual arm is the original UNIFAC residual
/// (the temperature-correction twin).
///
/// 5.290 follow-up (PIPESIM gap 11, LYNGBY half): Mod-UNIFAC (Lyngby), Larsen/
/// Thomsen/Rasmussen 1997, is selected with `model lyngby;`. Published fact:
/// Lyngby and Dortmund share the SAME equation form -- the identical r^(3/4)
/// corrected combinatorial arm above and the identical temperature-dependent
/// residual polynomial; the two variants differ only in their FITTED parameter
/// tables. This kernel ships no tables (everything is case-declared), so the
/// `lyngby` word selects the same corrected arm as `dortmund` and the variant
/// distinction lives entirely in the declared R/Q and (a b c) numbers.

struct UnifacSubgroup
{
    std::string name;
    scalar R = 0;
    scalar Q = 0;
    int main = -1; // index into the main-group list
};

struct UnifacModel
{
    bool dortmund = false;
    bool lyngby = false; // same corrected arm as dortmund; see header note
    std::vector<UnifacSubgroup> subgroups;
    std::vector<std::string> mainGroups;
    // main-group interaction tables, [m][n] (K, K^-1... b in K^-1 units of
    // the published a + bT + cT^2 form, all divided by T in Psi)
    std::vector<std::vector<scalar>> a, b, c;
    // per component (feed order): (subgroup index, count)
    std::vector<std::vector<std::pair<int, double>>> compGroups;
};

struct UnifacResult
{
    std::vector<scalar> lnGammaC, lnGammaR, lnGamma, gamma;
    std::vector<scalar> r, q; // per-component volume / surface parameters
    scalar gE_RT = 0;         // sum(x_i ln gamma_i), dimensionless
};

/// Activity coefficients at composition x and temperature T.
UnifacResult unifacActivity(const UnifacModel& model,
                            const std::vector<scalar>& x, scalar T);

/// Parse a `unifac { ... }` block against the declared mixture. Grammar:
///   model original|dortmund|lyngby; temperature T;
///   groups { CH3 { R ..; Q ..; main CH2; } ... }
///   interactions { CH2 { OH 986.5; } ... }   // scalar (original) or
///   interactions { CH2 { OH (986.5 0 0); } } // triple (Dortmund)
///   componentGroups { ethanol { CH3 1; CH2 1; OH 1; } ... }
///   points { pt1 (0.4 0.6); ... }             // mole fractions, feed order
UnifacModel loadUnifacModel(const Dictionary& ud, const Mixture& mix);

} // namespace cf::pvt
