#pragma once

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/pvt/Components.h"

namespace cf::pvt
{

/// 5.316: the local-composition activity-coefficient family — NRTL (Renon &
/// Prausnitz 1968), UNIQUAC (Abrams & Prausnitz 1975) and Wilson (1964) —
/// the three g^E models PIPESIM lists for water/alcohol/oil systems
/// (priority table batch 2). The
/// PIPESIM arms have no published function-level detail; these kernels are
/// coded from
/// the published defining equations, and — exactly like the unifac kernel
/// (5.290) — the kernel holds NO tabulated parameters: every tau/alpha,
/// every r/q and every molar volume is declared in the case.
///
///   NRTL:    ln g_i = sum_j xj tau_ji G_ji / sum_k xk G_ki
///                  + sum_j xj G_ij / sum_k xk G_kj
///                    (tau_ij - sum_m xm tau_mj G_mj / sum_k xk G_kj)
///            tau_ij = a_ij + b_ij / T,  G_ij = exp(-alpha_ij tau_ij),
///            tau_ii = 0, alpha_ij = alpha_ji (symmetry enforced).
///   UNIQUAC: ln g = Stavermann-Guggenheim combinatorial (z = 10,
///            l_i = 5 (r_i - q_i) - (r_i - 1)) + residual
///            ln gR_i = q_i (1 - ln sum_j TH_j tau_ji
///                              - sum_j TH_j tau_ij / sum_k TH_k tau_kj),
///            tau_ij = exp(-u_ij / T) with u in kelvin, tau_ii = 1.
///   WILSON:  ln g_i = 1 - ln(sum_j xj Lam_ij)
///                      - sum_k xk Lam_ki / sum_j xj Lam_kj,
///            Lam_ii = 1, Lam_ij = (V_j / V_i) exp(-w_ij / T) with w in
///            kelvin (the published (lambda_ij - lambda_ii)/R form).
/// Declared fractions are normalised to sum 1; undeclared pair entries read
/// as zero (NRTL a/b, UNIQUAC u, Wilson w), the NRTL alpha default is 0.3.
/// The pure-component limits are exact identities (ln g_i(e_i) == 0.0), the
/// checker re-derives every value at 1e-12 and grades a Gibbs-Duhem
/// consistency residual along the declared binary path.

struct NrtlParams
{
    std::vector<std::vector<scalar>> a, b;   // tau_ij = a_ij + b_ij / T
    std::vector<std::vector<scalar>> alpha;  // non-randomness, symmetric
};

struct UniquacParams
{
    std::vector<scalar> r, q;                // volume / surface parameters
    std::vector<std::vector<scalar>> u;      // tau_ij = exp(-u_ij / T), K
};

struct WilsonParams
{
    std::vector<scalar> v;                   // liquid molar volumes
    std::vector<std::vector<scalar>> w;      // (lambda_ij - lambda_ii)/R, K
};

struct ActivityResult
{
    std::vector<scalar> lnGammaC, lnGammaR, lnGamma, gamma;
    scalar gE_RT = 0; // sum(x_i ln gamma_i), dimensionless
};

ActivityResult nrtlActivity(const NrtlParams& m, const std::vector<scalar>& x,
                            scalar T);
ActivityResult uniquacActivity(const UniquacParams& m,
                               const std::vector<scalar>& x, scalar T);
ActivityResult wilsonActivity(const WilsonParams& m,
                              const std::vector<scalar>& x, scalar T);

struct ActivityModels
{
    bool hasNrtl = false, hasUniquac = false, hasWilson = false;
    NrtlParams nrtl;
    UniquacParams uniquac;
    WilsonParams wilson;
};

/// Parse an `activityModels { }` block against the declared mixture.
/// Grammar (component names follow the feed order):
///   activityModels {
///     temperature 353.15;
///     points { mix (0.4 0.35 0.25); ... }        // mole fractions
///     nrtl    { tau { water { ethanol (-0.8009 246.18); } ... }
///               alpha { water { ethanol 0.3; } ... } }
///     uniquac { r (0.92 2.1055 1.4311); q (1.40 2.05 1.432);
///               tau { ethanol { water 85.7; } ... } }
///     wilson  { molarVolumes (18.07e-6 58.68e-6 40.73e-6);
///               tau { water { ethanol 139.7; } ... } }
///   }
/// At least one of nrtl/uniquac/wilson must be declared; an unknown
/// component name, a wrong-size r/q/molarVolumes list, a tau list that is
/// not a scalar or an (a b) pair, or conflicting alpha_ij declarations are
/// loud cfFatal.
ActivityModels loadActivityModels(const Dictionary& ad, const Mixture& mix);

} // namespace cf::pvt
