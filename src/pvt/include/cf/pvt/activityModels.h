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

// ---- 5.472: the remaining PIPESIM activity-family arms ---------------------
//
// FLORY-HUGGINS (Flory, "Principles of Polymer Chemistry", 1953; Huggins 1941;
// published transcriptions used for verification: Sanford & Pintar, Ind. Eng.
// Chem. Res. 27 (1988) 1033, eqs. (2)-(3); Iwata, Polymer Journal 16 (1984)
// 327, eqs. (1)-(3); NIST J. Res. 87A (1982) 155, eq. (3)). With declared
// segment numbers r_i and volume fractions phi_i = r_i x_i / sum(r x):
//   combinatorial (athermal): ln gC_i = ln(phi_i/x_i) + 1 - phi_i/x_i,
//   residual:                 ln gR_i = r_i (1 - phi_i) sum_{j!=i} chi_ij phi_j,
//   chi_ij(T) = a_ij + b_ij / T (declared; symmetric, conflict refused).
// The binary residual reduces exactly to the published chi phi_j^2 arms.
//
// REGULAR (Scatchard-Hildebrand; verified against Barton, Chem. Rev. 75
// (1975)/CRC Handbook "Solubility Parameters" eqs. (15)/(17); Hildebrand,
// PNAS 76 (1979) 6040, eq. [1]; NIST J. Res. 87A (1982) 155, eq. (3)):
//   ln g_i = V_i (delta_i - deltaBar)^2 / (R T),
//   deltaBar = sum_j phi_j delta_j (volume-fraction average).
// The binary limit is the published V_i phi_j^2 (delta_i - delta_j)^2 / RT.
//
// FLORYFV / ENTROPICFV (free-volume combinatorial; the full Flory-Orwoll-Vrij
// residual could NOT be two-source verified - the published transcriptions are
// OCR-corrupted - so this kernel is the honest subset allowed for the batch:
// the Elbro free-volume combinatorial arm, Elbro, Fredenslund & Rasmussen,
// Ind. Eng. Chem. Res. 30 (1991) 2576, as transcribed by Loschen & Klamt,
// Ind. Eng. Chem. Res. 53 (2015) 11478, eqs. (1)-(3), and the BIOVIA
// COSMO-RS-for-polymers whitepaper, eq. (3)):
//   fv arm:  ln gFV_i = ln(phiFV_i/x_i) + 1 - phiFV_i/x_i,
//            phiFV_i = x_i (V_i - V*_i) / sum_j x_j (V_j - V*_j),
//   config arm (FLORYFV only): Flory-Huggins combinatorial evaluated on the
//            declared hard-core volumes V*_i.
// ENTROPICFV is the fv arm alone; FLORYFV adds the config arm. Both volumes
// are declared (zero built-in tables); V_i - V*_i > 0 is enforced.
//
// ELECTROLYTE (LRELECTROLYTE / BORN / DH; verified against Kontogeorgis et
// al., AIChE J. (2021), eqs. (22)/(24)/(27)-(29) [DTU orbit, open access],
// which restate Debye-Hueckel-Hueckel (Robinson & Stokes, "Electrolyte
// Solutions") and the Born self term, and against the Helgeson-type Born
// solvation form omega (1/eps - 1) and the A = 1.8246e6 sqrt(d)/(eps T)^1.5 /
// B = 50.29e8 sqrt(d)/(eps T)^0.5 transcriptions). With molal ionic strength
// I = 1/2 sum m_j z_j^2 and SI-derived coefficients
//   A = sqrt(2 pi N_A rho_w) (e^2/(4 pi k_B T eps_0 eps_r))^(3/2),
//   B = sqrt(2 N_A e^2 rho_w/(k_B T eps_0 eps_r)),
//   ln gDH_i   = -A z_i^2 sqrt(I) / (1 + B d_i sqrt(I)),
//   ln gBorn_i = (e^2/(4 pi k_B T eps_0)) z_i^2/(2 r_i) (1/eps_r - 1/eps_ref),
// the low-electrolyte limit I -> 0 recovers the limiting law ln g =
// -A z^2 sqrt(I) linear in sqrt(I). All solvent/species inputs are declared.

struct FloryHugginsParams
{
    std::vector<scalar> r;                       // segment numbers r_i > 0
    std::vector<std::vector<scalar>> chiA, chiB; // chi_ij = a + b/T, symmetric
};

struct RegularSolutionParams
{
    std::vector<scalar> v;     // liquid molar volumes, m3/mol
    std::vector<scalar> delta; // Hildebrand parameters, Pa^0.5
};

struct FreeVolumeParams
{
    std::vector<scalar> v;     // molar volumes, m3/mol
    std::vector<scalar> vStar; // hard-core volumes, 0 < V* < V
    bool configArm = true;     // false = ENTROPICFV (fv arm only)
};

struct ElectrolyteParams
{
    scalar epsilon = 0.0;     // solvent relative permittivity at T
    scalar rhoWater = 0.0;    // solvent density, kg/m3
    scalar epsilonRef = 0.0;  // Born reference permittivity; <= 0 disables Born
    std::vector<std::string> names;
    std::vector<scalar> z;       // charge numbers
    std::vector<scalar> radius;  // Born radii, Angstrom (used only with Born)
    std::vector<scalar> dist;    // distances of closest approach, Angstrom
    std::vector<std::string> stateNames;
    std::vector<std::vector<scalar>> molality; // per state, per species, mol/kg
};

struct ElectrolyteResult
{
    scalar ionicStrength = 0, A = 0, B = 0;
    std::vector<scalar> lnGammaDH, lnGammaBorn, lnGamma, gamma;
};

ActivityResult floryHugginsActivity(const FloryHugginsParams& m,
                                    const std::vector<scalar>& x, scalar T);
ActivityResult regularActivity(const RegularSolutionParams& m,
                               const std::vector<scalar>& x, scalar T);
ActivityResult freeVolumeActivity(const FreeVolumeParams& m,
                                  const std::vector<scalar>& x, scalar T);
ElectrolyteResult electrolyteActivity(const ElectrolyteParams& m,
                                      const std::vector<scalar>& molal,
                                      scalar T);

struct ActivityModels
{
    bool hasNrtl = false, hasUniquac = false, hasWilson = false;
    NrtlParams nrtl;
    UniquacParams uniquac;
    WilsonParams wilson;
    bool hasFloryHuggins = false, hasRegular = false;
    bool hasFloryFv = false, hasEntropicFv = false, hasElectrolyte = false;
    FloryHugginsParams floryHuggins;
    RegularSolutionParams regular;
    FreeVolumeParams floryFv, entropicFv;
    ElectrolyteParams electrolyte;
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
///     floryHuggins { r (1.0 25.0 12.0);
///                    chi { water { ethanol 0.45; methanol (0.1 60.0); } ... } }
///     regular { molarVolumes (18.07e-6 58.68e-6 40.73e-6);
///               delta (47.9e3 26.5e3 29.6e3); }  // Pa^0.5
///     floryFv    { molarVolumes (...); coreVolumes (...); }
///     entropicFv { molarVolumes (...); coreVolumes (...); }
///     electrolyte {
///       solvent { epsilon 78.38; rhoKgM3 997.0; };
///       referenceEpsilon 70.0;              // optional; enables the Born arm
///       species { Na { charge 1.0; radius 0.95; distance 4.0; } ... } // A
///       states { brine { Na 0.5; Cl 0.6; } ... }                      // mol/kg
///     }
///   }
/// At least one model block must be declared; an unknown component or species
/// name, a wrong-size r/q/molarVolumes/delta/coreVolumes list, a tau/chi list
/// that is not a scalar or an (a b) pair, conflicting alpha_ij or chi_ij
/// declarations, a non-positive segment number, molar volume, core volume,
/// ionic radius, permittivity or solvent density, a core volume that is not
/// smaller than the molar volume, a negative molality or a missing
/// `states`/`species` block in `electrolyte` are loud cfFatal.
ActivityModels loadActivityModels(const Dictionary& ad, const Mixture& mix);

} // namespace cf::pvt
