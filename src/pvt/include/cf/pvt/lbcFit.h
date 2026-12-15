#pragma once

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/pvt/regression.h"

namespace cf::pvt
{

/// 5.473 (Regress): LBCFIT -- weighted least-squares regression of the
/// Lohrenz-Bray-Clark viscosity correlation parameters against declared
/// experimental / tabulated viscosity data.
///
/// The forward model is the SAME LBC closure as `lbcViscosity` (5.93 /
/// 5.255): with Kay mole-fraction averages TcMix, PcMix, VcMix, MWMix and
///   rr     = VcMix / Vm
///   xi     = TcMix^(1/6) / (sqrt(MWMix) PcMix[atm]^(2/3))
///   mu0[cP] = Herning-Zipperer sqrt(MW) mix of the Stiel-Thodos dilute-gas
///             viscosities (lbcDiluteGasViscosityCp, 5.255)
///   poly   = 0.1023 + 0.023364 rr + 0.058533 rr^2 - 0.040758 rr^3
///            + 0.0093324 rr^4
///   mu[Pa s] = 1e-3 * (mu0Scale * mu0[cP] + (poly^4 - 1e-4) / (xiScale * xi))
/// (Lohrenz, Bray & Clark, SPE-915, 1964; Whitson & Brule, 2000; the quartic
/// constants are the published SPE-915 values already cited in Viscosity.h).
///
/// Parameterization (declared explicitly in `parameters { }`, one block each):
///   kind vcScale   component <name>   Vc_i = theta * Vc0_i  (m3/mol)
///   kind xiScale                      xi   = theta * xiBase
///   kind mu0Scale                     mu0  = theta * mu0Base
/// Every Vc0_i (critical volume), molar mass [g/mol], Tc [K], Pc [Pa] and
/// every data point is declared in the case: there are NO built-in tables.
/// The mixture composition is part of the data (a point may override the base
/// composition with its own `composition { }` block), because the per-component
/// Vc scales are only identifiable across compositions.
///
/// Gradient: `gradient analytic` (default) uses the EXACT explicit chain rule
/// of the closed form above (no solver, no iteration):
///   d mu / d theta_vc_k  = 1e-3 (4 poly^3 dpolydrr / (xiScale xiBase))
///                          * (z_k Vc0_k / Vm)
///   d mu / d theta_xi    = 1e-3 * (-(poly^4 - 1e-4)) / (theta_xi^2 xiBase)
///   d mu / d theta_mu0   = 1e-3 * mu0[cP]
/// `gradient finiteDifference` routes the same forward model through the
/// engine's central differences (used to cross-check the analytic Jacobian).
///
/// Scope and boundaries (recorded honestly):
///   * Local weighted least squares (LM, 5.473 regression.h); no global
///     optimum claim, no multi-start.
///   * Synthetic / table data are fitted as declared; no uncertainty model
///     beyond the declared per-point sigma (weights = 1/sigma^2).
///   * No vendor (PIPESIM PVTi/LBCFIT) internal algorithm is reproduced: only
///     the public weighted least-squares mechanism is implemented, and no
///     vendor prior, weighting heuristic or parameter default is embedded.
///   * The fit is opt-in (`lbcFit { }`): a case without the block emits none of
///     the regression lines and its report is byte-identical.

struct LbcFitComponent
{
    std::string name;
    scalar fraction = 0.0;   // base mole fraction (> 0, normalised at load)
    scalar molarMass = 0.0;  // g/mol (LBC native unit)
    scalar Tc = 0.0;         // K
    scalar Pc = 0.0;         // Pa
    scalar vc = 0.0;         // m3/mol
};

struct LbcFitPoint
{
    scalar T = 0.0;      // K
    scalar vm = 0.0;     // m3/mol
    scalar muObs = 0.0;  // Pa s
    scalar sigma = 0.0;  // Pa s, > 0
    std::vector<scalar> z; // resolved mole fractions in components order
};

struct LbcFitParameter
{
    std::string name;
    std::string kind;       // vcScale | xiScale | mu0Scale
    std::string component;  // vcScale only
    scalar init = 0.0;
    scalar lo = 0.0;
    scalar hi = 0.0;
    scalar step = 0.0;
};

struct LbcFitSpec
{
    std::vector<LbcFitComponent> components;
    std::vector<LbcFitPoint> points;
    std::vector<LbcFitParameter> parameters;
    std::string gradient = "analytic";
    RegressControls controls;
};

struct LbcFitResult
{
    RegressResult regress;
    std::vector<scalar> vcFinal;      // per component, m3/mol at theta*
    std::vector<scalar> initialModel; // forward prediction Pa s at declared init
};

/// Parse and validate a `lbcFit { }` block (loud cfFatal on any malformed,
/// non-physical or unknown entry).
LbcFitSpec loadLbcFitSpec(const Dictionary& dict);

/// Run the weighted least-squares fit and return the engine report plus the
/// derived final critical volumes.
LbcFitResult fitLbcViscosity(const LbcFitSpec& spec);

} // namespace cf::pvt
