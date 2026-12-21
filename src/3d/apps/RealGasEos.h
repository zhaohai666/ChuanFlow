#pragma once

// 5.447 (increment 5): the pure-component Peng-Robinson closure, living on
// the APPLICATION side of the boundary the §5.409 gate F drew: `cf3d` must not
// link or mention a fluid library, so the kernel keeps only the `EosModel`
// surface (cf/fvm/CompressibleFlow.h) and the gamma-free HLLC, while this
// header wires the PR cubic -- with its kappa branch and gas constant from
// the single source in src/pvt -- into that surface for the compressible app
// and the real-gas unit tests. The same placement FluidProperties.h set for
// the incompressible property provider: a kernel that grows a dependency on
// cf_pvt cannot be reused by a solver that models something else.
//
// 5.554 (REALTRANS): three opt-in closures join the pure PR76 arm here, all
// still on the application side of gate F:
//
//   * Mathias-Copeman / Twu alpha arms. The pure PengRobinsonEos accepts an
//     optional `alpha{ model mathiasCopeman; c1; c2; c3; }` or
//     `alpha{ model twu; L; M; K; }` block. Both the first and the SECOND
//     temperature derivative of alpha are taken from the single source
//     pvt::prAlphaSecondDerivative (closed form, never finite-differenced);
//     an undeclared alpha keeps the historical PR76/PR78 kappa arithmetic
//     byte for byte.
//   * PengRobinsonMixtureEos: the multi-component PR cubic with the pvt
//     built-in component table, declared mole fractions, declared constant
//     binary interaction parameters kij, per-component ideal-gas cp
//     (cpA + cpB T, mole basis) and optional per-component alpha overrides.
//     Its aMix(T), daMix/dT and d2aMix/dT2 come from the single source
//     pvt::mixtureATemperatureDerivatives; the gas branch inverts (rho, e)
//     and (rho, p) -> T by Newton exactly like the pure arm.
//   * MixtureTransportModel: temperature/pressure-dependent viscosity and
//     conductivity declared in a top-level `transport{}` block -- LBC
//     viscosity (pvt::lbcViscosity at the EOS molar volume) and Prandtl /
//     Eucken / modified-Eucken / Stiel-Thodos conductivity (pvt single
//     sources). Every coefficient is evaluated per cell from the EOS
//     thermoState, never frozen at a reference point.
//
/// Every datum is declared by the case -- critical point, acentric factor,
/// molar mass and the linear ideal-gas molar heat capacity cp_ig = cpA +
/// cpB*T (J/mol/K) -- the library ships no tabulated component table here
/// (the pvt Components.h table serves the flashers; this EOS takes the
/// numbers for the pure arm, and by NAME for the mixture arm). The alpha
/// branch is taken from pvt so the real-gas arm can never price a different
/// alpha than the PVT side does.
//
// The closures, per mole with v = M/rho, a(T) = a_c alpha(T),
// den = v^2 + 2 b v - b^2:
//   p        = R T/(v-b) - a/den
//   u_dep    = (T a' - a)/(2 sqrt2 b) ln[(v+(1+sqrt2)b)/(v+(1-sqrt2)b)]
//   cv       = cp_ig - R + T a''/(2 sqrt2 b) ln[...]
//   cp - cv  = -T (dp/dT|v)^2 / (dp/dv|T)
//   c^2      = (cp/cv) (dp/drho)|T
// The (rho, e) -> T inversion is Newton on e(T) with de/dT = cv; the
// (rho, p) -> T inversion is Newton on p(T). Both refuse a non-converged or
// non-physical root loudly (v <= b, cv <= 0, c^2 <= 0). For the mixture arm
// the ideal-gas terms are the mole-fraction weighted cp coefficients
// cpA_mix = sum x_i cpA_i, cpB_mix = sum x_i cpB_i and the molar mass is
// M_mix = sum x_i M_i; the departure terms use aMix(T), bMix.

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Vector.h"
#include "cf/fvm/CompressibleFlow.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/Enthalpy.h"
#include "cf/pvt/PengRobinson.h"
#include "cf/pvt/ThermalConductivity.h"
#include "cf/pvt/Viscosity.h"

namespace cf::compressible
{

namespace prdetail
{

// the universal gas constant, from the single source in src/pvt
constexpr scalar kRgas = pvt::kGasConstant;

struct PrCore
{
    scalar aC = 0;   // Pa m6 / mol2
    scalar b = 0;    // m3 / mol
    scalar kappa = 0;
};

inline PrCore prCore(scalar Tc, scalar Pc, scalar omega)
{
    PrCore c;
    c.kappa = pvt::prKappa(omega);
    c.aC = 0.45724 * kRgas * kRgas * Tc * Tc / Pc;
    c.b = 0.07780 * kRgas * Tc / Pc;
    return c;
}

// 5.554 (REALTRANS): opt-in alpha-function selection for the pure arm.
// Kind::pr is the historical PR76/PR78 kappa branch and is the only arm the
// pre-5.554 arithmetic ever prices; the two declared arms carry the
// Mathias-Copeman (1983) triple (c1, c2, c3) or the Twu (1995) triple
// (L, M, K). The coefficients are declared by the case, never invented here.
struct AlphaModel
{
    enum class Kind { pr, mathiasCopeman, twu };
    Kind kind = Kind::pr;
    scalar c1 = 0;
    scalar c2 = 0;
    scalar c3 = 0;

    bool declared() const { return kind != Kind::pr; }
};

inline AlphaModel prAlphaModelFromBlock(const Dictionary& ab,
                                        const std::string& where)
{
    AlphaModel am;
    if (!ab.has("model"))
        cfFatal(where + ": alpha{} must declare 'model' (mathiasCopeman | twu)");
    const std::string model = ab.getWord("model");
    if (model == "mathiasCopeman")
    {
        am.kind = AlphaModel::Kind::mathiasCopeman;
        for (const std::string& k : ab.keys())
            if (k != "model" && k != "c1" && k != "c2" && k != "c3")
                cfFatal(where + ": unknown key '" + k + "' in alpha{} for model"
                        " mathiasCopeman (allowed: model, c1, c2, c3)");
        for (const char* k : {"c1", "c2", "c3"})
            if (!ab.has(k))
                cfFatal(std::string(where) + ": alpha{} model mathiasCopeman must"
                        " declare '" + k + "' -- all three coefficients are"
                        " declared, never defaulted");
        am.c1 = ab.getScalar("c1");
        am.c2 = ab.getScalar("c2");
        am.c3 = ab.getScalar("c3");
    }
    else if (model == "twu")
    {
        am.kind = AlphaModel::Kind::twu;
        for (const std::string& k : ab.keys())
            if (k != "model" && k != "L" && k != "M" && k != "K")
                cfFatal(where + ": unknown key '" + k + "' in alpha{} for model"
                        " twu (allowed: model, L, M, K)");
        for (const char* k : {"L", "M", "K"})
            if (!ab.has(k))
                cfFatal(std::string(where) + ": alpha{} model twu must declare"
                        " '" + k + "' -- all three coefficients are declared,"
                        " never defaulted");
        am.c1 = ab.getScalar("L");
        am.c2 = ab.getScalar("M");
        am.c3 = ab.getScalar("K");
    }
    else
    {
        cfFatal(where + ": alpha model '" + model + "' is not implemented"
                " (mathiasCopeman | twu) -- the case would run on an alpha"
                " function it never declared");
    }
    if (!std::isfinite(am.c1) || !std::isfinite(am.c2) || !std::isfinite(am.c3))
        cfFatal(where + ": alpha coefficients must be finite");
    return am;
}

// alpha(T) and its first two temperature derivatives on the PR76 Soave-type
// arm, alpha = [1 + kappa (1 - sqrt(T/Tc))]^2. d2alpha/dT2 is what the sound
// speed's cv departure needs; it is derived here in closed form, so the
// closure never finite-differences its own EOS. 5.554: when an AlphaModel is
// declared the three values come from the pvt single source
// prAlphaSecondDerivative; the undeclared arm evaluates the exact historical
// expressions (byte-identical to the pre-5.554 kernel).
inline void prAlpha(const PrCore& c, scalar Tc, scalar T,
                    const AlphaModel& am,
                    scalar& a, scalar& da, scalar& d2a)
{
    if (!am.declared())
    {
        const scalar s = std::sqrt(T / Tc);
        const scalar f = 1.0 + c.kappa * (1.0 - s);
        const scalar rootTTc = std::sqrt(T * Tc);
        a = c.aC * f * f;
        da = -c.aC * c.kappa * f / rootTTc;
        d2a = c.aC * (c.kappa * c.kappa / (2.0 * T * Tc)
                      + c.kappa * f / (2.0 * T * rootTTc));
        return;
    }
    pvt::Component comp;
    comp.Tc = Tc;
    if (am.kind == AlphaModel::Kind::mathiasCopeman)
        comp.mcAlpha = {am.c1, am.c2, am.c3};
    else
        comp.twuAlpha = {am.c1, am.c2, am.c3};
    scalar alpha = 0.0, dAlphaDT = 0.0, d2AlphaDT2 = 0.0;
    pvt::prAlphaSecondDerivative(comp, T, alpha, dAlphaDT, d2AlphaDT2);
    a = c.aC * alpha;
    da = c.aC * dAlphaDT;
    d2a = c.aC * d2AlphaDT2;
}

// molar volume from the mass density, with the hard-core refusal.
inline scalar prVolume(scalar molarMass, const PrCore& c, scalar rho)
{
    if (!std::isfinite(rho) || !(rho > 0.0))
        cfFatal("pengRobinson eos: non-positive density");
    const scalar v = molarMass / rho;
    if (!(v > c.b))
        cfFatal("pengRobinson eos: density beyond the covolume (v <= b) -- the"
                " PR gas branch does not price compressed states past the"
                " hard core");
    return v;
}

// (v, p) -> T: Newton on p(T) = R T/(v-b) - a(T)/den. dp/dT|v > 0 on the gas
// branch (a' < 0), so the solve is monotone; the ideal estimate starts it.
inline scalar prTempFromPressure(scalar Tc, scalar molarMass, const PrCore& c,
                                 const AlphaModel& am, scalar v, scalar p)
{
    scalar T = p * v / kRgas;
    if (!(T > 0.0)) cfFatal("pengRobinson eos: the (rho, p) state is not hot"
                            " (the ideal estimate came back non-positive)");
    for (int it = 0; it < 80; ++it)
    {
        scalar a, da, d2a;
        prAlpha(c, Tc, T, am, a, da, d2a);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        const scalar f = kRgas * T / (v - c.b) - a / den - p;
        const scalar df = kRgas / (v - c.b) - da / den;
        if (!(df > 0.0))
            cfFatal("pengRobinson eos: the (rho, p) inversion met a"
                    " non-increasing isochore -- the state sits on the"
                    " spinodal; the 3D real-gas arm prices only stable gas"
                    " states");
        if (std::abs(f) <= 1e-13 * std::max(std::abs(p), scalar{1.0})) return T;
        T -= f / df;
        if (!(T > 0.0))
            cfFatal("pengRobinson eos: the (rho, p) -> T inversion left the"
                    " hot half-line -- no PR gas root for this state");
    }
    cfFatal("pengRobinson eos: the (rho, p) -> T inversion did not converge");
}

// (v, e_mass) -> T: Newton on e(T) with de/dT = cv(T) > 0 (refused if not).
inline scalar prTempFromEnergy(scalar Tc, scalar cpA, scalar cpB,
                               scalar molarMass, const PrCore& c,
                               const AlphaModel& am, scalar v, scalar eMass)
{
    const scalar sq2 = std::sqrt(2.0);
    const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
    // ideal quadratic start: cpA T + cpB T^2/2 - R T = M * eMass
    const scalar aa = 0.5 * cpB;
    const scalar bb = cpA - kRgas;
    const scalar cc = -molarMass * eMass;
    scalar T = 300.0;
    if (aa > 0.0)
    {
        const scalar disc = bb * bb - 4.0 * aa * cc;
        if (disc >= 0.0) T = (-bb + std::sqrt(disc)) / (2.0 * aa);
    }
    else if (bb > 0.0) T = -cc / bb;
    if (!(T > 0.0)) T = 300.0;
    for (int it = 0; it < 100; ++it)
    {
        scalar a, da, d2a;
        prAlpha(c, Tc, T, am, a, da, d2a);
        const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
        const scalar cvDep = T * d2a * L / (2.0 * sq2 * c.b);
        const scalar eM = cpA * T + 0.5 * cpB * T * T - kRgas * T + uDep;
        const scalar cvM = cpA + cpB * T - kRgas + cvDep;
        if (!(cvM > 0.0))
            cfFatal("pengRobinson eos: a non-positive heat capacity at T ="
                    " the state left the gas phase");
        const scalar f = eM / molarMass - eMass;
        if (std::abs(f) <= 1e-13 * std::max(std::abs(eMass), scalar{1.0})) return T;
        T -= f / (cvM / molarMass);
        if (!(T > 0.0))
            cfFatal("pengRobinson eos: the (rho, e) -> T inversion left the hot"
                    " half-line -- no PR gas root for this energy");
    }
    cfFatal("pengRobinson eos: the (rho, e) -> T inversion did not converge");
}

} // namespace prdetail

struct PengRobinsonEos : EosModel
{
    scalar Tc = 0;        // K
    scalar Pc = 0;        // Pa
    scalar omega = 0;     // -
    scalar molarMass = 0; // kg/mol
    scalar cpA = 0;       // J/(mol K)
    scalar cpB = 0;       // J/(mol K^2)
    prdetail::AlphaModel alphaModel; // 5.554: opt-in MC/Twu arm (default PR76)

    void validate() const
    {
        if (!std::isfinite(Tc) || !(Tc > 0.0) || !std::isfinite(Pc) || !(Pc > 0.0)
            || !std::isfinite(molarMass) || !(molarMass > 0.0)
            || !std::isfinite(cpA) || !(cpA > 0.0) || !std::isfinite(cpB))
            cfFatal("pengRobinson eos: Tc, Pc, M and cpA must be finite and"
                    " positive, cpB finite");
        if (!std::isfinite(omega) || omega < 0.0 || omega > 1.5)
            cfFatal("pengRobinson eos: omega must be finite in [0, 1.5] (the PR76/"
                    "PR78 kappa branch this closure prices)");
    }

    static PengRobinsonEos fromCase(const Dictionary& d)
    {
        PengRobinsonEos e;
        static const std::vector<std::string> allowed =
            {"type", "Tc", "Pc", "omega", "M", "cpA", "cpB", "alpha"};
        for (const std::string& k : d.keys())
            if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
                cfFatal("pengRobinson eos: unknown key '" + k + "'");
        e.Tc = d.getScalar("Tc");
        e.Pc = d.getScalar("Pc");
        e.omega = d.getScalar("omega");
        e.molarMass = d.getScalar("M");
        e.cpA = d.getScalar("cpA");
        e.cpB = d.getScalarOr("cpB", 0.0);
        if (d.has("alpha"))
            e.alphaModel = prdetail::prAlphaModelFromBlock(
                d.getDict("alpha"), "pengRobinson eos");
        e.validate();
        return e;
    }

    scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar eMass = rhoE / rho - 0.5 * dot(mom, mom) / (rho * rho);
        const scalar T = prdetail::prTempFromEnergy(Tc, cpA, cpB, molarMass, c,
                                                    alphaModel, v, eMass);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, alphaModel, a, da, d2a);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        return prdetail::kRgas * T / (v - c.b) - a / den;
    }

    scalar temperature(scalar p, scalar rho) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        return prdetail::prTempFromPressure(Tc, molarMass, c, alphaModel, v, p);
    }

    scalar internalEnergy(scalar rho, scalar p) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar T = prdetail::prTempFromPressure(Tc, molarMass, c, alphaModel,
                                                      v, p);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, alphaModel, a, da, d2a);
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
        const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
        return (cpA * T + 0.5 * cpB * T * T - prdetail::kRgas * T + uDep) / molarMass;
    }

    scalar soundSpeed(scalar rho, scalar p) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar T = prdetail::prTempFromPressure(Tc, molarMass, c, alphaModel,
                                                      v, p);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, alphaModel, a, da, d2a);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        const scalar dpdT = prdetail::kRgas / (v - c.b) - da / den;
        const scalar dpdv = -prdetail::kRgas * T / ((v - c.b) * (v - c.b))
                           + a * (2.0 * v + 2.0 * c.b) / (den * den);
        if (!(dpdv < 0.0))
            cfFatal("pengRobinson eos: a mechanically unstable isotherm (dp/dv >= 0)"
                    " -- the state sits inside the spinodal");
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
        const scalar cvM = cpA + cpB * T - prdetail::kRgas
                         + T * d2a * L / (2.0 * sq2 * c.b);
        if (!(cvM > 0.0))
            cfFatal("pengRobinson eos: a non-positive heat capacity at the state");
        const scalar cpM = cvM - T * dpdT * dpdT / dpdv;
        const scalar dpdrhoT = -(v * v / molarMass) * dpdv;
        const scalar c2 = (cpM / cvM) * dpdrhoT;
        if (!(c2 > 0.0) || !std::isfinite(c2))
            cfFatal("pengRobinson eos: a non-positive squared sound speed at the"
                    " state -- no real characteristic speed");
        return std::sqrt(c2);
    }
};

/// 5.554 (REALTRANS): the `transport{}` declaration of the real-gas arm.
/// Absent block => declared() == false and the legacy constant transport{}
/// (viscous{mu} / heatFlux{kappa}) is untouched. Declared models:
///   viscosity    { model lbc; }                  Lohrenz-Bray-Clark
///   conductivity { model prandtl; Pr ...; }       k = mu cp / Pr
///   conductivity { model eucken; }                k = mu (cp + 5/4 R/M)
///   conductivity { model modifiedEucken; }        k = mu Cv/MW (1.32+1.77R/Cv)
///   conductivity { model stielThodos; c ...; m ...; }  dilute-gas power law
/// Every model is priced by a pvt single source (Viscosity.h /
/// ThermalConductivity.h) at the cell's own EOS state; nothing is tabulated.
struct MixtureTransportModel
{
    enum class Conductivity
    {
        none,
        prandtl,
        eucken,
        modifiedEucken,
        stielThodos
    };

    bool declared = false;
    bool hasViscosity = false;
    Conductivity conductivity = Conductivity::none;
    scalar prandtl = 0; // Pr, prandtl model
    scalar stC = 0;     // Stiel-Thodos power-law coefficient c
    scalar stM = 0;     // Stiel-Thodos power-law exponent m

    static MixtureTransportModel fromCase(const Dictionary& caseDict);
    bool conducting() const { return declared && conductivity != Conductivity::none; }
    const char* conductivityName() const
    {
        switch (conductivity)
        {
            case Conductivity::prandtl: return "prandtl";
            case Conductivity::eucken: return "eucken";
            case Conductivity::modifiedEucken: return "modifiedEucken";
            case Conductivity::stielThodos: return "stielThodos";
            default: return "none";
        }
    }
};

struct PengRobinsonMixtureEos;

/// 5.554 (REALTRANS): multi-component Peng-Robinson cubic for the 3D
/// compressible real-gas arm. Declared in `eos{ type pengRobinsonMixture; }`:
///   composition { methane 0.7; carbonDioxide 0.3; }   mole fractions, sum 1
///   cp          { methane { cpA 35.69; cpB 0.0; } ... } per-component ideal cp
///   kij         { methane.carbonDioxide 0.0919; }      optional constant kij
///   alpha       { methane { model twu; L ...; M ...; K ...; } } optional
/// The gas branch only (single phase, v > bMix); the composition is fixed by
/// the case (no flash inside the 3D march -- the phFlash route is the
/// declared thermoProbe{} diagnostic, see compressibleApp.cpp).
struct PengRobinsonMixtureEos : EosModel
{
    pvt::Mixture mix;
    scalar cpA = 0;       // J/(mol K), mole-fraction weighted ideal cp
    scalar cpB = 0;       // J/(mol K^2)
    scalar molarMass = 0; // kg/mol, M_mix
    scalar bMix = 0;      // m3/mol
    std::vector<scalar> componentCpA; // per component, J/(mol K)
    std::vector<scalar> componentCpB; // per component, J/(mol K^2)
    // LBC / Stiel-Thodos component tables, built once from the pvt table:
    // MW [g/mol], Tc [K], Pc [Pa], Vc [m3/mol] (PR76 Zc = 0.3074 fallback)
    // and the Kay pseudo-critical averages.
    std::vector<scalar> lbcMWs, lbcTcs, lbcPcs, lbcVcs;
    scalar lbcTcMix = 0, lbcPcMix = 0;

    struct ThermoState
    {
        scalar T = 0;        // K
        scalar v = 0;        // m3/mol
        scalar cpMolar = 0;  // J/(mol K)
        scalar cvMolar = 0;  // J/(mol K)
    };

    void validate() const
    {
        if (mix.size() == 0)
            cfFatal("pengRobinsonMixture eos: composition{} must declare at"
                    " least one component");
        if (!std::isfinite(molarMass) || !(molarMass > 0.0))
            cfFatal("pengRobinsonMixture eos: mixture molar mass must be"
                    " positive and finite");
        if (!std::isfinite(cpA) || !(cpA > 0.0) || !std::isfinite(cpB))
            cfFatal("pengRobinsonMixture eos: mixture cpA must be positive and"
                    " finite, cpB finite (declared ideal-gas cp)");
        if (!std::isfinite(bMix) || !(bMix > 0.0))
            cfFatal("pengRobinsonMixture eos: mixture covolume bMix must be"
                    " positive and finite");
    }

    static PengRobinsonMixtureEos fromCase(const Dictionary& d);

    scalar volume(scalar rho) const
    {
        if (!std::isfinite(rho) || !(rho > 0.0))
            cfFatal("pengRobinsonMixture eos: non-positive density");
        const scalar v = molarMass / rho;
        if (!(v > bMix))
            cfFatal("pengRobinsonMixture eos: density beyond the covolume"
                    " (v <= bMix) -- the PR gas branch does not price compressed"
                    " states past the hard core");
        return v;
    }

    scalar tempFromPressure(scalar v, scalar p) const
    {
        scalar T = p * v / prdetail::kRgas;
        if (!(T > 0.0))
            cfFatal("pengRobinsonMixture eos: the (rho, p) state is not hot"
                    " (the ideal estimate came back non-positive)");
        const scalar den = v * v + 2.0 * bMix * v - bMix * bMix;
        for (int it = 0; it < 80; ++it)
        {
            const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, T);
            const scalar f = prdetail::kRgas * T / (v - bMix) - at.aMix / den - p;
            const scalar df = prdetail::kRgas / (v - bMix) - at.daMixDT / den;
            if (!(df > 0.0))
                cfFatal("pengRobinsonMixture eos: the (rho, p) inversion met a"
                        " non-increasing isochore -- the state sits on the"
                        " spinodal; the 3D real-gas arm prices only stable gas"
                        " states");
            if (std::abs(f) <= 1e-13 * std::max(std::abs(p), scalar{1.0})) return T;
            T -= f / df;
            if (!(T > 0.0))
                cfFatal("pengRobinsonMixture eos: the (rho, p) -> T inversion"
                        " left the hot half-line -- no PR gas root for this"
                        " state");
        }
        cfFatal("pengRobinsonMixture eos: the (rho, p) -> T inversion did not"
                " converge");
    }

    scalar tempFromEnergy(scalar v, scalar eMass) const
    {
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * bMix)
                                  / (v + (1.0 - sq2) * bMix));
        const scalar aa = 0.5 * cpB;
        const scalar bb = cpA - prdetail::kRgas;
        const scalar cc = -molarMass * eMass;
        scalar T = 300.0;
        if (aa > 0.0)
        {
            const scalar disc = bb * bb - 4.0 * aa * cc;
            if (disc >= 0.0) T = (-bb + std::sqrt(disc)) / (2.0 * aa);
        }
        else if (bb > 0.0) T = -cc / bb;
        if (!(T > 0.0)) T = 300.0;
        for (int it = 0; it < 100; ++it)
        {
            const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, T);
            const scalar uDep = (T * at.daMixDT - at.aMix) * L / (2.0 * sq2 * bMix);
            const scalar cvDep = T * at.d2aMixDT2 * L / (2.0 * sq2 * bMix);
            const scalar eM = cpA * T + 0.5 * cpB * T * T - prdetail::kRgas * T + uDep;
            const scalar cvM = cpA + cpB * T - prdetail::kRgas + cvDep;
            if (!(cvM > 0.0))
                cfFatal("pengRobinsonMixture eos: a non-positive heat capacity at"
                        " T = the state left the gas phase");
            const scalar f = eM / molarMass - eMass;
            if (std::abs(f) <= 1e-13 * std::max(std::abs(eMass), scalar{1.0})) return T;
            T -= f / (cvM / molarMass);
            if (!(T > 0.0))
                cfFatal("pengRobinsonMixture eos: the (rho, e) -> T inversion"
                        " left the hot half-line -- no PR gas root for this"
                        " energy");
        }
        cfFatal("pengRobinsonMixture eos: the (rho, e) -> T inversion did not"
                " converge");
    }

    // T, v, cp, cv of a (rho, p) state on the gas branch -- the state the
    // transport closures consume per cell.
    ThermoState thermoState(scalar rho, scalar p) const
    {
        ThermoState st;
        st.v = volume(rho);
        st.T = tempFromPressure(st.v, p);
        const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, st.T);
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((st.v + (1.0 + sq2) * bMix)
                                  / (st.v + (1.0 - sq2) * bMix));
        const scalar den = st.v * st.v + 2.0 * bMix * st.v - bMix * bMix;
        const scalar dpdT = prdetail::kRgas / (st.v - bMix) - at.daMixDT / den;
        const scalar dpdv = -prdetail::kRgas * st.T / ((st.v - bMix) * (st.v - bMix))
                           + at.aMix * (2.0 * st.v + 2.0 * bMix) / (den * den);
        if (!(dpdv < 0.0))
            cfFatal("pengRobinsonMixture eos: a mechanically unstable isotherm"
                    " (dp/dv >= 0) -- the state sits inside the spinodal");
        const scalar cvM = cpA + cpB * st.T - prdetail::kRgas
                         + st.T * at.d2aMixDT2 * L / (2.0 * sq2 * bMix);
        if (!(cvM > 0.0))
            cfFatal("pengRobinsonMixture eos: a non-positive heat capacity at the"
                    " state");
        st.cvMolar = cvM;
        st.cpMolar = cvM - st.T * dpdT * dpdT / dpdv;
        return st;
    }

    // Per-cell viscosity and conductivity from the declared transport{} model.
    void transportAt(scalar rho, scalar p, const MixtureTransportModel& model,
                     scalar& mu, scalar& kappa) const;

    scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const override
    {
        const scalar v = volume(rho);
        const scalar eMass = rhoE / rho - 0.5 * dot(mom, mom) / (rho * rho);
        const scalar T = tempFromEnergy(v, eMass);
        const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, T);
        const scalar den = v * v + 2.0 * bMix * v - bMix * bMix;
        return prdetail::kRgas * T / (v - bMix) - at.aMix / den;
    }

    scalar temperature(scalar p, scalar rho) const override
    {
        return tempFromPressure(volume(rho), p);
    }

    scalar internalEnergy(scalar rho, scalar p) const override
    {
        const scalar v = volume(rho);
        const scalar T = tempFromPressure(v, p);
        const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, T);
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * bMix)
                                  / (v + (1.0 - sq2) * bMix));
        const scalar uDep = (T * at.daMixDT - at.aMix) * L / (2.0 * sq2 * bMix);
        return (cpA * T + 0.5 * cpB * T * T - prdetail::kRgas * T + uDep) / molarMass;
    }

    scalar soundSpeed(scalar rho, scalar p) const override
    {
        const ThermoState st = thermoState(rho, p);
        const pvt::PrMixtureATemperature at = pvt::mixtureATemperatureDerivatives(mix, st.T);
        const scalar den = st.v * st.v + 2.0 * bMix * st.v - bMix * bMix;
        const scalar dpdT = prdetail::kRgas / (st.v - bMix) - at.daMixDT / den;
        const scalar dpdv = -prdetail::kRgas * st.T / ((st.v - bMix) * (st.v - bMix))
                           + at.aMix * (2.0 * st.v + 2.0 * bMix) / (den * den);
        if (!(dpdv < 0.0))
            cfFatal("pengRobinsonMixture eos: a mechanically unstable isotherm"
                    " (dp/dv >= 0) -- the state sits inside the spinodal");
        const scalar cpM = st.cvMolar - st.T * dpdT * dpdT / dpdv;
        const scalar dpdrhoT = -(st.v * st.v / molarMass) * dpdv;
        const scalar c2 = (cpM / st.cvMolar) * dpdrhoT;
        if (!(c2 > 0.0) || !std::isfinite(c2))
            cfFatal("pengRobinsonMixture eos: a non-positive squared sound speed"
                    " at the state -- no real characteristic speed");
        return std::sqrt(c2);
    }
};

inline MixtureTransportModel MixtureTransportModel::fromCase(const Dictionary& caseDict)
{
    MixtureTransportModel m;
    if (!caseDict.has("transport")) return m;
    m.declared = true;
    const Dictionary& td = caseDict.getDict("transport");
    for (const std::string& k : td.keys())
        if (k != "viscosity" && k != "conductivity")
            cfFatal("compressible: unknown key '" + k + "' in transport{}"
                    " (allowed: viscosity, conductivity)");
    if (!td.has("viscosity") && !td.has("conductivity"))
        cfFatal("compressible: transport{} must declare viscosity{...} and/or"
                " conductivity{...} -- an empty block defines no model");
    if (td.has("viscosity"))
    {
        const Dictionary& vd = td.getDict("viscosity");
        for (const std::string& k : vd.keys())
            if (k != "model")
                cfFatal("compressible: unknown key '" + k + "' in transport"
                        " viscosity{} (allowed: model)");
        if (!vd.has("model"))
            cfFatal("compressible: transport viscosity{} must declare 'model'");
        const std::string model = vd.getWord("model");
        if (model != "lbc")
            cfFatal("compressible: transport viscosity model '" + model + "' is"
                    " not implemented (lbc) -- the case would run on a viscosity"
                    " it never declared");
        m.hasViscosity = true;
    }
    if (td.has("conductivity"))
    {
        const Dictionary& cd = td.getDict("conductivity");
        if (!cd.has("model"))
            cfFatal("compressible: transport conductivity{} must declare 'model'");
        const std::string model = cd.getWord("model");
        if (model == "prandtl" || model == "eucken" || model == "modifiedEucken")
        {
            if (model == "prandtl") m.conductivity = Conductivity::prandtl;
            else if (model == "eucken") m.conductivity = Conductivity::eucken;
            else m.conductivity = Conductivity::modifiedEucken;
            for (const std::string& k : cd.keys())
                if (k != "model" && !(model == "prandtl" && k == "Pr"))
                    cfFatal("compressible: unknown key '" + k + "' in transport"
                            " conductivity{} for model " + model);
            if (model == "prandtl")
            {
                if (!cd.has("Pr"))
                    cfFatal("compressible: transport conductivity model prandtl"
                            " must declare 'Pr' -- no Prandtl number is"
                            " defaulted");
                m.prandtl = cd.getScalar("Pr");
                if (!(m.prandtl > 0.0) || !std::isfinite(m.prandtl))
                    cfFatal("compressible: transport conductivity Pr must be"
                            " finite and positive");
            }
            if (!m.hasViscosity)
                cfFatal("compressible: transport conductivity model '" + model
                        + "' consumes mu -- declare transport{ viscosity{ model"
                          " lbc; } ... } together with it");
        }
        else if (model == "stielThodos")
        {
            m.conductivity = Conductivity::stielThodos;
            for (const std::string& k : cd.keys())
                if (k != "model" && k != "c" && k != "m")
                    cfFatal("compressible: unknown key '" + k + "' in transport"
                            " conductivity{} for model stielThodos (allowed:"
                            " model, c, m)");
            for (const char* k : {"c", "m"})
                if (!cd.has(k))
                    cfFatal(std::string("compressible: transport conductivity"
                                    " model stielThodos must declare '") + k
                            + "' -- the power-law coefficients are declared,"
                              " never defaulted");
            m.stC = cd.getScalar("c");
            m.stM = cd.getScalar("m");
            if (!(m.stC > 0.0) || !std::isfinite(m.stC)
                || !(m.stM > 0.0) || !std::isfinite(m.stM))
                cfFatal("compressible: transport conductivity stielThodos c and m"
                        " must be finite and positive");
        }
        else
        {
            cfFatal("compressible: transport conductivity model '" + model + "'"
                    " is not implemented (prandtl | eucken | modifiedEucken |"
                    " stielThodos) -- the case would run on a conductivity it"
                    " never declared");
        }
    }
    return m;
}

inline PengRobinsonMixtureEos PengRobinsonMixtureEos::fromCase(const Dictionary& d)
{
    static const std::vector<std::string> allowed =
        {"type", "composition", "cp", "kij", "alpha"};
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("pengRobinsonMixture eos: unknown key '" + k + "' (allowed:"
                    " type, composition, cp, kij, alpha)");
    if (!d.has("composition"))
        cfFatal("pengRobinsonMixture eos: composition{} is required -- declare"
                " the mole fractions of the built-in pvt components");
    if (!d.has("cp"))
        cfFatal("pengRobinsonMixture eos: cp{} is required -- declare cpA and"
                " cpB for every component (nothing is tabulated)");
    const Dictionary& compD = d.getDict("composition");
    if (compD.size() == 0)
        cfFatal("pengRobinsonMixture eos: composition{} is empty");
    std::vector<std::string> names;
    std::vector<pvt::Component> comps;
    std::vector<scalar> z;
    scalar zSum = 0.0;
    for (const std::string& name : compD.keys())
    {
        if (compD.find(name).kind != Dictionary::Kind::scalar)
            cfFatal("pengRobinsonMixture eos: composition entry '" + name
                    + "' must be a mole fraction scalar");
        bool found = false;
        pvt::Component c = pvt::componentByName(name, found);
        if (!found)
            cfFatal("pengRobinsonMixture eos: unknown component '" + name
                    + "' in composition{} (built-in: methane, ethane, propane,"
                      " iButane, nButane, nPentane, nHexane, carbonDioxide,"
                      " hydrogenSulphide, nitrogen, water)");
        const scalar frac = compD.getScalar(name);
        if (!std::isfinite(frac) || !(frac > 0.0))
            cfFatal("pengRobinsonMixture eos: composition mole fraction for '"
                    + name + "' must be finite and positive");
        names.push_back(name);
        comps.push_back(c);
        z.push_back(frac);
        zSum += frac;
    }
    if (std::abs(zSum - 1.0) > 1.0e-9)
        cfFatal("pengRobinsonMixture eos: composition mole fractions must sum to"
                " 1 (got " + std::to_string(zSum) + ")");

    const Dictionary& cpD = d.getDict("cp");
    for (const std::string& k : cpD.keys())
        if (std::find(names.begin(), names.end(), k) == names.end())
            cfFatal("pengRobinsonMixture eos: cp{} names '" + k
                    + "' which is not in composition{}");
    PengRobinsonMixtureEos e;
    e.componentCpA.assign(names.size(), 0.0);
    e.componentCpB.assign(names.size(), 0.0);
    for (std::size_t i = 0; i < names.size(); ++i)
    {
        if (!cpD.has(names[i]))
            cfFatal("pengRobinsonMixture eos: cp{} must declare component '"
                    + names[i] + "' (cpA, cpB)");
        const Dictionary& cpd = cpD.getDict(names[i]);
        for (const std::string& k : cpd.keys())
            if (k != "cpA" && k != "cpB")
                cfFatal("pengRobinsonMixture eos: unknown key '" + k + "' in cp{}"
                        " for component '" + names[i] + "' (allowed: cpA, cpB)");
        if (!cpd.has("cpA"))
            cfFatal("pengRobinsonMixture eos: cp{} for component '" + names[i]
                    + "' must declare 'cpA' -- no ideal-gas heat capacity is"
                      " defaulted");
        e.componentCpA[i] = cpd.getScalar("cpA");
        e.componentCpB[i] = cpd.getScalarOr("cpB", 0.0);
        if (!std::isfinite(e.componentCpA[i]) || !(e.componentCpA[i] > 0.0)
            || !std::isfinite(e.componentCpB[i]))
            cfFatal("pengRobinsonMixture eos: cpA must be finite and positive,"
                    " cpB finite, for component '" + names[i] + "'");
        e.cpA += z[i] * e.componentCpA[i];
        e.cpB += z[i] * e.componentCpB[i];
    }

    if (d.has("alpha"))
    {
        const Dictionary& alD = d.getDict("alpha");
        for (const std::string& k : alD.keys())
            if (std::find(names.begin(), names.end(), k) == names.end())
                cfFatal("pengRobinsonMixture eos: alpha{} names '" + k
                        + "' which is not in composition{}");
        for (std::size_t i = 0; i < names.size(); ++i)
        {
            if (!alD.has(names[i])) continue;
            const prdetail::AlphaModel am = prdetail::prAlphaModelFromBlock(
                alD.getDict(names[i]), "pengRobinsonMixture eos");
            if (am.kind == prdetail::AlphaModel::Kind::mathiasCopeman)
                comps[i].mcAlpha = {am.c1, am.c2, am.c3};
            else
                comps[i].twuAlpha = {am.c1, am.c2, am.c3};
        }
    }

    pvt::Mixture mix;
    for (std::size_t i = 0; i < names.size(); ++i) mix.add(comps[i], z[i]);
    mix.setFractions(z);

    if (d.has("kij"))
    {
        const Dictionary& kd = d.getDict("kij");
        std::set<std::string> seen;
        for (const std::string& key : kd.keys())
        {
            const std::size_t dotPos = key.find('.');
            if (dotPos == std::string::npos || dotPos == 0
                || dotPos + 1 >= key.size()
                || key.find('.', dotPos + 1) != std::string::npos)
                cfFatal("pengRobinsonMixture eos: kij key '" + key + "' must be"
                        " 'componentA.componentB'");
            const std::string a = key.substr(0, dotPos);
            const std::string b = key.substr(dotPos + 1);
            const auto ia = std::find(names.begin(), names.end(), a);
            const auto ib = std::find(names.begin(), names.end(), b);
            if (ia == names.end() || ib == names.end())
                cfFatal("pengRobinsonMixture eos: kij pair '" + key + "' names"
                        " a component that is not in composition{}");
            if (a == b)
                cfFatal("pengRobinsonMixture eos: kij pair '" + key + "' is a"
                        " self-pair (kii is identically zero)");
            const std::string canon = a < b ? a + "." + b : b + "." + a;
            if (!seen.insert(canon).second)
                cfFatal("pengRobinsonMixture eos: duplicate kij pair '" + key
                        + "'");
            const scalar kij = kd.getScalar(key);
            if (!std::isfinite(kij) || std::abs(kij) >= 1.0)
                cfFatal("pengRobinsonMixture eos: kij for pair '" + key
                        + "' must be finite with |kij| < 1 (a_ij = sqrt(ai aj)"
                          " (1 - kij) must stay positive)");
            mix.setBinaryInteraction(
                static_cast<std::size_t>(std::distance(names.begin(), ia)),
                static_cast<std::size_t>(std::distance(names.begin(), ib)), kij);
        }
    }

    e.mix = mix;
    e.molarMass = mix.molarMass();
    for (std::size_t i = 0; i < names.size(); ++i)
    {
        e.lbcMWs.push_back(comps[i].molarMass * 1.0e3); // kg/mol -> g/mol
        e.lbcTcs.push_back(comps[i].Tc);
        e.lbcPcs.push_back(comps[i].Pc);
        e.lbcTcMix += z[i] * comps[i].Tc;
        e.lbcPcMix += z[i] * comps[i].Pc;
    }
    e.lbcVcs = pvt::lbcCriticalVolumes(mix); // PR76 Zc = 0.3074 fallback
    e.bMix = pvt::mixtureATemperatureDerivatives(mix, 300.0).bMix;
    e.validate();
    return e;
}

inline void PengRobinsonMixtureEos::transportAt(scalar rho, scalar p,
                                               const MixtureTransportModel& model,
                                               scalar& mu, scalar& kappa) const
{
    if (!model.declared)
        cfFatal("pengRobinsonMixture eos: transportAt called without a declared"
                " transport{} block");
    const ThermoState st = thermoState(rho, p);
    mu = 0.0;
    kappa = 0.0;
    if (model.hasViscosity)
        mu = pvt::lbcViscosity(st.T, st.v, mix.fractions(), lbcMWs, lbcTcs,
                               lbcPcs, lbcVcs);
    switch (model.conductivity)
    {
        case MixtureTransportModel::Conductivity::prandtl:
            kappa = pvt::thermalConductivityFromPr(mu, st.cpMolar / molarMass,
                                                   model.prandtl);
            break;
        case MixtureTransportModel::Conductivity::eucken:
            kappa = pvt::euckenThermalConductivity(mu, st.cpMolar / molarMass,
                                                   molarMass);
            break;
        case MixtureTransportModel::Conductivity::modifiedEucken:
            kappa = pvt::modifiedEuckenThermalConductivity(mu, st.cvMolar,
                                                           molarMass * 1.0e3);
            break;
        case MixtureTransportModel::Conductivity::stielThodos:
            kappa = pvt::stielThodosGasThermalConductivity(
                st.T, lbcTcMix, lbcPcMix, molarMass * 1.0e3, model.stC, model.stM);
            break;
        case MixtureTransportModel::Conductivity::none:
            break;
    }
}

} // namespace cf::compressible
