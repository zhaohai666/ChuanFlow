#pragma once

// 5.555 (COMPMULTI): app-side composition-mixture closure for the opt-in
// compressible multiphase (VOF-style multi-material) and one-step reacting
// arms of chflow-3d-compressible.
//
// Placement (gate F, §5.409): the kernel only ever sees a cell's density,
// internal energy, pressure and sound speed; the mixture thermodynamics live
// here on the application side, so `cf3d` stays free of both the fluid library
// and any per-species chemistry. Every species is priced through the same
// `EosModel` surface the single-gas arms use:
//
//   * `idealGas` species: p_k = rho_k R_k T, e_k = R_k T/(gamma_k - 1) with
//     R_k = Ru / molarMass_k -- the per-species arms of IdealGasEos.
//   * `pengRobinson` species: the pure PengRobinsonEos (its own kappa or an
//     optional Mathias-Copeman / Twu alpha block), evaluated at (T, p) by
//     inverting the cubic for the molar volume and using the same closed-form
//     departure energy the single-gas PR arm uses.
//
// The mixture is the homogeneous-equilibrium model (single pressure, single
// temperature, no phase change): with mass fractions Y_k (sum 1) and specific
// volume v = 1/rho,
//
//     v = sum_k Y_k v_k(T, p)      e = sum_k Y_k e_k(T, p)
//
// For an all-ideal-gas mixture this is closed form: with R_mix = sum Y_k R_k
// and cv_mix = sum Y_k R_k/(gamma_k - 1), T = e/cv_mix, p = rho R_mix T and
// the frozen-composition sound speed is c^2 = (1 + R_mix/cv_mix) p/rho. With at
// least one PR species the (T, p) pair is solved per cell by a damped 2x2
// Newton on those two residuals (finite-difference Jacobian), the sound speed
// by central differences of the same closure along the isentrope
// (c^2 = v^2 [p (dp/de)_v - (dp/dv)_e]). Every non-converged or non-physical
// solve is refused loudly, never clamped.
//
// The one-step reaction (optional `reaction{}` sub-block) is a single
// irreversible global step fuel + s oxidiser -> (1 + s) product with a
// second-order mass-action Arrhenius rate
//
//     omega = A rho^2 Y_fuel Y_oxidiser exp(-Ea/(Ru T))      [kg/(m^3 s)]
//
// and heat release q [J/kg fuel]. The energy the equation set carries is the
// SENSIBLE energy; the reaction releases q omega into it, so the conserved
// combination of the discrete march is E + q * m_fuel (exact in a closed
// domain). The reaction consumes whichever species EOS were declared for
// fuel / oxidiser / product -- ideal gas or PR alike.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/CompressibleFlow.h"
#include "RealGasEos.h"

namespace cf::compressible
{

class CompositionMixture
{
public:
    struct Species
    {
        std::string name;
        bool real = false;       // false => idealGas, true => pengRobinson
        scalar gamma = 0.0;      // idealGas only
        scalar gasConstant = 0.0; // R = Ru/molarMass, J/(kg K), both arms
        scalar molarMass = 0.0;  // kg/mol
        PengRobinsonEos pr;      // real only

        // Low-temperature ideal-gas limit of the specific cv, used only to
        // seed the iterative closures; never enters a solved state.
        scalar cvGuess() const
        {
            if (!real) return gasConstant / (gamma - 1.0);
            return pr.cpA / pr.molarMass - gasConstant;
        }
    };

    std::vector<Species> species;
    bool reacting = false;
    std::size_t fuelIndex = 0;
    std::size_t oxidiserIndex = 0;
    std::size_t productIndex = 0;
    scalar preExponential = 0.0;  // A, m^3/(kg s)
    scalar activationEnergy = 0.0; // Ea, J/mol
    scalar stoichiometry = 0.0;   // s, kg oxidiser per kg fuel
    scalar heatRelease = 0.0;     // q, J/kg fuel

    std::size_t nSpecies() const { return species.size(); }

    bool allIdeal() const
    {
        for (const Species& sp : species)
            if (sp.real) return false;
        return true;
    }

    static CompositionMixture fromCase(const Dictionary& caseDict);

    // ------------------------------------------------------------------
    // mixture thermodynamics at (rho, e, Y): T, p, c
    // ------------------------------------------------------------------
    void state(scalar rho, scalar eMass, const std::vector<scalar>& Y,
               scalar& T, scalar& p, scalar& c) const
    {
        checkFractions(Y);
        if (!(rho > 0.0) || !std::isfinite(rho))
            cfFatal("compressible: mixture closure got a non-positive density");
        if (!std::isfinite(eMass))
            cfFatal("compressible: mixture closure got a non-finite internal energy");
        if (allIdeal())
        {
            scalar RG = 0.0, cvG = 0.0;
            for (std::size_t k = 0; k < species.size(); ++k)
            {
                RG += Y[k] * species[k].gasConstant;
                cvG += Y[k] * species[k].gasConstant / (species[k].gamma - 1.0);
            }
            if (!(cvG > 0.0) || !(RG > 0.0))
                cfFatal("compressible: ideal mixture closure got a non-positive heat"
                        " capacity or gas constant");
            T = eMass / cvG;
            p = rho * RG * T;
            if (!(T > 0.0) || !(p > 0.0) || !std::isfinite(T) || !std::isfinite(p))
                cfFatal("compressible: ideal mixture closure produced a non-physical"
                        " state (T = " + fmt(T) + ", p = " + fmt(p) + ") -- the"
                        " state left the declared gas phases");
            const scalar gammaMix = 1.0 + RG / cvG;
            c = std::sqrt(gammaMix * p / rho);
            return;
        }
        const scalar v = 1.0 / rho;
        scalar Tt = -1.0, pt = -1.0;
        solveTP(v, eMass, Y, Tt, pt);
        T = Tt;
        p = pt;
        c = soundSpeed(v, eMass, Y, Tt, pt);
    }

    // Seed (T, e) from a declared (rho, p, Y) state -- the t = 0 construction
    // of the conserved energy and of the closure's own inverse.
    void seed(scalar rho, scalar p, const std::vector<scalar>& Y,
              scalar& T, scalar& eMass) const
    {
        checkFractions(Y);
        if (!(rho > 0.0) || !std::isfinite(rho))
            cfFatal("compressible: mixture seed got a non-positive density");
        if (!(p > 0.0) || !std::isfinite(p))
            cfFatal("compressible: mixture seed got a non-positive pressure");
        scalar RG = 0.0, cvG = 0.0;
        for (std::size_t k = 0; k < species.size(); ++k)
        {
            RG += Y[k] * species[k].gasConstant;
            cvG += Y[k] * species[k].cvGuess();
        }
        if (!(RG > 0.0) || !(cvG > 0.0))
            cfFatal("compressible: mixture seed got a non-positive gas constant or"
                    " heat capacity");
        if (allIdeal())
        {
            T = p / (rho * RG);
            eMass = cvG * T;
            return;
        }
        const scalar vTarget = 1.0 / rho;
        scalar Tt = p / (rho * RG);
        if (!(Tt > 0.0)) Tt = 300.0;
        bool converged = false;
        for (int it = 0; it < 80; ++it)
        {
            scalar vs = 0.0;
            for (std::size_t k = 0; k < species.size(); ++k)
                if (Y[k] != 0.0) vs += Y[k] * speciesVolume(species[k], Tt, p);
            const scalar f = vs - vTarget;
            if (std::abs(f) <= 1e-12 * std::abs(vTarget))
            {
                converged = true;
                break;
            }
            const scalar dT = 1e-6 * Tt;
            scalar vsP = 0.0;
            for (std::size_t k = 0; k < species.size(); ++k)
                if (Y[k] != 0.0) vsP += Y[k] * speciesVolume(species[k], Tt + dT, p);
            const scalar df = (vsP - vs) / dT;
            if (!(df != 0.0) || !std::isfinite(df))
                cfFatal("compressible: mixture seed (rho, p) -> T inversion met a"
                        " singular derivative");
            Tt -= f / df;
            if (!(Tt > 0.0) || !std::isfinite(Tt))
                cfFatal("compressible: mixture seed (rho, p) -> T inversion left"
                        " the hot half-line");
        }
        if (!converged)
            cfFatal("compressible: mixture seed (rho, p) -> T inversion did not"
                    " converge");
        scalar es = 0.0;
        for (std::size_t k = 0; k < species.size(); ++k)
            if (Y[k] != 0.0) es += Y[k] * speciesEnergy(species[k], Tt, p);
        T = Tt;
        eMass = es;
    }

    // One-step irreversible rate [kg fuel / (m^3 s)] at a cell state.
    scalar rate(scalar rho, scalar Yf, scalar Yo, scalar T) const
    {
        if (!reacting) return 0.0;
        if (!(Yf > 0.0) || !(Yo > 0.0) || !(T > 0.0) || !std::isfinite(T)) return 0.0;
        const scalar arg = -activationEnergy / (prdetail::kRgas * T);
        if (arg < -700.0) return 0.0;
        return preExponential * rho * rho * Yf * Yo * std::exp(arg);
    }

private:
    static std::string fmt(scalar v)
    {
        return std::to_string(v);
    }

    void checkFractions(const std::vector<scalar>& Y) const
    {
        if (Y.size() != species.size())
            cfFatal("compressible: mixture closure got the wrong number of species"
                    " mass fractions");
        scalar sum = 0.0;
        for (const scalar yk : Y)
        {
            if (!std::isfinite(yk) || yk < -1e-9)
                cfFatal("compressible: mixture closure got a non-finite or negative"
                        " species mass fraction");
            sum += yk;
        }
        if (!(std::abs(sum - 1.0) <= 1e-9))
            cfFatal("compressible: mixture species mass fractions sum to "
                    + fmt(sum) + " instead of 1");
    }

    // Molar volume of a pure Peng-Robinson species at (T, p): the gas root of
    // p = R T/(v - b) - a(T)/(v^2 + 2 b v - b^2), bracketed between the
    // covolume and a multiple of the ideal estimate and refined by bisection
    // to machine precision. A root on the unstable / compressed branch
    // (dp/dv >= 0) is refused: the mixture arm prices stable gas states only.
    scalar prMolarVolume(const Species& sp, scalar T, scalar p) const
    {
        if (!(T > 0.0) || !std::isfinite(T))
            cfFatal("compressible: pengRobinson phase got a non-positive"
                    " temperature");
        if (!(p > 0.0) || !std::isfinite(p))
            cfFatal("compressible: pengRobinson phase got a non-positive"
                    " pressure");
        const prdetail::PrCore c = prdetail::prCore(sp.pr.Tc, sp.pr.Pc, sp.pr.omega);
        scalar a = 0.0, da = 0.0, d2a = 0.0;
        prdetail::prAlpha(c, sp.pr.Tc, T, sp.pr.alphaModel, a, da, d2a);
        auto pAt = [&](scalar v)
        {
            return prdetail::kRgas * T / (v - c.b)
                 - a / (v * v + 2.0 * c.b * v - c.b * c.b);
        };
        const scalar vIdeal = prdetail::kRgas * T / p;
        const scalar vLo = c.b * (1.0 + 1e-12);
        scalar vHi = vIdeal + 4.0 * c.b;
        if (!(vHi > vLo)) vHi = 4.0 * c.b;
        for (int grow = 0; grow < 60 && pAt(vHi) > p; ++grow) vHi *= 2.0;
        if (!(pAt(vLo) > p && pAt(vHi) <= p))
            cfFatal("compressible: pengRobinson phase has no gas root at"
                    " (T = " + fmt(T) + ", p = " + fmt(p) + ")");
        scalar lo = vLo, hi = vHi;
        for (int it = 0; it < 80; ++it)
        {
            const scalar mid = 0.5 * (lo + hi);
            if (pAt(mid) > p) lo = mid;
            else hi = mid;
        }
        const scalar v = 0.5 * (lo + hi);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        const scalar dpdv = -prdetail::kRgas * T / ((v - c.b) * (v - c.b))
                          + a * (2.0 * v + 2.0 * c.b) / (den * den);
        if (!(dpdv < 0.0) || !std::isfinite(dpdv))
            cfFatal("compressible: pengRobinson phase root at (T = " + fmt(T)
                    + ", p = " + fmt(p) + ") is not a stable gas state"
                    " (dp/dv >= 0) -- refuse, do not clamp");
        return v;
    }

    scalar speciesVolume(const Species& sp, scalar T, scalar p) const
    {
        if (!sp.real) return sp.gasConstant * T / p;
        return prMolarVolume(sp, T, p) / sp.molarMass;
    }

    scalar speciesEnergy(const Species& sp, scalar T, scalar p) const
    {
        if (!sp.real) return sp.gasConstant * T / (sp.gamma - 1.0);
        const prdetail::PrCore c = prdetail::prCore(sp.pr.Tc, sp.pr.Pc, sp.pr.omega);
        scalar a = 0.0, da = 0.0, d2a = 0.0;
        prdetail::prAlpha(c, sp.pr.Tc, T, sp.pr.alphaModel, a, da, d2a);
        const scalar v = prMolarVolume(sp, T, p);
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
        const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
        const scalar eM = sp.pr.cpA * T + 0.5 * sp.pr.cpB * T * T
                        - prdetail::kRgas * T + uDep;
        return eM / sp.molarMass;
    }

    // (v, e) -> (T, p) equilibrium residual evaluation; Tt/pt are in/out.
    void solveTP(scalar vTarget, scalar eTarget, const std::vector<scalar>& Y,
                 scalar& T, scalar& p) const
    {
        scalar RG = 0.0, cvG = 0.0;
        for (std::size_t k = 0; k < species.size(); ++k)
        {
            RG += Y[k] * species[k].gasConstant;
            cvG += Y[k] * species[k].cvGuess();
        }
        if (!(T > 0.0) || !(p > 0.0) || !std::isfinite(T) || !std::isfinite(p))
        {
            T = eTarget / cvG;
            p = T / (vTarget * RG);
            if (!(T > 0.0)) T = 300.0;
            if (!(p > 0.0)) p = 1e5;
        }
        auto residual = [&](scalar Tt, scalar pt, scalar& fv, scalar& fe)
        {
            scalar vs = 0.0, es = 0.0;
            for (std::size_t k = 0; k < species.size(); ++k)
            {
                if (Y[k] == 0.0) continue;
                const Species& sp = species[k];
                if (!sp.real)
                {
                    vs += Y[k] * sp.gasConstant * Tt / pt;
                    es += Y[k] * sp.gasConstant * Tt / (sp.gamma - 1.0);
                    continue;
                }
                const prdetail::PrCore c = prdetail::prCore(sp.pr.Tc, sp.pr.Pc, sp.pr.omega);
                scalar a = 0.0, da = 0.0, d2a = 0.0;
                prdetail::prAlpha(c, sp.pr.Tc, Tt, sp.pr.alphaModel, a, da, d2a);
                const scalar v = prMolarVolume(sp, Tt, pt);
                vs += Y[k] * v / sp.molarMass;
                const scalar sq2 = std::sqrt(2.0);
                const scalar L = std::log((v + (1.0 + sq2) * c.b)
                                          / (v + (1.0 - sq2) * c.b));
                const scalar uDep = (Tt * da - a) * L / (2.0 * sq2 * c.b);
                es += Y[k] * (sp.pr.cpA * Tt + 0.5 * sp.pr.cpB * Tt * Tt
                              - prdetail::kRgas * Tt + uDep) / sp.molarMass;
            }
            fv = vs - vTarget;
            fe = es - eTarget;
        };
        const scalar tolV = 1e-12 * std::abs(vTarget);
        const scalar tolE = 1e-12 * std::max(std::abs(eTarget), scalar{1.0});
        for (int it = 0; it < 80; ++it)
        {
            scalar fv = 0.0, fe = 0.0;
            residual(T, p, fv, fe);
            if (std::abs(fv) <= tolV && std::abs(fe) <= tolE) return;
            const scalar dT = 1e-7 * T;
            const scalar dp = 1e-7 * p;
            scalar fvTp, feTp, fvTm, feTm, fvPp, fePp, fvPm, fePm;
            residual(T + dT, p, fvTp, feTp);
            residual(T - dT, p, fvTm, feTm);
            residual(T, p + dp, fvPp, fePp);
            residual(T, p - dp, fvPm, fePm);
            const scalar j11 = (fvTp - fvTm) / (2.0 * dT);
            const scalar j12 = (fvPp - fvPm) / (2.0 * dp);
            const scalar j21 = (feTp - feTm) / (2.0 * dT);
            const scalar j22 = (fePp - fePm) / (2.0 * dp);
            const scalar det = j11 * j22 - j12 * j21;
            if (!(det != 0.0) || !std::isfinite(det))
                cfFatal("compressible: mixture HEM (T, p) equilibrium solve hit a"
                        " singular Jacobian");
            const scalar dTs = (-fv * j22 + fe * j12) / det;
            const scalar dps = (-j11 * fe + j21 * fv) / det;
            if (!std::isfinite(dTs) || !std::isfinite(dps))
                cfFatal("compressible: mixture HEM (T, p) equilibrium solve took a"
                        " non-finite step");
            scalar alpha = 1.0;
            while (alpha > 1e-10
                   && (!(T + alpha * dTs > 0.0) || !(p + alpha * dps > 0.0)))
                alpha *= 0.5;
            if (!(alpha > 1e-10))
                cfFatal("compressible: mixture HEM (T, p) Newton left the hot"
                        " half-line");
            T += alpha * dTs;
            p += alpha * dps;
        }
        cfFatal("compressible: mixture HEM (T, p) equilibrium solve did not"
                " converge -- refuse, do not clamp the cell state");
    }

    // Sound speed of the HEM mixture from central differences of the closure
    // along the isentrope: c^2 = v^2 [p (dp/de)_v - (dp/dv)_e].
    scalar soundSpeed(scalar v, scalar e, const std::vector<scalar>& Y,
                      scalar T, scalar p) const
    {
        auto pAt = [&](scalar vt, scalar et)
        {
            scalar Tt = T, pt = p;
            solveTP(vt, et, Y, Tt, pt);
            return pt;
        };
        const scalar dv = 1e-4 * v;
        const scalar dpdv = (pAt(v + dv, e) - pAt(v - dv, e)) / (2.0 * dv);
        const scalar de = 1e-4 * std::max(std::abs(e), scalar{1.0});
        const scalar dpde = (pAt(v, e + de) - pAt(v, e - de)) / (2.0 * de);
        const scalar c2 = v * v * (p * dpde - dpdv);
        if (!(c2 > 0.0) || !std::isfinite(c2))
            cfFatal("compressible: mixture HEM sound speed squared came out"
                    " non-positive -- the state left the stable gas manifold");
        return std::sqrt(c2);
    }
};

inline CompositionMixture CompositionMixture::fromCase(const Dictionary& caseDict)
{
    CompositionMixture m;
    const Dictionary& md = caseDict.getDict("mixture");
    for (const std::string& k : md.keys())
        if (k != "species" && k != "reaction")
            cfFatal("compressible: unknown key '" + k + "' in mixture{}"
                    " (allowed: species, reaction)");
    if (!md.has("species"))
        cfFatal("compressible: mixture{} must declare a species{} block");
    const Dictionary& sd = md.getDict("species");
    if (sd.size() == 0)
        cfFatal("compressible: mixture species{} must declare at least one"
                " species");
    for (const std::string& name : sd.keys())
    {
        if (sd.find(name).kind != Dictionary::Kind::block)
            cfFatal("compressible: mixture species '" + name + "' must be a"
                    " block ({ type idealGas; ... } or { type pengRobinson; ... })");
        const Dictionary& sp = sd.getDict(name);
        if (!sp.has("type"))
            cfFatal("compressible: mixture species '" + name + "' must declare"
                    " 'type' (idealGas | pengRobinson)");
        const std::string type = sp.getWord("type");
        Species s;
        s.name = name;
        if (type == "idealGas")
        {
            for (const std::string& k : sp.keys())
                if (k != "type" && k != "gamma" && k != "molarMass")
                    cfFatal("compressible: mixture species '" + name
                            + "': unknown key '" + k + "' (allowed: type,"
                            " gamma, molarMass)");
            if (!sp.has("gamma"))
                cfFatal("compressible: mixture species '" + name + "' must"
                        " declare 'gamma'");
            if (!sp.has("molarMass"))
                cfFatal("compressible: mixture species '" + name + "' must"
                        " declare 'molarMass' (kg/mol)");
            s.gamma = sp.getScalar("gamma");
            s.molarMass = sp.getScalar("molarMass");
            if (!(s.gamma > 1.0) || !std::isfinite(s.gamma))
                cfFatal("compressible: mixture species '" + name + "' gamma must"
                        " be finite and > 1");
            if (!(s.molarMass > 0.0) || !std::isfinite(s.molarMass))
                cfFatal("compressible: mixture species '" + name
                        + "' molarMass must be finite and positive");
            s.real = false;
            s.gasConstant = prdetail::kRgas / s.molarMass;
        }
        else if (type == "pengRobinson")
        {
            s.real = true;
            s.pr = PengRobinsonEos::fromCase(sp);
            s.molarMass = s.pr.molarMass;
            s.gasConstant = prdetail::kRgas / s.molarMass;
            if (!(s.cvGuess() > 0.0) || !std::isfinite(s.cvGuess()))
                cfFatal("compressible: mixture species '" + name + "' cpA/M must"
                        " exceed its gas constant Ru/M");
        }
        else
        {
            cfFatal("compressible: mixture species '" + name + "' type '" + type
                    + "' is not implemented (idealGas | pengRobinson) -- the"
                    " case would run on an EOS it never declared");
        }
        m.species.push_back(s);
    }
    if (md.has("reaction"))
    {
        const Dictionary& rd = md.getDict("reaction");
        for (const std::string& k : rd.keys())
            if (k != "fuel" && k != "oxidiser" && k != "product"
                && k != "A" && k != "Ea" && k != "s" && k != "q")
                cfFatal("compressible: unknown key '" + k + "' in reaction{}"
                        " (allowed: fuel, oxidiser, product, A, Ea, s, q)");
        for (const char* k : {"fuel", "oxidiser", "product", "A", "Ea", "s", "q"})
            if (!rd.has(k))
                cfFatal(std::string("compressible: reaction{} must declare '")
                        + k + "' -- every rate datum is declared, never defaulted");
        auto indexOf = [&](const char* key) -> std::size_t
        {
            const std::string nm = rd.getWord(key);
            for (std::size_t k = 0; k < m.species.size(); ++k)
                if (m.species[k].name == nm) return k;
            cfFatal(std::string("compressible: reaction{} ") + key + " '" + nm
                    + "' is not a declared mixture species");
            return 0;
        };
        m.fuelIndex = indexOf("fuel");
        m.oxidiserIndex = indexOf("oxidiser");
        m.productIndex = indexOf("product");
        if (m.fuelIndex == m.oxidiserIndex || m.fuelIndex == m.productIndex
            || m.oxidiserIndex == m.productIndex)
            cfFatal("compressible: reaction{} fuel, oxidiser and product must be"
                    " three distinct species");
        m.preExponential = rd.getScalar("A");
        m.activationEnergy = rd.getScalar("Ea");
        m.stoichiometry = rd.getScalar("s");
        m.heatRelease = rd.getScalar("q");
        if (!(m.preExponential > 0.0) || !std::isfinite(m.preExponential))
            cfFatal("compressible: reaction A must be finite and positive"
                    " (m^3/(kg s))");
        if (!(m.activationEnergy >= 0.0) || !std::isfinite(m.activationEnergy))
            cfFatal("compressible: reaction Ea must be finite and non-negative"
                    " (J/mol)");
        if (!(m.stoichiometry > 0.0) || !std::isfinite(m.stoichiometry))
            cfFatal("compressible: reaction s must be finite and positive"
                    " (kg oxidiser per kg fuel)");
        if (!(m.heatRelease > 0.0) || !std::isfinite(m.heatRelease))
            cfFatal("compressible: reaction q must be finite and positive"
                    " (J per kg fuel)");
        m.reacting = true;
    }
    return m;
}

} // namespace cf::compressible
