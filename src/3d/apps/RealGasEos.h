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
/// Every datum is declared by the case -- critical point, acentric factor,
/// molar mass and the linear ideal-gas molar heat capacity cp_ig = cpA +
/// cpB*T (J/mol/K) -- the library ships no tabulated component table here
/// (the pvt Components.h table serves the flashers; this EOS takes the
/// numbers). The alpha branch is the PR76/PR78 kappa, taken from
/// pvt::prKappa so the real-gas arm can never price a different alpha than
/// the PVT side does.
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
// non-physical root loudly (v <= b, cv <= 0, c^2 <= 0).

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Vector.h"
#include "cf/fvm/CompressibleFlow.h"
#include "cf/pvt/Components.h"
#include "cf/pvt/PengRobinson.h"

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

// alpha(T) and its first two temperature derivatives on the PR76 Soave-type
// arm, alpha = [1 + kappa (1 - sqrt(T/Tc))]^2. d2alpha/dT2 is what the sound
// speed's cv departure needs; it is derived here in closed form, so the
// closure never finite-differences its own EOS.
inline void prAlpha(const PrCore& c, scalar Tc, scalar T,
                    scalar& a, scalar& da, scalar& d2a)
{
    const scalar s = std::sqrt(T / Tc);
    const scalar f = 1.0 + c.kappa * (1.0 - s);
    const scalar rootTTc = std::sqrt(T * Tc);
    a = c.aC * f * f;
    da = -c.aC * c.kappa * f / rootTTc;
    d2a = c.aC * (c.kappa * c.kappa / (2.0 * T * Tc)
                  + c.kappa * f / (2.0 * T * rootTTc));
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
                                 scalar v, scalar p)
{
    scalar T = p * v / kRgas;
    if (!(T > 0.0)) cfFatal("pengRobinson eos: the (rho, p) state is not hot"
                            " (the ideal estimate came back non-positive)");
    for (int it = 0; it < 80; ++it)
    {
        scalar a, da, d2a;
        prAlpha(c, Tc, T, a, da, d2a);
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
                               scalar v, scalar eMass)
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
        prAlpha(c, Tc, T, a, da, d2a);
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
            {"type", "Tc", "Pc", "omega", "M", "cpA", "cpB"};
        for (const std::string& k : d.keys())
            if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
                cfFatal("pengRobinson eos: unknown key '" + k + "'");
        e.Tc = d.getScalar("Tc");
        e.Pc = d.getScalar("Pc");
        e.omega = d.getScalar("omega");
        e.molarMass = d.getScalar("M");
        e.cpA = d.getScalar("cpA");
        e.cpB = d.getScalarOr("cpB", 0.0);
        e.validate();
        return e;
    }

    scalar pressure(scalar rho, scalar rhoE, const Vector& mom) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar eMass = rhoE / rho - 0.5 * dot(mom, mom) / (rho * rho);
        const scalar T = prdetail::prTempFromEnergy(Tc, cpA, cpB, molarMass, c,
                                                    v, eMass);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, a, da, d2a);
        const scalar den = v * v + 2.0 * c.b * v - c.b * c.b;
        return prdetail::kRgas * T / (v - c.b) - a / den;
    }

    scalar temperature(scalar p, scalar rho) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        return prdetail::prTempFromPressure(Tc, molarMass, c, v, p);
    }

    scalar internalEnergy(scalar rho, scalar p) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar T = prdetail::prTempFromPressure(Tc, molarMass, c, v, p);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, a, da, d2a);
        const scalar sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * c.b) / (v + (1.0 - sq2) * c.b));
        const scalar uDep = (T * da - a) * L / (2.0 * sq2 * c.b);
        return (cpA * T + 0.5 * cpB * T * T - prdetail::kRgas * T + uDep) / molarMass;
    }

    scalar soundSpeed(scalar rho, scalar p) const override
    {
        const prdetail::PrCore c = prdetail::prCore(Tc, Pc, omega);
        const scalar v = prdetail::prVolume(molarMass, c, rho);
        const scalar T = prdetail::prTempFromPressure(Tc, molarMass, c, v, p);
        scalar a, da, d2a;
        prdetail::prAlpha(c, Tc, T, a, da, d2a);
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

} // namespace cf::compressible
