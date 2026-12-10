// Unit tests for 5.447 (increment 5): the Peng-Robinson EOS closure and the
// gamma-free HLLC star region.
//
// The witness is an INDEPENDENT re-derivation of the PR closure: the test
// carries its own arithmetic for p(T,rho), e(T,rho) and the isentrope, built
// from the published 1976 constants, and grades the library against it. The
// sound speed is the hardest of the three (it chains the alpha second
// derivative, the covolume correction and cp-cv), so it is graded a second
// way too: against a finite-difference compression along an isentrope that is
// integrated by the test's own RK4, a path that shares no formula with the
// library's cp/cv identity.
//
// The ideal-gas twin is the standing gate: hllcAcoustic on ideal-gas states
// must reproduce hllc to round-off (the star region was de-gamma'd, not
// re-derived), and a PR gas at a thousandth of the density must agree with
// the closed ideal forms.
#include <cmath>
#include <functional>
#include <iostream>

#include "cf/common/Error.h"
#include "cf/fvm/CompressibleFlow.h"

// 5.447 gate F: the PR closure lives on the application side of the kernel
// boundary, so the unit test reaches it the same way the app does.
#include "RealGasEos.h"

using namespace cf;
using namespace cf::compressible;

static int failures = 0;

#define CHECK(cond, msg)                                                      \
    do {                                                                      \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }  \
        else          { std::cout << "ok:   " << (msg) << "\n"; }             \
    } while (0)

namespace
{

bool threwError(const std::function<void()>& fn)
{
    try { fn(); }
    catch (const Error&) { return true; }
    return false;
}

// ------------------------------------------------------------------
// The independent PR reference (published equations, test's own arithmetic).
struct PrRef
{
    scalar Tc = 0, Pc = 0, omega = 0, M = 0, cpA = 0, cpB = 0;
    static constexpr scalar R = 8.314462618;

    scalar kappa() const { return 0.37464 + 1.54226 * omega - 0.26992 * omega * omega; }
    scalar b() const { return 0.07780 * R * Tc / Pc; }
    scalar aT(scalar T) const
    {
        const scalar ac = 0.45724 * R * R * Tc * Tc / Pc;
        const scalar s = std::sqrt(T / Tc);
        const scalar f = 1.0 + kappa() * (1.0 - s);
        return ac * f * f;
    }
    scalar pT(scalar T, scalar rho) const
    {
        const scalar v = M / rho, bb = b();
        return R * T / (v - bb) - aT(T) / (v * v + 2.0 * bb * v - bb * bb);
    }
    scalar eMass(scalar T, scalar rho) const
    {
        const scalar v = M / rho, bb = b(), sq2 = std::sqrt(2.0);
        const scalar L = std::log((v + (1.0 + sq2) * bb) / (v + (1.0 - sq2) * bb));
        // da/dT by central difference of the test's own aT (independent path)
        const scalar h = 1e-4;
        const scalar da = (aT(T + h) - aT(T - h)) / (2.0 * h);
        const scalar uDep = (T * da - aT(T)) * L / (2.0 * sq2 * bb);
        return (cpA * T + 0.5 * cpB * T * T - R * T + uDep) / M;
    }
    scalar tempFromP(scalar rho, scalar p) const
    {
        scalar T = p * M / (rho * R);
        for (int it = 0; it < 200; ++it)
        {
            const scalar h = 1e-4;
            const scalar f = pT(T, rho) - p;
            const scalar df = (pT(T + h, rho) - pT(T - h, rho)) / (2.0 * h);
            T -= f / df;
            if (std::abs(f) < 1e-12 * std::max(std::abs(p), scalar{1.0})) return T;
        }
        return T;
    }
    // c^2 by RK4 along the isentrope, then a central difference of p(rho):
    // dT/drho|s = T (dp/dT)_v v^2 / (cv_molar M), all from the test's own
    // finite differences.
    scalar c2fd(scalar rho, scalar p) const
    {
        const scalar T0 = tempFromP(rho, p);
        const scalar bb = b(), sq2 = std::sqrt(2.0);
        const scalar hT = 1e-4, hR = 1e-6 * rho;
        const auto dpdT = [&](scalar T, scalar r)
        { return (pT(T + hT, r) - pT(T - hT, r)) / (2.0 * hT); };
        const auto cvMolar = [&](scalar T, scalar r)
        {
            const scalar v = M / r;
            const scalar L = std::log((v + (1 + sq2) * bb) / (v + (1 - sq2) * bb));
            const scalar h = 1e-4;
            const scalar d2a = (aT(T + h) - 2.0 * aT(T) + aT(T - h)) / (h * h);
            return cpA + cpB * T - R + T * d2a * L / (2.0 * sq2 * bb);
        };
        const auto dTdr = [&](scalar T, scalar r)
        {
            const scalar v = M / r;
            return T * dpdT(T, r) * v * v / (cvMolar(T, r) * M);
        };
        const auto rk4 = [&](scalar T, scalar r0, scalar r1)
        {
            const scalar s = (r1 - r0) / 400.0;
            scalar r = r0;
            for (int i = 0; i < 400; ++i)
            {
                const scalar k1 = dTdr(T, r), k2 = dTdr(T + 0.5 * s * k1, r + 0.5 * s);
                const scalar k3 = dTdr(T + 0.5 * s * k2, r + 0.5 * s), k4 = dTdr(T + s * k3, r + s);
                T += s * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
                r += s;
            }
            return T;
        };
        const scalar Tp = rk4(T0, rho, rho + hR);
        const scalar Tm = rk4(T0, rho, rho - hR);
        return (pT(Tp, rho + hR) - pT(Tm, rho - hR)) / (2.0 * hR);
    }
};

} // namespace

int main()
{
    // CO2 data (declared case data, not a library table)
    const PrRef co2{304.13, 7.3773e6, 0.22394, 0.0440098, 22.26, 5.981e-2};
    PengRobinsonEos eos;
    eos.Tc = 304.13; eos.Pc = 7.3773e6; eos.omega = 0.22394;
    eos.molarMass = 0.0440098; eos.cpA = 22.26; eos.cpB = 5.981e-2;
    const scalar T0 = 300.0, rho0 = 17.6;
    const scalar p0 = co2.pT(T0, rho0);

    // ---- refusals: an EOS that could mean two things dies ----
    {
        CHECK(threwError([&] { PengRobinsonEos e = eos; e.Tc = 0; e.validate(); }),
              "a non-positive critical temperature is refused");
        CHECK(threwError([&] { PengRobinsonEos e = eos; e.omega = 2.0; e.validate(); }),
              "an acentric factor past the PR78 branch is refused");
        CHECK(threwError([&] { PengRobinsonEos e = eos; e.cpA = 0; e.validate(); }),
              "a non-positive ideal heat capacity is refused");
        Dictionary d = Dictionary::parseString(
            "eos { type pengRobinson; Tc 304.13; Pc 7.3773e6; omega 0.22394;"
            " M 0.0440098; cpA 22.26; kappaT 1; }");
        CHECK(threwError([&] { PengRobinsonEos::fromCase(d.getDict("eos")); }),
              "an unknown key in the pengRobinson block is refused");
        State sL{rho0, Vector{0, 0, 0}, rho0 * co2.eMass(T0, rho0)};
        State sR{1.76, Vector{0, 0, 0}, 0.0};
        CHECK(threwError([&] {
            hllcAcoustic(sL, p0, Vector::zero(), 250.0, sR, -1.0, Vector::zero(),
                         150.0, Vector{1, 0, 0}); }),
              "hllcAcoustic refuses a non-positive pressure instead of clamping");
        CHECK(threwError([&] {
            hllcAcoustic(sL, p0, Vector::zero(), 0.5 * std::sqrt(p0 / rho0),
                         sR, 1e5, Vector::zero(), 150.0, Vector{1, 0, 0}); }),
              "hllcAcoustic refuses Gamma <= 1 (a sub-isothermal sound speed)");
        CHECK(threwError([&] { eos.soundSpeed(-1.0, p0); }),
              "the PR arm refuses a non-positive density");
    }

    // ---- A1: round-trips against the independent re-derivation ----
    {
        const scalar T = eos.temperature(p0, rho0);
        CHECK(std::abs(T - T0) / T0 < 1e-10, "the (rho, p) -> T inversion returns the state");
        const scalar e = eos.internalEnergy(rho0, p0);
        CHECK(std::abs(e - co2.eMass(T0, rho0)) / std::abs(co2.eMass(T0, rho0)) < 1e-10,
              "the (rho, p) -> e closure matches the independent PR arithmetic");
        const Vector mom = Vector{rho0 * 3.0, 0, 0};
        const scalar rhoE = rho0 * (e + 0.5 * 9.0);
        const scalar p = eos.pressure(rho0, rhoE, mom);
        CHECK(std::abs(p - p0) / p0 < 1e-10,
              "the conserved-state -> p closure inverts the energy exactly");
        std::cout << "info: CO2 300K 17.6kg/m3 p " << p0 << " e " << e << "\n";
    }

    // ---- A2: sound speed vs. an RK4-integrated isentrope ----
    {
        const scalar c = eos.soundSpeed(rho0, p0);
        const scalar cRef = std::sqrt(co2.c2fd(rho0, p0));
        const scalar rel = std::abs(c - cRef) / cRef;
        CHECK(rel < 1e-6, "c^2 = (dp/drho)|s: the cp/cv identity matches an"
                          " independently integrated isentrope");
        std::cout << "info: sound speed " << c << " vs fd " << cRef
                  << " rel " << rel << "\n";
    }

    // ---- A3: the ideal limit (the low-pressure gated twin) ----
    {
        const scalar rhoL = 1.76e-2;                 // ~10 mbar CO2 at 300 K
        const scalar pL = co2.pT(300.0, rhoL);
        const scalar pIdeal = rhoL * PrRef::R * 300.0 / co2.M;
        CHECK(std::abs(pL - pIdeal) / pIdeal < 1e-4,
              "a thousandfold-deeper gas: the PR pressure meets the ideal form");
        const scalar c = eos.soundSpeed(rhoL, pL);
        const scalar cpM = co2.cpA + co2.cpB * 300.0;
        const scalar gam = cpM / (cpM - PrRef::R);
        const scalar cIdeal = std::sqrt(gam * PrRef::R * 300.0 / co2.M);
        CHECK(std::abs(c - cIdeal) / cIdeal < 1e-4,
              "and its sound speed meets sqrt(gamma R T / M)");
        std::cout << "info: ideal limit p rel " << std::abs(pL - pIdeal) / pIdeal
                  << " c rel " << std::abs(c - cIdeal) / cIdeal << "\n";
    }

    // ---- A4: the gamma-free HLLC is the ideal HLLC to round-off ----
    {
        const scalar gam = 1.4;
        const State sL{1.0, Vector{0.3, 0.1, 0.0}, 1.0 / (gam - 1.0) + 0.5 * (0.09 + 0.01)};
        const State sR{0.125, Vector{-0.2, 0.0, 0.4}, 0.1 / (gam - 1.0) + 0.5 * (0.04 + 0.16)};
        const scalar pL = 1.0, pR = 0.1;
        const scalar cL = std::sqrt(gam * pL / sL.rho), cR = std::sqrt(gam * pR / sR.rho);
        const Vector ns[4] = {Vector{1, 0, 0}, Vector{0, 1, 0},
                              Vector{0.6, 0.8, 0.0}, Vector{-1, 0, 0}};
        scalar worst = 0.0;
        for (const Vector& n : ns)
        {
            const Flux a = hllc(sL, pL, Vector{0.3, 0.1, 0.0}, cL,
                                sR, pR, Vector{-0.2, 0.0, 0.4}, cR, n, gam);
            const Flux b = hllcAcoustic(sL, pL, Vector{0.3, 0.1, 0.0}, cL,
                                        sR, pR, Vector{-0.2, 0.0, 0.4}, cR, n);
            worst = std::max(worst, std::abs(a.mass - b.mass) / std::max(std::abs(a.mass), 1e-12));
            worst = std::max(worst, std::abs(a.energy - b.energy) / std::max(std::abs(a.energy), 1e-12));
            for (int k = 0; k < 3; ++k)
                worst = std::max(worst, std::abs(a.mom[k] - b.mom[k])
                                        / std::max(std::abs(a.mom[k]), 1e-12));
        }
        CHECK(worst < 1e-11, "hllcAcoustic == hllc on ideal states (de-gamma'd,"
                             " not re-derived)");
        std::cout << "info: acoustic twin worst rel " << worst << "\n";
    }

    // ---- A5: monotonicity of the closures (a solver may rely on it) ----
    {
        bool monoT = true, monoE = true;
        scalar pPrev = 0, tPrev = 0, ePrev = 0;
        for (int i = 0; i < 20; ++i)
        {
            const scalar p = 1e5 * (1.0 + i);
            const scalar T = eos.temperature(p, rho0);
            const scalar e = eos.internalEnergy(rho0, p);
            if (i && !(T > tPrev)) monoT = false;
            if (i && !(e > ePrev)) monoE = false;
            tPrev = T; ePrev = e; pPrev = p;
        }
        (void)pPrev;
        CHECK(monoT, "T(rho, p) is strictly increasing along the gas branch");
        CHECK(monoE, "e(rho, p) is strictly increasing along the gas branch");
    }

    if (failures)
    {
        std::cout << failures << " test(s) FAILED\n";
        return 1;
    }
    std::cout << "all real-gas unit tests passed\n";
    return 0;
}
