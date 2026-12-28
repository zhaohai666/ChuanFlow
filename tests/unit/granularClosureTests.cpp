// Unit tests for 5.665 (P1), the N-phase granular kernel's analytic closures.
// Each published closed form (Gidaspow / Syamlal-O'Brien drag, the KTGF radial
// distribution, solids pressure, solids viscosity, collisional dissipation and
// the algebraic-equilibrium granular temperature) is re-derived INDEPENDENTLY
// here from its defining formula and graded against the kernel to round-off.
#include <cmath>
#include <functional>
#include <iostream>

#include "cf/common/Error.h"
#include "cf/multiphase/Granular.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                    \
    do {                                                                    \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; } \
        else          { std::cout << "ok:   " << (msg) << "\n"; }            \
    } while (0)

namespace
{
constexpr double PI = 3.14159265358979323846;

bool close(double got, double want, double tol, const char* msg)
{
    const double scale = std::max(std::abs(want), 1e-30);
    const bool ok = std::abs(got - want) <= tol * scale;
    CHECK(ok, msg);
    if (!ok)
        std::cout << "      got=" << got << " want=" << want << "\n";
    return ok;
}

bool threw(const std::function<void()>& fn)
{
    try { fn(); } catch (const Error&) { return true; }
    return false;
}

// independent Schiller-Naumann sphere Cd
double cdRef(double re)
{
    return re <= 1000.0 ? (24.0 / re) * (1.0 + 0.15 * std::pow(re, 0.687)) : 0.44;
}
} // namespace

int main()
{
    // ---- Gidaspow drag, dilute (Wen-Yu) and dense (Ergun) branches ----------
    {
        const double aF = 0.9, aS = 0.1, rhoF = 1.2, muF = 1.8e-5, d = 2e-4,
                     slip = 0.3;
        const double re = rhoF * aF * slip * d / muF;
        const double want = 0.75 * cdRef(re) * rhoF * aS * slip / d
                            * std::pow(aF, -2.65);
        close(granular::gidaspowDrag(aF, aS, rhoF, muF, d, slip), want, 1e-12,
              "gidaspow dilute branch = Wen-Yu (3/4)Cd rho_f a_s |s|/d a_f^-2.65");
    }
    {
        const double aF = 0.5, aS = 0.5, rhoF = 1000, muF = 1e-3, d = 5e-4,
                     slip = 0.05;
        const double want = 150.0 * aS * aS * muF / (aF * d * d)
                            + 1.75 * aS * rhoF * slip / d;
        close(granular::gidaspowDrag(aF, aS, rhoF, muF, d, slip), want, 1e-12,
              "gidaspow dense branch = Ergun 150 a_s^2 mu/(a_f d^2)+1.75 a_s rho|s|/d");
    }
    CHECK(granular::gidaspowDrag(0.9, 0.0, 1.2, 1.8e-5, 2e-4, 0.3) == 0.0,
          "gidaspow zero solids fraction -> zero drag");
    CHECK(granular::gidaspowDrag(0.9, 0.1, 1.2, 1.8e-5, 2e-4, 0.0) == 0.0,
          "gidaspow zero slip -> zero drag");

    // ---- Syamlal-O'Brien drag ----------------------------------------------
    {
        const double aF = 0.7, aS = 0.3, rhoF = 1000, muF = 1e-3, d = 3e-4,
                     slip = 0.1;
        const double re = rhoF * slip * d / muF;
        const double A = std::pow(aF, 4.14);
        const double B = aF <= 0.85 ? 0.8 * std::pow(aF, 1.28)
                                    : std::pow(aF, 2.65);
        const double t = 0.06 * re;
        const double vr = 0.5 * (A - t + std::sqrt(t * t + 0.12 * re * (2 * B - A) + A * A));
        const double cd = std::pow(0.63 + 4.8 / std::sqrt(re / vr), 2);
        const double want = 0.75 * aS * rhoF * slip * cd / (d * vr * vr);
        close(granular::syamlalDrag(aF, aS, rhoF, muF, d, slip), want, 1e-12,
              "syamlal drag = (3/4) a_s rho_f |s| Cd/(d Vr^2), Vr terminal ratio");
    }
    {
        // the alpha_f > 0.85 branch selects B = alpha_f^2.65
        const double aF = 0.95, aS = 0.05, rhoF = 1.2, muF = 1.8e-5, d = 1e-4,
                     slip = 0.5;
        const double re = rhoF * slip * d / muF;
        const double A = std::pow(aF, 4.14);
        const double B = std::pow(aF, 2.65);
        const double t = 0.06 * re;
        const double vr = 0.5 * (A - t + std::sqrt(t * t + 0.12 * re * (2 * B - A) + A * A));
        const double cd = std::pow(0.63 + 4.8 / std::sqrt(re / vr), 2);
        const double want = 0.75 * aS * rhoF * slip * cd / (d * vr * vr);
        close(granular::syamlalDrag(aF, aS, rhoF, muF, d, slip), want, 1e-12,
              "syamlal dilute branch B = alpha_f^2.65");
    }

    // ---- KTGF radial distribution (Carnahan-Starling / Lun) ----------------
    for (double aS : {0.05, 0.2, 0.4, 0.6})
    {
        const double want = (2.0 - aS) / (2.0 * std::pow(1.0 - aS, 3));
        close(granular::radialDistribution(aS), want, 1e-13,
              "g0 = (2-a_s)/(2(1-a_s)^3)");
    }
    close(granular::radialDistribution(0.0), 1.0, 1e-14,
          "g0 -> 1 in the dilute limit");

    // ---- solids pressure (Lun et al. 1984) ---------------------------------
    {
        const double aS = 0.3, rhoS = 2650, theta = 0.01, e = 0.9;
        const double g0 = granular::radialDistribution(aS);
        const double want = aS * rhoS * theta * (1.0 + 2.0 * (1.0 + e) * aS * g0);
        close(granular::solidsPressure(aS, rhoS, theta, e, g0), want, 1e-13,
              "p_s = a_s rho_s Theta (1 + 2(1+e) a_s g0)");
    }

    // ---- solids shear viscosity (Syamlal-O'Brien kinetic + collisional) ----
    {
        const double aS = 0.35, rhoS = 2650, d = 2e-4, theta = 0.02, e = 0.9;
        const double g0 = granular::radialDistribution(aS);
        const double opE = 1.0 + e;
        const double bracket = 1.0 + 0.8 * opE * aS * g0;
        const double muKin = (10.0 * rhoS * d * std::sqrt(PI * theta))
                             / (96.0 * opE * g0) * bracket * bracket;
        const double muCol = 0.8 * aS * aS * rhoS * d * g0 * opE
                             * std::sqrt(theta / PI);
        close(granular::solidsViscosity(aS, rhoS, d, theta, e, g0),
              muKin + muCol, 1e-12,
              "mu_s = Syamlal kinetic + collisional");
    }

    // ---- collisional dissipation (Lun et al.) ------------------------------
    {
        const double aS = 0.3, rhoS = 2650, d = 2e-4, theta = 0.01, e = 0.9;
        const double g0 = granular::radialDistribution(aS);
        const double want = 12.0 * (1.0 - e * e) * g0 / (d * std::sqrt(PI))
                            * rhoS * aS * aS * std::pow(theta, 1.5);
        close(granular::granularDissipation(aS, rhoS, d, theta, e, g0), want,
              1e-12, "gamma = 12(1-e^2)g0/(d sqrt(pi)) rho_s a_s^2 Theta^1.5");
    }

    // ---- algebraic-equilibrium granular temperature ------------------------
    {
        const double aS = 0.3, rhoS = 2650, d = 2e-4, e = 0.9, S2 = 4.0,
                     thetaMin = 1e-8;
        const double g0 = granular::radialDistribution(aS);
        const double theta = granular::granularTemperature(
            aS, rhoS, d, e, g0, S2, thetaMin);
        // the balance mu_s(Theta) S2 = gamma(Theta) must hold at the root
        const double mu = granular::solidsViscosity(aS, rhoS, d, theta, e, g0);
        const double gam = granular::granularDissipation(aS, rhoS, d, theta, e, g0);
        close(mu * S2, gam, 1e-10,
              "algebraic Theta balances shear production mu_s S2 = dissipation gamma");
        // closed form Theta = A S2 / B with A = mu/sqrt(Theta), B = gamma/Theta^1.5
        const double opE = 1.0 + e;
        const double bracket = 1.0 + 0.8 * opE * aS * g0;
        const double A = (10.0 * rhoS * d * std::sqrt(PI)) / (96.0 * opE * g0)
                             * bracket * bracket
                         + 0.8 * aS * aS * rhoS * d * g0 * opE / std::sqrt(PI);
        const double B = 12.0 * (1.0 - e * e) * g0 / (d * std::sqrt(PI))
                         * rhoS * aS * aS;
        close(theta, A * S2 / B, 1e-12, "Theta = A S2 / B closed form");
    }
    CHECK(granular::granularTemperature(0.3, 2650, 2e-4, 0.9,
                                        granular::radialDistribution(0.3),
                                        0.0, 1e-8) == 1e-8,
          "zero strain rate -> granular temperature floor");
    CHECK(granular::granularTemperature(0.3, 2650, 2e-4, 1.0,
                                        granular::radialDistribution(0.3),
                                        4.0, 1e-8) == 1e-8,
          "elastic e=1 (no dissipation) -> floor, no divergence");

    // ---- refusals ----------------------------------------------------------
    CHECK(threw([] { granular::sphereCd(0.0); }), "sphereCd refuses Re<=0");
    CHECK(threw([] { granular::radialDistribution(1.0); }),
          "radialDistribution refuses a_s>=1");
    CHECK(threw([] { granular::gidaspowDrag(0.0, 0.5, 1000, 1e-3, 1e-4, 0.1); }),
          "gidaspow refuses zero carrier fraction");

    if (failures)
    {
        std::cout << "granularClosure FAILED: " << failures << " checks\n";
        return 1;
    }
    std::cout << "granularClosure OK: Gidaspow/Syamlal drag + KTGF closures"
                 " re-derived to round-off\n";
    return 0;
}