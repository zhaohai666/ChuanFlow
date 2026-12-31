#include "cf/1d/Network.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

#include "cf/1d/BeggsBrill.h"
#include "cf/1d/GasLiftValve.h"
#include "cf/1d/MultiphasePumpMap.h"
#include "cf/1d/PlungerGasLift.h"
#include "cf/1d/RodPump.h"
#include "cf/1d/Separator.h"
#include "cf/1d/SolverGates.h"

#include "cf/pvt/Components.h"
#include "cf/pvt/ComponentData.h"
#include "cf/pvt/Flash.h"
#include "cf/pvt/HydrateEquilibrium.h"
#include "cf/pvt/PengRobinson.h"
#include "cf/pvt/PvtCase.h"
#include "cf/pvt/Srk.h"
#include "cf/pvt/SurfaceTension.h"
#include "cf/pvt/Viscosity.h"

#include "DenseSolve.h"
#include "SparseSolve.h"

namespace cf
{
namespace
{

constexpr double kGravity = 9.80665;
// 5.86 (D1 increment 2): Turpin's correlation takes the intake pressure in
// psia. 1 psi = 6894.757293168 Pa exactly (lbf/in^2), so psia = Pa / this.
// Ali et al. (Energies 2021) print the same law as 0.145*p_in(kPa), a rounded
// kPa->psi factor; we use the exact one and the checker re-derives it here.
constexpr double kPascalPerPsi = 6894.757293168;

bool pipeIsAnnulus(const NetworkPipe& p) { return p.annulusInner > 0; }

bool pipeIsRect(const NetworkPipe& p) { return p.ductHeight > 0; }

// 5.89 (D1 increment 3): the dome charge is what switches a gas-lift valve on.
bool pipeIsLiftValve(const NetworkPipe& p) { return p.liftDomePressure > 0; }

// 5.90 (D1 increment 4): the barrel bore is what switches a rod pump on.
bool pipeIsRodPump(const NetworkPipe& p) { return p.rodPlungerDiameter > 0; }

// 5.231 (H3): the separator{} block itself is the switch.
bool pipeIsSeparator(const NetworkPipe& p) { return p.separatorOn; }

/// The bore the hydraulics price. 0 override (every case that does not run
/// the flow-assurance fixed point) is the declared diameter, bit for bit; a
/// positive override is the wax- or sand-reduced circular bore. A circular
/// bore is a hard precondition of the override (the parser refuses wax{}/
/// sand{} on an annulus or duct), so only the circular branch reads it.
double pipeBore(const NetworkPipe& p)
{
    return p.boreOverride > 0.0 ? p.boreOverride : p.diameter;
}

double pipeArea(const NetworkPipe& p)
{
    if (pipeIsRect(p)) return p.diameter * p.ductHeight;
    if (pipeIsAnnulus(p))
        return 0.25 * M_PI * (p.diameter * p.diameter
                              - p.annulusInner * p.annulusInner);
    const double d = pipeBore(p);
    // 5.476 (OLGA-keys / ELASTIC): elasticAreaScale is 1.0 on every pipe
    // without an elastic wall, and x * 1.0 is x bit for bit; an elastic wall
    // carries A(p) / A0 driven by the steady outer fixed point.
    return 0.25 * M_PI * d * d * p.elasticAreaScale;
}


/// Hydraulic diameter 4A/P: for a concentric annulus exactly dOuter - dInner,
/// for a rectangle 2WH/(W+H), for a circle the diameter itself. The Reynolds
/// number, the relative roughness and the Darcy conversion L/Dh all read this
/// -- which is why a circular pipe never moves (Dh == diameter, bit for bit).
/// With a flow-assurance bore override the circle's Dh is the override (the
/// reduced bore stays fully wetted, so 4A/P = D_eff exactly).
double pipeHydraulicDiameter(const NetworkPipe& p)
{
    if (pipeIsRect(p))
        return 2.0 * p.diameter * p.ductHeight / (p.diameter + p.ductHeight);
    return pipeIsAnnulus(p) ? p.diameter - p.annulusInner : pipeBore(p);
}

/// The steady flow-assurance pig's series pressure drop (Pa, positive,
/// always opposing the flow) at an in-situ volumetric rate magnitude q.
/// Moving: the pig travels with the stream, so steady state costs only the
/// seal friction against the wall, dp = F / A_pipe. Stuck: the piston holds
/// and the whole flow bypasses it through the gap; the incompressible
/// orifice law dp = rho q^2 / (2 Cd^2 A_gap^2) prices it, with rho the
/// mixture density the march carries at the pig's upstream station (for a
/// constant-property fill, the fluid's own density). q = 0 gives dp = 0.
/// A pipe without a pig answers 0, so every existing row is bit-identical.
double pigDropPa(const NetworkPipe& pipe, double q, double rho)
{
    if (!pipe.pigOn) return 0.0;
    const double aq = std::abs(q);
    if (pipe.pigStuck)
    {
        if (!(pipe.pigGapArea > 0.0) || !(aq > 0.0)) return 0.0;
        const double c = pipe.pigCd * pipe.pigGapArea;
        return rho * aq * aq / (2.0 * c * c);
    }
    const double a = pipeArea(pipe);
    return a > 0.0 ? pipe.pigFrictionForce / a : 0.0;
}

/// 5.464 (D2): d(dp_pig)/dq. Stuck: orifice dp = rho q^2/(2 c^2) ⇒ slope
/// rho |q|/c^2. Moving: seal friction is a constant force over area ⇒ slope 0.
double pigDropSlope(const NetworkPipe& pipe, double q, double rho)
{
    if (!pipe.pigOn) return 0.0;
    const double aq = std::abs(q);
    if (pipe.pigStuck)
    {
        if (!(pipe.pigGapArea > 0.0) || !(aq > 0.0)) return 0.0;
        const double c = pipe.pigCd * pipe.pigGapArea;
        return rho * aq / (c * c);
    }
    return 0.0;
}

/// A number quoted in a fatal message, the way the user would write it: a
/// sentinel like the unresolved-grid spread prints as 1.79769e+308 rather than
/// the 309 digits std::to_string would spill.
std::string msgNum(double v)
{
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.6g", v);
    return std::string(buf);
}

/// Eccentric-annulus cross-section integral K_geom (5.87, C3 increment 2):
/// the area integral
///     K_geom = integral_A w dA
/// of the laminar Poisson solution grad^2 w = -1 with w = 0 on both bores, for
/// the gap between the outer circle (radius `ro`, centred on the pipe axis)
/// and the inner one (radius `ri`) whose axis is offset by `ecc` metres. It is
/// the whole eccentric correction to the flow law: the conductance is
/// K_geom/(mu L) and the laminar constant is 2 Dh^2 A / K_geom, with A and Dh
/// themselves eccentricity-independent (both bores stay fully wetted, so
/// neither the area pi(Ro^2 - Ri^2) nor the wetted perimeter pi(Do + Di)
/// moves -- only the profile does).
///
/// What makes the problem tractable is that BOTH circles are coordinate lines
/// of the bipolar map
///     x = a sinh tau /(cosh tau - cos sigma),
///     y = a sin  sigma/(cosh tau - cos sigma),
/// whose tau = const curves are circles of radius a/|sinh tau| centred at
/// a coth tau on the x axis. With the bipolar pole `x0` from the outer centre,
///     x0 = (e^2 + Ro^2 - Ri^2)/(2 e),   a^2 = x0^2 - Ro^2 = (x0 - e)^2 - Ri^2,
/// the two circles are tau_o with coth tau_o = -x0/a and tau_i with
/// coth tau_i = (e - x0)/a -- both negative, since each circle encloses the
/// opposite pole. Solving that pair through the two difference-of-squares
/// identities (x0 - a)(x0 + a) = Ro^2 and (x0 - e - a)(x0 - e + a) = Ri^2 keeps
/// every quantity O(radius):
///     tau_o = ln(Ro/(x0 + a)),   tau_i = ln(Ri/(x0 - e + a)),
/// which is what survives as e -> 0, where x0 ~ 1/e and coth tau -> -1.
///
/// In those coordinates (scale factor h = a/(cosh tau - cos sigma), and the
/// Laplacian is conformal so it picks up only h^2) the problem is
///     (d^2/dtau^2 + d^2/dsigma^2) w = -h^2
/// on the RECTANGLE [tau_i, tau_o] x [0, 2pi): Dirichlet at both tau ends,
/// periodic in sigma. Operator, boundary and right-hand side are all separable
/// in sigma, and the spectrum of h^2 is analytic: with T = |tau|, S = sinh T,
/// C = cosh T, the Poisson kernel integral and its tau-derivative give
///     h^2 = a^2 [ C/S^3 + sum_{m>=1} 2 e^{-mT}(C + m S)/S^3 cos m sigma ],
/// so each cosine mode m solves an independent ODE
///     W_m'' - m^2 W_m = -a^2 A_m,     W_m = 0 at both tau ends.
/// On the UNIFORM tau grid -- which is what bipolar coordinates buy, constant
/// spacing on both boundaries of the strip -- that is a tridiagonal system in
/// which only the diagonal depends on m, so one Thomas sweep per mode solves
/// the discrete system exactly (no iteration, no relaxation schedule, no
/// initial guess, and so no run-to-run path dependence). Parseval then closes
/// the sigma integral of w h^2:
///     K_geom = pi a^2 integral [ 2 A_0 W_0 + sum_{m>=1} A_m W_m ] dtau,
/// trapezoid in tau; the integrand vanishes at both ends, where w = 0, so the
/// end points contribute nothing and the rule stays second order.
///
/// Only tau carries discretisation error, and it is cleanly second order (the
/// measured convergence ratio is 4.00 at every eccentricity tried, e/gap 0.002
/// through 0.98), so two grids Richardson-extrapolate. The mode count follows
/// from the slowest-decaying harmonic across the strip, exp(-m |tau|min), and
/// the truncation is verified against that tail instead of assumed. The
/// disagreement of the two grids is the reported error estimate: the narrow gap
/// of a near-contact annulus is a boundary layer a fixed grid cannot resolve,
/// and the caller refuses loudly rather than pricing it with a number that is
/// quietly off.
///
/// Returns K_geom (m^4), or -1 when the geometry is unresolvable (eccentricity
/// at or past contact, the sigma tail not closed within the mode cap, or the
/// tau spread above the tolerance). `spread` carries the relative Richardson
/// disagreement of the two grids. As e -> 0 this reproduces the Fredrickson-
/// Bird closed form below to the extrapolation error (verified at 1e-5
/// relative), and addPipe does not run it there: e == 0 stays on the concentric
/// branch, bit for bit.
double eccentricAnnulusSectionIntegral
(
    double ro,
    double ri,
    double ecc,
    double& spread
)
{
    spread = std::numeric_limits<double>::max();
    const double x0 = (ecc*ecc + ro*ro - ri*ri)/(2.0*ecc);
    const double a2 = x0*x0 - ro*ro;
    if (!(a2 > 0.0))
    {
        return -1.0; // e >= Ro - Ri: the bores touch, the film pins the flow
    }
    const double a = std::sqrt(a2);
    const double tauOuter = std::log(ro/(x0 + a));
    const double tauInner = std::log(ri/(x0 - ecc + a));
    const double tlo = std::min(tauOuter, tauInner);
    const double thi = std::max(tauOuter, tauInner);
    const double tmin = std::min(std::abs(tlo), std::abs(thi));

    // Modes: the m-th harmonic of h^2 is down by exp(-m tmin) at the strip's
    // narrowest |tau|, so 45/tmin of them push the tail under machine zero. The
    // amplitude ratio A_m/A_0 = 2 exp(-m tmin)(1 + m tanh tmin) is then checked
    // AT the cut, so a geometry that needs more modes than the cap is refused
    // rather than silently truncated.
    const double tailNeedle = 45.0/tmin;
    if (!(tailNeedle < 20000.0))
    {
        return -1.0;
    }
    const int mmax = static_cast<int>(std::ceil(tailNeedle)) + 4;
    const double tail = 2.0*std::exp(-double(mmax)*tmin)
                      *(1.0 + double(mmax)*std::tanh(tmin));
    if (!(tail < 1e-14))
    {
        return -1.0;
    }

    auto sweep = [&](int nt) -> double
    {
        const double dtau = (thi - tlo)/double(nt);
        const int n = nt - 1; // interior rows; w = 0 at both ends
        std::vector<double> amp(n), cp(n), dp(n);
        double acc = 0.0;
        for (int m = 0; m <= mmax; ++m)
        {
            const double md = double(m)*dtau;
            const double diag = -(2.0 + md*md);
            for (int i = 0; i < n; ++i)
            {
                const double T = std::abs(tlo + double(i + 1)*dtau);
                const double S = std::sinh(T);
                const double C = std::cosh(T);
                amp[i] = (m == 0)? C/(S*S*S)
                    : 2.0*std::exp(-double(m)*T)*(C + double(m)*S)/(S*S*S);
                const double rhs = -a2*amp[i]*dtau*dtau;
                if (i == 0)
                {
                    cp[0] = 1.0/diag;
                    dp[0] = rhs/diag;
                }
                else
                {
                    const double beta = diag - cp[i - 1];
                    if (i + 1 < n)
                    {
                        cp[i] = 1.0/beta;
                    }
                    dp[i] = (rhs - dp[i - 1])/beta;
                }
            }
            // Parseval: the mean mode carries twice the weight of a cosine
            const double wt = (m == 0)? 2.0 : 1.0;
            double prev = dp[n - 1];
            acc += wt*amp[n - 1]*prev;
            for (int i = n - 2; i >= 0; --i)
            {
                const double w = dp[i] - cp[i]*prev;
                prev = w;
                acc += wt*amp[i]*w;
            }
        }
        return 3.14159265358979323846*a2*dtau*acc;
    };

    const double kc = sweep(400);
    const double kf = sweep(800);
    if (!(kf > 0.0))
    {
        return -1.0;
    }
    spread = std::abs(kf - kc)/kf;
    if (!(spread < 0.01))
    {
        return -1.0;
    }
    return kf + (kf - kc)/3.0;
}

/// Fredrickson-Bird (1958) Newtonian laminar anchor of a concentric annulus,
/// the exact biharmonic solution
///     Q = pi dp /(8 mu L) . [Ro^4 - Ri^4 - (Ro^2 - Ri^2)^2 / ln(Ro/Ri)],
/// which collapses onto Hagen-Poiseuille as kappa = Ri/Ro -> 0. Expressed as
/// a conductance so it drops into the same slot the circle's does.
///
/// 5.87 (C3 increment 2): an eccentric bore has no closed form, so when
/// addPipe resolved one it stores the SAME quantity -- the area integral
/// K_geom, which is pi g/8 concentrically -- and this returns K_geom/(mu L).
/// The two statements coincide at K_geom = pi g/8, which is what the eccentric
/// solve is asserted to approach as e -> 0. With ecc == 0 nothing here changes
/// by one bit.
double annulusLaminarConductance(const NetworkPipe& p,
                                 const FluidProperties& fluid)
{
    if (p.annulusEccK > 0.0)
    {
        return p.annulusEccK/(fluid.mu*p.length);
    }
    const double ro = 0.5 * p.diameter, ri = 0.5 * p.annulusInner;
    const double g = ro * ro * ro * ro - ri * ri * ri * ri
                   - (ro * ro - ri * ri) * (ro * ro - ri * ri)
                   / std::log(ro / ri);
    return M_PI * g / (8.0 * fluid.mu * p.length);
}

/// The laminar constant of the annulus, C(kappa) = f . Re_Dh, from the same
/// closed form: f = 2 Dh dp /(L rho v^2) and Re_Dh = rho v Dh / mu give
///     f Re = 16 Dh^2 (Ro^2 - Ri^2) / [Ro^4 - Ri^4 - (Ro^2-Ri^2)^2/ln(Ro/Ri)],
/// which is 64 at kappa = 0 -- so Churchill's laminar line is the kappa = 0
/// member of this family, and the all-regime blend below only has to swap
/// that member.
///
/// 5.87: eccentrically the bracket no longer exists, but the definition does.
/// Q = (dp/L) K_geom/mu with v = Q/A and Re_Dh = rho v Dh/mu gives, for ANY
/// bore shape, C = 2 Dh^2 A / K_geom -- which at K_geom = pi g/8 IS the closed
/// form above (16 Dh^2(Ro^2-Ri^2)/(pi g/8) reduces to it term for term). So the
/// eccentric branch reuses the geometry this law already trusts, the area
/// pi(Ro^2-Ri^2) and Dh = Do - Di, both of which an axis offset leaves alone
/// because both bores stay fully wetted; only K_geom moves.
double annulusLaminarConstant(const NetworkPipe& p)
{
    const double ro = 0.5 * p.diameter, ri = 0.5 * p.annulusInner;
    const double dh = p.diameter - p.annulusInner;
    if (p.annulusEccK > 0.0)
    {
        return 2.0 * dh * dh * M_PI * (ro * ro - ri * ri)/p.annulusEccK;
    }
    const double g = ro * ro * ro * ro - ri * ri * ri * ri
                   - (ro * ro - ri * ri) * (ro * ro - ri * ri)
                   / std::log(ro / ri);
    return 16.0 * dh * dh * (ro * ro - ri * ri) / g;
}

/// The power-law laminar constant of the annulus, C_pl(n, kappa) = f . Re_GP,
/// built so the blend's laminar asymptote IS the FB profile: demanding
/// f_lam . (L/Dh) . rho v^2 / 2 == 2 K L (Q/(2 pi I))^n with Q = v A and
/// Re_GP = rho v^(2-n) Dh^n / (K 8^(n-1)) gives
///     C_pl = 4 Dh^(n+1) A^n / ((2 pi I)^n . 8^(n-1)),
/// in which K cancels -- f . Re_GP is a geometry + law constant, as it must
/// be. At n = 1, I = G/8 collapses it onto annulusLaminarConstant exactly.
double annulusPowerLawLaminarConstant(const NetworkPipe& p)
{
    const double n = p.flowIndex;
    const double dh = p.diameter - p.annulusInner;
    const double a = pipeArea(p);
    const double twoPiI = 2.0 * M_PI * p.annulusDimQ;
    return 4.0 * std::pow(dh, n + 1.0) * std::pow(a, n)
         / (std::pow(twoPiI, n) * std::pow(8.0, n - 1.0));
}

/// Churchill (1977) with the laminar member swapped: identical parentheses,
/// but the (8/Re)^12 term carries C/8 instead of 8 so the Re -> 0 asymptote
/// is C/Re instead of 64/Re. C = 64 reproduces churchillFriction exactly
/// (64/8 == 8 in IEEE), which is what makes the circular branch bit-still.
double churchillAnnulusFriction(double reynolds, double relativeRoughness,
                                double laminarC)
{
    const double re = std::max(reynolds, 1e-12);
    const double a1 = std::pow(7.0 / re, 0.9) + 0.27 * relativeRoughness;
    if (a1 <= 0) cfFatal("churchillAnnulusFriction: invalid Re/roughness");
    const double a = std::pow(2.457 * std::log(1.0 / a1), 16.0);
    const double b = std::pow(37530.0 / re, 16.0);
    return 8.0 * std::pow(std::pow(laminarC / 8.0 / re, 12.0)
                              + std::pow(a + b, -1.5), 1.0 / 12.0);
}

/// The two profile integrals of the Fredrickson-Bird (1958) power-law
/// annulus, on the dimensionless variable s = r/Ro in (kappa, 1], with the
/// zero-shear radius lam = lambda/Ro. tau(r) = (dp/(2L))(r - lambda^2/r) is
/// the only stress field that balances the pressure force and vanishes at
/// one radius; matching the profile integrals from the two walls,
///     phi(lam) = int_kappa^lam (lam^2/s - s)^(1/n) ds
///              - int_lam^1 (s - lam^2/s)^(1/n) ds = 0,
/// has exactly one root (phi is increasing: the left side loses, the right
/// gains), and the dimensionless rate follows by swapping integration order,
///     I = 1/2 int_kappa^lam (lam^2/s - s)^(1/n) (lam^2 - s^2) ds
///       + 1/2 int_lam^1 (s - lam^2/s)^(1/n) (s^2 - lam^2) ds,
/// so Q = (dp/(2 K L))^(1/n) . 2 pi . I with I in m^(1+1/n) of the actual
/// bore. At n = 1 the pair reduces to the Newtonian annulus (I = G/8 with
/// the G above, the closed form annulusLaminarConductance uses).
void annulusFbIntegrals(const NetworkPipe& p, int strips, double& lambda,
                        double& dimQ)
{
    const double ro = 0.5 * p.diameter, ri = 0.5 * p.annulusInner;
    const double n = p.flowIndex;
    auto phi = [&](double lam)
    {
        double left = 0.0, right = 0.0;
        const double h1 = (lam - ri) / strips, h2 = (ro - lam) / strips;
        for (int i = 0; i <= strips; ++i)
        {
            const double s1 = ri + i * h1;
            const double w1 = (i == 0 || i == strips) ? 1.0
                            : (i % 2 ? 4.0 : 2.0);
            left += w1 * std::pow(std::max(0.0, lam * lam / s1 - s1), 1.0 / n);
        }
        for (int i = 0; i <= strips; ++i)
        {
            const double s2 = lam + i * h2;
            const double w2 = (i == 0 || i == strips) ? 1.0
                            : (i % 2 ? 4.0 : 2.0);
            right += w2 * std::pow(std::max(0.0, s2 - lam * lam / s2), 1.0 / n);
        }
        return left * h1 / 3.0 - right * h2 / 3.0;
    };
    double lo = ri * (1.0 + 1e-12), hi = ro * (1.0 - 1e-12);
    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (phi(mid) < 0.0) lo = mid;
        else hi = mid;
        if (std::abs(hi - lo) <= 2.0 * std::numeric_limits<double>::epsilon()
                                      * hi)
            break;
    }
    lambda = 0.5 * (lo + hi);

    auto dimLess = [&](double lam)
    {
        double inner = 0.0, outer = 0.0;
        const double h1 = (lam - ri) / strips, h2 = (ro - lam) / strips;
        for (int i = 0; i <= strips; ++i)
        {
            const double s1 = ri + i * h1;
            const double w1 = (i == 0 || i == strips) ? 1.0
                            : (i % 2 ? 4.0 : 2.0);
            inner += w1
                   * std::pow(std::max(0.0, lam * lam / s1 - s1), 1.0 / n)
                   * (lam * lam - s1 * s1);
        }
        for (int i = 0; i <= strips; ++i)
        {
            const double s2 = lam + i * h2;
            const double w2 = (i == 0 || i == strips) ? 1.0
                            : (i % 2 ? 4.0 : 2.0);
            outer += w2
                   * std::pow(std::max(0.0, s2 - lam * lam / s2), 1.0 / n)
                   * (s2 * s2 - lam * lam);
        }
        return 0.5 * (inner * h1 / 3.0 + outer * h2 / 3.0);
    };
    // I is dimensional: the profile carries (dp/(2 K L))^(1/n) times
    // m^(1+1/n), so the integral over the actual bore is returned as-is and
    // Q = (dp/(2 K L))^(1/n) . 2 pi . dimQ.
    dimQ = dimLess(lambda);
}

/// The rectangular-duct laminar correction bracket (5.80), from the exact
/// Fourier-series solution of grad^2 u = -G/mu on a W x H rectangle with
/// no-slip walls: a parabolic particular solution across the SHORT side plus
/// a cosh/sin homogeneous series that cancels it on the two long walls. With
/// aspect = short/long <= 1 the integrated rate carries
///     bracket = 1 - (192 aspect/pi^5) sum_{n odd} tanh(n pi/(2 aspect))/n^5,
/// so Q = (dp/L) . long . short^3 . bracket/(12 mu) -- the plane-Poiseuille
/// gap^3 law times the side-wall correction. bracket -> 1 as aspect -> 0
/// (parallel plates, f.Re = 96) and = 0.42174 for a square (f.Re = 56.91).
/// Summed once by addPipe (it depends only on the aspect), so the rate solve
/// never re-sums it. 1/n^5 decay: 4001 odd terms leave a tail below 1e-15
/// even at aspect = 1, where tanh saturates slowest.
double rectLaminarBracket(double aspect)
{
    double sum = 0.0;
    for (int n = 1; n <= 8001; n += 2)
    {
        const double nn = static_cast<double>(n);
        sum += std::tanh(nn * M_PI / (2.0 * aspect))
             / (nn * nn * nn * nn * nn);
    }
    return 1.0 - (192.0 * aspect / std::pow(M_PI, 5)) * sum;
}

/// Newtonian laminar conductance Q/dp of the rectangular duct: the plane
/// Poiseuille gap^3 law on the SHORT side times the long side and the bracket.
double rectLaminarConductance(const NetworkPipe& p,
                              const FluidProperties& fluid)
{
    const double longSide = std::max(p.diameter, p.ductHeight);
    const double shortSide = std::min(p.diameter, p.ductHeight);
    return longSide * shortSide * shortSide * shortSide * p.rectBracket
         / (12.0 * fluid.mu * p.length);
}

/// The laminar constant C(aspect) = f . Re_Dh of the rectangular duct, from
/// the same series: f = 2 Dh dp/(L rho v^2), Re_Dh = rho v Dh/mu and v = Q/A
/// give f Re = 24 Dh^2/(short^2 bracket) = 96/((1+aspect)^2 bracket). 96 at
/// aspect -> 0 (parallel plates), 56.91 at aspect = 1 (square) -- so
/// Churchill's laminar line is the aspect -> 0 member of this family and the
/// all-regime blend only has to swap that member, exactly as for the annulus.
double rectLaminarConstant(const NetworkPipe& p)
{
    const double aspect = std::min(p.diameter, p.ductHeight)
                        / std::max(p.diameter, p.ductHeight);
    const double onePlus = 1.0 + aspect;
    return 96.0 / (onePlus * onePlus * p.rectBracket);
}

/// Hagen-Poiseuille slope pi D^4 / (128 mu L): the maximum conductance of a
/// pipe (laminar limit), used as the fallback when the difference quotient
/// degenerates at dp ~ 0.
double laminarConductance(const NetworkPipe& p, const FluidProperties& fluid)
{
    if (pipeIsRect(p)) return rectLaminarConductance(p, fluid);
    if (pipeIsAnnulus(p)) return annulusLaminarConductance(p, fluid);
    const double d = pipeBore(p);
    return M_PI * std::pow(d, 4) / (128.0 * fluid.mu * p.length);
}

/// Piecewise-linear table lookup clamped at both ends (NaN/p <= 0 takes the
/// first entry, so early Newton iterates can never produce a bad property).
double pvtLookup(const std::vector<double>& grid,
                 const std::vector<double>& vals, double p)
{
    const std::size_t n = grid.size();
    if (n == 0) return 0.0;
    if (!(p > grid[0])) return vals[0];
    if (p >= grid[n - 1]) return vals[n - 1];
    std::size_t lo = 0, hi = n - 1;
    while (hi - lo > 1)
    {
        const std::size_t mid = (lo + hi) / 2;
        if (grid[mid] <= p) lo = mid;
        else hi = mid;
    }
    const double t = (p - grid[lo]) / (grid[hi] - grid[lo]);
    return vals[lo] + (vals[hi] - vals[lo]) * t;
}

struct RawFlow
{
    double velocity = 0; // m/s, signed from -> to
    double reynolds = 0;
    double friction = 0;
};

/// Pump head at rate q (m of fluid): H(q) = h0 - (h0 - h1)(q/q1)^2 clamped at
/// 0; constant h0 when q1 = 0. Even in q: the machine adds the same head
/// magnitude whichever way the flow runs (never sucks).
/// 5.81 (D1): N stages in series multiply the head at the same flow, and a
/// relative speed s rescales it by the Euler affinity laws (Q ~ s, H ~ s^2):
/// H_s(q) = s^2 H_1(q/s) = s^2 h0 - (h0-h1)(q/q1)^2 -- the quadratic term is
/// speed-invariant, only the shutoff head scales. Combined H = stages * H_s.
/// stages 1 / speed 1 is the law above bit for bit (x*1.0 == x in IEEE).
double pumpHeadOf(const NetworkPipe& p, double q)
{
    if (!(p.pumpHead > 0)) return 0.0;
    const double h0 = p.pumpShutoffHead > 0 ? p.pumpShutoffHead : p.pumpHead;
    const double stages = p.pumpStages;
    const double s2 = p.pumpSpeed * p.pumpSpeed;
    double h;
    if (!(p.pumpRate > 0)) h = stages * s2 * h0;
    else h = stages * (s2 * h0 - (h0 - p.pumpHead) * q * q / (p.pumpRate * p.pumpRate));
    // 5.86 (D1 increment 2): Turpin (1986) gas interference, read through the
    // shared pumpHeadOf so the degradation multiplies the whole curve above.
    // q_G/q_L = g/(1-g) is the free-gas/liquid ratio at intake; p_i is the
    // ABSOLUTE intake pressure in psia. H_tp = H_sp * exp(-a1 * (q_G/q_L)),
    // a1 = (346430/p_i^2)(q_G/q_L) - 410/p_i. The multiplier is skipped
    // entirely at g == 0, so the zero-declaration path is bit-identical to 5.81.
    if (p.pumpGasFraction > 0)
    {
        const double r = p.pumpGasFraction / (1.0 - p.pumpGasFraction);
        const double psi = p.pumpIntakePressure / kPascalPerPsi;  // psia
        const double a1 = (346430.0 / (psi * psi)) * r - 410.0 / psi;
        h *= std::exp(-a1 * r);
    }
    return std::max(h, 0.0);
}

/// 5.191 (G7): the head a positive-displacement machine adds at rate q.
/// The machine's law is q = n V - C dp, so at a liquid density rho (taken
/// where the existing centrifugal curve is read, i.e. at the pipe's upstream
/// state) its head is
///   H(q) = (nV - q) / (C rho g).
/// Linear and decreasing in q, so the rate bracket's monotone branch is the
/// same one the centrifugal family uses. A pipe without a PCP returns 0 and
/// every existing number is bit-identical.
double pcpHeadOf(const NetworkPipe& p, double q, double rho)
{
    if (!p.pcpOn) return 0.0;
    const double ideal = p.pcpSpeed * p.pcpDisplacement;
    return (ideal - q) / (p.pcpSlip * rho * kGravity);
}

/// 5.192 (G8): a jet pump's row law -- the "one row, two streams" slot.
/// The machine's rise is its own constant-area throat balance, written as a
/// head over the row's combined rate q = q_n + q_s:
///   H(q) = rho v_n^2 / m^2 * [ (m-1-r)^2/(m-1) - F (1+r)^2/2 ],
///   r = (q - q_n)/q_n, m = A_t/A_n, v_n = q_n/A_n, F = f L_t/D_t.
/// This is the algebra jetPumpSolve prices in its imposed-rate mode, not a
/// curve fit: r is what the row's own rate leaves for entrainment once the
/// declared motive stream has taken q_n. It is non-increasing in q (the
/// bracket term falls, the friction term grows), bounded, and clamped at the
/// element's two own states: r <= 0 is NO-SUCTION (the stall head, motive
/// stream alone) and H <= 0 is FREE-JET (no rise at the entrainment ceiling).
/// So the rate bracket's monotone branch is the family's, unchanged.
struct JetRow
{
    double head = 0;   // m of the combined stream
    double ratio = 0;  // r, clamped to the element's envelope
    int state = -1;    // -1 undeclared, 0 PUMPING, 1 NO-SUCTION, 2 FREE-JET
};

JetRow jetRowOf(const NetworkPipe& p, double q, double rho)
{
    JetRow r;
    if (!p.jetOn) return r;
    const double m = p.jetThroatArea / p.jetNozzleArea;
    const double vn = p.jetMotiveRate / p.jetNozzleArea;
    const double dt = std::sqrt(4.0 * p.jetThroatArea / M_PI);
    const double fLine = p.jetFrictionFactor * p.jetThroatLength / dt;

    double ratio = (q - p.jetMotiveRate) / p.jetMotiveRate;
    if (ratio < 0.0) ratio = 0.0;
    if (ratio > m - 1.0) ratio = m - 1.0;
    const double s = m - 1.0 - ratio;
    // The bracket is a pressure coefficient: rho v_n^2/m^2 times it is the
    // Pa the throat hands over. It is divided by rho g here so the row law
    // speaks the same unit as pumpHeadOf, and the readout dpJet can charge
    // -rho g H without pricing the density twice.
    double head = vn * vn / (m * m * kGravity)
                * (s * s / (m - 1.0)
                   - 0.5 * fLine * (1.0 + ratio) * (1.0 + ratio));
    r.ratio = ratio;
    r.head = head;
    r.state = head <= 0.0 ? 2 : (ratio <= 0.0 ? 1 : 0);
    return r;
}

double jetHeadOf(const NetworkPipe& p, double q, double rho)
{
    return jetRowOf(p, q, rho).head;
}

/// 5.191/5.192: every machine a row can carry, in one place -- the bracket,
/// the dead branch and the readouts all read the same sum.
double machineHeadOf(const NetworkPipe& p, double q, double rho)
{
    return pumpHeadOf(p, q) + pcpHeadOf(p, q, rho) + jetHeadOf(p, q, rho);
}

/// 5.463 (D1): ESP booster as its own row slot, kept out of the pump/PCP/jet
/// merge. The BEP-anchored quadratic head curve is mapped through the affinity
/// laws; the pressure rise is priced on the homogeneous mixture density.
///   r = n/n_rated;  H(q) = r²[H_sh - (H_sh-H_bep)(q/(r Q_bep))²]
///   rho_mix = rho_L(1-GVF) + rho_G GVF,  rise = rho_mix g H(q)
/// GVF is a declared row constant, so rho_mix does not ride q: d rho_mix/dq == 0
/// is provable. The closed-form head derivative dH/dq = -2(H_sh-H_bep) q/Q_bep²
/// (r cancels), and dRise/dq = rho_mix g dH/dq. The curve is clamped at H=0,
/// same "never sucks" convention as the other machine rows.
struct EspRow
{
    double rise = 0;     // Pa, pressure rise the booster delivers
    double head = 0;     // m, H(q)
    double rhoMix = 0;   // kg/m3, homogeneous mixture density
    double dRiseDq = 0;  // Pa·s/m3, closed-form d(rise)/dq
    int state = -1;      // -1 none, 0 BOOSTING, 1 STALLED (H clamped to 0)
};

EspRow espRowOf(const NetworkPipe& p, double q, double rhoRow)
{
    EspRow e;
    if (!p.espOn) return e;
    const double r = p.espOperatingSpeed / p.espRatedSpeed;
    const double rhoL = rhoRow;
    const double rhoG = p.espGasDensity;
    e.rhoMix = rhoL * (1.0 - p.espGvf) + rhoG * p.espGvf;
    const double x = q / (r * p.espBepFlow);
    const double hRated = p.espShutoffHead
                        - (p.espShutoffHead - p.espBepHead) * x * x;
    e.head = std::max(r * r * hRated, 0.0);
    const bool stalled = hRated <= 0.0;
    e.rise = e.rhoMix * kGravity * e.head;
    // r cancels out of the head derivative; the stalled clamp carries slope 0.
    const double dHdq = stalled ? 0.0
        : -2.0 * (p.espShutoffHead - p.espBepHead) * q
          / (p.espBepFlow * p.espBepFlow);
    e.dRiseDq = e.rhoMix * kGravity * dHdq;
    e.state = stalled ? 1 : 0;
    return e;
}

/// 5.463 (D1): the d rho_mix/dq == 0 self-check. rho_mix is a declared-GVF
/// mixture of the row's upstream liquid density and the declared gas density,
/// neither of which rides q, so re-evaluating it at q and q + dq must agree to
/// the tolerance. Returns the absolute |rho_mix(q+dq) - rho_mix(q)|; a caller
/// that refuses on a delta above tol pins the premise in the kernel itself.
double espMixtureDrift(const NetworkPipe& p, double rhoRow, double q)
{
    const EspRow a = espRowOf(p, q, rhoRow);
    const EspRow b = espRowOf(p, q + 1e-6, rhoRow);
    return std::abs(b.rhoMix - a.rhoMix);
}

/// P10 (5.156): the pressure ratio a pipe's compressor reads at rate q. The
/// curve is the same quadratic family as pumpHeadOf, read in ratio instead
/// of metres of head. A pipe without a compressor returns 1, so every
/// existing number is bit-identical to the path before this increment.
double compressorRatioOf(const NetworkPipe& p, double q)
{
    if (!(p.compressorRatio > 0.0)) return 1.0;
    const double shutoff = p.compressorShutoffRatio > 0.0
                             ? p.compressorShutoffRatio
                             : p.compressorRatio;
    const double x = q / p.compressorRatedRate;
    return shutoff - (shutoff - p.compressorRatio) * x * x;
}

// 5.464 (D2): closed-form d(head)/dq for the registered algebraic machine
// families -- derivatives of the laws above, no new physics. A clamped / stalled
// branch carries slope 0. These are the analytic device slopes the checker
// audits against a device-only finite difference; the row friction / march slope
// is a separate term the existing probe still prices.

// Centrifugal pump: H = stages·[s²h0 − (h0−h1) q²/q1²], times the declared
// gas-interference multiplier M (constant in q). dH/dq = M·[−2 stages(h0−h1)
// q/q1²]; the shutoff-only branch and the clamped-at-zero branch are flat.
double pumpHeadSlope(const NetworkPipe& p, double q)
{
    if (!(p.pumpHead > 0.0)) return 0.0;
    const double h0 = p.pumpShutoffHead > 0.0 ? p.pumpShutoffHead : p.pumpHead;
    const double stages = p.pumpStages;
    const double s2 = p.pumpSpeed * p.pumpSpeed;
    double baseH, baseD;
    if (!(p.pumpRate > 0.0))
    {
        baseH = stages * s2 * h0;
        baseD = 0.0;
    }
    else
    {
        baseH = stages * (s2 * h0
                - (h0 - p.pumpHead) * q * q / (p.pumpRate * p.pumpRate));
        baseD = stages * (-2.0 * (h0 - p.pumpHead) * q
                          / (p.pumpRate * p.pumpRate));
    }
    double mult = 1.0;
    if (p.pumpGasFraction > 0.0)
    {
        const double r = p.pumpGasFraction / (1.0 - p.pumpGasFraction);
        const double psi = p.pumpIntakePressure / kPascalPerPsi;
        const double a1 = (346430.0 / (psi * psi)) * r - 410.0 / psi;
        mult = std::exp(-a1 * r);
    }
    if (mult * baseH <= 0.0) return 0.0; // stalled clamp: flat branch
    return mult * baseD;
}

// PCP: H = (nV − q)/(C ρ g), linear; dH/dq = −1/(C ρ g). Stalled (nV ≤ q)
// branch is flat.
double pcpHeadSlope(const NetworkPipe& p, double q, double rho)
{
    if (!p.pcpOn) return 0.0;
    const double ideal = p.pcpSpeed * p.pcpDisplacement;
    if (!(ideal - q > 0.0)) return 0.0;
    return -1.0 / (p.pcpSlip * rho * kGravity);
}

// Jet: H(q) = vn²/(m² g)·B(r), r=(q−qn)/qn clamped [0,m−1], s=m−1−r,
// B = s²/(m−1) − ½ fLine(1+r)². dB/dr = −2s/(m−1) − fLine(1+r), dH/dq =
// vn²/(m² g)·dB/dr·(1/qn). A clamped envelope branch (r at an end) is flat.
double jetHeadSlope(const NetworkPipe& p, double q, double rho)
{
    if (!p.jetOn) return 0.0;
    const double m = p.jetThroatArea / p.jetNozzleArea;
    const double vn = p.jetMotiveRate / p.jetNozzleArea;
    const double dt = std::sqrt(4.0 * p.jetThroatArea / M_PI);
    const double fLine = p.jetFrictionFactor * p.jetThroatLength / dt;
    double ratio = (q - p.jetMotiveRate) / p.jetMotiveRate;
    const bool atLo = ratio <= 0.0;
    const bool atHi = ratio >= m - 1.0;
    if (atLo) ratio = 0.0;
    if (atHi) ratio = m - 1.0;
    if (atLo || atHi) return 0.0;
    const double s = m - 1.0 - ratio;
    const double dbdr = -2.0 * s / (m - 1.0) - fLine * (1.0 + ratio);
    (void)rho;
    return vn * vn / (m * m * kGravity) * dbdr / p.jetMotiveRate;
}

// Compressor ratio: ratio = shut − (shut−ratio)(q/qRated)²; dRatio/dq =
// −2(shut−ratio) q/qRated².
double compressorRatioSlope(const NetworkPipe& p, double q)
{
    if (!(p.compressorRatio > 0.0)) return 0.0;
    const double shutoff = p.compressorShutoffRatio > 0.0
                             ? p.compressorShutoffRatio
                             : p.compressorRatio;
    return -2.0 * (shutoff - p.compressorRatio) * q
           / (p.compressorRatedRate * p.compressorRatedRate);
}

// Valve local loss: dp = valveK ρ |q|q/(2A²); d(dp)/dq = valveK ρ |q|/A².
double valveDropSlope(const NetworkPipe& p, double q, double rho)
{
    if (!(p.valveK > 0.0)) return 0.0;
    const double A = pipeArea(p);
    return p.valveK * rho * std::abs(q) / (A * A);
}

// Sum of the machine head slopes (pump + PCP + jet), the analytic counterpart
// of machineHeadOf.
double machineHeadSlope(const NetworkPipe& p, double q, double rho)
{
    return pumpHeadSlope(p, q) + pcpHeadSlope(p, q, rho)
         + jetHeadSlope(p, q, rho);
}

// 5.645 (G1): piecewise-linear MAP/PGL machine lift and its segment slope.
// The parse-time gate guarantees q strictly ascending and lift strictly
// decreasing, so the segment slope is always negative and s = -dL/dq > 0.
void tableLiftAt(const NetworkPipe& p, double q, double& lift, double& slope)
{
    const auto& Q = p.tableMachineQ;
    const auto& L = p.tableMachineLift;
    if (Q.size() < 2)
    {
        lift = 0.0;
        slope = 0.0;
        return;
    }
    std::size_t i = 0;
    if (q <= Q.front())
    {
        i = 0;
    }
    else if (q >= Q.back())
    {
        i = Q.size() - 2;
    }
    else
    {
        auto it = std::upper_bound(Q.begin(), Q.end(), q);
        i = static_cast<std::size_t>(it - Q.begin()) - 1;
    }
    slope = (L[i + 1] - L[i]) / (Q[i + 1] - Q[i]);
    lift = L[i] + slope * (q - Q[i]);
}

double tableLift(const NetworkPipe& p, double q)
{
    if (!p.tableMachineOn) return 0.0;
    double lift = 0.0, slope = 0.0;
    tableLiftAt(p, q, lift, slope);
    return lift;
}

double tableLiftSlope(const NetworkPipe& p, double q)
{
    if (!p.tableMachineOn) return 0.0;
    double lift = 0.0, slope = 0.0;
    tableLiftAt(p, q, lift, slope);
    return slope;
}

/// The Reynolds number a rheology is reported with.
///
/// Newtonian (nothing declared): rho u d / mu. Yielded with an index: the
/// apparent number 8 rho u^2 / tau_w, because no material viscosity enters the
/// law (see yieldedWallStress). Otherwise the Metzner-Reed form
///     Re_MR = rho u^(2-n) d^n / (K' 8^(n-1))
/// with the consistency corrected by the wall shear rate rather than by the
/// apparent one, K' = K ((3n+1)/(4n))^n. That exponent is the whole point:
/// Rabinowitsch's wall rate is gamma_w = (3n+1)/(4n) . 8u/d, so the stress the
/// profile actually holds is tau_w = K gamma_w^n = K' (8u/d)^n, and only with
/// that K' does Churchill's laminar line f = 64/Re read back as 8 tau_w /
/// (rho u^2), i.e. as the integrated velocity profile rather than as a
/// correlation of it. The textbook constant K (3n+1)/(4n) - the exponent-1
/// version - collapses turbulent data onto the Newtonian Moody line but sits
/// ((3n+1)/(4n))^(1-1/n) off the laminar solution, which at n = 0.5 is 25% in
/// the rate; 5.47 measured that gap from the profile integral and this line is
/// the correction. At n = 1 the factor is 1/1 = 1 exactly, so a
/// declared-but-Newtonian pipe is still bit-identical to an undeclared one.
///
/// A yielded pipe with an index (Herschel-Bulkley) has no material viscosity at
/// all - mu does not enter its law - so the only Reynolds number that can be
/// reported is the apparent one: mu_app = tau_w d / (8 u), read off the wall
/// stress the fluid actually holds at this rate. With that number and the exact
/// f = 8 tau_w / (rho u^2) the product f * Re is 64 by definition, so the
/// assertion that leans on is the closed form for tau_w, not this identity.
double yieldedWallStress(const NetworkPipe& pipe, const FluidProperties& fluid,
                         double q);

double generalizedReynolds(const NetworkPipe& pipe, const FluidProperties& fluid,
                           double speed)
{
    if (pipe.flowIndex > 0 && pipe.yieldStress > 0)
    {
        const double tw = yieldedWallStress(pipe, fluid,
                                           speed * pipeArea(pipe));
        return 8.0 * fluid.rho * speed * speed / tw;
    }
    // Both branches read the hydraulic diameter: for a circle it IS the
    // diameter, so the circular numbers never move. A power-law annulus keeps
    // Dodge-Metzner's own form on Dh -- NO Rabinowitsch factor: the (3n+1)/4n
    // wall rate is a circular-geometry statement, and the annulus laminar
    // anchor is the FB profile itself (5.73), not a 64/Re line that would
    // need re-priceing.
    const double dh = pipeHydraulicDiameter(pipe);
    if (!(pipe.flowIndex > 0))
        return fluid.rho * speed * dh / fluid.mu;
    const double n = pipe.flowIndex;
    const double k = pipeIsAnnulus(pipe)
                   ? pipe.consistency
                   : pipe.consistency
                     * std::pow((3.0 * n + 1.0) / (4.0 * n), n);
    return fluid.rho * std::pow(speed, 2.0 - n) * std::pow(dh, n)
         / (k * std::pow(8.0, n - 1.0));
}

/// Buckingham (1921) exact laminar solution for a Bingham plastic, inverted
/// for the wall stress. With tw = dp d / (4 L) and xi = tau0 / tw the rate is
///     Q = (pi d^3 / (32 mu)) tw [1 - (4/3) xi + (1/3) xi^4],
/// which rearranges (multiply the bracket by tw) into one monotone equation
///     F(tw) = tw - (4/3) tau0 + tau0^4 / (3 tw^3) = B,  B = 32 mu Q / (pi d^3)
/// with F(tau0) = 0 and F' = 1 - (tau0/tw)^4 > 0 for tw > tau0, so the root is
/// unique and the bracket [tau0, B + (4/3) tau0] is analytic -- the right end
/// already gives B + tau0^4/(3 tw^3) >= B. Newton with a bisection fallback
/// then lands on the root to rounding, which is what the closed-form checks
/// need: a 1e-9 slack here would be indistinguishable from a wrong law.
/// tw = tau0 (Q = 0) and tau0 -> 0 both come out right: the first is the left
/// end of the bracket, the second makes F(tw) = tw identically.
double binghamWallStress(const NetworkPipe& pipe, const FluidProperties& fluid,
                         double q)
{
    const double tau0 = pipe.yieldStress;
    const double b = 32.0 * fluid.mu * std::abs(q)
                   / (M_PI * pipe.diameter * pipe.diameter * pipe.diameter);
    if (!(b > 0.0)) return tau0; // no rate: the wall holds exactly the threshold

    double lo = tau0, hi = b + (4.0 / 3.0) * tau0;
    double tw = 0.5 * (lo + hi);
    const double tau04 = tau0 * tau0 * tau0 * tau0;
    // The exit below is machine precision (bracket width <= 2 ulp), so the cap
    // is a safety net, not a gate -- but it is the same pipe-solve cap policy.
    for (int it = 0; it < gates::steadyPipeMaxIter; ++it)
    {
        const double t2 = tw * tw;
        const double t4 = t2 * t2;
        const double f = tw - (4.0 / 3.0) * tau0
                       + tau04 / (3.0 * t2 * tw) - b;
        if (f > 0.0) hi = tw;
        else lo = tw;
        // F' = 1 - tau0^4/tw^4, which vanishes at the left end: bisect there
        const double df = 1.0 - tau04 / t4;
        const double next = df > 0.0 ? tw - f / df : 0.5 * (lo + hi);
        tw = (next > lo && next < hi) ? next : 0.5 * (lo + hi);
        if (!(hi > lo)) break;
        if (std::abs(hi - lo) <= 2.0 * std::numeric_limits<double>::epsilon() * hi)
            break;
    }
    return tw;
}

/// Herschel-Bulkley (tau = tau0 + K gdot^n) exact laminar rate in a circular
/// pipe, as a function of the wall stress. With tw = dp d / (4 L) and
/// D = tw - tau0 the profile integral is termwise integrable,
///     Q = pi R^3 tw^-3 K^(-1/n) n D^(1+1/n)
///         [ tau0^2/(n+1) + 2 tau0 D/(2n+1) + D^2/(3n+1) ],
/// which is not a correlation: at n = 1, K = mu the bracket times D^2 is
/// Buckingham's [1 - (4/3) xi + (1/3) xi^4] times tw^4/4, and at tau0 = 0 only
/// the last term survives and the expression is the power-law closed form of
/// 5.45. So one formula contains both laws already shipped, and the threshold
/// stays geometric: Q -> 0 as tw -> tau0, i.e. dp_static = 4 tau0 L / d for
/// every n, while the *shape* of the landing near it depends on n (the leading
/// power of D is 1 + 1/n, which is 2 for Bingham and 3 at n = 0.5).
double herschelBulkleyRate(double tw, const NetworkPipe& pipe)
{
    const double n = pipe.flowIndex;
    const double d = tw - pipe.yieldStress;
    if (!(d > 0.0) || !(tw > 0.0)) return 0.0;
    const double r = 0.5 * pipe.diameter;
    return M_PI * r * r * r * std::pow(tw, -3.0)
         * std::pow(pipe.consistency, -1.0 / n) * n
         * std::pow(d, 1.0 + 1.0 / n)
         * (pipe.yieldStress * pipe.yieldStress / (n + 1.0)
          + 2.0 * pipe.yieldStress * d / (2.0 * n + 1.0)
          + d * d / (3.0 * n + 1.0));
}

/// The same law inverted: the wall stress a demanded rate must be held at.
/// Monotone in tw (the yield only removes fluid from the slow end of the
/// profile, so a higher wall stress always carries more), so a bracket plus
/// bisection is enough - no derivative, and no Newton stall at the left end
/// where the slope vanishes. The left end is the threshold exactly; the right
/// end starts at the threshold plus the tau0 = 0 (power-law) stress for the
/// same rate - a lower bound on the root, because yielding only costs rate -
/// and doubles until the law clears the demand, which it always does since the
/// rate grows like tw^(1/n).
double herschelBulkleyWallStress(const NetworkPipe& pipe, double q)
{
    const double tau0 = pipe.yieldStress;
    const double demand = std::abs(q);
    if (!(demand > 0.0)) return tau0; // no rate: the wall holds the threshold

    const double n = pipe.flowIndex;
    const double r = 0.5 * pipe.diameter;
    const double twPl =
        pipe.consistency
      * std::pow(demand * (3.0 * n + 1.0) / (M_PI * r * r * r * n), n);
    double lo = tau0, hi = tau0 + twPl;
    for (int expand = 0; expand < 200 && !(herschelBulkleyRate(hi, pipe) > demand);
         ++expand) hi *= 2.0;

    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (herschelBulkleyRate(mid, pipe) > demand) hi = mid;
        else lo = mid;
        if (!(hi > lo)) break;
        if (std::abs(hi - lo) <= 2.0 * std::numeric_limits<double>::epsilon() * hi)
            break;
    }
    return 0.5 * (lo + hi);
}

/// Which yielded law a pipe's wall stress comes from: Buckingham when only a
/// threshold and the fluid's own mu are declared (the plastic number keeps the
/// Reynolds convention of 5.46), Herschel-Bulkley when an index is declared
/// with the threshold.
double yieldedWallStress(const NetworkPipe& pipe, const FluidProperties& fluid,
                         double q)
{
    if (pipe.flowIndex > 0) return herschelBulkleyWallStress(pipe, q);
    return binghamWallStress(pipe, fluid, q);
}

/// Wilson & Thomas (2006) Eq (17)-(19): the plastic Reynolds number at the
/// laminar-turbulent locus of a Bingham plastic, a function of He alone. Shared
/// by the locus report and the friction switch so the two cannot drift apart.
double binghamTransitionRe(double hedstrom)
{
    if (hedstrom <= 1700.0) return 2100.0;
    if (hedstrom <= 1.0e5)    return 80.0 * std::pow(hedstrom, 0.40);
    return 25.0 * std::sqrt(hedstrom);
}

/// Wilson & Thomas (2006) Eq (15)/(16), cross-checked verbatim against Thomas &
/// Wilson (2007) Eq [3]/[4]: the smooth-wall turbulent Darcy friction factor of
/// a Bingham plastic. With beta = tau_w/tau_B, He = rho tau_B d^2/mu_B^2 and
/// Re_B = rho V d/mu_B, the mean-to-shear velocity ratio V/U* = sqrt(8/f) obeys
///   sqrt(8/f) = 2.5 ln(sqrt He) + 2.5 ln[sqrt(beta)(beta-1)/(beta+1)]
///               + 11.6/beta - chi(beta),
///   chi(beta) = -2.5 ln[(beta-1)/beta] - 2.5 (beta+0.5)/beta^2.
/// beta = f Re_B^2/(8 He) and sqrt(8/f) = Re_B/sqrt(He beta), so this is one
/// monotone equation in beta > 1, solved by bracketed bisection to rounding.
/// As tau_B -> 0 (He -> 0, beta -> inf at fixed He*beta = Re*^2) the log terms
/// collapse to 2.5 ln(Re*) while chi and 11.6/beta vanish: the Newtonian
/// smooth-wall log law, not a separate statement. log1p keeps the (beta-1)/beta
/// and (beta-1)/(beta+1) ratios accurate when beta is large.
double yieldedTurbulentFriction(double rePlastic, double hedstrom)
{
    auto chi = [](double b)
    {
        return -2.5 * std::log1p(-1.0 / b) - 2.5 * (b + 0.5) / (b * b);
    };
    auto resid = [&](double b)
    {
        const double logTerm = 1.25 * std::log(b)
                             + 2.5 * std::log1p(-2.0 / (b + 1.0));
        return 1.25 * std::log(hedstrom) + logTerm + 11.6 / b - chi(b)
             - rePlastic / std::sqrt(hedstrom * b);
    };
    double lo = 1.0 + 1.0e-12, hi = 2.0;
    for (int e = 0; e < 200 && resid(hi) < 0.0; ++e) hi *= 2.0;
    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (resid(mid) > 0.0) hi = mid; else lo = mid;
        if (!(hi > lo)) break;
        if (hi - lo <= 2.0 * std::numeric_limits<double>::epsilon() * hi) break;
    }
    const double beta = 0.5 * (lo + hi);
    return 8.0 * hedstrom * beta / (rePlastic * rePlastic);
}

// 5.463 (D1): completion device laws on the row bore. Each returns the series
// drop at the imposed rate magnitude q; the slope helpers are the closed-form
// d(dp)/dq the analytic conductance folds into the row Jacobian. All switch
// off when the corresponding device is not declared, so a plain row answers
// bit-for-bit as before.

// ICD: dp = a q + b' q^2; b' = b * gasFactor above the switch GVF (AICD).
double icdActiveQuadratic(const NetworkPipe& p)
{
    return (p.icdSwitchGvf > 0.0 && p.icdGvf > p.icdSwitchGvf)
               ? p.icdQuadratic * p.icdGasFactor
               : p.icdQuadratic;
}
double icdDropPa(const NetworkPipe& p, double q)
{
    const double b = icdActiveQuadratic(p);
    return p.icdLinear * q + b * q * q;
}
double icdDropSlope(const NetworkPipe& p, double q)
{
    const double b = icdActiveQuadratic(p);
    return p.icdLinear + 2.0 * b * q;
}

// Perforation set: dp = rho q^2 / (2 (Cd A_p)^2), A_p = n π/4 d².
double perfBoreArea(const NetworkPipe& p)
{
    return static_cast<double>(p.perfHoleN) * 0.25 * M_PI
         * p.perfHoleD * p.perfHoleD;
}
double perfDropPa(const NetworkPipe& p, double q, double rho)
{
    const double ca = p.perfCd * perfBoreArea(p);
    return rho * q * q / (2.0 * ca * ca);
}
double perfDropSlope(const NetworkPipe& p, double q, double rho)
{
    const double ca = p.perfCd * perfBoreArea(p);
    return rho * q / (ca * ca);
}

// DP meter: q = Cd·approach·eps·A_b·sqrt(2 rho1 dp)/rho1, so at the row's
// density rho1 the drop is dp = rho1 q^2 / (2 (Cd approach eps A_b)^2).
// approach = 1/sqrt(1-beta^4), A_b = π/4 beta² D². The liquid arm (kappa 0)
// has eps = 1; the gas arm holds eps and its dp-derivative closed-form in the
// PVT row commit.
double meterBoreArea(const NetworkPipe& p)
{
    return 0.25 * M_PI * p.meterBeta * p.meterBeta
         * p.diameter * p.diameter;
}
double meterApproach(const NetworkPipe& p)
{
    const double b4 = p.meterBeta * p.meterBeta * p.meterBeta * p.meterBeta;
    return 1.0 / std::sqrt(1.0 - b4);
}
double meterDropPa(const NetworkPipe& p, double q, double rho)
{
    const double ab = meterBoreArea(p);
    const double denom = p.meterCd * meterApproach(p) * ab;
    return rho * q * q / (2.0 * denom * denom);
}
double meterDropSlope(const NetworkPipe& p, double q, double rho)
{
    const double ab = meterBoreArea(p);
    const double denom = p.meterCd * meterApproach(p) * ab;
    return rho * q / (denom * denom);
}

/// 5.463 (D1): shared completion series-resistance aggregate, priced once and
/// reused by the constant row (pipeLossAt) and the pvt-table row so the law is
/// implemented in exactly one place. Each family is zero on a row that did not
/// declare it. The slope is the closed-form d(drop)/dq used by the analytic
/// conductance arm.
double completionSeriesDrop(const NetworkPipe& p, double q, double rho)
{
    double d = 0.0;
    if (p.icdOn) d += icdDropPa(p, q);
    if (p.perfOn) d += perfDropPa(p, q, rho);
    if (p.meterOn) d += meterDropPa(p, q, rho);
    return d;
}
double completionSeriesSlope(const NetworkPipe& p, double q, double rho)
{
    double s = 0.0;
    if (p.icdOn) s += icdDropSlope(p, q);
    if (p.perfOn) s += perfDropSlope(p, q, rho);
    if (p.meterOn) s += meterDropSlope(p, q, rho);
    return s;
}

/// Friction + valve loss (Pa, positive) at an imposed rate magnitude q: the
/// wall-law drop from pipeFrictionPa -- which the transient row also calls --
/// plus the local loss. A yielded pipe answers with the wall-stress solution,
/// whose q = 0 limit is the static threshold -- that is the whole difference,
/// and why the rate law needs an explicit dead branch (see equipmentFlow).
double pipeLossAt(const NetworkPipe& pipe, const FluidProperties& fluid,
                  double q)
{
    // A coupled element's loss is its partner's statement, not ours: the
    // detailed model already reports the whole drop of that region, so adding
    // this pipe's own friction on top would charge the network twice for the
    // same wall. Linear in q because the coupling layer refreshes the
    // coefficient every outer iteration (exact for laminar, secant-like for
    // anything else).
    if (pipe.coupledResistance > 0) return pipe.coupledResistance * q;

    const double v = q / pipeArea(pipe);

    // One call, both laws, the same parentheses the transient row uses; the
    // valve term is the only thing the steady kernel adds on top.
    double loss = pipeFrictionPa(pipe, fluid, q)
                + pipe.valveK * fluid.rho * v * v / 2.0;
    // 5.463 (D1): the completion series drops, priced on the same |q| the
    // valve loss uses. Each is zero on a row that did not declare it.
    if (pipe.icdOn) loss += icdDropPa(pipe, q);
    if (pipe.perfOn) loss += perfDropPa(pipe, q, fluid.rho);
    if (pipe.meterOn) loss += meterDropPa(pipe, q, fluid.rho);
    return loss;
}

/// 5.719 (P0-2): the density a row's static head `rho*g*elevation` is priced
/// with. A coupled edge whose case armed the alpha feedback carries the
/// partner's reported mixed density in `coupledHoldupRhoMix` and prices its
/// head with it; every other row keeps the network fluid's density, and every
/// coupled edge without the feedback keeps it too, bit for bit. Machines and
/// other q-dependent heads stay on the network fluid: they are refused on a
/// coupled edge anyway, so the two densities can never disagree there.
double rowGravityDensity(const NetworkPipe& pipe, const FluidProperties& fluid)
{
    return pipe.coupledHoldupRhoMix > 0 ? pipe.coupledHoldupRhoMix : fluid.rho;
}

/// Friction factor to report for a solved rate: the Churchill number for the
/// all-regime law, and for a yielded pipe the exact factor implied by that
/// law's drop, f = 8 tau_w / (rho v^2) -- the number that reproduces the drop
/// printed next to it, not a correlation pasted onto a yielded wall. For a
/// Bingham plastic the Reynolds number printed beside it is the plastic one
/// (rho v d / mu), so the pair reads f Re g(xi) = 64; for Herschel-Bulkley
/// there is no material viscosity and the printed number is the apparent one,
/// which makes f Re = 64 an identity between the two reports.
/// At v = 0 there is no rate to normalise against, so the report is 0.
double pipeFrictionReport(const NetworkPipe& pipe, const FluidProperties& fluid,
                          double reynolds, double speed)
{
    if (pipe.yieldStress > 0)
    {
        if (!(speed > 0)) return 0.0;
        // 5.83: past the locus a smooth Bingham pipe reports the Wilson-Thomas
        // turbulent factor -- the same number pipeFrictionPa charges -- so the
        // printed f still reproduces the printed drop. Below it (and for HB or
        // a rough wall) the exact laminar factor 8 tau_w / (rho v^2).
        if (!(pipe.flowIndex > 0) && pipe.roughness <= 0.0)
        {
            const double he = pipe.yieldStress * pipe.diameter * pipe.diameter
                            * fluid.rho / (fluid.mu * fluid.mu);
            const double reb = fluid.rho * speed * pipe.diameter / fluid.mu;
            if (reb > binghamTransitionRe(he))
                return yieldedTurbulentFriction(reb, he);
        }
        return 8.0 * yieldedWallStress(pipe, fluid, speed * pipeArea(pipe))
             / (fluid.rho * speed * speed);
    }
    if (pipeIsRect(pipe))
    {
        const double dh = pipeHydraulicDiameter(pipe);
        return churchillAnnulusFriction(reynolds, pipe.roughness / dh,
                                        rectLaminarConstant(pipe));
    }
    if (pipeIsAnnulus(pipe))
    {
        const double dh = pipeHydraulicDiameter(pipe);
        const double cLam = pipe.flowIndex > 0
            ? annulusPowerLawLaminarConstant(pipe)
            : annulusLaminarConstant(pipe);
        return churchillAnnulusFriction(reynolds, pipe.roughness / dh, cLam);
    }
    return churchillFriction(reynolds, pipe.roughness / pipeBore(pipe));
}

/// Pipe + equipment law Q(dpTotal): dpTotal = rho g dz + loss(q) - rho g H(q).
/// Solved as a bracketed Illinois secant on the rate. The pump-head fixed
/// point (hydraulics need the head, the curve needs the rate) is NOT
/// contractive whenever the curve falls faster than the system rises
/// (rho g |H'| > d(loss)/dq): it oscillates and latches onto the H = 0 clamp.
/// Root-solving is monotone on the branch picked by the sign of
/// G(0) = rho g dz - rho g h0 - dpTotal: loss grows without bound in |q|
/// while -rho g H(q) stays bounded, so exactly one crossing per branch.
RawFlow equipmentFlow(const NetworkPipe& pipe, const FluidProperties& fluid,
                      double dpTotal, double& Hq)
{
    // 5.463 (D1): the ESP rise is its own booster slot, subtracted alongside
    // the pump/PCP/jet head. Its rise is already in Pa (rho_mix g H), so it is
    // NOT multiplied by the row liquid density a second time.
    auto espRise = [&](double q) { return espRowOf(pipe, q, fluid.rho).rise; };
    const bool forward = rowGravityDensity(pipe, fluid) * kGravity * pipe.elevation
                       - fluid.rho * kGravity
                             * machineHeadOf(pipe, 0.0, fluid.rho)
                       - espRise(0.0)
                       - tableLift(pipe, 0.0)
                       - dpTotal <= 0.0;
    auto g = [&](double x) // residual along the chosen branch, |q| = x >= 0
    {
        const double s = forward ? 1.0 : -1.0;
        // the pig's series drop rides the branch sign: it always opposes the
        // flow it is priced on (0 on every pipe without one)
        return s * (pipeLossAt(pipe, fluid, x)
                    + pigDropPa(pipe, x, fluid.rho))
             + rowGravityDensity(pipe, fluid) * kGravity * pipe.elevation
             - fluid.rho * kGravity * machineHeadOf(pipe, x, fluid.rho)
             - espRise(x)
             - tableLift(pipe, x)
            - dpTotal;
    };

    // bracket: forward g(0) <= 0, expand to a positive sample; reverse
    // g(0) > 0, expand to a negative sample (keep the near-zero endpoint)
    const double pScale = std::max(std::abs(dpTotal),
                                   rowGravityDensity(pipe, fluid) * kGravity
                                     * (std::abs(pipe.elevation)
                                        + machineHeadOf(pipe, 0.0, fluid.rho))
                                   + espRise(0.0) + tableLift(pipe, 0.0));
    const double xSeed = std::max(1e-3 * pipeArea(pipe), 1e-8);
    double xLo = 0.0, fLo = g(0.0);

    // The dead branch of a yielded pipe. loss(0) is not 0 there, it is the
    // static threshold 4 tau0 L / d, so g(0) can already sit on the far side of
    // the crossing: the asked drop never reaches the wall's threshold and the
    // exact answer is no flow at all. Falling through would expand the bracket
    // 60 times on two same-signed samples and hand the secant a garbage pair,
    // so this has to be decided before the bracket, not damped inside it.
    // Newtonian and power-law pipes keep the plateau branch untouched -- their
    // g(0) is the sign that sent them here in the first place.
    if (pipe.yieldStress > 0 && (forward ? fLo >= 0.0 : fLo <= 0.0))
    {
        Hq = machineHeadOf(pipe, 0.0, fluid.rho);
        return RawFlow();
    }

    double xHi = xSeed, fHi = g(xHi);
    int expansions = 0;
    while (!(forward ? fHi > 0.0 : fHi < 0.0))
    {
        if (forward ? fHi <= 0.0 : fHi >= 0.0)
        {
            xLo = xHi;
            fLo = fHi;
        }
        xHi *= 4.0;
        fHi = g(xHi);
        if (++expansions > 60) break; // loss dominates long before this
    }

    double x = xLo + (xHi - xLo) * fLo / (fLo - fHi);
    for (int it = 0; it < gates::steadyPipeMaxIter; ++it)
    {
        const double fx = g(x);
        if (std::abs(fx) < gates::steadyPipeResidualGate * std::max(pScale, 1.0)) break;
        if (forward ? fx > 0.0 : fx < 0.0)
        {
            xHi = x;
            fHi = fx;
            // Illinois: bias the retained endpoint against re-selection
            fHi *= 0.5;
        }
        else
        {
            xLo = x;
            fLo = fx;
            fLo *= 0.5;
        }
        const double xNew = xLo + (xHi - xLo) * fLo / (fLo - fHi);
        if (!(xNew > xLo && xNew < xHi)) x = 0.5 * (xLo + xHi);
        else x = xNew;
        if (std::abs(xHi - xLo) < gates::steadyPipeBracketGate * std::max(xHi, 1e-30)) break;
    }

    RawFlow r;
    r.velocity = (forward ? x : -x) / pipeArea(pipe);
    r.reynolds = generalizedReynolds(pipe, fluid, std::abs(r.velocity));
    r.friction = pipeFrictionReport(pipe, fluid, r.reynolds,
                                    std::abs(r.velocity));
    const double qAbs = std::abs(r.velocity) * pipeArea(pipe);
    Hq = machineHeadOf(pipe, qAbs, fluid.rho);
    return r;
}

/// Dense symmetric-ish n x n solve: see DenseSolve.h (shared with the
/// transient kernel).

} // namespace

// 5.477 (HX2P): the declared effectiveness-NTU law of the two-pass
// exchanger. A declared `effectiveness` wins; otherwise NTU = ua / cMin with
// the published counterflow / parallel relations (Kays & London; Incropera
// & DeWitt):
//   counterflow: eps = (1 - exp(-NTU (1 - Cr))) / (1 - Cr exp(-NTU (1 - Cr)))
//                (Cr = 1 limit: NTU / (1 + NTU))
//   parallel:    eps = (1 - exp(-NTU (1 + Cr))) / (1 + Cr)
// with Cr = cMin / cMax. A non-positive cMin (a dead side) returns 0.
double hxTwoPassEffectiveness(const HxTwoPassSpec& hx, double cMin,
                              double cMax)
{
    if (!(cMin > 0.0) || !(cMax > 0.0)) return 0.0;
    if (hx.hasEffectiveness) return hx.effectiveness;
    const double ntu = hx.ua / cMin;
    const double cr = cMin / cMax;
    if (hx.arrangement == 0)
    {
        if (std::fabs(1.0 - cr) <= 1e-12)
            return ntu / (1.0 + ntu);
        const double e = std::exp(-ntu * (1.0 - cr));
        return (1.0 - e) / (1.0 - cr * e);
    }
    return (1.0 - std::exp(-ntu * (1.0 + cr))) / (1.0 + cr);
}

/// 5.193 (G9): the survey's own vertical drop. theta is linear in measured
/// depth between stations, so each interval integrates in closed form:
///   dz_i = integral ( cos(th1) - cos(th2) ) / (th2 - th1)   (th2 != th1)
///        = sin(th1) * ds                                     (th2 == th1)
/// with th in radians and ds = md[i+1] - md[i]. No numerical quadrature and
/// no sampling error: the number the pipe is then charged for is the integral
/// the survey states, not a grid's guess at it.
double surveyElevationOf(const NetworkPipe& p)
{
    if (!p.surveyOn) return p.elevation;
    double dz = 0.0;
    for (std::size_t i = 0; i + 1 < p.surveyMd.size(); ++i)
    {
        const double ds = p.surveyMd[i + 1] - p.surveyMd[i];
        const double th1 = p.surveyInclDeg[i] * M_PI / 180.0;
        const double th2 = p.surveyInclDeg[i + 1] * M_PI / 180.0;
        dz += (std::abs(th2 - th1) < 1e-12)
                  ? std::sin(th1) * ds
                  : (std::cos(th1) - std::cos(th2)) / (th2 - th1) * ds;
    }
    return dz;
}

/// 5.193 (G9): sin(theta) at each march segment's midpoint. The survey is
/// piecewise-linear in md, so a midpoint is the honest sample of an arc that
/// bends inside the segment (and the average of sin over a linear-theta
/// interval, by the same closed form above, is within a per-mille of it).
std::vector<double> surveySegSinOf(const NetworkPipe& p, int nSeg)
{
    if (!p.surveyOn)
        return std::vector<double>(static_cast<std::size_t>(nSeg),
                                   p.elevation / std::max(p.length, 1e-300));
    std::vector<double> s(static_cast<std::size_t>(nSeg));
    const double ds = p.length / static_cast<double>(nSeg);
    std::size_t k = 0;
    for (int i = 0; i < nSeg; ++i)
    {
        const double mid = (i + 0.5) * ds;
        while (k + 2 < p.surveyMd.size() && mid >= p.surveyMd[k + 1]) ++k;
        const double m0 = p.surveyMd[k], m1 = p.surveyMd[k + 1];
        const double f = (m1 > m0) ? (mid - m0) / (m1 - m0) : 0.0;
        const double th = (p.surveyInclDeg[k]
                           + f * (p.surveyInclDeg[k + 1]
                                  - p.surveyInclDeg[k])) * M_PI / 180.0;
        s[static_cast<std::size_t>(i)] = std::sin(th);
    }
    return s;
}


/// The friction drop (Pa, positive) a wall law resists at an imposed rate
/// magnitude: Churchill on the Metzner-Reed number when no threshold is
/// declared -- so Newtonian and power-law share one line, one function, and one
/// set of parentheses -- and the yielded solution's own wall stress when one
/// is. Both kernels call this, and it is the only place the wall law is written
/// outside the steady loss: the transient momentum row signs it and keeps
/// gravity and inertia on its own side, while the steady loss adds its valve
/// term on top. So a `flowIndex` declared in a transient case cannot be read by
/// a different algebra than the same declaration in a steady one -- before this
/// line existed, 5.45 to 5.47 were the steady statements of the law while the
/// transient row computed `rho u d / mu` by hand, which made a declared
/// rheology there not refused but *ignored*: the worst kind of silent number.
/// At namespace scope (not the anonymous one above) because the transient
/// kernel is a different translation unit.
double pipeFrictionPa(const NetworkPipe& pipe, const FluidProperties& fluid,
                      double q)
{
    if (pipe.yieldStress > 0)
    {
        // 5.83: a smooth Bingham plastic strictly past its published locus
        // (Wilson & Thomas 2006) is priced by the turbulent closure, not the
        // laminar Buckingham wall law. Strict > keeps dpAtTransition -- which
        // is evaluated AT Re_B,t -- on the laminar law. Herschel-Bulkley has no
        // plastic viscosity and so no Wilson-Thomas statement; a rough wall is
        // outside the smooth-wall closure. Both keep the laminar law until
        // their own increments land.
        if (!(pipe.flowIndex > 0) && pipe.roughness <= 0.0 && q != 0.0)
        {
            const double v = std::abs(q) / pipeArea(pipe);
            const double he = pipe.yieldStress * pipe.diameter * pipe.diameter
                            * fluid.rho / (fluid.mu * fluid.mu);
            const double reb = fluid.rho * v * pipe.diameter / fluid.mu;
            if (reb > binghamTransitionRe(he))
            {
                const double f = yieldedTurbulentFriction(reb, he);
                return (f * pipe.length / pipe.diameter) * fluid.rho * v * v / 2.0;
            }
        }
        return 4.0 * pipe.length * yieldedWallStress(pipe, fluid, q)
             / pipe.diameter;
    }
    const double v = q / pipeArea(pipe);
    const double re = generalizedReynolds(pipe, fluid, std::abs(v));
    if (pipeIsRect(pipe))
    {
        // 5.80: the same all-regime blend on Dh, laminar member swapped for
        // the rectangular duct's own Fourier-series constant (96 -> 56.91).
        const double dh = pipeHydraulicDiameter(pipe);
        const double f = churchillAnnulusFriction(re, pipe.roughness / dh,
                                                  rectLaminarConstant(pipe));
        return (f * pipe.length / dh) * fluid.rho * v * v / 2.0;
    }
    if (pipeIsAnnulus(pipe))
    {
        // 5.73: the same all-regime blend on Dh, with the laminar member
        // swapped for the geometry's own constant -- the FB closed form for a
        // Newtonian fluid, the FB profile integral for a power law. The
        // power-law laminar drop reads back as
        //     dp = 2 K L (Q / (2 pi I))^n
        // exactly, because the constant was BUILT from that profile (see the
        // C_pl derivation in the header of annulusFbIntegrals users).
        const double dh = pipeHydraulicDiameter(pipe);
        const double cLam = pipe.flowIndex > 0
            ? annulusPowerLawLaminarConstant(pipe)
            : annulusLaminarConstant(pipe);
        const double f = churchillAnnulusFriction(re, pipe.roughness / dh,
                                                  cLam);
        return (f * pipe.length / dh) * fluid.rho * v * v / 2.0;
    }
    const double d = pipeBore(pipe);
    const double f = churchillFriction(re, pipe.roughness / d);
    return (f * pipe.length / d) * fluid.rho * v * v / 2.0;
}

/// Where a yielded pipe sits against the published laminar-turbulent locus.
/// The locus numbers are a report, not a charge -- but they are the switch
/// pipeFrictionPa reads: a smooth Bingham pipe strictly past Re_B,t is priced
/// by the Wilson-Thomas turbulent closure (5.83), below it by the laminar wall
/// law. He and the plastic Reynolds number Re_B are built on the fluid's own
/// mu, which is exactly why a Herschel-Bulkley pipe gets no report (its law
/// contains no plastic viscosity at all). `dpAtTransition` is the pipe's own
/// laminar drop at the locus rate -- the last laminar point. The three band
/// constants and their He ranges are as printed in Wilson & Thomas (2006);
/// their Eq (17), the fit that bridges 2100 down into the low-He range, could
/// not be transcribed from the source layout, so band 0 is the flat 2100 the
/// paper itself calls the engineering value.
YieldedTransition yieldedTransitionOf(const NetworkPipe& pipe,
                                      const FluidProperties& fluid, double q)
{
    YieldedTransition t;
    if (!(pipe.yieldStress > 0) || pipe.flowIndex > 0) return t;

    const double area = pipeArea(pipe);
    t.hedstrom = pipe.yieldStress * pipe.diameter * pipe.diameter * fluid.rho
               / (fluid.mu * fluid.mu);
    t.rePlastic = fluid.rho * (std::abs(q) / area) * pipe.diameter / fluid.mu;

    t.reTransition = binghamTransitionRe(t.hedstrom);
    t.band = t.hedstrom <= 1700.0 ? 0 : (t.hedstrom <= 1.0e5 ? 1 : 2);

    // the rate that number is a velocity of, and the laminar drop this pipe's
    // own wall law asks for there. dpAtTransition is the LAST laminar point --
    // the threshold the injection end crosses into turbulence -- so it is read
    // from the shared laminar wall stress directly, never the turbulent switch
    // (a round-trip through rateAtTransition could otherwise trip it at Re_B,t).
    t.rateAtTransition = t.reTransition * fluid.mu * area
                       / (fluid.rho * pipe.diameter);
    t.dpAtTransition = 4.0 * pipe.length
                     * yieldedWallStress(pipe, fluid, t.rateAtTransition)
                     / pipe.diameter;
    t.relTransitionSpeed = (t.rateAtTransition / area)
                         * std::sqrt(fluid.rho / pipe.yieldStress);
    t.pastLaminarLimit = t.rePlastic > t.reTransition;
    return t;
}

label OneDNetwork::addNode(const std::string& name)
{
    for (label i = 0; i < static_cast<label>(nodeNames.size()); ++i)
    {
        if (nodeNames[i] == name) return i;
    }
    nodeNames.push_back(name);
    nodePressureFixed.push_back(std::numeric_limits<double>::quiet_NaN());
    nodeExternalRate.push_back(0.0);
    // 5.400 (G6f): NaN = the node's temperature is solved by the energy
    // balance; a value is a Dirichlet datum. Read only under thermalCoupling.
    nodeTemperatureFixed.push_back(std::numeric_limits<double>::quiet_NaN());
    // 5.460 (K2): the stream datum of the same family, sized alongside the node it
    // belongs to so the two can never drift out of step.
    nodeGorFixed.push_back(std::numeric_limits<double>::quiet_NaN());
    nodeWaterCutFixed.push_back(std::numeric_limits<double>::quiet_NaN());
    // 5.507 (NETCOMP): the node's feed mole-fraction vector, empty = undeclared.
    nodeCompositionFixed.emplace_back();
    return static_cast<label>(nodeNames.size()) - 1;
}

label OneDNetwork::nodeIndex(const std::string& name) const
{
    for (label i = 0; i < static_cast<label>(nodeNames.size()); ++i)
    {
        if (nodeNames[i] == name) return i;
    }
    cfFatal("network: unknown node '" + name + "'");
    return -1;
}

// 5.263..5.271 (batch I3): the published correlation family, named for the
// rejection messages. Codes 100+N are reported as "userN" so the parse-time
// refusal stays legible on the user's dictionary.
static std::string correlationName(int c)
{
    switch (c)
    {
        case 0: return "beggsBrill";
        case 1: return "hagedornBrown";
        case 2: return "dunsRos";
        case 3: return "olgasSteady";
        case 4: return "mukherjeeBrill";
        case 5: return "lockhartMartinelli";
        case 6: return "orkiszewski";
        case 7: return "gray";
        case 8: return "ansari";
        case 9: return "zhangEtAl";
        case 10: return "taitelDukler";
        case 11: return "govierAziz";
        case 12: return "oliemans";
        case 13: return "baxendellThompson";
        case 14: return "duklerKagan";
        case 15: return "fanBrill";
        case 16: return "shippen";
        case 17: return "salama";
        case 18: return "eaton";
        case 19: return "noslip";
        case 20: return "griffithWallis";
        case 21: return "tuffpSteady";
        case 22: return "xiao";
        case 23: return "dukler";
        default:
            if (c >= 100) return "user" + std::to_string(c - 100);
            return "unknown(" + std::to_string(c) + ")";
    }
}

label OneDNetwork::addPipe(const NetworkPipe& pipe)
{
    NetworkPipe p = pipe;
    p.from = nodeIndex(p.fromName);
    p.to = nodeIndex(p.toName);
    if (p.from == p.to) cfFatal("network: pipe '" + p.name + "' connects a node to itself");
    // A gas-lift valve is a point element: the port is its `diameter` and it has
    // no length to be positive about, so both numbers belong to the valve scope
    // below rather than to the pipe law's requirement here. A rod pump is a
    // point element too, and it has no bore of its own at all -- the barrel is
    // declared as rodPlungerDiameter -- so `diameter` and `length` are refused
    // there rather than required here.
    if (!pipeIsLiftValve(p) && !pipeIsRodPump(p) && !pipeIsSeparator(p)
        && (!(p.diameter > 0) || !(p.length > 0)))
        cfFatal("network: pipe '" + p.name + "' needs positive length and diameter");
    // 5.231 (H3): the separator row is a point element like the valve and the
    // plunger -- its three nodes ARE the geometry -- so a non-zero length,
    // bore or elevation would be a wall law the row never marches. Resolve the
    // gas outlet node here, next to the from/to resolution, and refuse a row
    // whose gas outlet is one of its own liquid ports.
    if (pipeIsSeparator(p))
    {
        if (p.length != 0.0 || p.diameter != 0.0 || p.elevation != 0.0)
            cfFatal("network: pipe '" + p.name
                    + "' is a separator row with a non-zero length, diameter or "
                      "elevation: the flash is a point element, its three nodes "
                      "are the whole geometry");
        p.sepGasNode = nodeIndex(p.sepGasNodeName);
        if (p.sepGasNode == p.from || p.sepGasNode == p.to)
            cfFatal("network: pipe '" + p.name
                    + "' separator gasNode is one of the row's own inlet or "
                      "liquid outlet: the two outlet streams need two nodes");
    }
    // 5.87: an axis offset is a statement about an annulus. A negative one is
    // the mirror image, but declared it is a typo, so it is refused rather than
    // silently flipped; and without dInner there is no bore to offset.
    if (p.eccentricity < 0)
        cfFatal("network: pipe '" + p.name
                + "' declares a negative eccentricity: an axis offset is a "
                  "distance");
    if (p.eccentricity > 0 && !pipeIsAnnulus(p))
        cfFatal("network: pipe '" + p.name
                + "' declares an eccentricity without an inner bore (dInner): "
                  "an axis offset needs an annulus to offset");
    // 5.88: the override names one of Beggs-Brill's three published holdup
    // laws. Index validity is checked first (a bogus index is a typo whatever
    // the network solves), then scope: the key means nothing on a single-phase
    // network, and nothing as regime 1 -- transition is the map's own
    // interpolation BETWEEN two laws, not a law a caller can order.
    if (p.flowPattern == 1)
        cfFatal("network: pipe '" + p.name
                + "' declares flowPattern 1 (transition): transition is not a "
                  "holdup law, it is the map's own interpolation between "
                  "segregated (0) and intermittent (2) across its L2..L3 band; "
                  "force one of the three published laws (0, 2, 3) or leave "
                  "the key out and let the map choose");
    if (p.flowPattern > 3)
        cfFatal("network: pipe '" + p.name
                + "' declares flowPattern " + std::to_string(p.flowPattern)
                + ": the published regimes are 0 segregated, 2 intermittent, "
                  "3 distributed (1 is the map's blend, refused above), and "
                  "leaving the key out asks the map");
    if (p.flowPattern < -1)
        cfFatal("network: pipe '" + p.name
                + "' declares a negative flowPattern: the only negative value "
                  "this key takes is -1, which is what an absent key means "
                  "(ask the map)");
    if (p.flowPattern >= 0 && !hasBlackOil)
        cfFatal("network: pipe '" + p.name
                + "' declares flowPattern " + std::to_string(p.flowPattern)
                + " on a single-phase network: the flow-pattern map is a "
                  "Beggs-Brill two-phase dispatch surface, a single-phase pipe "
                  "has no pattern to force");
    // 5.143 (G4): the alternative holdup laws replace the holdup block of
    // the Beggs-Brill gradient, so they price a marched black-oil two-phase
    // pipe and nothing else. They are ORTHOGONAL to the flow-pattern axes:
    // PIPESIM's BBOTD is Beggs-Brill Original holdup with the Taitel-Dukler
    // map, so neither `flowPattern` nor `flowPatternMap` is refused next to a
    // declared correlation. addPipe owns the scope rules.
    if (p.correlation != 0 && !hasBlackOil)
        cfFatal("network: pipe '" + p.name + "' declares correlation "
                + correlationName(p.correlation)
                + " on a single-phase network: the alternative holdup laws "
                  "(5.143, 5.155, 5.241, 5.242, 5.245, 5.247, 5.263-5.271) "
                  "replace the liquid holdup of the "
                  "two-phase march; this pipe has no two-phase holdup to "
                  "reprice");
    // The map axis is a second, independent dispatch surface. Only the maps
    // with a published standalone criterion are implemented; a caller asking
    // for another one is refused instead of silently falling back to BB.
    if (p.flowPatternMap < -1 || p.flowPatternMap > FLOW_MAP_GA)
        cfFatal("network: pipe '" + p.name + "' declares flowPatternMap "
                + std::to_string(p.flowPatternMap)
                + ": the implemented maps are beggsBrill (0), "
                  "taitelDukler (1), dunsRos (2), orkiszewski (3), eaton (4), "
                  "mukherjeeBrill (5) and govierAziz (6); -1 means absent");
    if (p.flowPatternMap >= 0 && !hasBlackOil)
        cfFatal("network: pipe '" + p.name + "' declares a flow-pattern map "
                "on a single-phase network: a map produces the regime a "
                "two-phase holdup dispatches on; this pipe has no regime");
    // The user device is a SERIES machine on a marched bore. A point
    // element (lift valve, rod plunger, separator) has no bore to carry
    // one, and an unresolvable library was already refused at parse; the
    // pointer check keeps the invariant local to addPipe.
    if (p.deviceOn)
    {
        if (pipeIsLiftValve(p) || pipeIsRodPump(p) || pipeIsSeparator(p))
            cfFatal("network: pipe '" + p.name
                    + "' declares a device on a point element: the user "
                      "machine is a series element on a pipe bore, not a "
                      "valve, plunger or separator row");
        if (!p.device)
            cfFatal("network: pipe '" + p.name
                    + "' declares a device whose library '" + p.deviceLibrary
                    + "' was never loaded: a declared machine must be "
                      "resolved at parse time");
        // The device ABI promises an absolute inlet state (pressure,
        // temperature, phase split). Only the marched rows carry one: the
        // constant-property law sees a bare pressure difference and would
        // have to invent the numbers the plug-in is handed, so the
        // declaration is refused rather than half-priced.
        if (!hasBlackOil && !hasPvtFluid)
            cfFatal("network: pipe '" + p.name
                    + "' declares a device on a constant-property network: "
                      "the user machine is priced on the marched inlet state "
                      "(blackoil or pvt fluid); this fill's row law has no "
                      "absolute state to hand it");
    }
    // 5.144 (G6): the steady thermal march is a MARCHED-pipe declaration -
    // black-oil or pvt-table. A constant-property single-phase pipe is
    // priced by an algebraic law with no march to carry a temperature, and
    // the wall term needs the stream's c_p and a wall to relax toward.
    if (p.thermalOn() && !hasBlackOil && !hasPvtFluid)
        cfFatal("network: pipe '" + p.name + "' declares thermal physics on "
                "a constant-property network: the steady temperature march "
                "(5.144) rides a marched pipe (blackoil or pvt fluid); this "
                "pipe's algebraic law has no march to carry a temperature");
    if (p.thermalOn() && hasPvtFluid && !hasBlackOil
        && !(pvtFluid.temperature > 0.0))
        cfFatal("network: pipe '" + p.name + "' declares thermal physics but "
                "the pvt fluid has no temperature: the march starts from the "
                "fluid's declared inlet temperature (5.144)");
    if (p.wallExchangeOn() && !(p.heatCapacity > 0.0))
        cfFatal("network: pipe '" + p.name + "' declares wall exchange "
                "without a positive heatCapacity: the stream relaxes toward "
                "the wall through m c_p dT/ds = U (T_wall - T)");
    if (p.wallExchangeOn() && p.wallModel == 0 && !(p.wallTemperature > 0.0))
        cfFatal("network: pipe '" + p.name + "' wall exchange with the "
                "constant wall model needs a positive wallTemperature");
    if (p.wallExchangeOn() && p.wallModel == 1
        && !(p.geothermalGradient > 0.0))
        cfFatal("network: pipe '" + p.name + "' wall exchange with the "
                "geothermal wall model needs a positive geothermalGradient");
    if (pipeIsAnnulus(p))
    {
        // 5.73's declaration scope: the annulus is a single-phase
        // Newtonian / power-law steady section. Everything else is refused
        // loudly rather than silently read as a circle.
        if (!(p.annulusInner > 0) || p.annulusInner >= p.diameter)
            cfFatal("network: pipe '" + p.name
                    + "' needs 0 < annulusInner < diameter");
        if (p.yieldStress > 0)
            cfFatal("network: pipe '" + p.name
                    + "' declares an annulus with a yield stress: the yielded "
                      "locus and wall stress are circular-geometry laws; the "
                      "annulus takes no threshold in this increment");
        if (p.coupledResistance > 0)
            cfFatal("network: pipe '" + p.name
                    + "' declares an annulus on a coupled edge: the partner "
                      "owns that edge's geometry");
        // 5.87 (C3 increment 2): the axis offset. It is a bore shape, so it is
        // only meaningful on an annulus, it must leave a gap (the two circles
        // may touch but not cross), and it is refused on a power-law fill
        // because the Fredrickson-Bird profile it replaces is concentric by
        // construction -- its zero-shear radius has no off-axis analogue here.
        if (p.eccentricity > 0)
        {
            if (p.flowIndex > 0)
                cfFatal("network: pipe '" + p.name
                        + "' declares an eccentric annulus with a power-law "
                          "index: the Fredrickson-Bird zero-shear integrals are "
                          "concentric by construction");
            const double maxEcc = 0.5*(p.diameter - p.annulusInner);
            if (p.eccentricity >= maxEcc)
                cfFatal("network: pipe '" + p.name
                        + "' declares an eccentricity " + msgNum(p.eccentricity)
                        + " m >= (diameter - annulusInner)/2 = " + msgNum(maxEcc)
                        + " m: the bores touch and the narrow gap pins the flow");
            double spread = 0;
            const double kg = eccentricAnnulusSectionIntegral
            (
                0.5*p.diameter, 0.5*p.annulusInner, p.eccentricity, spread
            );
            if (!(kg > 0))
                cfFatal("network: pipe '" + p.name
                        + "' failed to resolve its eccentric-annulus profile "
                          "(e/gap = " + msgNum(p.eccentricity/maxEcc)
                        + ", grid spread " + msgNum(spread)
                        + "): this increment refuses an eccentricity its "
                          "bipolar-coordinate grid cannot resolve");
            p.annulusEccK = kg;
        }
        if (p.flowIndex > 0)
        {
            annulusFbIntegrals(p, 1024, p.annulusLambda, p.annulusDimQ);
            // lambda and the integral are RADIUS-based: the walls sit at
            // 0.5 * annulusInner and 0.5 * diameter.
            if (!(p.annulusDimQ > 0)
                || !(p.annulusLambda > 0.5 * p.annulusInner)
                || !(p.annulusLambda < 0.5 * p.diameter))
                cfFatal("network: pipe '" + p.name
                        + "' failed to resolve its Fredrickson-Bird profile");
        }
    }
    if (pipeIsRect(p))
    {
        // 5.80's declaration scope: the rectangular duct is a single-phase
        // Newtonian steady section. Everything else is refused loudly rather
        // than silently read as a circle or an annulus.
        if (pipeIsAnnulus(p))
            cfFatal("network: pipe '" + p.name
                    + "' declares both a rectangular duct (ductHeight) and an "
                      "annulus (dInner): pick one bore shape");
        if (p.yieldStress > 0)
            cfFatal("network: pipe '" + p.name
                    + "' declares a rectangular duct with a yield stress: the "
                      "yielded locus and wall stress are circular-geometry "
                      "laws; the duct takes no threshold in this increment");
        if (p.flowIndex > 0)
            cfFatal("network: pipe '" + p.name
                    + "' declares a rectangular duct with a power-law index: "
                      "the 2D nonlinear cross-section profile is not resolved "
                      "in this increment");
        if (p.coupledResistance > 0)
            cfFatal("network: pipe '" + p.name
                    + "' declares a rectangular duct on a coupled edge: the "
                      "partner owns that edge's geometry");
        const double aspect = std::min(p.diameter, p.ductHeight)
                            / std::max(p.diameter, p.ductHeight);
        p.rectBracket = rectLaminarBracket(aspect);
        if (!(p.rectBracket > 0) || !(p.rectBracket <= 1.0))
            cfFatal("network: pipe '" + p.name
                    + "' failed to resolve its rectangular-duct laminar "
                      "profile");
    }
    // Gas-lift valve (5.89, D1 increment 3): the declaration is a valve, not a
    // pipe with a valve in it, so everything the pipe laws would otherwise read
    // is refused here rather than left in place unread. The three numbers the
    // closures actually consume are checked where they can be checked: R in
    // (0,1) because 1-R divides the force balance, kappa > 1 because the
    // critical ratio's exponent is 1/(k-1), Cd in (0,1] because it is a
    // recovery fraction, and a non-negative spring because St only ever pushes
    // the valve shut.
    if (pipeIsLiftValve(p))
    {
        if (!(p.diameter > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a gas-lift valve without a port: `diameter` is the "
                      "bore the lift gas passes through");
        if (p.length != 0)
            cfFatal("network: pipe '" + p.name
                    + "' is a gas-lift valve with a length: a valve is a point "
                      "element, its drop is the port's, not a bore's friction");
        if (p.elevation != 0)
            cfFatal("network: pipe '" + p.name
                    + "' is a gas-lift valve with an elevation: the force "
                      "balance reads the two node pressures directly");
        if (p.roughness > 0 || p.valveK > 0 || p.pumpHead > 0
            || p.pumpGasFraction > 0 || p.coupledResistance > 0
            || p.annulusInner > 0 || p.ductHeight > 0 || p.eccentricity > 0
            || p.flowIndex > 0 || p.consistency > 0 || p.yieldStress > 0
            || p.flowPattern >= 0 || p.rodPlungerDiameter > 0
            || p.correlation != 0 || p.thermalOn())
            cfFatal("network: pipe '" + p.name
                    + "' is a gas-lift valve that also declares a wall law, a "
                      "bore shape, a pump, a coupled edge, a flow-pattern "
                      "override, a holdup law or thermal physics: the valve's "
                      "rate comes from its bellows and its port and nothing "
                      "else prices it");
        if (!(p.liftAreaRatio > 0) || !(p.liftAreaRatio < 1))
            cfFatal("network: pipe '" + p.name
                    + "' has a lift-valve area ratio outside (0,1): R = Ap/Ab "
                      "is a port smaller than the bellows that senses it, and "
                      "the force balance divides by 1-R");
        if (p.liftSpringPressure < 0)
            cfFatal("network: pipe '" + p.name
                    + "' has a negative lift-valve spring pressure: the spring "
                      "only ever helps hold the valve shut");
        if (!(p.liftDischargeCoeff > 0) || !(p.liftDischargeCoeff <= 1))
            cfFatal("network: pipe '" + p.name
                    + "' has a lift-valve discharge coefficient outside (0,1]: "
                      "Cd recovers part of the ideal nozzle flux, it cannot "
                      "create more of it");
        if (!(p.liftKappa > 1))
            cfFatal("network: pipe '" + p.name
                    + "' has a lift-valve kappa <= 1: the isentropic nozzle "
                      "exponent k = cp/cv exceeds 1 for any real gas, and the "
                      "critical ratio (2/(k+1))^(k/(k-1)) is priced by k/(k-1)");
    }
    // Rod pump (5.90, D1 increment 4): the declaration is a pump, not a pipe
    // with a pump in it, so the bore, the length and the elevation the pipe
    // laws would otherwise read belong to the row and are refused here. The
    // seven numbers the card consumes are each checked where they divide: the
    // rod area divides the stretch, the stroke divides the efficiency, and a
    // string lighter than the fluid it hangs in would make the buoyed weight a
    // statement about flotation, not about rods -- that one is allowed and the
    // card says so, because the arithmetic does not care which is heavier.
    if (pipeIsRodPump(p))
    {
        if (p.length != 0)
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump with a length: the pump is a point "
                      "element, its lift is the columns above and below its "
                      "two ports, not a bore to march");
        if (p.diameter > 0)
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump with a diameter: the bore that matters "
                      "is the barrel's, declared as rodPlungerDiameter; a "
                      "pipe bore here would be read by nothing");
        if (p.elevation != 0)
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump with an elevation: the setting depth is "
                      "rodLength, and the two ports are at the same depth");
        if (p.roughness > 0 || p.valveK > 0 || p.pumpHead > 0
            || p.pumpRate > 0 || p.pumpStages > 1 || p.pumpSpeed != 1
            || p.pumpGasFraction > 0 || p.pumpIntakePressure > 0
            || p.coupledResistance > 0 || p.annulusInner > 0
            || p.ductHeight > 0 || p.eccentricity > 0 || p.flowIndex > 0
            || p.consistency > 0 || p.yieldStress > 0 || p.flowPattern >= 0
            || p.liftDomePressure > 0 || p.correlation != 0 || p.thermalOn())
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump that also declares a wall law, a bore "
                      "shape, a head-curve pump, a lift valve, a coupled edge, "
                      "a flow-pattern override, a holdup law or thermal "
                      "physics: the plunger's rate comes from its stroke and "
                      "its string and nothing else prices it");
        if (!(p.rodStrokeLength > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump without a stroke: rodStrokeLength is the "
                      "polished-rod travel the card is drawn against, and it "
                      "divides the volumetric efficiency");
        if (!(p.rodStrokesPerMinute > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump without a speed: rodStrokesPerMinute is "
                      "what turns the per-stroke card into a rate and a power");
        if (!(p.rodDiameter > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump without a rod: rodDiameter is the string "
                      "that carries the load, and its area divides the stretch");
        if (!(p.rodLength > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump without a setting depth: rodLength is "
                      "both the string that stretches and the column the "
                      "plunger holds up");
        if (!(p.rodYoungModulus > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump without a modulus: Hooke's law prices "
                      "the stroke the fluid load costs");
        if (!(p.rodDensity > 0))
            cfFatal("network: pipe '" + p.name
                    + "' is a rod pump with a non-positive rod density: the "
                      "string's weight in air is what the buoyancy subtracts "
                      "from");
        if (p.rodDiameter >= p.rodPlungerDiameter)
            cfFatal("network: pipe '" + p.name
                    + "' has a rod at least as wide as its plunger: the rod "
                      "passes through the barrel's bore, so A_r < A_p is what "
                      "leaves an annulus to sweep");
    }
    pipes.push_back(p);
    return static_cast<label>(pipes.size()) - 1;
}

double churchillFriction(double reynolds, double relativeRoughness)
{
    const double re = std::max(reynolds, 1e-12);
    const double a1 = std::pow(7.0 / re, 0.9) + 0.27 * relativeRoughness;
    if (a1 <= 0) cfFatal("churchillFriction: invalid Re/roughness combination");
    const double a = std::pow(2.457 * std::log(1.0 / a1), 16.0);
    const double b = std::pow(37530.0 / re, 16.0);
    return 8.0 * std::pow(std::pow(8.0 / re, 12.0) + std::pow(a + b, -1.5), 1.0 / 12.0);
}

namespace
{

/// Rod pump (5.90, D1 increment 4): the one row in this kernel whose rate is
/// not an answer. Every other pipe is a law Q(dp) the node solve reads; a
/// plunger moves A_p S_eff N because that is what the machine is set to, and
/// what it reports back is the pressure its two ports differ by. So the march
/// is skipped entirely, the row's `flowRate` is imposed in the declared
/// direction (which is why `dpTotal` reads negative while the pump lifts), and
/// the card is priced at the differential the network happened to hand the
/// plunger. Nothing is assumed about the column above the pump: `fluidLoad` is
/// A_p times the two node pressures, so the tubing's weight, its friction, the
/// wellhead backpressure, the annulus level and the casing pressure all arrive
/// already added up -- and the card's own `fluidLoadMax` is what that same
/// differential would be with none of them but a full wet string, which is the
/// difference a level shot reads.
///
/// The conductance this row offers Newton is the slope of that imposed rate,
/// and it is the stretch: a pump lifting against a heavier column travels a
/// shorter stroke, so dQ/d(dpTotal) is positive and small -- three to four
/// orders under the marched rows around it, which is what a positive-displacement
/// machine is. A stalled or unloaded pump has no slope at all, and keeps the
/// same 1e-12 floor the shut valve keeps: stiff enough to hold the Jacobian
/// open, loose enough not to pretend to be a pipe.
void solveRodPumpConstant(const NetworkPipe& pipe, const FluidProperties& fluid,
                          double dpTotal, PipeFlowResult& out)
{
    const RodPump pump{pipe.rodPlungerDiameter, pipe.rodStrokeLength,
                       pipe.rodStrokesPerMinute, pipe.rodDiameter,
                       pipe.rodLength, pipe.rodYoungModulus, pipe.rodDensity};
    // from is the intake, to is the tubing above the pump: the plunger works
    // against p(to) - p(from), the negation of the row's own dpTotal.
    const RodPumpCard card =
        rodPumpCardOfLoad(pump, fluid.rho, -dpTotal);

    out.name = pipe.name;
    out.regime = -1;
    out.dpTotal = dpTotal;
    out.dpFriction = 0.0;  // a point element has no wall to rub against
    out.dpPump = dpTotal;  // and the whole rise is the machine's
    out.flowRate = card.displacement;
    out.massRate = card.massRate;
    // The face velocity the barrel sweeps, referred to the bore that does the
    // sweeping -- not to `diameter`, which a pump row refuses.
    out.velocity = card.plungerArea > 0
                       ? card.displacement / card.plungerArea : 0.0;
    out.frictionFactor = 0.0; // no wall law is priced here

    out.card.state = static_cast<int>(card.state);
    out.card.plungerArea = card.plungerArea;
    out.card.rodArea = card.rodArea;
    out.card.rodWeightInAir = card.rodWeightInAir;
    out.card.buoyancy = card.buoyancy;
    out.card.rodWeightInFluid = card.rodWeightInFluid;
    out.card.fluidLoad = card.fluidLoad;
    out.card.fluidLoadMax = card.fluidLoadMax;
    out.card.upthrust = card.upthrust;
    out.card.maxLoad = card.maxLoad;
    out.card.minLoad = card.minLoad;
    out.card.downholeMaxLoad = card.downholeMaxLoad;
    out.card.downholeMinLoad = card.downholeMinLoad;
    out.card.counterbalance = card.counterbalance;
    out.card.stretch = card.stretch;
    out.card.stroke = card.stroke;
    out.card.effectiveStroke = card.effectiveStroke;
    out.card.efficiency = card.efficiency;
    out.card.displacement = card.displacement;
    out.card.massRate = card.massRate;
    out.card.workPerCycle = card.workPerCycle;
    out.card.hydraulicPower = card.hydraulicPower;

    const double h = std::max(1e-4 * std::abs(dpTotal), 1.0);
    const double qPlus = rodPumpCardOfLoad(pump, fluid.rho,
                                           -(dpTotal + h)).displacement;
    const double qMinus = rodPumpCardOfLoad(pump, fluid.rho,
                                            -(dpTotal - h)).displacement;
    const double c = (qMinus - qPlus) / (2.0 * h);
    out.conductance = (c > 0) ? c : 1e-12;
}

} // namespace

void solvePipeFlow(const NetworkPipe& pipe, const FluidProperties& fluid,
                   double dpTotal, PipeFlowResult& out)
{
    if (pipeIsLiftValve(pipe))
        cfFatal("solvePipeFlow: pipe '" + pipe.name + "' is a gas-lift valve on "
                "a constant-property fill: the nozzle is priced on the gas "
                "density at the valve's own upstream pressure");
    if (pipeIsRodPump(pipe))
    {
        solveRodPumpConstant(pipe, fluid, dpTotal, out);
        return;
    }
    double Hq = 0;
    const RawFlow r = equipmentFlow(pipe, fluid, dpTotal, Hq);
    out.name = pipe.name;
    out.dpTotal = dpTotal;
    // The pig's series drop is booked on the rate this row actually carries,
    // and taken OUT of the friction account so the row closes:
    // dpTotal = rho g dz + dpFriction + dpPig (dpPig 0 on every plain row,
    // where this line is the original statement bit for bit).
    if (pipe.pigOn)
    {
        out.dpPig = pigDropPa(pipe, std::abs(r.velocity) * pipeArea(pipe),
                              fluid.rho);
        out.pigUpstreamDensity = fluid.rho;
    }
    out.dpFriction = dpTotal - rowGravityDensity(pipe, fluid) * kGravity * pipe.elevation
                   - out.dpPig;
    out.dpValve = pipe.valveK * fluid.rho * std::abs(r.velocity) * r.velocity
                / 2.0;
    out.dpPump = -fluid.rho * kGravity * Hq;
    out.velocity = r.velocity;
    out.flowRate = r.velocity * pipeArea(pipe);
    // 5.463 (D1): the completion series drops on this row, priced on the
    // solved magnitude. Zero on every row that did not declare one.
    {
        const double qAbs = std::abs(out.flowRate);
        double dev = 0.0;
        if (pipe.icdOn) dev += icdDropPa(pipe, qAbs);
        if (pipe.perfOn) dev += perfDropPa(pipe, qAbs, fluid.rho);
        if (pipe.meterOn) dev += meterDropPa(pipe, qAbs, fluid.rho);
        out.dpDevice = dev;
    }
    // 5.191: the PCP's own share of that rise, reported on the rate this row
    // actually carries, so a checker can read dpPcp against (nV - q)/C itself.
    if (pipe.pcpOn)
        out.dpPcp = -fluid.rho * kGravity
                  * pcpHeadOf(pipe, out.flowRate, fluid.rho);
    // 5.192: the jet pump's own rise, its entrainment ratio and its state --
    // all read from the one JetRow the row law already priced.
    if (pipe.jetOn)
    {
        const JetRow jr = jetRowOf(pipe, out.flowRate, fluid.rho);
        out.dpJet = -fluid.rho * kGravity * jr.head;
        out.jetFlowRatio = jr.ratio;
        out.jetState = jr.state;
    }
    // 5.463 (D1): the ESP rise on its own slot, priced on the solved rate.
    if (pipe.espOn)
    {
        const EspRow er = espRowOf(pipe, out.flowRate, fluid.rho);
        out.dpEsp = -er.rise;
    }
    // 5.645 (G1): MAP/PGL piecewise table lift, priced on the solved rate.
    if (pipe.tableMachineOn)
        out.dpTableMachine = -tableLift(pipe, std::abs(out.flowRate));
    out.reynolds = r.reynolds;
    out.frictionFactor = r.friction;
    out.transition = yieldedTransitionOf(pipe, fluid, std::abs(out.flowRate));

    // conductance dQ/d(dpTotal). Two legs are priced on the solved point:
    //   (FD arm)     the original whole-row central-difference probe;
    //   (analytic arm) closed-form device/machine/completion/valve slope + a
    //                finite difference on the friction/march leg only.
    // The residual along the branch is
    //   g(q) = loss(q) + pig(q) + rho g dz - rho g H_machine(q) - espRise(q)
    //         - dpTotal,
    // so  d g / d q = loss' + pig' - rho g H_machine' - espRise'.
    // loss' = friction' + valve' + completion'; the analytic leg supplies
    // valve'/completion'/pig'/machine'/espRise', the FD leg supplies friction'.
    const double scale = std::max(std::abs(dpTotal),
                                  rowGravityDensity(pipe, fluid) * kGravity * std::abs(pipe.elevation));
    const double h = std::max(1e-6 * std::abs(out.dpFriction), 1e-7 * scale);
    // for a coupled element the slope of its own law is the exact bound; the
    // Hagen-Poiseuille limit of the pipe geometry is not its physics
    const double lam = pipe.coupledResistance > 0
                           ? 1.0 / pipe.coupledResistance
                           : laminarConductance(pipe, fluid);
    const double qAbs = std::abs(out.flowRate);

    // whole-row FD probe (default arm, audit slot conductanceFd)
    bool live_fd = false;
    if (h > 0)
    {
        double Hp, Hm;
        const RawFlow rp = equipmentFlow(pipe, fluid, dpTotal + h, Hp);
        const RawFlow rm = equipmentFlow(pipe, fluid, dpTotal - h, Hm);
        const double g = (rp.velocity - rm.velocity) * pipeArea(pipe) / (2.0 * h);
        live_fd = std::isfinite(g) && g > 0;
        out.conductanceFd = live_fd ? std::min(g, lam) : lam;
    }
    else
    {
        out.conductanceFd = lam;
    }

    // decoupled leg: friction/march FD + analytic device slope. The friction
    // step is taken on the solved rate, so a zero-drop closed loop still gets
    // a finite friction slope; the device leg is the closed-form contribution.
    const double hFr = std::max(1e-6 * qAbs, 1e-9);
    double fr_slope = 0.0;
    if (qAbs > 0.0)
    {
        const double fp = pipeFrictionPa(pipe, fluid, qAbs + hFr);
        const double fm = pipeFrictionPa(pipe, fluid, std::max(qAbs - hFr, 0.0));
        fr_slope = (fp - fm) / hFr; // one-sided at q=0, central otherwise
        if (qAbs > hFr)
        {
            const double fp2 = pipeFrictionPa(pipe, fluid, qAbs + hFr);
            const double fm2 = pipeFrictionPa(pipe, fluid, qAbs - hFr);
            fr_slope = (fp2 - fm2) / (2.0 * hFr);
        }
    }
    double dev_res = valveDropSlope(pipe, out.flowRate, fluid.rho)
                   + completionSeriesSlope(pipe, qAbs, fluid.rho)
                   + pigDropSlope(pipe, out.flowRate, fluid.rho)
                   - fluid.rho * kGravity * machineHeadSlope(
                         pipe, out.flowRate, fluid.rho);
    if (pipe.espOn)
    {
        const EspRow er = espRowOf(pipe, out.flowRate, fluid.rho);
        dev_res -= er.dRiseDq;
    }
    if (pipe.tableMachineOn)
        dev_res -= tableLiftSlope(pipe, qAbs);
    const double dgdq = fr_slope + dev_res;
    out.frSlopeDbg = fr_slope;
    out.devResDbg = dev_res;
    const bool live_an = std::isfinite(dgdq) && dgdq > 0.0;
    out.conductanceAnalytic = live_an ? std::min(1.0 / dgdq, lam) : lam;

    if (pipe.analyticDeriv)
    {
        // analytic leg prices no equipmentFlow: 0 row marches.
        out.conductance = out.conductanceAnalytic;
        out.conductanceFabricated = !live_an;
        out.floorHits = live_an ? 0 : 1;
        out.probeMarches = 0;
    }
    else
    {
        out.conductance = out.conductanceFd;
        out.conductanceFabricated = !live_fd;
        out.floorHits = live_fd ? 0 : 1;
        out.probeMarches = h > 0 ? 2 : 0;
    }
}

namespace
{

/// 5.231 (H3): the separator row's own statement, priced at the pressures the
/// Newton iterate currently holds. The connection chosen for this increment is
/// "one inlet node, two outlet edges" rather than "the separator as a node":
/// the arriving stream already sits at the inlet node, so flashing it there
/// needs no extra pressure unknown the dense Jacobian has no slot for, while
/// a stage node would be a fourth node the row's three declared ports must
/// then be re-derived from. The two outlets are near-equal by construction
/// (both are the stage minus dP), which is exactly what the two-node pipe
/// model cannot state and what makes this a row of its own.
///
/// The equality is not a penalty: the outlet node pressures are DERIVED
/// unknowns, p(outlet) := p(from) - dP, identities of the linear system, so
/// the solved upstream-downstream difference IS dP to machine precision and
/// the Newton matrix stays as well-conditioned as the marched rows alone (a
/// stiff penalty link was tried first and rejected: the conductance needed
/// for dp == dP swallows the node's own marched conductance and the matrix
/// goes numerically singular). dP enters the Jacobian through the chain rule
/// (dp_outlet/dp_from = 1): every row touching an outlet node contributes its
/// conductance to the inlet node's equation, which is what makes the inlet
/// pressure the unknown the whole outlet system solves against. The row books
/// no residual of its own: each edge carries the demand the lines impose at
/// the clamped pressure, the two demands sum to the arriving feed q_in, and
/// the flash prices that feed -- mass closes by separatorSolve's own
/// construction, volume closes because the edges ARE the line demands.
void separatorRowOf(const OneDNetwork& net, const NetworkPipe& pipe,
                    const std::vector<double>& pAll,
                    double qEdgeLiq, double qEdgeGas, PipeFlowResult& out)
{
    const double pIn = pAll[static_cast<std::size_t>(pipe.from)];
    const double pOut = pAll[static_cast<std::size_t>(pipe.to)];
    // §5.727 (SEPTH): a coupled thermal sweep hands the row the temperature of
    // the feed node it receives its stream from (5.400's thermalFromTemperature).
    // With no declared stage temperature the flash now prices the stage at that
    // arrived temperature instead of the fluid datum, so node T -> flash split ->
    // outlet enthalpy -> node T closes one loop. Uncoupled (0) keeps the datum,
    // bit for bit the previous behaviour.
    const double tStage = pipe.sepTemperature > 0.0
                            ? pipe.sepTemperature
                            : (pipe.thermalFromTemperature > 0.0
                                   ? pipe.thermalFromTemperature
                                   : net.blackOil.temperature);
    const double feed = qEdgeLiq + qEdgeGas;
    // Mid-Newton the iterate may transiently reverse the feed; the flash is
    // only asked for the report then (a positive stand-in keeps separatorSolve
    // quiet), while the booking stays exact. A genuinely feed-less solution is
    // refused after convergence.
    const double feedReport = feed > 1e-300 ? feed : 1e-300;

    // The one allocation function the point element already owns, called at
    // the stage pressure the network solved -- not a second flash model.
    const SeparatorSolution s = separatorSolve(net.blackOil, feedReport,
                                               pIn, tStage, pipe.sepEfficiency,
                                               pipe.sepDP);

    out = PipeFlowResult{};
    out.name = pipe.name;
    out.regime = -1;
    out.dpTotal = pIn - pOut;
    out.dpFriction = 0.0; // a point element has no wall to rub against
    out.flowRate = feed;  // the arriving q_in the flash saw
    out.massRate = s.feedMassRate;
    out.conductance = 0.0; // the row books nothing: its outlets are derived
    out.separatorState = 0;
    out.sepStagePressure = s.pressure;
    out.sepOutletPressure = s.outletPressure;
    out.sepRs = s.rs;
    out.sepBo = s.bo;
    out.sepBg = s.bg;
    out.sepGasLiberated = s.gasLiberated;
    out.sepFeedMassRate = s.feedMassRate;
    out.sepLiquidMassRate = s.liquidMassRate;
    out.sepGasMassRate = s.gasMassRate;
    out.sepEntrainedMassRate = s.entrainedMassRate;
    out.sepClosure = s.closure;
    out.sepLiquidRate = qEdgeLiq;
    out.sepGasEdgeRate = qEdgeGas;
    out.sepGasStdRate = s.gasLiberated * feedReport;
}

} // namespace

// 5.460 (K2): the black-oil state THIS row is priced with. With both overrides unset -
// which is every case that has ever run, since only the stream-property fixed point
// writes them - this returns a field-for-field copy of the network fluid, so the four
// two-phase call sites below change nothing but where the numbers come from.
pvt::BlackOilFluid OneDNetwork::effectiveBlackOil(const NetworkPipe& pipe) const
{
    pvt::BlackOilFluid f = blackOil;
    if (pipe.boGorOverride >= 0.0 || pipe.boWaterCutOverride >= 0.0)
        f = pvt::blackOilAtComposition(f, pipe.boGorOverride, pipe.boWaterCutOverride);
    // 5.459's temperature pricing is deliberately NOT applied here: that increment
    // registered the standard-state accounting as a non-change, and the march is the
    // object that walks the temperature. The row's fluid keeps the declared T.
    return f;
}

// 5.507 (NETCOMP): the compositional fluid THIS row is priced with. With no zone
// attached - every case that has ever run and every unrepriced row of a tracked case
// - this returns the network's own declared fluid by reference, so the pvt call
// sites below change nothing but which reference they read.
// 5.645 (G1): PGL pressure-dependent source table read. Strictly ascending
// pressure grid; the parse gate has already rejected any segment slope <= 0.
double OneDNetwork::pressureSourceRate(const PressureSource& ps, double p,
                                       double* dqdp) const
{
    const auto& P = ps.p;
    const auto& Q = ps.q;
    if (P.size() < 2) { if (dqdp) *dqdp = 0.0; return 0.0; }
    if (p <= P.front()) { if (dqdp) *dqdp = 0.0; return Q.front(); }
    if (p >= P.back()) { if (dqdp) *dqdp = 0.0; return Q.back(); }
    auto it = std::upper_bound(P.begin(), P.end(), p);
    const std::size_t i = static_cast<std::size_t>(it - P.begin()) - 1;
    const double slope = (Q[i + 1] - Q[i]) / (P[i + 1] - P[i]);
    if (dqdp) *dqdp = slope;
    return Q[i] + slope * (p - P[i]);
}

const PvtFluid& OneDNetwork::effectivePvtFluid(const NetworkPipe& pipe) const
{
    return pipe.pvtZone ? *pipe.pvtZone : pvtFluid;
}

// 5.462 (L1): single-pass hydraulic balance + conductance assembly, shared by
// solveSteadyNetwork (its Newton inner loop) and the monolithic coupled solver
// so both price rows from ONE law. `pv` are the free-node pressures indexed by
// pm.unk. Fills r (nFree) and j (nFree x nFree) and res.pipeFlows; returns the
// max |r|. This is the 5.461 evaluate lambda moved out verbatim -- no numeric
// order, rejection wording or branch was changed.
struct PressureMap
{
    std::vector<label> unk;       // per node; -1 if fixed pressure / derived
    std::vector<label> master;
    std::vector<double> derivedDrop;
    std::size_t nFree = 0;
};

template <typename Jac>
double evaluateHydraulic(const OneDNetwork& net,
                         const std::vector<double>& pv,
                         const PressureMap& pm,
                         double pInit,
                         const std::vector<double>& forcedRates,
                         SteadyNetworkResult& res,
                         std::vector<double>& r,
                         Jac& j,
                         bool withJacobian,
                         std::vector<double>* pAllOut = nullptr)
{
    const std::size_t n = net.nNodes();
    const std::vector<label>& unk = pm.unk;
    const std::vector<label>& master = pm.master;
    const std::vector<double>& derivedDrop = pm.derivedDrop;
    std::size_t nFree = 0;
    for (std::size_t i = 0; i < n; ++i) if (unk[i] >= 0) ++nFree;
        std::vector<double> pAll(n, pInit);
        for (std::size_t i = 0; i < n; ++i)
        {
            if (!std::isnan(net.nodePressureFixed[i]))
                pAll[i] = net.nodePressureFixed[i];
            else if (unk[i] >= 0)
                pAll[i] = pv[static_cast<std::size_t>(unk[i])];
        }
        // 5.231 (H3): the separator outlets, one level deep (masters are
        // never themselves derived -- refused above).
        for (std::size_t i = 0; i < n; ++i)
        {
            if (unk[i] < 0 && std::isnan(net.nodePressureFixed[i]))
                pAll[i] = pAll[static_cast<std::size_t>(master[i])]
                        - derivedDrop[i];
        }
        if (pAllOut) *pAllOut = pAll;
        r.assign(nFree, 0.0);
        if (withJacobian) detail::jacReset(j, nFree);

        double maxRes = 0;
        // 5.231 (H3): the marched rows book to the MASTER unknown -- a derived
        // outlet node's balance equation lives at its separator inlet, and
        // unk[master[.]] is exactly the chain rule dp_outlet/dp_inlet = 1 that
        // puts dP into the Jacobian. They also accumulate the net volume each
        // node hands to its lines, which is what the separator edges carry.
        std::vector<double> nodeTake(n, 0.0);
        std::vector<double> loneDiag(static_cast<std::size_t>(nFree), 0.0);
        std::vector<char> loneSeen(static_cast<std::size_t>(nFree), 0);
        // Live-edge connectivity: a fabricated slope may only be dropped from
        // a free node whose LIVE edges already reach a pinned node. A cluster
        // of live edges with no pinned anchor (e.g. two source wells joined to
        // a manifold whose only outlet pipe is still at dp=0 on the first
        // evaluate) would otherwise assemble a pure floating Laplacian and
        // the dense solve aborts "singular Newton matrix". Union-find over
        // live edges decides, per fabricated edge, whether its cap must stay.
        std::vector<label> uf(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i)
            uf[i] = static_cast<label>(i);
        auto ufFind = [&uf](label x) {
            while (uf[static_cast<std::size_t>(x)] != x)
            {
                uf[static_cast<std::size_t>(x)] =
                    uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(x)])];
                x = uf[static_cast<std::size_t>(x)];
            }
            return x;
        };
        struct FabEdge { label a, b, na, nb; double c; };
        std::vector<FabEdge> fabEdges;
        // 5.246: an edge whose from-node is pinned (a < 0) feeds the free
        // to-node's row as dR_b/dp_b = -c, so it MUST land on j[b][b]. An
        // earlier revision kept only the first such edge per row (the
        // loneDiag guard) to leave rows "bit-identical"; a free node between
        // two pinned neighbours then carried half its stiffness, which the
        // damped Newton absorbed on linear bores but could not on a
        // quadratic valve law (K=20 settled into a 25001/25501 Pa limit
        // cycle and reported NOT converged at 100 iterations).
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            if (pipe.separatorOn) continue;
            // 5.246 (P0): a control valve's duty is a RATE, so its edge is
            // a constant demand on the node rows - no march, no derivative.
            // A shut check valve is the same element as a shut block. An
            // OPEN check valve is a plain bore and falls through below.
            const double pFromV =
                pAll[static_cast<std::size_t>(pipe.from)];
            const double pToV = pAll[static_cast<std::size_t>(pipe.to)];
            const bool valveShut = pipe.blockValve || pipe.checkShut
                || (pipe.checkValve && pFromV < pToV);
            if (!std::isnan(pipe.fcvFlow) || valveShut)
            {
                const double qv = valveShut ? 0.0 : pipe.fcvFlow;
                PipeFlowResult vfr;
                vfr.flowRate = qv;
                vfr.conductance = 0.0;
                if (withJacobian)
                {
                    vfr.marchOutletPressure = pToV;
                    res.pipeFlows[k] = vfr;
                }
                nodeTake[static_cast<std::size_t>(pipe.from)] += qv;
                nodeTake[static_cast<std::size_t>(pipe.to)] -= qv;
                const label a = unk[static_cast<std::size_t>(
                    master[static_cast<std::size_t>(pipe.from)])];
                const label b = unk[static_cast<std::size_t>(
                    master[static_cast<std::size_t>(pipe.to)])];
                if (a >= 0) r[static_cast<std::size_t>(a)] -= qv;
                if (b >= 0) r[static_cast<std::size_t>(b)] += qv;
                continue;
            }
            PipeFlowResult fr;
            if (net.hasBlackOil)
            {
                solvePipeFlowTwoPhase(pipe, net.effectiveBlackOil(pipe),
                                      pAll[static_cast<std::size_t>(pipe.from)],
                                      pAll[static_cast<std::size_t>(pipe.to)], fr,
                                      net.sigmaOfP ? &net.sigmaOfP : nullptr,
                                  forcedRates[k]);
            }
            else if (net.hasPvtFluid)
            {
                // 5.507 (NETCOMP): the row's own zone fluid when composition
                // tracking attached one, the network fluid bit for bit otherwise.
                solvePipeFlowPvt(pipe, net.effectivePvtFluid(pipe),
                                 pAll[static_cast<std::size_t>(pipe.from)],
                                 pAll[static_cast<std::size_t>(pipe.to)], fr);
            }
            else
            {
                solvePipeFlow(pipe, net.fluid,
                              pAll[static_cast<std::size_t>(pipe.from)]
                            - pAll[static_cast<std::size_t>(pipe.to)], fr);
            }
            if (withJacobian) res.pipeFlows[k] = fr;
            nodeTake[static_cast<std::size_t>(pipe.from)] += fr.flowRate;
            nodeTake[static_cast<std::size_t>(pipe.to)] -= fr.flowRate;
            const label a = unk[static_cast<std::size_t>(
                master[static_cast<std::size_t>(pipe.from)])];
            const label b = unk[static_cast<std::size_t>(
                master[static_cast<std::size_t>(pipe.to)])];
            // R_a -= Q ; R_b += Q
            if (a >= 0) r[static_cast<std::size_t>(a)] -= fr.flowRate;
            if (b >= 0) r[static_cast<std::size_t>(b)] += fr.flowRate;
            if (withJacobian)
            {
                const double c = fr.conductance;
                if (!fr.conductanceFabricated)
                {
                    // A REAL slope is the row's own derivative: full assembly.
                    if (a >= 0)
                    {
                        j[a][a] -= c;
                        if (b >= 0) { j[a][b] += c; j[b][a] += c; j[b][b] -= c; }
                    }
                    else if (b >= 0) j[b][b] -= c;
                    const label ra = ufFind(
                        master[static_cast<std::size_t>(pipe.from)]);
                    const label rb = ufFind(
                        master[static_cast<std::size_t>(pipe.to)]);
                    if (ra != rb) uf[static_cast<std::size_t>(ra)] = rb;
                }
                else
                {
                    // A FABRICATED slope (dead Bingham branch, laminar floor
                    // at dp=0) is NOT a derivative of the residual -- the
                    // stuck row's Q is identically 0. It is deferred: kept
                    // only where the live component has no pinned anchor
                    // (below), or as the first-one-only fallback for a row
                    // left empty. Adding it to a row that already carries
                    // real stiffness halves the Newton step on the live
                    // linear bore and the node settles a residual-sized gap
                    // away from its pinned neighbour (HoldDown printed
                    // Q 3.6e-17 instead of the published exact 0).
                    fabEdges.push_back({a, b,
                        master[static_cast<std::size_t>(pipe.from)],
                        master[static_cast<std::size_t>(pipe.to)], c});
                    if (a >= 0 && !loneSeen[a])
                    { loneDiag[a] = c; loneSeen[a] = 1; }
                    if (b >= 0 && !loneSeen[b])
                    { loneDiag[b] = c; loneSeen[b] = 1; }
                }
            }
        }
        if (withJacobian)
        {
            // Restore the fabricated caps ONLY on live components with no
            // pinned anchor: such a cluster (two source wells joined to a
            // manifold whose outlet pipe is still at dp=0 on the first
            // evaluate) would otherwise assemble a pure floating Laplacian
            // and the dense solve aborts "singular Newton matrix". Where a
            // live path to a pinned node exists, the cap stays out so the
            // Newton step is the exact derivative of the residual.
            std::vector<char> anchored(static_cast<std::size_t>(n), 0);
            for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i)
                if (!std::isnan(net.nodePressureFixed[i]))
                    anchored[static_cast<std::size_t>(ufFind(
                        master[i]))] = 1;
            for (const FabEdge& e : fabEdges)
            {
                // Only the unanchored side keeps the cap, and it keeps the
                // HISTORICAL assembly shape (full 2x2 for a free from-node,
                // diagonal-only toward a pinned to-node) so the early Newton
                // trajectory of a floating cluster is unchanged. The
                // pinned-from fabricated fallback stays the first-one-only
                // loneDiag registered above.
                if (e.a >= 0 && !anchored[static_cast<std::size_t>(
                        ufFind(e.na))])
                {
                    j[static_cast<std::size_t>(e.a)][static_cast<std::size_t>(e.a)] -= e.c;
                    if (e.b >= 0)
                    {
                        j[static_cast<std::size_t>(e.a)][static_cast<std::size_t>(e.b)] += e.c;
                        j[static_cast<std::size_t>(e.b)][static_cast<std::size_t>(e.a)] += e.c;
                        j[static_cast<std::size_t>(e.b)][static_cast<std::size_t>(e.b)] -= e.c;
                    }
                }
            }
        }
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            if (!pipe.separatorOn) continue;
            // 5.231 (H3): the row books no residual of its own -- its outlet
            // pressures are derived identities and the edge flows ARE the line
            // demands at those pressures. It states the flash of the arriving
            // feed for the report (and for the feed rejection below).
            PipeFlowResult fr;
            separatorRowOf(net, pipe, pAll,
                           nodeTake[static_cast<std::size_t>(pipe.to)],
                           nodeTake[static_cast<std::size_t>(pipe.sepGasNode)],
                           fr);
            if (withJacobian) res.pipeFlows[k] = fr;
        }
        // Increment 6: the leak orifice drains mass at the pipe's to-node.
        // The orifice rate Q = Cd * A * sqrt(2 rho dp) with dp = p_to - 101325
        // is subtracted from the to-node's balance (a demand); the pressure
        // derivative folds into the diagonal so the Newton sees the leak as a
        // live pressure-dependent sink. Constant-property fluid only: the
        // black-oil and pvt fills carry their own density per segment and the
        // lumped orifice formula would have to pick a phase, which is out of
        // scope for this increment.
        if (!net.hasBlackOil && !net.hasPvtFluid)
        {
            for (std::size_t k = 0; k < net.pipes.size(); ++k)
            {
                const NetworkPipe& pipe = net.pipes[k];
                if (!pipe.leakOn) continue;
                const double pNode = pAll[static_cast<std::size_t>(pipe.to)];
                const double dp = pNode - 101325.0;
                if (dp <= 0.0) continue;
                const double aLeak = 0.25 * M_PI * pipe.leakDiameter
                                   * pipe.leakDiameter;
                const double qLeak = pipe.leakDischargeCoeff * aLeak
                    * std::sqrt(2.0 * net.fluid.rho * dp);
                const label b = unk[static_cast<std::size_t>(
                    master[static_cast<std::size_t>(pipe.to)])];
                if (b >= 0)
                {
                    r[static_cast<std::size_t>(b)] -= qLeak;
                    if (withJacobian)
                    {
                        const double dqdp = pipe.leakDischargeCoeff * aLeak
                            * net.fluid.rho
                            / std::sqrt(2.0 * net.fluid.rho * dp);
                        j[static_cast<std::size_t>(b)]
                         [static_cast<std::size_t>(b)] -= dqdp;
                    }
                }
            }
        }
        for (std::size_t i = 0; i < n; ++i)
        {
            if (unk[i] >= 0) r[static_cast<std::size_t>(unk[i])] += net.nodeExternalRate[i];
        }
        // 5.645 (G1): pressure-dependent nodal injection from the PGL table.
        // Residual sign matches sources{} (+ injection); the Jacobian adds
        // dq/dp on the node diagonal.
        for (const auto& ps : net.pressureSources)
        {
            const std::size_t kNode = static_cast<std::size_t>(ps.node);
            if (ps.node < 0 || kNode >= n) continue;
            double dqdp = 0.0;
            const double qs = net.pressureSourceRate(ps, pAll[kNode], &dqdp);
            const label b = unk[kNode];
            if (b >= 0)
            {
                r[static_cast<std::size_t>(b)] += qs;
                if (withJacobian)
                    j[static_cast<std::size_t>(b)][static_cast<std::size_t>(b)] += dqdp;
            }
        }
        if (withJacobian)
        {
            for (std::size_t i = 0; i < static_cast<std::size_t>(nFree); ++i)
                if (j[i][i] == 0.0 && loneSeen[i]) j[i][i] -= loneDiag[i];
        }
        for (double v : r) maxRes = std::max(maxRes, std::abs(v));
        return maxRes;
}

// 5.477 (HX2P): the steady post-pass lives after the pvt march it calls
// (marchPvtPipe is defined later in this file).
void applyHxTwoPassSteady(const OneDNetwork& net, SteadyNetworkResult& res);

template <typename Jac>
SteadyNetworkResult solveSteadyNetworkImpl(const OneDNetwork& net,
                                           const SteadyControls& ctl)
{
    SteadyNetworkResult res;
    const std::size_t n = net.nNodes();
    res.nodePressure.assign(n, 0.0);
    res.pipeFlows.resize(net.pipes.size());
    // 5.243: rates the mixed (flow-driven) fallback pinned; NaN on every
    // pipe the pressure Newton itself resolved
    std::vector<double> forcedRates(net.pipes.size(),
        std::numeric_limits<double>::quiet_NaN());

    // 5.231 (H3): the separator row's outlet nodes are DERIVED, not unknowns:
    // p(outlet) := p(inlet) - dP is an identity of the linear system, so the
    // solved upstream-downstream difference IS dP to machine precision while
    // the Newton matrix stays as well-conditioned as the marched rows alone.
    // The chain rule (dp_outlet/dp_inlet = 1) is what puts dP into the
    // Jacobian: every row touching an outlet node contributes its conductance
    // to the inlet node's equation. A node may be derived by one row only,
    // cannot be fixed-pressure, cannot carry an external rate (it has no
    // balance equation to receive it) and cannot itself feed a separator.
    std::vector<label> master(n);
    std::vector<double> derivedDrop(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) master[i] = static_cast<label>(i);
    for (const NetworkPipe& pipe : net.pipes)
    {
        if (!pipe.separatorOn) continue;
        const label ports[2] = {pipe.to, pipe.sepGasNode};
        for (const label port : ports)
        {
            const std::size_t i = static_cast<std::size_t>(port);
            if (!std::isnan(net.nodePressureFixed[i]))
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node is declared with a fixed pressure:"
                          " the row derives it from the inlet minus dP");
            if (net.nodeExternalRate[i] != 0.0)
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node carries an external rate: a derived"
                          " node has no balance equation to receive it");
            if (master[i] != static_cast<label>(i))
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node is already derived by another"
                          " separator row");
            master[i] = pipe.from;
            derivedDrop[i] = pipe.sepDP;
        }
        if (master[static_cast<std::size_t>(pipe.from)] != pipe.from)
            cfFatal("steadyNetwork: separator row '" + pipe.name
                    + "' inlet node is itself a derived outlet: chained"
                      " separators are not this increment's scope");
    }

    // unknown node pressures
    std::vector<label> unk(n, -1);
    std::size_t nFree = 0;
    double pSum = 0;
    std::size_t nFixed = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (std::isnan(net.nodePressureFixed[i])
            && master[i] == static_cast<label>(i))
            unk[i] = static_cast<label>(nFree++);
        else if (!std::isnan(net.nodePressureFixed[i]))
            { pSum += net.nodePressureFixed[i]; ++nFixed; }
    }
    if (nFixed == 0 && nFree > 0)
        cfFatal("steadyNetwork: no fixed-pressure node (no reference)");
    const double pInit = nFixed ? pSum / static_cast<double>(nFixed) : 0.0;
    PressureMap pm;
    pm.unk = unk;
    pm.master = master;
    pm.derivedDrop = derivedDrop;
    pm.nFree = nFree;
    // 5.400 (G6f): an offered starting field wins for the free nodes; `pInit`
    // itself stays the mean of the fixed pressures, so the residual scaling and
    // every published iteration count of an unseeded case are untouched.
    const bool seeded = ctl.pressureSeed.size() == n;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!std::isnan(net.nodePressureFixed[i]))
        {
            res.nodePressure[i] = net.nodePressureFixed[i];
            continue;
        }
        const double s = seeded ? ctl.pressureSeed[i]
                                : std::numeric_limits<double>::quiet_NaN();
        res.nodePressure[i] = (!std::isnan(s) && s > 0.0) ? s : pInit;
    }

    // total injected rate = residual normalisation scale. A flow-control
    // valve (5.246) injects its stated rate as well, so the scale must see
    // it or a valve-only network would normalise on 1e-300.
    double totalIn = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (net.nodeExternalRate[i] > 0) totalIn += net.nodeExternalRate[i];
    }
    for (const NetworkPipe& pipe : net.pipes)
// 5.246: a valve's rate duty is a source of the same size
        if (!std::isnan(pipe.fcvFlow)) totalIn += std::abs(pipe.fcvFlow);
    for (const auto& ps : net.pressureSources)
        if (!ps.q.empty()) totalIn += std::abs(ps.q.back());
    double qScale = std::max(totalIn, 1e-300);

    // Newton on free-node pressures
    std::vector<double> p(nFree, pInit);
    for (std::size_t i = 0; i < n; ++i)
    {
        if (unk[i] >= 0) p[static_cast<std::size_t>(unk[i])] = res.nodePressure[i];
    }

    auto evaluate = [&](const std::vector<double>& pv,
                        std::vector<double>& r,
                        Jac& j,
                        bool withJacobian) -> double
    {
        return evaluateHydraulic(net, pv, pm, pInit, forcedRates,
                                 res, r, j, withJacobian);
    };

    std::vector<double> r;
    Jac j;
    double maxRes = evaluate(p, r, j, true);
    // 5.246: a valve network may carry no source at all, and then injection
    // sums to zero - normalising by 1e-300 turns 7e-18 Pa-scale noise into a
    // residual of 1e282. With no injection to set the scale, the lines
    // themselves do it; a network WITH injection is untouched.
    if (!(totalIn > 0.0))
    {
        double observed = 0.0;
        for (const PipeFlowResult& fr : res.pipeFlows)
            observed = std::max(observed, std::abs(fr.flowRate));
        qScale = std::max(observed, 1e-12);
    }
    res.residual = maxRes;
    res.relativeResidual = maxRes / qScale;

    int iter = 0;
    // 5.244: a residual that stops improving is a plateau, not a slow
    // descent. Twenty such steps mean the pressure Newton is drifting across
    // a static knee it cannot resolve - hand over to the flow-driven
    // fallback below instead of burning the remaining budget.
    double prevRes = res.relativeResidual;
    int stalled = 0;
    while (res.relativeResidual > ctl.tol && iter < ctl.maxIter)
    {
        if (nFree > 0)
        {
            std::vector<double> negR(r.size());
            for (std::size_t i = 0; i < r.size(); ++i) negR[i] = -r[i];
            detail::solveLinear(j, negR);
            const std::vector<double> pOld = p;
            // Globalization along the Newton ray. The two-phase law has a
            // static-head knee: below it the residual is a flat plateau
            // (Q = 0), so no strict decrease exists until the knee is
            // crossed. Accept equal-residual trials on the plateau - the
            // direction there consistently pushes the source node up and
            // the iterate climbs to the knee - but require strict decrease
            // once live. Trials leaving the physical domain (non-finite or
            // non-positive pressure) are skipped.
            bool moved = false;
            for (int step = 0; step < 16 && !moved; ++step)
            {
                const double t = step < 12 ? std::pow(0.5, step)
                                           : std::pow(2.0, step - 11);
                std::vector<double> pTry = pOld;
                bool feasible = true;
                for (std::size_t i = 0; i < nFree; ++i)
                {
                    pTry[i] += ctl.relax * negR[i] * t;
                    if (!(pTry[i] > 0.0) || !std::isfinite(pTry[i]))
                        feasible = false;
                }
                // 5.231 (H3): derived outlet nodes ride their inlet's trial
                // pressure minus dP -- keep THOSE positive too, or a trial
                // state would march a pipe at a non-positive pressure.
                for (std::size_t i = 0; i < n && feasible; ++i)
                {
                    if (unk[i] >= 0 || !std::isnan(net.nodePressureFixed[i]))
                        continue;
                    const double pu = pTry[static_cast<std::size_t>(
                        unk[static_cast<std::size_t>(master[i])])];
                    if (!(pu - derivedDrop[i] > 0.0)) feasible = false;
                }
                if (!feasible) continue;
                maxRes = evaluate(pTry, r, j, true);
                if (maxRes <= res.residual)
                {
                    p = pTry;
                    moved = true;
                }
            }
            if (!moved)
            {
                // trials overwrote r/j with the last rejected trial's
                // state; restore them for the point we keep
                p = pOld;
                maxRes = evaluate(p, r, j, true);
            }
            res.residual = maxRes;
            res.relativeResidual = maxRes / qScale;
            // A plateau is the dead zone: with every line pinned at Q = 0 the
            // residual is the SAME float however far the pressures drift -
            // strictly equal, not merely slow. The dead-band files grind 0.1%
            // per step for 91 steps and must keep their Newton, so only a
            // bit-for-bit repeat counts as a stall.
            if (res.relativeResidual > ctl.tol &&
                !(res.relativeResidual < prevRes * (1.0 - 1e-14)))
                ++stalled;
            else
                stalled = 0;
            prevRes = res.relativeResidual;
        }
        ++iter;
        if (stalled >= 20) break;
        if (nFree == 0) break;
    }
    res.iterations = iter;
    res.converged = res.relativeResidual <= ctl.tol;

    // Converged polish: the Newton loop stops as soon as the scaled residual
    // clears tol, which can leave a node balance a few ulp short of zero (a
    // serial ring's two arcs then differ at 1e-10 relative instead of the
    // published 1e-12, and a free node beside a stuck yield pipe settles a
    // residual-sized gap away from its pinned neighbour). One extra undamped
    // step on the converged Jacobian drives a linear neighbourhood to machine
    // zero. It is accepted only if it does not raise the residual, and it is
    // NOT counted as an iteration, so published iteration counts stand.
    if (res.converged && nFree > 0 && maxRes > 0.0)
    {
        std::vector<double> negR(r.size());
        for (std::size_t i = 0; i < r.size(); ++i) negR[i] = -r[i];
        detail::solveLinear(j, negR);
        std::vector<double> pTry = p;
        bool feasible = true;
        for (std::size_t i = 0; i < nFree && feasible; ++i)
        {
            pTry[i] += negR[i];
            if (!(pTry[i] > 0.0) || !std::isfinite(pTry[i])) feasible = false;
        }
        for (std::size_t i = 0; i < n && feasible; ++i)
        {
            if (unk[i] >= 0 || !std::isnan(net.nodePressureFixed[i])) continue;
            const double pu = pTry[static_cast<std::size_t>(
                unk[static_cast<std::size_t>(master[i])])];
            if (!(pu - derivedDrop[i] > 0.0)) feasible = false;
        }
        if (feasible)
        {
            const double resTry = evaluate(pTry, r, j, true);
            if (resTry <= maxRes)
            {
                p = pTry;
                maxRes = resTry;
                res.residual = maxRes;
                res.relativeResidual = maxRes / qScale;
            }
            else
            {
                maxRes = evaluate(p, r, j, true);
            }
        }
    }


    // 5.243: flow-driven fallback. The pressure Newton above prices every
    // line by INVERTING its rate. That is well posed on long lines and
    // catastrophically ill posed on short vertical ones: for a 5 m line at
    // 0.2 L/s the over-pressure that buys the source rate is a few
    // micro-pascals, five orders of magnitude below what tol 1e-10 can
    // resolve. The same network posed with the RATES as unknowns has no such
    // knee - a given q makes the march a forward problem - and per-node mass
    // conservation closes the system:
    //   R_node_i = (sum of incident signed rates - rate_i) / qScale
    //   R_line_k = ((p_from - p_to) - dP(q_k)) / pScale
    if (!res.converged && nFree > 0 && net.hasBlackOil)
    {
        std::vector<std::size_t> plain;
        bool supported = true;
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            if (pipe.separatorOn) continue;
            if (pipeIsLiftValve(pipe) || pipeIsAnnulus(pipe) || pipeIsRect(pipe))
            {
                supported = false;
                break;
            }
            // 5.246: a control valve carries a stated rate, not an unknown -
            // it is a constant demand on the node rows, exactly as in the
            // pressure Newton. A shut check valve is the same element.
            if (!std::isnan(pipe.fcvFlow) || pipe.blockValve || pipe.checkValve)
                continue;
            plain.push_back(k);
        }
        if (supported && !plain.empty())
        {
            const std::size_t np = plain.size();
            const std::size_t nz = nFree + np;
            const double pScale = std::max(pInit, 1.0);
            std::vector<double> z(nz, 0.0);
            for (std::size_t i = 0; i < nFree; ++i) z[i] = p[i];
            for (std::size_t j = 0; j < np; ++j)
                z[nFree + j] = res.pipeFlows[plain[j]].flowRate;
            double live = 0.0;
            for (std::size_t j = 0; j < np; ++j)
                live += std::abs(z[nFree + j]);
            if (!(live > 0.0))
            {
                // the pressure solve died flat: seed the lines with the
                // injected share, alternating direction so the graph is not
                // born with every edge parallel
                for (std::size_t j = 0; j < np; ++j)
                    z[nFree + j] = (j % 2 == 0 ? 1.0 : -1.0) * qScale
                                 / static_cast<double>(np);
            }

            auto evalMix = [&](const std::vector<double>& zz,
                               std::vector<double>& R) -> double
            {
                std::vector<double> pAll(n, pInit);
                for (std::size_t i = 0; i < n; ++i)
                {
                    if (!std::isnan(net.nodePressureFixed[i]))
                        pAll[i] = net.nodePressureFixed[i];
                    else if (unk[i] >= 0)
                        pAll[i] = zz[static_cast<std::size_t>(unk[i])];
                }
                for (std::size_t i = 0; i < n; ++i)
                    if (unk[i] < 0 && std::isnan(net.nodePressureFixed[i]))
                        pAll[i] = pAll[static_cast<std::size_t>(master[i])]
                                - derivedDrop[i];
                R.assign(nz, 0.0);
                for (std::size_t j = 0; j < np; ++j)
                {
                    const NetworkPipe& pipe = net.pipes[plain[j]];
                    const double qk = zz[nFree + j];
                    const double pf = pAll[static_cast<std::size_t>(pipe.from)];
                    const double pt = pAll[static_cast<std::size_t>(pipe.to)];
                    PipeFlowResult fr;
                    solvePipeFlowTwoPhase(pipe, net.effectiveBlackOil(pipe), pf, pt, fr,
                        net.sigmaOfP ? &net.sigmaOfP : nullptr, qk);
                    if (fr.choked)
                    {
                        R[nFree + j] = 1.0;
                        continue;
                    }
                    // the row's model drop includes the pig's series share
                    // and the user device's net resistance (both 0 on every
                    // plain row, bit for bit): the march prices friction +
                    // gravity, the pig prices its seal or gap, the device
                    // prices its curve
                    const double dpModel = (fr.flowRate >= 0.0
                        ? pf - fr.marchOutletPressure
                        : fr.marchOutletPressure - pt)
                        + fr.dpPig + fr.dpDevice;
                    R[nFree + j] = ((pf - pt) - dpModel) / pScale;
                    const label a = unk[static_cast<std::size_t>(
                        master[static_cast<std::size_t>(pipe.from)])];
                    const label b = unk[static_cast<std::size_t>(
                        master[static_cast<std::size_t>(pipe.to)])];
                    if (a >= 0)
                        R[static_cast<std::size_t>(a)] -= qk / qScale;
                    if (b >= 0)
                        R[static_cast<std::size_t>(b)] += qk / qScale;
                }
                // 5.246: valve edges pin their rate into the same rows
                for (const NetworkPipe& vp : net.pipes)
                {
                    const bool vShut = vp.blockValve || vp.checkShut
                        || (vp.checkValve
                            && pAll[static_cast<std::size_t>(vp.from)]
                               < pAll[static_cast<std::size_t>(vp.to)]);
                    if (std::isnan(vp.fcvFlow) && !vShut) continue;
                    const double qv = vShut ? 0.0 : vp.fcvFlow;
                    const label a = unk[static_cast<std::size_t>(
                        master[static_cast<std::size_t>(vp.from)])];
                    const label b = unk[static_cast<std::size_t>(
                        master[static_cast<std::size_t>(vp.to)])];
                    if (a >= 0) R[static_cast<std::size_t>(a)] -= qv / qScale;
                    if (b >= 0) R[static_cast<std::size_t>(b)] += qv / qScale;
                }
                for (std::size_t i = 0; i < n; ++i)
                    if (unk[i] >= 0)
                        R[static_cast<std::size_t>(unk[i])]
                            += net.nodeExternalRate[i] / qScale;
                double mx = 0.0;
                for (double v : R) mx = std::max(mx, std::abs(v));
                return mx;
            };

            std::vector<double> R0;
            double mixRes = evalMix(z, R0);
            int mixIter = 0;
            bool mixDone = mixRes <= ctl.tol;
            while (!mixDone && mixIter < 80)
            {
                std::vector<double> R;
                mixRes = evalMix(z, R);
                if (mixRes <= ctl.tol)
                {
                    mixDone = true;
                    break;
                }
                std::vector<std::vector<double>> J(nz,
                    std::vector<double>(nz, 0.0));
                for (std::size_t c = 0; c < nz; ++c)
                {
                    const double sc = c < nFree ? pScale : qScale;
                    const double hc = 1e-6 * std::max(std::abs(z[c]), 1e-3 * sc);
                    std::vector<double> zp = z;
                    zp[c] += hc;
                    std::vector<double> Rp;
                    evalMix(zp, Rp);
                    for (std::size_t r = 0; r < nz; ++r)
                        J[r][c] = (Rp[r] - R[r]) / hc;
                }
                std::vector<double> dz(nz);
                for (std::size_t r = 0; r < nz; ++r) dz[r] = -R[r];
                detail::solveDenseLinear(J, dz);
                double t = 1.0;
                bool stepped = false;
                for (int ls = 0; ls < 24 && !stepped; ++ls)
                {
                    std::vector<double> zt = z;
                    bool feasible = true;
                    for (std::size_t c = 0; c < nz; ++c)
                    {
                        zt[c] += t * dz[c];
                        if (c < nFree && !(zt[c] > 0.0)) feasible = false;
                    }
                    if (!feasible) { t *= 0.5; continue; }
                    std::vector<double> Rt;
                    const double rr = evalMix(zt, Rt);
                    if (rr < mixRes)
                    {
                        z = zt;
                        stepped = true;
                    }
                    else
                    {
                        t *= 0.5;
                    }
                }
                if (!stepped) break;
                ++mixIter;
            }
            {
                std::vector<double> Rchk;
                if (evalMix(z, Rchk) <= ctl.tol) mixDone = true;
            }
            if (mixDone)
            {
                for (std::size_t i = 0; i < n; ++i)
                    if (unk[i] >= 0)
                        p[static_cast<std::size_t>(unk[i])]
                            = z[static_cast<std::size_t>(unk[i])];
                for (std::size_t j = 0; j < np; ++j)
                    forcedRates[plain[j]] = z[nFree + j];
                res.converged = true;
                res.iterations = iter + mixIter;
                std::vector<double> Rf;
                res.relativeResidual = evalMix(z, Rf);
                res.residual = res.relativeResidual * qScale;
            }
        }
    }

    for (std::size_t i = 0; i < n; ++i)
    {
        if (unk[i] >= 0) res.nodePressure[i] = p[static_cast<std::size_t>(unk[i])];
    }
    // 5.231 (H3): the derived outlets report the pressure the identity gave
    // them, not the initial guess they were never solved for.
    for (std::size_t i = 0; i < n; ++i)
    {
        if (unk[i] < 0 && std::isnan(net.nodePressureFixed[i]))
            res.nodePressure[i] = res.nodePressure[
                static_cast<std::size_t>(master[i])] - derivedDrop[i];
    }
    // final pipe states at the converged pressures
    for (std::size_t k = 0; k < net.pipes.size(); ++k)
    {
        const NetworkPipe& pipe = net.pipes[k];
        if (pipe.separatorOn) continue; // 5.231: booked in the pass below,
                                        // once every node's conductance is final
        // 5.246 (P0): a valve reports its RATE DUTY and the drop it actually
        // holds (the node difference), not a bore law's answer. The bore is
        // still marched at that rate so the velocity / holdup / regime are
        // the ones the fluid really has on the edge.
        const double pF = res.nodePressure[static_cast<std::size_t>(pipe.from)];
        const double pT = res.nodePressure[static_cast<std::size_t>(pipe.to)];
        // 5.314 (TABLETOLERANCE): `tableTolerance off` makes the table's own
        // pressure limits the simulation's limits -- a converged pipe-end
        // state outside them is refused, not clamped. The march itself still
        // prices every segment through the clamped lookup (Newton iterates
        // wander); this is the honest post-solve guard on the FINAL state.
        // 5.525 (PVTZONE): the strict-table guard is the ROW's own fluid's
        // table limit when a zone fluid is attached; bit for bit the network
        // fluid on every unzoned row.
        const PvtFluid& strictFluid = net.effectivePvtFluid(pipe);
        if (net.hasPvtFluid && strictFluid.tableToleranceStrict &&
            !strictFluid.pressure.empty())
        {
            const double lo = strictFluid.pressure.front();
            const double hi = strictFluid.pressure.back();
            if (!(pF >= lo && pF <= hi))
                cfFatal("steadyNetwork: tableTolerance off, pipe " + pipe.name
                        + " inlet pressure " + std::to_string(pF)
                        + " outside pvt table [" + std::to_string(lo) + ", "
                        + std::to_string(hi) + "]");
            if (!(pT >= lo && pT <= hi))
                cfFatal("steadyNetwork: tableTolerance off, pipe " + pipe.name
                        + " outlet pressure " + std::to_string(pT)
                        + " outside pvt table [" + std::to_string(lo) + ", "
                        + std::to_string(hi) + "]");
        }
        const bool vShut = pipe.blockValve || pipe.checkShut
            || (pipe.checkValve && pF < pT);
        if (!std::isnan(pipe.fcvFlow) || vShut)
        {
            const double qv = vShut ? 0.0 : pipe.fcvFlow;
            PipeFlowResult& out = res.pipeFlows[k];
            if (net.hasBlackOil)
                solvePipeFlowTwoPhase(pipe, net.effectiveBlackOil(pipe), pF, pT, out,
                                      net.sigmaOfP ? &net.sigmaOfP : nullptr,
                                      qv);
            else if (net.hasPvtFluid)
                solvePipeFlowPvt(pipe, net.effectivePvtFluid(pipe), pF, pT, out);
            else
                solvePipeFlow(pipe, net.fluid, pF - pT, out);
            out.flowRate = qv;
            out.dpTotal = pF - pT;
            out.conductance = 0.0;
            continue;
        }
        if (net.hasBlackOil)
        {
            solvePipeFlowTwoPhase(pipe, net.effectiveBlackOil(pipe),
                                  res.nodePressure[static_cast<std::size_t>(pipe.from)],
                                  res.nodePressure[static_cast<std::size_t>(pipe.to)],
                                  res.pipeFlows[k],
                                  net.sigmaOfP ? &net.sigmaOfP : nullptr,
                                  forcedRates[k]);
        }
        else if (net.hasPvtFluid)
        {
            solvePipeFlowPvt(pipe, net.effectivePvtFluid(pipe),
                             res.nodePressure[static_cast<std::size_t>(pipe.from)],
                             res.nodePressure[static_cast<std::size_t>(pipe.to)],
                             res.pipeFlows[k]);
        }
        else
        {
            solvePipeFlow(pipe, net.fluid,
                          res.nodePressure[static_cast<std::size_t>(pipe.from)]
                        - res.nodePressure[static_cast<std::size_t>(pipe.to)],
                          res.pipeFlows[k]);
        }
    }
    // 5.231 (H3): the separator rows at the converged pressures, and the
    // increment's own rejection: a row whose inlet node delivered nothing has
    // no feed to flash.
    {
        std::vector<double> nodeTake(n, 0.0);
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            if (pipe.separatorOn) continue;
            nodeTake[static_cast<std::size_t>(pipe.from)]
                += res.pipeFlows[k].flowRate;
            nodeTake[static_cast<std::size_t>(pipe.to)]
                -= res.pipeFlows[k].flowRate;
        }
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            if (!pipe.separatorOn) continue;
            separatorRowOf(net, pipe, res.nodePressure,
                           nodeTake[static_cast<std::size_t>(pipe.to)],
                           nodeTake[static_cast<std::size_t>(pipe.sepGasNode)],
                           res.pipeFlows[k]);
            if (res.converged && !(res.pipeFlows[k].flowRate > 0.0))
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' solved with no feed rate (q_in <= 0): the inlet"
                          " node delivers nothing for the flash to split");
        }
    }
    // 5.674 (K2): publish which linear path this solve used and how many
    // nonzeros its Jacobian carried, so a ledger can read sparsity directly.
    if (nFree > 0)
    {
        const bool sparse = std::is_same<Jac, detail::SparseJac>::value;
        res.newtonSolver = sparse ? "sparse" : "dense";
        res.jacobianNnz = detail::jacNnz(j);
    }
    // 5.477 (HX2P): fold the two-pass exchanger's duty into the two streams'
    // passive thermal marches (inert unless hxTwoPass{} is declared).
    if (net.hxTwoPass.declared) applyHxTwoPassSteady(net, res);
    return res;
}

SteadyNetworkResult solveSteadyNetwork(const OneDNetwork& net,
                                       const SteadyControls& ctl)
{
    // 5.674 (K2) / 5.711: row-sparse Newton is the DEFAULT path; the same
    // assembled Jacobian goes through map-backed rows with the same
    // equilibration and partial pivoting, never allocating a dense N x N
    // matrix. `solve { sparseNewton false; }` opts back into DenseSolve.h.
    if (ctl.sparseNewton)
        return solveSteadyNetworkImpl<detail::SparseJac>(net, ctl);
    return solveSteadyNetworkImpl<std::vector<std::vector<double>>>(net, ctl);
}

// §5.727 (SEPTH): one separator row's enthalpy split, shared by every coupled
// thermal sweep (picard / implicit / monolithic). A separator is an enthalpy
// splitter, not a mixing node: both outlet streams leave at the stage
// temperature -- the declared sepTemperature, otherwise the arriving feed node's
// temperature -- carrying the flash's own liquid / gas mass split. Returns false
// when the row carries no heat capacity and the block declares no reference one,
// so the caller reports the missing cp exactly as it does for a line.
struct SeparatorEnthalpySplit
{
    double tStage = 0.0;
    double liqMass = 0.0;
    double gasMass = 0.0;
};

inline bool separatorEnthalpySplit(const NetworkPipe& pipe,
                                   const PipeFlowResult& fr,
                                   double tFeedNode,
                                   double referenceCp,
                                   double& cpOut,
                                   SeparatorEnthalpySplit& out)
{
    out.tStage = pipe.sepTemperature > 0.0 ? pipe.sepTemperature : tFeedNode;
    out.liqMass = fr.sepLiquidMassRate > 0.0 ? fr.sepLiquidMassRate : 0.0;
    out.gasMass = fr.sepGasMassRate > 0.0 ? fr.sepGasMassRate : 0.0;
    cpOut = pipe.heatCapacity > 0.0 ? pipe.heatCapacity : referenceCp;
    return cpOut > 0.0;
}

// 5.400 (G6f): the steady pressure-temperature solve, one loop around the
// hydraulic Newton above. Nothing here is reachable unless the case turned
// `thermalCoupling{}` on, so `solveSteadyNetwork` keeps answering every
// existing case exactly as it did.
//
// One sweep:
//   * each pipe is handed the temperature of BOTH its ends, and marches from
//     the one its flow enters (see the pvt / black-oil march, where the pair
//     replaces the single stream datum);
//   * the hydraulic Newton then prices rho/mu at that entered state wherever
//     the fluid can read a temperature at all -- the 5.194 switch on a live
//     PVT fluid. A fluid that cannot (a one-temperature table, the isothermal
//     black-oil layer, constant properties) still propagates and mixes its
//     temperature field; it simply cannot move dp, and `dpMoved` says so
//     instead of the report implying otherwise;
//   * every free node closes a stream-weighted energy balance over the streams
//     arriving there: T = sum(m_i cp_i T_i) / sum(m_i cp_i). Fixed-temperature
//     nodes are Dirichlet (a heater, a manifold on temperature control).
// Sweeps repeat until the biggest node move is under tolerance.
SteadyThermalCoupledReport
solveSteadyNetworkCoupledThermal(const OneDNetwork& net,
                                 const SteadyControls& ctl)
{
    const SteadyThermalCoupling& tc = net.thermalCoupling;
    const std::size_t n = net.nNodes();
    const std::size_t np = net.pipes.size();
    SteadyThermalCoupledReport rep;
    rep.nodeTemperature.assign(n, 0.0);
    rep.nodeOrigin.assign(n, 2);
    rep.pipeInlet.assign(np, 0.0);
    rep.pipeOutlet.assign(np, 0.0);
    rep.pipeMassRate.assign(np, 0.0);
    rep.pipeHeatCapacity.assign(np, 0.0);
    rep.referenceHeatCapacity = tc.referenceHeatCapacity;

    if (!(tc.maxSweeps >= 1))
        cfFatal("steadyNetwork: thermalCoupling maxSweeps must be at least 1");
    if (!(tc.tolerance > 0.0))
        cfFatal("steadyNetwork: thermalCoupling tolerance is a kelvin move: "
                "give a positive number, not a ceiling of zero");
    if (!(tc.underRelaxation > 0.0 && tc.underRelaxation <= 1.0))
        cfFatal("steadyNetwork: thermalCoupling underRelaxation outside "
                "(0, 1]: it is a blend factor, not a step size");

    // The node field's datum: a declared node temperature wins; a network
    // without one starts at the stream temperature the march already carried,
    // so an all-uncoupled-looking case seeds where the passive march priced.
    const double datum = net.hasBlackOil ? net.blackOil.temperature
                        : net.hasPvtFluid ? net.pvtFluid.temperature : 0.0;
    std::vector<char> nodeFixed(static_cast<std::size_t>(n), 0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const bool has = i < net.nodeTemperatureFixed.size()
            && !std::isnan(net.nodeTemperatureFixed[i]);
        nodeFixed[i] = has ? 1 : 0;
        rep.nodeTemperature[i] = has ? net.nodeTemperatureFixed[i] : datum;
        rep.nodeOrigin[i] = has ? 0 : 2;
    }
    // The single-datum hydraulic answer, for the `dpMoved` statement: the same
    // network solved with no end temperatures at all.
    const SteadyNetworkResult passive = solveSteadyNetwork(net, ctl);
    rep.passiveNodePressure = passive.nodePressure;
    rep.passivePipeFlow.resize(np);
    for (std::size_t k = 0; k < np; ++k)
        rep.passivePipeFlow[k] = passive.pipeFlows[k].flowRate;

    // 5.400: the sweep's Newton starts where the last sweep landed. The first
    // sweep still climbs from the case's own datum, so an uncoupled case --
    // which never reaches this function -- keeps its published iteration count.
    SteadyControls seeded = ctl;
    for (int sweep = 1; sweep <= tc.maxSweeps; ++sweep)
    {
        OneDNetwork work = net;
        for (NetworkPipe& pipe : work.pipes)
        {
            pipe.thermalFromTemperature
                = rep.nodeTemperature[static_cast<std::size_t>(pipe.from)];
            pipe.thermalToTemperature
                = rep.nodeTemperature[static_cast<std::size_t>(pipe.to)];
        }
        SteadyNetworkResult res = solveSteadyNetwork(work, seeded);
        seeded.pressureSeed = res.nodePressure;

        // Close the energy balance on the state this sweep produced.
        std::vector<double> acc(static_cast<std::size_t>(n), 0.0);
        std::vector<double> wgt(static_cast<std::size_t>(n), 0.0);
        std::vector<char> cpMissing(static_cast<std::size_t>(n), 0);
        for (std::size_t k = 0; k < np; ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            const PipeFlowResult& fr = res.pipeFlows[k];
            if (pipe.separatorOn)
            {
                // §5.727 (SEPTH): the separator row splits the feed enthalpy
                // between its two outlets at the stage temperature; it books no
                // node mixing of its own (the feed leaves at its inlet node, the
                // liquid and gas streams enter the two derived outlet nodes).
                const double tFeed = rep.nodeTemperature[static_cast<std::size_t>(pipe.from)];
                double cpSep = 0.0;
                SeparatorEnthalpySplit sp;
                const bool hasCp = separatorEnthalpySplit(
                    pipe, fr, tFeed, tc.referenceHeatCapacity, cpSep, sp);
                rep.pipeHeatCapacity[k] = cpSep;
                rep.pipeInlet[k] = tFeed;
                rep.pipeOutlet[k] = sp.tStage;
                rep.pipeMassRate[k] = fr.flowRate >= 0.0 ? fr.sepFeedMassRate
                                                         : -fr.sepFeedMassRate;
                if (!hasCp)
                {
                    cpMissing[static_cast<std::size_t>(pipe.to)] = 1;
                    cpMissing[static_cast<std::size_t>(pipe.sepGasNode)] = 1;
                    continue;
                }
                if (sp.liqMass > 0.0)
                {
                    acc[static_cast<std::size_t>(pipe.to)] += sp.liqMass * cpSep * sp.tStage;
                    wgt[static_cast<std::size_t>(pipe.to)] += sp.liqMass * cpSep;
                }
                if (sp.gasMass > 0.0)
                {
                    acc[static_cast<std::size_t>(pipe.sepGasNode)] += sp.gasMass * cpSep * sp.tStage;
                    wgt[static_cast<std::size_t>(pipe.sepGasNode)] += sp.gasMass * cpSep;
                }
                continue;
            }
            const bool forward = fr.flowRate >= 0.0;
            const label iUp = forward ? pipe.from : pipe.to;
            const label iDn = forward ? pipe.to : pipe.from;
            const double pDn = res.nodePressure[static_cast<std::size_t>(iDn)];
            const double tIn = rep.nodeTemperature[static_cast<std::size_t>(iUp)];
            // The march's own outlet temperature; 0 means the pipe carries no
            // thermal physics, and a stream that pays no heat arrives as it
            // left -- the identity, not a substitution.
            if (pipe.thermalOn() && !(fr.temperature > 0.0))
                cfFatal("steadyNetwork: thermal march on row '" + pipe.name
                        + "' left a non-positive absolute temperature ("
                        + std::to_string(fr.temperature) + " K): a controlled"
                        " heatExchanger duty larger than the stream enthalpy"
                        " cannot be booked on the energy row");
            const double tOut = fr.temperature > 0.0 ? fr.temperature : tIn;
            // Mass rate the stream ARRIVES at the downstream node with, from the
            // state it was priced at there: the black-oil march publishes its own
            // mass rate, a live flash is re-priced at (pDown, Tout) because that is
            // the parcel that actually enters the balance (pricing it at the line's
            // inlet would credit a stream that cooled 60 K along the way with the
            // density it had 60 K earlier, and the node mass sum would not close),
            // a constant-property line is rho * Q by definition the same at both ends.
            double mdot = 0.0;
            const double q = std::abs(fr.flowRate);
            if (net.hasBlackOil) mdot = std::abs(fr.massRate);
            else if (net.hasPvtFluid)
            {
                double rho = 0.0, mu = 0.0, sg = 0.0;
                net.pvtFluid.evaluateAt(pDn, rho, mu, sg, tOut);
                mdot = rho * q;
            }
            else mdot = net.fluid.rho * q;
            const double cp = pipe.heatCapacity > 0.0 ? pipe.heatCapacity
                                                      : tc.referenceHeatCapacity;
            rep.pipeHeatCapacity[k] = cp;
            rep.pipeInlet[k] = tIn;
            rep.pipeOutlet[k] = tOut;
            rep.pipeMassRate[k] = forward ? mdot : -mdot;
            if (!(mdot > 0.0)) continue; // a dead line carries no enthalpy
            if (!(cp > 0.0))
            {
                cpMissing[static_cast<std::size_t>(iDn)] = 1;
                continue;
            }
            acc[static_cast<std::size_t>(iDn)] += mdot * cp * tOut;
            wgt[static_cast<std::size_t>(iDn)] += mdot * cp;
        }
        double move = 0.0;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (nodeFixed[i])
            {
                rep.nodeOrigin[i] = 0;
                continue;
            }
            if (wgt[i] > 0.0)
            {
                const double tNew = acc[i] / wgt[i];
                move = std::max(move, std::abs(tNew - rep.nodeTemperature[i]));
                rep.nodeTemperature[i] += tc.underRelaxation
                    * (tNew - rep.nodeTemperature[i]);
                rep.nodeOrigin[i] = 1;
                continue;
            }
            if (cpMissing[i])
                cfFatal("steadyNetwork: thermalCoupling needs a heat capacity to"
                        " mix the stream arriving at node '" + net.nodeNames[i]
                        + "': the pipe carries none and the block declares no"
                          " referenceHeatCapacity");
            rep.nodeOrigin[i] = 2; // nothing arrived: the datum stands
        }
        rep.sweeps = sweep;
        rep.maxMoveK = move;
        rep.hydraulic = res;
        rep.hydraulic.nodeTemperature = rep.nodeTemperature;
        rep.hydraulic.thermalSweeps = sweep;
        rep.hydraulic.thermalMove = move;
        rep.hydraulic.pipeInletTemperature = rep.pipeInlet;
        rep.hydraulic.pipeOutletTemperature = rep.pipeOutlet;
        rep.dpMoved = false;
        for (std::size_t i = 0; i < n && !rep.dpMoved; ++i)
        {
            if (std::abs(res.nodePressure[i] - passive.nodePressure[i]) > 0.0)
                rep.dpMoved = true;
        }
        // A fluid that cannot read a temperature cannot move dp by construction;
        // saying so is the report's job, not the caller's guess.
        // 5.459 (K1): "temperature moved the hydraulics" used to be reservable to a
    // compositional live flash, the only fluid whose properties a march could
    // re-price. A black-oil network whose rows declare temperatureFeedback now
    // qualifies too, so the gate follows the capability instead of the fluid class.
    {
        bool anyBoFeedback = false;
        for (const NetworkPipe& q : net.pipes)
            if (q.pvtTemperatureFeedback && q.thermalOn()) anyBoFeedback = true;
        if (net.hasBlackOil && !anyBoFeedback) rep.dpMoved = false;
        else if (!net.hasBlackOil
                 && (!net.hasPvtFluid || !net.pvtFluid.liveFlash))
            rep.dpMoved = false;
    }
        if (move <= tc.tolerance)
        {
            rep.converged = true;
            rep.hydraulic.thermalConverged = true;
            return rep;
        }
    }
    rep.converged = false;
    return rep;
}

// 5.461 (K3): the analytic walk takes the row's entry density from
// PvtFluid::density(pUp) directly, which IS pvtEntryDensity()'s answer whenever the
// row declares no temperatureFeedback -- and the gate above refuses the case before
// this point if any row does. No forward declaration is needed for a class member.

// 5.426 (T28): the fully-implicit steady T-P solve. Reduced-space damped Newton on
// the node energy residual of the 5.400 mixing rule, with the pressure field solved
// implicitly (solveSteadyNetwork, untouched) inside every residual and Jacobian
// evaluation. Reaches the SAME coupled (p, T) fixed point as the Picard loop -- the
// residual is its exact zero -- by quadratic Newton steps instead of the relaxed
// fixed point. Only `thermalCoupling{ mode implicit }` reaches here; every existing
// case stays on solveSteadyNetworkCoupledThermal bit for bit.
SteadyThermalCoupledReport
solveSteadyNetworkThermalImplicit(const OneDNetwork& net,
                                  const SteadyControls& ctl)
{
    const SteadyThermalCoupling& tc = net.thermalCoupling;
    const std::size_t n = net.nNodes();
    const std::size_t np = net.pipes.size();
    SteadyThermalCoupledReport rep;
    rep.mode = "implicit";
    // 5.461 (K3): the wall clock of this solve, so the fd and the analytic path can
    // be timed on the same case from two runs of the same file.
    const auto k3Clock = std::chrono::steady_clock::now();
    rep.nodeTemperature.assign(n, 0.0);
    rep.nodeOrigin.assign(n, 2);
    rep.pipeInlet.assign(np, 0.0);
    rep.pipeOutlet.assign(np, 0.0);
    rep.pipeMassRate.assign(np, 0.0);
    rep.pipeHeatCapacity.assign(np, 0.0);
    rep.referenceHeatCapacity = tc.referenceHeatCapacity;

    if (!(tc.newtonMaxIter >= 1))
        cfFatal("steadyNetwork: thermalCoupling newtonMaxIter must be at least 1");
    if (!(tc.newtonTol > 0.0))
        cfFatal("steadyNetwork: thermalCoupling newtonTol is a kelvin step: give"
                " a positive number");
    if (!(tc.tolerance > 0.0))
        cfFatal("steadyNetwork: thermalCoupling tolerance is a kelvin move: give a"
                " positive number");

    const double datum = net.hasBlackOil ? net.blackOil.temperature
                        : net.hasPvtFluid ? net.pvtFluid.temperature : 0.0;
    std::vector<char> nodeFixed(n, 0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const bool has = i < net.nodeTemperatureFixed.size()
            && !std::isnan(net.nodeTemperatureFixed[i]);
        nodeFixed[i] = has ? 1 : 0;
        rep.nodeTemperature[i] = has ? net.nodeTemperatureFixed[i] : datum;
        rep.nodeOrigin[i] = has ? 0 : 2;
    }

    // 5.461 (K3): is the analytic matrix legal here? The walk it prices needs the
    // segment pressure profile the row walked to be a function of the PRESSURE
    // field only -- otherwise a perturbed inlet temperature would have marched a
    // different line, and an affine slope on a frozen profile would be the slope of
    // a march that does not exist. Every case below is refused out loud instead of
    // being priced as a cheap approximation of itself.
    bool analytic = false;
    rep.jacobianMode = tc.jacobian.empty() ? "fd" : tc.jacobian;
    if (tc.jacobian == "analytic")
    {
        if (net.hasBlackOil)
            cfFatal("steadyNetwork: thermalCoupling jacobian analytic on a"
                    " black-oil network: the walk prices the single-phase march,"
                      " and a two-phase row's profile moves with its own phase"
                      " distribution");
        if (!net.hasPvtFluid)
            cfFatal("steadyNetwork: thermalCoupling jacobian analytic with no pvt"
                    " fluid: a constant-property line runs no thermal march, so"
                      " there is no profile for a slope to be walked along");
        if (net.pvtFluid.liveFlash)
            cfFatal("steadyNetwork: thermalCoupling jacobian analytic on a"
                    " live-flash fluid: the flash prices density at the temperature"
                      " the march reached, so the segment profile is a function of"
                      " the very unknowns this Newton solves for. It is the same"
                      " reason the parser forbids `temperatureFeedback` without a"
                      " live flash: on a tabulated row the march is the only thing"
                      " that reads a temperature at all");
        for (const NetworkPipe& pipe : net.pipes)
        {
            if (pipe.jouleThomsonFromEos)
                cfFatal("steadyNetwork: thermalCoupling jacobian analytic with row"
                        " '" + pipe.name + "' asking for a jouleThomson from the"
                        " EOS: the coefficient reads the local (T,p), so the segment"
                        " map is no longer affine in the stream temperature");
        }
        analytic = true;
        rep.jacobianMode = "analytic";
    }

    // A tight, deterministic inner pressure solve so the finite-difference
    // Jacobian of the energy residual is smooth (no Newton noise leaking through
    // the Schur complement). Warm-started from the previous iterate.
    SteadyControls seeded = ctl;
    seeded.tol = std::min(ctl.tol, 1e-12);

    const SteadyNetworkResult passive = solveSteadyNetwork(net, ctl);
    rep.passiveNodePressure = passive.nodePressure;
    rep.passivePipeFlow.resize(np);
    for (std::size_t k = 0; k < np; ++k)
        rep.passivePipeFlow[k] = passive.pipeFlows[k].flowRate;

    // Evaluate the node energy residual s_i (in kelvin: the mixing-rule update
    // size) at the given temperature field, and (re)fill the per-pipe balance
    // readouts + hydraulic result. The residual is EXACTLY the quantity the 5.400
    // Picard drives to zero: s_i = acc_i/wgt_i - T_i for a receiving node; a free
    // node nothing arrives at is pinned to the datum (s_i = datum - T_i) so the
    // system stays well posed and matches the Picard's "seed stands" origin.
    std::vector<double> s(n, 0.0);
    // 5.461 (K3): the cost ledger. Every call below is a WHOLE network pressure
    // Newton; the passive twin above is one too, so the count starts at 1.
    long hydSolves = 1;
    auto energy = [&](const std::vector<double>& nodeT) -> SteadyNetworkResult {
        ++hydSolves;
        OneDNetwork work = net;
        for (NetworkPipe& pipe : work.pipes)
        {
            pipe.thermalFromTemperature = nodeT[static_cast<std::size_t>(pipe.from)];
            pipe.thermalToTemperature = nodeT[static_cast<std::size_t>(pipe.to)];
        }
        SteadyNetworkResult res = solveSteadyNetwork(work, seeded);
        std::vector<double> acc(n, 0.0);
        std::vector<double> wgt(n, 0.0);
        std::vector<char> cpMissing(n, 0);
        for (std::size_t k = 0; k < np; ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            const PipeFlowResult& fr = res.pipeFlows[k];
            if (pipe.separatorOn)
            {
                // §5.727 (SEPTH): the separator row splits the feed enthalpy
                // between its outlets at the stage temperature; no node mixing
                // rule applies to the row itself.
                const double tFeed = nodeT[static_cast<std::size_t>(pipe.from)];
                double cpSep = 0.0;
                SeparatorEnthalpySplit sp;
                const bool hasCp = separatorEnthalpySplit(
                    pipe, fr, tFeed, tc.referenceHeatCapacity, cpSep, sp);
                rep.pipeHeatCapacity[k] = cpSep;
                rep.pipeInlet[k] = tFeed;
                rep.pipeOutlet[k] = sp.tStage;
                rep.pipeMassRate[k] = fr.flowRate >= 0.0 ? fr.sepFeedMassRate
                                                         : -fr.sepFeedMassRate;
                if (!hasCp)
                {
                    cpMissing[static_cast<std::size_t>(pipe.to)] = 1;
                    cpMissing[static_cast<std::size_t>(pipe.sepGasNode)] = 1;
                    continue;
                }
                if (sp.liqMass > 0.0)
                {
                    acc[static_cast<std::size_t>(pipe.to)] += sp.liqMass * cpSep * sp.tStage;
                    wgt[static_cast<std::size_t>(pipe.to)] += sp.liqMass * cpSep;
                }
                if (sp.gasMass > 0.0)
                {
                    acc[static_cast<std::size_t>(pipe.sepGasNode)] += sp.gasMass * cpSep * sp.tStage;
                    wgt[static_cast<std::size_t>(pipe.sepGasNode)] += sp.gasMass * cpSep;
                }
                continue;
            }
            const bool forward = fr.flowRate >= 0.0;
            const label iUp = forward ? pipe.from : pipe.to;
            const label iDn = forward ? pipe.to : pipe.from;
            const double pDn = res.nodePressure[static_cast<std::size_t>(iDn)];
            const double tIn = nodeT[static_cast<std::size_t>(iUp)];
            const double tOut = fr.temperature > 0.0 ? fr.temperature : tIn;
            double mdot = 0.0;
            const double q = std::abs(fr.flowRate);
            if (net.hasBlackOil) mdot = std::abs(fr.massRate);
            else if (net.hasPvtFluid)
            {
                double rho = 0.0, mu = 0.0, sg = 0.0;
                net.pvtFluid.evaluateAt(pDn, rho, mu, sg, tOut);
                mdot = rho * q;
            }
            else mdot = net.fluid.rho * q;
            const double cp = pipe.heatCapacity > 0.0 ? pipe.heatCapacity
                                                      : tc.referenceHeatCapacity;
            rep.pipeHeatCapacity[k] = cp;
            rep.pipeInlet[k] = tIn;
            rep.pipeOutlet[k] = tOut;
            rep.pipeMassRate[k] = forward ? mdot : -mdot;
            if (!(mdot > 0.0)) continue;
            if (!(cp > 0.0))
            {
                cpMissing[static_cast<std::size_t>(iDn)] = 1;
                continue;
            }
            acc[static_cast<std::size_t>(iDn)] += mdot * cp * tOut;
            wgt[static_cast<std::size_t>(iDn)] += mdot * cp;
        }
        for (std::size_t i = 0; i < n; ++i)
        {
            if (nodeFixed[i]) { s[i] = 0.0; rep.nodeOrigin[i] = 0; continue; }
            if (wgt[i] > 0.0)
            {
                s[i] = acc[i] / wgt[i] - nodeT[i];
                rep.nodeOrigin[i] = 1;
            }
            else
            {
                if (cpMissing[i])
                    cfFatal("steadyNetwork: thermalCoupling needs a heat capacity"
                            " to mix the stream arriving at node '" + net.nodeNames[i]
                            + "': the pipe carries none and the block declares no"
                              " referenceHeatCapacity");
                s[i] = datum - nodeT[i];
                rep.nodeOrigin[i] = 2;
            }
        }
        return res;
    };

    // 5.461 (K3): the data an analytic walk of one row needs. The thermal state
    // prototype is assembled from the SAME NetworkPipe fields the pvt row assembles
    // its own from (5.144's field list, in the same order), and the walk replays the
    // segment pressures the row RECORDED for the pressure solve just done -- so it is
    // the same law, on the same profile, at a new inlet temperature, with no
    // hydraulic number recomputed. If that ever stops being true, the replay probe
    // below (walk at the current inlet must reproduce the marched outlet) says so and
    // the solve stops instead of pricing a slope that belongs to no march.
    struct RowWalk
    {
        SteadyThermal proto;
        std::vector<HeatExchangerSpec> hx;
        std::vector<double> segSin;
        const PipeFlowResult* fr = nullptr;
        double massRate = 0;
        double ds = 0;
        double sinFwd = 0;
        int nSeg = 0;
    };
    auto walkRow = [&](const RowWalk& w, double tIn) -> double
    {
        SteadyThermal th = w.proto;
        th.temperatureIn = tIn;
        if (!w.hx.empty()) th.exchangers = &w.hx;
        const std::vector<double>& sp = w.fr->marchSegPressure;
        double t = tIn;
        for (int i = 0; i < w.nSeg; ++i)
        {
            const double pOld = sp[static_cast<std::size_t>(i)];
            const double pNew = (i + 1 < w.nSeg)
                ? sp[static_cast<std::size_t>(i + 1)]
                : w.fr->marchOutletPressure;
            const double sinI = w.segSin.empty()
                ? w.sinFwd : w.segSin[static_cast<std::size_t>(i)];
            t = steadyThermalAdvance(th, t, pOld, pNew, i, w.ds, sinI, w.massRate);
        }
        return t;
    };
    auto buildRowWalk = [&](std::size_t k, const SteadyNetworkResult& hyd)
        -> RowWalk
    {
        const NetworkPipe& pipe = net.pipes[k];
        const PipeFlowResult& fr = hyd.pipeFlows[k];
        RowWalk w;
        w.fr = &fr;
        w.nSeg = static_cast<int>(fr.marchSegPressure.size());
        w.ds = pipe.length / static_cast<double>(w.nSeg);
        w.sinFwd = pipe.elevation / pipe.length;
        if (pipe.surveyOn) w.segSin = surveySegSinOf(pipe, w.nSeg);
        w.proto = SteadyThermal();
        w.proto.jouleThomson = pipe.jouleThomson;
        w.proto.wallHeatTransfer = pipe.wallHeatTransfer;
        w.proto.segmentU = pipe.wallHeatTransferSegments.empty()
                               ? nullptr : &pipe.wallHeatTransferSegments;
        w.proto.wallModel = pipe.wallModel;
        w.proto.wallTemperature = pipe.wallTemperature;
        w.proto.surfaceTemperature = pipe.surfaceTemperature;
        w.proto.geothermalGradient = pipe.geothermalGradient;
        w.proto.heatCapacity = pipe.heatCapacity;
        w.proto.powerPerLength = pipe.wallPower;
        // the two fields the gate above refused, restated so the walk can never
        // inherit them from a case the gate did not look at
        w.proto.jtOfState = nullptr;
        w.proto.propertiesFromTemperature = false;
        for (std::size_t i = 0; i < pipe.hxPosition.size(); ++i)
        {
            HeatExchangerSpec s;
            int seg = static_cast<int>(pipe.hxPosition[i] / pipe.length * 24.0);
            if (seg < 0) seg = 0;
            if (seg > 23) seg = 23;
            s.segment = seg;
            s.capacity = pipe.hxCapacity[i];
            s.setpoint = pipe.hxSetpoint[i];
            s.controlled = pipe.hxControlled[i] != 0;
            w.hx.push_back(s);
        }
        const bool forward = fr.flowRate >= 0.0;
        const label iUp = forward ? pipe.from : pipe.to;
        const double pUp = hyd.nodePressure[static_cast<std::size_t>(iUp)];
        // the mass rate the MARCH booked (its ENTRY state, not the downstream node
        // the energy balance mixes at): rho(pUp) * |q|. The gate above refused a
        // live-flash fluid, and the parser forbids `temperatureFeedback` on a
        // tabulated row, so this is exactly pvtEntryDensity(pipe, fluid, pUp, thermal)
        // -- the march's own helper -- for every row that can reach this walk.
        w.massRate = net.pvtFluid.density(pUp) * std::abs(fr.flowRate);
        return w;
    };

    std::vector<label> freeIdx;
    for (std::size_t i = 0; i < n; ++i)
        if (!nodeFixed[i]) freeIdx.push_back(static_cast<label>(i));
    const int m = static_cast<int>(freeIdx.size());

    // 5.461 (K3): the same evaluation the 5.426 loop started with, now with its
    // hydraulic result KEPT: the analytic matrix is assembled from the profile that
    // residual was priced on. `res` is overwritten by the final consistent
    // evaluation either way, so the fd path reads the identical numbers.
    SteadyNetworkResult res = energy(rep.nodeTemperature);
    int it = 0;
    bool converged = false;
    double maxMove = 0;
    // no temperature unknowns: the field is fully Dirichlet/datum, one evaluation.
    if (m == 0) { res = energy(rep.nodeTemperature); converged = true; }

    // 5.461 (K3): ledger of the analytic path.
    long matrixSolves = 0;   // pressure solves spent ON the matrix
    long walks = 0;          // profile walks spent on it
    long rowsWalked = 0, rowsExact = 0, rowsSkipped = 0;
    double worstReplay = 0, worstProbe = 0;
    if (analytic) { rep.rowSlope.assign(np, 0.0); rep.rowOffset.assign(np, 0.0); }

    std::vector<std::vector<double>> J;
    std::vector<double> sP, neg, step;
    for (; it < tc.newtonMaxIter && !converged; ++it)
    {
        double maxs = 0;
        for (const label i : freeIdx) maxs = std::max(maxs, std::abs(s[i]));
        maxMove = maxs;
        if (maxs <= tc.newtonTol) { converged = true; break; }

        J.assign(m, std::vector<double>(m, 0.0));
        // 5.461 (K3): the analytic block, assembled once per step from the profile
        // `res` carries. Two facts make it closed-form:
        //   s_i = acc_i/wgt_i - T_i  =>  d s_i / d T_i = -1 (also for an unfed node,
        //         whose residual is `datum - T_i`), and
        //   T_out_k = a_k * T_up(k) + b_k (the march is affine in its inlet along a
        //         frozen profile) =>  d s_j / d T_i = mdot_k cp_k a_k / wgt_j.
        // So only a_k is needed at all; b_k is replayed for the report and priced
        // against the marched outlet as the drift guard.
        if (analytic)
        {
            for (int v = 0; v < m; ++v) J[v][v] += -1.0;
            struct Term { int row; int col; std::size_t dn; double w; };
            std::vector<Term> terms;
            for (std::size_t k = 0; k < np; ++k)
            {
                const NetworkPipe& pipe = net.pipes[k];
                const PipeFlowResult& fr = res.pipeFlows[k];
                const bool forward = fr.flowRate >= 0.0;
                const label iUp = forward ? pipe.from : pipe.to;
                const label iDn = forward ? pipe.to : pipe.from;
                const double mdot = std::abs(rep.pipeMassRate[k]);
                const double cp = rep.pipeHeatCapacity[k];
                if (!(mdot > 0.0) || !(cp > 0.0)) { ++rowsSkipped; continue; }
                int col = -1, row = -1;
                for (int u = 0; u < m; ++u)
                {
                    if (freeIdx[u] == iUp) col = u;
                    if (freeIdx[u] == iDn) row = u;
                }
                // a row whose SOURCE node is a temperature datum moves no unknown,
                // and a row whose SINK node is one contributes no energy equation:
                // either way its slope is not part of this matrix, and no entry is
                // made for it (a row with both ends pinned carries no derivative).
                if (col < 0 || row < 0) { ++rowsSkipped; continue; }
                const double t0 = rep.nodeTemperature[iUp];
                const double tOutRep = fr.temperature > 0.0 ? fr.temperature : t0;
                double a = 1.0, b = 0.0;
                if (pipe.thermalOn() && !fr.marchSegPressure.empty())
                {
                    if (fr.marchSegPressure.size() != 24u
                        || fr.marchSegX.size() != fr.marchSegPressure.size()
                        || fr.marchSegTemperature.size()
                            != fr.marchSegPressure.size())
                        cfFatal("steadyNetwork: thermalCoupling jacobian analytic"
                                " cannot walk row '" + pipe.name + "': its march"
                                " recorded "
                                + std::to_string(fr.marchSegPressure.size())
                                + " segments against the 24 the row solves with (a"
                                " march that hit its pressure floor stops early, so"
                                " the profile has no tail to walk)");
                    const RowWalk w = buildRowWalk(k, res);
                    const double h = 1e-2 * std::max(1.0, std::abs(t0));
                    const double t0w = walkRow(w, t0);
                    const double tp = walkRow(w, t0 + h);
                    const double tm = walkRow(w, t0 - h);
                    walks += 3;
                    const double scale = 1e-9 * std::max(1.0, std::abs(t0w));
                    const double replay = std::abs(t0w - tOutRep);
                    const double probe = std::abs(tp + tm - 2.0 * t0w);
                    if (replay > worstReplay) worstReplay = replay;
                    if (probe > worstProbe) worstProbe = probe;
                    if (replay > scale)
                    {
                        char why[384];
                        std::snprintf(why, sizeof(why),
                                      "steadyNetwork: thermalCoupling jacobian"
                                      " analytic on row '%s': walking the recorded"
                                      " profile at the inlet temperature the row used"
                                      " gives %.17g K where the march reported"
                                      " %.17g K (off by %.6g K, tolerance %.6g K):"
                                      " the profile is not the one the walk priced, so"
                                      " an affine slope on it would be a slope of"
                                      " nothing",
                                      pipe.name.c_str(), t0w, tOutRep, replay, scale);
                        cfFatal(why);
                    }
                    if (probe > scale)
                    {
                        char why[384];
                        std::snprintf(why, sizeof(why),
                                      "steadyNetwork: thermalCoupling jacobian"
                                      " analytic on row '%s': the march is not affine"
                                      " in its inlet temperature (the three-point"
                                      " probe is %.6g K against tolerance %.6g K): a"
                                      " segment map that reads T nonlinearly - a"
                                      " setpoint card switching its capacity clamp is"
                                      " the usual cause - has no single slope, and this"
                                      " kernel refuses to pretend one",
                                      pipe.name.c_str(), probe, scale);
                        cfFatal(why);
                    }
                    a = (tp - tm) / (2.0 * h);
                    b = t0w - a * t0;
                    ++rowsWalked;
                }
                else
                {
                    // no march on this row: the outlet temperature IS the inlet
                    // node's, so the slope is 1 by identity, not by approximation.
                    a = 1.0; b = 0.0;
                    ++rowsExact;
                }
                rep.rowSlope[k] = a;
                rep.rowOffset[k] = b;
                if (row >= 0) terms.push_back({row, col, static_cast<std::size_t>(iDn),
                                               mdot * cp * a});
            }
            // the mixing weights are the ones energy() booked, so the row is divided
            // by the same wgt_j the residual uses (a first pass has to see them all)
            std::vector<double> wgtA(n, 0.0);
            for (std::size_t k = 0; k < np; ++k)
            {
                const PipeFlowResult& fr = res.pipeFlows[k];
                const label iDn = fr.flowRate >= 0.0 ? net.pipes[k].to
                                                     : net.pipes[k].from;
                const double mdot = std::abs(rep.pipeMassRate[k]);
                const double cp = rep.pipeHeatCapacity[k];
                if (mdot > 0.0 && cp > 0.0) wgtA[static_cast<std::size_t>(iDn)]
                    += mdot * cp;
            }
            for (const Term& t : terms)
            {
                if (!(wgtA[t.dn] > 0.0)) continue;
                J[t.row][t.col] += t.w / wgtA[t.dn];
            }
        }

        // base residual of the current iterate, rows = free nodes
        std::vector<double> sBase(m);
        for (int v = 0; v < m; ++v) sBase[v] = s[freeIdx[v]];
        // 5.461 (K3): the finite-difference columns. Left exactly as 5.426 wrote it
        // -- it is the default path, and it is the reference the audit compares the
        // analytic block against -- but only run when something consumes it.
        if (!analytic || tc.jacobianAudit)
        {
            std::vector<std::vector<double>> Jf
                = analytic ? std::vector<std::vector<double>>(
                      m, std::vector<double>(m, 0.0)) : J;
            for (int u = 0; u < m; ++u)
            {
                const label node = freeIdx[u];
                const double tOld = rep.nodeTemperature[node];
                const double dT = std::max(1e-4 * std::abs(tOld), 1e-3);
                rep.nodeTemperature[node] = tOld + dT;
                energy(rep.nodeTemperature);
                matrixSolves += 1;   // one WHOLE network pressure Newton per column
                for (int v = 0; v < m; ++v)
                    Jf[v][u] = (s[freeIdx[v]] - sBase[v]) / dT;
                rep.nodeTemperature[node] = tOld;
            }
            if (!analytic) J = std::move(Jf);
            else
            {
                double mad = 0, mfd = 0;
                int ent = 0;
                for (int v = 0; v < m; ++v)
                    for (int u = 0; u < m; ++u)
                    {
                        const double d = std::abs(J[v][u] - Jf[v][u]);
                        if (d > mad) mad = d;
                        if (std::abs(Jf[v][u]) > mfd) mfd = std::abs(Jf[v][u]);
                        ++ent;
                    }
                // worst step wins: the claim a checker grades is the least
                // favourable one the analytic block was ever used in
                if (mad > rep.auditMaxAbsDiff)
                {
                    rep.auditMaxAbsDiff = mad;
                    rep.auditMaxAbsFd = mfd;
                }
                rep.auditEntries = ent;
            }
        }
        // restore the base residual (the perturbation loop overwrote s)
        res = energy(rep.nodeTemperature);
        neg.assign(m, 0.0);
        for (int v = 0; v < m; ++v) neg[v] = -s[freeIdx[v]];
        detail::solveDenseLinear(J, neg);
        step = neg;

        // damped Newton: halve until the max residual move decreases (line search).
        double base = maxs;
        bool improved = false;
        for (int ls = 0; ls < 12 && !improved; ++ls)
        {
            const double a = std::pow(0.5, ls);
            std::vector<double> trial = rep.nodeTemperature;
            for (int u = 0; u < m; ++u)
                trial[freeIdx[u]] += a * step[u];
            SteadyNetworkResult rt = energy(trial);
            double tmax = 0;
            for (const label i : freeIdx) tmax = std::max(tmax, std::abs(s[i]));
            if (tmax <= base || ls == 11)
            {
                rep.nodeTemperature = trial;
                res = rt;
                improved = true;
            }
        }
        if (!improved) break;
    }
    // final consistent evaluation
    res = energy(rep.nodeTemperature);
    double maxs = 0;
    for (const label i : freeIdx) maxs = std::max(maxs, std::abs(s[i]));
    maxMove = maxs;
    if (maxs <= tc.newtonTol) converged = true;

    rep.outerIterations = it;
    rep.sweeps = it;
    // 5.461 (K3): the cost ledger. `hydraulicSolves` is EVERY network pressure
    // Newton this function ran (the passive twin included); the matrix column solves
    // are counted separately so the fd and the analytic paths can be told apart from
    // one run of the same case.
    rep.hydraulicSolves = static_cast<int>(hydSolves);
    rep.hydraulicSolvesForMatrix = static_cast<int>(matrixSolves);
    rep.marchWalks = static_cast<int>(walks);
    rep.rowsWalked = static_cast<int>(rowsWalked);
    rep.rowsExact = static_cast<int>(rowsExact);
    rep.rowsSkipped = static_cast<int>(rowsSkipped);
    rep.affineProbeMax = worstProbe;
    rep.walkReplayMax = worstReplay;
    rep.auditRelDiff = rep.auditMaxAbsDiff / std::max(1.0, rep.auditMaxAbsFd);
    rep.elapsedMs = std::chrono::duration_cast<std::chrono::microseconds>(
        std::chrono::steady_clock::now() - k3Clock).count() / 1000.0;
    rep.maxMoveK = maxMove;
    rep.hydraulic = res;
    rep.hydraulic.nodeTemperature = rep.nodeTemperature;
    rep.hydraulic.thermalSweeps = it;
    rep.hydraulic.thermalMove = maxMove;
    rep.hydraulic.pipeInletTemperature = rep.pipeInlet;
    rep.hydraulic.pipeOutletTemperature = rep.pipeOutlet;
    rep.dpMoved = false;
    for (std::size_t i = 0; i < n && !rep.dpMoved; ++i)
        if (std::abs(res.nodePressure[i] - passive.nodePressure[i]) > 0.0)
            rep.dpMoved = true;
    // 5.459 (K1): "temperature moved the hydraulics" used to be reservable to a
    // compositional live flash, the only fluid whose properties a march could
    // re-price. A black-oil network whose rows declare temperatureFeedback now
    // qualifies too, so the gate follows the capability instead of the fluid class.
    {
        bool anyBoFeedback = false;
        for (const NetworkPipe& q : net.pipes)
            if (q.pvtTemperatureFeedback && q.thermalOn()) anyBoFeedback = true;
        if (net.hasBlackOil && !anyBoFeedback) rep.dpMoved = false;
        else if (!net.hasBlackOil
                 && (!net.hasPvtFluid || !net.pvtFluid.liveFlash))
            rep.dpMoved = false;
    }
    rep.converged = converged;
    rep.hydraulic.thermalConverged = converged;
    return rep;
}

// 5.685: monolithic J_tp implicit march outlet-pressure probe (defined after
// marchPvtPipe below so the monolithic block need not see PvtMarchOut).
static double pvtMarchOutletPressure(const NetworkPipe& pipe,
                                     const PvtFluid& fluid, double qIn,
                                     double pUp, double sinFlow,
                                     const SteadyThermal* thermal);

// 5.462 (L1): monolithic steady (p, T) Newton.
SteadyThermalCoupledReport
solveSteadyNetworkMonolithic(const OneDNetwork& net, const SteadyControls& ctl)
{
    const SteadyThermalCoupling& tc = net.thermalCoupling;
    const std::size_t n = net.nNodes();
    const std::size_t np = net.pipes.size();
    SteadyThermalCoupledReport rep;
    rep.mode = "monolithic";
    const auto monoClock = std::chrono::steady_clock::now();
    rep.nodeTemperature.assign(n, 0.0);
    rep.nodeOrigin.assign(n, 2);
    rep.pipeInlet.assign(np, 0.0);
    rep.pipeOutlet.assign(np, 0.0);
    rep.pipeMassRate.assign(np, 0.0);
    rep.pipeHeatCapacity.assign(np, 0.0);
    rep.referenceHeatCapacity = tc.referenceHeatCapacity;

    // ---- refusals: the legal domain is the 5.461 analytic domain ----
    if (!(tc.newtonMaxIter >= 1))
        cfFatal("steadyNetwork: thermalCoupling newtonMaxIter must be at least 1");
    if (!(tc.newtonTol > 0.0))
        cfFatal("steadyNetwork: thermalCoupling newtonTol is a kelvin step: give"
                " a positive number");
    if (!(tc.tolerance > 0.0))
        cfFatal("steadyNetwork: thermalCoupling tolerance is a kelvin move: give a"
                " positive number");
    if (!net.hasPvtFluid && !net.hasBlackOil)
        cfFatal("steadyNetwork: thermalCoupling monolithic with no pvt fluid: a"
                " constant-property line runs no thermal march, so there is no"
                " coupled state for the combined Newton to close");

    // §5.727 (SEPTH): the legal domain splits in two. The certified analytic
    // domain (5.462/5.685) is unchanged -- one pvt table, no live flash, no
    // separator row, no EOS Joule-Thomson row -- and keeps its analytic
    // augmented block and round-off audit bit for bit. Every other case this
    // solver used to refuse (a black-oil network, a live-flash fluid, a
    // separator row, an EOS-derived Joule-Thomson row) is solved on the SAME
    // combined [p, T] residual, with the hydraulic block taken verbatim from the
    // shared single-pass law (jpp) and the cross blocks J_pt / J_tp / J_tt
    // measured from that residual by a central difference, one column per
    // unknown: the stepped matrix IS the finite-difference reference.
    bool anySeparator = false, anyEosJt = false;
    for (const NetworkPipe& pipe : net.pipes)
    {
        if (pipe.separatorOn) anySeparator = true;
        if (pipe.jouleThomsonFromEos) anyEosJt = true;
    }
    const bool analyticDomain = !net.hasBlackOil
        && !net.pvtFluid.liveFlash && !anySeparator && !anyEosJt;
    rep.monolithicJacobian = analyticDomain ? "analytic" : "measured";

    const double datum = net.hasBlackOil ? net.blackOil.temperature
                                         : net.pvtFluid.temperature;
    std::vector<char> nodeFixed(n, 0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const bool has = i < net.nodeTemperatureFixed.size()
            && !std::isnan(net.nodeTemperatureFixed[i]);
        nodeFixed[i] = has ? 1 : 0;
        rep.nodeTemperature[i] = has ? net.nodeTemperatureFixed[i] : datum;
        rep.nodeOrigin[i] = has ? 0 : 2;
    }

    // ---- pressure unknown map (same rules as solveSteadyNetwork) ----
    PressureMap pm;
    pm.master.resize(n);
    pm.derivedDrop.assign(n, 0.0);
    pm.unk.assign(n, -1);
    for (std::size_t i = 0; i < n; ++i) pm.master[i] = static_cast<label>(i);
    // §5.727 (SEPTH): a separator row derives its outlet nodes exactly as the
    // pressure Newton does (5.231 H3): p(outlet) := p(feed) - dP, so the
    // combined Newton prices the same derived pressure map the hydraulic law
    // was built on.
    for (const NetworkPipe& pipe : net.pipes)
    {
        if (!pipe.separatorOn) continue;
        const label ports[2] = {pipe.to, pipe.sepGasNode};
        for (const label port : ports)
        {
            const std::size_t i = static_cast<std::size_t>(port);
            if (!std::isnan(net.nodePressureFixed[i]))
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node is declared with a fixed pressure:"
                          " the row derives it from the inlet minus dP");
            if (net.nodeExternalRate[i] != 0.0)
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node carries an external rate: a derived"
                          " node has no balance equation to receive it");
            if (pm.master[i] != static_cast<label>(i))
                cfFatal("steadyNetwork: separator row '" + pipe.name
                        + "' outlet node is already derived by another"
                          " separator row");
            pm.master[i] = pipe.from;
            pm.derivedDrop[i] = pipe.sepDP;
        }
        if (pm.master[static_cast<std::size_t>(pipe.from)] != pipe.from)
            cfFatal("steadyNetwork: separator row '" + pipe.name
                    + "' inlet node is itself a derived outlet: chained"
                      " separators are not this increment's scope");
    }
    double pSum = 0;
    std::size_t nFixed = 0, nFree = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (std::isnan(net.nodePressureFixed[i])
            && pm.master[i] == static_cast<label>(i))
            pm.unk[i] = static_cast<label>(nFree++);
        else if (!std::isnan(net.nodePressureFixed[i]))
            { pSum += net.nodePressureFixed[i]; ++nFixed; }
    }
    if (nFixed == 0 && nFree > 0)
        cfFatal("steadyNetwork: no fixed-pressure node (no reference)");
    const double pInit = nFixed ? pSum / static_cast<double>(nFixed) : 0.0;
    pm.nFree = nFree;

    std::vector<label> freeIdx;
    for (std::size_t i = 0; i < n; ++i)
        if (!nodeFixed[i]) freeIdx.push_back(static_cast<label>(i));
    const std::size_t m = freeIdx.size();

    rep.pressureUnknowns = static_cast<int>(nFree);
    rep.temperatureUnknowns = static_cast<int>(m);
    rep.rowSlope.assign(np, 0.0);
    rep.rowOffset.assign(np, 0.0);

    const SteadyNetworkResult passive = solveSteadyNetwork(net, ctl);
    rep.passiveNodePressure = passive.nodePressure;
    rep.passivePipeFlow.resize(np);
    for (std::size_t k = 0; k < np; ++k)
        rep.passivePipeFlow[k] = passive.pipeFlows[k].flowRate;

    std::vector<double> forcedRates(np,
        std::numeric_limits<double>::quiet_NaN());

    std::vector<double> p(nFree, pInit);
    const bool seeded = ctl.pressureSeed.size() == n;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (pm.unk[i] >= 0)
        {
            const double sv = seeded ? ctl.pressureSeed[i]
                                    : std::numeric_limits<double>::quiet_NaN();
            // warm-start from the solved passive twin: the seed already sits at
            // the hydraulic balance, so the first audit column does not price the
            // non-smooth zero-flow onset (a flow turning on is not a derivative).
            const double twin = passive.nodePressure[i];
            p[static_cast<std::size_t>(pm.unk[i])] =
                (!std::isnan(sv) && sv > 0.0) ? sv
                : (!std::isnan(twin) && twin > 0.0) ? twin : pInit;
        }
    }
    std::vector<double> T = rep.nodeTemperature;

    SteadyNetworkResult res;
    std::vector<double> rH, s(n, 0.0), pAll(n, 0.0);
    std::vector<std::vector<double>> jpp;
    std::vector<double> rowMdot(np), rowCp(np), rowTOut(np), rowRho(np),
        rowRhop(np), rowCond(np), rowRhoUp(np), rowRhoUpP(np);
    std::vector<label> rowUp(np), rowDn(np);
    std::vector<char> rowFwd(np);
    std::vector<double> nodeWgt(n, 0.0), nodeAcc(n, 0.0);
    long hydEval = 0;

    auto pUnk = [&](label node) -> int {
        return pm.unk[static_cast<std::size_t>(pm.master[
            static_cast<std::size_t>(node)])];
    };

    // Single-pass coupled residual. No inner pressure Newton: every row law is
    // priced once by the shared evaluateHydraulic, exactly the law the pressure
    // Newton itself uses.
    auto eval = [&](const std::vector<double>& pv, const std::vector<double>& tv)
    {
        ++hydEval;
        OneDNetwork work = net;
        for (NetworkPipe& pipe : work.pipes)
        {
            pipe.thermalFromTemperature = tv[static_cast<std::size_t>(pipe.from)];
            pipe.thermalToTemperature = tv[static_cast<std::size_t>(pipe.to)];
        }
        res.pipeFlows.resize(np);
        evaluateHydraulic(work, pv, pm, pInit, forcedRates, res, rH, jpp, true,
                          &pAll);

        std::fill(nodeWgt.begin(), nodeWgt.end(), 0.0);
        std::fill(nodeAcc.begin(), nodeAcc.end(), 0.0);
        std::vector<char> cpMissing(n, 0);
        for (std::size_t k = 0; k < np; ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            const PipeFlowResult& fr = res.pipeFlows[k];
            const double cp = pipe.heatCapacity > 0.0
                ? pipe.heatCapacity : tc.referenceHeatCapacity;
            if (pipe.separatorOn)
            {
                // §5.727 (SEPTH): the separator row splits the feed enthalpy
                // between its two outlets at the stage temperature.
                const double tFeed = tv[static_cast<std::size_t>(pipe.from)];
                double cpSep = 0.0;
                SeparatorEnthalpySplit sp;
                const bool hasCp = separatorEnthalpySplit(
                    pipe, fr, tFeed, tc.referenceHeatCapacity, cpSep, sp);
                rowUp[k] = pipe.from; rowDn[k] = pipe.to; rowFwd[k] = true;
                rowMdot[k] = 0.0; rowCp[k] = cpSep; rowTOut[k] = sp.tStage;
                rowRho[k] = 0.0; rowRhop[k] = 0.0;
                rowRhoUp[k] = 0.0; rowRhoUpP[k] = 0.0;
                rowCond[k] = 0.0;
                rep.pipeHeatCapacity[k] = cpSep;
                rep.pipeInlet[k] = tFeed;
                rep.pipeOutlet[k] = sp.tStage;
                rep.pipeMassRate[k] = fr.flowRate >= 0.0 ? fr.sepFeedMassRate
                                                         : -fr.sepFeedMassRate;
                if (!hasCp)
                {
                    cpMissing[static_cast<std::size_t>(pipe.to)] = 1;
                    cpMissing[static_cast<std::size_t>(pipe.sepGasNode)] = 1;
                    continue;
                }
                if (sp.liqMass > 0.0)
                {
                    nodeAcc[static_cast<std::size_t>(pipe.to)] +=
                        sp.liqMass * cpSep * sp.tStage;
                    nodeWgt[static_cast<std::size_t>(pipe.to)] += sp.liqMass * cpSep;
                }
                if (sp.gasMass > 0.0)
                {
                    nodeAcc[static_cast<std::size_t>(pipe.sepGasNode)] +=
                        sp.gasMass * cpSep * sp.tStage;
                    nodeWgt[static_cast<std::size_t>(pipe.sepGasNode)] += sp.gasMass * cpSep;
                }
                continue;
            }
            const bool fwd = fr.flowRate >= 0.0;
            const label iUp = fwd ? pipe.from : pipe.to;
            const label iDn = fwd ? pipe.to : pipe.from;
            const double pDn = pAll[static_cast<std::size_t>(iDn)];
            const double tIn = tv[static_cast<std::size_t>(iUp)];
            const double tOut = fr.temperature > 0.0 ? fr.temperature : tIn;
            const double qAbs = std::abs(fr.flowRate);
            // §5.727: the arrival mass rate per fluid class, the SAME rule the
            // Picard sweep closes its balance with: the black-oil march
            // publishes its own mass rate, a pvt line (table or live flash) is
            // re-priced at (p_down, T_out).
            double rho = 0.0, mdot = 0.0;
            if (net.hasBlackOil) mdot = std::abs(fr.massRate);
            else
            {
                double mu = 0.0, sg = 0.0;
                net.pvtFluid.evaluateAt(pDn, rho, mu, sg, tOut);
                mdot = rho * qAbs;
            }
            rowUp[k] = iUp; rowDn[k] = iDn; rowFwd[k] = fwd;
            rowMdot[k] = mdot; rowCp[k] = cp; rowTOut[k] = tOut;
            rowRho[k] = rho;
            rowRhop[k] = net.pvtFluid.densityDerivative(pDn);
            const double pUp = pAll[static_cast<std::size_t>(iUp)];
            rowRhoUp[k] = net.pvtFluid.density(pUp);
            rowRhoUpP[k] = net.pvtFluid.densityDerivative(pUp);
            rowCond[k] = fr.conductance;
            rep.pipeHeatCapacity[k] = cp;
            rep.pipeInlet[k] = tIn;
            rep.pipeOutlet[k] = tOut;
            rep.pipeMassRate[k] = fwd ? mdot : -mdot;
            if (!(mdot > 0.0)) continue;
            if (!(cp > 0.0))
            {
                cpMissing[static_cast<std::size_t>(iDn)] = 1;
                continue;
            }
            nodeAcc[static_cast<std::size_t>(iDn)] += mdot * cp * tOut;
            nodeWgt[static_cast<std::size_t>(iDn)] += mdot * cp;
        }
        for (std::size_t i = 0; i < n; ++i)
        {
            if (nodeFixed[i]) { s[i] = 0.0; rep.nodeOrigin[i] = 0; continue; }
            if (nodeWgt[i] > 0.0)
            {
                s[i] = nodeAcc[i] / nodeWgt[i] - tv[i];
                rep.nodeOrigin[i] = 1;
            }
            else
            {
                if (cpMissing[i])
                    cfFatal("steadyNetwork: thermalCoupling monolithic needs a"
                            " heat capacity to mix the stream arriving at node '"
                            + net.nodeNames[i] + "': the pipe carries none and"
                            " the block declares no referenceHeatCapacity");
                s[i] = datum - tv[i];
                rep.nodeOrigin[i] = 2;
            }
        }
    };

    // ---- thermal walk (same affine replay/probe as 5.461) ----
    struct RowWalk
    {
        SteadyThermal proto;
        std::vector<HeatExchangerSpec> hx;
        std::vector<double> segSin;
        const PipeFlowResult* fr = nullptr;
        double massRate = 0;
        double ds = 0;
        double sinFwd = 0;
        int nSeg = 0;
    };
    auto walkRow = [&](const RowWalk& w, double tIn) -> double
    {
        SteadyThermal th = w.proto;
        th.temperatureIn = tIn;
        if (!w.hx.empty()) th.exchangers = &w.hx;
        const std::vector<double>& sp = w.fr->marchSegPressure;
        double t = tIn;
        for (int i = 0; i < w.nSeg; ++i)
        {
            const double pOld = sp[static_cast<std::size_t>(i)];
            const double pNew = (i + 1 < w.nSeg)
                ? sp[static_cast<std::size_t>(i + 1)]
                : w.fr->marchOutletPressure;
            const double sinI = w.segSin.empty()
                ? w.sinFwd : w.segSin[static_cast<std::size_t>(i)];
            t = steadyThermalAdvance(th, t, pOld, pNew, i, w.ds, sinI, w.massRate);
        }
        return t;
    };
    auto buildRowWalk = [&](std::size_t k) -> RowWalk
    {
        const NetworkPipe& pipe = net.pipes[k];
        const PipeFlowResult& fr = res.pipeFlows[k];
        RowWalk w;
        w.fr = &fr;
        w.nSeg = static_cast<int>(fr.marchSegPressure.size());
        w.ds = pipe.length / static_cast<double>(w.nSeg);
        w.sinFwd = pipe.elevation / pipe.length;
        if (pipe.surveyOn) w.segSin = surveySegSinOf(pipe, w.nSeg);
        w.proto = SteadyThermal();
        w.proto.jouleThomson = pipe.jouleThomson;
        w.proto.wallHeatTransfer = pipe.wallHeatTransfer;
        w.proto.segmentU = pipe.wallHeatTransferSegments.empty()
                               ? nullptr : &pipe.wallHeatTransferSegments;
        w.proto.wallModel = pipe.wallModel;
        w.proto.wallTemperature = pipe.wallTemperature;
        w.proto.surfaceTemperature = pipe.surfaceTemperature;
        w.proto.geothermalGradient = pipe.geothermalGradient;
        w.proto.heatCapacity = pipe.heatCapacity;
        w.proto.powerPerLength = pipe.wallPower;
        w.proto.jtOfState = nullptr;
        w.proto.propertiesFromTemperature = false;
        for (std::size_t i = 0; i < pipe.hxPosition.size(); ++i)
        {
            HeatExchangerSpec st;
            int seg = static_cast<int>(pipe.hxPosition[i] / pipe.length * 24.0);
            if (seg < 0) seg = 0;
            if (seg > 23) seg = 23;
            st.segment = seg;
            st.capacity = pipe.hxCapacity[i];
            st.setpoint = pipe.hxSetpoint[i];
            st.controlled = pipe.hxControlled[i] != 0;
            w.hx.push_back(st);
        }
        const double pUp = pAll[static_cast<std::size_t>(rowUp[k])];
        w.massRate = net.pvtFluid.density(pUp) * std::abs(fr.flowRate);
        return w;
    };
    // 5.462 (L1): companion sensitivity walk. Re-derives the march outlet along
    // g = d T_out / d m, segment for segment mirroring steadyThermalAdvance, so
    // the energy row's pressure derivative through the marched outlet can be
    // priced closed form (the JT term is a pure telescoping constant, the wall
    // relaxation and the controlled-HX duty ride the mass-rate channel).
    auto companionRow = [&](std::size_t k) -> double
    {
        const RowWalk w = buildRowWalk(k);
        const double m = w.massRate;
        const double cp = w.proto.heatCapacity > 0.0 ? w.proto.heatCapacity
                                                      : tc.referenceHeatCapacity;
        if (!(m > 0.0) || w.nSeg == 0) return 0.0;
        double t = T[static_cast<std::size_t>(rowUp[k])];
        double g = 0.0;
        const double jt = w.proto.jouleThomson;
        for (int i = 0; i < w.nSeg; ++i)
        {
            const double pOld = w.fr->marchSegPressure[static_cast<std::size_t>(i)];
            const double pNew = (i + 1 < w.nSeg)
                ? w.fr->marchSegPressure[static_cast<std::size_t>(i + 1)]
                : w.fr->marchOutletPressure;
            const double sinI = w.segSin.empty()
                ? w.sinFwd : w.segSin[static_cast<std::size_t>(i)];
            t += jt * (pNew - pOld);  // JT: no mass-rate dependence
            const double u = w.proto.segmentU
                ? (*w.proto.segmentU)[i] : w.proto.wallHeatTransfer;
            if (u > 0.0)
            {
                const double depth = -(i + 0.5) * sinI * w.ds;
                const double tw = w.proto.wallModel == 1
                    ? w.proto.surfaceTemperature + w.proto.geothermalGradient * depth
                    : w.proto.wallTemperature;
                const double L = u * w.ds / (m * cp);
                const double lam = std::exp(-L);
                const double dlamdm = lam * L / m;
                const double tPre = t;
                t = tw + lam * (tPre - tw);
                g = dlamdm * (tPre - tw) + lam * g;
            }
            // 5.476 (OLGA-keys / WALL group): the distributed electric wall
            // source, mirroring steadyThermalAdvance (after the wall, before
            // the exchanger). d/dm of P ds/(m cp) = -P ds/(m^2 cp).
            if (w.proto.powerPerLength > 0.0 && cp > 0.0)
            {
                t += w.proto.powerPerLength * w.ds / (m * cp);
                g += -w.proto.powerPerLength * w.ds / (m * m * cp);
            }
            if (!w.hx.empty() && cp > 0.0)
            {
                for (const HeatExchangerSpec& hx : w.hx)
                {
                    if (hx.segment != i) continue;
                    double duty;
                    if (hx.controlled)
                    {
                        duty = hx.capacity;
                        g += -duty / (m * m * cp);
                    }
                    else
                    {
                        // setpoint card: non-affine in mass, refused upstream by the
                        // three-point affine probe; its g is not priced here.
                        duty = m * cp * (hx.setpoint - t);
                        if (hx.capacity > 0.0)
                        { if (duty > hx.capacity) duty = hx.capacity; if (duty < 0.0) duty = 0.0; }
                        else if (hx.capacity < 0.0)
                        { if (duty < hx.capacity) duty = hx.capacity; if (duty > 0.0) duty = 0.0; }
                    }
                    t += duty / (m * cp);
                }
            }
        }
        return g;
    };

    const std::size_t N = nFree + m;
    double totalIn = 0;
    for (std::size_t i = 0; i < n; ++i)
        if (net.nodeExternalRate[i] > 0) totalIn += net.nodeExternalRate[i];
    for (const NetworkPipe& pipe : net.pipes)
        if (!std::isnan(pipe.fcvFlow)) totalIn += std::abs(pipe.fcvFlow);
    double qScale = std::max(totalIn, 1e-300);

    eval(p, T);
    // 5.246: a source-free network injects nothing, so the lines' own observed
    // flow sets the residual scale (the 1e-300 floor would otherwise blow a
    // Pa-scale noise up to a 1e282 normalized residual).
    if (!(totalIn > 0.0))
    {
        double observed = 0.0;
        for (const PipeFlowResult& fr : res.pipeFlows)
            observed = std::max(observed, std::abs(fr.flowRate));
        qScale = std::max(observed, 1e-12);
    }

    int it = 0;
    bool converged = false;
    double maxMove = 0;
    if (N == 0) { eval(p, T); converged = true; }

    long matrixSolves = 0, walks = 0;
    long rowsWalked = 0, rowsExact = 0, rowsSkipped = 0;
    double worstReplay = 0, worstProbe = 0;
    std::vector<std::vector<double>> J;
    std::vector<double> neg, step;

    auto energyNorm = [&]() {
        double mx = 0;
        for (const label i : freeIdx) mx = std::max(mx, std::abs(s[i]));
        return mx;
    };
    auto hydNorm = [&]() {
        double mx = 0;
        for (std::size_t i = 0; i < nFree; ++i) mx = std::max(mx, std::abs(rH[i]));
        return mx / qScale;
    };

    for (; it < tc.newtonMaxIter && !converged; ++it)
    {
        const double baseEnergy = energyNorm();
        const double baseHyd = hydNorm();
        maxMove = std::max(baseEnergy, baseHyd);
        if (baseEnergy <= tc.newtonTol && baseHyd <= tc.tolerance)
        { converged = true; break; }

        J.assign(N, std::vector<double>(N, 0.0));
        // J_pp: conductance block straight from the shared single-pass law.
        for (std::size_t a = 0; a < nFree; ++a)
            for (std::size_t b = 0; b < nFree; ++b)
                J[a][b] = jpp[a][b];

        if (analyticDomain)
        {
            // J_tt (affine) and J_tp (repricing chain).
            struct TermT { int row; int col; double w; };
            std::vector<TermT> termsT;
            for (std::size_t k = 0; k < np; ++k)
            {
                const NetworkPipe& pipe = net.pipes[k];
                const PipeFlowResult& fr = res.pipeFlows[k];
                const label iUp = rowUp[k], iDn = rowDn[k];
                const double mdot = rowMdot[k], cp = rowCp[k], tOut = rowTOut[k];
                if (!(mdot > 0.0) || !(cp > 0.0)) { ++rowsSkipped; continue; }
                int col = -1, row = -1;
                for (std::size_t u = 0; u < m; ++u)
                {
                    if (freeIdx[u] == iUp) col = static_cast<int>(u);
                    if (freeIdx[u] == iDn) row = static_cast<int>(u);
                }
                // J_tt needs BOTH a free source (column) and a free sink (row); the
                // J_tp pressure channel only needs the sink energy row, so a row
                // whose source is pinned still prices its downstream pressure here.
                const bool ttActive = (col >= 0 && row >= 0);

                double a = 1.0, bOff = 0.0;
                if (ttActive && pipe.thermalOn() && !fr.marchSegPressure.empty())
                {
                    if (fr.marchSegPressure.size() != 24u
                        || fr.marchSegX.size() != fr.marchSegPressure.size()
                        || fr.marchSegTemperature.size()
                            != fr.marchSegPressure.size())
                        cfFatal("steadyNetwork: thermalCoupling monolithic cannot"
                                " walk row '" + pipe.name + "': its march recorded "
                                + std::to_string(fr.marchSegPressure.size())
                                + " segments against the 24 the row solves with");
                    const RowWalk w = buildRowWalk(k);
                    const double t0 = T[static_cast<std::size_t>(iUp)];
                    const double h = 1e-2 * std::max(1.0, std::abs(t0));
                    const double t0w = walkRow(w, t0);
                    const double tp = walkRow(w, t0 + h);
                    const double tm = walkRow(w, t0 - h);
                    walks += 3;
                    const double scale = 1e-9 * std::max(1.0, std::abs(t0w));
                    const double replay = std::abs(t0w - tOut);
                    const double probe = std::abs(tp + tm - 2.0 * t0w);
                    if (replay > worstReplay) worstReplay = replay;
                    if (probe > worstProbe) worstProbe = probe;
                    if (replay > scale)
                        cfFatal("steadyNetwork: thermalCoupling monolithic on row '"
                                + pipe.name + "': walk replay off by "
                                + std::to_string(replay) + " K (tolerance "
                                + std::to_string(scale) + " K)");
                    if (probe > scale)
                        cfFatal("steadyNetwork: thermalCoupling monolithic on row '"
                                + pipe.name + "': march not affine in inlet T (probe "
                                + std::to_string(probe) + " K)");
                    a = (tp - tm) / (2.0 * h);
                    bOff = t0w - a * t0;
                    ++rowsWalked;
                }
                else if (ttActive) ++rowsExact;

                const double W = nodeWgt[static_cast<std::size_t>(iDn)];
                const double ratio = W > 0.0 ? nodeAcc[static_cast<std::size_t>(iDn)] / W : 0.0;
                if (ttActive)
                    termsT.push_back({row, col, mdot * cp * a});

                // J_tp: ds/dp splits the two mass definitions. The energy row mixes
                // streams by the downstream-density mass mdot = rho(pDn)|q|, so the
                // weighting term f rides that derivative. The marched outlet T_out
                // rides the march's conserved entry-density mass m_m = rho(pUp) q, so
                // the tOut term b rides the entry-density derivative; mixing the two
                // under-prices the wall-relaxation channel. JT telescopes to
                // jt*(p_out-p_in): +jt on the down node, -jt on the up node.
                if (row >= 0 && W > 0.0)
                {
                    const double rho = rowRho[k], rhop = rowRhop[k];
                    const double rhoUp = rowRhoUp[k], rhoUpP = rowRhoUpP[k];
                    const double c = rowCond[k];
                    const double qs = fr.flowRate;
                    const double sgn = qs >= 0.0 ? 1.0 : -1.0;
                    const double qAbs = std::abs(qs);
                    // 5.685 (L1-B): rows with a wall / HX / JT thermal source need
                    // the true local pressure derivative of the hydraulic rate,
                    // not the single-pass conductance c = dQ/d(drop): with a
                    // pressure-dependent PVT table, raising pFrom and lowering pTo
                    // change the density profile differently, so dQ/dpFrom and
                    // dQ/pTo differ from c. Probe the same solvePipeFlowPvt law at
                    // fixed node temperatures and feed the exact derivatives into
                    // both the mixing term f and the marched-outlet term b; rows
                    // without such a source keep the bit-identical old algebra.
                    double dqFrom = sgn * c, dqTo = -sgn * c;
                    const bool thermalSource = pipe.wallExchangeOn()
                        || pipe.heatExchangerOn() || pipe.jouleThomson != 0.0
                        || pipe.wallPower > 0.0;
                    if (thermalSource)
                    {
                        const double pF = pAll[static_cast<std::size_t>(pipe.from)];
                        const double pT = pAll[static_cast<std::size_t>(pipe.to)];
                        const RowWalk rw = buildRowWalk(k);
                        SteadyThermal th = rw.proto;
                        th.temperatureIn = T[static_cast<std::size_t>(rowUp[k])];
                        if (!rw.hx.empty()) th.exchangers = &rw.hx;
                        const bool fwd = qs >= 0.0;
                        const double pUp = fwd ? pF : pT;
                        const double sinFlow = fwd ? rw.sinFwd : -rw.sinFwd;
                        // 5.685: the rate law solvePipeFlowPvt brackets is
                        // pOut(q, pUp, pLow) - pLow = 0. Differentiate the
                        // deterministic march residual implicitly instead of
                        // finite-differencing the bracketed q (whose near-static
                        // curvature + bracket tolerance cannot deliver 1e-9):
                        // dq/dpUp = -(dpOut/dpUp)/(dpOut/dq), dq/dpLow = 1/(dpOut/dq).
                        auto pOutAt = [&](double qv, double pup) -> double {
                            return pvtMarchOutletPressure(
                                pipe, net.effectivePvtFluid(pipe), qv, pup,
                                sinFlow, &th);
                        };
                        const double qM = std::abs(qs);
                        const double qStep = std::max(1e-6 * qM, 1e-10);
                        const double dgdq = (pOutAt(qM + qStep, pUp)
                                           - pOutAt(std::max(qM - qStep, 0.0), pUp))
                                          / (qM + qStep - std::max(qM - qStep, 0.0));
                        const double pStep = std::max(1e-4 * std::abs(pUp), 1.0);
                        const double dgdUp = (pOutAt(qM, pUp + pStep)
                                            - pOutAt(qM, std::max(pUp - pStep, 1.0)))
                                           / (pUp + pStep - std::max(pUp - pStep, 1.0));
                        const double dqM_dpUp = -dgdUp / dgdq;
                        const double dqM_dpLow = 1.0 / dgdq;
                        if (fwd)
                        {
                            dqFrom = dqM_dpUp;
                            dqTo = dqM_dpLow;
                        }
                        else
                        {
                            dqFrom = -dqM_dpLow;
                            dqTo = -dqM_dpUp;
                        }
                    }
                    const double dabsFrom = sgn * dqFrom;
                    const double dabsTo = sgn * dqTo;
                    const bool fwd = qs >= 0.0;
                    // energy mdot = rho(pDn)|q| derivatives wrt pipe.from / pipe.to.
                    const double dmdotFrom = rho * dabsFrom
                        + (fwd ? 0.0 : rhop * qAbs);
                    const double dmdotTo = rho * dabsTo
                        + (fwd ? rhop * qAbs : 0.0);
                    // march mass = rho(pUp)|q| derivatives wrt pipe.from / pipe.to.
                    const double dmFrom = rhoUp * dabsFrom
                        + (fwd ? rhoUpP * qAbs : 0.0);
                    const double dmTo = rhoUp * dabsTo
                        + (!fwd ? rhoUpP * qAbs : 0.0);
                    const double gOut = companionRow(k);
                    const double jtK = pipe.jouleThomson;
                    const double tDnFrom = gOut * dmFrom + (fwd ? -jtK : jtK);
                    const double tDnTo = gOut * dmTo + (fwd ? jtK : -jtK);
                    const int uFrom = pUnk(pipe.from), uTo = pUnk(pipe.to);
                    const double fFrom = cp * dmdotFrom * (tOut - ratio) / W;
                    const double fTo = cp * dmdotTo * (tOut - ratio) / W;
                    const double bFrom = mdot * cp / W * tDnFrom;
                    const double bTo = mdot * cp / W * tDnTo;
                    if (uFrom >= 0) J[static_cast<std::size_t>(nFree + row)][static_cast<std::size_t>(uFrom)] += fFrom + bFrom;
                    if (uTo >= 0) J[static_cast<std::size_t>(nFree + row)][static_cast<std::size_t>(uTo)] += fTo + bTo;
                }
                rep.rowSlope[k] = a;
                rep.rowOffset[k] = bOff;
            }
            std::vector<double> wgtA(n, 0.0);
            for (std::size_t k = 0; k < np; ++k)
            {
                const label iDn = rowDn[k];
                if (rowMdot[k] > 0.0 && rowCp[k] > 0.0)
                    wgtA[static_cast<std::size_t>(iDn)] += rowMdot[k] * rowCp[k];
            }
            for (const TermT& t : termsT)
            {
                if (!(wgtA[static_cast<std::size_t>(freeIdx[t.row])] > 0.0)) continue;
                J[static_cast<std::size_t>(nFree + t.row)][static_cast<std::size_t>(nFree + t.col)]
                    += t.w / wgtA[static_cast<std::size_t>(freeIdx[t.row])];
            }
            // energy diagonal: ds_i/dT_i = -1
            for (std::size_t v = 0; v < m; ++v)
                J[static_cast<std::size_t>(nFree + v)][static_cast<std::size_t>(nFree + v)] += -1.0;

            // ---- J_pt probe: ∂r_h/∂T must be a proven zero in the legal domain ----
            std::vector<double> baseRH = rH;
            double ptProbe = 0.0;
            for (std::size_t u = 0; u < m; ++u)
            {
                const label node = freeIdx[u];
                const double tOld = T[static_cast<std::size_t>(node)];
                const double dT = std::max(1e-4 * std::abs(tOld), 1e-3);
                T[static_cast<std::size_t>(node)] = tOld + dT;
                eval(p, T);
                matrixSolves += 1;
                for (std::size_t a = 0; a < nFree; ++a)
                    ptProbe = std::max(ptProbe,
                        std::abs(rH[a] - baseRH[a]) / dT);
                T[static_cast<std::size_t>(node)] = tOld;
            }
            rep.ptProbeMax = ptProbe;
            const double ptTol = 1e-6 * std::max(1.0, qScale);
            if (ptProbe > ptTol)
                cfFatal("steadyNetwork: thermalCoupling monolithic J_pt probe: the"
                        " hydraulic balance moves with temperature (max |dr_h/dT| = "
                        + std::to_string(ptProbe) + " against tolerance "
                        + std::to_string(ptTol) + "): this fluid/channel is not in"
                        " the legal single-phase table domain");

            // ---- FD reference audit of the whole augmented block ----
            eval(p, T);  // clean base after the J_pt probe left a perturbed residual
            std::vector<double> F0(N);
            for (std::size_t a = 0; a < nFree; ++a) F0[a] = rH[a];
            for (std::size_t v = 0; v < m; ++v) F0[nFree + v] = s[freeIdx[v]];
            // 5.685: rows with a wall / HX / electric source make the energy
            // residual nonlinear in the pressure unknowns (the march books a
            // controlled duty at 1/m and a wall relaxation at exp(-U ds/(m cp))).
            // A one-sided FD reference at h=1e-6*p then carries an O(h) curvature
            // error far above the round-off gate; central differences remove it.
            // Cases without such sources keep the original probe, bit for bit.
            bool anyThermalSource = false;
            for (const NetworkPipe& pipe : net.pipes)
                if (pipe.wallExchangeOn() || pipe.heatExchangerOn()
                    || pipe.wallPower > 0.0)
                    anyThermalSource = true;
            std::vector<std::vector<double>> Jfd(N, std::vector<double>(N, 0.0));
            for (std::size_t u = 0; u < N; ++u)
            {
                const double h = u < nFree
                    ? std::max(1e-6 * std::max(1.0, std::abs(p[u])), 1e-3)
                    : std::max(1e-4 * std::abs(T[freeIdx[u - nFree]]), 1e-3);
                std::vector<double> pv = p, tv = T;
                if (u < nFree) pv[u] += h; else tv[freeIdx[u - nFree]] += h;
                eval(pv, tv);
                matrixSolves += 1;
                if (!anyThermalSource)
                {
                    for (std::size_t a = 0; a < N; ++a)
                    {
                        double Fp = a < nFree ? rH[a] : s[freeIdx[a - nFree]];
                        Jfd[a][u] = (Fp - F0[a]) / h;
                    }
                }
                else
                {
                    std::vector<double> Fplus(N, 0.0);
                    for (std::size_t a = 0; a < N; ++a)
                        Fplus[a] = a < nFree ? rH[a] : s[freeIdx[a - nFree]];
                    std::vector<double> pvm = p, tvm = T;
                    if (u < nFree)
                    {
                        if (!(pvm[u] - h > 0.0)) cfFatal("steadyNetwork: thermalCoupling monolithic audit probe left the positive-pressure domain");
                        pvm[u] -= h;
                    }
                    else tvm[freeIdx[u - nFree]] -= h;
                    eval(pvm, tvm);
                    matrixSolves += 1;
                    for (std::size_t a = 0; a < N; ++a)
                    {
                        double Fm = a < nFree ? rH[a] : s[freeIdx[a - nFree]];
                        Jfd[a][u] = (Fplus[a] - Fm) / (2.0 * h);
                    }
                }
            }
            {
                // The hydraulic block J_pp is the shared single-pass law reused verbatim
                // (the same helper the two-layer pressure Newton trusts); it is checked
                // for self-consistency against that helper, not re-derived against a
                // central-difference probe. The newly derived cross block J_tp and the
                // affine temperature block J_tt are the parts this increment prices, so
                // those are gated against the finite-difference reference.
                double mad = 0, mfd = 0, madPp = 0, mfdPp = 0;
                int ent = 0;
                std::size_t wa = 0, wu = 0; double wJ = 0.0, wF = 0.0;
                for (std::size_t a = 0; a < N; ++a)
                    for (std::size_t u = 0; u < N; ++u)
                    {
                        const bool pp = (a < nFree && u < nFree);
                        if (pp)
                        {
                            madPp = std::max(madPp, std::abs(J[a][u] - jpp[a][u]));
                            mfdPp = std::max(mfdPp, std::abs(Jfd[a][u]));
                        }
                        else
                        {
                            const double d = std::abs(J[a][u] - Jfd[a][u]);
                            if (d > mad) { mad = d; wa = a; wu = u; wJ = J[a][u]; wF = Jfd[a][u]; }
                            if (std::abs(Jfd[a][u]) > mfd) mfd = std::abs(Jfd[a][u]);
                        }
                        ++ent;
                    }
                // The newly priced cross and affine-temperature blocks are gated
                // against the FD reference at the K3 round-off floor; the floor has a
                // 2x margin because the cross f-term rides the same hydraulic
                // conductance probe the pp block reuses, whose central-difference
                // dispersion is reported separately as ppFdProbe rather than billed to
                // the thermal chain.
                // 5.685: on thermal-source rows the rate bracket stops at
                // 1e-12*pUp, so a central difference in p carries ~5e-8 noise on
                // the marched-outlet channel even though the analytic derivative
                // is exact to round-off. Gate those rows at 5e-7; source-free rows
                // keep the original 2e-9 floor bit for bit.
                const double auditTol = (anyThermalSource ? 5e-7 : 2e-9)
                                      * std::max(1.0, mfd);
                if (mad > auditTol)
                    cfFatal("steadyNetwork: thermalCoupling monolithic analytic augmented"
                            " block does not match the finite-difference reference: max"
                            " |dJ| = " + std::to_string(mad) + " at row "
                            + std::to_string(wa) + " col " + std::to_string(wu)
                            + " (analytic " + std::to_string(wJ) + ", fd "
                            + std::to_string(wF) + ", tolerance "
                            + std::to_string(auditTol) + "). The pressure-coupled"
                            " channel on this row is not yet closed-form certified, so"
                            " the monolithic Newton is refused rather than stepped on"
                            " an unproven matrix");
                if (mad > rep.monoAuditMaxAbsDiff)
                {
                    rep.monoAuditMaxAbsDiff = mad;
                    rep.monoAuditMaxAbsFd = mfd;
                }
                rep.monoPpSelfDiff = madPp;
                rep.monoPpFdProbe = mfdPp;
                rep.monoAuditEntries = ent;
            }
        }
        else
        {
            // §5.727 (SEPTH): extended domain (black oil, live flash, separator
            // row, EOS Joule-Thomson row). J_pp is still the shared single-pass
            // law jpp verbatim; every cross block and the energy block is measured
            // from the SAME eval residual by a central difference, one column per
            // unknown, so the stepped matrix IS the finite-difference reference.
            double ptCol = 0.0, ppSelf = 0.0, ppScale = 0.0, crossScale = 0.0;
            for (std::size_t u = 0; u < N; ++u)
            {
                const bool isP = u < nFree;
                const double h = isP
                    ? std::max(1e-6 * std::max(1.0, std::abs(p[u])), 1e-3)
                    : std::max(1e-4 * std::abs(
                          T[static_cast<std::size_t>(freeIdx[u - nFree])]), 1e-3);
                std::vector<double> pvp = p, tvp = T, pvm = p, tvm = T;
                if (isP)
                {
                    pvp[u] = p[u] + h;
                    pvm[u] = p[u] - h;
                    if (!(pvm[u] > 0.0))
                        cfFatal("steadyNetwork: thermalCoupling monolithic"
                                " measured Jacobian probe left the positive-"
                                "pressure domain");
                }
                else
                {
                    const std::size_t node =
                        static_cast<std::size_t>(freeIdx[u - nFree]);
                    tvp[node] = T[node] + h;
                    tvm[node] = T[node] - h;
                }
                eval(pvp, tvp);
                std::vector<double> rp(rH.begin(), rH.end());
                std::vector<double> sp(m);
                for (std::size_t v = 0; v < m; ++v) sp[v] = s[freeIdx[v]];
                eval(pvm, tvm);
                matrixSolves += 2;
                if (isP)
                {
                    for (std::size_t a = 0; a < nFree; ++a)
                    {
                        const double fd = (rp[a] - rH[a]) / (2.0 * h);
                        ppScale = std::max(ppScale, std::abs(fd));
                        ppSelf = std::max(ppSelf, std::abs(fd - jpp[a][u]));
                    }
                    for (std::size_t v = 0; v < m; ++v)
                    {
                        const double fd = (sp[v] - s[freeIdx[v]]) / (2.0 * h);
                        J[nFree + v][u] = fd;
                        crossScale = std::max(crossScale, std::abs(fd));
                    }
                }
                else
                {
                    for (std::size_t a = 0; a < nFree; ++a)
                    {
                        const double fd = (rp[a] - rH[a]) / (2.0 * h);
                        J[a][u] = fd;
                        ptCol = std::max(ptCol, std::abs(fd));
                        crossScale = std::max(crossScale, std::abs(fd));
                    }
                    for (std::size_t v = 0; v < m; ++v)
                    {
                        const double fd = (sp[v] - s[freeIdx[v]]) / (2.0 * h);
                        J[nFree + v][u] = fd;
                        crossScale = std::max(crossScale, std::abs(fd));
                    }
                }
            }
            eval(p, T);  // restore the base residual after the measured columns
            rep.ptProbeMax = std::max(rep.ptProbeMax, ptCol);
            rep.monoPpSelfDiff = std::max(rep.monoPpSelfDiff, ppSelf);
            rep.monoPpFdProbe = std::max(rep.monoPpFdProbe, ppScale);
            rep.monoAuditEntries = static_cast<int>(N * N);
            rep.monoAuditMaxAbsFd = std::max(rep.monoAuditMaxAbsFd, crossScale);
            rep.monoMeasuredColumns = static_cast<int>(N);
        }
        // restore the base residual, then the Newton step on the analytic J
        eval(p, T);
        neg.assign(N, 0.0);
        for (std::size_t a = 0; a < nFree; ++a) neg[a] = -rH[a];
        for (std::size_t v = 0; v < m; ++v) neg[nFree + v] = -s[freeIdx[v]];
        detail::solveDenseLinear(J, neg);
        step = neg;
        ++rep.denseLinearSolves;

        // damped Newton along the combined ray; keep p>0 and derived p-dP>0.
        double base = std::max(baseEnergy, baseHyd);
        bool improved = false;
        for (int ls = 0; ls < 12 && !improved; ++ls)
        {
            const double al = std::pow(0.5, ls);
            std::vector<double> pTry = p, tTry = T;
            bool feasible = true;
            for (std::size_t a = 0; a < nFree; ++a)
            {
                pTry[a] += al * step[a];
                if (!(pTry[a] > 0.0) || !std::isfinite(pTry[a])) feasible = false;
            }
            for (std::size_t i = 0; i < n && feasible; ++i)
            {
                if (pm.unk[i] >= 0 || !std::isnan(net.nodePressureFixed[i])) continue;
                const double pu = pTry[static_cast<std::size_t>(
                    pm.unk[static_cast<std::size_t>(pm.master[i])])];
                if (!(pu - pm.derivedDrop[i] > 0.0)) feasible = false;
            }
            for (std::size_t v = 0; v < m; ++v)
                tTry[freeIdx[v]] += al * step[nFree + v];
            if (!feasible) continue;
            eval(pTry, tTry);
            const double tmax = std::max(energyNorm(), hydNorm());
            if (tmax <= base || ls == 11)
            {
                p = pTry; T = tTry;
                improved = true;
            }
        }
        if (!improved) break;
    }

    eval(p, T);
    double endEnergy = 0;
    for (const label i : freeIdx) endEnergy = std::max(endEnergy, std::abs(s[i]));
    maxMove = endEnergy;
    if (endEnergy <= tc.newtonTol && hydNorm() <= tc.tolerance) converged = true;

    rep.outerIterations = it;
    rep.sweeps = it;
    rep.hydraulicSolves = static_cast<int>(hydEval);
    rep.hydraulicSolvesForMatrix = static_cast<int>(matrixSolves);
    rep.hydraulicEvaluations = static_cast<int>(hydEval);
    rep.marchWalks = static_cast<int>(walks);
    rep.rowsWalked = static_cast<int>(rowsWalked);
    rep.rowsExact = static_cast<int>(rowsExact);
    rep.rowsSkipped = static_cast<int>(rowsSkipped);
    rep.affineProbeMax = worstProbe;
    rep.walkReplayMax = worstReplay;
    rep.elapsedMs = std::chrono::duration_cast<std::chrono::microseconds>(
        std::chrono::steady_clock::now() - monoClock).count() / 1000.0;
    rep.monoElapsedMs = rep.elapsedMs;
    rep.maxMoveK = maxMove;
    rep.hydraulic = res;
    rep.hydraulic.nodePressure = pAll;
    rep.hydraulic.nodeTemperature = rep.nodeTemperature = T;
    rep.hydraulic.thermalSweeps = it;
    rep.hydraulic.thermalMove = maxMove;
    rep.hydraulic.pipeInletTemperature = rep.pipeInlet;
    rep.hydraulic.pipeOutletTemperature = rep.pipeOutlet;
    // §5.727: the same statement the two-layer sweeps make -- did the converged
    // pressure field move off the single-datum twin, and can this fluid class
    // read a temperature back into its hydraulics at all? A table fluid without
    // live flash cannot, so its answer is the twin bit for bit.
    rep.dpMoved = false;
    for (std::size_t i = 0; i < n && !rep.dpMoved; ++i)
        if (std::abs(pAll[static_cast<std::size_t>(i)]
                     - passive.nodePressure[i]) > 0.0)
            rep.dpMoved = true;
    {
        bool anyBoFeedback = false;
        for (const NetworkPipe& q : net.pipes)
            if (q.pvtTemperatureFeedback && q.thermalOn()) anyBoFeedback = true;
        if (net.hasBlackOil && !anyBoFeedback) rep.dpMoved = false;
        else if (!net.hasBlackOil
                 && (!net.hasPvtFluid || !net.pvtFluid.liveFlash))
            rep.dpMoved = false;
    }
    rep.converged = converged;
    rep.hydraulic.thermalConverged = converged;
    return rep;
}


namespace
{

/// The user device state a black-oil row hands its machine: the inlet face
/// is the high-pressure end the march started from, the phase volumes are
/// the stream's own in-situ split at that pressure (the same Vazquez-Beggs
/// state the march weighs its holdup with), and the mass rate is the
/// march's invariant statement, signed by the flow direction.
CfDeviceState blackOilDeviceState(const pvt::BlackOilFluid& fluid,
                                  const BeggsBrillMarchOut& m, double q,
                                  bool forward, double pUp, double pLow,
                                  double temperature)
{
    CfDeviceState st{};
    const pvt::BlackOilState bs = pvt::evaluateBlackOil(fluid, pUp);
    const double wor =
        (fluid.waterCut > 0.0 && fluid.waterCut < 1.0)
            ? fluid.waterCut / (1.0 - fluid.waterCut)
            : 0.0;
    st.qOil = q * bs.bo;
    st.qWater = q * wor;
    st.qGas = q * bs.freeGas * bs.bg;
    st.qTotal = st.qOil + st.qWater + st.qGas;
    st.rhoOil = bs.rhoOil;
    st.rhoGas = bs.rhoGas;
    st.rhoWater = bs.rhoWater;
    st.rhoMix = st.qTotal > 0.0
                    ? (st.qOil * bs.rhoOil + st.qWater * bs.rhoWater
                       + st.qGas * bs.rhoGas) / st.qTotal
                    : bs.rhoOil;
    st.massRate = m.massRate * (forward ? 1.0 : -1.0);
    st.pInPa = pUp;
    st.pOutPa = pLow;
    st.temperature = temperature;
    st.phaseFlags = (bs.freeGas > 0.0 ? 1 : 0) | 2
                  | (fluid.waterCut > 0.0 ? 4 : 0);
    st.direction = forward ? 1 : -1;
    return st;
}

/// The user device state a pvt-table (single-phase, tabulated or
/// compositional) row hands its machine: one stream, booked at the entry
/// density the march itself weighs with, reported on the liquid slot of
/// the phase split (the ABI's phase flags say it is the only phase).
CfDeviceState pvtDeviceState(const PvtFluid& fluid, double rhoEntry,
                             double q, bool forward, double pUp, double pLow)
{
    CfDeviceState st{};
    st.qOil = q;
    st.qTotal = q;
    st.rhoOil = rhoEntry;
    st.rhoMix = rhoEntry;
    st.massRate = rhoEntry * q * (forward ? 1.0 : -1.0);
    st.pInPa = pUp;
    st.pOutPa = pLow;
    st.temperature = fluid.temperature;
    st.phaseFlags = 2;
    st.direction = forward ? 1 : -1;
    return st;
}

/// Largest root of g(q) = march(pUp, q).pOutlet - pLow via Illinois. The
/// BB gradient is U-shaped in q - holdup relief lowers the required drop
/// before friction raises it - so g can vanish several times and the
/// stable operating point is the largest root. Bracketing from q=0
/// instead latches onto the near-zero root whenever the static surplus is
/// smaller than the low-rate friction hump, and the pipe law then jumps
/// between branches as the pressures move. `choked` when the march hit
/// the floor at the upper bracket.
double twoPhaseRateForDrop(const NetworkPipe& pipe,
                           const pvt::BlackOilFluid& fluid, double pUp,
                           double pLow, double sinFlow, bool& choked,
                           const Rheology& liquidRheology,
                           const std::function<double(double)>* sigmaOfP = nullptr,
                           double pigConst = 0.0, double pigC = 0.0,
                           double dpDevice = 0.0,
                           // 5.459 (K1): on a black-oil row that asks to be priced at
                           // the temperature it marches to, the RATE SOLVE has to see
                           // the same physics as the profile it is reporting - a secant
                           // that found q from an isothermal dp while the row published
                           // a thermal one would leave the network Newton solving a
                           // different pipe than the one it prints. Null (every case
                           // before this increment, and every case that leaves the
                           // switch off) keeps the rate solve isothermal, bit for bit.
                           const SteadyThermal* thermal = nullptr)
{
    choked = false;
    const double area = pipeArea(pipe);
    const double pFloor = std::max(0.02 * pUp, 1000.0);
    // 5.193 (G9): a surveyed pipe prices its gravity segment by segment; the
    // undeclared pipe hands nullptr and keeps the single slope, bit for bit.
    const std::vector<double> segSinVec =
        pipe.surveyOn ? surveySegSinOf(pipe, 24) : std::vector<double>();
    const std::vector<double>* segSin = pipe.surveyOn ? &segSinVec : nullptr;
    auto g = [&](double q)
    {
        const BeggsBrillMarchOut m = marchBeggsBrillPipe(
            fluid, q, pUp, pipe.length, pipeBore(pipe), pipe.roughness,
            sinFlow, 24, liquidRheology, pipe.flowPattern, sigmaOfP,
            pipe.correlation, thermal, pipe.hbGriffith, segSin, pipe.variant,
            pipe.userHoldup, pipe.flowPatternMap);
        // the pig's series drop is folded into the target the march has to
        // reach: a constant seal friction (moving) plus a term quadratic in
        // the rate (the stuck gap's orifice law). Both are monotone in q, so
        // the bracketed root below is the same solve as the plain row -- no
        // outer iteration, and the published drop closes the row exactly.
        // The user device's net series resistance rides the same fold as a
        // CONSTANT: its curve is arbitrary, so the row solve iterates it
        // between pricings (see solvePipeFlowTwoPhase) rather than folding
        // it into the bracket analytically.
        // pigConst = pigC = dpDevice = 0 on every pipe without one, bit
        // for bit.
        const double pTarget = pLow + pigConst + pigC * q * q + dpDevice;
        // choked marches return the floor shortfall: continuous with the
        // unchoked branch (there pOutlet -> pFloor) and correctly scaled
        // for the secant, unlike a fixed sentinel
        return m.ok ? m.pOutlet - pTarget : pFloor - pTarget;
    };

    // climb the rate axis until a negative sample sits above a positive
    // one; that bracket ends at the largest root
    const double qSeed = std::max(1e-3 * area, 1e-8);
    const double g0 = g(0.0);
    double qLo = 0.0, fLo = g0;
    double qHi = qSeed, fHi = g(qHi);
    int expansions = 0;
    while (!(fHi <= 0.0 && qLo > 0.0))
    {
        if (fHi > 0.0)
        {
            qLo = qHi;
            fLo = fHi;
        }
        else if (qLo <= 0.0 && expansions >= 20)
            break; // no gas-lift dip within reach
        qHi *= 4.0;
        fHi = g(qHi);
        if (++expansions > 60)
        {
            choked = true; // pathological: no rate within range
            return qHi;
        }
    }
    if (qLo <= 0.0)
    {
        // nothing positive above zero: either the static column alone
        // reaches the low side (root near zero) or the pipe is dead
        if (g0 <= 0.0) return 0.0;
        fLo = g0;
    }

    // Illinois secant between qLo (g>0) and qHi (g<0)
    double q = qLo + (qHi - qLo) * fLo / (fLo - fHi);
    for (int it = 0; it < 100; ++it)
    {
        const double fq = g(q);
        if (std::abs(fq) < 1e-7 * pUp) break;
        if (fq > 0.0)
        {
            qLo = q;
            fLo = fq;
            // Illinois: bias the retained endpoint against re-selection
            fLo *= 0.5;
        }
        else
        {
            qHi = q;
            fHi = fq;
            fHi *= 0.5;
        }
        const double qNew = qLo + (qHi - qLo) * fLo / (fLo - fHi);
        if (!(qNew > qLo && qNew < qHi)) q = 0.5 * (qLo + qHi);
        else q = qNew;
        if (std::abs(qHi - qLo) < 1e-9 * std::max(qHi, 1e-30)) break;
    }
    return q;
}

} // namespace

bool solvePipeFlowTwoPhase(const NetworkPipe& pipe,
                           const pvt::BlackOilFluid& fluid, double pFrom,
                           double pTo, PipeFlowResult& out,
                           const std::function<double(double)>* sigmaOfP,
                           double forcedRate)
{
    if (pipeIsAnnulus(pipe))
        cfFatal("twoPhase: pipe '" + pipe.name + "' declares an annulus: the "
                "black-oil march is a circular-bore correlation chain");
    if (pipeIsLiftValve(pipe))
        cfFatal("twoPhase: pipe '" + pipe.name + "' is a gas-lift valve: the "
                "black-oil march carries its own solution gas, and this "
                "increment prices the injection string, not the two-phase "
                "column");
    if (pipeIsRect(pipe))
        cfFatal("twoPhase: pipe '" + pipe.name + "' declares a rectangular "
                "duct: the black-oil march is a circular-bore correlation "
                "chain");
    out = PipeFlowResult{};
    out.name = pipe.name;
    out.regime = -1;
    const double dp = pFrom - pTo;
    out.dpTotal = dp;
    if (!(pipe.length > 0) || !(pipe.diameter > 0))
        return true;

    // 5.76 (A5 increment 2): the case's liquid rheology is the one the
    // black-oil march prices on the mixture wall rate. The three
    // wall-law fields stay on the pipe (no new grammar); every consumer
    // in this function sees the same declaration.
    const Rheology liquidRheology{
        pipe.flowIndex, pipe.consistency, pipe.yieldStress};

    const double sinFwd = pipe.elevation / pipe.length;
    bool forward = dp >= 0.0; // flow from -> to when pFrom is higher
    bool choked = false;
    double q = 0.0;
    double pUp = pFrom, pLow = pTo, sinFlow = sinFwd;
    const bool forced = std::isfinite(forcedRate);

    // The pig's series drop rides the rate law itself: the march is solved
    // to reach pLow + pigConst + pigC q^2, so the seal friction (constant,
    // moving mode) and the stuck gap's orifice law (quadratic in the rate)
    // are folded into the same bracketed root solve -- no outer iteration,
    // and the published drop closes dpTotal = march drop + dpPig exactly.
    // The density the gap is booked at is the march's own upstream no-slip
    // mixture density: the inlet state is rate-independent, so one zero-rate
    // column march at the high-pressure end prices it once per row call.
    // A pipe without a pig runs the original branch with both terms 0.
    double pigConst = 0.0, pigC = 0.0, pigRhoUp = 0.0;
    if (pipe.pigOn)
    {
        // The density the gap is booked at is the no-slip mixture density
        // the flowing march carries at its inlet -- a property of the inlet
        // state that a zero-rate march cannot see (it has no phase ratio to
        // weigh), so it is priced from the plain row solve first.
        const bool fwd0 = dp >= 0.0;
        const double pHigh0 = fwd0 ? pFrom : pTo;
        const double sin0 = fwd0 ? sinFwd : -sinFwd;
        bool ch0 = false;
        const double q0 = twoPhaseRateForDrop(pipe, fluid, pHigh0,
                                              fwd0 ? pTo : pFrom, sin0, ch0,
                                              liquidRheology, sigmaOfP);
        std::vector<double> segSin0;
        if (pipe.surveyOn) segSin0 = surveySegSinOf(pipe, 24);
        const BeggsBrillMarchOut pm0 = marchBeggsBrillPipe(
            fluid, q0, pHigh0, pipe.length, pipeBore(pipe), pipe.roughness,
            sin0, 24, liquidRheology, pipe.flowPattern, sigmaOfP,
            pipe.correlation, nullptr, pipe.hbGriffith,
            pipe.surveyOn ? &segSin0 : nullptr, pipe.variant,
            pipe.userHoldup, pipe.flowPatternMap);
        pigRhoUp = pm0.segRhoM.empty() ? 0.0 : pm0.segRhoM[0];
        if (pipe.pigStuck)
        {
            const double c = pipe.pigCd * pipe.pigGapArea;
            if (c > 0.0) pigC = pigRhoUp / (2.0 * c * c);
        }
        else
        {
            const double a = pipeArea(pipe);
            if (a > 0.0) pigConst = pipe.pigFrictionForce / a;
        }
    }
    // The user device's net series resistance (dpDrop - dpRise) rides the
    // row law as a constant offset, iterated to a fixed point between
    // pricings: an arbitrary machine curve cannot be folded into the
    // bracketed root solve the way the pig's quadratic can, but a frozen
    // constant can, and the damped iteration below lands on the one rate
    // where the row and the machine agree on each other. A pipe without a
    // device prices the row exactly once, with the offset 0, bit for bit.
    std::vector<HeatExchangerSpec> hxSpecs;
    for (std::size_t i = 0; i < pipe.hxPosition.size(); ++i)
    {
        HeatExchangerSpec s;
        int seg = static_cast<int>(pipe.hxPosition[i] / pipe.length * 24.0);
        if (seg < 0) seg = 0;
        if (seg > 23) seg = 23;
        s.segment = seg;
        s.capacity = pipe.hxCapacity[i];
        s.setpoint = pipe.hxSetpoint[i];
        s.controlled = pipe.hxControlled[i] != 0;
        hxSpecs.push_back(s);
    }
    const std::vector<double> segSinVec =
        pipe.surveyOn ? surveySegSinOf(pipe, 24) : std::vector<double>();
    SteadyThermal th;
    const SteadyThermal* pth = nullptr;
    // 5.459 (K1): the two direction-variants of the thermal state, assembled once
    // before any rate solve so the secant and the published profile price the same
    // physics. Field-for-field these are the state 5.144 built; the only difference
    // is which node supplies the entering temperature (5.400).
    SteadyThermal thF, thB;
    auto buildThermalStates = [&]()
    {
        if (!pipe.thermalOn()) return;
        th.jouleThomson = pipe.jouleThomson;
        th.wallHeatTransfer = pipe.wallHeatTransfer;
        th.segmentU = pipe.wallHeatTransferSegments.empty()
                          ? nullptr
                          : &pipe.wallHeatTransferSegments;
        th.wallModel = pipe.wallModel;
        th.wallTemperature = pipe.wallTemperature;
        th.surfaceTemperature = pipe.surfaceTemperature;
        th.geothermalGradient = pipe.geothermalGradient;
        th.heatCapacity = pipe.heatCapacity;
        // 5.476 (OLGA-keys / WALL group): the distributed electric wall source.
        th.powerPerLength = pipe.wallPower;
        // 5.194's switch, widened to the black-oil path by 5.459: the march may now
        // price its own state instead of only reporting it.
        th.propertiesFromTemperature = pipe.pvtTemperatureFeedback;
        // 5.189: an EOS-derived coefficient needs a composition, and the black-oil
        // fluid does not carry one (the parser refuses this at read time; the guard
        // here keeps the invariant local to the march).
        if (pipe.jouleThomsonFromEos)
            cfFatal("steadyNetwork: black-oil march cannot price "
                    "jouleThomson from the EOS: no composition");
        if (pipe.heatExchangerOn()) th.exchangers = &hxSpecs;
        // 5.400 (G6f): the march enters at the temperature of the node its flow came
        // FROM. Uncoupled, both ends are 0 and the datum stands.
        thF = th;
        thB = th;
        thF.temperatureIn = pipe.thermalFromTemperature > 0.0
                                ? pipe.thermalFromTemperature
                                : fluid.temperature;
        thB.temperatureIn = pipe.thermalToTemperature > 0.0
                                ? pipe.thermalToTemperature
                                : fluid.temperature;
    };
    buildThermalStates();
    double dpPig = 0.0;
    BeggsBrillMarchOut m;

    auto priceRow = [&](double dpDev)
    {
        choked = false;
        if (forced)
        {
            // 5.243: the mixed (flow-driven) assembly hands the rate in
            // directly. The reverse solve below is ill-conditioned wherever
            // the line is short and the rate small (the over-pressure that
            // buys one source rate can be micro-pascals); a GIVEN rate has
            // no such knee.
            forward = forcedRate >= 0.0;
            q = std::abs(forcedRate);
        }
        else if (dp >= 0.0)
        {
            // 5.459 (K1): this row's drop is prescribed, so the secant below IS the
            // rate solve, and the march it evaluates is the forward one - hence the
            // forward thermal state, not the (still undecided) `pth`. A passive march
            // leaves propertiesFromTemperature false and this changes nothing.
            q = twoPhaseRateForDrop(pipe, fluid, pFrom, pTo, sinFwd, choked,
                                    liquidRheology, sigmaOfP, pigConst, pigC,
                                    dpDev, pipe.pvtTemperatureFeedback ? &thF
                                                                       : pth);
        }
        else
        {
            // A pressure difference alone cannot express a downhill
            // gravity-driven line. Price both directions once and let the
            // direction with the larger feasible rate carry the pipe; the
            // old high-to-low choice survives whenever the pressure head
            // wins.
            bool chokedF = false, chokedB = false;
            const double qF = twoPhaseRateForDrop(pipe, fluid, pFrom, pTo,
                                                  sinFwd, chokedF,
                                                  liquidRheology, sigmaOfP,
                                                  pigConst, pigC, dpDev, &thF);
            const double qB = twoPhaseRateForDrop(pipe, fluid, pTo, pFrom,
                                                  -sinFwd, chokedB,
                                                  liquidRheology, sigmaOfP,
                                                  pigConst, pigC, dpDev, &thB);
            forward = qF > qB;
            if (forward)
            {
                q = qF;
                choked = chokedF;
            }
            else
            {
                q = qB;
                choked = chokedB;
            }
        }
        pUp = forward ? pFrom : pTo;
        pLow = forward ? pTo : pFrom;
        sinFlow = forward ? sinFwd : -sinFwd;
        dpPig = pigConst + pigC * q * q;

        // 5.144 (G6): the thermal march rides the pressure profile the
        // hydraulics above produced. Nothing declared -> null pointer -> the
        // isothermal march, bit for bit.
        //
        // 5.459 (K1): the state used to be assembled HERE, after the rate solve,
        // because a passive temperature could not move dp and threading it through
        // the secant would have been pure overhead with no number to show for it.
        // That premise is what this increment retires: once the black-oil row prices
        // rho/mu at the temperature it marches to, the secant MUST see the same
        // physics, or the network Newton solves one pipe and publishes another. So
        // both direction-variants of the state are built up front (they differ in
        // exactly one field: which end the stream enters at) and only the choice
        // between them stays here, where the direction is known.
        pth = nullptr;
        if (pipe.thermalOn())
        {
            pth = forward ? &thF : &thB;
            // 5.400 (G6f): unchanged reporting - the march's inlet temperature is
            // only a statement when the network actually handed it an end datum.
            if (pipe.thermalFromTemperature > 0.0 || pipe.thermalToTemperature > 0.0)
                out.marchInletTemperature = pth->temperatureIn;
        }
        m = marchBeggsBrillPipe(
            fluid, q, pUp, pipe.length, pipeBore(pipe), pipe.roughness,
            sinFlow, 24, liquidRheology, pipe.flowPattern, sigmaOfP,
            pipe.correlation, pth, pipe.hbGriffith,
            pipe.surveyOn ? &segSinVec : nullptr, pipe.variant,
            pipe.userHoldup, pipe.flowPatternMap);
    };

    double dpDevice = 0.0;
    CfDeviceOut dev{};
    priceRow(0.0);
    if (pipe.deviceOn)
    {
        // Adaptive fixed point: a straight step converges at the loop gain
        // (fast for a shallow curve on a stiff line); the half-step only
        // engages when successive answers alternate across the freeze, i.e.
        // when the machine curve is steeper than the line's conductance.
        double dpFreeze = 0.0, prevDelta = 0.0;
        bool closed = false;
        for (int it = 0; it < 80; ++it)
        {
            const CfDeviceState st = blackOilDeviceState(
                fluid, m, q, forward, pUp, pLow,
                pipe.thermalOn() ? th.temperatureIn : fluid.temperature);
            dev = cfUserDeviceEvaluate(pipe.device, st);
            const double answer = dev.dpDrop - dev.dpRise;
            const double delta = answer - dpFreeze;
            if (std::abs(delta) <= 1e-9 * std::max(std::abs(dp), 1.0))
            {
                dpDevice = answer;
                closed = true;
                break;
            }
            dpFreeze += (prevDelta != 0.0 && delta * prevDelta < 0.0)
                            ? 0.5 * delta
                            : delta;
            prevDelta = delta;
            priceRow(dpFreeze);
        }
        if (!closed)
            cfFatal("steadyNetwork: pipe '" + pipe.name
                    + "' user device found no operating point with this "
                      "line: the machine curve and the row law did not close "
                      "after 80 iterations (last offset "
                    + std::to_string(dpFreeze) + " Pa)");
        out.deviceShaftPower = dev.shaftPower;
        out.deviceTemperatureRise = dev.temperatureRise;
    }
    out.flowRate = forward ? q : -q;
    out.velocity = m.vmOutlet * (forward ? 1.0 : -1.0);
    out.holdup = m.holdupOutlet;
    out.regime = m.regimeMax;
    out.regimeOutlet = m.regimeOutlet;
    out.regimeFromMapOutlet = m.regimeMapOutlet;
    out.flowPatternMap = pipe.flowPatternMap;
    out.mapRegimeOutlet = m.mapRegimeOutlet;
    out.lambdaOutlet = m.lambdaOutlet;
    out.nfrOutlet = m.nfrOutlet;
    out.patternL1 = m.l1Outlet;
    out.patternL2 = m.l2Outlet;
    out.patternL3 = m.l3Outlet;
    out.patternL4 = m.l4Outlet;
    out.massRate = m.massRate;
    out.temperature = m.temperature; // 5.144 (G6): 0 unless thermal declared
    out.frictionFactor = m.fTpOutlet;
    out.choked = choked || !m.ok;
    // gravity is inside the BB gradient; the pig's series drop and the user
    // device's net resistance are booked out so the row closes on
    // dpTotal = dpFriction + dpPig + dpDevice (both 0 on every plain row,
    // where this is the original statement bit for bit)
    out.dpFriction = dp - dpPig - dpDevice;
    out.dpPig = dpPig;
    out.dpDevice = dpDevice;
    // the published density is the published march's own inlet value (the
    // no-slip mixture density is rate-independent, so it equals the value
    // the folded law was priced on)
    out.pigUpstreamDensity =
        pipe.pigOn ? (m.segRhoM.empty() ? 0.0 : m.segRhoM[0]) : 0.0;
    // 5.158 / 5.159: the final march's per-segment readout profile, copied
    // after every hydraulic number above is set. The slug and risk reports
    // read it back; nothing on this function's answers does.
    out.marchSegPressure = m.segPressure;
    out.marchSegHoldup = m.segHoldup;
    out.marchSegLambda = m.segLambda;
    out.marchSegVm = m.segVm;
    out.marchSegRhoM = m.segRhoM;
    out.marchSegRegime = m.segRegime;
    out.marchSegTemperature = m.segTemperature;
    // 5.459 (K1): the state the black-oil march priced each segment with, when it was
    // asked to price at its own temperature. Empty on every other path, so no existing
    // report line or anchor sees them.
    out.marchSegRhoL = m.segRhoL;
    out.marchSegMuL = m.segMuL;
    out.marchSegRs = m.segRs;
    out.marchSegBo = m.segBo;
    // 5.188 (G6b): the profile's own x grid and the coefficient it priced, so
    // the report can print "at this distance, this p and this T" without
    // re-deriving the march. Both stay empty / 0 on the isothermal path.
    out.marchSegX = m.segX;
    out.marchThermalU = pipe.wallHeatTransfer;
    out.marchOutletPressure = m.pOutlet;

    if (forced)
    {
        // a handed-in rate needs no conductance: the mixed assembly prices
        // the line through the forward march only
        out.conductance = 1e-6;
        return true;
    }
    // conductance dQ/d(dpTotal). One-sided difference probing DEEPER into
    // the live branch: a central difference straddles the static-head knee
    // whenever the low side sits within h of it, and the resulting chord
    // points Newton back into the dead region. From the dead side (q == 0)
    // probe just past the knee so the step can cross it.
    const double h = std::max(1e-4 * std::abs(dp), 1.0);
    double c = 0.0;
    if (q > 0.0)
    {
        bool ch2 = false;
        // 5.425 (T29): fold d(dpDevice)/dp into the slope (see the PVT row). The
        // device's black-oil state is re-asked at the perturbed low end, so the
        // reported conductance is the row+device law's derivative, not the row's
        // own at a frozen offset. No device -> offset stays 0, the old statement.
        double dpDevDeep = dpDevice;
        if (pipe.deviceOn)
        {
            const CfDeviceState st = blackOilDeviceState(
                fluid, m, q, forward, pUp, std::max(pLow - h, 1.0),
                pipe.thermalOn() ? th.temperatureIn : fluid.temperature);
            const CfDeviceOut devP = cfUserDeviceEvaluate(pipe.device, st);
            dpDevDeep = devP.dpDrop - devP.dpRise;
        }
        const double qDeep = twoPhaseRateForDrop(
            pipe, fluid, pUp, std::max(pLow - h, 1.0), sinFlow, ch2,
            liquidRheology, sigmaOfP, pigConst, pigC, dpDevDeep, pth);
        c = (qDeep - q) / h;
    }
    if (!(c > 0.0))
    {
        // below the static head the law is flat at zero flow; probe just
        // past the knee so Newton still gets a usable slope pointing the
        // residual downhill
        const std::vector<double> segSinVec =
            pipe.surveyOn ? surveySegSinOf(pipe, 24) : std::vector<double>();
        const BeggsBrillMarchOut dead =
            marchBeggsBrillPipe(fluid, 0.0, pUp, pipe.length, pipeBore(pipe),
                                pipe.roughness, sinFlow, 24,
                                liquidRheology, pipe.flowPattern, sigmaOfP,
                                pipe.correlation, nullptr, pipe.hbGriffith,
                                pipe.surveyOn ? &segSinVec : nullptr,
                                pipe.variant, pipe.userHoldup,
                                pipe.flowPatternMap);
        const double deficit =
            pLow + pigConst + dpDevice - dead.pOutlet; // missing pressure
        if (deficit > 0.0)
        {
            bool ch2 = false;
            const double probeLow = std::max(dead.pOutlet - 0.01 * pUp, 1.0);
            const double qProbe = twoPhaseRateForDrop(
                pipe, fluid, pUp, probeLow, sinFlow, ch2,
                liquidRheology, sigmaOfP, pigConst, pigC, dpDevice, pth);
            c = qProbe / std::max(pLow + pigConst + dpDevice - probeLow, 1.0);
        }
        if (!(c > 0.0)) c = 1e-6; // keep the network Jacobian nonsingular
    }
    out.conductance = c;
    return true;
}

// 5.158 (P18): the slug-START forecast. March segment i covers the arc
// interval [i ds, (i+1) ds) of the flow direction (ds = length / n, n the
// segments the final march actually ran). A DIP is a strict downhill ->
// uphill change between adjacent trajectory segments; the liquid the march's
// holdup profile carries down the upstream run is pooled on the uphill run
// downstream of the dip,
//   poolVolume = sum_i HL_i A overlap_i,  criterion = poolVolume / (A L_up),
// and the verdict is slug-start when the upstream run's own march segment is
// SEGREGATED (the stratified flow that actually drains to the dip; the
// transition band is not a statement that liquid reaches it) and the pooled
// level reaches the declared fill threshold. A pure report: the march never
// reads any of this back.
SlugReadout slugReadoutOf(const NetworkPipe& pipe, const PipeFlowResult& flow)
{
    SlugReadout r;
    r.pipeName = pipe.name;
    if (!pipe.slugDeclared || pipe.slugTrajectory.size() < 2) return r;
    const int n = static_cast<int>(flow.marchSegHoldup.size());
    if (n < 1 || !(pipe.length > 0.0) || !(pipe.diameter > 0.0)) return r;
    const double area = 0.25 * M_PI * pipe.diameter * pipe.diameter;
    const double ds = pipe.length / static_cast<double>(n);
    r.fillThreshold = pipe.slugFillThreshold;

    // cumulative arc positions of the trajectory
    std::vector<double> s0(pipe.slugTrajectory.size() + 1, 0.0);
    for (std::size_t k = 0; k < pipe.slugTrajectory.size(); ++k)
        s0[k + 1] = s0[k] + pipe.slugTrajectory[k].length;

    for (std::size_t k = 0; k + 1 < pipe.slugTrajectory.size(); ++k)
    {
        const double aUp = pipe.slugTrajectory[k].angleDeg;
        const double aDn = pipe.slugTrajectory[k + 1].angleDeg;
        if (!(aUp < 0.0 && aDn > 0.0)) continue; // strict - -> +
        SlugDipReadout d;
        d.s = s0[k + 1];
        // the march segment holding the upstream run's midpoint: its regime
        // says whether the liquid actually drains down to the dip
        const double smid = 0.5 * (s0[k] + s0[k + 1]);
        int im = static_cast<int>(smid / ds);
        if (im < 0) im = 0;
        if (im > n - 1) im = n - 1;
        d.regime = flow.marchSegRegime[static_cast<std::size_t>(im)];
        d.regimeOk = d.regime == 0;
        // pool the holdup profile over the uphill run's arc interval
        const double upLo = s0[k + 1];
        const double upHi = s0[k + 2];
        double vol = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const double segLo = i * ds;
            const double segHi = (i + 1) * ds;
            const double ov = std::min(upHi, segHi) - std::max(upLo, segLo);
            if (ov > 0.0)
                vol += flow.marchSegHoldup[static_cast<std::size_t>(i)]
                     * area * ov;
        }
        d.volume = vol;
        d.criterion = vol / (area * pipe.slugTrajectory[k + 1].length);
        d.slugStart = d.regimeOk && d.criterion >= r.fillThreshold;
        r.dips.push_back(d);
    }
    return r;
}

// 5.159 (P22): the erosion / hydrate / corrosion readout, priced entirely
// from the march's own per-segment profile. Erosion is the API RP 14E form
// Ve = C / sqrt(rho_m): C is quoted in the published field-unit convention
// (ft/s at lb/ft3), so the SI mixture density is converted with the exact
// 1 lb/ft3 = 16.0184634 kg/m3 and the ft/s result with 0.3048. The hydrate
// line is the declared Clausius-Clapeyron dissociation temperature at each
// segment's pressure against the segment's temperature (the march's own when
// the pipe carries thermal physics, the fluid's isothermal one otherwise);
// the subcooling Teq - T is graded against the declared K bands. Corrosion
// prices the declared CO2 / H2S mole fractions at the HIGHEST march pressure
// against the declared Pa bands, sour at the published 0.5 psia = 3447 Pa
// H2S partial-pressure line. Every number is a report, not a charge.
RiskReadout riskReadoutOf(const NetworkPipe& pipe,
                          const pvt::BlackOilFluid& fluid,
                          const PipeFlowResult& flow)
{
    RiskReadout r;
    r.pipeName = pipe.name;
    if (!pipe.riskDeclared) return r;
    const int n = static_cast<int>(flow.marchSegPressure.size());
    if (n < 1) return r;

    // erosion: the worst vm / Ve segment
    r.erosionOn = true;
    {
        double best = -1.0;
        int over = 0;
        for (int i = 0; i < n; ++i)
        {
            const double rhoLb = flow.marchSegRhoM[static_cast<std::size_t>(i)]
                               / 16.0184634;
            const double velim = rhoLb > 0.0
                ? 0.3048 * pipe.erosionC / std::sqrt(rhoLb)
                : 0.0;
            const double ratio = velim > 0.0
                ? flow.marchSegVm[static_cast<std::size_t>(i)] / velim
                : 0.0;
            if (ratio > 1.0) ++over;
            if (ratio > best)
            {
                best = ratio;
                r.erosionSeg = i;
                r.erosionVm = flow.marchSegVm[static_cast<std::size_t>(i)];
                r.erosionVelim = velim;
                r.erosionRatio = ratio;
            }
        }
        r.erosionOverCount = over;
    }

    // hydrate: the worst segment -- the one with the LARGEST subcooling
    // Teq - T, since formation needs the stream BELOW the dissociation
    // temperature and the margin grows with Teq - T
    if (pipe.hydrateDeclared)
    {
        r.hydrateOn = true;
        double worst = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const double p = flow.marchSegPressure[static_cast<std::size_t>(i)];
            const double teq = pvt::hydrateEquilibriumTemperature(
                p, pipe.hydrateTref, pipe.hydratePRef, pipe.hydrateDH);
            const double t = pipe.thermalOn()
                ? flow.marchSegTemperature[static_cast<std::size_t>(i)]
                : fluid.temperature;
            const double dts = teq - t;
            if (i == 0 || dts > worst)
            {
                worst = dts;
                r.hydrateSeg = i;
                r.hydrateP = p;
                r.hydrateT = t;
                r.hydrateTeq = teq;
                r.hydrateSubcool = dts;
            }
        }
        r.hydrateGrade = r.hydrateSubcool < 0.0
                             ? 0
                             : (r.hydrateSubcool < pipe.hydrateLowK
                                    ? 1
                                    : (r.hydrateSubcool < pipe.hydrateMediumK
                                           ? 2
                                           : 3));
    }

    // corrosion: partial pressures at the highest march pressure
    if (pipe.co2Fraction > 0.0 || pipe.h2sFraction > 0.0)
    {
        r.corrosionOn = true;
        double pMax = flow.marchSegPressure[0];
        for (int i = 1; i < n; ++i)
            pMax = std::max(pMax, flow.marchSegPressure[static_cast<std::size_t>(i)]);
        r.co2Partial = pipe.co2Fraction * pMax;
        r.h2sPartial = pipe.h2sFraction * pMax;
        r.co2Band = r.co2Partial < pipe.co2LowPa
                        ? 0
                        : (r.co2Partial < pipe.co2HighPa ? 1 : 2);
        r.sour = r.h2sPartial >= 3447.0; // 0.5 psia, the published sweet/sour line
    }
    return r;
}

// 5.330 (P22 gap close-out): the SCALE_DEPOSIT profile, the steady-network
// counterpart of the transient 5.275 scaleDeposit{} layer. Same declared
// chemistry (IAP = a(Ca) a(CO3), Ksp(p) = Ksp exp(kp (p - pRef))), same
// saturation map deltaMax * clamp(Omega - 1, 0, 1) -- read on the solved
// march instead of relaxed to over time. The deposit is reported as mass per
// unit bore length: the plated annulus between D and D - 2 delta has area
// pi delta (D - delta), times the declared solid density gives kg/m, and the
// two published field units follow by exact factors (1 kg/m = 1000 gm/m,
// 1 kg/m = 0.3048/0.45359237 lb/ft). At thermodynamic equilibrium -- IAP ==
// Ksp with a flat coefficient -- every Omega is exactly 1 and the whole
// profile is exactly zero. Report only: nothing here charges the march.
ScaleProfileReadout scaleProfileReadoutOf(const NetworkPipe& pipe,
                                          const PipeFlowResult& flow)
{
    ScaleProfileReadout r;
    r.pipeName = pipe.name;
    if (!pipe.scaleReportDeclared) return r;
    const int n = static_cast<int>(flow.marchSegPressure.size());
    if (n < 1) return r;
    r.on = true;

    const double iap = pipe.scaleCalciumActivity * pipe.scaleCarbonateActivity;
    const double ds = pipe.length / n;
    const double d = pipe.diameter;
    r.x.resize(n); r.p.resize(n); r.omega.resize(n);
    r.delta.resize(n); r.gmPerM.resize(n); r.lbPerFt.resize(n);
    double worst = -1.0;
    for (int i = 0; i < n; ++i)
    {
        const double p = flow.marchSegPressure[static_cast<std::size_t>(i)];
        const double ksp = pipe.scaleSolubilityProduct * std::exp(
            pipe.scalePressureCoefficient * (p - pipe.scaleReferencePressure));
        const double omega = ksp > 0.0 ? iap / ksp : 0.0;
        double t = omega - 1.0;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        const double delta = pipe.scaleDeltaMax * t;
        const double kgPerM = pipe.scaleDepositDensity * M_PI * delta
                            * (d - delta);
        r.x[static_cast<std::size_t>(i)] = i * ds;
        r.p[static_cast<std::size_t>(i)] = p;
        r.omega[static_cast<std::size_t>(i)] = omega;
        r.delta[static_cast<std::size_t>(i)] = delta;
        r.gmPerM[static_cast<std::size_t>(i)] = kgPerM * 1000.0;
        r.lbPerFt[static_cast<std::size_t>(i)] = kgPerM * (0.3048 / 0.45359237);
        r.totalMass += kgPerM * ds;
        if (delta > worst) { worst = delta; r.worstSeg = i; }
    }
    return r;
}

// Steady flow assurance: the WAX profile, the steady-network counterpart of
// the transient waxDeposit{} layer. Same published linear precipitation ramp
// between the wax appearance temperature and the declared full-deposition
// floor, read on the solved march instead of relaxed to over time:
//   f_i = clamp((WAT - T_i) / (WAT - floorK), 0, 1)
//   delta_i = deltaMax * f_i
//   kg/m = waxDensity * pi * delta_i * (D - delta_i)   (plated annulus)
// The temperature is the march's own segment temperature where the pipe
// carried thermal physics; where it did not, the readout prices the linear
// interpolation between the inlet and outlet stream temperatures on the same
// segment-inlet grid (constant on an isothermal line) -- the declared basis,
// stated here because it decides the profile. The layer is a report; it
// charges the hydraulics only through the outer fixed point when the case
// asked for feedback.
WaxProfileReadout waxReadoutOf(const NetworkPipe& pipe,
                               const PipeFlowResult& flow,
                               double inletTK, double outletTK)
{
    WaxProfileReadout r;
    r.pipeName = pipe.name;
    if (!pipe.waxDeclared) return r;
    const int n = static_cast<int>(flow.marchSegPressure.size());
    if (n < 1) return r;
    r.on = true;

    const double d = pipe.diameter; // the deposit plates the declared bore
    const double ds = pipe.length / n;
    const double span = pipe.waxAppearanceK - pipe.waxFloorK; // > 0 by parse
    const bool haveT =
        static_cast<int>(flow.marchSegTemperature.size()) == n;
    r.x.resize(n); r.t.resize(n); r.f.resize(n);
    r.delta.resize(n); r.kgPerM.resize(n);
    double worst = -1.0;
    double sum = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const std::size_t k = static_cast<std::size_t>(i);
        const double x = i * ds;
        double t;
        if (haveT && flow.marchSegTemperature[k] > 0.0)
            t = flow.marchSegTemperature[k];
        else
            t = inletTK + (outletTK - inletTK) * (x / pipe.length);
        double f = (pipe.waxAppearanceK - t) / span;
        if (f < 0.0) f = 0.0;
        if (f > 1.0) f = 1.0;
        const double delta = pipe.waxDeltaMax * f;
        const double kgPerM = pipe.waxDensity * M_PI * delta * (d - delta);
        r.x[k] = x; r.t[k] = t; r.f[k] = f;
        r.delta[k] = delta; r.kgPerM[k] = kgPerM;
        r.totalMass += kgPerM * ds;
        sum += delta;
        if (delta > worst) { worst = delta; r.worstSeg = i; }
    }
    r.deltaAvg = sum / n;
    r.effectiveBore = d - 2.0 * r.deltaAvg; // the bore this layer implies
    return r;
}

// Steady flow assurance: the SAND equilibrium bed. The published suspension
// criterion is self-limiting: at or above the critical velocity the bed is
// exactly zero; below it the bed grows until the remaining free channel
// carries the section's own in-situ flux at exactly vc,
//   Q_i = u_i * A_eff   (the flux the march priced, bore-independent)
//   A_free_i = Q_i / vc,  bed area = A_nom - A_free_i
// inverted for the bed height on the circular-segment area
//   A_seg(h) = R^2 acos((R - h)/R) - (R - h) sqrt(2 R h - h^2),  R = D/2
// by bisection to 1e-12 of the bore (A_seg is strictly increasing on
// [0, D], from 0 to the full circle, so the root is unique). The bed
// geometry is priced on the declared bore -- the pipe is the pipe -- and the
// pipe-level equivalent bore sqrt(4 mean(A_free) / pi) preserves the free
// channel's area, hence the velocity that dominates the gradient; the
// wetted-perimeter form of Dh = 4A/P is the second-order correction this
// pipe-level equivalent leaves to the per-segment march.
SandProfileReadout sandReadoutOf(const NetworkPipe& pipe,
                                 const PipeFlowResult& flow)
{
    SandProfileReadout r;
    r.pipeName = pipe.name;
    if (!pipe.sandDeclared) return r;
    const int n = static_cast<int>(flow.marchSegVm.size());
    if (n < 1) return r;
    r.on = true;

    const double d = pipe.diameter;
    const double rr = 0.5 * d;
    const double aNom = 0.25 * M_PI * d * d;
    const double aEff = pipeArea(pipe); // the bore the march priced
    const double vc = pipe.sandCriticalVelocity;
    const double ds = pipe.length / n;
    r.x.resize(n); r.u.resize(n); r.h.resize(n); r.area.resize(n);
    auto segArea = [rr](double h)
    {
        if (h <= 0.0) return 0.0;
        if (h >= 2.0 * rr) return M_PI * rr * rr;
        const double c = rr - h;
        return rr * rr * std::acos(c / rr) - c * std::sqrt(2.0 * rr * h - h * h);
    };
    double freeSum = 0.0;
    double worst = -1.0;
    for (int i = 0; i < n; ++i)
    {
        const std::size_t k = static_cast<std::size_t>(i);
        const double u = flow.marchSegVm[k];
        double h = 0.0;
        if (u < vc)
        {
            double aFree = u * aEff / vc; // = Q_i / vc
            if (aFree > aNom) aFree = aNom;
            if (!(aFree > 0.0)) aFree = 0.0;
            const double target = aNom - aFree;
            double lo = 0.0, hi = d;
            for (int it = 0; it < 200; ++it)
            {
                const double mid = 0.5 * (lo + hi);
                if (segArea(mid) > target) hi = mid; else lo = mid;
                if (hi - lo <= 1e-12 * d) break;
            }
            h = 0.5 * (lo + hi);
        }
        const double bed = segArea(h);
        r.x[k] = i * ds; r.u[k] = u; r.h[k] = h; r.area[k] = bed;
        freeSum += aNom - bed;
        if (h > worst) { worst = h; r.worstSeg = (h > 0.0 ? i : -1); }
    }
    r.freeAreaAvg = freeSum / n;
    r.effectiveBore = std::sqrt(4.0 * r.freeAreaAvg / M_PI);
    r.pricedBore = pipeBore(pipe); // the bore the velocity was read on
    if (pipe.sandFraction > 0.0)
        r.sandMassRate = pipe.sandFraction * std::abs(flow.massRate);
    return r;
}

// Steady flow assurance: the outer fixed point around the untouched network
// solve -- the same wrapper idiom as the coupled-thermal report. Each pass
// solves the network, re-reads every declared pipe's equilibrium layer off
// the solved profile, and hands the reduced bore back to the next pass. The
// stop gate is the largest relative move of a pass (wax: |delta delta| /
// deltaMax; sand: |delta bore| / D) under 1e-6, or 30 passes. The published
// readouts and the hydraulic result belong to the last pass, so the printed
// profiles, the bores and the pipe lines are one and the same solve.
SteadyFlowAssuranceReport
solveSteadyNetworkFlowAssurance(const OneDNetwork& net,
                                const SteadyControls& ctl)
{
    SteadyFlowAssuranceReport rep;
    if (net.thermalCoupling.on)
        cfFatal("steadyNetwork: flow assurance with thermalCoupling: this "
                "fixed point wraps the hydraulic solve and the coupling "
                "wraps it too; two outer loops each moving the state the "
                "other prices on is not this increment's scope");

    bool anyFeedback = false;
    for (const NetworkPipe& p : net.pipes)
        if ((p.waxDeclared && p.waxFeedback) || p.sandDeclared)
            anyFeedback = true;

    OneDNetwork work = net;
    for (NetworkPipe& p : work.pipes) p.boreOverride = 0.0;

    const double datumT = net.hasBlackOil ? net.blackOil.temperature
                          : net.hasPvtFluid ? net.pvtFluid.temperature : 0.0;
    SteadyControls seeded = ctl;
    rep.wax.resize(work.pipes.size());
    rep.sand.resize(work.pipes.size());

    int passes = 0;
    double move = 0.0;
    bool converged = false;
    for (; passes < 30; )
    {
        ++passes;
        rep.hydraulic = solveSteadyNetwork(work, seeded);
        move = 0.0;
        for (std::size_t k = 0; k < work.pipes.size(); ++k)
        {
            const NetworkPipe& pipe = work.pipes[k];
            PipeFlowResult& flow = rep.hydraulic.pipeFlows[k];
            if (pipe.waxDeclared)
            {
                const double tOut = flow.temperature > 0.0
                                      ? flow.temperature : datumT;
                rep.wax[k] = waxReadoutOf(pipe, flow, datumT, tOut);
            }
            if (pipe.sandDeclared)
            {
                rep.sand[k] = sandReadoutOf(pipe, flow);
            }
        }
        if (!anyFeedback) { converged = true; break; }
        // Apply the new bores for the next pass. The wax layer is priced on
        // the temperature profile, which the rate (and hence the bore)
        // barely moves: the straight update is already a contraction and
        // lands in two passes. The sand bed feeds back harder -- the reduced
        // bore raises the velocity that erodes the bed it just grew -- so it
        // advances under half relaxation to stay inside the flow-pattern
        // map's smooth stretches. The reported move is the bore the loop
        // actually applied: for the wax that is 2 * delta delta, so
        // |delta bore| / (2 deltaMax) is the task's |delta delta| / deltaMax
        // gate; for the sand it is |delta bore| / D. Then seed the Newton
        // from this pass so only the moved pipes have to travel.
        for (std::size_t k = 0; k < work.pipes.size(); ++k)
        {
            NetworkPipe& pipe = work.pipes[k];
            const double cur = pipe.boreOverride > 0.0 ? pipe.boreOverride
                                                       : pipe.diameter;
            double applied = cur;
            if (pipe.waxDeclared && pipe.waxFeedback)
                applied = rep.wax[k].effectiveBore;
            else if (pipe.sandDeclared)
                applied = cur + 0.5 * (rep.sand[k].effectiveBore - cur);
            else
                continue;
            const double rel = std::abs(applied - cur)
                             / (pipe.waxDeclared ? 2.0 * pipe.waxDeltaMax
                                                 : pipe.diameter);
            if (rel > move) move = rel;
            pipe.boreOverride =
                (applied > 0.0 && applied < pipe.diameter) ? applied : 0.0;
        }
        if (move < rep.tolerance) { converged = true; break; }
        seeded.pressureSeed = rep.hydraulic.nodePressure;
    }
    rep.iterations = passes > 0 ? passes : 1;
    rep.maxMove = move;
    rep.converged = converged;
    return rep;
}

// D10/D7 (§5.121): the opaque live-flash state owned by a PvtFluid. Kept out
// of the public header so adding the opt-in cannot perturb any include order;
// held by shared_ptr so the network stays copyable.
struct LiveFlashState
{
    pvt::Mixture mix;                  // feed, value semantics
    double T = 0;                      // K
    std::vector<double> parachors;     // SI [N^0.25 m^2.75/mol], feed order
    bool sigmaFromP = false;           // per-station Weinaug-Katz sigma
    // Declared TABULATED LBC critical volumes [m3/mol], feed order. Empty =
    // the historical PR-Zc fallback; a declaration replaces the back-calculation.
    std::vector<double> criticalVolumes;
};

namespace
{
// The PR-Zc fallback now lives in pvt::lbcCriticalVolumes (Viscosity.h);
// declared tabulated Vcs replace it without touching this call site.

/// Lohrenz-Bray-Clark viscosity of one flash phase from the PR molar volume
/// the flash already computed: no second EOS solve, so the checker can
/// re-derive every number from the reported phase state alone.
double lbcOfPhase(const pvt::Mixture& mix, double T, double molarVolume,
                  const std::vector<double>& declaredVcs)
{
    const std::vector<pvt::Component>& comps = mix.components();
    std::vector<double> MWs(comps.size()), Tcs(comps.size()), Pcs(comps.size());
    std::vector<double> Vcs = declaredVcs.empty()
        ? pvt::lbcCriticalVolumes(mix)
        : declaredVcs;
    if (Vcs.size() != comps.size())
        cfFatal("steadyNetwork: LBC criticalVolumes must give one value per component");
    for (std::size_t i = 0; i < comps.size(); ++i)
    {
        MWs[i] = comps[i].molarMass * 1.0e3; // kg/mol -> g/mol
        Tcs[i] = comps[i].Tc;
        Pcs[i] = comps[i].Pc;
    }
    return pvt::lbcViscosity(T, molarVolume, mix.fractions(), MWs, Tcs,
                             Pcs, Vcs);
}
} // namespace

void PvtFluid::evaluateAt(double p, double& rhoOut, double& muOut,
                          double& sigmaOut, double T) const
{
    sigmaOut = 0.0;
    if (!liveFlash)
    {
        rhoOut = pvtLookup(pressure, rho, p);
        muOut = pvtLookup(pressure, mu, p);
        return;
    }

    // 5.194 (G6d): the state temperature. T <= 0 is the feed's own temperature,
    // i.e. exactly the pre-feedback call every existing case makes.
    const LiveFlashState& lf = *liveFlash;
    const double tState = (T > 0.0) ? T : lf.T;
    const pvt::FlashResult r = pvt::tpFlash(lf.mix, tState, p);
    if (!(r.liquidMassDensity > 0.0) || !(r.vapourMassDensity > 0.0))
        cfFatal("pvtLiveFlash: non-positive flash phase density at p="
                + std::to_string(p));

    // Mass fractions carried by the bulk: beta is a MOLE vapour fraction,
    // so weight each phase by (moles x molar mass). In a single-phase flash
    // the two phase densities are equal, which collapses this to rho = the
    // single PR root independently of beta.
    const double beta = r.vaporFraction;
    const double mL = (1.0 - beta) * r.liquidMolarMass;
    const double mV = beta * r.vapourMolarMass;
    const double mtot = mL + mV;
    if (!(mtot > 0.0))
        cfFatal("pvtLiveFlash: zero phase mass at p=" + std::to_string(p));
    const double wL = mL / mtot;
    const double wV = mV / mtot;

    // Homogeneous (no-slip) mixture density: specific volume is mass-
    // fraction weighted. The march's mass rate is fixed by the upstream
    // value of exactly this quantity.
    rhoOut = 1.0 / (wL / r.liquidMassDensity + wV / r.vapourMassDensity);

    // Phase LBC viscosities on the flash's own PR molar volumes, combined
    // with the same mass fractions. Single phase: both phases are the feed
    // and both viscosities are identical.
    pvt::Mixture liq = lf.mix;
    liq.setFractions(r.liquidComposition);
    pvt::Mixture vap = lf.mix;
    vap.setFractions(r.vapourComposition);
    const double muL = lbcOfPhase(liq, tState, r.liquid.molarVolume,
                                  lf.criticalVolumes);
    const double muV = lbcOfPhase(vap, tState, r.vapour.molarVolume,
                                  lf.criticalVolumes);
    muOut = wL * muL + wV * muV;
    if (!(rhoOut > 0.0) || !(muOut > 0.0))
        cfFatal("pvtLiveFlash: non-positive rho/mu at p=" + std::to_string(p));

    // The convenience WK overload would flash again; build it from the phase
    // state already in hand (exactly the same expression as surfaceTension.cpp).
    if (lf.sigmaFromP && lf.parachors.size() == lf.mix.size()
        && !r.singlePhase)
    {
        const double Vml = r.liquidMolarMass / r.liquidMassDensity;
        const double Vmg = r.vapourMolarMass / r.vapourMassDensity;
        sigmaOut = pvt::weinaugKatzSurfaceTension(
            lf.parachors, Vml, Vmg, r.liquidComposition,
            r.vapourComposition);
    }
}

// 5.189: the EOS-derived Joule-Thomson coefficient. The composition is the
// one the case declared; the state is evaluated at the local (T, p). SRK
// carries its own analytic dZ/dT (srkDzDt). Peng-Robinson has no analytic
// derivative in this layer, so its branch takes a central difference of the
// EOS state - documented rather than hidden, and the two routes agree with
// the thermodynamic definition to what tests/unit/srkTests.cpp pins down.
double PvtFluid::eosJouleThomson(double T, double p, double cp, bool srk) const
{
    const LiveFlashState* st = composition ? composition.get() : liveFlash.get();
    if (!st || !(cp > 0.0) || !(T > 0.0) || !(p > 0.0)) return 0.0;
    if (srk) return pvt::srkJouleThomson(st->mix, T, p, cp);
    const double h = 1e-4 * T;
    const double dZ = (pvt::pengRobinsonState(st->mix, T + h, p).Z
                       - pvt::pengRobinsonState(st->mix, T - h, p).Z)
                      / (2.0 * h);
    // mass-specific c_p, so the molar volume's M appears (see Srk.h)
    return pvt::kGasConstant * T * T * dZ / (p * st->mix.molarMass() * cp);
}

double PvtFluid::density(double p) const
{
    double rho = 0, mu = 0, sigma = 0;
    evaluateAt(p, rho, mu, sigma);
    return rho;
}

double PvtFluid::densityDerivative(double p) const
{
    const std::size_t n = pressure.size();
    if (n < 2 || liveFlash) return 0.0;
    if (!(p > pressure[0])) return 0.0;
    if (p >= pressure[n - 1]) return 0.0;
    std::size_t lo = 0, hi = n - 1;
    while (hi - lo > 1)
    {
        const std::size_t mid = (lo + hi) / 2;
        if (pressure[mid] <= p) lo = mid;
        else hi = mid;
    }
    const double dp = pressure[hi] - pressure[lo];
    return dp > 0.0 ? (rho[hi] - rho[lo]) / dp : 0.0;
}

double PvtFluid::viscosity(double p) const
{
    double rho = 0, mu = 0, sigma = 0;
    evaluateAt(p, rho, mu, sigma);
    return mu;
}

double PvtFluid::surfaceTension(double p) const
{
    double rho = 0, mu = 0, sigma = 0;
    evaluateAt(p, rho, mu, sigma);
    return sigma;
}

namespace
{

/// Segment-wise march of the local mechanical-energy balance
/// dp/ds = -rho(p) g sinFlow - f(rho v, mu(p)) rho v |v| / (2D)
///         + rho(p) g H(q)/L
/// from pUp toward the far end, with rho/mu evaluated at the segment-start
/// pressure and the valve K spread uniformly over the segments. The mass
/// rate is fixed by the UPSTREAM density (w = rho(pUp) q), so the local
/// velocity grows as the fill expands along the pipe; with a constant
/// table every segment reproduces the constant-property law exactly and
/// the march coincides with solvePipeFlow's implicit pipe law.
struct PvtMarchOut
{
    bool ok = false;
    double pOutlet = 0;
    double velocity = 0; // outlet velocity, flow direction
    double reynolds = 0; // outlet conditions, as in the BB march
    double friction = 0;
    double sigmaOutlet = 0; // D10/D7: WK sigma at the last station (0 otherwise)
    // 5.144 (G6): outlet temperature of the PASSIVE thermal march; 0 when
    // no SteadyThermal was handed, the isothermal march, bit for bit.
    double temperature = 0;
    // 5.188 (G6b) / 5.189: the same per-segment profile the black-oil march
    // publishes, so the thermal report reads the same shape on both paths.
    // Filled on every march; copied to the result only when thermal is on.
    std::vector<double> segX, segPressure, segTemperature;
    // 5.234 (H3): the QMOM march's statement -- the population at the outlet
    // (after every segment's residence-time advance), the Sauter diameter
    // there, and the clean / Brinkman viscosities the LAST segment charged.
    // Inert (false / zeros) on every undeclared pipe.
    bool qmomOn = false;
    double qmomM0 = 0, qmomM1 = 0, qmomM2 = 0, qmomM3 = 0;
    double qmomD32 = 0;
    double qmomMuBase = 0;
    double qmomMuEff = 0;
};

/// 5.234 (H3): the constant-kernel Smoluchowski moment source of §5.107,
/// restated here from src/3d/src/dpm/qmom.cpp `coagulationSource` (cross-layer
/// include of the 3D fvm header from the 1D kernel is not available):
///   dM0/dt = -beta M0^2 / 2   (number density lost to pairs)
///   dM1/dt = 0                (total droplet volume is conserved)
///   dM2/dt = beta M1^2        (area moment gains)
///   dM3/dt = 3 beta M1 M2     (volume-weighted moment gains)
/// The checker re-derives these four rates independently.
void qmomCoagulationSource(const double m[4], double beta, double dm[4])
{
    dm[0] = -0.5 * beta * m[0] * m[0];
    dm[1] = 0.0;
    dm[2] = beta * m[1] * m[1];
    dm[3] = 3.0 * beta * m[1] * m[2];
}

/// pStart (5.156, P10): the pressure the march BEGINS at when a compressor
/// sits at the upstream end of the line -- pUp * PR(|q|), decided by the
/// caller inside the rate solve so the curve rides with the secant. The mass
/// rate stays booked at the REAL pUp density (the machine takes what the node
/// holds), which is the declared simplification of this increment. 0 = no
/// machine: the march starts at pUp and every existing number is bit for bit.
/// 5.194 (G6d): the density the march books its mass rate at -- the ENTRY
/// state, not the table's. Without the switch this is `fluid.density(pUp)`,
/// the pre-feedback path bit for bit. With it the entry state is (pUp, T_in),
/// because that is the state the stream actually arrives in and the mass it
/// carries is fixed there: a feedback march whose inlet mass used the table's
/// single-temperature density would book a mass the pipe never sees.
double pvtEntryDensity(const NetworkPipe& pipe, const PvtFluid& fluid,
                       double pUp, const SteadyThermal* thermal)
{
    if (!pipe.pvtTemperatureFeedback) return fluid.density(pUp);
    double rhoIn = 0.0, muIn = 0.0, sgIn = 0.0;
    fluid.evaluateAt(pUp, rhoIn, muIn, sgIn,
                     thermal ? thermal->temperatureIn : 0.0);
    return rhoIn;
}

PvtMarchOut marchPvtPipe(const NetworkPipe& pipe, const PvtFluid& fluid,
                         double qIn, double pUp, double sinFlow, int nSeg,
                         std::vector<PvtFlashStation>* stations = nullptr,
                         const SteadyThermal* thermal = nullptr,
                         double pStart = 0.0)
{
    if (pipeIsAnnulus(pipe))
        cfFatal("pvtMarch: pipe '" + pipe.name + "' declares an annulus: the "
                "PVT march is a circular-bore correlation chain");    if (pipeIsRect(pipe))
        cfFatal("pvtMarch: pipe '" + pipe.name + "' declares a rectangular "
                "duct: the PVT march is a circular-bore correlation chain");
    // 5.476 (OLGA-keys / ELASTIC): the march's flow area is pipeArea (the
    // elastic scale included; 1.0 on every rigid pipe, bit for bit).
    const double area = pipeArea(pipe);
    // 5.194 (G6d): the conserved mass rate is booked at the ENTRY state; the
    // feedback switch is what makes that state (pUp, T_in) instead of the
    // table's single-temperature density.
    const double rhoEntry = pvtEntryDensity(pipe, fluid, pUp, thermal);
    const double massRate = rhoEntry * qIn;
    const double ds = pipe.length / nSeg;
    // 5.193 (G9): the march reads the pipe's own survey when it has one, so a
    // build section and a lateral each pay their own gravity. Without a
    // survey this is the pipe's single slope for every segment -- the
    // pre-survey path bit for bit.
    const std::vector<double> segSinVec =
        pipe.surveyOn ? surveySegSinOf(pipe, nSeg) : std::vector<double>();
    const std::vector<double>* segSin = pipe.surveyOn ? &segSinVec : nullptr;
    const double headPerM = machineHeadOf(pipe, qIn, rhoEntry) / pipe.length;
    const double pFloor = std::max(0.02 * pUp, 1000.0);
    if (thermal && thermal->segmentU
        && static_cast<int>(thermal->segmentU->size()) != nSeg)
        cfFatal("pvtMarch: SteadyThermal segmentU needs exactly one entry "
                "per march segment");
    PvtMarchOut m;
    double p = pStart > 0.0 ? pStart : pUp;
    double t = thermal ? thermal->temperatureIn : 0.0;
    // 5.234 (H3): the population the march carries, in the pipe's own frame.
    // Undeclared, qm is never read and every number below is bit for bit.
    double qm[4] = {pipe.qmomM0, pipe.qmomM1, pipe.qmomM2, pipe.qmomM3};
    if (pipe.qmomOn) m.qmomOn = true;
    for (int i = 0; i < nSeg; ++i)
    {
        // D10/D7: one flash per station when liveFlash is set. On the table
        // path evaluateAt returns exactly pvtLookup(pressure,rho/mu,p), so
        // this is bit-for-bit the original march.
        double rho = 0, mu0 = 0, sigma = 0;
        // 5.194 (G6d): with the switch the properties are evaluated at the
        // temperature the march has REACHED (the segment's own inlet T, from
        // the previous step's advance), which is what makes this a coupled
        // march. Without it T reads 0 and the feed's snapshot is used, bit for
        // bit. The stage temperature is the one the previous segment left, so
        // the coupling is the same first-order Euler the rest of the march is.
        const double tState = pipe.pvtTemperatureFeedback ? t : 0.0;
        fluid.evaluateAt(p, rho, mu0, sigma, tState);
        const double v = massRate / (rho * area);
        // 5.234 (H3): the population first takes this segment's residence
        // time, then the segment charges the viscosity it has reached. No
        // flow means no residence time: the moments do not evolve and the
        // pipe charges the declared state's viscosity.
        if (pipe.qmomOn)
        {
            const double av = std::abs(v);
            if (av > 0.0)
            {
                double dm[4];
                qmomCoagulationSource(qm, pipe.qmomBeta, dm);
                const double dt = ds / av;
                for (int k = 0; k < 4; ++k) qm[k] += dt * dm[k];
            }
        }
        // 5.76 (A5 increment 2): the PVT table supplies the pressure-
        // dependent Newtonian baseline; a declared rheology reprices it on
        // this segment's wall rate. No declaration returns the table value
        // bit for bit (the whole PVT suite is that witness).
        double mu = wallRateApparentViscosityPaS(
            Rheology{pipe.flowIndex, pipe.consistency, pipe.yieldStress},
            8.0 * std::abs(v) / pipe.diameter, mu0);
        // 5.234 (H3): the Sauter feedback. Past the declared diameter the
        // emulsion is Brinkman's; below it the clean table viscosity stands.
        if (pipe.qmomOn)
        {
            const double d32 = qm[2] > 0.0 ? qm[3] / qm[2] : 0.0;
            const double phi = pipe.qmomPhiFromM0 > 0.0
                                 ? pipe.qmomPhiFromM0 * qm[0]
                                 : pipe.qmomPhi;
            m.qmomMuBase = mu;
            if (d32 > pipe.qmomDThreshold) mu *= (1.0 + 2.5 * phi);
            m.qmomMuEff = mu;
            m.qmomM0 = qm[0]; m.qmomM1 = qm[1];
            m.qmomM2 = qm[2]; m.qmomM3 = qm[3];
            m.qmomD32 = d32;
        }
        const double re = rho * v * pipe.diameter / mu;
        const double f = churchillFriction(re, pipe.roughness / pipe.diameter);
        m.velocity = v;
        m.reynolds = re;
        m.friction = f;
        m.sigmaOutlet = sigma;
        if (stations && fluid.liveFlash)
            stations->push_back(PvtFlashStation{p, rho, mu, sigma});
        const double sinI = segSin ? (*segSin)[static_cast<std::size_t>(i)]
                                   : sinFlow;
        const double dp = rho * kGravity * sinI * ds
            + (f * ds / pipe.diameter + pipe.valveK / nSeg) * rho * v * v / 2.0
            - rho * kGravity * headPerM * ds;
        // Acceleration: with the mass rate booked at the entry density, an
        // expanding fill accelerates and the momentum flux rho v^2 grows.
        // The segment pays that increase; without it a gas that expands a
        // lot under-prices the drop. rho_out is solved from the same table
        // state the march already uses, so an incompressible fill (rho_out
        // == rho) reproduces the old march bit for bit.
        double pOut = p - dp;
        for (int it = 0; it < 4; ++it)
        {
            // Floor guard before the outlet-state flash: the old march priced
            // properties at the ENTRY pressure only and never re-queried the
            // segment tail, so a high-rate bisection probe that crossed the
            // floor downstream could not feed an unsound pressure to the PVT
            // layer. The acceleration fixed point re-flashes the tail instead,
            // so a tail that has reached (or slipped past) the floor must not
            // be handed to tpFlash: break out of the fixed point and leave the
            // clipped value to the existing hitFloor path below, the same
            // treatment the old march gave a floor-crossing segment.
            if (!(pOut > pFloor)) break;
            double rhoOut = 0, muOut = 0, sigmaOut = 0;
            fluid.evaluateAt(pOut, rhoOut, muOut, sigmaOut, tState);
            if (!(rhoOut > 0.0)) break;
            const double accelDrop = massRate * massRate / (area * area)
                                   * (1.0 / rhoOut - 1.0 / rho);
            const double pTry = p - dp - accelDrop;
            if (std::abs(pTry - pOut)
                <= 1e-12 * std::max(1.0, std::abs(pOut)))
            {
                pOut = pTry;
                break;
            }
            pOut = pTry;
        }
        m.segX.push_back(i * ds);
        m.segPressure.push_back(p);
        m.segTemperature.push_back(t);
        const double pOld = p;
        p = pOut;
        const bool hitFloor = !(p > pFloor);
        if (hitFloor) p = pFloor;
        // 5.144 (G6): the passive thermal step, shared with the black-oil
        // march so the two paths price the same law.
        if (thermal)
            t = steadyThermalAdvance(*thermal, t, pOld, p, i, ds, sinI,
                                     massRate);
        if (hitFloor)
        {
            m.pOutlet = pFloor;
            m.temperature = t;
            return m; // ok stays false: the fill cannot carry this rate
        }
    }
    m.ok = true;
    m.pOutlet = p;
    m.temperature = t;
    return m;
}

/// Rate landing the march on pLow via Illinois. The loss grows without
/// bound in |q| (friction + the pump curve falling) while the static head
/// stays bounded, so the law is monotone with a single root: a plain
/// expanding bracket finds it, unlike the U-shaped two-phase gradient.
double pvtRateForDrop(const NetworkPipe& pipe, const PvtFluid& fluid,
                      double pUp, double pLow, double sinFlow, bool& choked,
                      bool boostUp = false,
                      const SteadyThermal* thermal = nullptr,
                      double dpDevice = 0.0)
{
    choked = false;
    const double pFloor = std::max(0.02 * pUp, 1000.0);
    // 5.156 (P10): with a compressor at the `from` end the machine's boost
    // rides inside the rate solve, where the curve can read the trial rate.
    // Forward flow (boostUp) starts the march at pUp * PR(q); reverse flow
    // lands on pLow * PR(q) -- the same statement, pFrom * PR, seen from the
    // end the flow enters. A bare pipe reads PR == 1 and both ends stay the
    // numbers they were, bit for bit. The user device's net series
    // resistance is folded in as a frozen constant (the row iterates it to
    // a fixed point); 0 on every pipe without one, bit for bit.
    auto g = [&](double q)
    {
        const double pr = compressorRatioOf(pipe, q);
        const double start = boostUp ? pUp * pr : 0.0;
        const double target = (boostUp ? pLow : pLow * pr) + dpDevice;
        const PvtMarchOut m =
            marchPvtPipe(pipe, fluid, q, pUp, sinFlow, 24, nullptr, thermal,
                         start);
        // floor-crossing marches return the floor shortfall: continuous
        // with the unchoked branch and correctly scaled for the secant
        return m.ok ? m.pOutlet - target : pFloor - target;
    };

    const double qSeed = std::max(1e-3 * pipeArea(pipe), 1e-8);
    const double g0 = g(0.0);
    if (g0 <= 0.0) return 0.0; // the static column alone reaches the low side

    double qLo = 0.0, fLo = g0;
    double qHi = qSeed, fHi = g(qHi);
    int expansions = 0;
    while (fHi > 0.0)
    {
        qLo = qHi;
        fLo = fHi;
        qHi *= 4.0;
        fHi = g(qHi);
        if (++expansions > 60)
        {
            choked = true; // no rate within reach lands on the low side
            return qHi;
        }
    }

    double q = qLo + (qHi - qLo) * fLo / (fLo - fHi);
    for (int it = 0; it < 100; ++it)
    {
        const double fq = g(q);
        if (std::abs(fq) < 1e-12 * pUp) break;
        if (fq > 0.0)
        {
            qLo = q;
            fLo = fq;
            // Illinois: bias the retained endpoint against re-selection
            fLo *= 0.5;
        }
        else
        {
            qHi = q;
            fHi = fq;
            fHi *= 0.5;
        }
        const double qNew = qLo + (qHi - qLo) * fLo / (fLo - fHi);
        if (!(qNew > qLo && qNew < qHi)) q = 0.5 * (qLo + qHi);
        else q = qNew;
        if (std::abs(qHi - qLo) < 1e-12 * std::max(qHi, 1e-30)) break;
    }
    return q;
}

/// Gas-lift valve (5.89, D1 increment 3): the injection string's endpoint. Two
/// published closures run in order and neither borrows from the other. The
/// bellows force balance reads the injection pressure `pFrom` against the
/// tubing pressure `pTo` and says whether the port is open; the isentropic
/// nozzle then reads the gas at the state it actually sits in -- the density
/// the PVT table gives at pFrom, which is why this element cannot live on a
/// constant-property fill. The rate is reported at that same upstream density,
/// so `massRate / flowRate` is rho(pFrom) by construction and the node balance
/// downstream carries the volume the tubing sees.
///
/// The open/closed switch is discontinuous, and a steady solve has no history
/// to resolve it with: below Pvc the valve is shut, at or above Pvo it is open,
/// and in between it is reported as sitting in its own spread and priced shut.
/// Pricing it *open* there would invent flow the manufacturer's force balance
/// never authorized; the disposition token is what makes the band visible on
/// the readout instead of a silent zero.
void solveLiftValvePvt(const NetworkPipe& pipe, const PvtFluid& fluid,
                       double pFrom, double pTo, PipeFlowResult& out)
{
    const double area = 0.25 * M_PI * pipe.diameter * pipe.diameter;
    const GasLiftValve valve{pipe.liftDomePressure, pipe.liftAreaRatio,
                             pipe.liftSpringPressure, area,
                             pipe.liftDischargeCoeff, pipe.liftKappa};

    const GasLiftValveThresholds th = gasLiftValveThresholds(valve, pTo);
    out.valveOpeningPressure = th.openingPressure;
    out.valveClosingPressure = th.closingPressure;
    out.valveSpread = th.spread;
    out.valveProductionEffect = th.productionEffect;
    out.valveTestRackOpening = th.testRackOpening;
    const bool opens = pFrom >= th.openingPressure;
    out.valveDisposition = opens ? 1
                       : (pFrom <= th.closingPressure ? 0 : 2);

    const double rhoUp = fluid.density(pFrom);
    double q = 0;
    if (opens)
    {
        const GasLiftValveFlow fl = gasLiftValveFlow(valve, pFrom, rhoUp, pTo);
        out.valveChoked = fl.choked;
        out.choked = fl.choked;
        out.massRate = fl.massRate;
        q = fl.massRate / rhoUp;
    }
    out.flowRate = q;
    // The bore velocity referred to the density the volume rate is priced at,
    // which is the manifold's, not the throat's: a choked port runs sonic at a
    // throat density well below this one, and this row does not pretend to
    // march to it.
    out.velocity = q / area;
    out.reynolds = fluid.mu.empty()
                       ? 0.0
                       : rhoUp * std::abs(out.velocity) * pipe.diameter
                       / fluid.viscosity(pFrom);
    out.frictionFactor = 0; // no wall law is priced here
    // The whole drop is the port's: a point element has no wall to rub against,
    // so dpTotal = dpValve and dpFriction stays the zero it was born as. Read
    // as the march reads it, the drop adds up.
    out.dpValve = out.dpTotal;

    // dQ/d(dpTotal) at fixed injection pressure, the same convention as the
    // marched pipe law. A choked port is deliberately flat: it has stopped
    // listening to the downstream, and for a gas whose density rides with its
    // pressure it has stopped listening upstream in VOLUME terms too (its mass
    // rate rides with the manifold, its volume rate does not). A shut port
    // listens to nothing. Both keep a floor so a manifold of nothing but shut
    // ports still has a Jacobian, but the floor is not the pipe law's 1e-6:
    // the marched lines here slope at 1e-7, and a dead valve modelled as
    // sixty times stiffer than every live pipe in the network is a lie Newton
    // will step by.
    const double h = std::max(1e-4 * std::abs(out.dpTotal), 1.0);
    double c = 0;
    if (q > 0)
    {
        const double pHighProbe = pTo + h;
        const double pLowProbe = std::max(pTo - h, 1.0);
        const GasLiftValveFlow fp =
            gasLiftValveFlow(valve, pFrom, rhoUp, pLowProbe);
        const GasLiftValveFlow fm =
            gasLiftValveFlow(valve, pFrom, rhoUp, pHighProbe);
        c = (fp.massRate - fm.massRate) / rhoUp / (pHighProbe - pLowProbe);
    }
    if (!(c > 0)) c = 1e-12; // keep the network Jacobian nonsingular
    out.conductance = c;
}

} // namespace

static double pvtMarchOutletPressure(const NetworkPipe& pipe,
                                     const PvtFluid& fluid, double qIn,
                                     double pUp, double sinFlow,
                                     const SteadyThermal* thermal)
{
    return marchPvtPipe(pipe, fluid, qIn, pUp, sinFlow, 24, nullptr,
                        thermal, 0.0).pOutlet;
}

// 5.477 (HX2P): fold the two-pass exchanger's duty into the passive steady
// thermal march after the hydraulic solve. Each stream's inlet state is the
// march's own (the upstream node's temperature under thermalCoupling, else
// the fluid datum), its heat capacity rate is C = rho(pUp) |q| c_p, and the
// duty is the declared effectiveness-NTU law
//   Q = eps * C_min * (T_hot,in - T_cold,in)
// booked at the last segment of each pipe's march (m c_p dT = -Q hot,
// +Q cold), the same point booking heatExchanger{} uses. The hydraulic numbers
// are untouched (the parser refuses the feedback paths, so the marches are
// passive here). A dead stream (C = 0), zero UA / zero effectiveness, or a
// zero temperature difference leaves both profiles bit for bit.
void applyHxTwoPassSteady(const OneDNetwork& net, SteadyNetworkResult& res)
{
    const HxTwoPassSpec& hx = net.hxTwoPass;
    if (!hx.declared) return;
    const std::size_t kHot = static_cast<std::size_t>(hx.hotPipe);
    const std::size_t kCold = static_cast<std::size_t>(hx.coldPipe);
    const NetworkPipe& ph = net.pipes[kHot];
    const NetworkPipe& pc = net.pipes[kCold];
    const PipeFlowResult& fh = res.pipeFlows[kHot];
    const PipeFlowResult& fc = res.pipeFlows[kCold];

    struct Side
    {
        double tIn = 0, c = 0, q = 0, pUp = 0, sinFlow = 0;
        bool fwd = true;
    };
    auto sideOf = [&](const NetworkPipe& pipe, const PipeFlowResult& fr)
        -> Side
    {
        Side s;
        s.q = std::fabs(fr.flowRate);
        s.fwd = fr.flowRate >= 0.0;
        const label iUp = s.fwd ? pipe.from : pipe.to;
        s.pUp = res.nodePressure[static_cast<std::size_t>(iUp)];
        const double tNode = s.fwd ? pipe.thermalFromTemperature
                                   : pipe.thermalToTemperature;
        s.tIn = tNode > 0.0 ? tNode : net.pvtFluid.temperature;
        const double sinFwd = pipe.length > 0.0
                                ? pipe.elevation / pipe.length : 0.0;
        s.sinFlow = s.fwd ? sinFwd : -sinFwd;
        s.c = net.pvtFluid.density(s.pUp) * s.q * pipe.heatCapacity;
        return s;
    };
    const Side sh = sideOf(ph, fh);
    const Side sc = sideOf(pc, fc);
    if (!(sh.c > 0.0) || !(sc.c > 0.0)) return; // dead side: no duty
    const double cMin = std::min(sh.c, sc.c);
    const double cMax = std::max(sh.c, sc.c);
    const double eps = hxTwoPassEffectiveness(hx, cMin, cMax);
    const double Q = eps * cMin * (sh.tIn - sc.tIn);
    if (Q == 0.0) return;

    auto remarch = [&](const NetworkPipe& pipe, std::size_t k,
                       const Side& s, double duty)
    {
        if (!pipe.thermalOn() || !(pipe.length > 0.0)) return;
        SteadyThermal th;
        th.temperatureIn = s.tIn;
        th.jouleThomson = pipe.jouleThomson;
        th.wallHeatTransfer = pipe.wallHeatTransfer;
        th.segmentU = pipe.wallHeatTransferSegments.empty()
                          ? nullptr : &pipe.wallHeatTransferSegments;
        th.wallModel = pipe.wallModel;
        th.wallTemperature = pipe.wallTemperature;
        th.surfaceTemperature = pipe.surfaceTemperature;
        th.geothermalGradient = pipe.geothermalGradient;
        th.heatCapacity = pipe.heatCapacity;
        th.powerPerLength = pipe.wallPower;
        th.propertiesFromTemperature = false;
        th.jtOfState = nullptr;
        std::vector<HeatExchangerSpec> specs;
        for (std::size_t i = 0; i < pipe.hxPosition.size(); ++i)
        {
            HeatExchangerSpec sp;
            int seg = static_cast<int>(pipe.hxPosition[i] / pipe.length * 24.0);
            if (seg < 0) seg = 0;
            if (seg > 23) seg = 23;
            sp.segment = seg;
            sp.capacity = pipe.hxCapacity[i];
            sp.setpoint = pipe.hxSetpoint[i];
            sp.controlled = pipe.hxControlled[i] != 0;
            specs.push_back(sp);
        }
        HeatExchangerSpec sp;
        sp.segment = 23;
        sp.capacity = duty;
        sp.setpoint = 0.0;
        sp.controlled = true;
        specs.push_back(sp);
        th.exchangers = &specs;
        const PvtMarchOut m = marchPvtPipe(pipe, net.pvtFluid, s.q, s.pUp,
                                           s.sinFlow, 24, nullptr, &th);
        if (!m.ok) return; // floor-crossing march: keep the accepted numbers
        PipeFlowResult& out = res.pipeFlows[k];
        out.temperature = m.temperature;
        if (pipe.thermalOn())
        {
            out.marchSegX = m.segX;
            out.marchSegPressure = m.segPressure;
            out.marchSegTemperature = m.segTemperature;
            out.marchThermalU = pipe.wallHeatTransfer;
            out.marchOutletPressure = m.pOutlet;
        }
    };
    remarch(ph, kHot, sh, -Q);
    remarch(pc, kCold, sc, +Q);
}


bool solvePipeFlowPvt(const NetworkPipe& pipe, const PvtFluid& fluid,
                      double pFrom, double pTo, PipeFlowResult& out)
{
    out = PipeFlowResult{};
    out.name = pipe.name;
    out.regime = -1;
    const double dp = pFrom - pTo;
    out.dpTotal = dp;
    if (pipeIsLiftValve(pipe))
    {
        solveLiftValvePvt(pipe, fluid, pFrom, pTo, out);
        return true;
    }
    if (!(pipe.length > 0) || !(pipe.diameter > 0)
        || fluid.pressure.size() < 2)
        return true;

    // 5.156 (P10): a compressor at the `from` end still biases the direction
    // by its shutoff boost, but a bare pipe (and a machine that cannot lift
    // the pressure side) no longer reads the direction off the pressure
    // difference alone: both directions are priced and the larger feasible
    // rate carries the line, so a downhill gravity-driven pipe is expressible.
    const double pr0 = compressorRatioOf(pipe, 0.0);
    const double sinFwd = pipe.elevation / pipe.length;

    // 5.144 (G6): the steady temperature march. Its T is PASSIVE unless
    // 5.194's feedback switch is on -- and when it is, the RATE SOLVE reads it
    // too (rho/mu at the reached T move dp), so the struct has to be built
    // before the rate solve instead of after it. Building it earlier cannot
    // move an answer by itself: T reaches dp only through the feedback switch,
    // and the unswitched march never reads `thermal` for a property.
    // 5.400 (G6f): with a COUPLED node field the two candidate directions of
    // 5.156 enter at two different nodes, so each direction is handed its own
    // struct and its own inlet temperature. Absent a coupled field both ends
    // are the stream datum and the pair is bit for bit the single struct the
    // 5.156 pricing used -- the same numbers, carried in one more copy.
    SteadyThermal thF, thB;
    const SteadyThermal* pthF = nullptr;
    const SteadyThermal* pthB = nullptr;
    std::function<double(double, double)> jtFn; // 5.189: outlives the march
    std::vector<HeatExchangerSpec> hxSpecs;
    if (pipe.thermalOn())
    {
        thF.temperatureIn = pipe.thermalFromTemperature > 0.0
                                ? pipe.thermalFromTemperature
                                : fluid.temperature;
        thB.temperatureIn = pipe.thermalToTemperature > 0.0
                                ? pipe.thermalToTemperature
                                : fluid.temperature;
        thF.jouleThomson = thB.jouleThomson = pipe.jouleThomson;
        thF.wallHeatTransfer = thB.wallHeatTransfer = pipe.wallHeatTransfer;
        thF.segmentU = thB.segmentU = pipe.wallHeatTransferSegments.empty()
                          ? nullptr
                          : &pipe.wallHeatTransferSegments;
        thF.wallModel = thB.wallModel = pipe.wallModel;
        thF.wallTemperature = thB.wallTemperature = pipe.wallTemperature;
        thF.surfaceTemperature = thB.surfaceTemperature
                                = pipe.surfaceTemperature;
        thF.geothermalGradient = thB.geothermalGradient
                                = pipe.geothermalGradient;
        thF.heatCapacity = thB.heatCapacity = pipe.heatCapacity;
        // 5.476 (OLGA-keys / WALL group): the distributed electric wall source.
        thF.powerPerLength = thB.powerPerLength = pipe.wallPower;
        // 5.189: the EOS route. jtFn must outlive the march call, so it is
        // declared in this scope and only its address travels in the struct.
        if (pipe.jouleThomsonFromEos)
        {
            const bool srk = pipe.jouleThomsonEosIsSrk;
            const double cp = pipe.heatCapacity;
            jtFn = [&fluid, cp, srk](double T, double p)
            { return fluid.eosJouleThomson(T, p, cp, srk); };
            thF.jtOfState = thB.jtOfState = &jtFn;
        }
        if (pipe.heatExchangerOn())
            thF.exchangers = thB.exchangers = &hxSpecs;
        pthF = &thF;
        pthB = &thB;
    }
    for (std::size_t i = 0; i < pipe.hxPosition.size(); ++i)
    {
        HeatExchangerSpec s;
        int seg = static_cast<int>(pipe.hxPosition[i] / pipe.length * 24.0);
        if (seg < 0) seg = 0;
        if (seg > 23) seg = 23;
        s.segment = seg;
        s.capacity = pipe.hxCapacity[i];
        s.setpoint = pipe.hxSetpoint[i];
        s.controlled = pipe.hxControlled[i] != 0;
        hxSpecs.push_back(s);
    }
    bool forward = false;
    bool boostUp = false;
    bool choked = false;
    double q = 0.0;

    // The user device's net series resistance rides this row the same way
    // it rides the black-oil one: as a frozen constant in the rate solve,
    // iterated to a fixed point between pricings. The direction test reads
    // the frozen offset too, so a machine that lifts past the far node
    // flips the line to the direction it actually pushes. dpDevice 0 (no
    // declaration) leaves every branch the original statement, bit for bit.
    double dpDevice = 0.0;
    // 5.463 (D1): completion series drop and ESP rise folded into the pvt rate
    // solve through the same dpDev offset the user device uses. The completion
    // drop adds to the target pressure; the ESP rise lowers it (booster).
    double dpCompletion = 0.0;
    double espRiseVal = 0.0;
    CfDeviceOut dev{};
    auto priceRate = [&](double dpDev)
    {
        choked = false;
        // net series offset: user device drop + completion drop - ESP rise.
        const double net = dpDev + dpCompletion - espRiseVal;
        if (pFrom * pr0 - net >= pTo)
        {
            forward = true;
            boostUp = pipe.compressorRatio > 0.0;
            q = pvtRateForDrop(pipe, fluid, pFrom, pTo, sinFwd, choked,
                               boostUp, pthF, net);
        }
        else
        {
            bool chokedF = false, chokedB = false;
            const bool boostF = pipe.compressorRatio > 0.0;
            const double qF = pvtRateForDrop(pipe, fluid, pFrom, pTo, sinFwd,
                                             chokedF, boostF, pthF, net);
            const double qB = pvtRateForDrop(pipe, fluid, pTo, pFrom, -sinFwd,
                                             chokedB, false, pthB, net);
            forward = qF > qB;
            if (forward)
            {
                q = qF;
                choked = chokedF;
                boostUp = boostF;
            }
            else
            {
                q = qB;
                choked = chokedB;
            }
        }
    };
    priceRate(0.0);
    // 5.463 (D1): fixed point for the completion series drop and ESP rise on the
    // pvt row. Both ride the entry-state density the march booked its mass at;
    // the curves are monotone in q, so the small bracket converges like the
    // existing user-device fixed point. Off a row without one, this never runs
    // and every number is bit for bit as before.
    if (pipe.icdOn || pipe.perfOn || pipe.meterOn || pipe.espOn)
    {
        double off = 0.0;
        for (int it = 0; it < 20; ++it)
        {
            const double pUpI = forward ? pFrom : pTo;
            const double rhoI = pvtEntryDensity(
                pipe, fluid, pUpI, forward ? pthF : pthB);
            const double D = completionSeriesDrop(pipe, std::fabs(q), rhoI);
            const EspRow er = pipe.espOn
                ? espRowOf(pipe, q, rhoI) : EspRow{};
            const double net = D - er.rise;
            if (std::abs(net - off) <= 1e-9 * std::max(pUpI, 1.0))
            {
                off = net;
                break;
            }
            off = net;
            priceRate(off);
        }
        const double pUpI = forward ? pFrom : pTo;
        const double rhoI = pvtEntryDensity(
            pipe, fluid, pUpI, forward ? pthF : pthB);
        dpCompletion = completionSeriesDrop(pipe, std::fabs(q), rhoI);
        espRiseVal = pipe.espOn ? espRowOf(pipe, q, rhoI).rise : 0.0;
    }
    if (pipe.deviceOn)
    {
        // adaptive fixed point, same rule as the black-oil row above
        double dpFreeze = 0.0, prevDelta = 0.0;
        bool closed = false;
        for (int it = 0; it < 80; ++it)
        {
            const double pUpI = forward ? pFrom : pTo;
            const double pLowI = forward ? pTo : pFrom;
            const double rhoI = pvtEntryDensity(
                pipe, fluid, pUpI, forward ? pthF : pthB);
            const CfDeviceState st = pvtDeviceState(fluid, rhoI, q, forward,
                                                    pUpI, pLowI);
            dev = cfUserDeviceEvaluate(pipe.device, st);
            const double answer = dev.dpDrop - dev.dpRise;
            const double delta = answer - dpFreeze;
            if (std::abs(delta) <= 1e-9 * std::max(std::abs(dp), 1.0))
            {
                dpDevice = answer;
                closed = true;
                break;
            }
            dpFreeze += (prevDelta != 0.0 && delta * prevDelta < 0.0)
                            ? 0.5 * delta
                            : delta;
            prevDelta = delta;
            priceRate(dpFreeze);
        }
        if (!closed)
            cfFatal("steadyNetwork: pipe '" + pipe.name
                    + "' user device found no operating point with this "
                      "line: the machine curve and the row law did not close "
                      "after 80 iterations (last offset "
                    + std::to_string(dpFreeze) + " Pa)");
        out.deviceShaftPower = dev.shaftPower;
        out.deviceTemperatureRise = dev.temperatureRise;
    }
    // 5.400 (G6f): the direction the pipe actually landed on owns the march,
    // so it owns the inlet temperature too.
    const SteadyThermal* pth = forward ? pthF : pthB;
    const double pUp = forward ? pFrom : pTo;
    const double pLow = forward ? pTo : pFrom;
    const double sinFlow = forward ? sinFwd : -sinFwd;
    // 5.194 (G6d): the entry state the march booked its mass rate at, and that
    // mass itself -- printed so a checker can close rho v A = m from the case
    // text and the station readouts alone.
    const double rhoEntry = pvtEntryDensity(pipe, fluid, pUp, pth);
    out.marchTemperatureFeedback = pipe.pvtTemperatureFeedback;
    out.marchEntryDensity = pipe.pvtTemperatureFeedback ? rhoEntry : 0.0;
    out.marchMassRate = pipe.pvtTemperatureFeedback ? rhoEntry * q : 0.0;

    // D10/D7: the accepted march is replayed once with station capture so a
    // checker can read the per-station rho/mu/sigma the march actually used.
    // 5.156: with a compressor at the entry end the replay starts at the
    // boosted pressure, the same start the rate solve landed on.
    const PvtMarchOut m = marchPvtPipe(
        pipe, fluid, q, pUp, sinFlow, 24,
        fluid.liveFlash ? &out.pvtFlashStations : nullptr, pth,
        boostUp ? pUp * compressorRatioOf(pipe, q) : 0.0);
    out.sigmaOutlet = m.sigmaOutlet;
    out.temperature = m.temperature;
    // 5.234 (H3): the QMOM march's outlet statement, from the replayed march
    // the readouts above already agree with.
    if (pipe.qmomOn && m.qmomOn)
    {
        out.qmomState = 0;
        out.qmomM0 = m.qmomM0;
        out.qmomM1 = m.qmomM1;
        out.qmomM2 = m.qmomM2;
        out.qmomM3 = m.qmomM3;
        out.qmomD32 = m.qmomD32;
        out.qmomMuBase = m.qmomMuBase;
        out.qmomMuEff = m.qmomMuEff;
    }
    if (pipe.thermalOn())
    {
        // 5.189: the pvt march now carries the same profile the black-oil
        // march does, so the G6b report is path-independent.
        out.marchSegX = m.segX;
        out.marchSegPressure = m.segPressure;
        out.marchSegTemperature = m.segTemperature;
        out.marchThermalU = pipe.wallHeatTransfer;
        out.marchOutletPressure = m.pOutlet;
    }
    // 5.189: the coefficient the march actually used at its entry state, and
    // which route priced it - the number a checker re-derives from the case.
    if (pipe.thermalOn())
    {
        // 5.400 (G6f): the state the march ENTERED at, published only when a
        // coupled node field supplied it (0 otherwise, where the number would
        // duplicate the stream datum the report already prints).
        if (pipe.thermalFromTemperature > 0.0 || pipe.thermalToTemperature > 0.0)
            out.marchInletTemperature = pth ? pth->temperatureIn : 0.0;
        out.marchJtMode = pipe.jouleThomsonFromEos
                              ? (pipe.jouleThomsonEosIsSrk ? 2 : 1)
                              : 0;
        // 5.400: the EOS coefficient is priced at the state the march entered,
        // which on an uncoupled case IS the stream datum -- bit for bit.
        out.marchJouleThomson = pipe.jouleThomsonFromEos
            ? fluid.eosJouleThomson(pth ? pth->temperatureIn
                                        : fluid.temperature, pUp,
                                    pipe.heatCapacity,
                                    pipe.jouleThomsonEosIsSrk)
            : pipe.jouleThomson;
    }
    out.flowRate = (forward ? 1.0 : -1.0) * q;
    out.velocity = (forward ? 1.0 : -1.0) * m.velocity;
    out.reynolds = m.reynolds;
    out.frictionFactor = m.friction;
    out.choked = choked || !m.ok;
    // gravity and the property variation are in the march; the user
    // device's net series resistance is booked out so the row closes on
    // dp = dpFriction + dpDevice (dpDevice 0 on every plain row, where
    // this is the original statement bit for bit)
    out.dpFriction = dp - dpDevice;
    out.dpDevice = dpDevice;
    // 5.194: with the feedback switch the row's own entry density is the one at
    // (pUp, T_in), the same state the march booked its mass at, so a machine
    // cannot be priced at a density the pipe never sees. Without the switch
    // this is fluid.density(pUp), bit for bit.
    const double rhoRow = pipe.pvtTemperatureFeedback ? rhoEntry
                                                      : fluid.density(pUp);
    out.dpValve = pipe.valveK * rhoRow * std::abs(out.velocity)
                * out.velocity / 2.0;
    out.dpPump = -rhoRow * kGravity * pumpHeadOf(pipe, q);
    // 5.191: the PCP's own account, kept as its own readout so a checker
    // reads the machine that priced it rather than a sum of two curves.
    out.dpPcp = -rhoRow * kGravity * pcpHeadOf(pipe, q, rhoRow);
    if (pipe.jetOn)
    {
        const JetRow jr = jetRowOf(pipe, q, rhoRow);
        out.dpJet = -rhoRow * kGravity * jr.head;
        out.jetFlowRatio = jr.ratio;
        out.jetState = jr.state;
    }
    // 5.463 (D1): completion series drop and ESP rise on the pvt row, reported
    // on the same slots the constant row uses. The completion drop rides the
    // dpDevice slot only when no arbitrary user device owns it.
    if (!pipe.deviceOn) out.dpDevice = dpCompletion;
    if (pipe.espOn) out.dpEsp = -espRiseVal;

    // 5.156 (P10): the compressor's own statement, read from the hydraulic
    // state it was priced with -- never fed back into it (§5.144's passive
    // convention). The head is the declared enthalpy integral at the curve's
    // ratio, the mass rate is the one the march booked at the REAL entry-end
    // density, and T1 is the stream's declared table temperature. Zeros /
    // ratio 1 on every pipe without a machine, so no existing readout moves.
    if (pipe.compressorRatio > 0.0)
    {
        const double pr = compressorRatioOf(pipe, q);
        const double ex =
            (pipe.compressorKappa - 1.0) / pipe.compressorKappa;
        const double head = pipe.compressorZ * pipe.compressorGasConstant
                          * fluid.temperature / ex
                          * (std::pow(pr, ex) - 1.0);
        out.compressorRatio = pr;
        out.compressorBoost = pFrom * (pr - 1.0);
        out.compressorPower = fluid.density(pUp) * q * head
                            / pipe.compressorEfficiency;
        out.compressorTemperatureOut =
            fluid.temperature * std::pow(pr, ex / pipe.compressorEfficiency);
    }

    // conductance dQ/d(dpTotal). One-sided difference probing DEEPER into
    // the live branch: below the static head the law is flat at zero flow
    // (same knee as the two-phase law), and a central difference straddling
    // the knee points Newton back into the dead region. From the dead side
    // (q == 0) probe just past the knee so the step can cross it.
    const double h = std::max(1e-4 * std::abs(dp), 1.0);
    double c = 0.0;
    if (q > 0.0)
    {
        bool ch2 = false;
        // 5.425 (T29): the device's dp offset is no longer FROZEN across the
        // conductance probe. When the user device's resistance depends on the
        // row's low-end pressure, d(dpDevice)/dp is part of dQ/d(dpTotal), and
        // freezing it made the Newton walk a machine curve it thought was flat.
        // Re-evaluate the device at the perturbed low end (fixed rate and inlet
        // density, the same state the operating-point fixed point priced) so the
        // slope the row reports is the row+device law's true derivative. With no
        // device the offset is 0 on every probe and this is the old statement.
        double dpDevDeep = dpDevice;
        if (pipe.deviceOn)
        {
            const double pUpI = forward ? pFrom : pTo;
            const double rhoI = pvtEntryDensity(
                pipe, fluid, pUpI, forward ? pthF : pthB);
            const CfDeviceState st = pvtDeviceState(
                fluid, rhoI, q, forward, pUpI, std::max(pLow - h, 1.0));
            const CfDeviceOut devP = cfUserDeviceEvaluate(pipe.device, st);
            dpDevDeep = devP.dpDrop - devP.dpRise;
        }
        const double qDeep = pvtRateForDrop(
            pipe, fluid, pUp, std::max(pLow - h, 1.0), sinFlow, ch2, boostUp,
            pth, dpDevDeep);
        c = (qDeep - q) / h;
    }
    if (!(c > 0.0))
    {
        // 5.156: the dead march and the knee probe carry the machine's
        // zero-rate boost so the Jacobian reads the same law the rate solve
        // solved. A bare pipe's boost is 1.0 and this is the old code.
        const PvtMarchOut dead = marchPvtPipe(
            pipe, fluid, 0.0, pUp, sinFlow, 24, nullptr, pth,
            boostUp ? pUp * pr0 : 0.0);
        const double deficit =
            (boostUp ? pLow : pLow * pr0) + dpDevice - dead.pOutlet;
        if (deficit > 0.0)
        {
            bool ch2 = false;
            const double probeLow = std::max(dead.pOutlet - 0.01 * pUp, 1.0);
            const double qProbe = pvtRateForDrop(
                pipe, fluid, pUp, probeLow, sinFlow, ch2, boostUp, pth,
                dpDevice);
            c = qProbe / std::max(pLow + dpDevice - probeLow, 1.0);
        }
        if (!(c > 0.0)) c = 1e-6; // keep the network Jacobian nonsingular
    }
    out.conductance = c;
    return true;
}

// 5.284-5.289 (H4): the opt-in analysis block loader. The Dictionary parser
// keeps every key it reads, so a per-block whitelist is the only channel that
// turns a typo or an inert declaration into a loud refusal.
namespace
{
void rejectAnalysisKeys(const Dictionary& d,
                        const std::vector<std::string>& allowed,
                        const std::string& who)
{
    for (const std::string& k : d.keys())
        if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
            cfFatal("steadyNetwork: " + who + " unknown key '" + k + "'");
}

/// Serialize a dictionary subtree to a JSON string. The user device `init`
/// may be written as a quoted string (passed to the plug-in untouched) or
/// as a nested block, which the kernel renders into this canonical JSON
/// before handing it to cf_device_create. Numbers print at round-trip
/// precision so a plug-in reading them sees the case's own values.
std::string dictNodeToJson(const Dictionary& d)
{
    std::string s = "{";
    bool first = true;
    for (const std::string& k : d.keys())
    {
        const Dictionary::Node& n = d.find(k);
        if (!first) s += ",";
        first = false;
        s += "\"" + k + "\":";
        switch (n.kind)
        {
            case Dictionary::Kind::scalar: {
                char buf[40];
                std::snprintf(buf, sizeof buf, "%.17g", n.scalar);
                s += buf;
                break;
            }
            case Dictionary::Kind::word:
                s += "\"" + n.word + "\"";
                break;
            case Dictionary::Kind::list: {
                s += "[";
                for (std::size_t i = 0; i < n.numbers.size(); ++i)
                {
                    if (i) s += ",";
                    char buf[40];
                    std::snprintf(buf, sizeof buf, "%.17g", n.numbers[i]);
                    s += buf;
                }
                s += "]";
                break;
            }
            case Dictionary::Kind::block:
                s += dictNodeToJson(*n.block);
                break;
        }
    }
    return s + "}";
}
} // namespace

NodeAnalyses loadNodeAnalyses(const Dictionary& caseDict)
{
    NodeAnalyses an;

    // --- 5.284: the IPR family ---
    if (caseDict.has("ipr"))
    {
        const Dictionary& d = caseDict.getDict("ipr");
        rejectAnalysisKeys(d, {"form", "reservoirPressure", "maxRate",
                               "productivityIndex", "bubblePressure",
                               "deliverability", "exponent", "testPressure"},
                           "ipr{}:");
        IprFamilyAnalysis& a = an.ipr;
        a.on = true;
        const std::string form = d.getWordOr("form", "vogel");
        if (form == "vogel") a.form = 0;
        else if (form == "jones") a.form = 1;
        else if (form == "fetkovich") a.form = 2;
        else if (form == "composite") a.form = 3;
        else
            cfFatal("steadyNetwork: ipr{} form must be vogel, jones, "
                    "fetkovich or composite, not '" + form + "'");
        a.reservoirPressure = d.getScalar("reservoirPressure");
        if (!(a.reservoirPressure > 0.0))
            cfFatal("steadyNetwork: ipr{} needs a positive reservoirPressure");
        if (a.form == 0 || a.form == 3)
        {
            a.maxRate = d.getScalar("maxRate");
            if (!(a.maxRate > 0.0))
                cfFatal("steadyNetwork: ipr{} vogel/composite needs a "
                        "positive maxRate");
        }
        if (a.form == 1 || a.form == 2)
        {
            a.deliverability = d.getScalar("deliverability");
            a.exponent = d.getScalarOr("exponent", a.form == 2 ? 0.5 : 1.0);
            if (!(a.deliverability > 0.0))
                cfFatal("steadyNetwork: ipr{} jones/fetkovich needs a "
                        "positive deliverability");
            if (!(a.exponent > 0.0 && a.exponent <= 1.0))
                cfFatal("steadyNetwork: ipr{} jones/fetkovich exponent must "
                        "be in (0,1]");
        }
        if (a.form == 3)
        {
            a.productivityIndex = d.getScalar("productivityIndex");
            a.bubblePressure = d.getScalar("bubblePressure");
            if (!(a.productivityIndex > 0.0))
                cfFatal("steadyNetwork: ipr{} composite needs a positive "
                        "productivityIndex");
            if (!(a.bubblePressure > 0.0 && a.bubblePressure <= a.reservoirPressure))
                cfFatal("steadyNetwork: ipr{} composite bubblePressure must "
                        "be in (0, reservoirPressure]");
        }
        a.testPressure = d.getScalarList("testPressure");
        if (a.testPressure.size() < 2)
            cfFatal("steadyNetwork: ipr{} testPressure needs at least two "
                    "sample points to state a curve");
        for (std::size_t i = 0; i < a.testPressure.size(); ++i)
        {
            if (!(a.testPressure[i] >= 0.0 && a.testPressure[i] <= a.reservoirPressure))
                cfFatal("steadyNetwork: ipr{} testPressure out of [0, "
                        "reservoirPressure]");
            if (i > 0 && !(a.testPressure[i] > a.testPressure[i - 1]))
                cfFatal("steadyNetwork: ipr{} testPressure must be strictly "
                        "ascending");
        }
    }

    // --- 5.285: the hard ring ---
    if (caseDict.has("ring"))
    {
        const Dictionary& d = caseDict.getDict("ring");
        rejectAnalysisKeys(d, {"nodes", "edges", "maxIter", "tol"}, "ring{}:");
        RingAnalysis& a = an.ring;
        a.on = true;
        const Dictionary& nd = d.getDict("nodes");
        if (nd.keys().size() < 3)
            cfFatal("steadyNetwork: ring{} needs at least three nodes to be "
                    "a loop");
        for (const std::string& name : nd.keys())
        {
            const Dictionary& x = nd.getDict(name);
            rejectAnalysisKeys(x, {"pressure", "rate"}, "ring node '" + name + "':");
            RingNodeSpec s;
            s.name = name;
            if (x.has("pressure")) { s.fixed = true; s.pressure = x.getScalar("pressure"); }
            s.rate = x.getScalarOr("rate", 0.0);
            a.nodes.push_back(s);
        }
        int nFixed = 0;
        for (const RingNodeSpec& s : a.nodes) if (s.fixed) ++nFixed;
        if (nFixed < 1)
            cfFatal("steadyNetwork: ring{} declares no fixed-pressure node");
        const Dictionary& ed = d.getDict("edges");
        if (ed.keys().empty())
            cfFatal("steadyNetwork: ring{} edges{} declares no edges");
        for (const std::string& name : ed.keys())
        {
            const Dictionary& x = ed.getDict(name);
            rejectAnalysisKeys(x, {"from", "to", "conductance"},
                               "ring edge '" + name + "':");
            RingEdgeSpec e;
            e.from = x.getWord("from");
            e.to = x.getWord("to");
            e.conductance = x.getScalar("conductance");
            if (!(e.conductance > 0.0))
                cfFatal("steadyNetwork: ring edge '" + name + "' needs a "
                        "positive conductance");
            bool okF = false, okT = false;
            for (const RingNodeSpec& s : a.nodes)
            {
                if (s.name == e.from) okF = true;
                if (s.name == e.to) okT = true;
            }
            if (!okF || !okT || e.from == e.to)
                cfFatal("steadyNetwork: ring edge '" + name + "' has an "
                        "unknown or self-loop node");
            a.edges.push_back(e);
        }
        a.maxIter = static_cast<int>(d.getScalarOr("maxIter", 100));
        a.tol = d.getScalarOr("tol", 1e-12);
    }

    // --- 5.286: meter reconciliation ---
    if (caseDict.has("reconcile"))
    {
        const Dictionary& d = caseDict.getDict("reconcile");
        rejectAnalysisKeys(d, {"meters", "balances"}, "reconcile{}:");
        ReconcileAnalysis& a = an.reconcile;
        a.on = true;
        const Dictionary& md = d.getDict("meters");
        if (md.keys().empty())
            cfFatal("steadyNetwork: reconcile{} meters{} declares no meters");
        for (const std::string& name : md.keys())
        {
            const Dictionary& x = md.getDict(name);
            rejectAnalysisKeys(x, {"value", "variance"},
                               "reconcile meter '" + name + "':");
            const double v = x.getScalar("value");
            const double s2 = x.getScalar("variance");
            if (!(s2 > 0.0))
                cfFatal("steadyNetwork: reconcile meter '" + name + "' needs "
                        "a positive variance");
            a.meters.push_back(name);
            a.value.push_back(v);
            a.variance.push_back(s2);
        }
        const Dictionary& bd = d.getDict("balances");
        if (bd.keys().empty())
            cfFatal("steadyNetwork: reconcile{} declares no balances{}: with "
                    "no conservation constraint there is nothing to project");
        for (const std::string& name : bd.keys())
        {
            const Dictionary& x = bd.getDict(name);
            std::vector<double> row(a.meters.size(), 0.0);
            for (const std::string& k : x.keys())
            {
                int idx = -1;
                for (std::size_t i = 0; i < a.meters.size(); ++i)
                    if (a.meters[i] == k) { idx = static_cast<int>(i); break; }
                if (idx < 0)
                    cfFatal("steadyNetwork: reconcile balance '" + name +
                            "' references unknown meter '" + k + "'");
                row[idx] = x.getScalar(k);
            }
            bool nonzero = false;
            for (double c : row) if (c != 0.0) nonzero = true;
            if (!nonzero)
                cfFatal("steadyNetwork: reconcile balance '" + name +
                        "' is all zero: it constrains nothing");
            a.balance.push_back(row);
        }
    }

    // --- 5.287: the material-balance tank ---
    if (caseDict.has("mbal"))
    {
        const Dictionary& d = caseDict.getDict("mbal");
        rejectAnalysisKeys(d, {"initialVolume", "initialPressure",
                               "compressibility", "formationVolumeFactor",
                               "production"}, "mbal{}:");
        MbalAnalysis& a = an.mbal;
        a.on = true;
        a.initialVolume = d.getScalar("initialVolume");
        a.initialPressure = d.getScalar("initialPressure");
        a.compressibility = d.getScalar("compressibility");
        a.formationVolumeFactor = d.getScalarOr("formationVolumeFactor", 1.0);
        if (!(a.initialVolume > 0.0))
            cfFatal("steadyNetwork: mbal{} needs a positive initialVolume");
        if (!(a.initialPressure > 0.0))
            cfFatal("steadyNetwork: mbal{} needs a positive initialPressure");
        if (!(a.compressibility > 0.0))
            cfFatal("steadyNetwork: mbal{} needs a positive compressibility");
        if (!(a.formationVolumeFactor > 0.0))
            cfFatal("steadyNetwork: mbal{} needs a positive "
                    "formationVolumeFactor");
        const Dictionary& pd = d.getDict("production");
        if (pd.keys().empty())
            cfFatal("steadyNetwork: mbal{} production{} declares no steps");
        for (const std::string& name : pd.keys())
        {
            const Dictionary& x = pd.getDict(name);
            rejectAnalysisKeys(x, {"time", "rate"},
                               "mbal step '" + name + "':");
            MbalStep st;
            st.time = x.getScalar("time");   // m3/s * s over the step
            st.rate = x.getScalar("rate");
            if (!(st.time > 0.0))
                cfFatal("steadyNetwork: mbal step '" + name + "' needs a "
                        "positive time (the step duration)");
            if (st.rate < 0.0)
                cfFatal("steadyNetwork: mbal step '" + name + "' has a "
                        "negative rate");
            a.production.push_back(st);
        }
    }

    // --- 5.288: the water-injection network ---
    if (caseDict.has("waterInjection"))
    {
        const Dictionary& d = caseDict.getDict("waterInjection");
        rejectAnalysisKeys(d, {"injectors", "headerPressure", "totalRate"},
                           "waterInjection{}:");
        WaterInjectionAnalysis& a = an.waterInjection;
        a.on = true;
        const Dictionary& id = d.getDict("injectors");
        if (id.keys().empty())
            cfFatal("steadyNetwork: waterInjection{} injectors{} declares no "
                    "injectors");
        for (const std::string& name : id.keys())
        {
            const Dictionary& x = id.getDict(name);
            rejectAnalysisKeys(x, {"injectivity", "reservoirPressure", "open"},
                               "waterInjection injector '" + name + "':");
            InjectorSpec s;
            s.name = name;
            s.injectivity = x.getScalar("injectivity");
            s.reservoirPressure = x.getScalar("reservoirPressure");
            s.open = x.getScalarOr("open", 1.0);
            if (!(s.injectivity > 0.0))
                cfFatal("steadyNetwork: waterInjection injector '" + name +
                        "' needs a positive injectivity");
            if (!(s.open >= 0.0 && s.open <= 1.0))
                cfFatal("steadyNetwork: waterInjection injector '" + name +
                        "' open factor is outside [0,1]");
            a.injectors.push_back(s);
        }
        a.headerPressure = d.getScalarOr("headerPressure", 0.0);
        a.totalRate = d.getScalarOr("totalRate", 0.0);
        if (a.totalRate < 0.0)
            cfFatal("steadyNetwork: waterInjection{} totalRate is negative");
        if (!(a.totalRate > 0.0) && !(a.headerPressure > 0.0))
            cfFatal("steadyNetwork: waterInjection{} needs either a positive "
                    "totalRate or a positive headerPressure");
    }

    // --- 5.289: the gas-lift optimisation ---
    if (caseDict.has("gasLiftOpt"))
    {
        const Dictionary& d = caseDict.getDict("gasLiftOpt");
        rejectAnalysisKeys(d, {"wells", "budget"}, "gasLiftOpt{}:");
        GasLiftOptAnalysis& a = an.gasLiftOpt;
        a.on = true;
        a.budget = d.getScalar("budget");
        if (!(a.budget > 0.0))
            cfFatal("steadyNetwork: gasLiftOpt{} budget must be positive");
        const Dictionary& wd = d.getDict("wells");
        if (wd.keys().empty())
            cfFatal("steadyNetwork: gasLiftOpt{} wells{} declares no wells");
        for (const std::string& name : wd.keys())
        {
            const Dictionary& x = wd.getDict(name);
            rejectAnalysisKeys(x, {"baseRate", "gain", "knee"},
                               "gasLiftOpt well '" + name + "':");
            GasLiftWellSpec s;
            s.name = name;
            s.baseRate = x.getScalar("baseRate");
            s.gain = x.getScalar("gain");
            s.knee = x.getScalar("knee");
            if (s.baseRate < 0.0 || s.gain < 0.0)
                cfFatal("steadyNetwork: gasLiftOpt well '" + name +
                        "' has a negative baseRate or gain");
            if (!(s.knee > 0.0))
                cfFatal("steadyNetwork: gasLiftOpt well '" + name +
                        "' needs a positive knee g0");
            a.wells.push_back(s);
        }
    }

    return an;
}

// 5.476 (OLGA-keys): the SINGLEOPTIONS simulation-level pressure guard.
// Every key is explicit: a block that states neither bound, a negative lower
// bound, a non-positive upper bound or a crossed pair is refused here, before
// any solve runs. An absent block returns the inert guard.
PressureGuard loadPressureGuard(const Dictionary& caseDict,
                                const std::string& who)
{
    PressureGuard g;
    if (!caseDict.has("singleOptions")) return g;
    const Dictionary& so = caseDict.getDict("singleOptions");
    for (const std::string& k : so.keys())
        if (k != "minPressure" && k != "maxPressure")
            cfFatal(who + ": singleOptions declares unknown key '" + k
                    + "': the guard is minPressure and/or maxPressure (Pa)");
    if (!so.has("minPressure") && !so.has("maxPressure"))
        cfFatal(who + ": singleOptions needs at least one bound"
                " (minPressure and/or maxPressure, Pa)");
    g.on = true;
    if (so.has("minPressure"))
    {
        g.hasMin = true;
        g.minPressure = so.getScalar("minPressure");
        if (!(g.minPressure >= 0.0))
            cfFatal(who + ": singleOptions minPressure must be non-negative"
                    " (Pa, absolute)");
    }
    if (so.has("maxPressure"))
    {
        g.hasMax = true;
        g.maxPressure = so.getScalar("maxPressure");
        if (!(g.maxPressure > 0.0))
            cfFatal(who + ": singleOptions maxPressure must be positive (Pa,"
                    " absolute)");
    }
    if (g.hasMin && g.hasMax && g.minPressure > g.maxPressure)
        cfFatal(who + ": singleOptions minPressure is above maxPressure");
    return g;
}

void enforcePressureGuard(const PressureGuard& guard,
                          const std::string& who,
                          const std::vector<std::string>& nodeNames,
                          const std::vector<double>& pressures,
                          double timeS)
{
    if (!guard.on) return;
    for (std::size_t i = 0; i < pressures.size() && i < nodeNames.size(); ++i)
    {
        const double p = pressures[i];
        const bool below = guard.hasMin && p < guard.minPressure;
        const bool above = guard.hasMax && p > guard.maxPressure;
        if (!below && !above) continue;
        std::string where = who + ": singleOptions pressure guard: node '"
                          + nodeNames[i] + "' pressure " + std::to_string(p)
                          + " Pa ";
        if (below)
            where += "is below minPressure "
                   + std::to_string(guard.minPressure) + " Pa";
        else
            where += "is above maxPressure "
                   + std::to_string(guard.maxPressure) + " Pa";
        if (timeS >= 0.0)
            where += " at t=" + std::to_string(timeS) + " s";
        cfFatal(where);
    }
}

// 5.477 (HX2P): the case-level two-pass heat exchanger block. Grammar only:
//   hxTwoPass { hotPipe <name>; coldPipe <name>; ua <W/K> | effectiveness <e>;
//               arrangement counterflow | parallel; }
// The pipes are resolved and the supported-subset gates are applied by the
// caller once pipes{} is parsed. Every key is read loudly.
HxTwoPassSpec loadHxTwoPass(const Dictionary& caseDict,
                            const std::string& who)
{
    HxTwoPassSpec hx;
    if (!caseDict.has("hxTwoPass")) return hx;
    const Dictionary& b = caseDict.getDict("hxTwoPass");
    for (const std::string& k : b.keys())
        if (k != "hotPipe" && k != "coldPipe" && k != "ua"
            && k != "effectiveness" && k != "arrangement")
            cfFatal(who + ": hxTwoPass declares unknown key '" + k
                    + "': the element is hotPipe, coldPipe, ua or"
                      " effectiveness, and arrangement");
    if (!b.has("hotPipe") || !b.has("coldPipe"))
        cfFatal(who + ": hxTwoPass needs hotPipe and coldPipe");
    hx.hotPipeName = b.getWord("hotPipe");
    hx.coldPipeName = b.getWord("coldPipe");
    if (hx.hotPipeName == hx.coldPipeName)
        cfFatal(who + ": hxTwoPass hotPipe and coldPipe are the same pipe '"
                + hx.hotPipeName + "'");
    hx.hasUa = b.has("ua");
    hx.hasEffectiveness = b.has("effectiveness");
    if (hx.hasUa == hx.hasEffectiveness)
        cfFatal(who + ": hxTwoPass needs exactly one of ua (W/K) or"
                " effectiveness (0..1)");
    if (hx.hasUa)
    {
        hx.ua = b.getScalar("ua");
        if (!(hx.ua >= 0.0))
            cfFatal(who + ": hxTwoPass ua must be non-negative (W/K; 0 is"
                    " the decoupled twin)");
    }
    if (hx.hasEffectiveness)
    {
        hx.effectiveness = b.getScalar("effectiveness");
        if (!(hx.effectiveness >= 0.0 && hx.effectiveness <= 1.0))
            cfFatal(who + ": hxTwoPass effectiveness must lie in [0, 1]");
    }
    if (!b.has("arrangement"))
        cfFatal(who + ": hxTwoPass needs arrangement counterflow or parallel");
    const std::string arr = b.getWord("arrangement");
    if (arr == "counterflow") hx.arrangement = 0;
    else if (arr == "parallel") hx.arrangement = 1;
    else
        cfFatal(who + ": hxTwoPass arrangement '" + arr
                + "' must be counterflow or parallel");
    hx.declared = true;
    return hx;
}

OneDNetwork loadNetworkFromDict(const Dictionary& caseDict)
{
    OneDNetwork net;
    // 5.476 (OLGA-keys): the case-level SINGLEOPTIONS pressure guard.
    net.pressureGuard = loadPressureGuard(caseDict, "steadyNetwork");
    // 5.476 (OLGA-keys): OPTIONS carries the transient solver's switches
    // (STEADYSTATE, MASSEQSCHEME); the steady kernel is already steady and
    // has no time discretisation, so a declared options{} is refused loudly
    // instead of being read by nothing.
    if (caseDict.has("options"))
        cfFatal("steadyNetwork: options{} carries transient solver keys"
                " (steadyState, masseqScheme): the steady kernel is already"
                " steady-state and has no mass-equation time discretisation");
    // 5.476 (OLGA-keys / WALL group): the case-level material table the
    // pipe-level wall{} block resolves its MATERIAL names against. Zero
    // built-in materials: conductivity is required and positive, emod is the
    // optional Young's modulus used by the thin-wall elastic estimate.
    struct WallMaterialDef
    {
        double conductivity = 0;
        double emod = 0;
    };
    std::map<std::string, WallMaterialDef> wallMaterials;
    if (caseDict.has("materials"))
    {
        const Dictionary& md = caseDict.getDict("materials");
        for (const std::string& mname : md.keys())
        {
            const Dictionary& m = md.getDict(mname);
            for (const std::string& k : m.keys())
                if (k != "conductivity" && k != "emod")
                    cfFatal("steadyNetwork: material '" + mname
                            + "' declares unknown key '" + k
                            + "': the material table is conductivity"
                              " (W/(m K)) and emod (Pa)");
            if (!m.has("conductivity"))
                cfFatal("steadyNetwork: material '" + mname
                        + "' needs a positive conductivity (W/(m K))");
            WallMaterialDef def;
            def.conductivity = m.getScalar("conductivity");
            if (!(def.conductivity > 0.0))
                cfFatal("steadyNetwork: material '" + mname
                        + "' conductivity must be positive");
            def.emod = m.getScalarOr("emod", 0.0);
            if (def.emod < 0.0)
                cfFatal("steadyNetwork: material '" + mname
                        + "' emod must be non-negative (Pa)");
            wallMaterials[mname] = def;
        }
    }

    // 5.525 (PVTZONE): the fluid block parser lifted into a lambda so a
    // separate PVT file's `fluid { pvt { ... } }` block builds its PvtFluid
    // with the same statements, order and wording as the case's own fluid.
    // The body is the pre-5.525 block verbatim (only `fd` is now a parameter),
    // so every existing case and error message is unchanged.
    auto applyFluidBlock = [](OneDNetwork& net, const Dictionary& fd)
    {
        if (fd.has("blackoil") && fd.has("pvt"))
            cfFatal("steadyNetwork: fluid cannot be both blackoil and pvt");
        if (fd.has("blackoil"))
        {
            // two-phase mode: sources are stock-tank oil rates, per-pipe
            // hydraulics come from Beggs-Brill + black-oil PVT
            const Dictionary& bd = fd.getDict("blackoil");
            net.hasBlackOil = true;
            net.blackOil.gasGravity = bd.getScalarOr("gasGravity", net.blackOil.gasGravity);
            net.blackOil.oilDensityStd = bd.getScalarOr("oilDensity", net.blackOil.oilDensityStd);
            net.blackOil.gorStd = bd.getScalarOr("gor", net.blackOil.gorStd);
            net.blackOil.waterCut = bd.getScalarOr("waterCut", net.blackOil.waterCut);
            net.blackOil.temperature = bd.getScalarOr("temperature", net.blackOil.temperature);
            net.blackOil.surfaceTension = bd.getScalarOr("surfaceTension", net.blackOil.surfaceTension);
            if (!(net.blackOil.oilDensityStd > 0))
                cfFatal("steadyNetwork: blackoil needs positive oilDensity");
        }
        else if (fd.has("pvt"))
        {
            // tabulated-property single-phase mode: rho(p)/mu(p) come from
            // the case table (piecewise-linear, clamped at the ends)
            const Dictionary& pd = fd.getDict("pvt");
            net.hasPvtFluid = true;
            net.pvtFluid.pressure = pd.getScalarList("pressure");
            // 5.144 (G6): the stream's inlet temperature for the PASSIVE
            // thermal march. Absent, the table path never reads it and
            // every existing pvt number is bit for bit; a pipe with
            // thermal physics on a pvt fluid without it is refused in
            // addPipe.
            net.pvtFluid.temperature = pd.getScalarOr("temperature", 0.0);
            if (net.pvtFluid.temperature < 0.0)
                cfFatal("steadyNetwork: fluid pvt temperature is kelvin");
            // 5.314 (TABLETOLERANCE): the guard on the table's own limits.
            // Absent or `on` = clamp at the ends (every existing case, bit
            // for bit); `off` = a converged pipe-end pressure outside the
            // table is refused.
            const std::string tt = pd.getWordOr("tableTolerance", "");
            if (tt == "" || tt == "on") net.pvtFluid.tableToleranceStrict = false;
            else if (tt == "off") net.pvtFluid.tableToleranceStrict = true;
            else
                cfFatal("steadyNetwork: fluid pvt tableTolerance is on or off");
            if (pd.has("compositional"))
            {
                // 5.110 (compositional properties into 1D, increment A):
                // opt-in path. rho(p)/mu(p) are GENERATED from a declared
                // composition with PR76 phase density + LBC residual
                // viscosity, evaluated at each pressure-grid node. The
                // march (solvePipeFlowPvt / marchPvtPipe) is untouched: it
                // still reads the same PvtFluid table. Without the opt-in
                // block the code below is byte-for-byte the original table
                // path.
                if (pd.has("rho") || pd.has("mu"))
                    cfFatal("steadyNetwork: fluid pvt cannot declare rho/mu"
                            " together with compositional");
                const Dictionary& comp = pd.getDict("compositional");
                if (!comp.has("composition"))
                    cfFatal("steadyNetwork: fluid pvt compositional needs a composition block");
                const pvt::Mixture mix = pvt::loadComposition(comp.getDict("composition"));
                // 5.189: the feed is published even on the table path, so a
                // pipe can price its Joule-Thomson coefficient from the EOS.
                {
                    std::shared_ptr<LiveFlashState> feed =
                        std::make_shared<LiveFlashState>();
                    feed->mix = mix;
                    feed->T = comp.getScalarOr("temperature", 0.0);
                    net.pvtFluid.composition = feed;
                }
                if (!comp.has("temperature"))
                    cfFatal("steadyNetwork: fluid pvt compositional needs temperature");
                const double T = comp.getScalar("temperature");
                if (!(T > 0.0))
                    cfFatal("steadyNetwork: compositional temperature must be positive");
                // 5.144 (G6): the flash temperature and the thermal march's
                // inlet temperature are the same physical number; two
                // declarations that disagree would price two streams.
                if (pd.has("temperature") && T != net.pvtFluid.temperature)
                    cfFatal("steadyNetwork: fluid pvt declares two different "
                            "temperatures: the compositional flash temperature "
                            "and the thermal inlet temperature are one number");
                const std::string phase = comp.getWordOr("phase", "stable");
                pvt::RootPreference pref = pvt::RootPreference::LowestGibbs;
                if (phase == "liquid") pref = pvt::RootPreference::Liquid;
                else if (phase == "vapour" || phase == "vapor") pref = pvt::RootPreference::Vapor;
                else if (phase != "stable")
                    cfFatal("steadyNetwork: unknown compositional phase '" + phase + "'");

                // D10/D7 (§5.121): opt-in per-station true flash. Default off,
                // in which case the 5.110 precomputed-root table below (and
                // every existing number) is byte-for-byte untouched.
                const bool liveFlash = comp.has("liveFlash")
                                    && comp.getBool("liveFlash");
                const bool sigmaFromP = comp.has("sigmaFromP")
                                     && comp.getBool("sigmaFromP");
                // D7 (§5.93) boundary repair: a declared criticalVolumes list
                // (m3/mol, feed order) replaces LBC's historical PR-Zc
                // back-calculation. Absent it the exact old path is kept.
                std::vector<double> criticalVolumes;
                if (comp.has("criticalVolumes"))
                {
                    criticalVolumes = comp.getScalarList("criticalVolumes");
                    if (criticalVolumes.size() != mix.size())
                        cfFatal("steadyNetwork: compositional criticalVolumes"
                                " must give one value per component");
                    for (const double vc : criticalVolumes)
                        if (!(vc > 0.0))
                            cfFatal("steadyNetwork: compositional criticalVolumes"
                                    " must be positive");
                }
                std::vector<double> parachors;
                if (sigmaFromP)
                {
                    if (!comp.has("parachors"))
                        cfFatal("steadyNetwork: compositional sigmaFromP needs parachors");
                    const Dictionary::Node& pn = comp.find("parachors");
                    if (pn.kind == Dictionary::Kind::word
                        && comp.getWord("parachors") == "fromTable")
                        parachors = pvt::parachorsFromTableSi(mix.components());
                    else if (pn.kind == Dictionary::Kind::list)
                        parachors = comp.getScalarList("parachors");
                    else
                        cfFatal("steadyNetwork: compositional parachors must be"
                                " a list or 'fromTable'");
                    if (parachors.size() != mix.size())
                        cfFatal("steadyNetwork: compositional parachors must give"
                                " one value per component");
                }

                // 5.507 (NETCOMP): publish the generator spec a per-pipe composition
                // zone needs to regenerate this fluid at a mixed composition. Inert
                // unless `compositionTracking{}` is declared.
                {
                    CompositionZoneEngine& ze = net.compositionZoneEngine;
                    ze.valid = true;
                    ze.temperature = T;
                    ze.phase = (pref == pvt::RootPreference::Liquid) ? 1
                             : (pref == pvt::RootPreference::Vapor) ? 2 : 0;
                    ze.liveFlash = liveFlash;
                    ze.sigmaFromP = sigmaFromP;
                    ze.criticalVolumes = criticalVolumes;
                    ze.parachors = parachors;
                }

                const std::size_t nc = net.pvtFluid.pressure.size();
                if (nc < 2)
                    cfFatal("steadyNetwork: compositional needs a pressure grid");
                if (liveFlash)
                {
                    // No rho/mu table is filled: evaluateAt() flashes the feed
                    // at each station pressure instead. The grid is still
                    // validated and kept as the case's declared envelope.
                    for (std::size_t i = 0; i < nc; ++i)
                    {
                        const double p = net.pvtFluid.pressure[i];
                        if (!(p > 0.0))
                            cfFatal("steadyNetwork: compositional pressures must be positive");
                        if (i > 0 && !(p > net.pvtFluid.pressure[i - 1]))
                            cfFatal("steadyNetwork: compositional pressures must ascend");
                    }
                    std::shared_ptr<LiveFlashState> st =
                        std::make_shared<LiveFlashState>();
                    st->mix = mix;
                    st->T = T;
                    st->parachors = parachors;
                    st->sigmaFromP = sigmaFromP;
                    st->criticalVolumes = criticalVolumes;
                    net.pvtFluid.liveFlash = st;
                    if (sigmaFromP)
                    {
                        // Publish the same WK sigma as a per-pressure callback
                        // for the Beggs-Brill two-phase march (see Network.h).
                        std::shared_ptr<LiveFlashState> captured = st;
                        net.sigmaOfP = [captured](double p)
                        {
                            return pvt::weinaugKatzSurfaceTension(
                                captured->mix, captured->T, p,
                                captured->parachors);
                        };
                    }
                }
                else
                {
                    net.pvtFluid.rho.resize(nc);
                    net.pvtFluid.mu.resize(nc);
                    for (std::size_t i = 0; i < nc; ++i)
                    {
                        const double p = net.pvtFluid.pressure[i];
                        if (!(p > 0.0))
                            cfFatal("steadyNetwork: compositional pressures must be positive");
                        if (i > 0 && !(p > net.pvtFluid.pressure[i - 1]))
                            cfFatal("steadyNetwork: compositional pressures must ascend");
                        const pvt::EosState st = pvt::pengRobinsonState(mix, T, p, pref);
                        net.pvtFluid.rho[i] = st.massDensity;
                        const std::vector<double>* vcs = criticalVolumes.empty()
                            ? nullptr : &criticalVolumes;
                        net.pvtFluid.mu[i] = pvt::lbcViscosity(mix, T, p, pref, vcs);
                        if (!(net.pvtFluid.rho[i] > 0.0) || !(net.pvtFluid.mu[i] > 0.0))
                            cfFatal("steadyNetwork: compositional generated non-positive"
                                    " rho/mu at pressure " + std::to_string(p));
                    }
                }
            }
            else
            {
                net.pvtFluid.rho = pd.getScalarList("rho");
                net.pvtFluid.mu = pd.getScalarList("mu");
            }
            const std::size_t n = net.pvtFluid.pressure.size();
            // D10/D7: a live-flash fluid has no rho/mu table to validate.
            if (!net.pvtFluid.liveFlash)
            {
            if (n < 2 || net.pvtFluid.rho.size() != n
                || net.pvtFluid.mu.size() != n)
                cfFatal("steadyNetwork: fluid pvt needs pressure/rho/mu"
                        " lists of equal length (at least 2)");
            for (std::size_t i = 0; i < n; ++i)
            {
                if (!(net.pvtFluid.pressure[i] > 0)
                    || !(net.pvtFluid.rho[i] > 0)
                    || !(net.pvtFluid.mu[i] > 0))
                    cfFatal("steadyNetwork: fluid pvt entries must be"
                            " positive");
                if (i > 0 && !(net.pvtFluid.pressure[i]
                               > net.pvtFluid.pressure[i - 1]))
                    cfFatal("steadyNetwork: fluid pvt pressures must"
                            " strictly ascend");
            }
            }
        }
        else
        {
            net.fluid.rho = fd.getScalar("rho");
            net.fluid.mu = fd.getScalar("mu");
        }
    };
    if (caseDict.has("fluid"))
        applyFluidBlock(net, caseDict.getDict("fluid"));

    if (!net.hasBlackOil && !net.hasPvtFluid
        && (!(net.fluid.rho > 0) || !(net.fluid.mu > 0)))
        cfFatal("steadyNetwork: fluid needs positive rho and mu");

    if (caseDict.has("nodes"))
    {
        const Dictionary& nodes = caseDict.getDict("nodes");
        for (const std::string& name : nodes.keys())
        {
            const label idx = net.addNode(name);
            const Dictionary& nd = nodes.getDict(name);
            if (nd.has("pressure")) net.nodePressureFixed[idx] = nd.getScalar("pressure");
            // 5.400 (G6f): the node's temperature datum. Declared and unused is
            // refused below with the coupling block, because a number nobody
            // reads is how a case starts lying about its thermal model.
            if (nd.has("temperature"))
            {
                const double t = nd.getScalar("temperature");
                if (!(t > 0.0))
                    cfFatal("steadyNetwork: node '" + name + "' temperature is"
                            " kelvin: give the stream's absolute temperature");
                net.nodeTemperatureFixed[idx] = t;
            }
            // 5.460 (K2): the node's stream datum, same Dirichlet convention as the
            // temperature above: a value is a tested wellstream / separator outlet, an
            // absent key is an unknown the arrival book solves by mixing the phase surface
            // rates. Declared-and-unread is refused with the block below.
            if (nd.has("gor"))
            {
                const double g = nd.getScalar("gor");
                if (!(g >= 0.0))
                    cfFatal("steadyNetwork: node '" + name + "' gor is a surface volume"
                            " ratio: it cannot be negative");
                net.nodeGorFixed[idx] = g;
            }
            if (nd.has("waterCut"))
            {
                const double w = nd.getScalar("waterCut");
                if (!(w >= 0.0 && w < 1.0))
                    cfFatal("steadyNetwork: node '" + name + "' waterCut is a liquid"
                            " volume fraction: it must lie in [0, 1)");
                net.nodeWaterCutFixed[idx] = w;
            }
            // 5.507 (NETCOMP): the node's feed mole-fraction vector (Dirichlet, the
            // same convention as the temperature / stream datums above). Only read
            // under compositionTracking{} - declared-and-unread is refused there.
            if (nd.has("composition"))
            {
                if (!net.pvtFluid.composition)
                    cfFatal("steadyNetwork: node '" + name + "' declares a composition"
                            " but the fluid has no compositional feed: a node feed is a"
                            " mole-fraction split of the fluid's own components, so the"
                            " case needs fluid pvt compositional");
                const Dictionary& cd = nd.getDict("composition");
                const pvt::Mixture& baseMix = net.pvtFluid.composition->mix;
                std::vector<double> x(baseMix.size(), 0.0);
                std::vector<char> seen(baseMix.size(), 0);
                double sum = 0.0;
                for (const std::string& key : cd.keys())
                {
                    const Dictionary::Node& cn = cd.find(key);
                    if (cn.kind != Dictionary::Kind::scalar)
                        cfFatal("steadyNetwork: node '" + name + "' composition entry '"
                                + key + "' must be a mole fraction (a number): a custom"
                                " component block belongs in the fluid's composition");
                    std::size_t ci = baseMix.size();
                    for (std::size_t c = 0; c < baseMix.size(); ++c)
                        if (baseMix.components()[c].name == key) { ci = c; break; }
                    if (ci == baseMix.size())
                        cfFatal("steadyNetwork: node '" + name + "' composition names '"
                                + key + "', which is not a component of the fluid's base"
                                " composition");
                    const double v = cn.scalar;
                    if (!std::isfinite(v) || v < 0.0)
                        cfFatal("steadyNetwork: node '" + name + "' composition mole"
                                " fraction for '" + key + "' must be a finite"
                                " non-negative number");
                    x[ci] = v;
                    seen[ci] = 1;
                    sum += v;
                }
                if (!(sum > 0.0))
                    cfFatal("steadyNetwork: node '" + name + "' composition sums to zero");
                for (std::size_t c = 0; c < baseMix.size(); ++c)
                {
                    if (!seen[c])
                        cfFatal("steadyNetwork: node '" + name + "' composition omits"
                                " component '" + baseMix.components()[c].name
                                + "': give one mole fraction per component of the fluid's"
                                  " base composition (a zero is written as 0)");
                    x[c] /= sum;
                }
                net.nodeCompositionFixed[idx] = std::move(x);
            }
        }
    }

    // 5.400 (G6f): the pressure-temperature coupling block. Absent, every
    // number in this file is the 5.144 passive march's.
    if (caseDict.has("thermalCoupling"))
    {
        const Dictionary& tc = caseDict.getDict("thermalCoupling");
        for (const std::string& k : tc.keys())
        {
            if (k != "enabled" && k != "maxSweeps" && k != "tolerance"
                && k != "underRelaxation" && k != "referenceHeatCapacity"
                && k != "mode" && k != "newtonMaxIter" && k != "newtonTol"
                && k != "jacobian" && k != "jacobianAudit")
                cfFatal("steadyNetwork: thermalCoupling key '" + k
                        + "' is not one of enabled / maxSweeps / tolerance /"
                          " underRelaxation / referenceHeatCapacity / mode /"
                          " newtonMaxIter / newtonTol / jacobian /"
                          " jacobianAudit");
        }
        const std::string en = tc.getWordOr("enabled", "true");
        if (en == "true") net.thermalCoupling.on = true;
        else if (en == "false") net.thermalCoupling.on = false;
        else
            cfFatal("steadyNetwork: thermalCoupling enabled wants true or "
                    "false, got '" + en + "'");
        if (tc.has("maxSweeps"))
        {
            net.thermalCoupling.maxSweeps
                = static_cast<int>(tc.getScalar("maxSweeps"));
            if (!(net.thermalCoupling.maxSweeps >= 1))
                cfFatal("steadyNetwork: thermalCoupling maxSweeps is a number"
                        " of sweeps: give at least 1");
        }
        if (tc.has("tolerance"))
        {
            net.thermalCoupling.tolerance = tc.getScalar("tolerance");
            if (!(net.thermalCoupling.tolerance > 0.0))
                cfFatal("steadyNetwork: thermalCoupling tolerance is a kelvin"
                        " move per sweep: give a positive number");
        }
        if (tc.has("underRelaxation"))
        {
            net.thermalCoupling.underRelaxation = tc.getScalar("underRelaxation");
            if (!(net.thermalCoupling.underRelaxation > 0.0
                  && net.thermalCoupling.underRelaxation <= 1.0))
                cfFatal("steadyNetwork: thermalCoupling underRelaxation is a"
                        " blend factor in (0, 1]");
        }
        if (tc.has("referenceHeatCapacity"))
        {
            net.thermalCoupling.referenceHeatCapacity
                = tc.getScalar("referenceHeatCapacity");
            if (!(net.thermalCoupling.referenceHeatCapacity > 0.0))
                cfFatal("steadyNetwork: thermalCoupling referenceHeatCapacity"
                        " is J/(kg K): give a positive number");
        }
        if (tc.has("mode"))
        {
            net.thermalCoupling.mode = tc.getWord("mode");
            if (net.thermalCoupling.mode != "picard"
                && net.thermalCoupling.mode != "implicit"
                && net.thermalCoupling.mode != "monolithic")
                cfFatal("steadyNetwork: thermalCoupling mode must be picard,"
                        " implicit or monolithic, got '"
                        + net.thermalCoupling.mode
                        + "' -- an unimplemented coupling must not be accepted");
        }
        if (tc.has("newtonMaxIter"))
        {
            net.thermalCoupling.newtonMaxIter
                = static_cast<int>(tc.getScalar("newtonMaxIter"));
            if (!(net.thermalCoupling.newtonMaxIter >= 1))
                cfFatal("steadyNetwork: thermalCoupling newtonMaxIter is a number"
                        " of Newton iterations: give at least 1");
        }
        if (tc.has("newtonTol"))
        {
            net.thermalCoupling.newtonTol = tc.getScalar("newtonTol");
            if (!(net.thermalCoupling.newtonTol > 0.0))
                cfFatal("steadyNetwork: thermalCoupling newtonTol is a positive"
                        " kelvin step");
        }
        // 5.461 (K3): the matrix builder. Absent, `fd` is the 5.426 path and no
        // new key is read at all.
        if (tc.has("jacobian"))
        {
            net.thermalCoupling.jacobian = tc.getWord("jacobian");
            if (net.thermalCoupling.jacobian != "fd"
                && net.thermalCoupling.jacobian != "analytic")
                cfFatal("steadyNetwork: thermalCoupling jacobian must be fd or"
                        " analytic, got '" + net.thermalCoupling.jacobian + "'");
        }
        if (tc.has("jacobianAudit"))
        {
            const std::string ja = tc.getWord("jacobianAudit");
            if (ja == "true") net.thermalCoupling.jacobianAudit = true;
            else if (ja == "false") net.thermalCoupling.jacobianAudit = false;
            else
                cfFatal("steadyNetwork: thermalCoupling jacobianAudit wants true"
                        " or false, got '" + ja + "'");
        }
        if (net.thermalCoupling.jacobianAudit
            && net.thermalCoupling.jacobian != "analytic")
            cfFatal("steadyNetwork: thermalCoupling declares jacobianAudit with"
                    " jacobian '" + net.thermalCoupling.jacobian
                    + "': the audit compares the analytic matrix against the"
                      " finite-difference one it replaces, so it is a switch on"
                      " `jacobian analytic`");
        if (net.thermalCoupling.jacobian == "analytic"
            && net.thermalCoupling.mode != "implicit")
            cfFatal("steadyNetwork: thermalCoupling declares jacobian analytic"
                    " with mode '" + net.thermalCoupling.mode
                    + "': the analytic matrix belongs to the reduced-space Newton"
                      " that only `mode implicit` runs; the Picard loop has no"
                      " matrix to build");
        if (!net.thermalCoupling.on
            && (tc.has("jacobian") || tc.has("jacobianAudit")))
            cfFatal("steadyNetwork: thermalCoupling declares a matrix builder"
                    " with enabled false: nothing would read it");
        if (!net.thermalCoupling.on && tc.has("maxSweeps"))
            cfFatal("steadyNetwork: thermalCoupling declares maxSweeps with"
                    " enabled false: the sweep budget is read by a coupling"
                      " that is not running");
    }
    // A temperature datum with no coupling is a number nothing reads.
    for (std::size_t i = 0; i < net.nodeTemperatureFixed.size(); ++i)
    {
        if (!std::isnan(net.nodeTemperatureFixed[i])
            && !net.thermalCoupling.on)
            cfFatal("steadyNetwork: node '" + net.nodeNames[i] + "' declares a"
                    " temperature but the case has no thermalCoupling block:"
                      " the passive march prices one stream temperature, so"
                        " this datum would be read by nothing");
    }

    // 5.284-5.289 (H4): the opt-in node / network analysis blocks. Parsed and
    // validated here in the node row area; an undeclared case leaves every
    // `on` switch false and the passive twin is byte-identical.
    net.analyses = loadNodeAnalyses(caseDict);

    // Increment 7: the case-level tracer set. `count` is the switch and the
    // names give the slots a pipe's tracerInjection{} writes into. A negative
    // count is refused here; a count without names, or names that do not
    // match the count, is refused too, because an unnamed tracer is a slot
    // nothing can inject into.
    if (caseDict.has("tracers"))
    {
        const Dictionary& td = caseDict.getDict("tracers");
        net.tracerCount = static_cast<int>(td.getScalarOr("count", 0.0));
        if (net.tracerCount < 0)
            cfFatal("steadyNetwork: tracers count is negative: it is a number "
                    "of species, not a signed quantity");
        if (td.has("names"))
            net.tracerNames = td.getWordList("names");
        if (net.tracerCount > 0 &&
            static_cast<int>(net.tracerNames.size()) != net.tracerCount)
            cfFatal("steadyNetwork: tracers declares count "
                    + std::to_string(net.tracerCount) + " but "
                    + std::to_string(net.tracerNames.size()) + " names: one "
                      "name per species, or the slots have no handle");
        if (net.tracerCount == 0 && !net.tracerNames.empty())
            cfFatal("steadyNetwork: tracers declares names but count 0: the "
                    "names are read by nothing");
    }

    if (!caseDict.has("pipes")) cfFatal("steadyNetwork: case has no pipes{} block");
    // 5.477 (HX2P): parse the two-pass exchanger's grammar before the pipes
    // so each member pipe is flagged as a marched (thermalOn) row while its
    // own keys are validated; the names are resolved after pipes{} is built.
    const bool hxTwoPassDeclared = caseDict.has("hxTwoPass");
    HxTwoPassSpec hxTwoPassParsed;
    if (hxTwoPassDeclared)
        hxTwoPassParsed = loadHxTwoPass(caseDict, "steadyNetwork");
    const Dictionary& pipes = caseDict.getDict("pipes");
    if (hxTwoPassDeclared)
    {
        if (!pipes.has(hxTwoPassParsed.hotPipeName))
            cfFatal("steadyNetwork: hxTwoPass hotPipe '"
                    + hxTwoPassParsed.hotPipeName
                    + "' is not declared in pipes{}");
        if (!pipes.has(hxTwoPassParsed.coldPipeName))
            cfFatal("steadyNetwork: hxTwoPass coldPipe '"
                    + hxTwoPassParsed.coldPipeName
                    + "' is not declared in pipes{}");
        if (hxTwoPassParsed.hotPipeName == hxTwoPassParsed.coldPipeName)
            cfFatal("steadyNetwork: hxTwoPass hotPipe and coldPipe are the"
                    " same pipe '" + hxTwoPassParsed.hotPipeName + "'");
    }
    for (const std::string& name : pipes.keys())
    {
        const Dictionary& pd = pipes.getDict(name);
        NetworkPipe p;
        p.name = name;
        p.hxTwoPassMember = hxTwoPassDeclared
            && (name == hxTwoPassParsed.hotPipeName
                || name == hxTwoPassParsed.coldPipeName);
        p.fromName = pd.getWord("from");
        p.toName = pd.getWord("to");
        p.length = pd.getScalar("length");
        p.diameter = pd.getScalar("diameter");
        p.roughness = pd.getScalarOr("roughness", 0.0);
        p.elevation = pd.getScalarOr("elevation", 0.0);
        p.valveK = pd.getScalarOr("valve", 0.0);
        // 5.246 (P0): the control-valve family. `fcv` states a rate duty,
        // `blockValve` a shut valve, `checkValve` a one-way edge.
        p.fcvFlow = pd.getScalarOr("fcv",
            std::numeric_limits<double>::quiet_NaN());
        p.blockValve = pd.getScalarOr("blockValve", 0.0) != 0.0;
        p.checkValve = pd.getScalarOr("checkValve", 0.0) != 0.0;
        p.pumpHead = pd.getScalarOr("pumpHead", 0.0);
        p.pumpRate = pd.getScalarOr("pumpRate", 0.0);
        p.pumpShutoffHead = pd.getScalarOr("pumpShutoffHead", p.pumpHead);
        p.pumpStages = pd.getScalarOr("pumpStages", 1.0);
        p.pumpSpeed = pd.getScalarOr("pumpSpeed", 1.0);
        p.pumpGasFraction = pd.getScalarOr("pumpGasFraction", 0.0);
        p.pumpIntakePressure = pd.getScalarOr("pumpIntakePressure", 0.0);
        p.coupledResistance = pd.getScalarOr("coupledResistance", 0.0);
        p.analyticDeriv = pd.getScalarOr("analyticDeriv", 0.0) != 0.0;
        // 5.191 (G7): the positive-displacement machine. displacement is the
        // switch (m3/rev); with it the row's machine curve is the machine's
        // own slip law, so a centrifugal pumpHead on the same pipe is refused
        // (one row, one machine), as is a compressor and a coupled edge.
        if (pd.has("pcp"))
        {
            const Dictionary& pc = pd.getDict("pcp");
            p.pcpOn = true;
            p.pcpDisplacement = pc.getScalarOr("displacement", 0.0);
            p.pcpSpeed = pc.getScalarOr("speed", 0.0);
            p.pcpSlip = pc.getScalarOr("slip", 0.0);
            if (!(p.pcpDisplacement > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' pcp needs a"
                        " positive displacement (m3/rev): it is the volume one"
                        " revolution moves before slip");
            if (!(p.pcpSpeed > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' pcp needs a"
                        " positive speed (rev/s)");
            if (!(p.pcpSlip > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' pcp needs a"
                        " positive slip (m3/(s Pa)): q = nV - C dp, and a zero"
                        " C is a machine that holds any pressure at any rate");
            if (p.pumpHead > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares both a"
                        " pcp and a centrifugal pumpHead: one row carries one"
                        " machine curve");
        }
        // 5.192 (G8): the jet pump. `nozzleArea` is the switch. The row
        // carries the COMBINED stream (q_d = q_n + q_s) and the machine
        // splits it, so the entrained share is q - q_n and the other stream
        // has nowhere else to come from on a lumped nodal balance.
        if (pd.has("jetPump"))
        {
            const Dictionary& jd = pd.getDict("jetPump");
            p.jetOn = true;
            p.jetMotiveRate = jd.getScalarOr("motiveRate", 0.0);
            p.jetNozzleArea = jd.getScalarOr("nozzleArea", 0.0);
            p.jetThroatArea = jd.getScalarOr("throatArea", 0.0);
            p.jetThroatLength = jd.getScalarOr("throatLength", 0.0);
            p.jetFrictionFactor = jd.getScalarOr("frictionFactor", 0.0);
            if (!(p.jetNozzleArea > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' jetPump needs a"
                        " positive nozzleArea: it is the bore the motive"
                        " stream is accelerated through, and the switch");
            if (!(p.jetThroatArea > p.jetNozzleArea))
                cfFatal("steadyNetwork: pipe '" + name + "' jetPump needs"
                        " throatArea > nozzleArea: the annulus A_t - A_n is"
                        " what the entrained stream comes in through, and the"
                        " throat balance divides by m - 1");
            if (!(p.jetMotiveRate > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' jetPump needs a"
                        " positive motiveRate: with no jet there is no"
                        " momentum to hand to the entrained stream");
            if (p.jetThroatLength < 0.0 || p.jetFrictionFactor < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' jetPump throat"
                        " length and friction factor are non-negative");
            if (p.pumpHead > 0 || p.pcpOn || p.rodPlungerDiameter > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares a"
                        " jetPump beside another machine: one row carries one"
                        " machine curve");
        }
        // 5.463 (D1): ESP booster as its own row slot. The head curve is the
        // BEP-anchored quadratic mapped through the affinity laws; GVF is a
        // declared row constant, so the mixture density does not ride q.
        if (pd.has("esp"))
        {
            const Dictionary& ed = pd.getDict("esp");
            p.espOn = true;
            p.espRatedSpeed = ed.getScalarOr("ratedSpeed", 0.0);
            p.espOperatingSpeed = ed.getScalarOr("operatingSpeed", 0.0);
            p.espBepFlow = ed.getScalarOr("bepFlow", 0.0);
            p.espBepHead = ed.getScalarOr("bepHead", 0.0);
            p.espShutoffHead = ed.getScalarOr("shutoffHead", 0.0);
            p.espGvf = ed.getScalarOr("gvf", 0.0);
            p.espGasDensity = ed.getScalarOr("gasDensity", 0.0);
            if (!(p.espRatedSpeed > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp needs a"
                        " positive rated speed (rpm)");
            if (!(p.espOperatingSpeed > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp needs a"
                        " positive operating speed (rpm)");
            if (!(p.espBepFlow > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp needs a"
                        " positive BEP flow (m3/s) at rated speed");
            if (!(p.espBepHead > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp needs a"
                        " positive BEP head (m) at rated speed");
            if (!(p.espShutoffHead >= p.espBepHead))
                cfFatal("steadyNetwork: pipe '" + name + "' esp shutoff head"
                        " sits below the BEP head: a machine that boosts"
                        " harder at rated than at shutoff is not a pump");
            if (!(p.espGvf >= 0.0 && p.espGvf < 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp GVF must be"
                        " in [0,1)");
            if (p.espGvf > 0.0 && !(p.espGasDensity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' esp needs a"
                        " positive gas density when GVF > 0");
            if (p.pumpHead > 0 || p.pcpOn || p.jetOn
                || p.rodPlungerDiameter > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares an esp"
                        " beside another machine: one row carries one"
                        " machine curve");
            // d rho_mix/dq == 0 self-check: re-evaluate the mixture density
            // under a q perturbation and refuse if it moves. The probe rides
            // any representative liquid density; the drift is identically zero
            // because neither mixture density feeds off q.
            const double espDrift = espMixtureDrift(p, 900.0, p.espBepFlow);
            if (!(espDrift <= 1e-12))
                cfFatal("steadyNetwork: pipe '" + name + "' esp mixture"
                        " density drifted under a q perturbation (|"
                        + std::to_string(espDrift)
                        + "|): the homogeneous mixture must be a row"
                        " constant, not a slip/flash solution");
        }
        // 5.645 (G1): MAP pump map brought onto the network row as a
        // piecewise-linear lift curve. The curve is sliced at operatingGvf
        // from the MultiphasePumpMap point element itself (one solve per FN
        // grid line); q must be strictly ascending and lift strictly
        // decreasing, so every segment contributes s = -dL/dq > 0.
        if (pd.has("pumpMap"))
        {
            const Dictionary& md = pd.getDict("pumpMap");
            if (p.pumpHead > 0 || p.pcpOn || p.jetOn || p.espOn
                || p.rodPlungerDiameter > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares a"
                        " pumpMap beside another machine: one row carries one"
                        " machine curve");
            MultiphasePumpMap m;
            if (!md.has("gvfGrid") || !md.has("fnGrid") || !md.has("flow")
                || !md.has("dp"))
                cfFatal("steadyNetwork: pipe '" + name + "' pumpMap needs"
                        " gvfGrid, fnGrid, flow and dp");
            m.gvfGrid = md.getScalarList("gvfGrid");
            m.fnGrid = md.getScalarList("fnGrid");
            m.flow = md.getScalarList("flow");
            m.dp = md.getScalarList("dp");
            if (md.has("power"))
                m.power = md.getScalarList("power");
            else
                m.power.assign(m.flow.size(), 0.0);
            m.operatingGvf = md.getScalarOr("operatingGvf", -1.0);
            if (!(m.operatingGvf >= 0.0 && m.operatingGvf <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' pumpMap needs"
                        " operatingGvf in [0,1]");
            p.tableMachineOn = true;
            p.tableMachineModel = "map";
            p.tableMachineQ.clear();
            p.tableMachineLift.clear();
            for (double fn : m.fnGrid)
            {
                m.operatingFn = fn;
                const MultiphasePumpMapSolution sol = multiphasePumpMapSolve(m);
                if (sol.gasLocked || !(sol.pressureRise > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' pumpMap is"
                            " gas-locked at an FN grid line: no monotone lift"
                            " curve exists");
                p.tableMachineQ.push_back(sol.flow);
                p.tableMachineLift.push_back(sol.pressureRise);
            }
            if (p.tableMachineQ.size() < 2)
                cfFatal("steadyNetwork: pipe '" + name + "' pumpMap needs at"
                        " least 2 FN points for a curve");
            for (std::size_t i = 1; i < p.tableMachineQ.size(); ++i)
            {
                const double s = -(p.tableMachineLift[i]
                                   - p.tableMachineLift[i - 1])
                               / (p.tableMachineQ[i]
                                  - p.tableMachineQ[i - 1]);
                if (!(p.tableMachineQ[i] > p.tableMachineQ[i - 1]))
                    cfFatal("steadyNetwork: pipe '" + name + "' pumpMap flow"
                            " is not strictly ascending along FN: a monotone"
                            " row conductance needs a strictly increasing q"
                            " grid");
                if (!(s > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' pumpMap"
                            " segment slope s <= 0: an artificial or flat"
                            " map table is refused (no positive conductance)");
            }
        }
        // 5.463 (D1): completion series drops on the row bore. These are
        // resistances (not machines), so several may stack on one line; the
        // parameters are checked here and the laws are priced in the row law.
        if (pd.has("icd"))
        {
            const Dictionary& id = pd.getDict("icd");
            p.icdOn = true;
            p.icdLinear = id.getScalarOr("linearCoeff", 0.0);
            p.icdQuadratic = id.getScalarOr("quadraticCoeff", 0.0);
            p.icdSwitchGvf = id.getScalarOr("gasSwitchGvf", 0.0);
            p.icdGasFactor = id.getScalarOr("gasQuadraticFactor", 1.0);
            p.icdGvf = id.getScalarOr("flowingGvf", 0.0);
            if (!(p.icdLinear >= 0.0) || !(p.icdQuadratic >= 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' icd coefficients"
                        " are non-negative: dp = a q + b q^2");
            if (!(p.icdLinear > 0.0 || p.icdQuadratic > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' icd needs a"
                        " positive linear or quadratic coefficient");
            if (p.icdGvf < 0.0 || p.icdGvf > 1.0 || p.icdSwitchGvf < 0.0
                || p.icdSwitchGvf > 1.0)
                cfFatal("steadyNetwork: pipe '" + name + "' icd GVF and switch"
                        " lie in [0, 1]");
            if (!(p.icdGasFactor >= 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' icd gas factor is"
                        " non-negative");
        }
        if (pd.has("perforation"))
        {
            const Dictionary& pf = pd.getDict("perforation");
            p.perfOn = true;
            p.perfHoleD = pf.getScalarOr("holeDiameter", 0.0);
            p.perfHoleN = static_cast<int>(pf.getScalarOr("holeCount", 0.0));
            p.perfCd = pf.getScalarOr("dischargeCoeff", 0.0);
            if (!(p.perfHoleD > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' perforation needs a"
                        " positive hole diameter");
            if (!(p.perfHoleN >= 1))
                cfFatal("steadyNetwork: pipe '" + name + "' perforation needs"
                        " at least one hole");
            if (!(p.perfCd > 0.0 && p.perfCd <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' perforation Cd lies"
                        " in (0, 1]");
        }
        if (pd.has("meter"))
        {
            const Dictionary& md = pd.getDict("meter");
            p.meterOn = true;
            p.meterBeta = md.getScalarOr("beta", 0.0);
            p.meterCd = md.getScalarOr("dischargeCoeff", 0.0);
            p.meterKappa = md.getScalarOr("kappa", 0.0);
            if (!(p.meterBeta > 0.0 && p.meterBeta < 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' meter beta lies in"
                        " (0, 1)");
            if (!(p.meterCd > 0.0 && p.meterCd <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' meter Cd lies in"
                        " (0, 1]");
            if (!(p.meterKappa >= 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' meter kappa is"
                        " non-negative");
        }
        // Gas-lift valve (5.89, D1 increment 3). The port bore is `diameter`;
        // liftDomePressure is the switch, and addPipe owns the parameter scope.
        p.liftDomePressure = pd.getScalarOr("liftDomePressure", 0.0);
        p.liftAreaRatio = pd.getScalarOr("liftAreaRatio", 0.0);
        p.liftSpringPressure = pd.getScalarOr("liftSpringPressure", 0.0);
        p.liftDischargeCoeff = pd.getScalarOr("liftDischargeCoeff", 0.0);
        p.liftKappa = pd.getScalarOr("liftKappa", 0.0);
        // Rod pump (5.90, D1 increment 4). The barrel bore is the switch, and
        // addPipe owns the declaration scope. Absent keys leave every field at
        // its 0 and the pipe is read as the pipe it was before this increment.
        p.rodPlungerDiameter = pd.getScalarOr("rodPlungerDiameter", 0.0);
        p.rodStrokeLength = pd.getScalarOr("rodStrokeLength", 0.0);
        p.rodStrokesPerMinute = pd.getScalarOr("rodStrokesPerMinute", 0.0);
        p.rodDiameter = pd.getScalarOr("rodDiameter", 0.0);
        p.rodLength = pd.getScalarOr("rodLength", 0.0);
        p.rodYoungModulus = pd.getScalarOr("rodYoungModulus", 0.0);
        p.rodDensity = pd.getScalarOr("rodDensity", 0.0);
        if (p.rodPlungerDiameter < 0)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' has a negative rodPlungerDiameter: a barrel bore is a "
                      "length (0 means no pump)");
        if (p.rodPlungerDiameter == 0
            && (pd.has("rodStrokeLength") || pd.has("rodStrokesPerMinute")
                || pd.has("rodDiameter") || pd.has("rodLength")
                || pd.has("rodYoungModulus") || pd.has("rodDensity")))
            cfFatal("steadyNetwork: pipe '" + name
                    + "' declares a rod-pump parameter without "
                      "rodPlungerDiameter: the barrel bore is what switches the "
                      "pump on, and the rest would be read by nothing");
        if (p.rodPlungerDiameter > 0 && net.hasBlackOil)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' is a rod pump on a black-oil network: the barrel fills "
                      "with the fluid at the intake pressure and this increment "
                      "does not price a two-phase column above it");
        if (p.rodPlungerDiameter > 0 && net.hasPvtFluid)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' is a rod pump on a property-varying fill: the node "
                      "model books each row's volume at that row's own upstream "
                      "density, so a barrel that compresses what it takes would "
                      "be counted twice on the way to the surface; this "
                      "increment prices an incompressible barrel on a constant "
                      "fluid { rho mu }");
        if (p.liftDomePressure < 0)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' has a negative liftDomePressure: a dome charge is an "
                      "absolute pressure (0 means no valve)");
        if (p.liftDomePressure == 0
            && (pd.has("liftAreaRatio") || pd.has("liftSpringPressure")
                || pd.has("liftDischargeCoeff") || pd.has("liftKappa")))
            cfFatal("steadyNetwork: pipe '" + name
                    + "' declares a lift-valve parameter without "
                      "liftDomePressure: the dome charge is what switches the "
                      "valve on, and the rest would be read by nothing");
        if (p.liftDomePressure > 0 && net.hasBlackOil)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' is a gas-lift valve on a black-oil network: a lift "
                      "valve injects gas into a node whose liquid already "
                      "carries its own solution gas, and this increment prices "
                      "the injection string, not the two-phase column");
        if (p.liftDomePressure > 0 && !net.hasPvtFluid)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' is a gas-lift valve on a constant-property network: "
                      "the isentropic nozzle prices the lift gas at the "
                      "density of its own upstream pressure, which needs a "
                      "fluid { pvt } table");
        p.annulusInner = pd.getScalarOr("dInner", 0.0);
        if (p.annulusInner < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative dInner");
        // Eccentric annulus (5.87, C3 increment 2): the axis offset of the
        // inner bore, in metres. Absent or 0 is concentric and the closed
        // Fredrickson-Bird branch below is untouched. addPipe owns the scope
        // checks (contact, no-dInner, power-law) and resolves the cross-section
        // integral once there, so the rate solve reads a number.
        p.eccentricity = pd.getScalarOr("eccentricity", 0.0);
        // Writable flow-pattern dispatch (5.88, D4 increment 2): which
        // Beggs-Brill holdup law prices this two-phase pipe. -1 (absent) asks
        // the map, which is 5.85's path untouched; addPipe owns the scope
        // checks (single-phase network, the transition blend, out of range).
        p.flowPattern = static_cast<int>(pd.getScalarOr("flowPattern", -1.0));
        if (pd.has("flowPattern")
            && pd.getScalar("flowPattern")
                   != static_cast<double>(p.flowPattern))
        {
            cfFatal("steadyNetwork: pipe '" + name
                    + "' declares a fractional flowPattern: it is a regime "
                      "index (0 segregated, 2 intermittent, 3 distributed), "
                      "not a fraction");
        }
        // PIPESIM-style orthogonal map axis: WHICH map produces the regime.
        // A WORD, not an index, so it cannot be confused with the numeric
        // `flowPattern` regime override. addPipe owns the scope checks
        // (single-phase network, unknown map code).
        p.flowPatternMap = -1;
        if (pd.has("flowPatternMap"))
        {
            const std::string mw = pd.getWord("flowPatternMap");
            if (mw == "beggsBrill") p.flowPatternMap = FLOW_MAP_BB;
            else if (mw == "taitelDukler") p.flowPatternMap = FLOW_MAP_TD;
            else if (mw == "dunsRos") p.flowPatternMap = FLOW_MAP_DR;
            else if (mw == "orkiszewski") p.flowPatternMap = FLOW_MAP_ORK;
            else if (mw == "eaton") p.flowPatternMap = FLOW_MAP_EATON;
            else if (mw == "mukherjeeBrill") p.flowPatternMap = FLOW_MAP_MB;
            else if (mw == "govierAziz") p.flowPatternMap = FLOW_MAP_GA;
            else
                cfFatal("steadyNetwork: pipe '" + name
                        + "' declares an unknown flowPatternMap '" + mw
                        + "': the implemented maps are beggsBrill, "
                          "taitelDukler, dunsRos, orkiszewski, eaton, "
                          "mukherjeeBrill and govierAziz");
        }
        // 5.143 (G4): WHICH published holdup law prices this two-phase
        // pipe. A WORD, not an index: a number here would silently alias
        // the flowPattern regime indices. It composes with the map above
        // instead of clashing with it; addPipe owns the scope checks.
        p.correlation = 0;
        if (pd.has("correlation"))
        {
            const std::string cw = pd.getWord("correlation");
            if (cw == "beggsBrill") p.correlation = 0;
            else if (cw == "hagedornBrown") p.correlation = 1;
            else if (cw == "dunsRos") p.correlation = 2;
            else if (cw == "olgasSteady") p.correlation = 3;
            else if (cw == "mukherjeeBrill") p.correlation = 4;
            else if (cw == "lockhartMartinelli") p.correlation = 5;
            else if (cw == "orkiszewski") p.correlation = 6;
            else if (cw == "gray") p.correlation = 7;
            else if (cw == "ansari") p.correlation = 8;
            else if (cw == "zhangEtAl") p.correlation = 9;
            else if (cw == "taitelDukler") p.correlation = 10;
            else if (cw == "govierAziz") p.correlation = 11;
            else if (cw == "oliemans") p.correlation = 12;
            else if (cw == "baxendellThompson") p.correlation = 13;
            else if (cw == "duklerKagan") p.correlation = 14;
            else if (cw == "fanBrill") p.correlation = 15;
            else if (cw == "shippen") p.correlation = 16;
            else if (cw == "salama") p.correlation = 17;
            else if (cw == "eaton") p.correlation = 18;
            else if (cw == "noslip") p.correlation = 19;
            else if (cw == "griffithWallis") p.correlation = 20;
            else if (cw == "tuffpSteady") p.correlation = 21;
            else if (cw == "xiao") p.correlation = 22;
            else if (cw == "dukler") p.correlation = 23;
            else if (cw.size() > 4 && cw.compare(0, 4, "user") == 0)
            {
                // 5.270 (batch I3): userN, N = 1..40. The digits must be the
                // whole tail (a stray letter is a typo, not a law).
                const std::string tail = cw.substr(4);
                bool ok = !tail.empty();
                int n = 0;
                for (char ch : tail)
                {
                    if (ch < '0' || ch > '9') { ok = false; break; }
                    n = n * 10 + (ch - '0');
                }
                if (!ok || n < 1 || n > 40)
                    cfFatal("steadyNetwork: pipe '" + name + "' correlation '"
                            + cw + "': the user plug-ins are user1..user40");
                p.correlation = 100 + n;
            }
            else
                cfFatal("steadyNetwork: pipe '" + name + "' unknown "
                        "correlation '" + cw + "': the published holdup laws "
                        "are beggsBrill, hagedornBrown, dunsRos, olgasSteady, "
                        "mukherjeeBrill, lockhartMartinelli, orkiszewski, "
                        "gray, ansari, zhangEtAl, taitelDukler, govierAziz, "
                        "oliemans, baxendellThompson, duklerKagan, fanBrill, "
                        "shippen, salama, eaton, noslip, griffithWallis, "
                        "tuffpSteady, xiao, dukler, or "
                        "user1..user40");
        }
        // 5.269 (batch I3): the declared variant, legal only on its family.
        p.variant = 0;
        if (pd.has("correlationVariant"))
        {
            p.variant = static_cast<int>(pd.getScalar("correlationVariant"));
            const int need = p.variant == 1 ? 0
                           : p.variant == 2 ? 1
                           : p.variant == 3 ? 2 : -1;
            if (need < 0)
                cfFatal("steadyNetwork: pipe '" + name + "' correlationVariant "
                        + std::to_string(p.variant) + ": the declared variants "
                          "are 1 (rhoSInEk, beggsBrill), 2 (noFloor, "
                          "hagedornBrown) and 3 (noRl1, dunsRos)");
            if (p.correlation != need)
                cfFatal("steadyNetwork: pipe '" + name + "' correlationVariant "
                        + std::to_string(p.variant) + " needs correlation "
                        + correlationName(need) + ": a variant is a declared "
                        "branch of one family, not a global switch");
        }
        // 5.270 (batch I3): the user correlation library. A userN code MUST
        // name its library; a library on a non-user code prices nothing and is
        // refused rather than silently dropped. The load happens HERE, at
        // parse time, so a broken plug-in is a loud refusal, never a silent
        // fallback to a shipped law.
        p.correlationLibrary.clear();
        p.userHoldup = nullptr;
        if (pd.has("correlationLibrary"))
        {
            p.correlationLibrary = pd.getWord("correlationLibrary");
            if (p.correlation < 100)
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "correlationLibrary on correlation "
                        + correlationName(p.correlation) + ": the library is "
                        "the plug-in body of a user1..user40 code and prices "
                        "nothing else");
            p.userHoldup = cfUserCorrelationLoad(p.correlationLibrary);
        }
        if (p.correlation >= 100 && p.correlationLibrary.empty())
            cfFatal("steadyNetwork: pipe '" + name + "' declares "
                    "correlation " + correlationName(p.correlation)
                    + " without correlationLibrary: a user correlation is "
                      "named by its words AND priced by its library");
        // The user device plug-in: one series machine declared per pipe.
        // `device { library "path"; init "..." | { ... }; }`. The library is
        // dlopen()ed and its instance CREATED HERE, at parse time, so a
        // broken plug-in is a loud refusal, never a silent zero on the row.
        // `init` reaches cf_device_create untouched as a quoted string, or
        // rendered as canonical JSON when it is written as a nested block.
        p.deviceOn = false;
        p.deviceLibrary.clear();
        p.deviceInit.clear();
        p.device = nullptr;
        if (pd.has("device"))
        {
            const Dictionary& dd = pd.getDict("device");
            rejectAnalysisKeys(dd, {"library", "init"},
                               "pipe '" + name + "' device{}:");
            if (!dd.has("library"))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' declares device{} without a library: the "
                          "machine is priced by its shared object, the "
                          "block only names it");
            p.deviceLibrary = dd.getWord("library");
            if (dd.has("init"))
            {
                const Dictionary::Node& in = dd.find("init");
                p.deviceInit = in.kind == Dictionary::Kind::block
                                   ? dictNodeToJson(*in.block)
                                   : in.word;
            }
            p.deviceOn = true;
            p.device = cfUserDeviceLoad(p.deviceLibrary, p.deviceInit);
        }
        // 2026-11-25: opt-in Griffith bubble/mist branches for the classic
        // Hagedorn-Brown vertical method. Only legal with the hagedornBrown
        // holdup law - a different correlation has no Griffith chart to
        // supplement, so a declaration there is refused loudly.
        p.hbGriffith = false;
        if (pd.has("hbGriffith"))
        {
            const std::string gw = pd.getWord("hbGriffith");
            if (gw == "true") p.hbGriffith = true;
            else if (gw == "false") p.hbGriffith = false;
            else cfFatal("steadyNetwork: pipe '" + name
                         + "' hbGriffith must be true or false");
            if (p.correlation != 1)
                cfFatal("steadyNetwork: pipe '" + name
                        + "' hbGriffith needs correlation hagedornBrown");
        }
        // 5.144 (G6): the passive steady temperature march. Every key is
        // optional; all absent is the isothermal march, bit for bit. The
        // scope rules (marched fluid, c_p, wall model, pvt inlet T) live
        // in addPipe; here the grammar and the SHAPE of the declaration
        // are checked, because only the parser can see which keys were
        // actually written.
        const bool wallDeclared = pd.has("wall");
        const bool thermalDeclared =
            pd.has("jouleThomson") || pd.has("wallHeatTransfer")
            || pd.has("insulation") || wallDeclared
            || pd.has("wallHeatTransferSegments") || pd.has("wallModel")
            || pd.has("wallTemperature") || pd.has("surfaceTemperature")
            || pd.has("geothermalGradient") || pd.has("heatCapacity")
            || pd.has("temperatureFeedback");
        // 5.189: `jouleThomson eos` / `jouleThomson eosSrk` asks the fluid's
        // own equation of state for the coefficient at each segment's state.
        // It needs a composition, so it is refused on the black-oil and
        // plain-table paths instead of silently pricing zero.
        p.jouleThomson = 0.0;
        p.jouleThomsonFromEos = false;
        p.jouleThomsonEosIsSrk = false;
        if (pd.has("jouleThomson"))
        {
            if (pd.find("jouleThomson").kind == Dictionary::Kind::word)
            {
                const std::string jt = pd.getWord("jouleThomson");
                if (jt == "eos" || jt == "eosSrk")
                {
                    p.jouleThomsonFromEos = true;
                    p.jouleThomsonEosIsSrk = (jt == "eosSrk");
                    if (!net.pvtFluid.composition)
                        cfFatal("steadyNetwork: pipe '" + name
                                + "' declares jouleThomson " + jt
                                + " but the fluid has no composition: an "
                                  "EOS-derived Joule-Thomson needs a "
                                  "compositional pvt fluid");
                }
                else
                    cfFatal("steadyNetwork: pipe '" + name
                            + "' unknown jouleThomson '" + jt
                            + "': give a number in K/Pa, or eos / eosSrk");
            }
            else
                p.jouleThomson = pd.getScalar("jouleThomson");
        }
        p.wallHeatTransfer = pd.getScalarOr("wallHeatTransfer", 0.0);
        p.wallHeatTransferSegments =
            pd.has("wallHeatTransferSegments")
                ? pd.getScalarList("wallHeatTransferSegments")
                : std::vector<double>{};
        p.wallModel = 0;
        if (pd.has("wallModel"))
        {
            const std::string wm = pd.getWord("wallModel");
            if (wm == "constant") p.wallModel = 0;
            else if (wm == "geothermal") p.wallModel = 1;
            else
                cfFatal("steadyNetwork: pipe '" + name + "' unknown wallModel '"
                        + wm + "': the steady thermal wall is constant or "
                          "geothermal");
        }
        p.wallTemperature = pd.getScalarOr("wallTemperature", 0.0);
        p.surfaceTemperature = pd.getScalarOr("surfaceTemperature", 0.0);
        p.geothermalGradient = pd.getScalarOr("geothermalGradient", 0.0);
        p.heatCapacity = pd.getScalarOr("heatCapacity", 0.0);
        // ---- Increment 5c (G6e): the HEAT EXCHANGER card. ----
        // One `heatExchanger {}` block rides the pipe and is read by the
        // steady thermal march only (the transient kernel carries no per-pipe
        // temperature, so a transient case with an exchanger is refused below).
        // The OLGA grammar is LABEL / TYPE / CAPACITY / TEMPERATURE (C) /
        // TIME / position; the steady kernel prices the single setpoint (TIME
        // is a transient-only axis) and the duty needs the stream's c_p.
        if (pd.has("heatExchanger"))
        {
            const Dictionary& hd = pd.getDict("heatExchanger");
            for (const std::string& k : hd.keys())
                if (k != "label" && k != "type" && k != "capacity"
                    && k != "temperature" && k != "setpoint"
                    && k != "position" && k != "absPosition"
                    && k != "section" && k != "time")
                    cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger "
                            "declares unknown key '" + k + "': an exchanger is "
                              "label, type (setpoint|controlled), capacity (W, "
                              "signed), temperature (C, the setpoint) and a "
                              "position (position / absPosition / section)");
            const std::string ht = hd.getWordOr("type", "setpoint");
            const bool controlled = (ht == "controlled");
            if (ht != "setpoint" && ht != "controlled")
                cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger type '"
                        + ht + "': the family is setpoint or controlled");
            const double cap = hd.getScalarOr("capacity", 0.0);
            if (controlled && cap == 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger is "
                        "controlled with a zero capacity: a fixed-duty card "
                        "prices no duty; give a signed capacity in W, or use "
                        "type setpoint");
            // The target temperature: OLGA TEMPERATURE is in Celsius; the
            // kernel marches in Kelvin. `setpoint` is accepted as an alias.
            double targetC = 0.0;
            if (hd.has("temperature"))
                targetC = hd.getScalar("temperature");
            else if (hd.has("setpoint"))
                targetC = hd.getScalar("setpoint");
            else if (!controlled)
                cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger is a "
                        "setpoint card with no temperature: give the target "
                        "outlet temperature in C");
            // A TIME series is the transient form; the steady march has no time
            // axis to interpolate against, so a declared series is refused
            // rather than silently priced at its first entry.
            if (hd.has("time"))
                cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger "
                        "declares a time series: the steady thermal march has "
                        "no time axis, give a single temperature (C)");
            // Position of the duty along the pipe. Default is the outlet.
            double arc = p.length;
            if (hd.has("absPosition"))
                arc = hd.getScalar("absPosition");
            else if (hd.has("position"))
                arc = hd.getScalar("position") * p.length;
            else if (hd.has("section"))
                arc = (hd.getScalar("section") - 0.5) * p.length / 24.0;
            if (!(arc >= 0.0 && arc <= p.length))
                cfFatal("steadyNetwork: pipe '" + name + "' heatExchanger "
                        "position " + std::to_string(arc) + " m lies outside "
                        "the pipe [0, " + std::to_string(p.length) + "] m");
            if (!(p.heatCapacity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                        "heatExchanger without a positive heatCapacity: the "
                        "duty is booked through m c_p dT = Q, so the march "
                        "cannot turn watts into a temperature step");
            p.hxPosition.push_back(arc);
            p.hxCapacity.push_back(cap);
            p.hxSetpoint.push_back(targetC + 273.15);
            p.hxControlled.push_back(controlled ? 1 : 0);
        }
        // 5.194 (G6d): the feedback switch. `temperatureFeedback true` turns
        // the passive temperature march into a coupled one: every segment
        // prices its rho/mu/sigma at the T the march has reached, and the mass
        // rate is booked at (pUp, T_in). It is refused wherever the fluid
        // cannot answer a (T, p) question, because there it would be a
        // declaration read by nothing:
        //   - a tabulated pvt table is ONE temperature's snapshot (rho(p), mu(p)),
        //     and inverting a temperature out of it would be inventing a model;
        //   - (5.459 / K1) a black-oil row with no thermal block, because with
        //     nothing marched there is no reached temperature either.
        // The second entry used to read "the black-oil layer is isothermal by
        // construction (its density / viscosity correlations never see T)". That
        // premise was wrong, and the increment retires it: Standing's bubble point,
        // Vazquez-Beggs' Rs and Bo, Beggs-Robinson's dead-oil viscosity, Lee's gas
        // viscosity and the DAK deviation factor are all functions of T, and
        // evaluateBlackOil() already hands every one of them fluid.temperature. The
        // layer was isothermal only in the sense that it stored one temperature, not
        // in the sense that it could not answer a (p, T) question - so a black-oil
        // row with a march to follow is now priced segment by segment at that march,
        // the same physics the network Newton's rate solve sees.
        // `false` is accepted and means the quiet default, exactly like
        // hbGriffith above: the key exists to be stated, not to be guessed.
        p.pvtTemperatureFeedback = false;
        if (pd.has("temperatureFeedback"))
        {
            const std::string fb = pd.getWord("temperatureFeedback");
            if (fb == "true") p.pvtTemperatureFeedback = true;
            else if (fb == "false") p.pvtTemperatureFeedback = false;
            else
                cfFatal("steadyNetwork: pipe '" + name + "' temperatureFeedback"
                        " must be true or false");
            if (p.pvtTemperatureFeedback)
            {
                // 5.459 (K1): the refusal this line used to raise on a black-oil
                // network rested on a premise that does not hold. The black-oil
                // correlations are NOT temperature-blind: Standing's bubble point,
                // Vazquez-Beggs Rs and Bo, Beggs-Robinson dead-oil viscosity, Lee's
                // gas viscosity and the DAK deviation factor are all functions of T,
                // and evaluateBlackOil() already hands them fluid.temperature. The
                // layer was isothermal only because it stored ONE temperature, not
                // because it could not answer a (p, T) question - so here the switch
                // is honoured instead of refused. What still cannot be honoured is the
                // switch on a row with no thermal block: with nothing marched there is
                // no reached temperature to price at, and the declaration would be read
                // by nothing, exactly the case the old refusal was really protecting.
                if (net.hasBlackOil && !p.thermalOn())
                    cfFatal("steadyNetwork: pipe '" + name + "' declares "
                            "temperatureFeedback on a black-oil row with no thermal"
                            " block to march: there is no reached temperature to price"
                            " at, so the switch would be read by nothing");
                // 5.459 (K1): the black-oil branch above answers the (p, T)
                // question through evaluateBlackOil(), so the "one temperature's
                // snapshot" objection - which is about a TABULATED table - does
                // not reach it.
                if (!net.hasBlackOil && !net.pvtFluid.liveFlash)
                    cfFatal("steadyNetwork: pipe '" + name + "' declares "
                            "temperatureFeedback on a fluid without a live "
                            "flash: a tabulated rho(p)/mu(p) table is one "
                            "temperature's snapshot, so re-pricing it at the "
                            "marched T would be inventing a temperature "
                            "model; declare compositional{ liveFlash true; }");
            }
        }
        // 5.188 (G6b): a LAYERED wall prices the per-unit-length coefficient
        // from the stack itself instead of from a declared number:
        //   U = 1 / ( sum_i ln(r_{i+1}/r_i)/(2 pi k_i) + 1/(2 pi r_out h_o) )
        // which is the series conductance of the cylindrical shells, plus the
        // optional outer film. Everything the march reads is therefore
        // re-derivable from the case text alone (the checker does exactly
        // that). A missing film is "the outside is at the wall temperature"
        // and contributes nothing; an explicit zero is refused, because a
        // declared-but-inert key is the thing this codebase does not carry.
        const bool insulatedDeclared = pd.has("insulation");
        if (insulatedDeclared)
        {
            const Dictionary& ins = pd.getDict("insulation");
            p.insulatedLayered = true;
            p.insulationInnerRadius = ins.getScalarOr("innerRadius", 0.0);
            p.layerThickness = ins.getScalarList("thickness");
            p.layerConductivity = ins.getScalarList("conductivity");
            p.insulationOuterFilm = ins.getScalarOr("outerCoefficient", 0.0);
            if (!(p.insulationInnerRadius > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' insulation needs a "
                        "positive innerRadius: the stack is radial from there");
            if (p.layerThickness.size() != p.layerConductivity.size()
                || p.layerThickness.empty())
                cfFatal("steadyNetwork: pipe '" + name + "' insulation needs "
                        "one conductivity per thickness entry (got "
                        + std::to_string(p.layerThickness.size()) + " / "
                        + std::to_string(p.layerConductivity.size()) + ")");
            for (double d : p.layerThickness)
                if (!(d > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' insulation "
                            "thickness must be positive: a zero shell is no "
                            "layer");
            for (double k : p.layerConductivity)
                if (!(k > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' insulation "
                            "conductivity must be positive");
            if (p.insulationOuterFilm < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' negative "
                        "insulation outerCoefficient: the film is a positive "
                        "number or absent");
            double r = p.insulationInnerRadius;
            double series = 0.0;
            for (std::size_t i = 0; i < p.layerThickness.size(); ++i)
            {
                const double rNext = r + p.layerThickness[i];
                series += std::log(rNext / r) / (2.0 * M_PI
                                                 * p.layerConductivity[i]);
                r = rNext;
            }
            p.insulationOuterRadius = r;
            if (p.insulationOuterFilm > 0.0)
                series += 1.0 / (2.0 * M_PI * r * p.insulationOuterFilm);
            p.wallHeatTransfer = 1.0 / series;
            if (pd.has("wallHeatTransfer")
                || pd.has("wallHeatTransferSegments"))
                cfFatal("steadyNetwork: pipe '" + name + "' declares both "
                        "insulation and a wallHeatTransfer: the layered stack "
                        "prices the coefficient, so a declared one is read by "
                        "nothing");
            if (wallDeclared)
                cfFatal("steadyNetwork: pipe '" + name + "' declares both "
                        "insulation{} and wall{}: the wall stack prices the"
                        " same coefficient, use one declaration");
        }
        // 5.476 (OLGA-keys / WALL group): the pipe-level wall{} block.
        //   thickness [t1 t2 ...]; material [name1 name2 ...];
        //   kappa <1/Pa>; elastic ON|OFF; power <W/m>; powerControl OFF;
        // The layer stack prices U through the same cylindrical series sum
        // `insulation{}` uses (r_in = declared bore radius, no outer film in
        // this subset). MATERIAL names resolve against the case-level
        // materials{} table; an undeclared name is refused. ELASTIC ON
        // applies A(p) = A0 (1 + kappa p) with kappa either declared (KAPPA
        // override) or the public thin-wall hoop estimate D/(E t) of ONE
        // homogeneous layer. POWER is a distributed electric wall source
        // (W/m) on the steady thermal march; POWERCONTROL ON is a boundary.
        if (wallDeclared)
        {
            const Dictionary& wd = pd.getDict("wall");
            for (const std::string& k : wd.keys())
                if (k != "thickness" && k != "material" && k != "kappa"
                    && k != "elastic" && k != "power"
                    && k != "powerControl")
                    cfFatal("steadyNetwork: pipe '" + name + "' wall declares"
                            " unknown key '" + k + "': the WALL subset is"
                            " thickness, material, kappa, elastic, power and"
                            " powerControl");
            if (pd.has("wallHeatTransfer") || pd.has("wallHeatTransferSegments"))
                cfFatal("steadyNetwork: pipe '" + name + "' declares both "
                        "wall{} and a wallHeatTransfer: the wall stack prices"
                        " the coefficient, so a declared one is read by"
                        " nothing");
            if (pd.has("ductHeight") || pd.has("annulusInner"))
                cfFatal("steadyNetwork: pipe '" + name + "' declares wall{} on"
                        " a non-circular bore: the radial wall stack is"
                        " defined for the circular pipe only");
            p.wallDeclared = true;
            p.elasticOn = false;
            if (wd.has("elastic"))
            {
                const std::string ew = wd.getWord("elastic");
                if (ew == "ON") p.elasticOn = true;
                else if (ew == "OFF") p.elasticOn = false;
                else
                    cfFatal("steadyNetwork: pipe '" + name + "' wall elastic '"
                            + ew + "' must be ON or OFF");
            }
            if (wd.has("kappa"))
            {
                p.radialFlexibility = wd.getScalar("kappa");
                if (!(p.radialFlexibility > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' wall kappa must"
                            " be positive (1/Pa)");
                if (!p.elasticOn)
                    cfFatal("steadyNetwork: pipe '" + name + "' declares wall"
                            " kappa without elastic ON: with ELASTIC OFF the"
                            " flexibility is read by nothing");
            }
            const bool hasThick = wd.has("thickness");
            const bool hasMat = wd.has("material");
            if (hasThick != hasMat)
                cfFatal("steadyNetwork: pipe '" + name + "' wall needs both"
                        " thickness and material (one material name per"
                        " layer)");
            if (hasThick)
            {
                const std::vector<double> thick = wd.getScalarList("thickness");
                const std::vector<std::string> mats = wd.getWordList("material");
                if (thick.empty() || thick.size() != mats.size())
                    cfFatal("steadyNetwork: pipe '" + name + "' wall needs one"
                            " material per thickness entry (got "
                            + std::to_string(thick.size()) + " / "
                            + std::to_string(mats.size()) + ")");
                std::vector<double> keach;
                for (double d : thick)
                    if (!(d > 0.0))
                        cfFatal("steadyNetwork: pipe '" + name + "' wall"
                                " thickness must be positive: a zero shell is"
                                " no layer");
                for (const std::string& mname : mats)
                {
                    auto it = wallMaterials.find(mname);
                    if (it == wallMaterials.end())
                        cfFatal("steadyNetwork: pipe '" + name + "' wall"
                                " material '" + mname + "' is not declared in"
                                " materials{}: there is no built-in material"
                                " library");
                    keach.push_back(it->second.conductivity);
                }
                double r = 0.5 * p.diameter;
                if (!(r > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' wall stack"
                            " needs a positive diameter for the inner radius");
                p.insulationInnerRadius = r;
                p.layerThickness = thick;
                p.layerConductivity = keach;
                double series = 0.0;
                for (std::size_t i = 0; i < thick.size(); ++i)
                {
                    const double rNext = r + thick[i];
                    series += std::log(rNext / r) / (2.0 * M_PI * keach[i]);
                    r = rNext;
                }
                p.wallOuterRadius = r;
                p.insulationOuterRadius = r;
                p.insulatedLayered = true;
                p.wallLayerCount = static_cast<int>(thick.size());
                p.wallHeatTransfer = 1.0 / series;
                if (p.elasticOn && !wd.has("kappa"))
                {
                    if (thick.size() != 1)
                        cfFatal("steadyNetwork: pipe '" + name + "' wall"
                                " elastic ON over " + std::to_string(thick.size())
                                + " layers needs an explicit kappa: the"
                                  " thin-wall estimate D/(E t) is stated for"
                                  " one homogeneous layer");
                    auto it = wallMaterials.find(mats[0]);
                    const double E = it->second.emod;
                    if (!(E > 0.0))
                        cfFatal("steadyNetwork: pipe '" + name + "' wall"
                                " elastic ON with no kappa needs a positive"
                                " emod on material '" + mats[0] + "'");
                    p.radialFlexibility = p.diameter / (E * thick[0]);
                }
            }
            if (p.elasticOn && !(p.radialFlexibility > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' wall elastic ON"
                        " needs either kappa or a thickness/material layer"
                        " with a positive emod");
            if (wd.has("power"))
            {
                p.wallPower = wd.getScalar("power");
                if (!(p.wallPower > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' wall power must"
                            " be positive (W/m): an electric wall heater is a"
                            " positive source");
            }
            if (wd.has("powerControl"))
            {
                const std::string pcw = wd.getWord("powerControl");
                if (pcw != "OFF")
                    cfFatal("steadyNetwork: pipe '" + name + "' wall"
                            " powerControl '" + pcw + "': a closed power"
                            " control loop is a documented boundary; only OFF"
                            " (fixed declared power) is implemented");
                p.wallPowerControl = false;
            }
            if (!hasThick && !p.elasticOn && !(p.wallPower > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares an empty"
                        " wall{}: give thickness/material layers, elastic ON"
                        " or a positive power");
        }
        if (thermalDeclared || insulatedDeclared)
        {
            if (!net.hasBlackOil && !net.hasPvtFluid)
                cfFatal("steadyNetwork: pipe '" + name + "' declares thermal "
                        "keys on a network without a marched fluid: the "
                        "steady temperature march (5.144) rides a blackoil "
                        "or pvt march and a constant-property pipe has "
                        "nothing to carry it");
            if (p.wallHeatTransfer < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' negative "
                        "wallHeatTransfer: the overall coefficient per unit "
                        "length folds resistances into one positive number");
            for (double u : p.wallHeatTransferSegments)
                if (u < 0.0)
                    cfFatal("steadyNetwork: pipe '" + name + "' negative "
                            "wallHeatTransferSegments entry: a per-segment "
                            "coefficient is a positive number or zero "
                            "(insulated)");
            // 5.189: mu = R T^2 /(p c_p) dZ/dT - the EOS route cannot be
            // priced without the stream's c_p, and a silent zero would be a
            // declared-but-inert key.
            if (p.jouleThomsonFromEos && !(p.heatCapacity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "jouleThomson eos without a positive heatCapacity: "
                        "an EOS-derived Joule-Thomson is R T^2/(p c_p) dZ/dT");
            if (!p.thermalOn())
                cfFatal("steadyNetwork: pipe '" + name + "' declares thermal "
                        "keys but no heat: a thermal march needs a nonzero "
                        "jouleThomson or a positive wallHeatTransfer / "
                        "wallHeatTransferSegments / wall power entry");
            if (p.wallPower > 0.0 && !(p.heatCapacity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a wall"
                        " power source without a positive heatCapacity: the"
                        " power is booked through m c_p dT = Q");
            if (!p.wallHeatTransferSegments.empty())
            {
                if (p.wallHeatTransfer > 0.0)
                    cfFatal("steadyNetwork: pipe '" + name + "' declares both "
                            "a single wallHeatTransfer and a "
                            "wallHeatTransferSegments list: price the wall "
                            "one way or per march segment, not both");
                if (static_cast<int>(p.wallHeatTransferSegments.size()) != 24)
                    cfFatal("steadyNetwork: pipe '" + name + "' "
                            "wallHeatTransferSegments needs exactly 24 "
                            "entries, one per march segment (got "
                            + std::to_string(
                                  p.wallHeatTransferSegments.size()) + ")");
            }
            if (p.wallHeatTransferSegments.empty() && p.wallHeatTransfer <= 0.0
                && !(p.wallPower > 0.0))
            {
                // pure Joule-Thomson readout: no wall to relax toward, so
                // every wall key would be read by nothing
                if (pd.has("wallModel") || pd.has("wallTemperature")
                    || pd.has("surfaceTemperature")
                    || pd.has("geothermalGradient")
                    || (pd.has("heatCapacity") && !p.jouleThomsonFromEos
                        && !p.heatExchangerOn() && !p.hxTwoPassMember))
                    cfFatal("steadyNetwork: pipe '" + name + "' declares wall "
                            "keys without any wall exchange: a pure "
                            "Joule-Thomson march reads none of them");
            }
            else if (p.wallHeatTransfer > 0.0
                     || !p.wallHeatTransferSegments.empty())
            {
                if (p.wallModel == 0)
                {
                    if (!pd.has("wallTemperature"))
                        cfFatal("steadyNetwork: pipe '" + name + "' wall "
                                "exchange with the constant wall model needs "
                                "wallTemperature");
                    if (pd.has("surfaceTemperature")
                        || pd.has("geothermalGradient"))
                        cfFatal("steadyNetwork: pipe '" + name + "' declares "
                                "geothermal keys with wallModel constant: the "
                                "wall is at one temperature, the profile is "
                                "read by nothing");
                }
                else
                {
                    if (!pd.has("surfaceTemperature"))
                        cfFatal("steadyNetwork: pipe '" + name + "' geothermal "
                                "wall model needs surfaceTemperature: the "
                                "profile is anchored at the inlet datum");
                    if (pd.has("wallTemperature"))
                        cfFatal("steadyNetwork: pipe '" + name + "' declares "
                                "wallTemperature with wallModel geothermal: "
                                "the wall temperature comes from the profile");
                }
            }
            if (p.wallTemperature < 0.0 || p.surfaceTemperature < 0.0
                || p.geothermalGradient < 0.0 || p.heatCapacity < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' negative thermal "
                        "state: temperatures are kelvin, the gradient is "
                        "kelvin per metre and c_p is joules per kilogram "
                        "kelvin");
        }
        // ---- Increment 5: the controller family (PID / ESD / PSV). ----
        // The `controllers{}` block rides a pipe and is read by the transient
        // march only; the steady solver ignores it (so a steady case with a
        // declared controller is bit-identical to one without). The parser
        // owns the grammar: the type word, the non-negative gains and the
        // OLGA MODE range are refused here, loudly, before the first march.
        if (pd.has("controllers"))
        {
            const Dictionary& cd = pd.getDict("controllers");
            for (const std::string& k : cd.keys())
                if (k != "type" && k != "kp" && k != "ki" && k != "kd"
                    && k != "setpoint" && k != "mode" && k != "bias"
                    && k != "minSignal" && k != "maxSignal"
                    && k != "maxChange" && k != "openingTime"
                    && k != "closingTime" && k != "manualOutput"
                    && k != "openMode" && k != "delay" && k != "reset"
                    && k != "secondary" && k != "minSetpoint"
                    && k != "maxSetpoint" && k != "highFrom"
                    && k != "lowFrom" && k != "initialController"
                    && k != "lowLimit" && k != "highLimit"
                    && k != "function" && k != "input" && k != "measure"
                    && k != "pmcas" && k != "selectionMode"
                    && k != "amp1" && k != "amp2" && k != "normRange"
                    && k != "rangeCheck" && k != "tableX" && k != "tableY"
                    && k != "rhoSurface" && k != "outputUnit"
                    && k != "coefficients")
                    cfFatal("steadyNetwork: pipe '" + name + "' controllers "
                            "declares unknown key '" + k + "': a controller is "
                              "type, kp, ki, kd, setpoint, mode and the OLGA "
                              "extension keys bias, minSignal, maxSignal, "
                              "maxChange, openingTime, closingTime, "
                              "manualOutput, openMode, delay and reset, plus "
                              "the signal-family keys secondary, minSetpoint, "
                              "maxSetpoint, highFrom, lowFrom, "
                              "initialController, lowLimit, highLimit, "
                              "function, input, measure, pmcas and the six "
                              "new-kind keys selectionMode, amp1, amp2, "
                              "normRange, rangeCheck, tableX, tableY, "
                              "rhoSurface, outputUnit, coefficients");
            const std::string ct = cd.getWordOr("type", "");
            if (ct == "pid") p.controllerType = 1;
            else if (ct == "esd") p.controllerType = 2;
            else if (ct == "psv") p.controllerType = 3;
            else if (ct == "cascade") p.controllerType = 4;
            else if (ct == "selector") p.controllerType = 5;
            else if (ct == "scaler") p.controllerType = 6;
            else if (ct == "switch") p.controllerType = 7;
            else if (ct == "algebraic") p.controllerType = 8;
            else if (ct == "override") p.controllerType = 9;
            else if (ct == "asc") p.controllerType = 10;
            else if (ct == "manual") p.controllerType = 11;
            else if (ct == "table") p.controllerType = 12;
            else if (ct == "std") p.controllerType = 13;
            else if (ct == "linearcombination") p.controllerType = 14;
            else p.controllerType = 0;
            p.controllerKp = cd.getScalarOr("kp", 0.0);
            p.controllerKi = cd.getScalarOr("ki", 0.0);
            p.controllerKd = cd.getScalarOr("kd", 0.0);
            p.controllerSetpoint = cd.getScalarOr("setpoint", 0.0);
            p.controllerMode = static_cast<int>(cd.getScalarOr("mode", 1.0));
            // The OLGA keyinfo extension. Any declared key switches the
            // transient march to the full law (controllerModern); the steady
            // solver still ignores the semantics but owns the grammar, so the
            // same values are parsed and refused here.
            p.controllerModern = cd.has("bias") || cd.has("minSignal")
                || cd.has("maxSignal") || cd.has("maxChange")
                || cd.has("openingTime") || cd.has("closingTime")
                || cd.has("manualOutput") || cd.has("openMode")
                || cd.has("delay") || cd.has("reset") || cd.has("pmcas")
                || p.controllerType >= 4; // the new kinds have no minimal law
            p.controllerActuatorOn = cd.has("maxChange")
                || cd.has("openingTime") || cd.has("closingTime");
            p.controllerBias = cd.getScalarOr("bias", 0.0);
            p.controllerMinSignal = cd.getScalarOr("minSignal", 0.0);
            p.controllerMaxSignal = cd.getScalarOr("maxSignal", 1.0);
            p.controllerMaxChange = cd.getScalarOr("maxChange", 0.2);
            p.controllerOpeningTime = cd.getScalarOr("openingTime", 10.0);
            p.controllerClosingTime = cd.getScalarOr("closingTime", 10.0);
            p.controllerManualOutput = cd.getScalarOr("manualOutput", 0.0);
            const std::string om = cd.getWordOr("openMode", "above");
            if (om == "above") p.controllerOpenMode = 0;
            else if (om == "below") p.controllerOpenMode = 1;
            else p.controllerOpenMode = -1;
            p.controllerDelay = cd.getScalarOr("delay", 0.0);
            p.controllerReset = cd.getScalarOr("reset", 0.0);
            // Increment 5b: the signal-family keys. The steady march still
            // ignores the semantics; the grammar (and the refusals) are the
            // loader's, so both readers accept and reject the same cases.
            p.controllerSecondary = cd.getWordOr("secondary", "");
            p.controllerSetpointClamp = cd.has("minSetpoint")
                || cd.has("maxSetpoint");
            p.controllerMinSetpoint = cd.getScalarOr("minSetpoint", 0.0);
            p.controllerMaxSetpoint = cd.getScalarOr("maxSetpoint", 0.0);
            p.controllerHighFrom = cd.getWordOr("highFrom", "");
            p.controllerLowFrom = cd.getWordOr("lowFrom", "");
            const std::string ic = cd.getWordOr("initialController", "high");
            if (ic == "high") p.controllerInitial = 0;
            else if (ic == "low") p.controllerInitial = 1;
            else p.controllerInitial = -1;
            p.controllerHasLimits = cd.has("lowLimit") || cd.has("highLimit");
            // An undeclared limit is the keyinfo's empty default: never hit.
            p.controllerLowLimit = cd.getScalarOr("lowLimit", -1e300);
            p.controllerHighLimit = cd.getScalarOr("highLimit", 1e300);
            p.controllerFunction = cd.getWordOr("function", "");
            p.controllerInput = cd.getWordOr("input", "");
            // asc / std default to the flow gauge (see the transient mirror).
            const std::string ms = cd.getWordOr("measure",
                (ct == "asc" || ct == "std") ? "flow" : "pressure");
            if (ms == "pressure") p.controllerMeasure = 0;
            else if (ms == "flow") p.controllerMeasure = 1;
            else p.controllerMeasure = -1;
            // PMCAS: the trailing window (committed samples) over which the
            // controller's primary / measured variable is averaged. 0 = inert.
            p.controllerPmcasWindow =
                static_cast<int>(cd.getScalarOr("pmcas", 0.0));
            if (cd.has("pmcas") && p.controllerPmcasWindow < 1)
                cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                        "controllers pmcas window of "
                        + std::to_string(p.controllerPmcasWindow)
                        + ": the moving average needs at least one sample "
                          "(1 = the current value alone, the identity)");
            if (cd.has("mode")
                && cd.getScalar("mode")
                       != static_cast<double>(p.controllerMode))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                        "fractional controller mode: MODE is an integer 1..5 "
                        "(Auto, Manual, External signal, External setpoint, "
                        "Freeze)");
            if (p.controllerType < 1 || p.controllerType > 14)
                cfFatal("steadyNetwork: pipe '" + name + "' controllers type '"
                        + ct + "': the family is pid, esd, psv, cascade, "
                              "selector, scaler, switch, algebraic, override, "
                              "asc, manual, table, std or linearcombination");
            if (p.controllerKp < 0 || p.controllerKi < 0 || p.controllerKd < 0)
                cfFatal("steadyNetwork: pipe '" + name + "' has a negative "
                        "controller gain: a PID gain is a non-negative number");
            if (p.controllerMode < 1 || p.controllerMode > 5)
                cfFatal("steadyNetwork: pipe '" + name + "' controller mode "
                        + std::to_string(p.controllerMode) + " is outside "
                          "1..5: the OLGA MODE enum is Auto, Manual, External "
                          "signal, External setpoint and Freeze");
            if (p.controllerType == 1 && !(p.controllerKp > 0)
                && !(p.controllerKi > 0) && !(p.controllerKd > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a pid "
                        "with no gain: a controller that multiplies nothing "
                        "has no output to act on a valve");
            if (p.controllerType == 3 && !(p.controllerSetpoint > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a psv "
                        "without a positive setpoint: the relief threshold is "
                        "the pressure the valve opens above");
            if (p.controllerMaxSignal <= p.controllerMinSignal)
                cfFatal("steadyNetwork: pipe '" + name + "' controllers "
                        "maxSignal is not above minSignal: the output clamp "
                        "needs an ordered interval");
            if (!(p.controllerOpeningTime > 0)
                || !(p.controllerClosingTime > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' controllers travel "
                        "time is not positive: openingTime / closingTime are "
                        "the seconds a stroke takes, zero would divide by it");
            if (!(p.controllerMaxChange > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' controllers "
                        "maxChange is not positive: it is the output change "
                        "per second the actuator can make");
            if (p.controllerOpenMode < 0)
                cfFatal("steadyNetwork: pipe '" + name + "' controllers "
                        "openMode '" + om + "': the action direction is above "
                        "or below");
            if (p.controllerDelay < 0)
                cfFatal("steadyNetwork: pipe '" + name + "' controllers delay "
                        "is negative: a trip wait cannot run backwards");
            if (p.controllerType == 4)
            {
                if (p.controllerSecondary.empty())
                    cfFatal("steadyNetwork: pipe '" + name + "' cascade declares "
                            "no secondary: a cascade drives one PID controller's "
                            "setpoint terminal");
                if (!(p.controllerKp > 0) && !(p.controllerKi > 0)
                    && !(p.controllerKd > 0))
                    cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                            "cascade with no gain: its PID action computes "
                            "nothing");
                if (p.controllerSetpointClamp
                    && p.controllerMaxSetpoint <= p.controllerMinSetpoint)
                    cfFatal("steadyNetwork: pipe '" + name + "' cascade "
                            "maxSetpoint is not above minSetpoint: the setpoint "
                            "clamp needs an ordered interval");
            }
            if (p.controllerType == 5)
            {
                if (p.controllerHighFrom.empty() || p.controllerLowFrom.empty())
                    cfFatal("steadyNetwork: pipe '" + name + "' selector "
                            "declares both SUBCON terminals: highFrom and "
                            "lowFrom are required");
                if (p.controllerInitial < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' selector "
                            "initialController '" + ic + "': the branch is "
                            "high or low");
                if (cd.has("lowLimit") && cd.has("highLimit")
                    && p.controllerHighLimit <= p.controllerLowLimit)
                    cfFatal("steadyNetwork: pipe '" + name + "' selector "
                            "highLimit is not above lowLimit: the switch "
                            "interval must be ordered");
            }
            if (p.controllerType == 6)
            {
                if (!cd.has("lowLimit") || !cd.has("highLimit"))
                    cfFatal("steadyNetwork: pipe '" + name + "' scaler declares "
                            "no input range: lowLimit and highLimit are the "
                            "measuring span");
                if (p.controllerHighLimit <= p.controllerLowLimit)
                    cfFatal("steadyNetwork: pipe '" + name + "' scaler "
                            "highLimit is not above lowLimit: the span would "
                            "divide by zero or less");
            }
            if (p.controllerType == 7 && !cd.has("setpoint"))
                cfFatal("steadyNetwork: pipe '" + name + "' switch declares no "
                        "setpoint: the comparator has nothing to compare "
                        "against");
            if (p.controllerType == 8)
            {
                if (p.controllerFunction.empty())
                    cfFatal("steadyNetwork: pipe '" + name + "' algebraic "
                            "declares no function: the VARIABLEFUNCTION "
                            "operator is the model");
                if (!isControllerFunctionWord(p.controllerFunction))
                    cfFatal("steadyNetwork: pipe '" + name + "' algebraic "
                            "function '" + p.controllerFunction + "': the "
                            "operator list is add, sub, mul, div, pow, mod, "
                            "gt, lt, ge, le, eq, neq, sqrt, abs, exp, ln, "
                            "log10, cos, sin, tan, acos, asin, atan, sgn, "
                            "ceil, floor");
            }
            // Increment 5c: the six new kinds' keys and requirements (the
            // steady solver owns the grammar; the transient march the laws).
            const std::string sm = cd.getWordOr("selectionMode", "low");
            if (sm == "low") p.controllerSelectionMode = 0;
            else if (sm == "high") p.controllerSelectionMode = 1;
            else p.controllerSelectionMode = -1;
            p.controllerAmp1 = cd.getScalarOr("amp1", 0.0);
            p.controllerAmp2 = cd.getScalarOr("amp2", 0.0);
            p.controllerNormRange = cd.getScalarOr("normRange", 0.0);
            const std::string rc = cd.getWordOr("rangeCheck", "off");
            p.controllerRangeCheck = (rc == "on");
            p.controllerTableX = cd.has("tableX")
                ? cd.getScalarList("tableX") : std::vector<double>{};
            p.controllerTableY = cd.has("tableY")
                ? cd.getScalarList("tableY") : std::vector<double>{};
            p.controllerRhoSurface = cd.getScalarOr("rhoSurface", 0.0);
            const std::string ou = cd.getWordOr("outputUnit", "Sm3/s");
            if (ou == "Sm3/s") p.controllerOutputUnit = 0;
            else if (ou == "Sm3/h") p.controllerOutputUnit = 1;
            else if (ou == "Sm3/d") p.controllerOutputUnit = 2;
            else p.controllerOutputUnit = -1;
            p.controllerCoefficients = cd.has("coefficients")
                ? cd.getScalarList("coefficients") : std::vector<double>{};
            if (p.controllerType == 9)
            {
                if (p.controllerSelectionMode < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' override "
                            "selectionMode '" + sm + "': the arbitration is "
                            "low or high");
                if (p.controllerHighFrom.empty() || p.controllerLowFrom.empty())
                    cfFatal("steadyNetwork: pipe '" + name + "' override "
                            "declares both SUBCON terminals: highFrom and "
                            "lowFrom are required");
            }
            if (p.controllerType == 10)
            {
                if (p.controllerAmp1 < 0 || p.controllerAmp2 < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' has a negative "
                            "asc amplification: AMP1 / AMP2 are non-negative "
                            "proportional gains");
                if (!(p.controllerAmp1 > 0) && !(p.controllerAmp2 > 0))
                    cfFatal("steadyNetwork: pipe '" + name + "' declares an "
                            "asc with no amplification: the dual-slope "
                            "proportional multiplies nothing");
                if (p.controllerNormRange < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' asc normRange "
                            "is negative: the normalising range is a positive "
                            "measuring span (0 = the raw error)");
            }
            if (p.controllerType == 11)
            {
                if (rc != "off" && rc != "on")
                    cfFatal("steadyNetwork: pipe '" + name + "' manual "
                            "rangeCheck '" + rc + "': the output clamp switch "
                            "is off or on");
                if (!cd.has("manualOutput"))
                    cfFatal("steadyNetwork: pipe '" + name + "' manual declares "
                            "no manualOutput: the given signal is the whole "
                            "law");
            }
            if (p.controllerType == 12)
            {
                if (p.controllerTableX.size() < 2
                    || p.controllerTableY.size() < 2)
                    cfFatal("steadyNetwork: pipe '" + name + "' table needs at "
                            "least two (x,y) nodes per column: a straight line "
                            "is the smallest table");
                if (p.controllerTableX.size() != p.controllerTableY.size())
                    cfFatal("steadyNetwork: pipe '" + name + "' table columns "
                            "are not equal length: tableX and tableY pair node "
                            "by node");
                for (std::size_t i = 1; i < p.controllerTableX.size(); ++i)
                    if (!(p.controllerTableX[i] > p.controllerTableX[i - 1]))
                        cfFatal("steadyNetwork: pipe '" + name + "' tableX is "
                                "not strictly ascending: the interpolation "
                                "walks the x column in one direction");
            }
            if (p.controllerType == 13)
            {
                if (!(p.controllerRhoSurface > 0))
                    cfFatal("steadyNetwork: pipe '" + name + "' std declares no "
                            "positive rhoSurface: the standard-condition flow "
                            "is the rate converted by rho / rhoSurface");
                if (p.controllerOutputUnit < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' std outputUnit "
                            "'" + ou + "': the kernel scales Sm3/s, Sm3/h and "
                            "Sm3/d");
                if (cd.has("measure") && p.controllerMeasure != 1)
                    cfFatal("steadyNetwork: pipe '" + name + "' std declares "
                            "measure pressure: the standard-condition "
                            "controller's gauge is the flow");
                if (!(p.controllerKp > 0) && !(p.controllerKi > 0)
                    && !(p.controllerKd > 0))
                    cfFatal("steadyNetwork: pipe '" + name + "' declares a std "
                            "with no gain: the flow loop computes nothing");
            }
            if (p.controllerType == 14)
            {
                if (p.controllerCoefficients.empty())
                    cfFatal("steadyNetwork: pipe '" + name
                            + "' linearcombination declares no coefficients: "
                              "the weighted sum is the model");
                if (p.controllerCoefficients.size() > 3)
                    cfFatal("steadyNetwork: pipe '" + name
                            + "' linearcombination coefficients has "
                            + std::to_string(p.controllerCoefficients.size())
                            + " entries: the kernel wires three inputs (own "
                              "measure, highFrom, lowFrom)");
                if (p.controllerHighFrom.empty()
                    && p.controllerLowFrom.empty()
                    && p.controllerCoefficients.size() < 2)
                    cfFatal("steadyNetwork: pipe '" + name
                            + "' linearcombination weights a sub-controller "
                              "signal but names no input: declare highFrom / "
                              "lowFrom");
            }
            if (p.controllerType >= 4 && p.controllerMeasure < 0)
                cfFatal("steadyNetwork: pipe '" + name + "' measure '" + ms
                        + "': the gauge is pressure or flow");
        }
        // ---- Increment 6: the leak orifice. ----
        // The `leak{}` block is a hole to atmosphere; `on` is the switch. The
        // parser refuses a non-positive bore and a discharge coefficient
        // outside (0,1]: Cd is the ratio of the real to the ideal orifice flow,
        // so it cannot be zero (no flow through a declared hole) or above 1.
        if (pd.has("leak"))
        {
            const Dictionary& ld = pd.getDict("leak");
            for (const std::string& k : ld.keys())
                if (k != "on" && k != "diameter" && k != "Cd")
                    cfFatal("steadyNetwork: pipe '" + name + "' leak declares "
                            "unknown key '" + k + "': a leak is on, diameter "
                              "and Cd");
            p.leakOn = ld.getScalarOr("on", 0.0) != 0.0;
            p.leakDiameter = ld.getScalarOr("diameter", 0.0);
            p.leakDischargeCoeff = ld.getScalarOr("Cd", 0.6);
            if (p.leakOn && !(p.leakDiameter > 0))
                cfFatal("steadyNetwork: pipe '" + name + "' leak is on but "
                        "diameter is not positive: a hole has a bore");
            if (p.leakOn && !(p.leakDischargeCoeff > 0
                              && p.leakDischargeCoeff <= 1))
                cfFatal("steadyNetwork: pipe '" + name + "' leak Cd is outside "
                        "(0,1]: it is the real-to-ideal orifice ratio");
            if (!p.leakOn && (ld.has("diameter") || ld.has("Cd")))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a leak "
                        "parameter with on 0: the switch is off, so the bore "
                        "and Cd are read by nothing");
        }
        // ---- Increment 7: the tracer injection. ----
        // `tracerInjection{}` names each species the pipe injects at its "
        // upstream end; an unknown name is refused because the case's tracer
        // set is the only handle a slot has. A negative concentration is a
        // statement no physical tracer can make.
        if (pd.has("tracerInjection"))
        {
            if (net.tracerCount <= 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "tracerInjection but the case declares no tracers{}: "
                        "an injected species has no slot to live in");
            p.tracerConc.assign(static_cast<std::size_t>(net.tracerCount), 0.0);
            const Dictionary& tid = pd.getDict("tracerInjection");
            for (const std::string& tn : tid.keys())
            {
                int slot = -1;
                for (int i = 0; i < net.tracerCount; ++i)
                    if (net.tracerNames[static_cast<std::size_t>(i)] == tn)
                        { slot = i; break; }
                if (slot < 0)
                    cfFatal("steadyNetwork: pipe '" + name
                            + "' tracerInjection names '" + tn
                            + "' which is not in the case's tracers{} set");
                const double v = tid.getScalar(tn);
                if (v < 0)
                    cfFatal("steadyNetwork: pipe '" + name + "' tracer " + tn
                            + " injection is negative: a concentration is a "
                              "non-negative fraction");
                p.tracerConc[static_cast<std::size_t>(slot)] = v;
            }
        }
        // Compressor (5.156, P10): a steady pressure booster on the line.
        // `pressureRatio` is the switch; the curve reads the rate through
        // compressorRatioOf and the machine's thermodynamics (kappa, R_spec,
        // Z, efficiency) price its power and discharge-temperature readouts.
        // The pvt-table fill only, like the 5.89 valve: the boost is a
        // pressure-level statement and the readouts need the stream's own
        // rho(p) march and a declared inlet temperature.
        p.compressorRatio = pd.getScalarOr("pressureRatio", 0.0);
        p.compressorShutoffRatio = pd.getScalarOr("shutoffRatio", 0.0);
        p.compressorRatedRate = pd.getScalarOr("ratedRate", 0.0);
        p.compressorEfficiency = pd.getScalarOr("polytropicEfficiency", 1.0);
        p.compressorKappa = pd.getScalarOr("kappa", 0.0);
        p.compressorGasConstant = pd.getScalarOr("specificGasConstant", 0.0);
        p.compressorZ = pd.getScalarOr("compressibility", 1.0);
        if (p.compressorRatio < 0)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' has a negative pressureRatio: a pressure ratio is at "
                      "least 1 (absent means no machine)");
        if (p.compressorRatio == 0
            && (pd.has("shutoffRatio") || pd.has("ratedRate")
                || pd.has("polytropicEfficiency") || pd.has("kappa")
                || pd.has("specificGasConstant") || pd.has("compressibility")))
            cfFatal("steadyNetwork: pipe '" + name
                    + "' declares a compressor parameter without "
                      "pressureRatio: the ratio is what switches the machine "
                      "on, and the rest would be read by nothing");
        if (p.compressorRatio > 0)
        {
            if (!(p.compressorRatio > 1.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' has pressureRatio at or below unity: a machine "
                          "there is a restriction, not a compressor");
            if (p.compressorShutoffRatio > 0
                && p.compressorShutoffRatio < p.compressorRatio)
                cfFatal("steadyNetwork: pipe '" + name
                        + "' has a compressor curve that rises with rate "
                          "(shutoffRatio < pressureRatio)");
            if (!(p.compressorRatedRate > 0.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor curve needs a positive ratedRate: the "
                          "rated point is where pressureRatio is quoted");
            if (!(p.compressorEfficiency > 0.0 && p.compressorEfficiency <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor polytropicEfficiency must lie in "
                          "(0,1]: it divides gas power into shaft power and "
                          "sets the discharge-temperature exponent");
            if (!(p.compressorKappa > 1.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor kappa (cp/cv) must exceed 1: the "
                          "exponent (k-1)/k is what turns a ratio into a head");
            if (!(p.compressorGasConstant > 0.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor needs a positive specificGasConstant: "
                          "the head is priced on R_spec T1");
            if (!(p.compressorZ > 0.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor compressibility must be positive: it "
                          "is a declared constant of the suction state");
            if (!net.hasPvtFluid)
                cfFatal("steadyNetwork: pipe '" + name
                        + "' is a compressor on a network without a "
                          "tabulated fill: the boost is a pressure-level "
                          "statement priced on the rho(p) march, and the "
                          "readouts need the stream's declared temperature");
            if (p.valveK > 0 || p.pumpHead > 0 || p.liftDomePressure > 0
                || p.rodPlungerDiameter > 0 || p.coupledResistance > 0)
                cfFatal("steadyNetwork: pipe '" + name
                        + "' carries a compressor and another inline element: "
                          "this increment prices one machine per line");
            if (thermalDeclared)
                cfFatal("steadyNetwork: pipe '" + name
                        + "' declares thermal keys with a compressor: the "
                          "machine owns the temperature readout on this line, "
                          "the wall march would claim it too");
            if (!(net.pvtFluid.temperature > 0.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' compressor needs the pvt table's declared "
                          "temperature: the head and the discharge "
                          "temperature are priced on T1");
            if (!(p.length > 0.0) || !(p.diameter > 0.0))
                cfFatal("steadyNetwork: pipe '" + name
                        + "' is a compressor on a line with no bore to march: "
                          "the boost feeds the pipe law, not a bare node pair");
        }
        p.ductHeight = pd.getScalarOr("ductHeight", 0.0);
        if (p.ductHeight < 0)
            cfFatal("steadyNetwork: pipe '" + name
                    + "' has a negative ductHeight");
        p.flowIndex = pd.getScalarOr("flowIndex", 0.0);
        p.consistency = pd.getScalarOr("consistency", 0.0);
        p.yieldStress = pd.getScalarOr("yieldStress", 0.0);
        if (p.yieldStress < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative yield"
                    " stress (0 means no threshold)");
        // 5.76 (A5 increment 2): a yield stress is now PRICED in the
        // black-oil / PVT marches as the liquid's regularised apparent
        // viscosity (Papanastasiou, no dead branch in a correlation chain).
        // It is no longer refused; the transient row's static latch (5.49)
        // is a different mechanism and stays there.
        // A coupled edge MAY declare a yield stress: it describes the fluid in
        // its partner region, not a threshold this network's row holds. The
        // declaration is forwarded to the 3D block below, after every check,
        // and the wall-law fields are cleared so the 1D loss stays exactly the
        // partner's statement (no second charge, §5.43).
        if (p.flowIndex < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative"
                    " power-law flow index (0 means Newtonian)");
        if (p.flowIndex > 0 && !(p.consistency > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' declares a flow index"
                    " without a positive consistency: at n != 1 the fluid's mu"
                    " is not the same quantity as K (Pa.s^n)");
        if (p.flowIndex == 0 && p.consistency > 0)
            cfFatal("steadyNetwork: pipe '" + name + "' declares a consistency"
                    " without a flowIndex: without n the consistency is not"
                    " a quantity the wall law reads");
        // 5.76 (A5 increment 2): a rheology now reprices the LIQUID share of
        // the two-phase / PVT march's viscosity on the mixture wall rate;
        // the published holdup and flow-pattern correlations do not read a
        // viscosity and stay exactly as they were.
        // Same for `flowIndex`/`consistency`: allowed on a coupled edge, but
        // only as the partner region's constitutive law.
        if (p.valveK < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative valve"
                    " coefficient");
        if (p.pumpHead < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative pump"
                    " head");
        if (p.coupledResistance < 0)
            cfFatal("steadyNetwork: pipe '" + name + "' has a negative coupled"
                    " resistance");
        if (p.coupledResistance > 0 && (net.hasBlackOil || net.hasPvtFluid))
            cfFatal("steadyNetwork: pipe '" + name + "' is a coupled element,"
                    " which the single-phase constant-property law is the only"
                    " one that carries");
        if (p.coupledResistance > 0 && (p.valveK > 0 || p.pumpHead > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' is a coupled element:"
                    " its loss is the partner model's, so it cannot carry a"
                    " valve or a pump");
        // 5.191: a machine curve on a coupled edge would be a second owner of
        // the same row, and a compressor would be a third.
        if (p.pcpOn && p.coupledResistance > 0)
            cfFatal("steadyNetwork: pipe '" + name + "' is a coupled element"
                    " and declares a pcp: the row's machine rise belongs to the"
                    " partner region");
        if (p.pcpOn && net.hasBlackOil)
            cfFatal("steadyNetwork: pipe '" + name + "' declares a pcp on a"
                    " black-oil network: the black-oil march prices its lift"
                    " from the stock-tank curve family, so a displacement"
                    " machine's slip law is carried by a constant-property or"
                    " pvt-fill network only");
        if (p.pcpOn && p.compressorRatio > 0)
            cfFatal("steadyNetwork: pipe '" + name + "' declares both a pcp and"
                    " a compressor: one row, one machine");
        // 5.192: the same two constraints the pcp row carries -- the partner
        // region owns a coupled edge's rise, and the black-oil march prices
        // lift from the stock-tank curve family, so a momentum-handing
        // machine only has a constant-property or pvt-fill row to live in.
        if (p.jetOn && p.coupledResistance > 0)
            cfFatal("steadyNetwork: pipe '" + name + "' is a coupled element"
                    " and declares a jetPump: the row's machine rise belongs"
                    " to the partner region");
        if (p.jetOn && p.compressorRatio > 0)
            cfFatal("steadyNetwork: pipe '" + name + "' declares a jetPump"
                    " beside a compressor: one row carries one machine curve");
        if (p.jetOn && net.hasBlackOil)
            cfFatal("steadyNetwork: pipe '" + name + "' declares a jetPump on a"
                    " black-oil network: the momentum balance would have to be"
                    " priced on a mixture density the black-oil march does not"
                    " hand a machine row (constant-property or pvt fill only)");
        if (p.pumpHead > 0 && p.pumpShutoffHead < p.pumpHead)
            cfFatal("steadyNetwork: pipe '" + name + "' has a pump curve that"
                    " rises with rate (pumpShutoffHead < pumpHead)");
        if (p.pumpStages < 1)
            cfFatal("steadyNetwork: pipe '" + name + "' has pumpStages < 1: a "
                    "stage count is at least one");
        if (!(p.pumpSpeed > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' has a non-positive "
                    "pumpSpeed: the affinity laws need a positive speed ratio");
        if ((pd.has("pumpStages") || pd.has("pumpSpeed")) && !(p.pumpHead > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' declares pumpStages/"
                    "pumpSpeed without a pump (pumpHead): the affinity laws "
                    "belong to a pump curve, not a bare pipe");
        // 5.86 (D1 increment 2): Turpin gas interference. g is the free-gas
        // volume fraction at intake, so it lives in [0,1); it degrades a pump
        // curve (needs pumpHead) and the correlation needs a positive absolute
        // intake pressure (pumpIntakePressure) to price p_i.
        if (p.pumpGasFraction < 0 || p.pumpGasFraction >= 1)
            cfFatal("steadyNetwork: pipe '" + name + "' has pumpGasFraction "
                    "outside [0,1): it is a gas VOLUME fraction at the pump "
                    "intake, so it must be at least 0 and strictly below 1");
        if (p.pumpGasFraction > 0 && !(p.pumpHead > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' declares pumpGasFraction "
                    "without a pump (pumpHead): gas interference degrades a pump "
                    "curve, not a bare pipe");
        if (p.pumpGasFraction > 0 && !(p.pumpIntakePressure > 0))
            cfFatal("steadyNetwork: pipe '" + name + "' declares pumpGasFraction "
                    "without a positive pumpIntakePressure: the Turpin gas "
                    "correlation is priced on the absolute intake pressure p_i");
        // The declaration has passed every check. Move it out of the wall-law
        // fields: a coupled pipe's loss is `coupledResistance * q` alone, so
        // leaving a `flowIndex` or `yieldStress` here would let the yielded
        // dead branch of `equipmentFlow` and `pipeFrictionReport` read a law
        // the partner never claimed (5.46/5.47). Zeroing is what makes this
        // change structurally unable to move any existing 1D test.
        if (p.coupledResistance > 0)
        {
            p.partnerRheology = {p.flowIndex, p.consistency, p.yieldStress};
            p.flowIndex = 0;
            p.consistency = 0;
            p.yieldStress = 0;
        }
        // 5.158 (P18) / 5.159 (P22): the opt-in slug-start forecast and the
        // erosion / hydrate / corrosion risk report. Both are pure readouts
        // of the march's own per-segment profile; the parser owns the
        // grammar and the SHAPE of the declaration. Unknown keys inside the
        // sub-blocks are refused by whitelist, because Dictionary does not
        // reject what nobody reads.
        if (pd.has("trajectory"))
            cfFatal("steadyNetwork: pipe '" + name + "' declares trajectory "
                    "at the pipe level: the terrain trajectory belongs inside "
                    "slugPrediction{}");
        if (pd.has("slugPrediction"))
        {
            const Dictionary& sp = pd.getDict("slugPrediction");
            for (const std::string& k : sp.keys())
                if (k != "trajectory" && k != "fillThreshold")
                    cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                            "declares unknown key '" + k + "': the slug "
                            "forecast reads trajectory and fillThreshold");
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "slugPrediction on a network without a black-oil "
                        "march: the forecast pools the march's own holdup "
                        "profile and a single-phase pipe has none");
            p.slugDeclared = true;
            if (sp.has("fillThreshold"))
            {
                p.slugFillThreshold = sp.getScalar("fillThreshold");
                if (!(p.slugFillThreshold > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                            "fillThreshold must be positive: it is the pooled "
                            "liquid level as a fraction of the uphill run");
            }
            if (!sp.has("trajectory"))
                cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                        "without a trajectory{}: the dips are where the "
                        "forecast pools liquid");
            const Dictionary& td = sp.getDict("trajectory");
            const std::vector<std::string>& segs = td.keys();
            if (segs.size() < 2)
                cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                        "trajectory needs at least two named segments: one "
                        "inclination is the pipe's own slope, not a terrain");
            double sumL = 0.0, sumZ = 0.0;
            for (const std::string& sk : segs)
            {
                const Dictionary& sd = td.getDict(sk);
                for (const std::string& k2 : sd.keys())
                    if (k2 != "length" && k2 != "angleDeg")
                        cfFatal("steadyNetwork: pipe '" + name + "' trajectory "
                                "segment '" + sk + "' declares unknown key '"
                                + k2 + "': a segment is length and angleDeg");
                TerrainTrajectorySegment seg;
                seg.length = sd.getScalar("length");
                seg.angleDeg = sd.getScalar("angleDeg");
                if (!(seg.length > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' trajectory "
                            "segment '" + sk + "' needs a positive length");
                if (!(seg.angleDeg >= -90.0 && seg.angleDeg <= 90.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' trajectory "
                            "segment '" + sk + "' angleDeg outside [-90, 90]: "
                              "the inclination is an angle from horizontal");
                sumL += seg.length;
                sumZ += seg.length * std::sin(seg.angleDeg * M_PI / 180.0);
                p.slugTrajectory.push_back(seg);
            }
            if (std::fabs(sumL - p.length)
                > 1e-9 * std::max(std::fabs(p.length), 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                        "trajectory lengths sum to " + std::to_string(sumL)
                        + " m but the pipe is " + std::to_string(p.length)
                        + " m: the trajectory lays the pipe's own arc out");
            if (std::fabs(sumZ - p.elevation)
                > 1e-9 * std::max(std::fabs(p.elevation), 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' slugPrediction "
                        "trajectory rises to " + std::to_string(sumZ)
                        + " m but the pipe's elevation is "
                        + std::to_string(p.elevation)
                        + " m: the trajectory must end where the pipe does");
        }
        // 5.193 (G9): the well-trajectory survey. `md` is the switch: with it
        // the pipe stops stating ONE slope and states an inclination per
        // measured depth, which is what a directional well actually delivers
        // and what the gravity term has to be priced on. The shape is checked
        // here rather than trusted, because every one of these defects would
        // otherwise reach the march as a plausible-looking number:
        //   - md not starting at 0 or not ending at length: the survey covers
        //     a different hole than the pipe;
        //   - md not monotone: an interval would be walked backwards;
        //   - unequal list lengths: a station would borrow its neighbour's
        //     inclination;
        //   - |inclination| > 90: an angle from horizontal cannot leave the
        //     half-plane, and sin(theta) would fold back;
        //   - a declared elevation beside a survey that disagrees: two
        //     statements of one arc, exactly the ambiguity 5.158 refuses in
        //     the terrain trajectory;
        //   - a survey beside a slugPrediction trajectory: the same, on the
        //     second grammar;
        //   - a survey on a coupled edge (its drop is the partner's own
        //     statement, so the gravity here would be read by nothing);
        //   - `md` alone with no inclination list, and inclination with no md.
        if (pd.has("survey"))
        {
            const Dictionary& sv = pd.getDict("survey");
            for (const std::string& k : sv.keys())
                if (k != "md" && k != "inclination")
                    cfFatal("steadyNetwork: pipe '" + name + "' survey declares"
                            " unknown key '" + k + "': a survey is md and"
                            " inclination");
            p.surveyOn = true;
            p.surveyMd = sv.getScalarList("md");
            p.surveyInclDeg = sv.getScalarList("inclination");
            if (p.surveyMd.size() < 2 || p.surveyInclDeg.size() < 2)
                cfFatal("steadyNetwork: pipe '" + name + "' survey needs at"
                        " least two stations: one station states no arc");
            if (p.surveyMd.size() != p.surveyInclDeg.size())
                cfFatal("steadyNetwork: pipe '" + name + "' survey has "
                        + std::to_string(p.surveyMd.size()) + " measured depths"
                        " but " + std::to_string(p.surveyInclDeg.size())
                        + " inclinations: one angle per station");
            if (std::fabs(p.surveyMd.front()) > 1e-12)
                cfFatal("steadyNetwork: pipe '" + name + "' survey starts at md"
                        " " + std::to_string(p.surveyMd.front())
                        + " m: a survey of this pipe starts at 0");
            if (std::fabs(p.surveyMd.back() - p.length)
                > 1e-9 * std::max(std::fabs(p.length), 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' survey ends at md "
                        + std::to_string(p.surveyMd.back()) + " m but the pipe"
                        " is " + std::to_string(p.length)
                        + " m: the survey lays the pipe's own arc out");
            for (std::size_t i = 0; i + 1 < p.surveyMd.size(); ++i)
                if (!(p.surveyMd[i + 1] > p.surveyMd[i]))
                    cfFatal("steadyNetwork: pipe '" + name + "' survey md is"
                            " not monotone at station " + std::to_string(i + 1)
                            + " (" + std::to_string(p.surveyMd[i]) + " -> "
                            + std::to_string(p.surveyMd[i + 1])
                            + " m): measured depth only grows");
            for (double a : p.surveyInclDeg)
                if (!(a >= -90.0 && a <= 90.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' survey"
                            " inclination " + std::to_string(a)
                            + " deg is outside [-90, 90]: it is an angle from"
                            " horizontal");
            if (p.coupledResistance > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' is a coupled edge"
                        " with a survey: its drop is the partner's own"
                        " statement, so the surveyed gravity would be read by"
                        " nothing");
            if (pd.has("slugPrediction"))
                cfFatal("steadyNetwork: pipe '" + name + "' declares both a"
                        " survey{} and a slugPrediction trajectory: two"
                        " statements of one arc, and the trajectory grammar"
                        " already carries the inclination");
            const double dz = surveyElevationOf(p);
            if (pd.has("elevation"))
            {
                if (std::fabs(dz - p.elevation)
                    > 1e-9 * std::max(std::fabs(p.elevation), 1.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' survey rises"
                            " to " + std::to_string(dz)
                            + " m but the declared elevation is "
                            + std::to_string(p.elevation)
                            + " m: the survey is the arc, so the elevation is"
                            " what it integrates to");
            }
            else
            {
                // No declared elevation: the survey's integral IS the pipe's
                // elevation, so every downstream reader (single-phase
                // equipmentFlow, the buoyancy of the fills, the report) sees
                // the arc the survey describes.
                p.elevation = dz;
            }
        }
        if (pd.has("riskReport"))
        {
            const Dictionary& rr = pd.getDict("riskReport");
            static const char* kRiskKeys[] = {
                "erosionC", "hydrateTref", "hydratePRef", "hydrateDH",
                "hydrateLowK", "hydrateMediumK", "co2Fraction",
                "h2sFraction", "co2LowPa", "co2HighPa"};
            for (const std::string& k : rr.keys())
            {
                bool known = false;
                for (const char* w : kRiskKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("steadyNetwork: pipe '" + name + "' riskReport "
                            "declares unknown key '" + k + "': the risk report "
                            "reads erosionC, the hydrate line, the sour-gas "
                            "fractions and their bands");
            }
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "riskReport on a network without a black-oil march: "
                        "the risks are priced on the march's own per-segment "
                        "profile and a single-phase pipe has none");
            p.riskDeclared = true;
            if (rr.has("erosionC"))
            {
                p.erosionC = rr.getScalar("erosionC");
                if (!(p.erosionC > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' riskReport "
                            "erosionC must be positive: the API RP 14E C "
                            "factor divides the velocity limit");
            }
            const bool hT = rr.has("hydrateTref");
            const bool hP = rr.has("hydratePRef");
            const bool hD = rr.has("hydrateDH");
            if (hT || hP || hD)
            {
                if (!(hT && hP && hD))
                    cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                            "partial hydrate line: hydrateTref, hydratePRef "
                            "and hydrateDH are one dissociation curve and "
                            "must be declared together"
                            + std::string(hT ? "" : " (missing hydrateTref)")
                            + std::string(hP ? "" : " (missing hydratePRef)")
                            + std::string(hD ? "" : " (missing hydrateDH)"));
                p.hydrateDeclared = true;
                p.hydrateTref = rr.getScalar("hydrateTref");
                p.hydratePRef = rr.getScalar("hydratePRef");
                p.hydrateDH = rr.getScalar("hydrateDH");
                if (!(p.hydrateTref > 0.0 && p.hydratePRef > 0.0
                      && p.hydrateDH > 0.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' hydrate line "
                            "needs positive Tref (K), pRef (Pa) and dH "
                            "(J/mol): the dissociation curve is anchored at "
                            "them");
            }
            if (rr.has("hydrateLowK"))
                p.hydrateLowK = rr.getScalar("hydrateLowK");
            if (rr.has("hydrateMediumK"))
                p.hydrateMediumK = rr.getScalar("hydrateMediumK");
            if (!(p.hydrateLowK > 0.0 && p.hydrateMediumK > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' riskReport "
                        "hydrate bands must be positive kelvin subcoolings");
            if (!(p.hydrateLowK < p.hydrateMediumK))
                cfFatal("steadyNetwork: pipe '" + name + "' hydrate band "
                        "hydrateLowK >= hydrateMediumK: the bands must rise "
                        "with the subcooling");
            if (rr.has("co2Fraction"))
                p.co2Fraction = rr.getScalar("co2Fraction");
            if (rr.has("h2sFraction"))
                p.h2sFraction = rr.getScalar("h2sFraction");
            if (!(p.co2Fraction >= 0.0 && p.co2Fraction <= 1.0)
                || !(p.h2sFraction >= 0.0 && p.h2sFraction <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' riskReport "
                        "sour-gas fraction outside [0,1]: co2Fraction and "
                        "h2sFraction are mole fractions");
            if (rr.has("co2LowPa")) p.co2LowPa = rr.getScalar("co2LowPa");
            if (rr.has("co2HighPa")) p.co2HighPa = rr.getScalar("co2HighPa");
            if (!(p.co2LowPa > 0.0 && p.co2HighPa > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' riskReport CO2 "
                        "bands must be positive pressures (Pa)");
            if (!(p.co2LowPa < p.co2HighPa))
                cfFatal("steadyNetwork: pipe '" + name + "' CO2 band "
                        "co2LowPa >= co2HighPa: the bands must rise with the "
                        "partial pressure");
        }
        // 5.330: the SCALE_DEPOSIT profile block. Same march precondition as
        // riskReport{} (the profile is priced on the march's own pressures),
        // and a circular bore: the deposit layer geometry is the annulus
        // between D and D - 2 delta, which an annulus or duct does not have.
        if (pd.has("scaleReport"))
        {
            const Dictionary& sr = pd.getDict("scaleReport");
            static const char* kScaleKeys[] = {
                "calciumActivity", "carbonateActivity", "solubilityProduct",
                "pressureCoefficient", "referencePressure", "deltaMax",
                "depositDensity"};
            for (const std::string& k : sr.keys())
            {
                bool known = false;
                for (const char* w : kScaleKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                            "declares unknown key '" + k + "': the profile "
                            "reads the declared activities, Ksp, its optional "
                            "pressure shift, deltaMax and depositDensity");
            }
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "scaleReport on a network without a black-oil march: "
                        "the profile is priced on the march's own per-segment "
                        "pressure and a single-phase pipe has none");
            if (pipeIsAnnulus(p) || pipeIsRect(p))
                cfFatal("steadyNetwork: pipe '" + name + "' declares "
                        "scaleReport on a non-circular bore: the deposit "
                        "layer prices pi delta (D - delta) between the bore "
                        "and the plated-down bore");
            p.scaleReportDeclared = true;
            if (!sr.has("calciumActivity") || !sr.has("carbonateActivity"))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport needs "
                        "both calciumActivity and carbonateActivity (mol/L): "
                        "their product is the ionic activity product");
            p.scaleCalciumActivity = sr.getScalar("calciumActivity");
            p.scaleCarbonateActivity = sr.getScalar("carbonateActivity");
            if (!(p.scaleCalciumActivity >= 0.0
                  && p.scaleCarbonateActivity >= 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                        "activities must be non-negative: they are activities");
            if (!sr.has("solubilityProduct"))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport needs "
                        "a solubilityProduct (Ksp): it divides the "
                        "ionic activity product");
            p.scaleSolubilityProduct = sr.getScalar("solubilityProduct");
            if (!(p.scaleSolubilityProduct > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                        "solubilityProduct must be positive");
            if (!sr.has("deltaMax"))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport needs "
                        "a deltaMax (m): it saturates the layer");
            p.scaleDeltaMax = sr.getScalar("deltaMax");
            if (!(p.scaleDeltaMax > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                        "deltaMax must be positive");
            if (!(p.scaleDeltaMax < 0.5 * p.diameter))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                        "deltaMax >= bore radius: the saturated layer would "
                        "plate the bore shut");
            if (!sr.has("depositDensity"))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport needs "
                        "a depositDensity (kg/m3): it turns the layer volume "
                        "into mass");
            p.scaleDepositDensity = sr.getScalar("depositDensity");
            if (!(p.scaleDepositDensity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                        "depositDensity must be positive");
            if (sr.has("pressureCoefficient"))
            {
                p.scalePressureCoefficient = sr.getScalar("pressureCoefficient");
                if (p.scalePressureCoefficient != 0.0)
                {
                    if (!sr.has("referencePressure"))
                        cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                                "with a nonzero pressureCoefficient needs a "
                                "referencePressure: the Ksp shift is anchored "
                                "at it");
                    p.scaleReferencePressure = sr.getScalar("referencePressure");
                    if (!(p.scaleReferencePressure > 0.0))
                        cfFatal("steadyNetwork: pipe '" + name + "' scaleReport "
                                "referencePressure must be positive");
                }
            }
        }
        // Steady flow assurance: the WAX deposition profile block. Same
        // march precondition as scaleReport{} (the drive is read on the
        // march's own per-segment state), and a circular bore: the layer
        // geometry is the plated annulus pi delta (D - delta). The ramp is
        // the published linear precipitation between the wax appearance
        // temperature and the full-deposition floor, so floorK < WAT is a
        // hard precondition: the span divides the drive.
        if (pd.has("wax"))
        {
            const Dictionary& wx = pd.getDict("wax");
            static const char* kWaxKeys[] = {
                "appearanceTemperature", "floorTemperature", "deltaMax",
                "density", "feedback"};
            for (const std::string& k : wx.keys())
            {
                bool known = false;
                for (const char* w : kWaxKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("steadyNetwork: pipe '" + name + "' wax declares "
                            "unknown key '" + k + "': the profile reads the "
                            "appearance and floor temperatures, deltaMax, "
                            "density and the optional feedback switch");
            }
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares wax on a "
                        "network without a black-oil march: the deposition "
                        "drive is read on the march's own per-segment "
                        "temperature and a single-phase pipe has none");
            if (pipeIsAnnulus(p) || pipeIsRect(p))
                cfFatal("steadyNetwork: pipe '" + name + "' declares wax on a "
                        "non-circular bore: the layer prices pi delta "
                        "(D - delta) between the bore and the plated-down bore");
            p.waxDeclared = true;
            if (!wx.has("appearanceTemperature") || !wx.has("floorTemperature"))
                cfFatal("steadyNetwork: pipe '" + name + "' wax needs both "
                        "appearanceTemperature and floorTemperature (K): the "
                        "linear ramp between them is the deposition drive");
            p.waxAppearanceK = wx.getScalar("appearanceTemperature");
            p.waxFloorK = wx.getScalar("floorTemperature");
            if (!(p.waxAppearanceK > 0.0) || !(p.waxFloorK > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' wax temperatures "
                        "are kelvin: both must be positive");
            if (!(p.waxFloorK < p.waxAppearanceK))
                cfFatal("steadyNetwork: pipe '" + name + "' wax floor "
                        "temperature at or above the appearance temperature: "
                        "the oil cannot be fully depleted before it starts to "
                        "precipitate, and the ramp divides by their difference");
            if (!wx.has("deltaMax"))
                cfFatal("steadyNetwork: pipe '" + name + "' wax needs a "
                        "deltaMax (m): it saturates the layer");
            p.waxDeltaMax = wx.getScalar("deltaMax");
            if (!(p.waxDeltaMax > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' wax deltaMax must "
                        "be positive");
            if (!(p.waxDeltaMax < 0.5 * p.diameter))
                cfFatal("steadyNetwork: pipe '" + name + "' wax deltaMax >= "
                        "bore radius: the saturated layer would plate the "
                        "bore shut");
            if (!wx.has("density"))
                cfFatal("steadyNetwork: pipe '" + name + "' wax needs a "
                        "density (kg/m3): it turns the layer volume into mass");
            p.waxDensity = wx.getScalar("density");
            if (!(p.waxDensity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' wax density must "
                        "be positive");
            if (wx.has("feedback"))
            {
                const std::string fb = wx.getWord("feedback");
                if (fb == "true") p.waxFeedback = true;
                else if (fb == "false") p.waxFeedback = false;
                else
                    cfFatal("steadyNetwork: pipe '" + name + "' wax feedback "
                            "wants true or false, got '" + fb + "'");
            }
        }
        // Steady flow assurance: the SAND equilibrium bed block. Same march
        // and bore preconditions as wax{}: the bed is read on the march's own
        // per-segment velocity, and the circular-segment inversion needs a
        // circle. The critical velocity is a suspension threshold: positive,
        // and the bed it prices always charges the hydraulics (the free
        // channel is the bore the next pass marches).
        if (pd.has("sand"))
        {
            const Dictionary& sd = pd.getDict("sand");
            static const char* kSandKeys[] = {
                "criticalVelocity", "density", "fraction"};
            for (const std::string& k : sd.keys())
            {
                bool known = false;
                for (const char* w : kSandKeys)
                    if (k == w) { known = true; break; }
                if (!known)
                    cfFatal("steadyNetwork: pipe '" + name + "' sand declares "
                            "unknown key '" + k + "': the bed reads the "
                            "critical velocity, the grain density and the "
                            "optional produced-sand fraction");
            }
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares sand on a "
                        "network without a black-oil march: the suspension "
                        "criterion is read on the march's own per-segment "
                        "velocity and a single-phase pipe has none");
            if (pipeIsAnnulus(p) || pipeIsRect(p))
                cfFatal("steadyNetwork: pipe '" + name + "' declares sand on a "
                        "non-circular bore: the equilibrium bed inverts the "
                        "circular-segment area");
            p.sandDeclared = true;
            if (!sd.has("criticalVelocity"))
                cfFatal("steadyNetwork: pipe '" + name + "' sand needs a "
                        "criticalVelocity (m/s): it is the suspension "
                        "threshold the bed height is solved against");
            p.sandCriticalVelocity = sd.getScalar("criticalVelocity");
            if (!(p.sandCriticalVelocity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' sand "
                        "criticalVelocity must be positive: a threshold of "
                        "zero suspends everything and states no bed");
            if (!sd.has("density"))
                cfFatal("steadyNetwork: pipe '" + name + "' sand needs a "
                        "density (kg/m3): it turns the bed volume into mass");
            p.sandDensity = sd.getScalar("density");
            if (!(p.sandDensity > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' sand density must "
                        "be positive");
            if (sd.has("fraction"))
            {
                p.sandFraction = sd.getScalar("fraction");
                if (!(p.sandFraction >= 0.0 && p.sandFraction <= 1.0))
                    cfFatal("steadyNetwork: pipe '" + name + "' sand fraction "
                            "is outside [0,1]: it is the produced-sand share "
                            "of the stream mass rate");
            }
        }
        if (p.waxDeclared && p.sandDeclared)
            cfFatal("steadyNetwork: pipe '" + name + "' declares both wax and "
                    "sand: one bore carries one reduction statement, and "
                    "stacking a symmetric layer with an asymmetric bed is not "
                    "this increment's scope");
        // 5.231 (H3): the separator row. The `separator{}` block is the switch,
        // read last so every machine and wall key above is already in `p` and
        // the scope refusals see the whole declaration. Every rejection the
        // increment names is refused here, loudly, before the first march: a
        // row with no feed rate has nothing to flash (and separatorSolve would
        // refuse it mid-Newton, turning a case typo into an iteration
        // failure), an efficiency outside [0,1] is not a recovery, and a
        // negative dP would deliver the outlets above the stage.
        if (pd.has("separator"))
        {
            const Dictionary& sd = pd.getDict("separator");
            p.separatorOn = true;
            p.sepGasNodeName = sd.getWord("gasNode");
            p.sepFeedRate = sd.getScalarOr("feedRate", 0.0);
            p.sepEfficiency = sd.getScalarOr("efficiency", 1.0);
            p.sepDP = sd.getScalarOr("dP", 0.0);
            p.sepTemperature = sd.getScalarOr("temperature", 0.0);
            if (sd.has("feedRate") && !(p.sepFeedRate > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' separator feedRate"
                        " is declared but not positive: a row that states its"
                        " feed has to mean it (omit the key to let the network"
                        " deliver whatever arrives)");
            if (!(p.sepEfficiency >= 0.0 && p.sepEfficiency <= 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' separator"
                        " efficiency is outside [0,1]: it is the fraction of"
                        " the condensables the liquid outlet actually carries");
            if (!(p.sepDP >= 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' separator dP is"
                        " negative: dP is the drop across the internals, the"
                        " outlets cannot sit above the stage");
            if (p.sepTemperature < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' separator"
                        " temperature is kelvin");
            if (!net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' is a separator row"
                        " on a non-black-oil network: the flash allocation is"
                        " the black-oil layer (Standing/VB rs, FVF, DAK z) and"
                        " nothing else can price it");
            if (p.pumpHead > 0 || p.pcpOn || p.jetOn
                || p.rodPlungerDiameter > 0 || p.liftDomePressure > 0
                || p.compressorRatio > 0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares a"
                        " separator beside another machine: one row carries"
                        " one element");
            if (p.valveK != 0.0 || p.annulusInner > 0 || p.ductHeight > 0
                || p.coupledResistance > 0 || p.slugDeclared || p.riskDeclared)
                cfFatal("steadyNetwork: pipe '" + name + "' declares a"
                        " separator with a wall law, bore shape, coupled edge"
                        " or flow-assurance override: the row is the flash,"
                        " not a pipe");
        }
        // 5.234 (H3): the QMOM pipe block. `beta` is the kernel and the
        // switch: with no kernel there is no source to march, so its absence
        // (or a non-positive one) is refused rather than priced as a frozen
        // population. M0 < 0 is not a count; dThreshold <= 0 would switch
        // Brinkman on at every state including d32 = 0; and a phi the march
        // can neither read nor price is refused too. The march that carries
        // the population is the tabulated-PVT one -- the constant-property
        // law is algebraic and the black-oil chain prices no explicit mu(p)
        // to multiply -- so any other fill or any co-declared machine, bore
        // shape, rheology or thermal physics is refused loudly.
        if (pd.has("qmom"))
        {
            const Dictionary& qd = pd.getDict("qmom");
            p.qmomOn = true;
            p.qmomBeta = qd.getScalarOr("beta", 0.0);
            p.qmomM0 = qd.getScalarOr("m0", 0.0);
            p.qmomM1 = qd.getScalarOr("m1", 0.0);
            p.qmomM2 = qd.getScalarOr("m2", 0.0);
            p.qmomM3 = qd.getScalarOr("m3", 0.0);
            p.qmomDThreshold = qd.getScalarOr("dThreshold", 0.0);
            p.qmomPhi = qd.getScalarOr("phi", 0.0);
            p.qmomPhiFromM0 = qd.getScalarOr("phiFromM0", 0.0);
            if (!(p.qmomBeta > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom needs a"
                        " positive beta: it is the Smoluchowski kernel, and"
                        " with no kernel there is no source to march");
            if (p.qmomM0 < 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' qmom m0 is"
                        " negative: M0 is a number density");
            if (!(p.qmomM1 > 0.0) || !(p.qmomM2 > 0.0) || !(p.qmomM3 > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom needs"
                        " positive m1, m2 and m3: M2 is the d32 divisor and"
                        " M1 the conserved volume the source gains ride on");
            if (!(p.qmomDThreshold > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom dThreshold"
                        " must be positive: at or below zero every state"
                        " including d32 = 0 would switch on Brinkman");
            if (!qd.has("phi") && !qd.has("phiFromM0"))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom declares no"
                        " volume fraction: phi (in [0,1)) or phiFromM0 (the"
                        " coefficient pricing phi from M0) must be declared"
                        " for the d32 feedback to price anything");
            if (qd.has("phi") && !(p.qmomPhi >= 0.0 && p.qmomPhi < 1.0))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom phi is"
                        " outside [0,1): it is a volume fraction");
            if (qd.has("phiFromM0") && !(p.qmomPhiFromM0 > 0.0))
                cfFatal("steadyNetwork: pipe '" + name + "' qmom phiFromM0 is"
                        " declared but not positive: it prices phi from the"
                        " number density M0");
            if (!net.hasPvtFluid || net.hasBlackOil)
                cfFatal("steadyNetwork: pipe '" + name + "' declares qmom on"
                        " a network without the tabulated march: the moment"
                        " population rides the segment-by-segment PVT march"
                        " (5.234)");
            if (p.flowIndex > 0.0 || p.consistency > 0.0
                || p.yieldStress > 0.0)
                cfFatal("steadyNetwork: pipe '" + name + "' declares qmom"
                        " with a wall rheology: the increment multiplies the"
                        " Newtonian table viscosity, not a power-law or"
                        " yielded one");
            if (p.separatorOn || p.pumpHead > 0 || p.pcpOn || p.jetOn
                || p.rodPlungerDiameter > 0 || p.liftDomePressure > 0
                || p.compressorRatio > 0 || p.coupledResistance > 0
                || p.annulusInner > 0 || p.ductHeight > 0
                || p.thermalOn() || p.surveyOn
                || p.slugDeclared || p.riskDeclared)
                cfFatal("steadyNetwork: pipe '" + name + "' declares qmom"
                        " beside a machine, bore shape, coupled edge, thermal"
                        " physics or survey: the population marches on the"
                        " plain Newtonian PVT row this increment owns");
        }
        // 5.246 (P0): a valve states its duty as a RATE, so the edge it
        // rides must be a plain circular bore - the bores that price their
        // own cross-section (annulus / duct / QMOM) and the edges the
        // assembly reads as rows (separator / machines) have no rate duty to
        // hold. Declaring both an fcv rate and a shut block is refused
        // rather than silently ranked.
        const bool isFcv = !std::isnan(p.fcvFlow);
        if (isFcv || p.blockValve || p.checkValve)
        {
            if (isFcv && p.blockValve)
                cfFatal("steadyNetwork: pipe '" + name + "' declares both "
                        "fcv and blockValve: a valve either holds a rate or "
                        "is shut, and the two duties cannot both be true");
            if (pd.has("annulusInner") || pd.has("ductHeight")
                || pd.has("qmom") || pd.has("separator") || pd.has("pcp")
                || pd.has("jetPump"))
                cfFatal("steadyNetwork: pipe '" + name + "' declares a "
                        "valve (fcv / blockValve / checkValve) on an "
                        "annulus, duct, QMOM, separator, plunger-lift or "
                        "jet-pump edge: a control valve prices its duty as a "
                        "rate and only a plain circular bore carries one");
        }
        net.addPipe(p);
    }

    // Steady flow assurance: the pigging block. One pig rides one named pipe
    // at a declared chainage; the declaration is validated here and mirrored
    // onto that pipe, so the row laws price its series drop without the
    // network in scope. A pig is a bore-rider: the pipe must exist, have a
    // length and a circular bore, and be a plain pipe rather than a point
    // element (a separator or machine row has no bore for the pig to ride).
    // The two modes each need their own statement: a moving pig is a seal
    // friction, a stuck pig is a bypass gap -- at least one of the two must
    // be declared, and a stuck pig with no gap seals the bore.
    if (caseDict.has("pigging"))
    {
        const Dictionary& pg = caseDict.getDict("pigging");
        static const char* kPigKeys[] = {
            "pipe", "chainage", "frictionForce", "gapArea", "cd", "stuck"};
        for (const std::string& k : pg.keys())
        {
            bool known = false;
            for (const char* w : kPigKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("steadyNetwork: pigging declares unknown key '" + k
                        + "': the block reads the pipe, chainage, seal "
                          "friction, gap area, discharge coefficient and the "
                          "stuck switch");
        }
        if (net.hasPvtFluid && !net.hasBlackOil)
            cfFatal("steadyNetwork: pigging on a tabulated-PVT network: this "
                    "increment prices the pig's series drop on the black-oil "
                    "and constant-property rows, where the march carries the "
                    "density the gap is booked at");
        net.pigging.on = true;
        if (!pg.has("pipe"))
            cfFatal("steadyNetwork: pigging needs a pipe: the pig rides one "
                    "named bore, it does not float in the network");
        net.pigging.pipeName = pg.getWord("pipe");
        label pigIdx = -1;
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
            if (net.pipes[k].name == net.pigging.pipeName)
                { pigIdx = static_cast<label>(k); break; }
        if (pigIdx < 0)
            cfFatal("steadyNetwork: pigging pipe '" + net.pigging.pipeName
                    + "' is not in the network");
        NetworkPipe& pig = net.pipes[static_cast<std::size_t>(pigIdx)];
        if (pig.separatorOn || pig.pumpHead > 0 || pig.pcpOn || pig.jetOn
            || pig.rodPlungerDiameter > 0 || pig.liftDomePressure > 0)
            cfFatal("steadyNetwork: pigging on '" + pig.name + "': a pig "
                    "rides a pipe bore, not a machine or separator row");
        if (pipeIsAnnulus(pig) || pipeIsRect(pig))
            cfFatal("steadyNetwork: pigging on '" + pig.name + "' with a "
                    "non-circular bore: the pig seals against a circle, and "
                    "its gap is an annulus around one");
        if (!(pig.length > 0.0))
            cfFatal("steadyNetwork: pigging on '" + pig.name + "' with no "
                    "length: a point element has no chainage to sit at");
        net.pigging.chainage = pg.getScalarOr("chainage", 0.0);
        if (!(net.pigging.chainage >= 0.0)
            || !(net.pigging.chainage < pig.length))
            cfFatal("steadyNetwork: pigging chainage "
                    + std::to_string(net.pigging.chainage) + " m is outside "
                    "[0, " + std::to_string(pig.length) + ") on pipe '"
                    + pig.name + "': the pig sits inside the bore");
        net.pigging.frictionForce = pg.getScalarOr("frictionForce", 0.0);
        if (!(net.pigging.frictionForce >= 0.0))
            cfFatal("steadyNetwork: pigging frictionForce is negative: seal "
                    "friction resists the motion, it cannot drive the pig");
        net.pigging.gapArea = pg.getScalarOr("gapArea", 0.0);
        if (!(net.pigging.gapArea >= 0.0))
            cfFatal("steadyNetwork: pigging gapArea is negative: it is an "
                    "area");
        if (net.pigging.gapArea >= pipeArea(pig))
            cfFatal("steadyNetwork: pigging gapArea "
                    + std::to_string(net.pigging.gapArea) + " m2 is not below "
                    "the bore area of pipe '" + pig.name + "': the bypass "
                    "annulus is smaller than the bore it goes around, or the "
                    "pig is not there");
        net.pigging.cd = pg.getScalarOr("cd", 0.61);
        if (!(net.pigging.cd > 0.0))
            cfFatal("steadyNetwork: pigging cd must be positive: it is the "
                    "discharge coefficient of the gap, and the orifice law "
                    "divides by it");
        if (pg.has("stuck"))
        {
            const std::string st = pg.getWord("stuck");
            if (st == "true") net.pigging.stuck = true;
            else if (st == "false") net.pigging.stuck = false;
            else
                cfFatal("steadyNetwork: pigging stuck wants true or false, "
                        "got '" + st + "'");
        }
        if (!(net.pigging.frictionForce > 0.0)
            && !(net.pigging.gapArea > 0.0))
            cfFatal("steadyNetwork: pigging declares neither a seal friction "
                    "nor a bypass gap: a pig that resists nothing and leaks "
                    "everything is not in the line");
        if (net.pigging.stuck && !(net.pigging.gapArea > 0.0))
            cfFatal("steadyNetwork: pigging is stuck with no gap area: the "
                    "sealed piston in a bore it cannot pass shuts the pipe; "
                    "declare the annulus the flow bypasses it through");
        pig.pigOn = true;
        pig.pigChainage = net.pigging.chainage;
        pig.pigFrictionForce = net.pigging.frictionForce;
        pig.pigGapArea = net.pigging.gapArea;
        pig.pigCd = net.pigging.cd;
        pig.pigStuck = net.pigging.stuck;
    }

    // 5.646 (G2): the analytic device leg is certified only on constant-
    // property rows. Black-oil / two-phase / PVT marched rows, and rows with
    // an external CfDevice slope, keep the 5.463 loud-refusal boundary
    // (their march / plug-in slope is not closed-form here).
    for (const NetworkPipe& pchk : net.pipes)
    {
        if (!pchk.analyticDeriv) continue;
        if (net.hasBlackOil || net.hasPvtFluid)
            cfFatal("steadyNetwork: pipe '" + pchk.name + "' declares"
                    " analyticDeriv on a black-oil/two-phase/pvt marched row:"
                    " that slope is not certified (5.463 refusal boundary)");
        if (pchk.deviceOn)
            cfFatal("steadyNetwork: pipe '" + pchk.name + "' declares"
                    " analyticDeriv with an external device: the CfDevice slope"
                    " is outside the closed-form leg (5.463 refusal boundary)");
    }

    if (caseDict.has("sources"))
    {
        const Dictionary& src = caseDict.getDict("sources");
        for (const std::string& name : src.keys())
        {
            const Dictionary& sd = src.getDict(name);
            net.setNodeRate(sd.getWord("node"), sd.getScalar("rate"));
        }
    }

    // 5.645 (G1): PGL pressure-dependent nodal injection. Each entry names a
    // node and a sweep of casing surface pressures; the PlungerGasLift point
    // element is evaluated at each pressure, yielding the window rate table
    // q(p). Both grids must be strictly ascending and every segment slope
    // s = dq/dp > 0 (the batch/plateau arm has s = 0 and is refused loud, as
    // the G1 closure path requires for an artificial table).
    if (caseDict.has("pglSources"))
    {
        const Dictionary& psrc = caseDict.getDict("pglSources");
        for (const std::string& name : psrc.keys())
        {
            const Dictionary& d = psrc.getDict(name);
            OneDNetwork::PressureSource ps;
            if (!d.has("node") || !d.has("pressureSweep"))
                cfFatal("steadyNetwork: pglSources '" + name + "' needs node"
                        " and pressureSweep");
            ps.node = net.nodeIndex(d.getWord("node"));
            ps.p = d.getScalarList("pressureSweep");
            if (ps.p.size() < 2)
                cfFatal("steadyNetwork: pglSources '" + name + "' pressureSweep"
                        " needs at least 2 pressures");
            PlungerGasLift pgl;
            pgl.gasVolumePerCycle = d.getScalarOr("gasVolumePerCycle", 0.0);
            pgl.referencePressure = d.getScalarOr("referencePressure", 101325.0);
            pgl.gasDensityAtReference = d.getScalarOr("gasDensityAtReference", 0.0);
            pgl.cyclePeriod = d.getScalarOr("cyclePeriod", 0.0);
            pgl.openWindow = d.getScalarOr("openWindow", 0.0);
            pgl.releaseDepth = d.getScalarOr("releaseDepth", 0.0);
            pgl.casingSurfacePressure = d.getScalarOr("casingSurfacePressure", 0.0);
            pgl.tubingSurfacePressure = d.getScalarOr("tubingSurfacePressure", 0.0);
            pgl.liquidDensity = d.getScalarOr("liquidDensity", 0.0);
            pgl.valve.domePressure = d.getScalarOr("liftDomePressure", 0.0);
            pgl.valve.areaRatio = d.getScalarOr("liftAreaRatio", 0.0);
            pgl.valve.springPressure = d.getScalarOr("liftSpringPressure", 0.0);
            const double portD = d.getScalarOr("liftPortDiameter", 0.0);
            pgl.valve.portArea = 0.25 * M_PI * portD * portD;
            pgl.valve.dischargeCoeff = d.getScalarOr("liftDischargeCoeff", 0.0);
            pgl.valve.kappa = d.getScalarOr("liftKappa", 0.0);
            ps.q.clear();
            for (double pc : ps.p)
            {
                pgl.casingSurfacePressure = pc;
                const PlungerGasLiftSchedule sc = plungerGasLiftSolve(pgl);
                ps.q.push_back(sc.windowRateReference);
            }
            for (std::size_t i = 1; i < ps.p.size(); ++i)
            {
                if (!(ps.p[i] > ps.p[i - 1]))
                    cfFatal("steadyNetwork: pglSources '" + name + "'"
                            " pressureSweep must be strictly ascending");
                if (!(ps.q[i] > ps.q[i - 1]))
                    cfFatal("steadyNetwork: pglSources '" + name + "' rate is"
                            " not strictly increasing along pressure: a flat"
                            " batch/plateau or artificial table with s <= 0 is"
                            " refused (no positive source conductance)");
            }
            net.pressureSources.push_back(ps);
        }
    }


    // 5.460 (K2): the stream-property block, and the refusal of a stream datum nobody
    // reads. It is placed last on purpose: by now `nodes`, `pipes`, `thermalCoupling` and
    // `pigging` are all known, so the block can say what it actually means - that this
    // fixed point exists on its own, and that a case asking it to nest inside another outer
    // loop is asking for something this package does not implement rather than getting a
    // silently wrong answer.
    if (caseDict.has("streamTracking"))
    {
        const Dictionary& sp = caseDict.getDict("streamTracking");
        net.streamTracking.on = true;
        net.streamTracking.maxPasses =
            static_cast<int>(sp.getScalarOr("maxPasses",
                                           net.streamTracking.maxPasses));
        net.streamTracking.tolerance =
            sp.getScalarOr("tolerance", net.streamTracking.tolerance);
        net.streamTracking.underRelaxation =
            sp.getScalarOr("underRelaxation", net.streamTracking.underRelaxation);
        if (net.streamTracking.maxPasses < 1)
            cfFatal("steadyNetwork: streamTracking maxPasses must be at least 1");
        if (!(net.streamTracking.tolerance > 0.0))
            cfFatal("steadyNetwork: streamTracking tolerance is a relative move of a"
                    " repriced row; it must be positive");
        if (!(net.streamTracking.underRelaxation > 0.0)
            || net.streamTracking.underRelaxation > 1.0)
            cfFatal("steadyNetwork: streamTracking underRelaxation outside (0, 1]");
        for (std::size_t i2 = 0; i2 < net.nodeNames.size(); ++i2)
        {
            const bool stated = (i2 < net.nodeGorFixed.size()
                                 && !std::isnan(net.nodeGorFixed[i2]))
                             || (i2 < net.nodeWaterCutFixed.size()
                                 && !std::isnan(net.nodeWaterCutFixed[i2]));
            if (!stated) continue;
            // a datum on a node no row leaves from would be booked by nothing
            bool used = false;
            for (const NetworkPipe& p2 : net.pipes)
                if (p2.from == static_cast<label>(i2) || p2.to == static_cast<label>(i2))
                    used = true;
            if (!used)
                cfFatal("steadyNetwork: node '" + net.nodeNames[i2] + "' declares a stream"
                        " datum (gor / waterCut) that no pipe touches: it would be read by"
                        " nothing");
        }
        if (!net.hasBlackOil)
            cfFatal("steadyNetwork: streamTracking needs a blackoil{} fluid: a"
                    " single-phase or tabulated row has no gas-oil ratio or water cut to"
                    " transport, so the block would be read by nothing");
        for (const NetworkPipe& p : net.pipes)
            if (p.waxDeclared || p.sandDeclared || net.pigging.on)
                cfFatal("steadyNetwork: streamTracking composes with the flow-assurance"
                        " fixed point only by running one inside the other, and that"
                        " nesting is not in this package");
        if (net.thermalCoupling.on)
            cfFatal("steadyNetwork: streamTracking composes with thermalCoupling only by"
                    " running one inside the other; the transport reads a converged flow"
                    " field, and a temperature sweep that moves the field moves the"
                    " composition it was derived from. That nesting is not in this package");
    }

    // 5.477 (HX2P): resolve the two-pass exchanger's pipes and enforce the
    // supported steady subset: the passive pvt-table march with the stream
    // inlet temperatures supplied by the thermalCoupling node field.
    if (hxTwoPassDeclared)
    {
        HxTwoPassSpec hx = hxTwoPassParsed;
        for (std::size_t k = 0; k < net.pipes.size(); ++k)
        {
            if (net.pipes[k].name == hx.hotPipeName)
                hx.hotPipe = static_cast<int>(k);
            if (net.pipes[k].name == hx.coldPipeName)
                hx.coldPipe = static_cast<int>(k);
        }
        if (hx.hotPipe < 0)
            cfFatal("steadyNetwork: hxTwoPass hotPipe '" + hx.hotPipeName
                    + "' is not declared in pipes{}");
        if (hx.coldPipe < 0)
            cfFatal("steadyNetwork: hxTwoPass coldPipe '" + hx.coldPipeName
                    + "' is not declared in pipes{}");
        if (!net.hasPvtFluid || net.hasBlackOil)
            cfFatal("steadyNetwork: hxTwoPass supports the pvt-table thermal"
                    " march only (the black-oil and constant-property rows have"
                    " no passive march this element is booked on)");
        if (net.pvtFluid.liveFlash)
            cfFatal("steadyNetwork: hxTwoPass with a live-flash fluid: the"
                    " march reprices density from the reached temperature, so a"
                    " point duty added after the hydraulic solve is not the"
                    " law the hydraulics used");
        for (const NetworkPipe& pip : {net.pipes[static_cast<std::size_t>(hx.hotPipe)],
                                       net.pipes[static_cast<std::size_t>(hx.coldPipe)]})
        {
            if (!(pip.heatCapacity > 0.0))
                cfFatal("steadyNetwork: hxTwoPass pipe '" + pip.name
                        + "' needs a positive heatCapacity: the duty is booked"
                          " through m c_p dT = Q");
            if (pip.pvtTemperatureFeedback)
                cfFatal("steadyNetwork: hxTwoPass pipe '" + pip.name
                        + "' declares temperatureFeedback: the exchanger duty"
                          " moves the reached temperature, which would reprice"
                          " the hydraulics the passive post-march did not"
                          " solve; that coupled feedback is a recorded"
                          " boundary");
            if (pip.jouleThomsonFromEos)
                cfFatal("steadyNetwork: hxTwoPass pipe '" + pip.name
                        + "' asks for a jouleThomson from the EOS: the"
                          " exchanger post-march prices the declared constant"
                          " coefficient only");
            if (pip.compressorRatio > 0.0)
                cfFatal("steadyNetwork: hxTwoPass pipe '" + pip.name
                        + "' carries a compressor: the exchanger post-march"
                          " replays the bare pipe march, whose entry pressure"
                          " a machine would change");
            if (pipeIsRect(pip) || pipeIsAnnulus(pip))
                cfFatal("steadyNetwork: hxTwoPass pipe '" + pip.name
                        + "' is not a circular bore: the pvt march is a"
                          " circular-bore correlation chain");
        }
        if (!net.thermalCoupling.on)
            cfFatal("steadyNetwork: hxTwoPass needs thermalCoupling{} on the"
                    " steady network: the two stream inlet temperatures come"
                    " from the node field (declared node temperatures), so"
                    " without it both marches enter at the fluid datum and the"
                    " block would price nothing");
        if (net.thermalCoupling.mode != "picard")
            cfFatal("steadyNetwork: hxTwoPass supports thermalCoupling mode"
                    " picard only: the point duty is folded into the march"
                    " ahead of the node mixing, while implicit/monolithic"
                    " assemble their own matrix over the march and do not"
                    " price the exchanger");
        net.hxTwoPass = hx;
    }

    // 5.525 (PVTZONE): static multi-fluid PVT zones across separate PVT files.
    //
    // A single-pvt network prices every row with ONE rho(p)/mu(p) table (or,
    // with compositionTracking, one regenerated from a mixed composition over
    // the SAME component set). This block lets a network carry MULTIPLE PVT
    // tables: each zone names a file that contains its own
    // `fluid { pvt { ... } }` block (tabulated or compositional) and a list of
    // pipes priced with that table. The pipe's own rho/mu (hence friction,
    // Reynolds number, pressure drop and the node rate it delivers) comes from
    // its zone fluid; every pipe without a zone keeps the case's own declared
    // fluid. The zones are STATIC geometry/fluid partitions: no composition is
    // mixed across a zone boundary (a node joining two zones simply conserves
    // the volumetric rate each row delivers at the shared node pressure).
    //
    // Refused, loudly: a non-pvt network fluid (constant or black-oil), nesting
    // with compositionTracking / streamTracking / thermalCoupling / hxTwoPass /
    // any thermal or flow-assurance pipe (one shared streamline temperature is
    // not defined across zones with different tables), an empty block / empty
    // pipe list / unknown key, an unreadable or fluid-less zone file, a zone
    // file that is black-oil or a constant fluid, an unknown pipe name, and a
    // pipe claimed by two zones. Every unread datum and every ambiguous
    // partition is a refusal, not a silent pick.
    //
    // 5.557 (PVTZONELF): a zone file may also declare `liveFlash true` (a
    // compositional fluid whose per-station TP flash + LBC + optional WK sigma
    // is the march's property law); that zone's rows then flash every station
    // from the zone file's own composition/T instead of reading a table, and
    // the report announces `fluidZoneLiveFlash <zone> path tpFlash` plus the
    // pipe's `flashStation` readout, exactly as an unzoned live-flash pipe does.
    if (caseDict.has("fluidZones"))
    {
        if (net.hasBlackOil || !net.hasPvtFluid)
            cfFatal("steadyNetwork: fluidZones needs a fluid pvt network fluid"
                    " (fluid pvt ...): a constant or black-oil fluid cannot host"
                    " per-pipe PVT zones");
        // 5.699 (PVTZONECOMP): fluidZones and compositionTracking compose when
        // every zoned file is compositional in the same component set and
        // pricing spec as the base fluid; node mixing then uses each stream's
        // own zone base composition and each row is repriced with its zone
        // engine. A non-compositional zone cannot carry a mole-fraction vector.
        const bool zonedTrack = caseDict.has("compositionTracking");
        if (zonedTrack && (!net.pvtFluid.composition
                           || !net.compositionZoneEngine.valid))
            cfFatal("steadyNetwork: fluidZones composes with compositionTracking"
                    " only with a compositional base fluid (fluid pvt compositional)");
        if (net.streamTracking.on)
            cfFatal("steadyNetwork: fluidZones composes with streamTracking only"
                    " by running one inside the other, and that nesting is not in"
                    " this package");
        if (net.thermalCoupling.on)
            cfFatal("steadyNetwork: fluidZones composes with thermalCoupling only"
                    " by running one inside the other, and that nesting is not in"
                    " this package");
        if (net.hxTwoPass.declared)
            cfFatal("steadyNetwork: fluidZones composes with hxTwoPass only by"
                    " running one inside the other, and that nesting is not in"
                    " this package");
        for (const NetworkPipe& p : net.pipes)
            if (p.thermalOn() || p.waxDeclared || p.sandDeclared
                || net.pigging.on)
                cfFatal("steadyNetwork: fluidZones needs an isothermal single-"
                        "phase pvt network: pipe '" + p.name + "' carries"
                        " thermal or flow-assurance physics, and one shared"
                        " temperature/stream history across zones with different"
                        " PVT tables is not in this package");
        const Dictionary& fz = caseDict.getDict("fluidZones");
        if (fz.size() == 0)
            cfFatal("steadyNetwork: fluidZones declares no zone");
        net.pipeFluidZone.assign(net.pipes.size(), std::string());
        for (const std::string& zname : fz.keys())
        {
            const Dictionary& z = fz.getDict(zname);
            for (const std::string& key : z.keys())
                if (key != "file" && key != "pipes")
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' declares unknown key '" + key
                            + "' (file, pipes)");
            if (!z.has("file"))
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' needs file (a dictionary carrying fluid pvt)");
            if (!z.has("pipes"))
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' needs pipes (a list of pipe names)");
            const std::string path = z.getWord("file");
            if (path.empty())
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' file must be a non-empty path");
            const std::vector<std::string> names = z.getWordList("pipes");
            if (names.empty())
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' lists no pipe");
            Dictionary zfile;
            OneDNetwork znet;
            try
            {
                zfile = Dictionary::parseFile(path);
                if (!zfile.has("fluid"))
                    cfFatal("zone file has no fluid block");
                applyFluidBlock(znet, zfile.getDict("fluid"));
            }
            catch (const std::exception& e)
            {
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' file '" + path + "': " + e.what());
            }
            if (!znet.hasPvtFluid || znet.hasBlackOil)
                cfFatal("steadyNetwork: fluidZones zone '" + zname
                        + "' file '" + path + "' must declare fluid pvt"
                        " (tabulated or compositional), not black-oil or a"
                        " constant rho/mu");
            if (zonedTrack)
            {
                if (!znet.pvtFluid.composition || !znet.compositionZoneEngine.valid)
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' file '" + path + "' is not compositional:"
                            " compositionTracking needs a mole-fraction base in"
                            " every zone");
                const auto& bc = net.pvtFluid.composition->mix.components();
                const auto& zc = znet.pvtFluid.composition->mix.components();
                if (bc.size() != zc.size())
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' has " + std::to_string(zc.size())
                            + " components but the base fluid has "
                            + std::to_string(bc.size())
                            + "; compositionTracking needs one component set");
                for (std::size_t ci = 0; ci < bc.size(); ++ci)
                    if (bc[ci].name != zc[ci].name)
                        cfFatal("steadyNetwork: fluidZones zone '" + zname
                                + "' component order differs from the base"
                                " fluid at slot " + std::to_string(ci));
                if (!(znet.compositionZoneEngine.temperature
                      == net.compositionZoneEngine.temperature))
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' temperature differs from the base fluid;"
                            " compositionTracking mixes streams at one"
                            " temperature");
                if (znet.compositionZoneEngine.liveFlash
                    != net.compositionZoneEngine.liveFlash)
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' liveFlash route differs from the base fluid;"
                            " compositionTracking needs one pricing route");
                if (znet.compositionZoneEngine.phase != net.compositionZoneEngine.phase)
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' phase rule differs from the base fluid");
            }
            // 5.557 (PVTZONELF): a liveFlash zone file is kept as its own
            // live-flash state; every pipe it zones flashes at each station.
            auto zoneFluid = std::make_shared<PvtFluid>(znet.pvtFluid);
            for (const std::string& pname : names)
            {
                std::size_t k = net.pipes.size();
                for (std::size_t i = 0; i < net.pipes.size(); ++i)
                    if (net.pipes[i].name == pname) { k = i; break; }
                if (k == net.pipes.size())
                    cfFatal("steadyNetwork: fluidZones zone '" + zname
                            + "' names unknown pipe '" + pname + "'");
                if (!net.pipeFluidZone[k].empty())
                    cfFatal("steadyNetwork: fluidZones pipe '" + pname
                            + "' is assigned to zones '" + net.pipeFluidZone[k]
                            + "' and '" + zname + "'");
                net.pipeFluidZone[k] = zname;
                net.pipes[k].pvtZone = zoneFluid;
            }
            net.fluidZoneNames.push_back(zname);
            net.fluidZoneFluids.push_back(znet.pvtFluid);
            net.fluidZoneEngines.push_back(znet.compositionZoneEngine);
        }
        net.fluidZonesOn = true;
    }

    // 5.507 (NETCOMP): the multicomponent composition block, and the refusal of a
    // node feed datum nobody reads. Placed at the end for the same reason as
    // streamTracking above: `nodes`, `pipes`, `thermalCoupling`, `pigging` and
    // `hxTwoPass` are all known, so the block can refuse the nestings it does not
    // implement instead of silently pricing only one of the two fixed points.
    if (caseDict.has("compositionTracking"))
    {
        const Dictionary& ct = caseDict.getDict("compositionTracking");
        for (const std::string& k : ct.keys())
        {
            if (k != "maxPasses" && k != "tolerance" && k != "underRelaxation")
                cfFatal("steadyNetwork: compositionTracking key '" + k
                        + "' is not one of maxPasses / tolerance / underRelaxation");
        }
        net.compositionTracking.on = true;
        net.compositionTracking.maxPasses = static_cast<int>(
            ct.getScalarOr("maxPasses", net.compositionTracking.maxPasses));
        net.compositionTracking.tolerance =
            ct.getScalarOr("tolerance", net.compositionTracking.tolerance);
        net.compositionTracking.underRelaxation =
            ct.getScalarOr("underRelaxation", net.compositionTracking.underRelaxation);
        if (net.compositionTracking.maxPasses < 1)
            cfFatal("steadyNetwork: compositionTracking maxPasses must be at least 1");
        if (!(net.compositionTracking.tolerance > 0.0))
            cfFatal("steadyNetwork: compositionTracking tolerance is a mole-fraction"
                    " move; it must be positive");
        if (!(net.compositionTracking.underRelaxation > 0.0)
            || net.compositionTracking.underRelaxation > 1.0)
            cfFatal("steadyNetwork: compositionTracking underRelaxation outside (0, 1]");
        if (net.hasBlackOil || !net.hasPvtFluid || !net.pvtFluid.composition
            || !net.compositionZoneEngine.valid)
            cfFatal("steadyNetwork: compositionTracking needs a compositional fluid"
                    " (fluid pvt compositional): a constant, tabulated or black-oil row"
                    " has no mole-fraction vector to transport");
        // 5.556 (NETLIVEFLASH): a live-flash compositional fluid is supported:
        // the block keeps the per-station tpFlash path and every zoned row
        // carries a live-flash PvtFluid at its mixed composition.
        if (net.streamTracking.on)
            cfFatal("steadyNetwork: compositionTracking composes with streamTracking only"
                    " by running two composition fixed points over the same rows; that"
                    " nesting is not in this package");
        if (net.thermalCoupling.on)
            cfFatal("steadyNetwork: compositionTracking composes with thermalCoupling only"
                    " by running one inside the other: the transport reads a converged"
                    " flow field, and a temperature sweep that moves the field moves the"
                    " composition it was derived from. That nesting is not in this"
                    " package");
        for (const NetworkPipe& p : net.pipes)
            if (p.waxDeclared || p.sandDeclared || net.pigging.on)
                cfFatal("steadyNetwork: compositionTracking composes with the"
                        " flow-assurance fixed point only by running one inside the other,"
                        " and that nesting is not in this package");
        if (net.hxTwoPass.declared)
            cfFatal("steadyNetwork: compositionTracking composes with hxTwoPass only by"
                    " running one inside the other, and that nesting is not in this"
                    " package");
        for (std::size_t i = 0; i < net.nodeCompositionFixed.size(); ++i)
        {
            if (net.nodeCompositionFixed[i].empty()) continue;
            bool used = false;
            for (const NetworkPipe& p2 : net.pipes)
                if (p2.from == static_cast<label>(i) || p2.to == static_cast<label>(i))
                    used = true;
            if (!used)
                cfFatal("steadyNetwork: node '" + net.nodeNames[i] + "' declares a"
                        " composition that no pipe touches: it would be read by"
                        " nothing");
        }
    }
    for (std::size_t i = 0; i < net.nodeCompositionFixed.size(); ++i)
    {
        if (!net.nodeCompositionFixed[i].empty() && !net.compositionTracking.on)
            cfFatal("steadyNetwork: node '" + net.nodeNames[i] + "' declares a"
                    " composition but the case has no compositionTracking block: the"
                    " datum would be read by nothing");
    }

    // 5.729 (MODCOMPAT): the leak orifice is priced on the constant-property
    // fluid only -- the lumped sink Q = Cd A sqrt(2 rho (p_to - p_atm)) is
    // subtracted from the to-node balance with the single declared `rho`, and
    // the black-oil / PVT marchers carry their own per-segment density. Before
    // this gate a `leak{}` block on a marched network parsed clean and was then
    // ignored by the solve (a declared hole that drained nothing); the model
    // compatibility matrix marks that cell Refused, so the loader refuses it
    // loud instead of dropping it silently.
    if (net.hasPvtFluid || net.hasBlackOil)
    {
        for (const NetworkPipe& p : net.pipes)
            if (p.leakOn)
                cfFatal("steadyNetwork: pipe '" + p.name + "' declares a leak"
                        " orifice on a "
                        + std::string(net.hasBlackOil ? "black-oil"
                                                      : "tabulated-PVT")
                        + " network: the lumped orifice Q = Cd A sqrt(2 rho dp)"
                          " is priced on the constant-property fluid only, so the"
                          " declared hole would be ignored");
    }

    return net;
}

SteadyControls loadSteadyControls(const Dictionary& caseDict)
{
    SteadyControls ctl;
    if (caseDict.has("solve"))
    {
        const Dictionary& sd = caseDict.getDict("solve");
        ctl.maxIter = static_cast<int>(sd.getScalarOr("maxIter", ctl.maxIter));
        ctl.tol = sd.getScalarOr("tol", ctl.tol);
        ctl.relax = sd.getScalarOr("relax", ctl.relax);
        if (sd.has("sparseNewton"))
        {
            ctl.sparseNewton = sd.getBool("sparseNewton");
            ctl.sparseNewtonDeclared = true;
        }
    }
    return ctl;
}

SteadyTracerField steadyTracerTransport(const OneDNetwork& net,
                                        const SteadyNetworkResult& res)
{
    SteadyTracerField out;
    const int nT = net.tracerCount;
    if (nT <= 0) { out.converged = true; return out; }   // every existing case
    const std::size_t nN = net.nodeNames.size();
    const std::size_t nP = net.pipes.size();
    if (res.pipeFlows.size() != nP)
        cfFatal("steadyTracerTransport: the flow result has no rate for every pipe");

    // A fixed-pressure node is an outflow boundary: the fluid leaves and its
    // concentration is undefined (NaN). Everything else carries a live mix.
    std::vector<char> isBoundary(nN, 0);
    for (std::size_t i = 0; i < nN; ++i)
        if (!(std::isnan(net.nodePressureFixed[i]))) isBoundary[i] = 1;

    // Pipe stream concentration, per slot, updated against the current node field.
    // A pipe with a tracerInjection carries that label at its from-end regardless of
    // the solved direction (the injection is applied there); otherwise it draws the
    // upstream-in-flow node's concentration.
    std::vector<std::vector<double>> pipeC(nP, std::vector<double>(nT, 0.0));
    std::vector<std::vector<double>> nodeC(nN, std::vector<double>(nT, 0.0));

    const auto upstreamOf = [&](std::size_t k) -> label {
        // q>0 -> fluid runs from->to (upstream = from); q<0 -> to->from.
        const double q = res.pipeFlows[k].flowRate;
        return q >= 0.0 ? net.pipes[k].from : net.pipes[k].to;
    };

    // Seed every live node with its arriving streams; iterate the upwind map until
    // the node field stops moving (a loop needs more than one pass to settle).
    int sweeps = 0;
    const int maxSweeps = 200;
    double move = 0;
    bool converged = true;
    for (; sweeps < maxSweeps; ++sweeps)
    {
        // 1. refresh each pipe's carried concentration from the node field.
        for (std::size_t k = 0; k < nP; ++k)
        {
            const std::vector<double>& inj = net.pipes[k].tracerConc;
            if (!inj.empty())
                for (int t = 0; t < nT; ++t)
                    pipeC[k][static_cast<std::size_t>(t)] =
                        t < static_cast<int>(inj.size()) ? inj[static_cast<std::size_t>(t)] : 0.0;
            else
            {
                const label up = upstreamOf(k);
                for (int t = 0; t < nT; ++t)
                    pipeC[k][static_cast<std::size_t>(t)] =
                        (up >= 0 && !isBoundary[static_cast<std::size_t>(up)])
                            ? nodeC[static_cast<std::size_t>(up)][static_cast<std::size_t>(t)]
                            : 0.0;
            }
        }
        // 2. remix every free node by inflow rate (transient.cpp's rule, steady).
        double worstMove = 0;
        for (std::size_t i = 0; i < nN; ++i)
        {
            if (isBoundary[i]) continue;
            std::vector<double> num(nT, 0.0);
            double den = 0;
            for (std::size_t k = 0; k < nP; ++k)
            {
                const double q = res.pipeFlows[k].flowRate;
                const label sink = q >= 0.0 ? net.pipes[k].to : net.pipes[k].from;
                if (static_cast<std::size_t>(sink) != i) continue;
                for (int t = 0; t < nT; ++t) num[static_cast<std::size_t>(t)] += std::abs(q) * pipeC[k][static_cast<std::size_t>(t)];
                den += std::abs(q);
            }
            // A source node with no arriving pipe (fresh fluid origin) stays 0.
            if (den <= 0) continue;
            for (int t = 0; t < nT; ++t)
            {
                const double v = num[static_cast<std::size_t>(t)] / den;
                worstMove = std::max(worstMove, std::abs(v - nodeC[i][static_cast<std::size_t>(t)]));
                nodeC[i][static_cast<std::size_t>(t)] = v;
            }
        }
        move = worstMove;
        if (move <= 1e-14) { converged = true; ++sweeps; break; }
        converged = false;
    }

    out.sweeps = sweeps;
    out.move = move;
    out.converged = converged;
    // Final pass so the reported pipe field is consistent with the final nodes.
    for (std::size_t k = 0; k < nP; ++k)
    {
        const std::vector<double>& inj = net.pipes[k].tracerConc;
        std::vector<double> c(nT, 0.0);
        if (!inj.empty())
            for (int t = 0; t < nT; ++t)
                c[static_cast<std::size_t>(t)] = t < static_cast<int>(inj.size()) ? inj[static_cast<std::size_t>(t)] : 0.0;
        else
        {
            const label up = upstreamOf(k);
            for (int t = 0; t < nT; ++t)
                c[static_cast<std::size_t>(t)] = (up >= 0 && !isBoundary[static_cast<std::size_t>(up)])
                    ? nodeC[static_cast<std::size_t>(up)][static_cast<std::size_t>(t)] : 0.0;
        }
        pipeC[k] = c;
    }
    out.nodeTracer.assign(nN, std::vector<double>(nT, std::numeric_limits<double>::quiet_NaN()));
    for (std::size_t i = 0; i < nN; ++i)
        if (!isBoundary[i]) out.nodeTracer[i] = nodeC[i];
    out.pipeTracer = pipeC;
    return out;
}


// 5.460 (K2): the stream-property fixed point. See SteadyStreamTracking in Network.h for
// the law; the short version is that a junction conserves the SURFACE VOLUME RATES of the
// three phases, so this books (qo, qw, qg) into the node each row empties into, derives
// gor = qg/qo and waterCut = qw/(qw+qo) from the SUMS, and hands every row the pair its
// own upstream node leaves with. The pair then reprices the row's black-oil fluid, which
// moves dp through the same per-segment channel 5.459 opened, which moves the flows, which
// moves the composition at the next junction. Pass 1 is the plain solve, so a case that
// declares nothing runs the identical Newton and gets an all-negative override vector back.
SteadyStreamPropertyReport
solveSteadyNetworkStreamProperties(const OneDNetwork& net, const SteadyControls& ctl)
{
    using std::isnan;
    SteadyStreamPropertyReport rep;
    const SteadyStreamTracking& st = net.streamTracking;

    // 1. solve, then decide whether anything is being fed back at all.
    rep.hydraulic = solveSteadyNetwork(net, ctl);
    const std::size_t nN = net.nodeNames.size();
    const std::size_t nP = net.pipes.size();
    rep.perPipeGor.assign(nP, net.blackOil.gorStd);
    rep.perPipeWaterCut.assign(nP, net.blackOil.waterCut);
    rep.perPipeLiquidRate.assign(nP, 0.0);
    rep.nodeGor.assign(nN, std::numeric_limits<double>::quiet_NaN());
    rep.nodeWaterCut.assign(nN, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t k = 0; k < nP; ++k)
        rep.perPipeLiquidRate[k] = std::abs(rep.hydraulic.pipeFlows[k].flowRate);
    rep.iterations = 1;
    rep.tolerance = st.tolerance;

    if (!st.on)
    {
        rep.converged = true;   // nothing to iterate: the declared pair IS the answer
        return rep;             // and it is the solve every existing case ran
    }
    if (!net.hasBlackOil)
        cfFatal("steadyNetwork: streamTracking needs a blackoil{} fluid: a single-phase "
                "or tabulated row has no gas-oil ratio or water cut to transport, so the "
                "block would be read by nothing");
    if (st.maxPasses < 1)
        cfFatal("steadyNetwork: streamTracking maxPasses must be at least 1");
    if (!(st.tolerance > 0.0))
        cfFatal("steadyNetwork: streamTracking tolerance is a relative move of a repriced "
                "row; it must be positive");
    if (!(st.underRelaxation > 0.0) || st.underRelaxation > 1.0)
        cfFatal("steadyNetwork: streamTracking underRelaxation outside (0, 1]");
    if (rep.hydraulic.pipeFlows.size() != nP)
        cfFatal("steadyNetwork: streamTracking has no rate for every pipe");

    // The node datum, if the case stated one. A declared value is Dirichlet (a tested
    // wellstream, a separator outlet) and wins over the arrival book, exactly as a fixed
    // node temperature does in 5.400; a node that declares nothing falls back to the
    // fluid's declared pair, which is what the case means today.
    const auto nodeDatum = [&](std::size_t i, double& gor, double& wc) -> bool {
        const bool hasG = i < net.nodeGorFixed.size() && !isnan(net.nodeGorFixed[i]);
        const bool hasW = i < net.nodeWaterCutFixed.size()
                          && !isnan(net.nodeWaterCutFixed[i]);
        if (!hasG && !hasW) return false;
        gor = hasG ? net.nodeGorFixed[i] : net.blackOil.gorStd;
        wc = hasW ? net.nodeWaterCutFixed[i] : net.blackOil.waterCut;
        return true;
    };

    OneDNetwork work = net;

    // The pair a row is CURRENTLY priced with: its override, or the network's declaration.
    // This reads `work`, not `net`, on purpose - the transport has to see the composition
    // the previous pass wrote, or the fixed point never feeds back and the loop just
    // re-derives the same node field 40 times while reporting a move that never shrinks.
    auto rowPair = [&](std::size_t k) {
        const NetworkPipe& pipe = work.pipes[k];
        return std::pair<double, double>(
            pipe.boGorOverride >= 0.0 ? pipe.boGorOverride : net.blackOil.gorStd,
            pipe.boWaterCutOverride >= 0.0 ? pipe.boWaterCutOverride
                                           : net.blackOil.waterCut);
    };

    rep.converged = false;
    for (int pass = 1; pass < st.maxPasses; ++pass)
    {
        // 2. book each row's phase surface rates into the node it empties into. The
        // direction is read off the SOLVED sign, so a row that reverses mid-iteration
        // carries its stream the other way on the very next pass.
        std::vector<double> qoN(nN, 0.0), qwN(nN, 0.0), qgN(nN, 0.0);
        std::vector<char> fedN(nN, 0);
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& pipe = work.pipes[k];
            const double q = rep.hydraulic.pipeFlows[k].flowRate;
            const std::size_t sink = static_cast<std::size_t>(
                q >= 0.0 ? pipe.to : pipe.from);
            const std::pair<double, double> pr = rowPair(k);
            const double liquid = std::abs(q);
            const double qo = liquid * (1.0 - pr.second);
            const double qw = liquid * pr.second;
            const double qg = qo * pr.first;
            qoN[sink] += qo; qwN[sink] += qw; qgN[sink] += qg;
            if (liquid > 0.0) fedN[sink] = 1;
        }
        // An injected stream (sources{}) enters at the node's own datum, or at the declared
        // pair: there is no upstream that could have mixed it. It is booked as a LIQUID
        // volume rate, because that is what the node balance is measured in: the row flow Q
        // the same balance conserves is a stock-tank liquid rate, so the injected number
        // joins it directly and its oil / water legs then split by the node's water cut.
        // (This is not an assumption: on the verification case R3 - R1 - R2 =
        // 2.999999999999310e-4 against a declared injection of 3.0e-4, i.e. the source adds
        // to the liquid balance at full value. Reading it as an oil-only rate instead would
        // make every junction in the case fail to close by exactly the water cut.)
        for (std::size_t i = 0; i < nN; ++i)
        {
            const double q = work.nodeExternalRate[i];
            if (!(std::abs(q) > 0.0)) continue;
            double gor = net.blackOil.gorStd, wc = net.blackOil.waterCut;
            double d1, d2;
            if (nodeDatum(i, d1, d2)) { gor = d1; wc = d2; }
            const double liquid = std::abs(q);
            qoN[i] += liquid * (1.0 - wc);
            qwN[i] += liquid * wc;
            qgN[i] += liquid * (1.0 - wc) * gor;
            fedN[i] = 1;
        }

        // 3. derive the node field from the sums, then let each row draw its upstream
        // node's pair. A node that receives oil keeps a ratio; one that receives none has
        // no gas-oil ratio to state, and saying so is the refusal below.
        std::vector<double> gorN(nN, net.blackOil.gorStd), wcN(nN, net.blackOil.waterCut);
        std::vector<char> fixedN(nN, 0);
        for (std::size_t i = 0; i < nN; ++i)
        {
            double d1, d2;
            if (nodeDatum(i, d1, d2)) { gorN[i] = d1; wcN[i] = d2; fixedN[i] = 1; continue; }
            if (!fedN[i]) continue;   // a node nothing reaches: the declared pair stands
            if (!(qoN[i] > 0.0))
                cfFatal("steadyNetwork: streamTracking reaches node '"
                        + net.nodeNames[i] + "' with no oil, so a gas-oil ratio cannot be"
                        " formed there; give the node a gor datum or reopen an oil path");
            gorN[i] = qgN[i] / qoN[i];
            const double liq = qoN[i] + qwN[i];
            wcN[i] = liq > 0.0 ? qwN[i] / liq : 0.0;
            rep.nodeGor[i] = gorN[i];
            rep.nodeWaterCut[i] = wcN[i];
        }
        for (std::size_t i = 0; i < nN; ++i)
            if (fixedN[i]) { rep.nodeGor[i] = gorN[i]; rep.nodeWaterCut[i] = wcN[i]; }

        double maxMove = 0.0;
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& pipe = work.pipes[k];
            const double q = rep.hydraulic.pipeFlows[k].flowRate;
            const std::size_t up = static_cast<std::size_t>(
                q >= 0.0 ? pipe.from : pipe.to);
            const double targetG = gorN[up], targetW = wcN[up];
            const std::pair<double, double> old = rowPair(k);
            const double newG = old.first + st.underRelaxation * (targetG - old.first);
            const double newW = old.second + st.underRelaxation * (targetW - old.second);
            maxMove = std::max(maxMove, std::max(
                std::abs(newG - old.first) / std::max(std::abs(old.first), 1e-300),
                std::abs(newW - old.second) / std::max(std::abs(old.second), 1e-300)));
            work.pipes[k].boGorOverride = newG;
            work.pipes[k].boWaterCutOverride = newW;
            rep.perPipeGor[k] = newG;
            rep.perPipeWaterCut[k] = newW;
        }
        rep.maxMove = maxMove;

        // 4. re-solve with the repriced rows. The result IS the state the report prints.
        rep.hydraulic = solveSteadyNetwork(work, ctl);
        rep.iterations = pass + 1;
        for (std::size_t k = 0; k < nP; ++k)
            rep.perPipeLiquidRate[k] = std::abs(rep.hydraulic.pipeFlows[k].flowRate);
        if (maxMove <= st.tolerance) { rep.converged = true; break; }
    }

    // Did the transport actually reprice anything? A single-source line has nothing to
    // mix, and reporting a moved hydraulic there would be a claim the topology denies.
    for (std::size_t k = 0; k < nP; ++k)
        if (std::abs(work.pipes[k].boGorOverride - net.blackOil.gorStd) > 0.0
            || std::abs(work.pipes[k].boWaterCutOverride - net.blackOil.waterCut) > 0.0)
            rep.repriced = true;
    return rep;
}

// 5.507 (NETCOMP): the multicomponent composition fixed point. See
// SteadyCompositionTracking in Network.h for the law; the short version is that a
// junction conserves each component's MOLAR flow, so every row books
// Ndot_k = |Q_k| rho_k(p_up) / M_k carrying its own mole-fraction vector into the node
// it flows to, the node composition is the component molar flows over their sum, and
// every row is re-priced with the EOS fluid regenerated at the composition its own
// upstream node leaves with. Pass 1 is the plain solve on the base fluid, so a case
// that declares nothing runs the identical Newton.
namespace
{

// 5.507 (NETCOMP): regenerate a row's compositional fluid at mole fractions z from
// the base fluid's generator spec - the same PR phase density + LBC viscosity calls,
// on the same pressure grid, in the same order the composition parser uses for the
// base table, so a zone at the base composition is the base table bit for bit.
PvtFluid buildCompositionZoneFluid(const PvtFluid& base,
                                   const CompositionZoneEngine& eng,
                                   const std::vector<double>& z)
{
    if (!base.composition)
        cfFatal("steadyNetwork: compositionTracking zone needs the base fluid's"
                " composition");
    pvt::Mixture mix = base.composition->mix;
    mix.setFractions(z);
    const double T = eng.temperature;
    const pvt::RootPreference pref = eng.phase == 1 ? pvt::RootPreference::Liquid
                                   : eng.phase == 2 ? pvt::RootPreference::Vapor
                                                    : pvt::RootPreference::LowestGibbs;
    PvtFluid f;
    f.pressure = base.pressure;
    f.temperature = base.temperature;
    f.tableToleranceStrict = base.tableToleranceStrict;
    {
        std::shared_ptr<LiveFlashState> feed = std::make_shared<LiveFlashState>();
        feed->mix = mix;
        feed->T = T;
        f.composition = feed;
    }
    if (eng.liveFlash)
    {
        // 5.556 (NETLIVEFLASH): a live-flash zone carries its OWN live-flash
        // state at the mixed composition instead of a generated rho/mu table;
        // every march station then runs pvt::tpFlash at (p, T) exactly as the
        // base live-flash fluid does. The declared pressure grid is kept as
        // the envelope only (the flash ignores the table).
        std::shared_ptr<LiveFlashState> lf = std::make_shared<LiveFlashState>();
        lf->mix = mix;
        lf->T = T;
        lf->parachors = eng.parachors;
        lf->sigmaFromP = eng.sigmaFromP;
        lf->criticalVolumes = eng.criticalVolumes;
        f.liveFlash = lf;
        return f;
    }
    const std::size_t nc = base.pressure.size();
    f.rho.resize(nc);
    f.mu.resize(nc);
    const std::vector<double>* vcs = eng.criticalVolumes.empty()
        ? nullptr : &eng.criticalVolumes;
    for (std::size_t i = 0; i < nc; ++i)
    {
        const double p = base.pressure[i];
        const pvt::EosState st = pvt::pengRobinsonState(mix, T, p, pref);
        f.rho[i] = st.massDensity;
        f.mu[i] = pvt::lbcViscosity(mix, T, p, pref, vcs);
        if (!(f.rho[i] > 0.0) || !(f.mu[i] > 0.0))
            cfFatal("steadyNetwork: compositionTracking zone generated non-positive"
                    " rho/mu at pressure " + std::to_string(p));
    }
    return f;
}

} // namespace

SteadyCompositionReport solveSteadyNetworkCompositions(const OneDNetwork& net,
                                                       const SteadyControls& ctl)
{
    SteadyCompositionReport rep;
    const SteadyCompositionTracking& ct = net.compositionTracking;
    rep.hydraulic = solveSteadyNetwork(net, ctl);
    const std::size_t nN = net.nodeNames.size();
    const std::size_t nP = net.pipes.size();
    rep.tolerance = ct.tolerance;
    if (!net.pvtFluid.composition)
    {
        // No compositional feed: the plain solve above IS the answer, and the report
        // carries no component vector. Only reachable if a caller invokes this on a
        // non-compositional network (the loader refuses the block there).
        if (ct.on)
            cfFatal("steadyNetwork: compositionTracking needs a compositional fluid"
                    " (fluid pvt compositional)");
        rep.converged = true;
        rep.iterations = 1;
        return rep;
    }
    const pvt::Mixture& baseMix = net.pvtFluid.composition->mix;
    const std::size_t nc = baseMix.size();
    const std::vector<double> baseZ = baseMix.fractions();
    for (const pvt::Component& c : baseMix.components())
        rep.componentNames.push_back(c.name);
    rep.pipeMole.assign(nP, baseZ);
    rep.nodeMole.assign(nN, baseZ);
    rep.nodeIsFeed.assign(nN, std::vector<char>(1, 0));
    rep.pipeUpstream.assign(nP, "");
    rep.pipeMolarRate.assign(nP, 0.0);
    rep.pipeEntryDensity.assign(nP, 0.0);
    rep.pipeMolarMass.assign(nP, 0.0);
    rep.pipeZoned.assign(nP, 0);
    rep.pipeZoneP.assign(nP, {});
    rep.pipeZoneRho.assign(nP, {});
    rep.pipeZoneMu.assign(nP, {});
    rep.iterations = 1;
    if (!ct.on)
    {
        rep.converged = true;   // nothing to iterate: the base fluid IS the answer
        return rep;
    }
    if (!net.compositionZoneEngine.valid)
        cfFatal("steadyNetwork: compositionTracking needs a compositional fluid"
                " (fluid pvt compositional)");
    // 5.556 (NETLIVEFLASH): the live-flash base fluid is supported; each row
    // priced at a mixed composition flashes at every march station.
    if (ct.maxPasses < 1)
        cfFatal("steadyNetwork: compositionTracking maxPasses must be at least 1");
    if (!(ct.tolerance > 0.0))
        cfFatal("steadyNetwork: compositionTracking tolerance is a mole-fraction move;"
                " it must be positive");
    if (!(ct.underRelaxation > 0.0) || ct.underRelaxation > 1.0)
        cfFatal("steadyNetwork: compositionTracking underRelaxation outside (0, 1]");
    if (rep.hydraulic.pipeFlows.size() != nP)
        cfFatal("steadyNetwork: compositionTracking has no rate for every pipe");
    for (std::size_t i = 0; i < nN; ++i)
        rep.nodeIsFeed[i][0] = net.nodeCompositionFixed[i].empty() ? 0 : 1;

    OneDNetwork work = net;
    // 5.699 (PVTZONECOMP): every row carries its own base fluid/engine/composition:
    // an unzoned row uses the network fluid, a zoned row uses that zone's file.
    std::vector<const PvtFluid*> rowFluid(nP, &net.pvtFluid);
    std::vector<const CompositionZoneEngine*> rowEngine(nP,
        &net.compositionZoneEngine);
    std::vector<std::vector<double>> rowBaseZ(nP, baseZ);
    std::vector<std::shared_ptr<PvtFluid>> origZone(nP);
    for (std::size_t k = 0; k < nP; ++k)
    {
        origZone[k] = work.pipes[k].pvtZone;
        if (net.pipeFluidZone.empty() || net.pipeFluidZone[k].empty()) continue;
        std::size_t zi = net.fluidZoneNames.size();
        for (std::size_t j = 0; j < net.fluidZoneNames.size(); ++j)
            if (net.fluidZoneNames[j] == net.pipeFluidZone[k]) { zi = j; break; }
        if (zi == net.fluidZoneNames.size()
            || zi >= net.fluidZoneFluids.size()
            || zi >= net.fluidZoneEngines.size())
            cfFatal("steadyNetwork: compositionTracking cannot resolve fluid zone '"
                    + net.pipeFluidZone[k] + "' for pipe '" + net.pipes[k].name + "'");
        const PvtFluid& zf = net.fluidZoneFluids[zi];
        if (!zf.composition)
            cfFatal("steadyNetwork: compositionTracking needs a compositional"
                    " base in fluid zone '" + net.pipeFluidZone[k] + "'");
        std::vector<double> zb = zf.composition->mix.fractions();
        if (zb.size() != nc)
            cfFatal("steadyNetwork: fluid zone '" + net.pipeFluidZone[k]
                    + "' has a different component count from the network base");
        rowFluid[k] = &zf;
        rowEngine[k] = &net.fluidZoneEngines[zi];
        rowBaseZ[k] = zb;
    }
    std::vector<std::vector<double>> curX = rowBaseZ;   // what each row is priced with
    rep.pipeMole = rowBaseZ;
    std::vector<double> pipeNDot(nP, 0.0);
    std::vector<double> pipeRhoIn(nP, 0.0);
    std::vector<double> pipeM(nP, 0.0);
    std::vector<std::size_t> pipeUp(nP, 0);

    // Book the node composition field from a hydraulic state, the compositions the
    // rows are priced with, and the source injections. Exact identities are copied
    // rather than averaged: one arriving stream is that stream's vector, and a node
    // whose every stream is the base composition keeps the base composition, so a
    // case that declares no distinct feed never leaves the base fluid by a bit.
    auto bookNodeMoles = [&](const SteadyNetworkResult& hyd,
                             const std::vector<std::vector<double>>& rowX,
                             std::vector<std::vector<double>>& nodeX,
                             std::vector<double>& nDotOut,
                             std::vector<double>& rhoInOut,
                             std::vector<double>& mOut,
                             std::vector<std::size_t>& upOut)
    {
        std::vector<std::vector<double>> num(nN, std::vector<double>(nc, 0.0));
        std::vector<std::vector<double>> firstX(nN);
        std::vector<double> den(nN, 0.0);
        std::vector<int> nStreams(nN, 0);
        std::vector<char> allBase(nN, 1);
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& pipe = work.pipes[k];
            const double q = hyd.pipeFlows[k].flowRate;
            const std::size_t up = static_cast<std::size_t>(q >= 0.0 ? pipe.from : pipe.to);
            const std::size_t sink = static_cast<std::size_t>(q >= 0.0 ? pipe.to : pipe.from);
            upOut[k] = up;
            const double pUp = hyd.nodePressure[up];
            const PvtFluid& f = work.effectivePvtFluid(pipe);
            const double rhoIn = f.density(pUp);
            const double M = f.composition ? f.composition->mix.molarMass() : 0.0;
            rhoInOut[k] = rhoIn;
            mOut[k] = M;
            const double nDot = (M > 0.0) ? std::abs(q) * rhoIn / M : 0.0;
            nDotOut[k] = nDot;
            if (!(nDot > 0.0)) continue;
            if (nStreams[sink] == 0) firstX[sink] = rowX[k];
            ++nStreams[sink];
            if (!(rowX[k] == baseZ) || !(rowBaseZ[k] == baseZ)) allBase[sink] = 0;
            for (std::size_t c = 0; c < nc; ++c)
                num[sink][c] += nDot * rowX[k][c];
            den[sink] += nDot;
        }
        // A sources{} injection is a stream with no upstream row: it enters at the
        // node's declared feed composition (Dirichlet), or at the base composition for
        // an undeclared node, with its own fluid's density at the node pressure. A
        // negative external rate is a WITHDRAWAL: it removes fluid of whatever
        // composition passes through and adds no stream to the mix.
        const PvtFluid baseFluidForInj = buildCompositionZoneFluid(
            net.pvtFluid, net.compositionZoneEngine, baseZ);
        for (std::size_t i = 0; i < nN; ++i)
        {
            const double q = work.nodeExternalRate[i];
            if (!(q > 0.0)) continue;
            const bool hasFeed = !net.nodeCompositionFixed[i].empty();
            const std::vector<double>& xInj = hasFeed ? net.nodeCompositionFixed[i] : baseZ;
            double rhoInj = 0.0;
            double mInj = 0.0;
            if (xInj == baseZ)
            {
                rhoInj = baseFluidForInj.density(hyd.nodePressure[i]);
                mInj = baseFluidForInj.composition->mix.molarMass();
            }
            else
            {
                const PvtFluid fInj = buildCompositionZoneFluid(
                    net.pvtFluid, net.compositionZoneEngine, xInj);
                rhoInj = fInj.density(hyd.nodePressure[i]);
                mInj = fInj.composition->mix.molarMass();
            }
            const double nDot = (mInj > 0.0) ? q * rhoInj / mInj : 0.0;
            if (!(nDot > 0.0)) continue;
            if (nStreams[i] == 0) firstX[i] = xInj;
            ++nStreams[i];
            if (!(xInj == baseZ)) allBase[i] = 0;
            for (std::size_t c = 0; c < nc; ++c)
                num[i][c] += nDot * xInj[c];
            den[i] += nDot;
        }
        for (std::size_t i = 0; i < nN; ++i)
        {
            if (!net.nodeCompositionFixed[i].empty())
            {
                nodeX[i] = net.nodeCompositionFixed[i];   // Dirichlet feed
            }
            else if (nStreams[i] <= 0)
            {
                nodeX[i] = baseZ;                        // unfed: the declared fluid
            }
            else if (allBase[i])
            {
                nodeX[i] = baseZ;                        // weighted mean of base = base
            }
            else if (nStreams[i] == 1)
            {
                nodeX[i] = firstX[i];                    // one stream IS its own mean
            }
            else
            {
                for (std::size_t c = 0; c < nc; ++c)
                    nodeX[i][c] = num[i][c] / den[i];
            }
        }
    };

    for (int pass = 1; pass < ct.maxPasses; ++pass)
    {
        // 1. book each row's molar flow and the node field the current state implies.
        std::vector<std::vector<double>> nodeX(nN, baseZ);
        bookNodeMoles(rep.hydraulic, curX, nodeX, pipeNDot, pipeRhoIn, pipeM, pipeUp);

        // 2. hand every row the composition of the node its flow enters, blended by
        // the relaxation. A relaxation of exactly 1 copies the node vector rather than
        // computing old + 1*(target-old), whose last bit can round away from target.
        double maxMove = 0.0;
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& pipe = work.pipes[k];
            const double q = rep.hydraulic.pipeFlows[k].flowRate;
            const std::size_t up = static_cast<std::size_t>(q >= 0.0 ? pipe.from : pipe.to);
            std::vector<double> newX(nc);
            if (ct.underRelaxation == 1.0)
                newX = nodeX[up];
            else
                for (std::size_t c = 0; c < nc; ++c)
                    newX[c] = curX[k][c]
                            + ct.underRelaxation * (nodeX[up][c] - curX[k][c]);
            for (std::size_t c = 0; c < nc; ++c)
                maxMove = std::max(maxMove, std::abs(newX[c] - curX[k][c]));
            curX[k] = newX;
            if (newX == rowBaseZ[k])
            {
                // its own base composition is the row's original fluid, bit for bit
                work.pipes[k].pvtZone = origZone[k];
                rep.pipeZoned[k] = (net.pipeFluidZone.empty()
                                    || net.pipeFluidZone[k].empty()) ? 0 : 1;
            }
            else
            {
                work.pipes[k].pvtZone = std::make_shared<PvtFluid>(
                    buildCompositionZoneFluid(*rowFluid[k], *rowEngine[k], newX));
                rep.pipeZoned[k] = 1;
            }
            rep.pipeMole[k] = newX;
        }
        rep.maxMove = maxMove;

        // 3. re-solve with the repriced rows. The result IS the state the report prints.
        rep.hydraulic = solveSteadyNetwork(work, ctl);
        rep.iterations = pass + 1;
        if (maxMove <= ct.tolerance) { rep.converged = true; break; }
    }

    // Final readout: the composition field consistent with the LAST solve, and the
    // per-row numbers the node book actually used (so a checker can re-derive every
    // molar rate from the printed rate, density and molar mass).
    {
        std::vector<std::vector<double>> nodeX(nN, baseZ);
        bookNodeMoles(rep.hydraulic, curX, nodeX, pipeNDot, pipeRhoIn, pipeM, pipeUp);
        rep.nodeMole = nodeX;
        for (std::size_t k = 0; k < nP; ++k)
        {
            rep.pipeMole[k] = curX[k];
            rep.pipeUpstream[k] = net.nodeNames[pipeUp[k]];
            rep.pipeMolarRate[k] = pipeNDot[k];
            rep.pipeEntryDensity[k] = pipeRhoIn[k];
            rep.pipeMolarMass[k] = pipeM[k];
            if (work.pipes[k].pvtZone)
            {
                rep.pipeZoneP[k] = work.pipes[k].pvtZone->pressure;
                rep.pipeZoneRho[k] = work.pipes[k].pvtZone->rho;
                rep.pipeZoneMu[k] = work.pipes[k].pvtZone->mu;
            }
        }
    }
    for (std::size_t k = 0; k < nP; ++k)
        if (rep.pipeZoned[k]) rep.repriced = true;
    return rep;
}

// ---- 5.728 (CONSREP): the unified steady conservation ledger ---------------

namespace
{

double conservationRelative(double residual, double inflow, double outflow,
                            double source)
{
    const double a = std::abs(residual);
    if (!(a > 0.0)) return 0.0;
    const double scale = inflow + outflow + std::abs(source);
    return a / (scale > 0.0 ? scale : 1e-300);
}

} // namespace

SteadyConservationReport
steadyConservationReport(const OneDNetwork& net,
                         const SteadyNetworkResult& res,
                         const SteadyThermalCoupledReport* thermal,
                         const SteadyCompositionReport* composition)
{
    SteadyConservationReport rep;
    const std::size_t nN = net.nodeNames.size();
    const std::size_t nP = net.pipes.size();
    rep.nodes = static_cast<int>(nN);
    rep.pipes = static_cast<int>(nP);
    if (res.pipeFlows.size() != nP)
        cfFatal("conservationReport: the solve result has no flow for every pipe");

    // The control volume's boundary is the fixed-pressure nodes; the interior
    // is every other node with its declared injection. Anything the node
    // balance does not book is refused instead of silently dropped.
    std::vector<char> isFixed(nN, 0);
    for (std::size_t i = 0; i < nN; ++i)
    {
        isFixed[i] = !std::isnan(net.nodePressureFixed[i]) ? 1 : 0;
        if (!isFixed[i]) continue;
        ++rep.boundaryNodes;
        if (net.nodeExternalRate[i] != 0.0)
            cfFatal("conservationReport: node '" + net.nodeNames[i]
                    + "' is a fixed-pressure boundary and also declares an"
                      " external rate: the node balance does not book it");
    }
    for (const auto& ps : net.pressureSources)
    {
        if (ps.node < 0 || static_cast<std::size_t>(ps.node) >= nN) continue;
        if (isFixed[static_cast<std::size_t>(ps.node)])
            cfFatal("conservationReport: pressure source on fixed-pressure"
                    " node '" + net.nodeNames[static_cast<std::size_t>(ps.node)]
                    + "': the node balance does not book it");
    }
    for (std::size_t k = 0; k < nP; ++k)
    {
        const NetworkPipe& pipe = net.pipes[k];
        if (pipe.separatorOn)
            cfFatal("conservationReport: pipe '" + pipe.name
                    + "' is a separator row: its two flashed outlets are priced"
                      " on one fluid, so a per-stream ledger does not exist");
        if (pipe.leakOn)
            cfFatal("conservationReport: pipe '" + pipe.name
                    + "' declares a leak orifice: the sink is outside the"
                      " stream ledger");
    }

    // ---- mass (kg/s) --------------------------------------------------------
    // Each pipe contributes the mass flux its own law books: the march's mass
    // rate where it publishes one (black oil, machines), the entry-state
    // density times the volumetric rate on a tabulated / live-flash row, and
    // rho * Q on a constant-property line.
    const double blackOilMps =
        net.hasBlackOil ? pvt::blackOilMassPerOilSm3(net.blackOil) : 0.0;
    std::vector<double> mdot(nP, 0.0);
    for (std::size_t k = 0; k < nP; ++k)
    {
        const NetworkPipe& pipe = net.pipes[k];
        const PipeFlowResult& fr = res.pipeFlows[k];
        const double q = fr.flowRate;
        if (fr.massRate > 0.0)
        {
            mdot[k] = (q >= 0.0 ? 1.0 : -1.0) * fr.massRate;
        }
        else if (net.hasPvtFluid)
        {
            const bool forward = q >= 0.0;
            const label up = forward ? pipe.from : pipe.to;
            const PvtFluid& f = net.effectivePvtFluid(pipe);
            double tIn = 0.0;
            if (pipe.pvtTemperatureFeedback && thermal != nullptr
                && k < thermal->pipeInlet.size())
                tIn = thermal->pipeInlet[k];
            double rho = 0.0, mu = 0.0, sg = 0.0;
            f.evaluateAt(res.nodePressure[static_cast<std::size_t>(up)],
                         rho, mu, sg, tIn);
            mdot[k] = (forward ? 1.0 : -1.0) * rho * std::abs(q);
        }
        else
        {
            mdot[k] = net.fluid.rho * q;
        }
    }
    auto nodeDensity = [&](std::size_t i) -> double
    {
        if (net.hasBlackOil) return blackOilMps;
        if (net.hasPvtFluid)
        {
            double rho = 0.0, mu = 0.0, sg = 0.0;
            net.pvtFluid.evaluateAt(res.nodePressure[i], rho, mu, sg);
            return rho;
        }
        return net.fluid.rho;
    };
    std::vector<double> sourceMass(nN, 0.0);
    for (std::size_t i = 0; i < nN; ++i)
    {
        double q = net.nodeExternalRate[i];
        for (const auto& ps : net.pressureSources)
            if (ps.node >= 0 && static_cast<std::size_t>(ps.node) == i)
                q += net.pressureSourceRate(ps, res.nodePressure[i]);
        if (q == 0.0) continue;
        sourceMass[i] = nodeDensity(i) * q;
    }
    std::vector<double> netIn(nN, 0.0);
    for (std::size_t k = 0; k < nP; ++k)
    {
        const NetworkPipe& pipe = net.pipes[k];
        netIn[static_cast<std::size_t>(pipe.to)] += mdot[k];
        netIn[static_cast<std::size_t>(pipe.from)] -= mdot[k];
    }
    double mIn = 0.0, mOut = 0.0, mSrc = 0.0;
    for (std::size_t i = 0; i < nN; ++i)
    {
        if (isFixed[i])
        {
            if (netIn[i] < 0.0) mIn += -netIn[i];
            else mOut += netIn[i];
        }
        if (sourceMass[i] > 0.0) mSrc += sourceMass[i];
        else if (sourceMass[i] < 0.0) mOut += -sourceMass[i];
    }
    rep.mass.inflow = mIn;
    rep.mass.outflow = mOut;
    rep.mass.source = mSrc;
    rep.mass.residual = mIn + mSrc - mOut;
    rep.mass.relative = conservationRelative(rep.mass.residual, mIn, mOut, mSrc);

    // ---- species: tracers (5.424) ------------------------------------------
    if (net.tracerCount > 0)
    {
        const SteadyTracerField tf = steadyTracerTransport(net, res);
        for (int t = 0; t < net.tracerCount; ++t)
        {
            const std::size_t ts = static_cast<std::size_t>(t);
            SteadyConservationSpeciesRow row;
            row.name = "tracer:" + net.tracerNames[ts];
            double in = 0.0, out = 0.0, src = 0.0;
            for (std::size_t k = 0; k < nP; ++k)
            {
                const NetworkPipe& pipe = net.pipes[k];
                const double q = res.pipeFlows[k].flowRate;
                if (q == 0.0) continue;
                const bool forward = q > 0.0;
                const label up = forward ? pipe.from : pipe.to;
                const label dn = forward ? pipe.to : pipe.from;
                const double c = (ts < tf.pipeTracer[k].size())
                                   ? tf.pipeTracer[k][ts] : 0.0;
                const double flux = std::abs(q) * c;
                if (isFixed[static_cast<std::size_t>(up)]) in += flux;
                else if (!pipe.tracerConc.empty()) src += flux;
                if (isFixed[static_cast<std::size_t>(dn)]) out += flux;
            }
            for (std::size_t i = 0; i < nN; ++i)
            {
                if (net.nodeExternalRate[i] >= 0.0 || isFixed[i]) continue;
                if (ts >= tf.nodeTracer[i].size()) continue;
                const double c = tf.nodeTracer[i][ts];
                if (std::isnan(c)) continue;
                out += std::abs(net.nodeExternalRate[i]) * c;
            }
            row.balance.inflow = in;
            row.balance.outflow = out;
            row.balance.source = src;
            row.balance.residual = in + src - out;
            row.balance.relative =
                conservationRelative(row.balance.residual, in, out, src);
            rep.species.push_back(row);
        }
    }

    // ---- species: composition components (5.507) ---------------------------
    if (composition != nullptr && !composition->componentNames.empty()
        && composition->pipeMole.size() == nP
        && composition->pipeMolarRate.size() == nP)
    {
        const std::size_t nc = composition->componentNames.size();
        std::vector<double> baseZ;
        if (net.pvtFluid.composition)
            baseZ = net.pvtFluid.composition->mix.fractions();
        std::vector<std::vector<double>> injMole(nN, std::vector<double>(nc, 0.0));
        std::vector<std::vector<double>> wdrMole(nN, std::vector<double>(nc, 0.0));
        if (baseZ.size() == nc)
        {
            for (std::size_t i = 0; i < nN; ++i)
            {
                const double q = net.nodeExternalRate[i];
                if (q == 0.0 || isFixed[i]) continue;
                if (q > 0.0)
                {
                    // The 5.507 node book's own injection rule: the node's
                    // declared feed composition, or the base mix.
                    const bool hasFeed = !net.nodeCompositionFixed[i].empty();
                    const std::vector<double>& xInj =
                        hasFeed ? net.nodeCompositionFixed[i] : baseZ;
                    if (xInj.size() != nc) continue;
                    const PvtFluid fInj = buildCompositionZoneFluid(
                        net.pvtFluid, net.compositionZoneEngine, xInj);
                    const double mInj = fInj.composition
                        ? fInj.composition->mix.molarMass() : 0.0;
                    const double rhoInj = fInj.density(res.nodePressure[i]);
                    const double nDot = (mInj > 0.0) ? q * rhoInj / mInj : 0.0;
                    if (!(nDot > 0.0)) continue;
                    for (std::size_t c = 0; c < nc; ++c)
                        injMole[i][c] = nDot * xInj[c];
                }
                else
                {
                    const std::vector<double>& xN = composition->nodeMole[i];
                    if (xN.size() != nc) continue;
                    const PvtFluid fN = buildCompositionZoneFluid(
                        net.pvtFluid, net.compositionZoneEngine, xN);
                    const double mN = fN.composition
                        ? fN.composition->mix.molarMass() : 0.0;
                    const double rhoN = fN.density(res.nodePressure[i]);
                    const double nDot = (mN > 0.0) ? (-q) * rhoN / mN : 0.0;
                    if (!(nDot > 0.0)) continue;
                    for (std::size_t c = 0; c < nc; ++c)
                        wdrMole[i][c] = nDot * xN[c];
                }
            }
        }
        for (std::size_t c = 0; c < nc; ++c)
        {
            SteadyConservationSpeciesRow row;
            row.name = "component:" + composition->componentNames[c];
            double in = 0.0, out = 0.0, src = 0.0;
            for (std::size_t i = 0; i < nN; ++i)
            {
                src += injMole[i][c];
                out += wdrMole[i][c];
            }
            for (std::size_t k = 0; k < nP; ++k)
            {
                const NetworkPipe& pipe = net.pipes[k];
                const double q = res.pipeFlows[k].flowRate;
                if (q == 0.0) continue;
                const double x = c < composition->pipeMole[k].size()
                                   ? composition->pipeMole[k][c] : 0.0;
                const double flux = composition->pipeMolarRate[k] * x;
                const bool forward = q > 0.0;
                const label up = forward ? pipe.from : pipe.to;
                const label dn = forward ? pipe.to : pipe.from;
                if (isFixed[static_cast<std::size_t>(up)]) in += flux;
                if (isFixed[static_cast<std::size_t>(dn)]) out += flux;
            }
            row.balance.inflow = in;
            row.balance.outflow = out;
            row.balance.source = src;
            row.balance.residual = in + src - out;
            row.balance.relative =
                conservationRelative(row.balance.residual, in, out, src);
            rep.species.push_back(row);
        }
    }

    // ---- energy (W): only when the 5.400 thermal coupling ran ---------------
    if (thermal != nullptr
        && thermal->pipeMassRate.size() == nP
        && thermal->pipeHeatCapacity.size() == nP
        && thermal->pipeInlet.size() == nP
        && thermal->pipeOutlet.size() == nP)
    {
        double in = 0.0, out = 0.0, src = 0.0;
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& pipe = net.pipes[k];
            const double m = thermal->pipeMassRate[k];
            if (m == 0.0) continue;
            const double am = std::abs(m);
            const double cp = thermal->pipeHeatCapacity[k];
            const double tin = thermal->pipeInlet[k];
            const double tout = thermal->pipeOutlet[k];
            const bool forward = m > 0.0;
            const label up = forward ? pipe.from : pipe.to;
            const label dn = forward ? pipe.to : pipe.from;
            if (isFixed[static_cast<std::size_t>(up)]) in += am * cp * tin;
            if (isFixed[static_cast<std::size_t>(dn)]) out += am * cp * tout;
            src += am * cp * (tout - tin);
        }
        rep.energyAvailable = true;
        rep.energy.inflow = in;
        rep.energy.outflow = out;
        rep.energy.source = src;
        rep.energy.residual = in + src - out;
        rep.energy.relative = conservationRelative(in + src - out, in, out, src);
    }
    return rep;
}

} // namespace cf
