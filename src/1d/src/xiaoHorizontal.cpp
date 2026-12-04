// PIPESIM XIAO — the batch-3 re-derivation of the
// vendor's near-horizontal mechanistic two-phase model from the published
// specification. Every formula and constant
// below follows that model; the declared deviations are:
//   * the root solvers recompute the geometry AT the converged root (the
//     vendor returns the last evaluated scan/secant point, a <=1e-5 difference);
//   * the film-thickness routine's output is delta/D directly (the vendor's x0.5 applies to
//     the level solver/the film-level routine only);
//   * gradients stay SI Pa/m (the vendor's psi/ft exit conversion is dropped).
// g = 9.81 inside, as the vendor uses it.

#include "XiaoHorizontal.h"

#include <algorithm>
#include <cmath>
#include <functional>

namespace cf
{

namespace
{

constexpr double kXg = 9.81;
constexpr double kPi = 3.14159265358979;

// the angle folder: fold an angle into [-90, 90] degrees.
double xiaoAngnorm(double deg)
{
    while (deg > 90.0)
    {
        if (deg <= 270.0) deg = 180.0 - deg;
        else deg -= 360.0;
    }
    while (deg < -90.0)
    {
        if (deg >= -270.0) deg = -180.0 - deg;
        else deg += 360.0;
    }
    return deg;
}

// the friction routine: the Darcy friction factor. Laminar 64/Re below
// 2000; above, the Swamee-Jain-shaped start and the vendor's Colebrook
// relaxation (1.14 / 21.25 / 0.9 / 9.34, tol 1e-4, 0.5-relax, 9 rounds,
// proceed with the last relaxed value — the vendor's status=2 "proceed with
// caution" path).
double xiaoFrFact(double re, double epsr)
{
    if (!(re > 0.0)) return 0.0; // no flow: no friction
    if (re <= 2000.0) return 64.0 / re;
    double x = 1.0 / std::pow(1.14 - 2.0 * std::log10(epsr + 21.25
                        / std::pow(re, 0.9)), 2);
    int it = 1;
    do
    {
        const double f = 1.0 / std::pow(1.14 - 2.0 * std::log10(epsr
                       + 9.34 / (std::sqrt(x) * re)), 2);
        if (std::abs(x - f) <= 1e-4) return f;
        x = 0.5 * (f + x);
        ++it;
    } while (it < 10);
    return x;
}

// SINGLE: one-phase pressure gradient on the explicit
// double-log friction approximation (13 / 3.7 / 5.02 / 0.25) above Re 2000,
// the vendor's rho V^2 / P acceleration number clamped at 0.95.
struct SingleOut { double fric, elev, acc, total; };
SingleOut xiaoSingle(double th, double d, double epsr, double v,
                     double rho, double mu, double pPa)
{
    SingleOut o;
    o.elev = kXg * rho * std::sin(th);
    const double re = v * rho * d / mu;
    double f = 64.0 / re;
    if (re > 2000.0)
    {
        const double x = std::log10(13.0 / re + epsr / 3.7);
        const double den = std::log10(epsr / 3.7 - x * (5.02 / re));
        f = 0.25 / (den * den);
    }
    o.fric = v * v * f * rho * 0.5 / d;
    double accNum = v * v * rho / pPa;
    if (accNum > 0.95) accNum = 0.95;
    o.total = (o.fric + o.elev) / (1.0 - accNum);
    o.acc = accNum * o.total;
    return o;
}

// The stratified (the stratified geometry routine) cross-section solution. hr is the
// LEVEL in units of the radius (h/R); the friction factors are Fanning
// (0.25 * Darcy) exactly as the vendor stores them, so every wall shear is
// 0.5 rho |V| V f_F.
struct StratGeom
{
    double A, AL, AG, SL, SG, Si;
    double VL, VG, DHL, DHG, ReL, ReG;
    double fLF, fGF, fIF, tauL, tauG, tauI, resid;
};

StratGeom xiaoGeomSt(double th, double d, double epsr, double pPa,
                     double rL, double rG, double mL, double mG,
                     double vsl, double vsg, int mode, double hr)
{
    StratGeom g;
    const double R = 0.5 * d;
    g.A = 0.25 * d * d * kPi;
    const double u = std::min(std::max(hr - 1.0, -1.0), 1.0);
    const double alpha = std::acos(u);
    const double s = std::sqrt(std::max(1.0 - u * u, 0.0));
    g.AL = (s * u + (kPi - alpha)) * R * R;
    g.AG = g.A - g.AL;
    g.SL = (kPi - alpha) * d;
    g.SG = alpha * d;
    g.Si = s * d;
    g.VL = g.A * vsl / g.AL;
    g.VG = g.A * vsg / g.AG;
    g.DHL = 4.0 * g.AL / g.SL;
    g.DHG = 4.0 * g.AG / (g.Si + g.SG);
    g.ReL = g.DHL * g.VL * rL / mL;
    g.ReG = g.DHG * g.VG * rG / mG;
    g.fLF = 0.25 * xiaoFrFact(g.ReL, epsr);
    g.fGF = 0.25 * xiaoFrFact(g.ReG, epsr);
    g.fIF = 0.0142;
    if (mode == 2)
    {
        if (d <= 0.127)
        {
            if (5.0 * std::sqrt(101325.0 / pPa) < vsg)
            {
                g.fIF = ((std::sqrt(pPa / 101325.0) * (vsg / 5.0) - 1.0)
                       * std::sqrt(0.5 * hr) * 15.0 + 1.0) * g.fGF;
            }
            else g.fIF = g.fGF;
        }
        else
        {
            // the wave height / roughness interface factor. g1 =
            // muL^2 VL^2 rhoG / (rhoL VSL^2); hw = (g1 > 0.005 ?
            // 170 g1^0.3 : 34) VSL / (rhoG VL^2), floored at D epsr and
            // capped at 0.125 D (h/R); a4 = hw / DHG capped at 0.5.
            const double g1 = (mL * mL * g.VL * g.VL * rG / rL)
                            / (vsl * vsl);
            double hw = g1 > 0.005 ? 170.0 * std::pow(g1, 0.3) * vsl
                                   / (rG * g.VL * g.VL)
                                   : 34.0 * vsl / (rG * g.VL * g.VL);
            hw = std::max(hw, d * epsr);
            hw = std::min(hw, 0.125 * d * hr);
            double a4 = std::min(hw / g.DHG, 0.5);
            if (a4 >= 0.05)
            {
                const double lg = 4.0 * std::log10(0.27 * a4);
                g.fIF = 0.067 * std::pow(a4, 1.73) + 1.0 / (lg * lg);
            }
            else g.fIF = 0.25 * xiaoFrFact(g.ReG, a4);
        }
    }
    g.tauL = 0.5 * std::abs(g.VL) * g.VL * rL * g.fLF;
    g.tauG = 0.5 * std::abs(g.VG) * g.VG * rG * g.fGF;
    g.tauI = 0.5 * std::abs(g.VG) * g.VG * rG * g.fIF;
    g.resid = g.SL * g.tauL / g.AL - g.SG * g.tauG / g.AG
            - (1.0 / g.AG + 1.0 / g.AL) * g.Si * g.tauI
            + (rL - rG) * kXg * std::sin(th);
    return g;
}

// the level solver: the vendor's scan-then-secant on the level. Scan
// 0.001 apart from 0.0001 until a strict sign change, then secant until
// |t - x1| <= 1e-5, 100 rounds. Returns the level in units of the DIAMETER.
int xiaoCalHld(const std::function<double(double)>& resid, double& hdOut)
{
    double x0 = -0.001, f0 = 0.0;
    double x1 = -0.001, f1 = 0.0;
    for (;;)
    {
        x0 = x1; f0 = f1;
        x1 += 0.001;
        if (x1 <= 0.0) x1 = 0.0001;
        if (x1 >= 1.9999) return 1;
        f1 = resid(x1);
        if (!(f1 * f0 >= 0.0)) break;
    }
    for (int it = 1; it <= 100; ++it)
    {
        const double sx1 = x1, sf1 = f1;
        if (!(f1 != f0)) return 1;
        const double t = (x0 * f1 - x1 * f0) / (f1 - f0);
        if (std::abs(t - x1) <= 1e-5) { hdOut = 0.5 * t; return 0; }
        x1 = t;
        f1 = resid(x1);
        if (f1 * f0 > 0.0) { f0 = sf1; x0 = sx1; }
    }
    return 1;
}

// the boundary-velocity routine: the map boundary velocities. b0 the flooding gas
// velocity, b8 the smooth-to-wavy gas velocity, c0 the downhill liquid
// velocity, c8 the dispersed-bubble liquid velocity.
struct HbVel { double b0, b8, c0, c8; };
HbVel xiaoHbVel(double th, double d, double rL, double rG, double mL,
                double hd, double vl, double al, double si, double flF)
{
    HbVel v;
    const double c = std::cos(th), s = std::sin(th);
    const double u = std::min(std::max(2.0 * hd - 1.0, -1.0), 1.0);
    const double sa = std::sqrt(std::max(1.0 - u * u, 0.0));
    const double drho = rL - rG;
    v.b0 = std::sqrt(al * c * kXg * drho / rG / (sa * d)) * (1.0 - hd);
    v.b8 = std::sqrt(c * kXg * drho * mL * 4.0 / (vl * rG * rL * 0.06));
    v.c0 = (th < 0.0) ? std::sqrt(d * hd * kXg) * 1.5 : 0.0;
    v.c8 = std::sqrt(drho * (c * kXg * al * 4.0 / (flF * si)) / rL);
    (void)s;
    return v;
}

// ---- stratified arm (the stratified model routine) --------------------------------------------

struct Grad { double hl, fric, elev, acc, total; int flag; };

Grad xiaoStModel(double th, double d, double epsr, double pPa,
                 double rL, double rG, double mL, double mG,
                 double vsl, double vsg)
{
    Grad o; o.flag = 0;
    auto resid = [&](double hr)
    { return xiaoGeomSt(th, d, epsr, pPa, rL, rG, mL, mG, vsl, vsg, 2, hr).resid; };
    double hd = 0.0;
    if (xiaoCalHld(resid, hd) != 0) { o.flag = 1; return o; }
    const StratGeom g = xiaoGeomSt(th, d, epsr, pPa, rL, rG, mL, mG,
                                   vsl, vsg, 2, 2.0 * hd);
    o.hl = g.AL / g.A;
    o.fric = (g.SG * g.tauG + g.SL * g.tauL) / g.A;
    o.elev = (rG * (1.0 - o.hl) + rL * o.hl) * kXg * std::sin(th);
    o.acc = 0.0;
    o.total = o.fric + o.elev;
    return o;
}

// ---- intermittent arm (the intermittent model routine + the intermittent geometry routine) ----------------------------------

struct FilmGeom
{
    double A, AL, AG, SL, SG, Si;
    double VL, VG, DHL, DHG;
    double tauL, tauG, tauI, resid;
    bool flat; // VLf == 0 -> the vendor's flag (re-dispatch as S-W)
};

FilmGeom xiaoGeomIt(double th, double d, double epsr, double rL, double rG,
                    double mL, double mG, double vm, double vc, double vtb,
                    double hls, double hr)
{
    FilmGeom g; g.flat = false;
    const double R = 0.5 * d;
    g.A = 0.25 * d * d * kPi;
    const double u = std::min(std::max(hr - 1.0, -1.0), 1.0);
    const double alpha = std::acos(u);
    const double s = std::sqrt(std::max(1.0 - u * u, 0.0));
    g.AL = (s * u + (kPi - alpha)) * R * R;
    g.AG = g.A - g.AL;
    g.SL = (kPi - alpha) * d;
    g.SG = alpha * d;
    g.Si = s * d;
    const double hlf = g.AL / g.A;
    g.VL = vtb - (vtb - vc) * hls / hlf;
    if (g.VL == 0.0) { g.flat = true; return g; }
    g.VG = (g.A * vm - g.AL * g.VL) / g.AG;
    g.DHL = 4.0 * g.AL / g.SL;
    g.DHG = 4.0 * g.AG / (g.Si + g.SG);
    const double reL = g.DHL * std::abs(g.VL) * rL / mL;
    const double reG = g.DHG * std::abs(g.VG) * rG / mG;
    const double flF = 0.25 * xiaoFrFact(reL, epsr);
    const double fgF = 0.25 * xiaoFrFact(reG, epsr);
    const double fiF = 0.0142;
    g.tauL = 0.5 * g.VL * std::abs(g.VL) * rL * flF;
    g.tauG = 0.5 * g.VG * std::abs(g.VG) * rG * fgF;
    const double dv = g.VG - g.VL;
    g.tauI = 0.5 * dv * std::abs(dv) * rG * fiF;
    g.resid = g.SL * g.tauL / g.AL - g.SG * g.tauG / g.AG
            - (1.0 / g.AG + 1.0 / g.AL) * g.Si * g.tauI
            + (rL - rG) * kXg * std::sin(th);
    return g;
}

Grad xiaoItModel(double th, double d, double epsr, double rL, double rG,
                 double mL, double mG, double sigma, double vsl, double vsg)
{
    Grad o; o.flag = 0;
    const double vm = vsl + vsg;
    double hls = 1.0 / (1.0 + std::pow(vm / 8.66, 1.39));
    if (hls < 0.48) hls = 0.48;
    const double rhom = hls * rL + (1.0 - hls) * rG;
    const double mum = hls * mL + (1.0 - hls) * mG;
    const double re = d * vm * rhom / mum;
    const double fForce = re > 2000.0 ? 2.0 : 1.2;
    const double sq = std::sqrt(d * kXg);
    const double vtb = sq * 0.54 * std::cos(th) + sq * 0.35 * std::sin(th)
                     + vm * fForce;
    const double drho = rL - rG;
    const double vinf = std::pow(kXg * sigma * drho / (rL * rL), 0.25);
    const double vls = 1.53 * std::sin(th) * std::pow(hls, 0.1) * vinf
                     + 1.2 * vm;
    const double vc = (vm - (1.0 - hls) * vls) / hls;
    // the film-level routine: the same scan-secant on the film level, with the flat-film
    // flag breaking out to a re-dispatch as stratified wavy.
    FilmGeom fg;
    double x0 = -0.001, f0 = 0.0, x1 = -0.001, f1 = 0.0, hd = 0.0;
    bool converged = false;
    for (;;)
    {
        x0 = x1; f0 = f1;
        x1 += 0.001;
        if (x1 <= 0.0) x1 = 0.0001;
        if (x1 >= 1.9999) break;
        fg = xiaoGeomIt(th, d, epsr, rL, rG, mL, mG, vm, vc, vtb, hls, x1);
        if (fg.flat) { o.flag = 1; return o; }
        f1 = fg.resid;
        if (!(f1 * f0 >= 0.0)) break;
    }
    for (int it = 1; it <= 100 && !converged; ++it)
    {
        if (!(f1 != f0)) break;
        const double sx1 = x1, sf1 = f1;
        const double t = (x0 * f1 - x1 * f0) / (f1 - f0);
        if (std::abs(t - x1) <= 1e-5)
        {
            hd = 0.5 * t;
            fg = xiaoGeomIt(th, d, epsr, rL, rG, mL, mG, vm, vc, vtb, hls,
                            2.0 * hd);
            converged = !fg.flat;
            if (fg.flat) { o.flag = 1; return o; }
            break;
        }
        x1 = t;
        fg = xiaoGeomIt(th, d, epsr, rL, rG, mL, mG, vm, vc, vtb, hls, x1);
        if (fg.flat) { o.flag = 1; return o; }
        f1 = fg.resid;
        if (f1 * f0 > 0.0) { f0 = sf1; x0 = sx1; }
    }
    if (!converged) { o.flag = 1; return o; }
    const double hlf = fg.AL / fg.A;
    o.hl = ((1.0 - hls) * vls + hls * vtb - vsg) / vtb;
    const double rmix = (1.0 - o.hl) * rG + o.hl * rL;
    const double lsd = d > 0.0381
        ? std::exp(28.5 * std::pow(std::log(d) + 3.67, 0.1) - 26.6)
        : 32.0 * d;
    const double den = vsl - hlf * fg.VL;
    if (den == 0.0) { o.flag = 1; return o; }
    const double beta = (hls * vc - hlf * fg.VL) * lsd / den;
    if (lsd >= beta) { o.flag = 1; return o; }
    const double lf = beta - lsd;
    const double f = xiaoFrFact(re, epsr);
    o.fric = (lf * (fg.SG * fg.tauG + fg.SL * fg.tauL) / fg.A
            + lsd * vm * vm * rhom * (0.5 * f / d)) / beta;
    o.elev = rmix * kXg * std::sin(th);
    o.acc = 0.0;
    o.total = o.fric + o.elev;
    return o;
}

// ---- annular arm (the annular model routine + the annular geometry routine) ---------------------------------------

struct AnnGeom
{
    double A, AL, AG, SL, SGc;
    double VL, Vcore, rcore;
    double tauI, resid;
};

AnnGeom xiaoGeoMan(double th, double d, double epsr, double rL, double rG,
                   double mL, double mG, double sigma, double vsl,
                   double vsg, double w, double dd)
{
    AnnGeom g;
    g.A = 0.25 * d * d * kPi;
    g.SL = d * kPi;
    g.SGc = (1.0 - 2.0 * dd) * d * kPi;
    g.AL = (dd - dd * dd) * d * d * kPi;
    g.AG = g.A - g.AL;
    g.VL = g.A * vsl * (1.0 - w) / g.AL;
    g.Vcore = g.A * (vsg + vsl * w) / g.AG;
    const double ed = w * vsl / (vsg + vsl * w);
    g.rcore = (1.0 - ed) * rG + ed * rL;
    const double mcore = (1.0 - ed) * mG + ed * mL;
    const double dhl = 4.0 * g.AL / g.SL;
    const double dhg = 4.0 * g.AG / g.SGc;
    const double reL = dhl * g.VL * rL / mL;
    const double reG = dhg * g.Vcore * g.rcore / mcore;
    const double flF = 0.25 * xiaoFrFact(reL, epsr);
    const double fgF = 0.25 * xiaoFrFact(reG, epsr);
    const double dv = g.Vcore - g.VL;
    const double we = d * dd * dv * dv * g.rcore / sigma;
    const double fiF = (dd * 2250.0 / we + 1.0) * fgF;
    const double tauL = 0.5 * g.VL * g.VL * rL * flF;
    g.tauI = 0.5 * dv * dv * g.rcore * fiF;
    g.resid = g.SL * tauL / g.AL
            - (1.0 / g.AG + 1.0 / g.AL) * g.SGc * g.tauI
            + (rL - g.rcore) * kXg * std::sin(th);
    return g;
}

Grad xiaoAnModel(double th, double d, double epsr, double rL, double rG,
                 double mL, double mG, double sigma, double vsl, double vsg)
{
    Grad o; o.flag = 0;
    const double e = 2.8586944821581075 * 0.003019951720402016
        * std::pow(rL, 1.08) * std::pow(rG, 0.18) * std::pow(mL, 0.27)
        * std::pow(mG, 0.28) * std::pow(sigma, -1.8) * std::pow(d, 1.72)
        * std::pow(vsl, 0.7) * std::pow(vsg, 1.44);
    double w = e / (e + 1.0);
    if (w < 0.99)
    {
        // the film-thickness routine: the film thickness delta/D in (0, 0.4999), output raw.
        double x0 = -0.001, f0 = 0.0, x1 = -0.001, f1 = 0.0;
        AnnGeom ag;
        for (;;)
        {
            x0 = x1; f0 = f1;
            x1 += 0.001;
            if (x1 <= 0.0) x1 = 0.0001;
            if (x1 >= 0.4999) { o.flag = 1; return o; }
            ag = xiaoGeoMan(th, d, epsr, rL, rG, mL, mG, sigma, vsl, vsg,
                            w, x1);
            f1 = ag.resid;
            if (!(f1 * f0 >= 0.0)) break;
        }
        bool converged = false;
        for (int it = 1; it <= 100; ++it)
        {
            if (!(f1 != f0)) break;
            const double sx1 = x1, sf1 = f1;
            const double t = (x0 * f1 - x1 * f0) / (f1 - f0);
            if (std::abs(t - x1) <= 1e-5)
            {
                ag = xiaoGeoMan(th, d, epsr, rL, rG, mL, mG, sigma, vsl,
                                vsg, w, t);
                x1 = t;
                converged = true;
                break;
            }
            x1 = t;
            ag = xiaoGeoMan(th, d, epsr, rL, rG, mL, mG, sigma, vsl, vsg,
                            w, x1);
            f1 = ag.resid;
            if (f1 * f0 > 0.0) { f0 = sf1; x0 = sx1; }
        }
        if (!converged) { o.flag = 1; return o; }
        const double one = 1.0 - 2.0 * x1;
        o.hl = 1.0 - one * one * (vsg / (vsg + w * vsl));
        o.fric = ag.SGc * ag.tauI / ag.A;
        o.elev = (ag.rcore * ag.AG + rL * ag.AL) * kXg * std::sin(th) / ag.A;
        o.acc = 0.0;
        o.total = o.fric + o.elev;
    }
    else
    {
        w = 1.0;
        o.hl = vsl / (vsl + vsg);
        const double mum = mG * (1.0 - o.hl) + mL * o.hl;
        const double rhom = rG * (1.0 - o.hl) + rL * o.hl;
        const double vm = vsl + vsg;
        const double re = d * vm * rhom / mum;
        const double f = xiaoFrFact(re, epsr);
        o.fric = vm * vm * rhom * (0.25 * f) * (2.0 / d);
        o.elev = rhom * kXg * std::sin(th);
        o.acc = 0.0;
        o.total = o.fric + o.elev;
    }
    return o;
}

// ---- dispersed-bubble arm (the dispersed-bubble model routine) ---------------------------------------

Grad xiaoDbModel(double th, double d, double epsr, double rL, double rG,
                 double mL, double mG, double sigma, double vsl, double vsg)
{
    Grad o; o.flag = 0;
    const double vm = vsl + vsg;
    const double lam = vsl / vm;
    const double drho = rL - rG;
    const double vinf = std::pow(drho * sigma * kXg / (rL * rL), 0.25);
    const double k = vinf * 1.53 * std::sin(th);
    double hl;
    if (k != 0.0)
    {
        auto f = [&](double x)
        { return vsg / (1.0 - x) - vm * 1.2 - std::pow(x, 0.1) * k; };
        double lo = lam, hi = 0.999;
        double flo = f(lo), fhi = f(hi);
        if (flo == 0.0) { hl = lo; goto mixed; }
        if (fhi == 0.0) { hl = hi; goto mixed; }
        if (flo * fhi > 0.0) { o.flag = 1; return o; }
        {
            int it = 0;
            hl = 0.5 * (lo + hi);
            for (;;)
            {
                const double fm = f(hl);
                if (fm == 0.0) break;
                if (fm * flo <= 0.0) { hi = hl; fhi = fm; }
                else { lo = hl; flo = fm; }
                if (std::abs(hi - lo) <= 0.001)
                { hl = 0.5 * (lo + hi); break; }
                if (++it >= 100) { o.flag = 1; return o; }
                hl = 0.5 * (lo + hi);
            }
        }
    }
    else hl = 1.0 - vsg / (vm * 1.2);
mixed:
    {
        const double mum = mG * (1.0 - hl) + mL * hl;
        const double rhom = rG * (1.0 - hl) + rL * hl;
        const double re = d * vm * rhom / mum;
        const double f = xiaoFrFact(re, epsr);
        o.hl = hl;
        o.fric = vm * vm * rhom * (0.25 * f) * (2.0 / d);
        o.elev = rhom * kXg * std::sin(th);
        o.acc = 0.0;
        o.total = o.fric + o.elev;
    }
    return o;
}

} // namespace

XiaoOut xiaoModel(double angleDeg, double d, double epsR, double pPa,
                  double vm, double ens, double rhoL, double rhoG,
                  double muL, double muG, double sigma)
{
    XiaoOut o;
    // the X-model's input contract: everything strictly positive, ENS in [0, 1].
    if (!(d > 0.0) || !(pPa > 0.0) || !(vm > 0.0)
        || !(ens >= 0.0 && ens <= 1.0)
        || !(rhoL > 0.0) || !(rhoG > 0.0)
        || !(muL > 0.0) || !(muG > 0.0) || !(sigma > 0.0))
    {
        o.status = 1;
        return o;
    }
    const double ang = xiaoAngnorm(angleDeg);
    if (ang < -15.0 || ang > 15.0 || !(epsR >= 0.0 || epsR <= 0.05))
        o.status = -1; // the vendor's warning: out of the effective band,
                       // the model still prices the segment
    const double th = ang * kPi / 180.0;
    const double vsl = ens * vm;
    const double vsg = vm - vsl;

    // the regime-map routine: the regime map.
    if (ens >= 0.9999)
    {
        o.regime = 1; // LIQ
        o.hl = 1.0;
        const SingleOut s = xiaoSingle(th, d, epsR, vsl, rhoL, muL, pPa);
        o.fric = s.fric; o.elev = s.elev; o.acc = s.acc; o.total = s.total;
        return o;
    }
    if (ens <= 0.0001)
    {
        o.regime = 2; // GAS
        o.hl = 0.0;
        const SingleOut s = xiaoSingle(th, d, epsR, vsg, rhoG, muG, pPa);
        o.fric = s.fric; o.elev = s.elev; o.acc = s.acc; o.total = s.total;
        return o;
    }
    double hd = 0.0;
    auto mresid = [&](double hr)
    {
        return xiaoGeomSt(th, d, epsR, pPa, rhoL, rhoG, muL, muG, vsl, vsg,
                          1, hr).resid;
    };
    if (xiaoCalHld(mresid, hd) != 0) { o.status = 1; return o; }
    const StratGeom g = xiaoGeomSt(th, d, epsR, pPa, rhoL, rhoG, muL, muG,
                                   vsl, vsg, 1, 2.0 * hd);
    const HbVel v = xiaoHbVel(th, d, rhoL, rhoG, muL, hd, g.VL, g.AL, g.Si,
                              g.fLF);
    int regime;
    if (g.VG <= v.b0)
        regime = (v.b8 < g.VG || (th < 0.0 && v.c0 < g.VL)) ? 4 : 3; // S-W/S-S
    else if (hd > 0.35)
        regime = (g.VL <= v.c8) ? 5 : 7; // ITMI/DBUB
    else regime = 6; // ANUL
    o.regime = regime;
    Grad gr;
    if (regime == 3 || regime == 4)
        gr = xiaoStModel(th, d, epsR, pPa, rhoL, rhoG, muL, muG, vsl, vsg);
    else if (regime == 5)
    {
        gr = xiaoItModel(th, d, epsR, rhoL, rhoG, muL, muG, sigma, vsl, vsg);
        if (gr.flag) // the vendor re-dispatches a flagged slug as S-W
        {
            o.regime = regime = 4;
            gr = xiaoStModel(th, d, epsR, pPa, rhoL, rhoG, muL, muG, vsl, vsg);
        }
    }
    else if (regime == 6)
        gr = xiaoAnModel(th, d, epsR, rhoL, rhoG, muL, muG, sigma, vsl, vsg);
    else
        gr = xiaoDbModel(th, d, epsR, rhoL, rhoG, muL, muG, sigma, vsl, vsg);
    if (gr.flag) { o.status = 1; return o; }
    o.hl = gr.hl; o.fric = gr.fric; o.elev = gr.elev; o.acc = gr.acc;
    o.total = gr.total;
    return o;
}

} // namespace cf
