#include "cf/1d/TemaExchanger.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"

namespace cf
{

namespace
{

double logMeanTemperature(double dT1, double dT2)
{
    if (!(dT1 > 0.0) || !(dT2 > 0.0)) return 0.0;
    if (std::abs(dT1 - dT2) <= 1e-12 * (dT1 + dT2))
        return 0.5 * (dT1 + dT2);
    return (dT1 - dT2) / std::log(dT1 / dT2);
}

// 5.514: per-shell tube-stream effectiveness of the equal-split single-tube-
// pass split-flow shell. The shell stream enters at mid-span and divides
// into two equal halves C_h = C_s/2; one half runs counter-current to the
// tube over UA/2, the other co-current over UA/2. phi_A is the tube
// temperature rise fraction of the counter-current half, phi_B that of the
// co-current half fed by the tube temperature the first half left behind.
double splitShellEffectiveness(double uaShell, double capacityTube,
                               double capacityShell)
{
    const double cHalf = 0.5 * capacityShell;
    const double cMin = std::min(capacityTube, cHalf);
    const double cMax = std::max(capacityTube, cHalf);
    const double cr = cMin / cMax;
    const double ntu = 0.5 * uaShell / cMin;
    double epsCounter = 0.0;
    if (cr >= 1.0 - 1e-12)
        epsCounter = ntu / (1.0 + ntu);
    else
    {
        const double e = std::exp(-ntu * (1.0 - cr));
        epsCounter = (1.0 - e) / (1.0 - cr * e);
    }
    const double phiA = epsCounter * cMin / capacityTube;
    const double epsParallel = (1.0 - std::exp(-ntu * (1.0 + cr)))
                             / (1.0 + cr);
    const double phiB = epsParallel * cMin / capacityTube * (1.0 - phiA);
    return phiA + phiB;
}

// 5.514: compose N identical single-shell-pass split-flow shells in series
// on both streams. B = (1 - P_s R)/(1 - P_s) with R = C_t/C_s, overall
// P = (B^N - 1)/(B^N - R); the R = 1 limit is N P_s/(1 + (N-1) P_s).
double splitSeriesEffectiveness(double ps, double capacityTube,
                                double capacityShell, int shells)
{
    if (shells <= 1) return ps;
    const double r = capacityTube / capacityShell;
    if (std::abs(r - 1.0) < 1e-12)
        return shells * ps / (1.0 + (shells - 1.0) * ps);
    const double b = (1.0 - ps * r) / (1.0 - ps);
    if (!(b > 0.0)) return 0.0;
    const double bn = std::pow(b, shells);
    const double p = (bn - 1.0) / (bn - r);
    return p > 0.0 ? p : 0.0;
}

} // namespace

TemaShellTopology temaShellTopology(TemaShellType type)
{
    // Declared stream topology of each TEMA shell arrangement (5.514):
    //   E  single pass, one stream through the full bundle and length
    //   F  longitudinal baffle: two series passes over half the bundle
    //      cross-section each, full length per pass (velocity doubled)
    //   G  split flow: two parallel streams over half the length, each in
    //      half the cross-section held by the central support/partition
    //   H  double split flow: four parallel streams over a quarter of the
    //      length, two G units combined (each stream in half the
    //      cross-section)
    //   J  divided flow: two parallel streams over half the length through
    //      the full open cross-section (no segmental baffles)
    TemaShellTopology t;
    switch (type)
    {
        case TemaShellType::E: break;
        case TemaShellType::F:
            t.streams = 1;
            t.areaFactor = 0.5;
            t.pathFactor = 1.0;
            t.passes = 2;
            break;
        case TemaShellType::G:
            t.streams = 2;
            t.areaFactor = 0.5;
            t.pathFactor = 0.5;
            t.passes = 1;
            break;
        case TemaShellType::H:
            t.streams = 4;
            t.areaFactor = 0.5;
            t.pathFactor = 0.25;
            t.passes = 1;
            break;
        case TemaShellType::J:
            t.streams = 2;
            t.areaFactor = 1.0;
            t.pathFactor = 0.5;
            t.passes = 1;
            break;
    }
    return t;
}

double temaFt(double P, double R)
{
    if (!(P > 0.0) || !(R > 0.0)) return 0.0;
    if (!(P * R < 1.0)) return 0.0;
    const double root = std::sqrt(R * R + 1.0);
    const double a = 2.0 / P - 1.0 - R;
    if (!(a - root > 0.0)) return 0.0;
    const double den = std::log1p(2.0 * root / (a - root));
    if (!(den > 0.0)) return 0.0;
    // ln((1-P)/(1-PR)) = ln1p(P(R-1)/(1-PR)); the log1p/x factor is regular
    // at R = 1 (where the classic sqrt(R^2+1)/(R-1) form is 0/0).
    const double x = P * (R - 1.0) / (1.0 - P * R);
    const double ratio = std::abs(x) < 1e-12
                             ? 1.0 - 0.5 * x + x * x / 3.0
                             : std::log1p(x) / x;
    const double num = root * P / (1.0 - P * R) * ratio;
    const double f = num / den;
    if (!(f > 0.0)) return 0.0;
    return std::min(1.0, f);
}

double temaPerShellP(double P, double R, int shellPasses)
{
    if (shellPasses < 1) return 0.0;
    if (!(P > 0.0) || !(R > 0.0)) return 0.0;
    if (!(P < 1.0) || !(P * R < 1.0)) return 0.0;
    if (shellPasses == 1) return P;
    if (std::abs(R - 1.0) < 1e-12)
        return P / (shellPasses - (shellPasses - 1.0) * P);
    // A = (1 - P R)/(1 - P) = 1 + P (1 - R)/(1 - P); both expm1 terms carry
    // the sign of 1 - R, so the quotient has no cancellation near R = 1.
    const double q = P / (1.0 - P);
    const double e = std::expm1(std::log1p(q * (1.0 - R)) / shellPasses);
    const double den = e + (1.0 - R);
    if (den == 0.0) return 0.0;
    const double ps = e / den;
    if (!(ps > 0.0)) return 0.0;
    return ps;
}

double temaFtMulti(double P, double R, int shellPasses)
{
    if (shellPasses < 1) return 0.0;
    if (shellPasses == 1) return temaFt(P, R);
    const double ps = temaPerShellP(P, R, shellPasses);
    if (!(ps > 0.0)) return 0.0;
    return temaFt(ps, R);
}

TemaExchangerSolution temaExchangerSolve(const TemaExchanger& c)
{
    if (!(c.tubeOuterDiameter > 0.0))
        cfFatal("tema: tubeOuterDiameter must be positive");
    if (!(c.tubeInnerDiameter > 0.0))
        cfFatal("tema: tubeInnerDiameter must be positive");
    if (!(c.tubeInnerDiameter < c.tubeOuterDiameter))
        cfFatal("tema: tubeInnerDiameter must sit strictly below "
                "tubeOuterDiameter");
    if (!(c.tubeLength > 0.0))
        cfFatal("tema: tubeLength must be positive");
    if (!(c.tubeCount >= 1.0) || std::floor(c.tubeCount) != c.tubeCount)
        cfFatal("tema: tubeCount must be a whole number >= 1");
    if (!(c.tubePasses >= 1.0) || std::floor(c.tubePasses) != c.tubePasses)
        cfFatal("tema: tubePasses must be a whole number");
    const int nPasses = static_cast<int>(c.tubePasses);
    if (nPasses != 1 && (nPasses % 2 != 0))
        cfFatal("tema: tubePasses must be 1 or an even number: the 1-shell-"
                "pass TEMA correction covers 1 and 2n tube passes");
    const bool fShell = c.shellType == TemaShellType::F;
    if (fShell)
    {
        if (nPasses % 2 != 0)
            cfFatal("tema: F shell pairs two shell passes and requires an "
                    "even number of tube passes");
        const int perPass = nPasses / 2;
        if (perPass != 1 && (perPass % 2 != 0))
            cfFatal("tema: F shell tube passes must be 2 or a multiple of "
                    "4 (1 or an even number per shell pass)");
    }
    if (!(c.shellPasses >= 1.0) || std::floor(c.shellPasses) != c.shellPasses
        || c.shellPasses > 1000.0)
        cfFatal("tema: shellPasses must be a whole number in [1, 1000]");
    const int nShell = static_cast<int>(c.shellPasses);
    if (fShell && nShell > 500)
        cfFatal("tema: F shell doubles the shell-pass count, so shellPasses "
                "must sit in [1, 500]");
    if (!(c.tubePitch > 0.0))
        cfFatal("tema: tubePitch must be positive");
    if (!(c.tubePitch > c.tubeOuterDiameter))
        cfFatal("tema: tubePitch must exceed tubeOuterDiameter: the gap "
                "between tubes is the shell-side flow area");
    const double angle = c.layoutAngle;
    const bool triangular = std::abs(angle - 30.0) < 1e-9;
    const bool rotated = std::abs(angle - 45.0) < 1e-9;
    const bool square = std::abs(angle - 90.0) < 1e-9;
    if (!(triangular || rotated || square))
        cfFatal("tema: layoutAngle must be 30, 45 or 90 degrees");
    if (!(c.shellDiameter > 0.0))
        cfFatal("tema: shellDiameter must be positive");
    if (!(c.baffleCount >= 1.0) || std::floor(c.baffleCount) != c.baffleCount)
        cfFatal("tema: baffleCount must be a whole number >= 1");
    if (!(c.wallConductivity > 0.0))
        cfFatal("tema: wallConductivity must be positive");
    if (!(c.foulingTube >= 0.0))
        cfFatal("tema: foulingTube must be non-negative");
    if (!(c.foulingShell >= 0.0))
        cfFatal("tema: foulingShell must be non-negative");
    if (!(c.tubeRoughness >= 0.0))
        cfFatal("tema: tubeRoughness must be non-negative");
    if (!(c.shellMassRate > 0.0))
        cfFatal("tema: shellMassRate must be positive");
    if (!(c.tubeMassRate > 0.0))
        cfFatal("tema: tubeMassRate must be positive");
    if (!(c.shellDensity > 0.0))
        cfFatal("tema: shellDensity must be positive");
    if (!(c.shellCp > 0.0))
        cfFatal("tema: shellCp must be positive");
    if (!(c.shellViscosity > 0.0))
        cfFatal("tema: shellViscosity must be positive");
    if (!(c.shellConductivity > 0.0))
        cfFatal("tema: shellConductivity must be positive");
    if (!(c.tubeDensity > 0.0))
        cfFatal("tema: tubeDensity must be positive");
    if (!(c.tubeCp > 0.0))
        cfFatal("tema: tubeCp must be positive");
    if (!(c.tubeViscosity > 0.0))
        cfFatal("tema: tubeViscosity must be positive");
    if (!(c.tubeConductivity > 0.0))
        cfFatal("tema: tubeConductivity must be positive");
    if (!(c.shellInletTemperature > 0.0))
        cfFatal("tema: shellInletTemperature must be positive");
    if (!(c.tubeInletTemperature > 0.0))
        cfFatal("tema: tubeInletTemperature must be positive");

    const double do_ = c.tubeOuterDiameter;
    const double di = c.tubeInnerDiameter;
    const double L = c.tubeLength;
    const double Nt = c.tubeCount;
    const int Nb = static_cast<int>(c.baffleCount);
    const double Pt = c.tubePitch;
    const double Ds = c.shellDiameter;

    // The bundle must fit inside the shell on its layout cell.
    const double cellArea = triangular ? Pt * Pt * std::sqrt(3.0) * 0.5
                                       : Pt * Pt;
    if (!(Nt * cellArea <= 0.25 * M_PI * Ds * Ds))
        cfFatal("tema: tube bundle does not fit inside the declared shell");

    TemaExchangerSolution s;

    // ---- tube side ----
    const double At = (Nt / nPasses) * 0.25 * M_PI * di * di;
    s.tubeFlowArea = At;
    s.tubeMassFlux = c.tubeMassRate / At;
    s.tubeVelocity = s.tubeMassFlux / c.tubeDensity;
    s.tubeRe = s.tubeMassFlux * di / c.tubeViscosity;
    s.tubePr = c.tubeCp * c.tubeViscosity / c.tubeConductivity;
    s.tubeFriction = pvt::colebrookDarcyFriction(
        s.tubeRe, c.tubeRoughness / di);
    if (s.tubeRe <= 2300.0)
    {
        s.tubeNu = 3.66;
    }
    else
    {
        const double f8 = s.tubeFriction / 8.0;
        s.tubeNu = f8 * (s.tubeRe - 1000.0) * s.tubePr
                 / (1.0 + 12.7 * std::sqrt(f8)
                              * (std::pow(s.tubePr, 2.0 / 3.0) - 1.0));
    }
    s.tubeH = s.tubeNu * c.tubeConductivity / di;
    s.tubePressureDrop = nPasses
                       * (s.tubeFriction * L / di + 4.0)
                       * s.tubeMassFlux * s.tubeMassFlux
                       / (2.0 * c.tubeDensity);

    // ---- shell side (Kern, per declared shell-type stream topology) ----
    const TemaShellTopology topo = temaShellTopology(c.shellType);
    s.shellStreams = topo.streams;
    s.shellAreaFactor = topo.areaFactor;
    s.shellLengthFactor = topo.pathFactor;
    s.shellPassesPerShell = topo.passes;
    s.baffleSpacing = L / (Nb + 1.0);
    const double clearance = Pt - do_;
    const double crossAreaE = Ds * clearance * s.baffleSpacing / Pt;
    s.shellCrossArea = crossAreaE * topo.areaFactor;
    s.shellEquivalentDiameter =
        triangular
            ? 4.0 * (std::sqrt(3.0) * 0.5 * Pt * Pt
                     - M_PI * do_ * do_ / 4.0) / (M_PI * do_)
            : 4.0 * (Pt * Pt - M_PI * do_ * do_ / 4.0) / (M_PI * do_);
    const double streamRate = c.shellMassRate / topo.streams;
    s.shellMassFlux = streamRate / s.shellCrossArea;
    s.shellVelocity = s.shellMassFlux / c.shellDensity;
    s.shellRe = s.shellEquivalentDiameter * s.shellMassFlux
              / c.shellViscosity;
    s.shellPr = c.shellCp * c.shellViscosity / c.shellConductivity;
    s.shellNu = 0.36 * std::pow(s.shellRe, 0.55)
              * std::pow(s.shellPr, 1.0 / 3.0);
    s.shellH = s.shellNu * c.shellConductivity
             / s.shellEquivalentDiameter;
    s.shellFriction = std::exp(0.576 - 0.19 * std::log(s.shellRe));
    const double shellSections =
        topo.passes * topo.pathFactor * (Nb + 1.0);
    s.shellPressureDrop = s.shellFriction * s.shellMassFlux * s.shellMassFlux
                        * Ds * shellSections
                        / (2.0 * c.shellDensity * s.shellEquivalentDiameter);

    // ---- overall coefficient (outer area basis) ----
    // Every shell of the series carries the same bundle and streams, so the
    // bare area and UA of the series are N_s times one shell's.
    s.area = nShell * Nt * M_PI * do_ * L;
    const double resistance =
        do_ / (di * s.tubeH)
        + do_ * std::log(do_ / di) / (2.0 * c.wallConductivity)
        + c.foulingTube * (do_ / di)
        + c.foulingShell
        + 1.0 / s.shellH;
    s.overallU = 1.0 / resistance;
    s.ua = s.overallU * s.area;

    // ---- streams and duty (TEMA F_T x counterflow LMTD, 1D root) ----
    s.capacityShell = c.shellMassRate * c.shellCp;
    s.capacityTube = c.tubeMassRate * c.tubeCp;
    s.capacityMin = std::min(s.capacityShell, s.capacityTube);
    s.capacityMax = std::max(s.capacityShell, s.capacityTube);
    s.capacityRatio = s.capacityMin / s.capacityMax;
    s.shellInletTemperature = c.shellInletTemperature;
    s.tubeInletTemperature = c.tubeInletTemperature;
    const double ThIn = c.hotShell ? c.shellInletTemperature
                                   : c.tubeInletTemperature;
    const double TcIn = c.hotShell ? c.tubeInletTemperature
                                   : c.shellInletTemperature;
    if (!(ThIn > TcIn))
        cfFatal("tema: the hot inlet temperature must sit above the cold "
                "inlet temperature");
    s.hotInletTemperature = ThIn;
    s.coldInletTemperature = TcIn;

    struct Point
    {
        double shellOut = 0;
        double tubeOut = 0;
        double hotOut = 0;
        double coldOut = 0;
        double lmtd = 0;
        double ft = 0;
        double ftSingle = 0;
        double pShell = 0;
        double ftShell = 0;
        double p = 0;
        double r = 0;
    };
    const double Qmax = s.capacityMin * (ThIn - TcIn);
    const int shellPassesTotal = topo.passes * nShell;
    const bool splitShell = c.shellType == TemaShellType::G
                         || c.shellType == TemaShellType::H
                         || c.shellType == TemaShellType::J;
    const bool splitSingle = splitShell && nPasses == 1;
    const auto eval = [&](double Q)
    {
        Point pt;
        if (c.hotShell)
        {
            pt.shellOut = c.shellInletTemperature - Q / s.capacityShell;
            pt.tubeOut = c.tubeInletTemperature + Q / s.capacityTube;
        }
        else
        {
            pt.shellOut = c.shellInletTemperature + Q / s.capacityShell;
            pt.tubeOut = c.tubeInletTemperature - Q / s.capacityTube;
        }
        pt.hotOut = c.hotShell ? pt.shellOut : pt.tubeOut;
        pt.coldOut = c.hotShell ? pt.tubeOut : pt.shellOut;
        pt.lmtd = logMeanTemperature(ThIn - pt.coldOut,
                                     pt.hotOut - TcIn);
        if (Q > 1e-14 * Qmax)
        {
            // P and R on shell/tube temperatures (positive for either hot
            // side assignment); out-of-chart gives F_T = 0.
            pt.p = (pt.tubeOut - c.tubeInletTemperature)
                 / (c.shellInletTemperature - c.tubeInletTemperature);
            pt.r = (c.shellInletTemperature - pt.shellOut)
                 / (pt.tubeOut - c.tubeInletTemperature);
            pt.pShell = temaPerShellP(pt.p, pt.r, shellPassesTotal);
            const bool fPureCounter = fShell && (nPasses == 2);
            if (nPasses == 1 || fPureCounter)
            {
                pt.ft = 1.0;
                pt.ftSingle = 1.0;
                pt.ftShell = 1.0;
            }
            else
            {
                pt.ftSingle = temaFt(pt.p, pt.r);
                pt.ftShell = (shellPassesTotal == 1)
                                 ? pt.ftSingle
                                 : temaFt(pt.pShell, pt.r);
                pt.ft = pt.ftShell;
            }
        }
        else
        {
            pt.ft = 1.0;
            pt.ftSingle = 1.0;
            pt.ftShell = 1.0;
        }
        return pt;
    };

    double Q = 0.0;
    Point fin;
    if (splitSingle)
    {
        // 5.514: equal-split single-tube-pass split-flow shell, direct duty
        // from the two-half model (no root needed).
        const double uaShell = s.ua / shellPassesTotal;
        const double ps = splitShellEffectiveness(uaShell, s.capacityTube,
                                                  s.capacityShell);
        const double pOver = splitSeriesEffectiveness(
            ps, s.capacityTube, s.capacityShell, shellPassesTotal);
        Q = s.capacityTube * pOver
          * std::abs(c.shellInletTemperature - c.tubeInletTemperature);
        if (c.hotShell)
        {
            fin.shellOut = c.shellInletTemperature - Q / s.capacityShell;
            fin.tubeOut = c.tubeInletTemperature + Q / s.capacityTube;
        }
        else
        {
            fin.shellOut = c.shellInletTemperature + Q / s.capacityShell;
            fin.tubeOut = c.tubeInletTemperature - Q / s.capacityTube;
        }
        fin.hotOut = c.hotShell ? fin.shellOut : fin.tubeOut;
        fin.coldOut = c.hotShell ? fin.tubeOut : fin.shellOut;
        fin.lmtd = logMeanTemperature(ThIn - fin.coldOut,
                                     fin.hotOut - TcIn);
        fin.p = (fin.tubeOut - c.tubeInletTemperature)
              / (c.shellInletTemperature - c.tubeInletTemperature);
        fin.r = (c.shellInletTemperature - fin.shellOut)
              / (fin.tubeOut - c.tubeInletTemperature);
        fin.pShell = ps;
        fin.ftSingle = temaFt(fin.p, fin.r);
        fin.ftShell = temaFt(ps, fin.r);
        fin.ft = fin.lmtd > 0.0 ? Q / (s.ua * fin.lmtd) : 1.0;
    }
    else
    {
        double lo = 0.0, hi = Qmax;
        for (int it = 0; it < 120; ++it)
        {
            const double mid = 0.5 * (lo + hi);
            if (mid == lo || mid == hi) break;
            const Point pt = eval(mid);
            const double residual = mid - s.ua * pt.ft * pt.lmtd;
            if (residual < 0.0) lo = mid;
            else hi = mid;
            if (hi - lo <= 1e-15 * std::max(Qmax, 1.0)) break;
        }
        Q = 0.5 * (lo + hi);
        fin = eval(Q);
    }
    s.duty = Q;
    s.shellOutletTemperature = fin.shellOut;
    s.tubeOutletTemperature = fin.tubeOut;
    s.hotOutletTemperature = fin.hotOut;
    s.coldOutletTemperature = fin.coldOut;
    s.lmtd = fin.lmtd;
    s.ft = fin.ft;
    s.pFactor = fin.p;
    s.rFactor = fin.r;
    s.shellPasses = nShell;
    s.ftSingle = fin.ftSingle;
    s.perShellP = fin.pShell;
    s.perShellFt = fin.ftShell;
    s.effectiveness = Q / Qmax;
    return s;
}

} // namespace cf
