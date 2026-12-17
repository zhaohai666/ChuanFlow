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

} // namespace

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
    if (!(c.shellPasses >= 1.0) || std::floor(c.shellPasses) != c.shellPasses
        || c.shellPasses > 1000.0)
        cfFatal("tema: shellPasses must be a whole number in [1, 1000]");
    const int nShell = static_cast<int>(c.shellPasses);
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

    // ---- shell side (Kern) ----
    s.baffleSpacing = L / (Nb + 1.0);
    const double clearance = Pt - do_;
    s.shellCrossArea = Ds * clearance * s.baffleSpacing / Pt;
    s.shellEquivalentDiameter =
        triangular
            ? 4.0 * (std::sqrt(3.0) * 0.5 * Pt * Pt
                     - M_PI * do_ * do_ / 4.0) / (M_PI * do_)
            : 4.0 * (Pt * Pt - M_PI * do_ * do_ / 4.0) / (M_PI * do_);
    s.shellMassFlux = c.shellMassRate / s.shellCrossArea;
    s.shellVelocity = s.shellMassFlux / c.shellDensity;
    s.shellRe = s.shellEquivalentDiameter * s.shellMassFlux
              / c.shellViscosity;
    s.shellPr = c.shellCp * c.shellViscosity / c.shellConductivity;
    s.shellNu = 0.36 * std::pow(s.shellRe, 0.55)
              * std::pow(s.shellPr, 1.0 / 3.0);
    s.shellH = s.shellNu * c.shellConductivity
             / s.shellEquivalentDiameter;
    s.shellFriction = std::exp(0.576 - 0.19 * std::log(s.shellRe));
    s.shellPressureDrop = s.shellFriction * s.shellMassFlux * s.shellMassFlux
                        * Ds * (Nb + 1.0)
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
            pt.pShell = temaPerShellP(pt.p, pt.r, nShell);
            if (nPasses == 1)
            {
                pt.ft = 1.0;
                pt.ftSingle = 1.0;
                pt.ftShell = 1.0;
            }
            else
            {
                pt.ftSingle = temaFt(pt.p, pt.r);
                pt.ftShell = nShell == 1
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
    const double Q = 0.5 * (lo + hi);
    const Point fin = eval(Q);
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
