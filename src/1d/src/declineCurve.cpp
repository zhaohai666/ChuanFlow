#include "cf/1d/DeclineCurve.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

double initialEffective(double b, double di, double period)
{
    // De = 1 - (1 + b Di P)^(-1/b); exponential limit 1 - exp(-Di P).
    if (b == 0.0) return -std::expm1(-di * period);
    return -std::expm1(-std::log1p(b * di * period) / b);
}

double nominalFromEffective(double b, double de, double period)
{
    // Di = ((1 - De)^(-b) - 1)/(b P); exponential limit -ln(1 - De)/P.
    if (b == 0.0) return -std::log1p(-de) / period;
    return std::expm1(-b * std::log1p(-de)) / (b * period);
}

double timeForRate(double qi, double b, double di, double q)
{
    // t at which the Arps arm reaches q: ((qi/q)^b - 1)/(b Di).
    if (b == 0.0) return std::log(qi / q) / di;
    return std::expm1(b * std::log(qi / q)) / (b * di);
}

} // namespace

double arpsRate(double qi, double b, double di, double t)
{
    if (b == 0.0) return qi * std::exp(-di * t);
    return qi * std::exp(-std::log1p(b * di * t) / b);
}

double arpsCumulative(double qi, double b, double di, double t)
{
    if (b == 0.0) return qi * (-std::expm1(-di * t)) / di;
    if (b == 1.0) return qi / di * std::log1p(di * t);
    const double logRatio = -std::log1p(b * di * t) / b; // ln(q/qi)
    return qi / ((1.0 - b) * di) * (-std::expm1((1.0 - b) * logRatio));
}

double arpsDecline(double qi, double b, double di, double t)
{
    if (b == 0.0) return di;
    (void)qi;
    return di / (1.0 + b * di * t);
}

ArpsDeclineSolution arpsDeclineSolve(const ArpsForecast& f)
{
    if (!std::isfinite(f.qi) || !(f.qi > 0.0))
        cfFatal("decline: qi must be positive and finite");
    if (!std::isfinite(f.b) || f.b < 0.0)
        cfFatal("decline: b must be non-negative and finite");
    if (f.hasDi == f.hasDe)
        cfFatal("decline: declare exactly one of di (nominal) or de "
                "(effective)");
    double di = 0.0;
    if (f.hasDi)
    {
        if (!std::isfinite(f.di) || !(f.di > 0.0))
            cfFatal("decline: di must be positive and finite");
        di = f.di;
    }
    else
    {
        if (!std::isfinite(f.de) || !(f.de > 0.0) || !(f.de < 1.0))
            cfFatal("decline: de must sit strictly between 0 and 1");
        if (!std::isfinite(f.period) || !(f.period > 0.0))
            cfFatal("decline: de requires a positive finite period");
        di = nominalFromEffective(f.b, f.de, f.period);
    }
    if (f.period < 0.0 || !std::isfinite(f.period))
        cfFatal("decline: period must be non-negative and finite");
    bool terminalActive = false;
    if (f.hasDmin)
    {
        if (!std::isfinite(f.dmin) || f.dmin < 0.0)
            cfFatal("decline: dmin must be non-negative and finite");
        if (f.dmin > 0.0)
        {
            if (!(f.dmin < di))
                cfFatal("decline: dmin must sit below di");
            terminalActive = f.b > 0.0;
        }
    }
    if (f.hasLimit)
    {
        if (!std::isfinite(f.qLimit) || !(f.qLimit > 0.0))
            cfFatal("decline: qLimit must be positive and finite");
        if (!(f.qLimit < f.qi))
            cfFatal("decline: qLimit must sit below qi");
    }
    for (double t : f.times)
        if (!std::isfinite(t) || t < 0.0)
            cfFatal("decline: times must be non-negative and finite");

    ArpsDeclineSolution s;
    s.type = f.b == 0.0 ? "exponential"
                        : (f.b == 1.0 ? "harmonic" : "hyperbolic");
    s.qi = f.qi;
    s.b = f.b;
    s.di = di;
    s.period = f.period;
    s.de = f.hasDe ? f.de : 0.0;
    s.initialEffective =
        f.period > 0.0 ? initialEffective(f.b, di, f.period) : 0.0;
    s.dmin = f.hasDmin ? f.dmin : 0.0;
    s.qLimit = f.hasLimit ? f.qLimit : 0.0;

    if (terminalActive)
    {
        s.terminalActive = true;
        s.tSwitch = (di / f.dmin - 1.0) / (f.b * di);
        s.qSwitch = arpsRate(f.qi, f.b, di, s.tSwitch);
        s.npSwitch = arpsCumulative(f.qi, f.b, di, s.tSwitch);
        s.ultimateFinite = true;
        s.ultimate = s.npSwitch + s.qSwitch / f.dmin;
    }
    else if (f.b < 1.0)
    {
        s.ultimateFinite = true;
        s.ultimate = f.qi / ((1.0 - f.b) * di);
    }
    else
    {
        s.ultimateFinite = false;
        s.ultimate = 0.0;
    }

    if (f.hasLimit)
    {
        s.limitOn = true;
        if (s.terminalActive && f.qLimit < s.qSwitch)
        {
            s.tLimit = s.tSwitch + std::log(s.qSwitch / f.qLimit) / f.dmin;
            s.npLimit =
                s.npSwitch + (s.qSwitch - f.qLimit) / f.dmin;
        }
        else
        {
            s.tLimit = timeForRate(f.qi, f.b, di, f.qLimit);
            s.npLimit = arpsCumulative(f.qi, f.b, di, s.tLimit);
        }
    }

    s.points.reserve(f.times.size());
    for (double t : f.times)
    {
        ArpsForecastPoint p;
        p.t = t;
        if (s.terminalActive && t > s.tSwitch)
        {
            p.rate = s.qSwitch * std::exp(-f.dmin * (t - s.tSwitch));
            p.cumulative = s.npSwitch + (s.qSwitch - p.rate) / f.dmin;
            p.decline = f.dmin;
        }
        else
        {
            p.rate = arpsRate(f.qi, f.b, di, t);
            p.cumulative = arpsCumulative(f.qi, f.b, di, t);
            p.decline = arpsDecline(f.qi, f.b, di, t);
        }
        s.points.push_back(p);
    }
    return s;
}

} // namespace cf
