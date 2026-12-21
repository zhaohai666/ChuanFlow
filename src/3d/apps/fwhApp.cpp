// chflow-3d-fwh: far-field aeroacoustic analogy (5.559 / FWH).
//
// Ffowcs Williams-Hawkings equation on a stationary data surface, Farassat's
// Formulation 1A with M = 0:
//
//   4 pi p'(x,t) = d/dt  int_S [ rho0 v_n(tau) / r ] dS
//                + (1/c) d/dt int_S [ l_r(tau) / r ] dS
//                +        int_S [ l_r(tau) / r^2 ] dS,
//   tau = t - r/c,  r = |x - y|,  rhat = (x - y)/r,
//   l_r = p(tau) * (n . rhat).
//
// The surface S is a sphere of declared radius; its surface data are given as
// time tables of normal velocity (`radialVelocity`) and pressure (`pressure`),
// each shaped by an angular mode (0: uniform, 1: cos theta about +z). That is
// exactly the family the closed-form exterior spherical-wave solutions live
// in (l = 0 monopole, l = 1 dipole), so an independent checker can place the
// exact surface data of a harmonic wave on the sphere and compare the FWH
// prediction with the exact field at any exterior observer (the stationary
// FW-H form is the Kirchhoff representation identity there).
//
// The two surface terms are independent arms: omitting `pressure` leaves the
// thickness term (compact limit rho0/(4 pi r) dQ/dt), omitting
// `radialVelocity` leaves the loading term (compact limit Curle dipole
// (1/(4 pi c r)) d/dt int l_r dS). No term is silently zero-filled: a
// retarded time outside a table is a loud refusal.
//
// Output:  `FWH observer <o> t <t> p <p>` with 17 significant digits.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"

using namespace cf;

namespace
{

std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

void requireOnlyKeys(const Dictionary& d, const std::vector<std::string>& allowed,
                     const std::string& where)
{
    for (const std::string& k : d.keys())
    {
        bool ok = false;
        for (const std::string& a : allowed)
            if (k == a) { ok = true; break; }
        if (!ok)
            cfFatal(where + ": unknown key '" + k + "'");
    }
}

/// One surface-data table sampled on a strictly increasing time grid, shaped
/// by an angular mode. Linear interpolation between samples; querying outside
/// [t0, tN] is a refusal, not a zero-fill.
struct SurfaceTable
{
    int angularMode = 0;
    std::vector<double> time;
    std::vector<double> value;

    double at(double tau) const
    {
        if (tau < time.front() || tau > time.back())
        {
            std::ostringstream os;
            os << "fwh: retarded time " << std::setprecision(12) << tau
               << " lies outside the surface table ["
               << time.front() << ", " << time.back() << "]";
            cfFatal(os.str());
        }
        // upper_bound gives the first sample strictly above tau; the segment is
        // [i-1, i]. Clamp so tau == back() lands on the last segment.
        auto it = std::upper_bound(time.begin(), time.end(), tau);
        std::size_t hi = static_cast<std::size_t>(it - time.begin());
        if (hi == 0) hi = 1;
        if (hi >= time.size()) hi = time.size() - 1;
        const std::size_t lo = hi - 1;
        const double t0 = time[lo];
        const double t1 = time[hi];
        const double w = (tau - t0) / (t1 - t0);
        return value[lo] + w * (value[hi] - value[lo]);
    }
};

SurfaceTable readTable(const Dictionary& parent, const std::string& key)
{
    const std::string where = "fwh " + key;
    const Dictionary& d = parent.getDict(key);
    requireOnlyKeys(d, {"angularMode", "time", "value"}, where);
    SurfaceTable tab;
    if (!d.has("angularMode")) cfFatal(where + ": missing angularMode");
    const double m = d.getScalar("angularMode");
    if (!(m == 0.0 || m == 1.0))
        cfFatal(where + ": angularMode must be 0 (uniform) or 1 (cos theta)");
    tab.angularMode = static_cast<int>(m);
    if (!d.has("time") || !d.has("value"))
        cfFatal(where + ": needs both time and value tables");
    tab.time = d.getScalarList("time");
    tab.value = d.getScalarList("value");
    if (tab.time.size() < 2)
        cfFatal(where + ": time table needs at least two samples");
    if (tab.time.size() != tab.value.size())
        cfFatal(where + ": time and value tables have different sizes (" +
                std::to_string(tab.time.size()) + " vs " +
                std::to_string(tab.value.size()) + ")");
    for (std::size_t i = 0; i < tab.time.size(); ++i)
    {
        if (!std::isfinite(tab.time[i]) || !std::isfinite(tab.value[i]))
            cfFatal(where + ": non-finite table entry");
        if (i > 0 && !(tab.time[i] > tab.time[i - 1]))
            cfFatal(where + ": time table must be strictly increasing (index " +
                    std::to_string(i) + ")");
    }
    return tab;
}

struct Panel
{
    double y[3];
    double n[3];
    double dS;
};

} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-fwh <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("fwh"))
            cfFatal("fwhApp: needs an fwh{} declaration");
        const Dictionary& f = caseDict.getDict("fwh");
        requireOnlyKeys(f, {"radius", "nt", "nphi", "c", "rho0", "output",
                            "observers", "radialVelocity", "pressure"},
                        "fwh");

        for (const char* k : {"radius", "nt", "nphi", "c", "rho0", "output",
                              "observers"})
            if (!f.has(k))
                cfFatal(std::string("fwh: missing required key '") + k + "'");

        const double radius = f.getScalar("radius");
        if (!(radius > 0.0) || !std::isfinite(radius))
            cfFatal("fwh: radius must be positive and finite");
        const double ntD = f.getScalar("nt");
        const double nphiD = f.getScalar("nphi");
        if (!(ntD >= 2.0) || ntD != std::floor(ntD))
            cfFatal("fwh: nt must be an integer >= 2");
        if (!(nphiD >= 3.0) || nphiD != std::floor(nphiD))
            cfFatal("fwh: nphi must be an integer >= 3");
        const int nt = static_cast<int>(ntD);
        const int nphi = static_cast<int>(nphiD);
        const double c = f.getScalar("c");
        const double rho0 = f.getScalar("rho0");
        if (!(c > 0.0) || !std::isfinite(c))
            cfFatal("fwh: c must be positive and finite");
        if (!(rho0 > 0.0) || !std::isfinite(rho0))
            cfFatal("fwh: rho0 must be positive and finite");

        // Output time grid.
        const Dictionary& od = f.getDict("output");
        requireOnlyKeys(od, {"tStart", "tEnd", "dt"}, "fwh output");
        for (const char* k : {"tStart", "tEnd", "dt"})
            if (!od.has(k))
                cfFatal(std::string("fwh output: missing '") + k + "'");
        const double tStart = od.getScalar("tStart");
        const double tEnd = od.getScalar("tEnd");
        const double dto = od.getScalar("dt");
        if (!(dto > 0.0) || !std::isfinite(dto))
            cfFatal("fwh output: dt must be positive and finite");
        if (!(tEnd > tStart) || !std::isfinite(tStart) || !std::isfinite(tEnd))
            cfFatal("fwh output: tEnd must exceed tStart (finite)");
        const long nOut = static_cast<long>(std::floor((tEnd - tStart) / dto + 1e-9)) + 1;
        if (nOut < 5)
            cfFatal("fwh output: window has fewer than 5 samples");

        // Observers.
        const Dictionary& obd = f.getDict("observers");
        requireOnlyKeys(obd, {"positions"}, "fwh observers");
        if (!obd.has("positions"))
            cfFatal("fwh observers: missing positions");
        const std::vector<double> pos = obd.getScalarList("positions");
        if (pos.empty() || pos.size() % 3 != 0)
            cfFatal("fwh observers: positions must be a non-empty multiple of 3");
        const std::size_t nObs = pos.size() / 3;
        for (std::size_t i = 0; i < nObs; ++i)
        {
            const double x = pos[3 * i], y = pos[3 * i + 1], z = pos[3 * i + 2];
            const double d = std::sqrt(x * x + y * y + z * z);
            if (!std::isfinite(d) || !(d > radius))
                cfFatal("fwh observers: observer " + std::to_string(i) +
                        " lies inside the data sphere (|x| <= radius)");
        }

        // Surface data.
        const bool hasVel = f.has("radialVelocity");
        const bool hasPrs = f.has("pressure");
        if (!hasVel && !hasPrs)
            cfFatal("fwh: needs radialVelocity and/or pressure surface data");
        SurfaceTable vel, prs;
        if (hasVel) vel = readTable(f, "radialVelocity");
        if (hasPrs) prs = readTable(f, "pressure");

        // Panels: midpoint rule on the sphere, exact panel solid angle.
        std::vector<Panel> panels;
        panels.reserve(static_cast<std::size_t>(nt) * static_cast<std::size_t>(nphi));
        const double dth = M_PI / nt;
        const double dph = 2.0 * M_PI / nphi;
        for (int i = 0; i < nt; ++i)
        {
            const double th = (i + 0.5) * dth;
            const double st = std::sin(th), ct = std::cos(th);
            for (int j = 0; j < nphi; ++j)
            {
                const double ph = (j + 0.5) * dph;
                Panel p;
                p.n[0] = st * std::cos(ph);
                p.n[1] = st * std::sin(ph);
                p.n[2] = ct;
                for (int q = 0; q < 3; ++q) p.y[q] = radius * p.n[q];
                p.dS = radius * radius * st * dth * dph;
                panels.push_back(p);
            }
        }

        log::info("FWH surface: radius ", num(radius), " cells ", nt, " x ",
                  nphi, " panels ", panels.size(), " c ", num(c), " rho0 ",
                  num(rho0), " cfl ", num(c * dto / radius));

        const double inv4pi = 1.0 / (4.0 * M_PI);
        for (std::size_t o = 0; o < nObs; ++o)
        {
            const double xo[3] = {pos[3 * o], pos[3 * o + 1], pos[3 * o + 2]};
            std::vector<double> i1(static_cast<std::size_t>(nOut), 0.0);
            std::vector<double> i2(static_cast<std::size_t>(nOut), 0.0);
            std::vector<double> i3(static_cast<std::size_t>(nOut), 0.0);
            for (std::size_t pi = 0; pi < panels.size(); ++pi)
            {
                const Panel& pan = panels[pi];
                double dx[3];
                for (int q = 0; q < 3; ++q) dx[q] = xo[q] - pan.y[q];
                const double r = std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
                const double nr = (dx[0] * pan.n[0] + dx[1] * pan.n[1] + dx[2] * pan.n[2]) / r;
                const double shp = (hasVel && vel.angularMode == 1)
                                      ? (pan.n[2])
                                      : 1.0;
                const double shpL = (hasPrs && prs.angularMode == 1)
                                       ? (pan.n[2])
                                       : 1.0;
                const double retShift = r / c;
                for (long k = 0; k < nOut; ++k)
                {
                    const double tk = tStart + static_cast<double>(k) * dto;
                    const double tau = tk - retShift;
                    const std::size_t ku = static_cast<std::size_t>(k);
                    if (hasVel)
                        i1[ku] += rho0 * vel.at(tau) * shp / r * pan.dS;
                    if (hasPrs)
                    {
                        const double lp = prs.at(tau) * shpL * nr;
                        i2[ku] += lp / r * pan.dS;
                        i3[ku] += lp / (r * r) * pan.dS;
                    }
                }
            }

            // Time derivative of the retarded-time integrals: 4th-order central
            // where two neighbours exist on both sides, second-order one-sided
            // at the two ends of the window.
            for (long k = 0; k < nOut; ++k)
            {
                const std::size_t ku = static_cast<std::size_t>(k);
                double d1 = 0.0, d2 = 0.0;
                if (k >= 2 && k <= nOut - 3)
                {
                    d1 = (i1[ku - 2] - 8.0 * i1[ku - 1] + 8.0 * i1[ku + 1]
                          - i1[ku + 2]) / (12.0 * dto);
                    d2 = (i2[ku - 2] - 8.0 * i2[ku - 1] + 8.0 * i2[ku + 1]
                          - i2[ku + 2]) / (12.0 * dto);
                }
                else if (k == 0)
                {
                    d1 = (-3.0 * i1[0] + 4.0 * i1[1] - i1[2]) / (2.0 * dto);
                    d2 = (-3.0 * i2[0] + 4.0 * i2[1] - i2[2]) / (2.0 * dto);
                }
                else if (k == 1)
                {
                    d1 = (i1[2] - i1[0]) / (2.0 * dto);
                    d2 = (i2[2] - i2[0]) / (2.0 * dto);
                }
                else if (k == nOut - 1)
                {
                    d1 = (3.0 * i1[ku] - 4.0 * i1[ku - 1] + i1[ku - 2]) / (2.0 * dto);
                    d2 = (3.0 * i2[ku] - 4.0 * i2[ku - 1] + i2[ku - 2]) / (2.0 * dto);
                }
                else
                {
                    d1 = (i1[ku] - i1[ku - 2]) / (2.0 * dto);
                    d2 = (i2[ku] - i2[ku - 2]) / (2.0 * dto);
                }
                const double t = tStart + static_cast<double>(k) * dto;
                const double p = inv4pi * (d1 + d2 / c + i3[ku]);
                log::info("FWH observer ", o, " t ", num(t), " p ", num(p));
            }
        }
        log::info("FWH summary: observers ", nObs, " samples ", nOut);
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("fwhApp: ", e.what());
        return 1;
    }
}