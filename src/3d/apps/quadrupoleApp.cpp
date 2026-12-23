// chflow-3d-quadrupole (5.601 QUADRUPOLE): far-field compact Lighthill
// quadrupole point source with retarded-time second derivative.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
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

struct Table
{
    bool present = false;
    std::vector<double> time, value;
    double at(double tau) const
    {
        if (tau < time.front() || tau > time.back())
        {
            std::ostringstream os;
            os << "quadrupole: retarded time " << std::setprecision(12) << tau
               << " lies outside the source table [" << time.front() << ", "
               << time.back() << "]";
            cfFatal(os.str());
        }
        // 4-point Lagrange cubic interpolation on the bracketing stencil
        // (smooth slope, avoids piecewise-linear second-derivative noise).
        const std::size_t n = time.size();
        auto it = std::upper_bound(time.begin(), time.end(), tau);
        std::size_t hi = static_cast<std::size_t>(it - time.begin());
        if (hi == 0) hi = 1;
        if (hi >= n) hi = n - 1;
        std::size_t i0 = hi >= 2 ? hi - 2 : 0;
        if (i0 + 4 > n) i0 = n - 4;
        double v = 0.0;
        for (std::size_t a = i0; a < i0 + 4; ++a)
        {
            double l = 1.0;
            for (std::size_t b = i0; b < i0 + 4; ++b)
                if (b != a)
                    l *= (tau - time[b]) / (time[a] - time[b]);
            v += l * value[a];
        }
        return v;
    }
};

Table readTable(const Dictionary& parent, const std::string& key)
{
    Table t;
    if (!parent.has(key)) return t;
    const std::string where = "quadrupole " + key;
    const Dictionary& d = parent.getDict(key);
    requireOnlyKeys(d, {"time", "value"}, where);
    if (!d.has("time") || !d.has("value"))
        cfFatal(where + ": needs both time and value tables");
    t.time = d.getScalarList("time");
    t.value = d.getScalarList("value");
    if (t.time.size() < 3)
        cfFatal(where + ": time table needs at least three samples");
    if (t.time.size() != t.value.size())
        cfFatal(where + ": time and value tables have different sizes");
    for (std::size_t i = 0; i < t.time.size(); ++i)
    {
        if (!std::isfinite(t.time[i]) || !std::isfinite(t.value[i]))
            cfFatal(where + ": non-finite table entry");
        if (i > 0 && !(t.time[i] > t.time[i - 1]))
            cfFatal(where + ": time table must be strictly increasing");
    }
    t.present = true;
    return t;
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-quadrupole <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("quadrupole"))
            cfFatal("quadrupole: needs a quadrupole{} declaration");
        const Dictionary& q = caseDict.getDict("quadrupole");
        requireOnlyKeys(q, {"c", "output", "observers", "qxx", "qyy", "qzz",
                            "qxy", "qxz", "qyz"}, "quadrupole");
        if (!q.has("c")) cfFatal("quadrupole: missing 'c'");
        const double c = q.getScalar("c");
        if (!(c > 0.0) || !std::isfinite(c))
            cfFatal("quadrupole: c must be positive and finite");

        const Dictionary& od = q.getDict("output");
        requireOnlyKeys(od, {"tStart", "tEnd", "dt"}, "quadrupole output");
        for (const char* k : {"tStart", "tEnd", "dt"})
            if (!od.has(k))
                cfFatal(std::string("quadrupole output: missing '") + k + "'");
        const double tStart = od.getScalar("tStart"), tEnd = od.getScalar("tEnd");
        const double dto = od.getScalar("dt");
        if (!std::isfinite(tStart) || !std::isfinite(tEnd) || !(dto > 0) || !std::isfinite(dto))
            cfFatal("quadrupole output: tStart/tEnd must be finite and dt > 0");
        if (!(tEnd > tStart))
            cfFatal("quadrupole output: tEnd must exceed tStart");
        const long nOut = static_cast<long>(std::floor((tEnd - tStart) / dto + 1e-9)) + 1;
        if (nOut < 5)
            cfFatal("quadrupole output: window has fewer than 5 samples");

        const Dictionary& obd = q.getDict("observers");
        requireOnlyKeys(obd, {"positions"}, "quadrupole observers");
        if (!obd.has("positions")) cfFatal("quadrupole observers: missing positions");
        const std::vector<double> pos = obd.getScalarList("positions");
        if (pos.empty() || pos.size() % 3 != 0)
            cfFatal("quadrupole observers: positions must be a non-empty multiple of 3");
        const std::size_t nObs = pos.size() / 3;
        for (std::size_t i = 0; i < nObs; ++i)
        {
            const double d = std::sqrt(pos[3*i]*pos[3*i] + pos[3*i+1]*pos[3*i+1] + pos[3*i+2]*pos[3*i+2]);
            if (!std::isfinite(d) || !(d > 0))
                cfFatal("quadrupole observers: observer " + std::to_string(i) + " at the origin");
        }

        const Table qxx = readTable(q, "qxx"), qyy = readTable(q, "qyy");
        const Table qzz = readTable(q, "qzz"), qxy = readTable(q, "qxy");
        const Table qxz = readTable(q, "qxz"), qyz = readTable(q, "qyz");
        if (!qxx.present && !qyy.present && !qzz.present
            && !qxy.present && !qxz.present && !qyz.present)
            cfFatal("quadrupole: needs at least one of qxx/qyy/qzz/qxy/qxz/qyz");

        const double inv4piC2 = 1.0 / (4.0 * M_PI * c * c);
        for (std::size_t o = 0; o < nObs; ++o)
        {
            const double xo[3] = {pos[3*o], pos[3*o+1], pos[3*o+2]};
            const double r = std::sqrt(xo[0]*xo[0] + xo[1]*xo[1] + xo[2]*xo[2]);
            const double rx = xo[0] / r, ry = xo[1] / r, rz = xo[2] / r;
            // Contracted directivity weights including symmetric off-diagonal terms.
            const double wx[4] = {rx*rx, ry*ry, rz*rz, 2.0*rx*ry};
            const double wy[2] = {2.0*rx*rz, 2.0*ry*rz};
            std::vector<double> comp(static_cast<std::size_t>(nOut), 0.0);
            for (long k = 0; k < nOut; ++k)
            {
                const double tau = tStart + static_cast<double>(k) * dto - r / c;
                double v = 0.0;
                if (qxx.present) v += wx[0] * qxx.at(tau);
                if (qyy.present) v += wx[1] * qyy.at(tau);
                if (qzz.present) v += wx[2] * qzz.at(tau);
                if (qxy.present) v += wx[3] * qxy.at(tau);
                if (qxz.present) v += wy[0] * qxz.at(tau);
                if (qyz.present) v += wy[1] * qyz.at(tau);
                comp[static_cast<std::size_t>(k)] = v;
            }
            for (long k = 0; k < nOut; ++k)
            {
                const std::size_t ku = static_cast<std::size_t>(k);
                double d2 = 0.0;
                if (k >= 2 && k <= nOut - 3)
                    d2 = (-comp[ku-2] + 16.0*comp[ku-1] - 30.0*comp[ku]
                          + 16.0*comp[ku+1] - comp[ku+2]) / (12.0 * dto * dto);
                else if (k == 0)
                    d2 = (2.0*comp[0] - 5.0*comp[1] + 4.0*comp[2] - comp[3]) / (dto * dto);
                else if (k == 1)
                    d2 = (comp[0] - 2.0*comp[1] + comp[2]) / (dto * dto);
                else if (k == nOut - 1)
                    d2 = (2.0*comp[ku] - 5.0*comp[ku-1] + 4.0*comp[ku-2] - comp[ku-3]) / (dto * dto);
                else
                    d2 = (comp[ku-1] - 2.0*comp[ku] + comp[ku+1]) / (dto * dto);
                const double t = tStart + static_cast<double>(k) * dto;
                const double p = inv4piC2 / r * d2;
                log::info("quadrupole observer ", o, " t ", num(t), " p ", num(p));
            }
        }
        log::info("quadrupole summary: observers ", nObs, " samples ", nOut);
        return 0;
    }
    catch (const std::exception& e)
    {
        log::error("quadrupole: ", e.what());
        return 1;
    }
}
