// chflow-3d-moving-source (5.604 MOVINGMONO): moving compact monopole with
// retarded-time Doppler factor and acceleration term (P1-18 moving surface).
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"

using namespace cf;

namespace
{
constexpr double kPi = 3.14159265358979323846;
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
struct State
{
    std::array<double, 3> x{0, 0, 0}, v{0, 0, 0}, a{0, 0, 0};
};
double dot(const std::array<double, 3>& p, const std::array<double, 3>& q)
{
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
}
double norm(const std::array<double, 3>& p)
{
    return std::sqrt(dot(p, p));
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-moving-source <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("movingSource"))
            cfFatal("movingSource: needs a movingSource{} declaration");
        const Dictionary& d = caseDict.getDict("movingSource");
        for (const auto& key : d.keys())
            if (key != "rho" && key != "c" && key != "frequency" && key != "amplitude"
                && key != "motion" && key != "speed" && key != "radius" && key != "observer" && key != "t")
                cfFatal("movingSource: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("movingSource: needs ") + k);
            return d.getScalar(k);
        };
        const double rho = need("rho"), c = need("c");
        const double freq = need("frequency"), amp = need("amplitude");
        const double speed = need("speed"), tObs = need("t");
        if (!d.has("observer"))
            cfFatal("movingSource: needs observer (x y z)");
        const std::vector<double> obsList = d.getScalarList("observer");
        if (obsList.size() != 3)
            cfFatal("movingSource: observer must have exactly three components");
        const std::array<double, 3> obs{obsList[0], obsList[1], obsList[2]};
        const std::string motion = d.getWordOr("motion", "static");
        if (motion != "static" && motion != "linear" && motion != "circular")
            cfFatal("movingSource: motion must be static, linear or circular");
        if (!(rho > 0) || !(c > 0) || !(freq > 0) || !(amp > 0)
            || !std::isfinite(rho + c + freq + amp + speed + tObs)
            || !std::isfinite(obs[0] + obs[1] + obs[2]))
            cfFatal("movingSource: rho/c/frequency/amplitude must be > 0 and inputs finite");
        if (speed < 0)
            cfFatal("movingSource: speed must be >= 0");
        double radius = 0.0;
        if (motion == "circular")
        {
            if (!d.has("radius"))
                cfFatal("movingSource: circular motion needs radius");
            radius = d.getScalar("radius");
            if (!(radius > 0) || !std::isfinite(radius))
                cfFatal("movingSource: radius must be > 0");
        }
        if (motion == "static" && speed != 0.0)
            cfFatal("movingSource: static motion requires speed 0");
        if (motion != "static" && !(speed > 0))
            cfFatal("movingSource: linear/circular motion requires speed > 0");
        if (speed >= c)
            cfFatal("movingSource: speed must be below sound speed c");
        const double omegaRot = (motion == "circular") ? speed / radius : 0.0;

        auto stateAt = [&](double tau) {
            State s;
            if (motion == "static")
            {
                s.x = {0, 0, 0};
            }
            else if (motion == "linear")
            {
                s.x = {speed * tau, 0, 0};
                s.v = {speed, 0, 0};
            }
            else
            {
                const double th = omegaRot * tau;
                s.x = {radius * std::cos(th), radius * std::sin(th), 0};
                s.v = {-speed * std::sin(th), speed * std::cos(th), 0};
                s.a = {-omegaRot * omegaRot * s.x[0], -omegaRot * omegaRot * s.x[1], 0};
            }
            return s;
        };

        double te = tObs;
        double teRes = 1e300, R = 0.0, Mr = 0.0, mSq = 0.0, mdotR = 0.0;
        State se;
        for (int it = 0; it < 80; ++it)
        {
            se = stateAt(te);
            std::array<double, 3> dx{obs[0] - se.x[0], obs[1] - se.x[1], obs[2] - se.x[2]};
            R = norm(dx);
            if (!(R > 1e-12 * radius))
                cfFatal("movingSource: observer collides with source at retarded time");
            std::array<double, 3> n{dx[0] / R, dx[1] / R, dx[2] / R};
            Mr = dot(se.v, n) / c;
            if (!(std::abs(1.0 - Mr) > 1e-9))
                cfFatal("movingSource: sonic retarded factor (1-Mr) is singular");
            const double g = te + R / c - tObs;
            teRes = g;
            if (std::abs(g) < 1e-13 * (1.0 + std::abs(tObs)))
                break;
            te -= g / (1.0 - Mr);
        }
        se = stateAt(te);
        std::array<double, 3> dx{obs[0] - se.x[0], obs[1] - se.x[1], obs[2] - se.x[2]};
        R = norm(dx);
        if (!(R > 1e-12 * radius))
            cfFatal("movingSource: observer collides with source at retarded time");
        std::array<double, 3> n{dx[0] / R, dx[1] / R, dx[2] / R};
        Mr = dot(se.v, n) / c;
        const double mSqV = dot(se.v, se.v) / (c * c);
        mdotR = dot(se.a, n) / c - c * (mSqV - Mr * Mr) / R;
        const double om = 2.0 * kPi * freq;
        const double Q = amp * std::sin(om * te);
        const double dQ = amp * om * std::cos(om * te);
        const double denom = 1.0 - Mr;
        const double p = rho / (4.0 * kPi)
                         * (dQ / (R * denom * denom)
                            + Q * (c * Mr / (R * R * denom * denom)
                                   + mdotR / (R * denom * denom * denom)));
        const double retRes = te + R / c - tObs;
        std::cout << "movingSource: rho " << num(rho) << " c " << num(c) << " frequency " << num(freq)
                  << " amplitude " << num(amp) << " motion " << motion << " speed " << num(speed)
                  << " radius " << num(radius) << " observer (" << num(obs[0]) << " " << num(obs[1])
                  << " " << num(obs[2]) << ") t " << num(tObs) << "\n";
        std::cout << "movingSource: te " << num(te) << " R " << num(R) << " Mr " << num(Mr)
                  << " MdotR " << num(mdotR) << " Q " << num(Q) << " dQdt " << num(dQ)
                  << " doppler " << num(1.0 / denom) << "\n";
        std::cout << "movingSource: p " << num(p) << " retardedResidual " << num(retRes)
                  << " newtonResidual " << num(teRes) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "movingSource fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
