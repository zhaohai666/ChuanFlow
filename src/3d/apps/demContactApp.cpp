// chflow-3d-dem (5.594 DEMCONTACT): two-sphere normal contact (Kelvin-Voigt
// spring-dashpot DEM) with restitution-calibrated damping (P1-11 DEM subitem).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"

using namespace cf;

namespace
{
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-dem <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("dem"))
            cfFatal("demContactApp: needs a dem{} declaration");
        const Dictionary& d = caseDict.getDict("dem");
        for (const auto& key : d.keys())
            if (key != "radius" && key != "density" && key != "stiffness"
                && key != "restitution" && key != "v0" && key != "dt"
                && key != "steps" && key != "gap")
                cfFatal("dem: unknown key '" + key + "'");
        auto need = [&](const char* k) {
            if (!d.has(k)) cfFatal(std::string("dem: needs ") + k);
            return d.getScalar(k);
        };
        const double R = need("radius");
        const double rho = need("density");
        const double k = need("stiffness");
        const double e = need("restitution");
        const double v0 = need("v0");
        const double dt = need("dt");
        const double stepsF = d.has("steps") ? d.getScalar("steps") : 4000;
        const double gapF = d.has("gap") ? d.getScalar("gap") : 0.5;
        if (!(R > 0) || !std::isfinite(R)) cfFatal("dem: radius must be > 0");
        if (!(rho > 0) || !std::isfinite(rho)) cfFatal("dem: density must be > 0");
        if (!(k > 0) || !std::isfinite(k)) cfFatal("dem: stiffness must be > 0");
        if (!(e > 0 && e <= 1.0) || !std::isfinite(e))
            cfFatal("dem: restitution must be in (0,1]");
        if (!(v0 > 0) || !std::isfinite(v0)) cfFatal("dem: v0 must be > 0");
        if (!(dt > 0) || !std::isfinite(dt)) cfFatal("dem: dt must be > 0");
        if (!std::isfinite(stepsF) || stepsF != std::floor(stepsF) || stepsF < 1
            || stepsF > 1e8)
            cfFatal("dem: steps must be a positive integer");
        if (!(gapF >= 0) || !std::isfinite(gapF))
            cfFatal("dem: gap must be >= 0");
        const int steps = static_cast<int>(stepsF);
        const double gap = gapF * R; // initial surface gap

        const double PI = 3.14159265358979323846;
        const double mass = 4.0 / 3.0 * PI * R * R * R * rho;
        const double mStar = 0.5 * mass; // two equal spheres
        const double zeta = -std::log(e) / std::sqrt(PI * PI + std::log(e) * std::log(e));
        const double omega0 = std::sqrt(k / mStar);
        const double omegaD = omega0 * std::sqrt(1.0 - zeta * zeta);
        const double gamma = 2.0 * zeta * std::sqrt(k * mStar);

        // x1 = -s/2, x2 = +s/2, s' = 2 v; reduce to relative coordinate s.
        double s = 2.0 * R + gap;
        double v = -2.0 * v0; // ds/dt
        double maxOverlap = 0.0, contactTime = 0.0;
        const double energy0 = mass * v0 * v0; // 2 * 0.5 m v0^2
        for (int n = 0; n < steps; ++n)
        {
            auto accel = [&](double ss, double vv) {
                const double delta = 2.0 * R - ss;
                if (delta <= 0.0) return 0.0;
                // Kelvin-Voigt spring-dashpot, bidirectional during contact
                // (matches the restitution calibration e=exp(-zeta*pi/sqrt(1-zeta^2)))
                const double F = k * delta + gamma * (-vv);
                return F / mStar; // s'' = F / m*
            };
            // velocity Verlet
            const double a1 = accel(s, v);
            const double sNew = s + v * dt + 0.5 * a1 * dt * dt;
            const double vHalf = v + 0.5 * a1 * dt;
            const double a2 = accel(sNew, vHalf);
            const double vNew = vHalf + 0.5 * a2 * dt;
            s = sNew;
            v = vNew;
            const double overlap = std::max(0.0, 2.0 * R - s);
            if (overlap > 0.0)
            {
                maxOverlap = std::max(maxOverlap, overlap);
                contactTime += dt;
            }
        }
        const double v1Post = -0.5 * v, v2Post = 0.5 * v;
        // after both spheres separate: sphere 1 moves left? initial v1=+v0,
        // v2=-v0 (approaching), so post-collision expectation v1=-e*v0.
        // Our reduced v = v2-v1 starts at -2v0; after bounce v=+2e v0.
        const double restitution = -v1Post / v0;
        const double momentumFinal = mass * (v1Post + v2Post);
        const double energyFinal = mass * v1Post * v1Post;
        log::info("dem: radius ", num(R), " density ", num(rho), " mass ", num(mass),
                  " reducedMass ", num(mStar), " stiffness ", num(k), " gamma ",
                  num(gamma), " zeta ", num(zeta), " omega0 ", num(omega0),
                  " omegaD ", num(omegaD));
        log::info("dem: maxOverlap ", num(maxOverlap), " contactTime ", num(contactTime),
                  " v1Post ", num(v1Post), " v2Post ", num(v2Post), " restitution ",
                  num(restitution), " momentumFinal ", num(momentumFinal),
                  " energyRatio ", num(energyFinal / std::max(energy0, 1e-300)),
                  " stepsDone ", steps);
        return 0;
    }
    catch (const std::exception& ex)
    {
        std::cerr << "dem failed: " << ex.what() << "\n";
        return 1;
    }
}
