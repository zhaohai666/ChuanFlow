#include "cf/1d/GravelPack.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf
{

GravelPackSolution gravelPackSolve(const GravelPack& c)
{
    if (!(c.particleDiameter > 0.0) || !std::isfinite(c.particleDiameter))
        cfFatal("gravelPack: particleDiameter must be positive");
    if (!(c.voidage > 0.0 && c.voidage < 1.0) || !std::isfinite(c.voidage))
        cfFatal("gravelPack: voidage must lie in (0, 1)");
    if (!(c.viscosity > 0.0) || !std::isfinite(c.viscosity))
        cfFatal("gravelPack: viscosity must be positive");
    if (!(c.density > 0.0) || !std::isfinite(c.density))
        cfFatal("gravelPack: density must be positive");
    if (!(c.rate >= 0.0) || !std::isfinite(c.rate))
        cfFatal("gravelPack: rate must be non-negative");

    const bool radial = c.geometry == "radial";
    const bool linear = c.geometry == "linear";
    if (!radial && !linear)
        cfFatal("gravelPack: geometry must be radial or linear (got '"
                + c.geometry + "')");
    if (radial)
    {
        if (!(c.innerRadius > 0.0) || !std::isfinite(c.innerRadius))
            cfFatal("gravelPack: radial geometry needs innerRadius > 0");
        if (!(c.outerRadius > c.innerRadius)
            || !std::isfinite(c.outerRadius))
            cfFatal("gravelPack: radial geometry needs outerRadius >"
                    " innerRadius");
        if (!(c.height > 0.0) || !std::isfinite(c.height))
            cfFatal("gravelPack: radial geometry needs height > 0");
        if (c.length != 0.0 || c.area != 0.0)
            cfFatal("gravelPack: radial geometry takes no length or area");
    }
    else
    {
        if (!(c.length > 0.0) || !std::isfinite(c.length))
            cfFatal("gravelPack: linear geometry needs length > 0");
        if (!(c.area > 0.0) || !std::isfinite(c.area))
            cfFatal("gravelPack: linear geometry needs area > 0");
        if (c.innerRadius != 0.0 || c.outerRadius != 0.0
            || c.height != 0.0)
            cfFatal("gravelPack: linear geometry takes no innerRadius,"
                    " outerRadius or height");
    }

    const double dp = c.particleDiameter;
    const double eps = c.voidage;
    const double one = 1.0 - eps;
    const double eps3 = eps * eps * eps;
    const double dp2 = dp * dp;

    GravelPackSolution s;
    s.geometry = c.geometry;
    s.kKozeny = dp2 * eps3 / (180.0 * one * one);
    s.kErgun = dp2 * eps3 / (150.0 * one * one);
    s.beta = 1.75 * one / (eps3 * dp);
    // Ergun coefficients: dp/dx = A1 v + A2 v^2
    const double a1 = 150.0 * c.viscosity * one * one / (eps3 * dp2);
    const double a2 = 1.75 * c.density * one / (eps3 * dp);
    const double q = c.rate;
    if (linear)
    {
        const double v = q / c.area;
        s.dpVisc = a1 * v * c.length;
        s.dpInert = a2 * v * v * c.length;
        s.velocity = v;
    }
    else
    {
        const double twoPiH = 2.0 * M_PI * c.height;
        const double vIn = q / (twoPiH * c.innerRadius);
        s.dpVisc = a1 * (q / twoPiH) * std::log(c.outerRadius / c.innerRadius);
        s.dpInert = a2 * (q / twoPiH) * (q / twoPiH)
                  * (1.0 / c.innerRadius - 1.0 / c.outerRadius);
        s.velocity = vIn;
    }
    s.reynolds = c.density * s.velocity * dp / c.viscosity;
    s.dp = s.dpVisc + s.dpInert;
    return s;
}

} // namespace cf
