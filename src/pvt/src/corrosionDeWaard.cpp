#include "cf/pvt/CorrosionDeWaard.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf::pvt
{

scalar deWaardCo2CorrosionRate(scalar T, scalar pCo2Pa)
{
    if (!(T > 0.0))
        cfFatal("pvt: deWaardCo2CorrosionRate needs a positive temperature (K)");
    if (!(pCo2Pa > 0.0))
        cfFatal("pvt: deWaardCo2CorrosionRate needs a positive CO2 partial pressure");
    const scalar pBar = pCo2Pa / 1.0e5;
    const scalar log10V = 7.28 - 1720.0 / T + 0.62 * std::log10(pBar);
    return std::pow(10.0, log10V);
}

scalar deWaardCo2CorrosionRate(scalar T, scalar pCo2Pa, scalar velocity,
                               scalar velExponent, scalar velRef)
{
    if (!(velocity > 0.0) || !(velRef > 0.0))
        cfFatal("pvt: deWaard velocity correction needs positive velocity and velRef");
    if (!(velExponent >= 0.0))
        cfFatal("pvt: deWaard velocity correction exponent must be non-negative");
    const scalar v = deWaardCo2CorrosionRate(T, pCo2Pa);
    if (velExponent == 0.0) return v;
    const scalar log10V = std::log10(v) + velExponent * std::log10(velocity / velRef);
    return std::pow(10.0, log10V);
}

} // namespace cf::pvt
