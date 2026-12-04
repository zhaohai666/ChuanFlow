#include "cf/pvt/lbcViscosity.h"

#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Viscosity.h"

namespace cf::pvt
{

scalar lbcResidualViscosityCp(scalar rr, scalar xi)
{
    if (!(xi > 0.0)) cfFatal("pvt: lbcResidualViscosityCp needs a positive xi");
    if (!(rr >= 0.0))
        cfFatal("pvt: lbcResidualViscosityCp needs a non-negative reduced density");
    const scalar poly = 0.1023 + 0.023364 * rr + 0.058533 * rr * rr
                        - 0.040758 * rr * rr * rr
                        + 0.0093324 * rr * rr * rr * rr;
    return (std::pow(poly, 4.0) - 1.0e-4) / xi;
}

scalar lbcDiluteResidualCp(scalar xi)
{
    if (!(xi > 0.0)) cfFatal("pvt: lbcDiluteResidualCp needs a positive xi");
    return (0.1023 * 0.1023 * 0.1023 * 0.1023 - 1.0e-4) / xi;
}

scalar lbcViscosityCp(scalar mu0Cp, scalar rr, scalar xi)
{
    if (!(mu0Cp > 0.0))
        cfFatal("pvt: lbcViscosityCp needs a positive dilute-gas viscosity");
    return mu0Cp + lbcResidualViscosityCp(rr, xi);
}

scalar lbcViscosityPaS(scalar mu0Cp, scalar rr, scalar xi)
{
    return lbcViscosityCp(mu0Cp, rr, xi) * 1.0e-3; // cP -> Pa s
}

scalar lbcDiluteGasViscosityCp(scalar T, const std::vector<scalar>& zs,
                               const std::vector<scalar>& MWs,
                               const std::vector<scalar>& Tcs,
                               const std::vector<scalar>& Pcs)
{
    const std::size_t n = zs.size();
    if (n == 0 || MWs.size() != n || Tcs.size() != n || Pcs.size() != n)
        cfFatal("pvt: lbcDiluteGasViscosityCp component arrays disagree in length");
    if (!(T > 0.0)) cfFatal("pvt: lbcDiluteGasViscosityCp needs a positive temperature");
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(zs[i] > 0.0)) cfFatal("pvt: lbcDiluteGasViscosityCp fractions must be positive");
        if (!(MWs[i] > 0.0) || !(Tcs[i] > 0.0) || !(Pcs[i] > 0.0))
            cfFatal("pvt: lbcDiluteGasViscosityCp MW/Tc/Pc must be positive");
    }
    scalar num = 0, den = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar root = std::sqrt(MWs[i]);
        num += zs[i] * stielThodosViscosity(T, Tcs[i], Pcs[i], MWs[i]) * root;
        den += zs[i] * root;
    }
    return (num / den) * 1.0e3; // Pa s -> cP
}

} // namespace cf::pvt
