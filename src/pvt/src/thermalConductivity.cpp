#include "cf/pvt/ThermalConductivity.h"

#include <cmath>

#include "cf/common/Error.h"
#include "cf/pvt/Components.h" // kGasConstant

namespace cf::pvt
{

namespace
{
constexpr scalar kAtm = 101325.0; // Pa per atm
}

scalar thermalConductivityFromPr(scalar mu, scalar cp, scalar Pr)
{
    if (!(mu > 0) || !(cp > 0) || !(Pr > 0))
        cfFatal("pvt: thermalConductivityFromPr needs positive mu, cp and Pr");
    return mu * cp / Pr;
}

scalar stielThodosGasThermalConductivity(scalar T, scalar Tc, scalar Pc,
                                         scalar MW, scalar c, scalar m)
{
    if (!(T > 0.0) || !(Tc > 0.0) || !(Pc > 0.0) || !(MW > 0.0)
        || !(c > 0.0) || !(m > 0.0))
        cfFatal("pvt: stielThodosGasThermalConductivity needs positive"
                " T, Tc, Pc, MW, c and m");
    const scalar Tr = T / Tc;
    const scalar xi = 210.0 * std::pow(Tc, 1.0 / 6.0)
                      / (std::sqrt(MW) * std::pow(Pc / kAtm, 2.0 / 3.0));
    return c * std::pow(Tr, m) / xi;
}

scalar euckenThermalConductivity(scalar mu, scalar cp, scalar molarMass)
{
    if (!(mu > 0.0) || !(cp > 0.0) || !(molarMass > 0.0))
        cfFatal("pvt: euckenThermalConductivity needs positive"
                " mu, cp and molarMass");
    return mu * (cp + 1.25 * kGasConstant / molarMass);
}

scalar modifiedEuckenThermalConductivity(scalar mu, scalar cvm, scalar MWgPerMol)
{
    if (!(mu > 0.0) || !(cvm > 0.0) || !(MWgPerMol > 0.0))
        cfFatal("pvt: modifiedEuckenThermalConductivity needs positive"
                " mu, cvm and MW");
    return (1.32 + 1.77 * kGasConstant / cvm) * mu * cvm
           / (MWgPerMol * 1.0e-3);
}

} // namespace cf::pvt
