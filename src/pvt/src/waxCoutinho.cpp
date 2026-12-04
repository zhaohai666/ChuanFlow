#include "cf/pvt/WaxCoutinho.h"

#include <cmath>

#include "cf/common/Error.h"

namespace cf::pvt
{

scalar coutinhoWaxSaturationMoleFraction(scalar T, scalar Tf, scalar dHf,
                                         scalar deltaWax, scalar deltaOil,
                                         scalar vWax)
{
    if (!(T > 0) || !(Tf > 0))
        cfFatal("pvt: coutinhoWaxSaturationMoleFraction needs positive T"
                " and Tf");
    if (!(vWax > 0))
        cfFatal("pvt: coutinhoWaxSaturationMoleFraction needs a positive"
                " wax molar volume");
    if (!(deltaWax >= 0) || !(deltaOil >= 0))
        cfFatal("pvt: coutinhoWaxSaturationMoleFraction needs non-negative"
                " solubility parameters");
    // ln x_sat = ln x_ideal - ln gamma_wax, both arms evaluated in the log
    // before the single exp so the closed form is reproduced bit-for-bit
    // (a checker using math.exp of the same log agrees to the report
    // floor). With deltaWax == deltaOil the mismatch term is exactly zero
    // and the result is exp(lnXsat) - the ideal van't Hoff value, bit for
    // bit.
    const scalar lnXsat = -(dHf / kGasConstant) * (1.0 / T - 1.0 / Tf);
    const scalar d = deltaWax - deltaOil;
    const scalar lnGamma = vWax * d * d / (kGasConstant * T);
    return std::exp(lnXsat - lnGamma);
}

} // namespace cf::pvt
