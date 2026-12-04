#include "cf/pvt/SurfaceTension.h"

#include "cf/common/Error.h"

namespace cf::pvt
{

scalar weinaugKatzSurfaceTension(const std::vector<scalar>& parachors,
                                 scalar Vml, scalar Vmg,
                                 const std::vector<scalar>& xs,
                                 const std::vector<scalar>& ys)
{
    const std::size_t n = parachors.size();
    if (n == 0 || xs.size() != n || ys.size() != n)
        cfFatal("pvt: weinaugKatz parachor/composition arrays disagree in length");
    if (!(Vml > 0.0) || !(Vmg > 0.0))
        cfFatal("pvt: weinaugKatz needs positive phase molar volumes");

    const scalar rhoL = 1.0 / Vml;
    const scalar rhoV = 1.0 / Vmg;
    scalar tot = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        tot += parachors[i] * (xs[i] * rhoL - ys[i] * rhoV);
    tot *= tot;
    tot *= tot; // fourth power
    return tot;
}

scalar weinaugKatzSurfaceTension(const Mixture& mix, scalar T, scalar p,
                                 const std::vector<scalar>& parachors)
{
    if (parachors.size() != mix.size())
        cfFatal("pvt: weinaugKatz needs one parachor per component");
    const FlashResult r = tpFlash(mix, T, p);
    if (r.singlePhase) return 0.0;
    if (!(r.liquidMassDensity > 0.0) || !(r.vapourMassDensity > 0.0)) return 0.0;
    const scalar Vml = r.liquidMolarMass / r.liquidMassDensity;
    const scalar Vmg = r.vapourMolarMass / r.vapourMassDensity;
    return weinaugKatzSurfaceTension(parachors, Vml, Vmg,
                                     r.liquidComposition, r.vapourComposition);
}

scalar macleodSugdenSurfaceTensionCgs(const std::vector<scalar>& parachorsCgs,
                                      scalar rhoLcm3, scalar rhoVcm3,
                                      const std::vector<scalar>& xs,
                                      const std::vector<scalar>& ys)
{
    const std::size_t n = parachorsCgs.size();
    if (n == 0 || xs.size() != n || ys.size() != n)
        cfFatal("pvt: macleodSugden parachor/composition arrays disagree in length");
    if (!(rhoLcm3 >= 0.0) || !(rhoVcm3 >= 0.0))
        cfFatal("pvt: macleodSugden needs non-negative molar densities");
    scalar tot = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(parachorsCgs[i] > 0.0))
            cfFatal("pvt: macleodSugden parachors must be positive");
        if (xs[i] < 0.0 || ys[i] < 0.0)
            cfFatal("pvt: macleodSugden mole fractions must be non-negative");
        tot += parachorsCgs[i] * (xs[i] * rhoLcm3 - ys[i] * rhoVcm3);
    }
    if (!(tot >= 0.0))
        cfFatal("pvt: macleodSugden sigma^(1/4) must be non-negative"
                " (vapour denser than liquid)");
    tot *= tot;
    tot *= tot; // fourth power
    return tot;
}

scalar macleodSugdenPureSurfaceTensionCgs(scalar parachorCgs, scalar rhoLcm3)
{
    if (!(parachorCgs > 0.0) || !(rhoLcm3 > 0.0))
        cfFatal("pvt: macleodSugdenPure needs a positive parachor and density");
    const scalar q = parachorCgs * rhoLcm3;
    return q * q * q * q;
}

} // namespace cf::pvt