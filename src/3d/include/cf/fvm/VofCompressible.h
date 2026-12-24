#pragma once

// 5.659 (P1-11/P1-17): single source for the VOF compressible Wood closure.
// Both the field-level VOF pressure storage (vofApp) and the vof-comp point
// verifier price rhoMix / beta / bulk / sound speed through this function so
// the conservative boundary cannot drift between the two paths.
#include <cmath>
#include "cf/common/Error.h"
#include "cf/common/Labels.h"

namespace cf
{
struct WoodMixtureState
{
    scalar rhoMix = 0;
    scalar beta = 0;
    scalar bulk = 0;
    scalar soundSpeed = 0;
};

inline WoodMixtureState woodMixtureState(scalar alpha, scalar rhoL, scalar rhoG,
                                         scalar cL, scalar cG)
{
    if (!(alpha >= 0 && alpha <= 1) || !(rhoL > 0) || !(rhoG > 0)
        || !(cL > 0) || !(cG > 0)
        || !std::isfinite(alpha + rhoL + rhoG + cL + cG))
        cfFatal("vof compressible: alpha in [0,1], rho*/c* > 0 and finite");
    WoodMixtureState s;
    s.rhoMix = alpha * rhoL + (1.0 - alpha) * rhoG;
    s.beta = alpha / (rhoL * cL * cL) + (1.0 - alpha) / (rhoG * cG * cG);
    if (!(s.beta > 0) || !std::isfinite(s.beta))
        cfFatal("vof compressible: non-positive Wood compressibility");
    s.bulk = 1.0 / s.beta;
    s.soundSpeed = 1.0 / std::sqrt(s.rhoMix * s.beta);
    return s;
}
} // namespace cf
