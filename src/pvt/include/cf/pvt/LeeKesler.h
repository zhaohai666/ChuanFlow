#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.291: Lee-Kesler (1975) three-parameter corresponding-states model. The
/// reduced modified-BWR equation of state is solved for the simple fluid and
/// the n-octane reference fluid,
///   Pr Vr / Tr = 1 + B/Vr + C/Vr^2 + D/Vr^5
///                + c4/(Tr^3 Vr^2) (beta + gamma/Vr^2) exp(-gamma/Vr^2)
///                + 2 alpha/(Tr^6 Vr^5) [k + exp(-k/Vr^2)(1 - k - k/(2 Vr^2))]
/// with B = b1 - b2/Tr - b3/Tr^2 - b4/Tr^3, C = c1 - c2/Tr + c3/Tr^3,
/// D = d1 + d2/Tr, alpha = 0.87746, k = 0.02 and the published constant
/// pairs, then combined as
///   Z = Z0 + (omega / 0.3978) (Z1 - Z0).
/// Vr comes from a damped Newton on the residual; the reported residual and
/// iteration count are the convergence witness.

struct LeeKeslerResult
{
    scalar Z0 = 0, Z1 = 0, Z = 0;
    scalar Vr0 = 0, Vr1 = 0;   // reduced volumes of the two solutions
    scalar residual0 = 0, residual1 = 0; // f(Vr) at the accepted roots
    int iterations = 0;
    bool converged = false;
};

/// Solve both reduced BWR equations at (Tr, Pr) for the root closest to the
/// ideal-gas volume Tr/Pr (the vapour/supercritical branch).
LeeKeslerResult leeKeslerZ(scalar Tr, scalar Pr, scalar omega);

/// Molar volume m3/mol from the Lee-Kesler Z at T (K), p (Pa).
scalar leeKeslerMolarVolume(const LeeKeslerResult& r, scalar T, scalar p);

} // namespace cf::pvt
