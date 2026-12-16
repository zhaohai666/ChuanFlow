#pragma once

#include <cmath>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PressureCorrection.h"

namespace cf
{
namespace app
{

/// Optional `initial { U (Ux Uy Uz); }` block: the cell-centred starting
/// velocity. Without it the domain starts at rest, which is what a startup
/// case wants; an inlet-driven turbulent case needs a started field, because
/// the first pressure correction would otherwise have to build the whole flux
/// of the domain from nothing and overshoots.
inline void seedInitialVelocity(const Dictionary& caseDict, const polyMesh& mesh,
                                volVectorField& U, surfaceScalarField& phi)
{
    if (!caseDict.has("initial")) return;
    const Dictionary& d = caseDict.getDict("initial");
    if (!d.has("U")) return;

    const auto v = d.getScalarList("U");
    const Vector u0{v[0], v[1], v[2]};
    for (Vector& u : U.internalField()) u = u0;
    updatePhiInternal(mesh, U, phi);
    phi.correctBoundaryFlux(U);
    log::info("initial U = (", u0.x, ", ", u0.y, ", ", u0.z, ")");
}

/// 5.482 (VARDEN): optional `initial { p <Pa>; }` absolute-pressure seed for
/// the variable-density momentum. The kinematic path starts p at 0 (a gauge
/// value in m2/s2); a real-gas EOS asked about p = 0 Pa has no state to price,
/// so a variable-density case must state the absolute pressure the volume
/// starts at. A non-positive value is refused rather than clamped.
inline void seedInitialPressure(const Dictionary& caseDict, const polyMesh& mesh,
                                volScalarField& p)
{
    if (!caseDict.has("initial")) return;
    const Dictionary& d = caseDict.getDict("initial");
    if (!d.has("p")) return;
    const scalar p0 = d.getScalar("p");
    if (!(p0 > 0.0) || !std::isfinite(p0))
        cfFatal("initial: p must be a positive absolute pressure in Pa, got "
                + std::to_string(p0));
    if (p.internalField().size() != static_cast<std::size_t>(mesh.nCells()))
        cfFatal("initial: p does not match the mesh");
    for (scalar& v : p.internalField()) v = p0;
    log::info("initial p = ", p0, " Pa");
}

} // namespace app
} // namespace cf
