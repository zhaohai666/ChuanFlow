#include "cf/fvm/Properties.h"

#include "cf/common/Error.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"

#include <algorithm>
#include <cmath>

namespace cf
{

Field<scalar> nuFaceForMomentum(const polyMesh& mesh, const IProperties& props)
{
    const Field<scalar>& nu = props.nuCell();
    if (nu.size() != static_cast<std::size_t>(mesh.nCells()))
    {
        cfFatal("properties: the provider carries " + std::to_string(nu.size())
                + " cells for a mesh of " + std::to_string(mesh.nCells()));
    }
    for (std::size_t c = 0; c < nu.size(); ++c)
    {
        if (!(nu[c] > 0.0) || !std::isfinite(nu[c]))
        {
            cfFatal("properties: cell " + std::to_string(c) + " has kinematic"
                    " viscosity " + std::to_string(nu[c]) + "; a fluid model that"
                    " returns zero here means the flash did not converge, and one"
                    " that returns a negative value means the state is outside the"
                    " correlation's range - neither may enter the diffusion");
        }
    }
    return harmonicFaceGamma(mesh, nu);
}

void propertyRange(const Field<scalar>& v, scalar& lo, scalar& hi)
{
    lo = 0.0;
    hi = 0.0;
    if (v.empty()) return;
    lo = v[0];
    hi = v[0];
    for (std::size_t i = 1; i < v.size(); ++i)
    {
        lo = std::min(lo, v[i]);
        hi = std::max(hi, v[i]);
    }
}

} // namespace cf
