#pragma once

#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.401 (N3) / 5.561 (SIMPLEOUT): impose the declared backflow velocity on
/// the pressure-outlet faces the flux ENTERS through, in the cell behind them,
/// and rebuild those faces' flux from it. The extrapolated interior value is
/// kept wherever the flow leaves: an outlet only dictates what it feeds back,
/// not what it takes. Returns how many faces reversed.
///
/// Shared by the transient (PISO, every corrector and the closure) and the
/// steady (SIMPLE, every sweep after the velocity update) pressure-outlet
/// models, so both apps feed the same backflow law to the same faces.
inline int applyOutletBackflow(const polyMesh& mesh, volVectorField& U,
                               surfaceScalarField& phi, label patch,
                               const Vector& backflow,
                               const Field<Vector>* faceMeshVel = nullptr)
{
    if (patch < 0 || patch >= mesh.nPatches()) return 0;
    const polyMesh::Patch& pa
        = mesh.patches()[static_cast<std::size_t>(patch)];
    const Field<Vector>& sf = mesh.faceSf();
    int reversed = 0;
    for (label f = pa.start; f < pa.start + pa.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (!(phi.values()[u] < 0.0)) continue;   // leaving: extrapolated
        const label o = mesh.owner()[u];
        U.internalField()[static_cast<std::size_t>(o)] = backflow;
        // 5.446: on a moving mesh the face carries the RELATIVE backflow.
        phi.values()[u] = faceMeshVel
            ? dot(backflow - (*faceMeshVel)[u], sf[u])
            : dot(backflow, sf[u]);
        ++reversed;
    }
    return reversed;
}

} // namespace cf