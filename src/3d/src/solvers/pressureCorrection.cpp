#include "cf/fvm/PressureCorrection.h"

#include <algorithm>
#include <cmath>
#include <functional>

namespace cf
{

void updatePhiInternal(const polyMesh& mesh, const volVectorField& U,
                       surfaceScalarField& phi,
                       const Field<Vector>* faceMeshVel)
{
    if (faceMeshVel && faceMeshVel->size() < static_cast<std::size_t>(mesh.nInternalFaces()))
        cfFatal("updatePhiInternal: the mesh face velocity is shorter than the"
                " internal faces (pass Ale.h's faceMeshVelocity output)");
    const Field<scalar> ow = makeInternalOwnerWeights(mesh);
    const auto& sf = mesh.faceSf();
    const auto& up = U.internalField();
    auto& vals = phi.values();
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const Vector& cO = up[static_cast<std::size_t>(mesh.owner()[u])];
        const Vector& cN = up[static_cast<std::size_t>(mesh.neighbour()[u])];
        const Vector uf = ow[u] * cO + (1.0 - ow[u]) * cN;
        vals[u] = faceMeshVel ? dot(uf - (*faceMeshVel)[u], sf[u]) : dot(uf, sf[u]);
    }
}

void coupleTotalPressureFlux(const polyMesh& mesh, const volVectorField& U,
                             const Field<scalar>& pOld, fvMatrix& pEqn)
{
    const auto& sf = mesh.faceSf();
    for (label patch = 0; patch < mesh.nPatches(); ++patch)
    {
        scalar p0 = 0;
        Vector dir;
        const volScalarField* press = nullptr;
        if (!U.totalPressureBc(patch, p0, dir, press)) continue;
        const polyMesh::Patch& pa = mesh.patches()[static_cast<std::size_t>(patch)];
        for (label f = pa.start; f < pa.start + pa.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const label o = mesh.owner()[u];
            const scalar head = p0 - pOld[static_cast<std::size_t>(o)];
            if (head <= 0.0) continue;   // clamped: zero flux, zero response
            const scalar s = -dot(dir, sf[u]) / std::sqrt(2.0 * head);
            pEqn.addDiag(o, 0, s);
            pEqn.addRhs(o, 0, s * pOld[static_cast<std::size_t>(o)]);
        }
    }
}

void closeTotalPressureFlux(const polyMesh& mesh, const volVectorField& U,
                            const Field<scalar>& pNew, surfaceScalarField& phi)
{
    const auto& sf = mesh.faceSf();
    auto& vals = phi.values();
    for (label patch = 0; patch < mesh.nPatches(); ++patch)
    {
        scalar p0 = 0;
        Vector dir;
        const volScalarField* press = nullptr;
        if (!U.totalPressureBc(patch, p0, dir, press)) continue;
        const polyMesh::Patch& pa = mesh.patches()[static_cast<std::size_t>(patch)];
        for (label f = pa.start; f < pa.start + pa.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            const scalar head = p0 - pNew[static_cast<std::size_t>(mesh.owner()[u])];
            const scalar spd = head > 0.0 ? std::sqrt(2.0 * head) : 0.0;
            vals[u] = spd * dot(dir, sf[u]);
        }
    }
}

Field<scalar> interpolateToFaces(const polyMesh& mesh, const Field<scalar>& cellData)
{
    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()));
    fvc::interpolate(mesh, cellData,
                     [&mesh, &cellData](label f)
                     {
                         // 5.445: a paired cyclic face is the ring's internal
                         // face seen from one side - its face value averages
                         // the owner with the PARTNER owner, or the pressure
                         // Poisson weights the cut by one cell's response while
                         // the closure weights it by the other's, and the
                         // sector's fixed point is no longer the ring's.
                         const label q = mesh.cyclicPartner(f);
                         if (q >= 0)
                         {
                             const scalar w = mesh.cyclicWeight(f);
                             const scalar tp = cellData[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])];
                             const scalar tq = cellData[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(q)])];
                             return w * tp + (1.0 - w) * tq;
                         }
                         return cellData[static_cast<std::size_t>(mesh.owner()[static_cast<std::size_t>(f)])];
                     },
                     faceData);
    return faceData;
}

void correctFluxes(const polyMesh& mesh,
                   const volScalarField& p,
                   const Field<Vector>& gradP,
                   const Field<scalar>& rAUf,
                   const Schemes& schemes,
                   surfaceScalarField& phi)
{
    const auto& pCell = p.internalField();
    const auto& sf = mesh.faceSf();
    const auto& dcv = mesh.deltaCoeffVec();
    auto& vals = phi.values();
    const Field<scalar> ow = makeInternalOwnerWeights(mesh);

    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        // 5.643 (FL6): across a cyclic cut the neighbour is the partner
        // owner's rotated image, so the two-point distance is the full chord,
        // not the boundary owner->face half. Using the half distance and the
        // 0.5 face mix below was the other half of the 1.3e-3 ring gap.
        Vector d = dcv[u];
        if (f >= mesh.nInternalFaces() && mesh.cyclicPartner(f) >= 0)
        {
            const label q = mesh.cyclicPartner(f);
            const label po = mesh.owner()[static_cast<std::size_t>(q)];
            d = mesh.cyclicImage(f, mesh.cellCentres()[static_cast<std::size_t>(po)])
                - mesh.cellCentres()[static_cast<std::size_t>(mesh.owner()[u])];
        }
        const scalar d2 = dot(d, d);
        if (d2 <= 0) continue;
        const scalar coef = rAUf[u] * dot(sf[u], d) / d2;
        scalar corr = 0;
        if (schemes.laplacian == "corrected")
        {
            const Vector dh = dcv[u] / std::sqrt(d2);
            const Vector cfVec = sf[u] - dh * dot(sf[u], dh);
            Vector gradFace;
            if (f < mesh.nInternalFaces())
            {
                gradFace = ow[u] * gradP[static_cast<std::size_t>(mesh.owner()[u])]
                         + (1.0 - ow[u]) * gradP[static_cast<std::size_t>(mesh.neighbour()[u])];
            }
            else
            {
                gradFace = gradP[static_cast<std::size_t>(mesh.owner()[u])];
            }
            corr = rAUf[u] * dot(cfVec, gradFace);
        }
        if (f < mesh.nInternalFaces())
        {
            const scalar dp = pCell[static_cast<std::size_t>(mesh.neighbour()[u])]
                            - pCell[static_cast<std::size_t>(mesh.owner()[u])];
            vals[u] -= coef * dp + corr;
        }
        else if (mesh.cyclicPartner(f) >= 0)
        {
            // the cut is the ring seam: the pressure difference is owner to
            // the partner owner itself (scalar, no turn), full chord coef
            const label q = mesh.cyclicPartner(f);
            const label po = mesh.owner()[static_cast<std::size_t>(q)];
            vals[u] -= coef * (pCell[static_cast<std::size_t>(po)]
                               - pCell[static_cast<std::size_t>(mesh.owner()[u])]) + corr;
        }
        else
        {
            // boundary: Tf - Tp = (c-1)Tp + k from the pressure BC
            scalar c = 0, k = 0;
            p.linearise(f, c, k);
            const scalar tp = pCell[static_cast<std::size_t>(mesh.owner()[u])];
            vals[u] -= coef * ((c - 1.0) * tp + k) + corr;
        }
    }
}

scalar continuityError(const polyMesh& mesh, const surfaceScalarField& phi,
                       const Field<scalar>* dVdt)
{
    if (dVdt && dVdt->size() != static_cast<std::size_t>(mesh.nCells()))
        cfFatal("continuityError: the volume-rate field is not per-cell");
    // Per-cell continuity imbalance normalised by the cell's OWN largest face
    // area, not the global max|Sf|. The old metric max|div(phi)| / max_f|Sf|
    // divides every cell by the single largest face in the whole mesh: on a
    // graded or mixed-element mesh a small cell's real leak is diluted by a
    // big face elsewhere, so SIMPLE reads a falsely small error and converges
    // while that cell still leaks. Normalising each cell by its own face scale
    // removes that dilution -- the local estimate is never smaller than the
    // global one (local max area <= global max area), so the criterion is
    // strictly stronger. On a uniform mesh every cell's max face area equals
    // the global max, and the metric reduces exactly to the old value, keeping
    // the velocity-scale meaning of continuityTol intact.
    const auto& areas = mesh.faceAreas();
    Field<scalar> localScale(static_cast<std::size_t>(mesh.nCells()), 0.0);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar a = areas[u];
        localScale[static_cast<std::size_t>(mesh.owner()[u])] =
            std::max(localScale[static_cast<std::size_t>(mesh.owner()[u])], a);
        if (f < mesh.nInternalFaces())
        {
            localScale[static_cast<std::size_t>(mesh.neighbour()[u])] =
                std::max(localScale[static_cast<std::size_t>(mesh.neighbour()[u])], a);
        }
    }
    const Field<scalar> divPhi = fvc::divPhi(mesh, phi.values());
    scalar err = 0;
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const scalar imbalance = dVdt ? divPhi[u] + (*dVdt)[u] : divPhi[u];
        err = std::max(err, std::abs(imbalance) / std::max(localScale[u], 1e-300));
    }
    return err;
}

} // namespace cf
