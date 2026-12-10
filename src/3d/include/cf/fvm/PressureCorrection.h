#pragma once

#include "cf/fvm/FvMatrix.h"

namespace cf
{

/// Explicit face-flux correction consistent with a pressure(-correction)
/// field: `phi_f -= rAUf_f * SnGrad(p)_f + non-orthogonal compensation`.
/// This is OpenFOAM's `pEqn.flux()` step, shared by SIMPLE and PISO so both
/// couplings close the same discrete continuity.
///
/// `rAUf` must be the face-interpolated operator that built the pressure
/// equation, otherwise the corrected flux is not divergence free.
void correctFluxes(const polyMesh& mesh,
                   const volScalarField& p,
                   const Field<Vector>& gradP,
                   const Field<scalar>& rAUf,
                   const Schemes& schemes,
                   surfaceScalarField& phi);

/// phi at internal faces = interp(U) & Sf; boundary faces are untouched.
/// 5.446 (A1): with `faceMeshVel` (per-face, from Ale.h's faceMeshVelocity)
/// the flux is the ALE RELATIVE flux phi = interp(U - U_m) & Sf -- the flux
/// the momentum convection, the pressure closure and every transported field
/// must see on a moving mesh. Null -- every case that has ever run -- is the
/// absolute flux, bit for bit.
void updatePhiInternal(const polyMesh& mesh, const volVectorField& U,
                       surfaceScalarField& phi,
                       const Field<Vector>* faceMeshVel = nullptr);

/// 5.445: a total-pressure boundary's flux is a function of the very pressure
/// the pressure equation solves: phi_b = sqrt(2 (p0 - p_owner)) (dir & Sf).
/// Left out of the matrix, the Poisson closes continuity on the OLD face flux
/// while the boundary re-reads the NEW pressure every sweep, and the loop
/// (p drops -> faster inflow -> p drops) is invisible to the solve: measured
/// on a free-slip channel, a plug that sits still for 6 steps grows to 95x
/// the Bernoulli speed by step 40. `coupleTotalPressureFlux` adds the linear
/// response dphi/dp = -(dir & Sf)/sqrt(2 head) to the owner's row (around the
/// pressure pOld the predicted flux was read at), and `closeTotalPressureFlux`
/// re-reads those faces from the solved pressure so the closed flux is the one
/// the boundary actually carries. A clamped face (head <= 0) contributes
/// nothing: zero flux, zero response.
void coupleTotalPressureFlux(const polyMesh& mesh, const volVectorField& U,
                             const Field<scalar>& pOld, fvMatrix& pEqn);
void closeTotalPressureFlux(const polyMesh& mesh, const volVectorField& U,
                            const Field<scalar>& pNew, surfaceScalarField& phi);

/// Interpolate a cell-centred coefficient onto faces with the same bounded
/// owner weights used for the fluxes.
Field<scalar> interpolateToFaces(const polyMesh& mesh, const Field<scalar>& cellData);

/// max |div(phi)| normalised by the largest face area.
/// 5.446 (A2): with `dVdt` (per-cell volume rate of the ALE mesh motion) the
/// error is measured on the ALE continuity residual div(phi_rel) + dV/dt --
/// the quantity the pressure equation actually closes on a deforming mesh.
/// Null is the plain divergence, bit for bit.
scalar continuityError(const polyMesh& mesh, const surfaceScalarField& phi,
                       const Field<scalar>* dVdt = nullptr);

} // namespace cf
