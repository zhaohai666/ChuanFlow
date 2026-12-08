#pragma once

#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Field.h"
#include "cf/common/Vector.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// Axisymmetric geometric source for a thin wedge-sector mesh (5.415, T11).
///
/// A sector one cell thick in the circumferential direction, with the two
/// thin faces carrying symmetry (or translational-periodic) conditions, is a
/// mesh for the axisymmetric equations: the flow is uniform along the thin
/// direction, and the cell-centre line of the sector is the (r, z) plane of
/// the physical problem. What the unrolled slab geometry does NOT carry is
/// the cylindrical curvature of the real sector: the face areas of a true
/// wedge grow with r, and the divergence of a vector field in cylindrical
/// components has the extra 1/r terms. This class assembles exactly those
/// missing terms per cell, from the cell-centre radius and the cell volume
/// the polyhedral geometry already provides (Ferziger & Peric, Computational
/// Methods for Fluid Dynamics, ch. 4: the cylindrical form of the convection
/// and diffusion operators; Patankar, Numerical Heat Transfer and Fluid
/// Flow, ch. 8: the same terms as source corrections in a Cartesian mesh).
///
/// With (e_r, e_theta, e_a) the cylindrical triad at the cell centre, the
/// velocity components u_r, u_t, u_a and Gamma the diffusion coefficient of
/// the field being transported, the per-unit-mass momentum sources are
///
///   radial      nu * (1/r) du_r/dr  -  nu * u_r / r^2  +  u_t^2 / r
///   circumf.    nu * (1/r) du_t/dr  -  nu * u_t / r^2  -  u_r * u_t / r
///   axial       nu * (1/r) du_a/dr
///
/// (centrifugal, swirl advection, viscous curvature and the 1/r part of each
/// component's diffusion that the slab Laplacian drops), the scalar-transport
/// source is Gamma * (1/r) dphi/dr -- so (1/r) d/dr (r dphi/dr) is complete --
/// and the continuity constraint becomes div u = -u_r / r, which the pressure
/// equation carries as an extensive cell source -V * u_r / r.
///
/// The gradients of the three cylindrical components are reconstructed with
/// the equation's own grad scheme, on scalar fields that mirror the velocity
/// boundary conditions (a fixedValue patch contributes its prescribed
/// component; everything else is zeroGradient, which is what the symmetry
/// planes of the sector are). The radial derivatives are then projected on
/// e_r. For a smooth axisymmetric field this is second-order accurate on the
/// slab; near the axis the 1/r factors are bounded because the components
/// they divide vanish with r, and cells whose centre falls at the radius
/// floor take a zero source instead of dividing by it.
class WedgeSource
{
public:
    /// Parse the case block
    ///
    ///   axisymmetric
    ///   {
    ///       on      true;
    ///       origin  (0 0 0);   // a point on the axis
    ///       axis    (0 0 1);   // axis direction (default z)
    ///   }
    ///
    /// An absent block, or `on false`, returns an inactive object: the apps
    /// then never call the assembly and the case runs exactly as before.
    /// A zero axis, a malformed point, or an unknown key inside the block is
    /// refused at parse time, where it is written.
    static WedgeSource fromDict(const Dictionary& caseDict);

    bool active() const { return on_; }
    const Vector& origin() const { return origin_; }
    const Vector& axis() const { return axis_; }

    /// Cell-centre radius from the axis.
    scalar radius(const polyMesh& mesh, label cell) const;

    /// Per-cell acceleration for the momentum equation (the cellForce hook of
    /// the incompressible solvers): the three cylindrical rows above, written
    /// back into Cartesian components. `force` is resized to the cell count.
    void momentumForce(const polyMesh& mesh, const volVectorField& U,
                       scalar nu, const Schemes& schemes,
                       Field<Vector>& force) const;

    /// Extensive scalar-diffusion source V * Gamma * (1/r) dphi/dr, from the
    /// cell values and their reconstructed gradient (the caller owns both).
    /// This is the explicit assembly, used for reporting and for the algebraic
    /// unit checks; a steady solve must not iterate it explicitly (see
    /// addScalarDiffusion).
    void scalarSource(const polyMesh& mesh, const Field<scalar>& phi,
                      const Field<Vector>& gradPhi, scalar gamma,
                      Field<scalar>& source) const;

    /// Add the same term to an equation's MATRIX, implicit in the unknown:
    /// the Gauss face sum of V * (1/r) dphi/dr expanded over the owner/neighbour
    /// interpolation weights and the boundary linearisation, with the
    /// prescribed face values moved to the right-hand side. The equation then
    /// carries -div(Gamma grad) - Gamma/r d/dr(phi) on its left, the discrete
    /// cylindrical Laplacian. The explicit form cannot be used for a steady
    /// solve: the source is a first derivative over r against the matrix's
    /// second derivative, so the fixed point x = A^-1 S(x) amplifies the
    /// coarsest mode by (dr/r)/(pi r / L) > 1 near a thin inner radius, and the
    /// corrector loop diverges instead of converging. Measured: a 600-pass
    /// iteration on the annular prism case blows up by 1e22. Implicit assembly
    /// has no iteration to diverge.
    void addScalarDiffusion(fvMatrix& eqn, const FieldView& T, scalar gamma) const;

    /// Extensive continuity source -V * u_r / r for the pressure equation.
    void continuitySource(const polyMesh& mesh, const Field<Vector>& U,
                          Field<scalar>& source) const;

private:
    /// radial/circumferential unit vectors at a point, and the radius
    void frame(const Vector& p, scalar& r, Vector& eR, Vector& eT) const;
    /// smallest radius a source is assembled at (relative to the mesh scale)
    scalar radiusFloor(const polyMesh& mesh) const;

    bool on_ = false;
    Vector origin_ = Vector::zero();
    Vector axis_ = Vector{0, 0, 1};
};

} // namespace cf
