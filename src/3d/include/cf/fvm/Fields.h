#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// Boundary condition kinds carried by a patch (roles of OpenFOAM's
/// fvPatchField types, implemented per-field with a compact table):
///   fixedValue     - face value prescribed
///   zeroGradient   - face value equals owner cell value
///   fixedGradient  - prescribed gradient along the face normal:
///                    Tf = Tp + grad * normalDistance
///   symmetry       - scalar: zeroGradient; vector: zero normal velocity,
///                    zeroGradient tangential (axis-aligned normals)
///   slip           - 5.540: inviscid slip wall. Scalar: zeroGradient. Vector:
///                    zero tangential shear (face value is the owner's, i.e.
///                    zeroGradient for all three components, so the momentum
///                    diagonal stays isotropic) and zero normal velocity
///                    carried on the boundary FLUX (correctBoundaryFlux forces
///                    phi = 0 on a slip face). A wall-type patch only.
///   cyclic         - 5.445: the face interpolates across a rotational mesh
///                    pairing (polyMesh::setPatchCyclicRotation) between this
///                    patch and its partner: value = w * owner + (1 - w) *
///                    (partner owner turned into this frame), read live
///   empty          - face excluded from surface sums (2D planes)
inline bool bcIsSurfaceEmpty(const std::string& type) { return type == "empty"; }

class volVectorField;

// ------------------------------------------------------------------
// vol fields (cell centred) with per-patch boundary conditions
// ------------------------------------------------------------------

class volScalarField
{
public:
    volScalarField(const polyMesh& mesh, const std::string& name, scalar init = 0);

    const std::string& name() const { return name_; }
    const polyMesh& mesh() const { return mesh_; }

    Field<scalar>& internalField() { return internal_; }
    const Field<scalar>& internalField() const { return internal_; }

    label patchIdOfFace(label face) const; // -1 for internal faces

    void setPatchValue(label patchId, const std::string& bcType, scalar value);
    /// 5.445: a total-pressure boundary on the pressure field itself -- the
    /// face carries p0 - |U|^2/2 (Bernoulli, kinematic pressure, rho = 1),
    /// rebuilt from the partner velocity on every read, so backflow through
    /// the patch stays finite: the face value follows the kinetic head that
    /// is actually there. The velocity field must live on the same mesh.
    void setPatchTotalPressure(label patchId, scalar p0, const volVectorField& U);
    std::string patchBcType(label patchId) const;
    scalar patchValue(label patchId) const;

    /// Per-face value for a boundary face, overriding the patch-wide value of
    /// setPatchValue for that face (the type still comes from the patch). Used
    /// where the boundary value varies along a patch, e.g. the turbulence
    /// dissipation implied by the law of the wall. Ignored for faces that are
    /// internal or whose patch type does not carry a value.
    void setFaceValue(label face, scalar value);
    void clearFaceValues();

    /// Copy the source's per-face overrides onto this field (the source must be
    /// on the same mesh). SIMPLE rebuilds a full-pressure field from the case
    /// p every sweep to solve the Poisson; without this the per-face fixed
    /// values -- a pressure boundary that varies along the patch, like the
    /// centrifugal head of 5.444 -- are silently dropped at the copy.
    void adoptFaceValuesFrom(const volScalarField& source);

    /// face value from the current field (explicit use)
    scalar faceValue(label face) const;
    /// implicit linearisation: value = coeff * T[owner] + konst
    void linearise(label face, scalar& coeff, scalar& konst) const;

    scalar min() const;
    scalar max() const;

private:
    struct BC
    {
        std::string type = "zeroGradient";
        scalar value = 0;
        // totalPressure only: the partner velocity field and the prescribed
        // total pressure (null / zero everywhere else)
        scalar p0 = 0;
        const volVectorField* vel = nullptr;
    };

    const polyMesh& mesh_;
    std::string name_;
    Field<scalar> internal_;
    std::vector<BC> bc_;
    Field<scalar> faceValueOverride_;
    Field<char> faceValueSet_;
};

class volVectorField
{
public:
    volVectorField(const polyMesh& mesh, const std::string& name, const Vector& init = Vector::zero());

    const std::string& name() const { return name_; }
    const polyMesh& mesh() const { return mesh_; }

    Field<Vector>& internalField() { return internal_; }
    const Field<Vector>& internalField() const { return internal_; }

    label patchIdOfFace(label face) const;

    void setPatchValue(label patchId, const std::string& bcType, const Vector& value);
    /// 5.540: a mass-flow inlet. `volumetricFlow` is what massFlow/rho equals
    /// [m3/s] entering the domain; the face speed is spread uniformly normal to
    /// the face and normalised by the patch area the mesh gives (so it works on
    /// a non-planar patch face by face), total inward flux = volumetricFlow.
    void setPatchMassFlow(label patchId, scalar volumetricFlow);
    /// 5.540: solver-side mirror for a response field (HbyA) -- keep the same
    /// rate and the same area the velocity field normalised with, so the
    /// predictor flux is the prescribed mass flux.
    void setPatchMassFlow(label patchId, scalar volumetricFlow, scalar patchArea);
    bool massFlowBc(label patchId, scalar& volumetricFlow, scalar& patchArea) const;
    /// 5.540: total area of a patch (sum of face areas).
    scalar patchArea(label patchId) const;
    /// 5.445: a total-pressure inlet on the velocity field -- the face carries
    /// the Bernoulli speed sqrt(2 (p0 - p)) along `direction` (kinematic
    /// pressure, rho = 1), rebuilt from the partner pressure field on every
    /// read. Backflow (p >= p0 at the owner) clamps the face speed to zero:
    /// the boundary goes quiet instead of sucking fluid in at an unbounded
    /// rate, which is the honest incompressible statement -- a total
    /// pressure cannot pull a backflow the direction word forbids.
    void setPatchTotalPressure(label patchId, scalar p0, const Vector& direction,
                               const volScalarField& p);
    /// Is this patch a total-pressure boundary? Returns the parameters so a
    /// solver can mirror the prescription onto its momentum response (HbyA).
    bool totalPressureBc(label patchId, scalar& p0, Vector& dir,
                         const volScalarField*& p) const;

    /// Per-face prescribed velocity, the vector twin of the scalar `setFaceValue`
    /// above: the patch keeps its `fixedValue` type and only this face's value
    /// changes. This is how a boundary that carries a profile rather than one
    /// number is written -- an inlet whose rate is distributed over the section
    /// instead of spread flat over it.
    void setFaceValue(label face, const Vector& value);
    void clearFaceValues();

    /// Take the source's prescribed faces, leaving this field's patch types and
    /// every unmarked face as they are. A field that inherits the velocity's
    /// Dirichlet datum -- the momentum response HbyA in SIMPLE and PISO -- has
    /// to inherit the faces with it, or its boundary flux reads the patch's one
    /// number while the equation it corrects is forced by the shape.
    void adoptFaceValuesFrom(const volVectorField& source);

    std::string patchBcType(label patchId) const;
    /// prescribed value of the patch condition (zero for gradient types)
    Vector patchValue(label patchId) const;

    Vector faceValue(label face) const;
    /// component-wise linearisation against owner cell value of that component
    void linearise(label face, int comp, scalar& coeff, scalar& konst) const;

private:
    struct BC
    {
        std::string type = "zeroGradient";
        Vector value = Vector::zero();
        // totalPressure only: the partner pressure field, the prescribed total
        // pressure and the unit flow direction (null / zero elsewhere)
        scalar p0 = 0;
        Vector dir = Vector::zero();
        const volScalarField* press = nullptr;
        // massFlowInlet only: volumetric rate and the patch area it is spread
        // over (zero elsewhere)
        scalar volumetricFlow = 0;
        scalar inletArea = 0;
    };

    const polyMesh& mesh_;
    std::string name_;
    Field<Vector> internal_;
    std::vector<BC> bc_;
    Field<Vector> faceValueOverride_;
    Field<char> faceValueSet_;
};

/// Face-centred flux field: phi_f = U & Sf, owner -> neighbour orientation.
class surfaceScalarField
{
public:
    surfaceScalarField(const polyMesh& mesh, const std::string& name, scalar init = 0);

    const std::string& name() const { return name_; }
    const polyMesh& mesh() const { return mesh_; }

    Field<scalar>& values() { return values_; }
    const Field<scalar>& values() const { return values_; }

    /// Recompute boundary phi from a velocity field: phi_b = Uf & Sf.
    /// Patches with zero-normal (wall/symmetry) get phi = 0 automatically.
    /// 5.446 (A1): with `faceMeshVel` (Ale.h's faceMeshVelocity, per-face) the
    /// boundary flux is the ALE relative flux (Uf - U_m) & Sf. A wall/symmetry
    /// face keeps phi = 0 either way: no penetration is a statement about the
    /// flux RELATIVE to the face, so a face sliding through the mesh (or a
    /// piston moving with the fluid) carries no relative flux. Null is the
    /// absolute flux, bit for bit.
    void correctBoundaryFlux(const volVectorField& U,
                             const Field<Vector>* faceMeshVel = nullptr);
    /// Set boundary phi from a uniform velocity vector (inlet-type patches);
    /// walls/symmetry stay zero.
    void fixBoundaryVelocity(const Vector& U0);

private:
    const polyMesh& mesh_;
    std::string name_;
    Field<scalar> values_;
};

} // namespace cf
