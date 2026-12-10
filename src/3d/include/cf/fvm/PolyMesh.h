#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"

namespace cf
{

/// Polyhedral unstructured mesh: the geometric foundation of the FVM kernel.
/// Follows the owner/neighbour face-orientation idea from OpenFOAM's polyMesh
/// (faces carry vertex lists; internal faces see owner < neighbour) but is an
/// independent implementation.
class polyMesh
{
public:
    struct Patch
    {
        std::string name;
        std::string type;   // wall | symmetry | inlet | outlet | ...
        label start = 0;    // first face index
        label size = 0;     // number of faces
    };

    // `periodic` carries (face, translation) pairs for faces whose neighbour is
    // the owner's image across a periodic direction. It has to arrive with the
    // topology instead of through setPeriodicImage() afterwards: the
    // constructor computes the geometry eagerly, and a wrap face whose image is
    // still zero gets the opposite normal, which collapses the two cells it
    // joins onto a single point. 5.401 (N2).
    polyMesh(Field<Vector> points,
             std::vector<std::vector<label>> faces,
             Field<label> owner,
             Field<label> neighbour,
             std::vector<Patch> patches,
             std::vector<std::pair<label, Vector>> periodic = {});

    label nPoints() const { return static_cast<label>(points_.size()); }
    label nCells() const { return nCells_; }
    label nFaces() const { return static_cast<label>(faces_.size()); }
    label nInternalFaces() const { return static_cast<label>(neighbour_.size()); }
    label nBoundaryFaces() const { return nFaces() - nInternalFaces(); }
    label nPatches() const { return static_cast<label>(patches_.size()); }

    const Field<Vector>& points() const { return points_; }
    const std::vector<std::vector<label>>& faces() const { return faces_; }
    const Field<label>& owner() const { return owner_; }
    const Field<label>& neighbour() const { return neighbour_; }
    const std::vector<Patch>& patches() const { return patches_; }

    label patchIdByName(const std::string& name) const;
    std::vector<std::string> patchNames() const;

    // ------------------------------------------------------------------
    // Cached geometry
    // ------------------------------------------------------------------
    const Field<scalar>& cellVolumes() const;
    const Field<Vector>& cellCentres() const;

    // ------------------------------------------------------------------
    // 5.406 (T6, §11): optional per-cell region names.
    // ------------------------------------------------------------------
    // A mesh reader that knows which body each cell belongs to (gmsh answers
    // this with a dim-3 physical group) sets one name per cell; everything else
    // leaves it empty. Nothing in the discretisation reads it -- it exists so a
    // case can name a zone instead of re-deriving it from coordinates, which is
    // the difference between a model that travels with the mesh and a box that
    // has to be re-measured by hand every time the grid is refined.
    void setCellRegions(std::vector<std::string> names) { cellRegions_ = std::move(names); }
    const std::vector<std::string>& cellRegions() const { return cellRegions_; }
    const Field<Vector>& faceCentres() const;
    /// Signed area vector, owner -> neighbour (outward for boundary faces).
    const Field<Vector>& faceSf() const;
    const Field<scalar>& faceAreas() const;

    /// Owner-to-neighbour centre vector (boundary faces: owner centre -> face centre).
    const Field<Vector>& deltaCoeffVec() const { return distVec_; }
    /// 1/|distVec| for orthogonal diffusion coefficients.
    const Field<scalar>& deltaCoeff() const { return invDist_; }
    /// Per-cell number of faces / cell-face addressing.
    const std::vector<std::vector<label>>& cells() const { return cells_; }

    /// Face -> patch id for boundary faces, -1 for internal faces.
    const Field<label>& facePatchMap() const { return facePatchMap_; }

    /// Bounding box corner (for reporting).
    Vector minX() const;
    Vector maxX() const;

    // ------------------------------------------------------------------
    // Moving mesh (D8 increment 8, ALE). Replaces the vertex positions and
    /// invalidates every cached geometric quantity; the next geometry accessor
    /// recomputes face areas/normals, cell volumes/centres and deltaCoeff from
    /// the new points. Topology (faces / owner / neighbour / patches) is fixed.
    /// The caller must supply a mesh-velocity field separately for the ALE flux;
    /// this method owns only the geometry.
    void movePoints(const Field<Vector>& newPoints);

    // ------------------------------------------------------------------
    // Translational periodicity (5.401, N2). A face carrying a non-zero image
    // offset is an ordinary internal face whose NEIGHBOUR cell is reached
    // through a translation: the cell stored as `neighbour` lives on the other
    // side of the periodic pair, and its IMAGE at `centre + offset` is the one
    // adjacent to this face. Every geometric quantity that involves the
    // neighbour is therefore evaluated at the image -- the owner->neighbour
    // distance and its inverse, the neighbour's share of the divergence-theorem
    // volume and first moment, the face-centre estimate that orients the
    // normal, and the skewness correction the Laplacian and the interpolator
    // build. A mesh with no flagged face runs through the same code with a
    // zero vector added, so every existing case is bit-for-bit unchanged.
    // ------------------------------------------------------------------
    void setPeriodicImage(label face, const Vector& offset);
    const Vector& periodicImage(label face) const;
    label nPeriodicFaces() const { return nPeriodic_; }

    // ------------------------------------------------------------------
    // Rotational periodicity (5.414, T11). The 5.401 connection carries a face
    // to its neighbour by a translation; a sector mesh needs a rigid ROTATION:
    // the cut at x = 0.5 of a square duct quadrant is the same interface as the
    // cut at y = 0.5 once the domain is turned 90 degrees about the duct axis.
    // The neighbour cell is an ordinary cell of this mesh, and what the
    // connection supplies is the image of its geometry as seen from this face,
    // exactly as with the translation - so the four places that build a
    // neighbour-side quantity (the face-centre orientation estimate, the
    // owner-neighbour line, the neighbour's share of the divergence volume and
    // first moment, and the skewness/diffusion distances) are the whole
    // surface area of the change. A rotation is an isometry, so the paired faces
    // must have equal areas and the map must be a bijection; the loader checks
    // both and refuses anything else rather than quietly averaging a mismatch.
    //
    // angle is radians, right-handed about `axis` through `centre`. A face is
    // either translated or rotated, never both: mixing them would make
    // imageForward/imageBack ambiguous.
    //
    // This must be set from a mesh that actually has a curved interface - a wedge
    // or annular sector, read through the polyMesh/gmsh path. It cannot be declared
    // on a box: two parallel faces of a box cannot be joined by a rotation at all,
    // because a rotation about any axis keeps the distance to that axis, so the
    // neighbour cell it produces lies inside the domain instead of across the face
    // (a 180-degree turn maps the far cell to x = axis - d, which is between the
    // faces whenever the axis is between them, and the 90-degree quadrant pairing
    // has the corner cell's two cut faces pointing at each other). That is why the
    // block loader has no cyclic keyword, and why the caller of this function is
    // expected to be a patch-level coupling rather than a side-level one.
    // ------------------------------------------------------------------
    struct PeriodicRotation
    {
        Vector axis = Vector::zero();
        Vector centre = Vector::zero();
        scalar angle = 0;
    };
    void setPeriodicRotation(label face, const Vector& axis,
                             const Vector& centre, scalar angleRad);
    bool hasPeriodicRotation(label face) const
    {
        if (face < 0 || face >= nFaces()) return false;
        return faceRot_[static_cast<std::size_t>(face)].angle != 0;
    }
    label nPeriodicRotations() const { return nPeriodicRot_; }
    /// position of p as seen from the owner side of this periodic face
    Vector imageForward(label face, const Vector& p) const;
    /// position of p (given on the owner side) pulled back to the neighbour side
    Vector imageBack(label face, const Vector& p) const;
    /// rotate a free vector (not a point) into the image frame: the same turn,
    /// without the centre term, which is what a velocity or a flux normal needs.
    Vector imageVector(label face, const Vector& v) const;

    // ------------------------------------------------------------------
    // Patch-level rotational cyclic (5.445, increment 3 part 3). The 5.414
    // connection above joins two INTERNAL faces whose neighbour is reached
    // through the turn; an annular SECTOR mesh instead cuts the ring open, so
    // the two sides of the cut are boundary patches, and what closes the
    // domain is a pairing between them: every face of patchA has exactly one
    // partner face of patchB, reached by the rotation. The pairing is declared
    // patch-to-patch because that is where the geometry is checkable: a
    // rotation is an isometry, so the loader demands a bijection with equal
    // areas and opposite oriented normals, and refuses anything else rather
    // than quietly coupling a patch to the wrong half of itself.
    //
    // Nothing here changes the cached geometry (the faces stay boundary
    // faces); the pairing feeds the field boundary conditions, which read the
    // PARTNER OWNER CELL live -- coeff = w, konst = (1 - w) * (partner value
    // turned into this frame) -- so a cyclic face interpolates across the cut
    // exactly like an internal face interpolates across its own owner-neighbour
    // line. angle is degrees-of-freedom free: radians, right-handed about
    // `axis` through `centre`, mapping patchA onto patchB.
    // ------------------------------------------------------------------
    void setPatchCyclicRotation(label patchA, label patchB, const Vector& axis,
                                const Vector& centre, scalar angleRad);
    label nCyclicFaces() const { return nCyclic_; }
    /// the partner boundary face of a paired face, -1 when unpaired
    label cyclicPartner(label face) const;
    /// bring a point from the partner side into this face's frame
    Vector cyclicImage(label face, const Vector& p) const;
    /// bring a free vector from the partner side into this face's frame
    Vector cyclicImageVector(label face, const Vector& v) const;
    /// owner-side interpolation weight of a paired face: the face centre's
    /// position along owner-centre -> partner-centre-image, the same formula
    /// the internal-face interpolation uses.
    scalar cyclicWeight(label face) const;

private:
    // validation + bookkeeping shared by the constructor and the setter
    void applyPeriodicImage(label face, const Vector& offset);
    void calcGeometry() const;

    Field<Vector> points_;
    std::vector<std::vector<label>> faces_;
    Field<label> owner_;
    Field<label> neighbour_;
    std::vector<Patch> patches_;
    label nCells_ = 0;
    std::vector<std::vector<label>> cells_;
    Field<label> facePatchMap_;
    Field<Vector> faceImage_;
    std::vector<PeriodicRotation> faceRot_;
    // 5.445: patch-level cyclic pairing. `angle` here turns the PARTNER side
    // into this face's frame (so the two halves of a pair store opposite
    // signs), which is the direction the field boundary conditions need.
    struct CyclicFace
    {
        label partner = -1;
        Vector axis = Vector::zero();
        Vector centre = Vector::zero();
        scalar angle = 0;
    };
    std::vector<CyclicFace> faceCyclic_;
    label nPeriodic_ = 0;
    label nPeriodicRot_ = 0;
    label nCyclic_ = 0;

    mutable bool geomCalculated_ = false;
    mutable Field<scalar> cellVolumes_;
    mutable Field<Vector> cellCentres_;
    std::vector<std::string> cellRegions_; // 5.406 (T6): empty when the mesh
    // reader knows nothing about bodies
    mutable Field<Vector> faceCentres_;
    mutable Field<Vector> sf_;
    mutable Field<scalar> magSf_;
    mutable Field<Vector> distVec_;
    mutable Field<scalar> invDist_;
};

} // namespace cf
