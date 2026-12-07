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
    label nPeriodic_ = 0;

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
