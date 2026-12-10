#include "cf/fvm/PolyMesh.h"
#include <functional>

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

namespace cf
{

polyMesh::polyMesh(Field<Vector> points,
                   std::vector<std::vector<label>> faces,
                   Field<label> owner,
                   Field<label> neighbour,
                   std::vector<Patch> patches,
                   std::vector<std::pair<label, Vector>> periodic)
    : points_(std::move(points)),
      faces_(std::move(faces)),
      owner_(std::move(owner)),
      neighbour_(std::move(neighbour)),
      patches_(std::move(patches))
{
    for (const label o : owner_) nCells_ = std::max(nCells_, o + 1);

    // Topology invariants, checked once here because every index below (and
    // every stencil in the discretisation) is a raw std::vector subscript with
    // no bounds check of its own. The OpenFOAM reader already enforces the same
    // set (openFoamMesh.cpp), but a mesh can also arrive from blockMesh, gmsh
    // or the AMR rebuild, so the kernel refuses an inconsistent topology itself
    // instead of walking off the end of cells_ / facePatchMap_.
    if (owner_.size() != faces_.size())
    {
        cfFatal("polyMesh: owner list has " + std::to_string(owner_.size())
                + " entries but the mesh has " + std::to_string(nFaces()) + " faces");
    }
    if (neighbour_.size() > faces_.size())
    {
        cfFatal("polyMesh: neighbour list has " + std::to_string(neighbour_.size())
                + " entries, more than the " + std::to_string(nFaces()) + " faces");
    }
    for (const label o : owner_)
    {
        if (o < 0) cfFatal("polyMesh: negative owner index " + std::to_string(o));
    }
    for (label f = 0; f < nInternalFaces(); ++f)
    {
        const label nb = neighbour_[static_cast<std::size_t>(f)];
        if (nb < 0 || nb >= nCells_)
        {
            cfFatal("polyMesh: neighbour " + std::to_string(nb) + " of face "
                    + std::to_string(f) + " is outside the " + std::to_string(nCells_)
                    + " cells");
        }
    }

    faceImage_.assign(static_cast<std::size_t>(nFaces()), Vector::zero());
    faceRot_.assign(static_cast<std::size_t>(nFaces()), PeriodicRotation());
    faceCyclic_.assign(static_cast<std::size_t>(nFaces()), CyclicFace());

    cells_.resize(static_cast<std::size_t>(nCells_));
    for (label f = 0; f < nFaces(); ++f)
    {
        cells_[static_cast<std::size_t>(owner_[static_cast<std::size_t>(f)])].push_back(f);
        if (f < nInternalFaces())
        {
            cells_[static_cast<std::size_t>(neighbour_[static_cast<std::size_t>(f)])].push_back(f);
        }
    }

    // face -> patch addressing, and the sanity check that patches cover all
    // boundary faces exactly once
    facePatchMap_.assign(static_cast<std::size_t>(nFaces()), -1);
    for (label i = 0; i < nPatches(); ++i)
    {
        const Patch& p = patches_[static_cast<std::size_t>(i)];
        if (p.start < 0 || p.size < 0 || p.start + p.size > nFaces())
        {
            cfFatal("polyMesh: patch '" + p.name + "' spans faces ["
                    + std::to_string(p.start) + ", " + std::to_string(p.start + p.size)
                    + ") but the mesh has " + std::to_string(nFaces()) + " faces");
        }
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            if (f < nInternalFaces())
            {
                cfFatal("polyMesh: patch '" + p.name + "' covers internal face " + std::to_string(f));
            }
            const std::size_t u = static_cast<std::size_t>(f);
            if (facePatchMap_[u] >= 0)
            {
                cfFatal("polyMesh: boundary face " + std::to_string(f) + " in two patches");
            }
            facePatchMap_[u] = i;
        }
    }
    for (label f = nInternalFaces(); f < nFaces(); ++f)
    {
        if (facePatchMap_[static_cast<std::size_t>(f)] < 0)
        {
            cfFatal("polyMesh: boundary face " + std::to_string(f) + " is not in any patch");
        }
    }

    // images before geometry: see the constructor comment in the header
    for (const std::pair<label, Vector>& w : periodic)
    {
        applyPeriodicImage(w.first, w.second);
    }

    calcGeometry();
}

label polyMesh::patchIdByName(const std::string& name) const
{
    for (label i = 0; i < nPatches(); ++i)
    {
        if (patches_[static_cast<std::size_t>(i)].name == name) return i;
    }
    cfFatal("polyMesh: no patch named '" + name + "'");
}

std::vector<std::string> polyMesh::patchNames() const
{
    std::vector<std::string> out;
    out.reserve(patches_.size());
    for (const Patch& p : patches_) out.push_back(p.name);
    return out;
}

void polyMesh::calcGeometry() const
{
    if (geomCalculated_) return;
    // The flag is raised only once every array below is complete: cfFatal
    // throws, and a mesh left marked "calculated" with half-filled caches would
    // hand the next accessor a short array that the stencils then index past.

    const label nF = nFaces();

    // face centres and raw fan normals
    faceCentres_.resize(static_cast<std::size_t>(nF));
    sf_.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f)
    {
        const auto& verts = faces_[static_cast<std::size_t>(f)];
        if (verts.size() < 3)
        {
            cfFatal("polyMesh: face " + std::to_string(f) + " has only "
                    + std::to_string(verts.size()) + " vertices");
        }
        for (const label v : verts)
        {
            if (v < 0 || v >= nPoints())
            {
                cfFatal("polyMesh: face " + std::to_string(f) + " references point "
                        + std::to_string(v) + " but the mesh has "
                        + std::to_string(nPoints()) + " points");
            }
        }
        const Vector& v0 = points_[static_cast<std::size_t>(verts[0])];

        Vector n = Vector::zero();
        for (std::size_t i = 1; i + 1 < verts.size(); ++i)
        {
            const Vector a = points_[verts[i]] - v0;
            const Vector b = points_[verts[i + 1]] - v0;
            n += cross(a, b);
        }
        sf_[static_cast<std::size_t>(f)] = n * 0.5;

        // Face centroid. For a general polygon the vertex average is NOT the
        // centroid (e.g. a quad with one dense corner), which biases every
        // interpolation and boundary distance built on it; the true centroid
        // is the fan-triangle area-weighted mean below. Two families are the
        // exception where the vertex average IS the exact centroid and is kept
        // verbatim: triangles (3 verts) and parallelograms (4 verts whose
        // diagonals bisect, p0+p2 == p1+p3 -- which holds bit-for-bit for the
        // axis-aligned rectangles of a Cartesian mesh). Keeping the vertex
        // average for those preserves coplanar faces' identical coordinates, so
        // plane grouping and flux summation stay reproducible to the bit.
        const std::size_t nv = verts.size();
        const bool exactMean =
            nv == 3
            || (nv == 4
                && (points_[static_cast<std::size_t>(verts[0])]
                    + points_[static_cast<std::size_t>(verts[2])])
                       == (points_[static_cast<std::size_t>(verts[1])]
                           + points_[static_cast<std::size_t>(verts[3])]));
        if (exactMean)
        {
            Vector c = Vector::zero();
            for (const label v : verts) c += points_[static_cast<std::size_t>(v)];
            faceCentres_[static_cast<std::size_t>(f)] = c / static_cast<scalar>(nv);
        }
        else
        {
            // Each fan triangle contributes its centroid weighted by its signed
            // area projected on the raw normal, so concave planar polygons come
            // out exact and non-planar faces get a consistent area-weighted
            // estimate. The weights sum to dot(n, n) = |n|^2.
            const scalar wSum = dot(n, n);
            if (wSum > 0)
            {
                Vector c = Vector::zero();
                for (std::size_t i = 1; i + 1 < nv; ++i)
                {
                    const Vector& vi = points_[static_cast<std::size_t>(verts[i])];
                    const Vector& vj = points_[static_cast<std::size_t>(verts[i + 1])];
                    const scalar w = dot(cross(vi - v0, vj - v0), n);
                    c += w * (v0 + vi + vj);
                }
                faceCentres_[static_cast<std::size_t>(f)] = c / (3.0 * wSum);
            }
            else
            {
                // degenerate (zero-area) face: fall back to the vertex average
                Vector c = Vector::zero();
                for (const label v : verts) c += points_[static_cast<std::size_t>(v)];
                faceCentres_[static_cast<std::size_t>(f)] = c / static_cast<scalar>(nv);
            }
        }
    }

    // provisional cell centre estimate from face-centre averages
    Field<Vector> est(static_cast<std::size_t>(nCells_), Vector::zero());
    Field<label> cnt(static_cast<std::size_t>(nCells_), 0);
    for (label f = 0; f < nF; ++f)
    {
        const label o = owner_[static_cast<std::size_t>(f)];
        est[static_cast<std::size_t>(o)] += faceCentres_[static_cast<std::size_t>(f)];
        ++cnt[static_cast<std::size_t>(o)];
        if (f < nInternalFaces())
        {
            const label nb = neighbour_[static_cast<std::size_t>(f)];
            // 5.401 (N2): a periodic face is not at the neighbour's own
            // boundary; the estimate that orients the normal must see the
            // neighbour's IMAGE, i.e. the face pulled back by the translation.
            est[static_cast<std::size_t>(nb)]
                += imageBack(f, faceCentres_[static_cast<std::size_t>(f)]);
            ++cnt[static_cast<std::size_t>(nb)];
        }
    }
    for (label c = 0; c < nCells_; ++c)
    {
        if (cnt[static_cast<std::size_t>(c)] > 0)
        {
            est[static_cast<std::size_t>(c)] = est[static_cast<std::size_t>(c)]
                / static_cast<scalar>(cnt[static_cast<std::size_t>(c)]);
        }
    }

    // orient: internal faces owner -> neighbour; boundary faces outward.
    // The sign test carries a relative tolerance: when the owner-neighbour
    // line is (nearly) perpendicular to the face normal -- e.g. the y-normal
    // faces of x-adjacent cells on a Cartesian grid -- the dot product is
    // zero up to round-off in the centre estimates, and flipping on its
    // noise would randomly reverse perfectly good normals.
    for (label f = 0; f < nF; ++f)
    {
        const label o = owner_[static_cast<std::size_t>(f)];
        scalar side = 0;
        Vector d = Vector::zero();
        if (f < nInternalFaces())
        {
            const label nb = neighbour_[static_cast<std::size_t>(f)];
            d = imageForward(f, est[static_cast<std::size_t>(nb)])
                - est[static_cast<std::size_t>(o)];
        }
        else
        {
            d = faceCentres_[static_cast<std::size_t>(f)] - est[static_cast<std::size_t>(o)];
        }
        side = dot(sf_[static_cast<std::size_t>(f)], d);
        const scalar tol = 1e-12 * mag(sf_[static_cast<std::size_t>(f)]) * mag(d);
        if (side < -tol)
        {
            sf_[static_cast<std::size_t>(f)] = -sf_[static_cast<std::size_t>(f)];
        }
    }

    magSf_.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f) magSf_[static_cast<std::size_t>(f)] = mag(sf_[static_cast<std::size_t>(f)]);

    // Exact cell volumes and first moments: the divergence theorem over the
    // fan triangles of every face tiles the cell with origin-based tetrahedra,
    // whose signed volumes sum to the cell volume and whose volume-weighted
    // centroids sum to its first moment.
    cellVolumes_.assign(static_cast<std::size_t>(nCells_), 0.0);
    cellCentres_.assign(static_cast<std::size_t>(nCells_), Vector::zero());
    Field<Vector> moment(static_cast<std::size_t>(nCells_), Vector::zero());
    for (label f = 0; f < nF; ++f)
    {
        const auto& verts = faces_[static_cast<std::size_t>(f)];
        // The tetrahedra are taken about the coordinate origin, so a
        // translation of the ring changes both the signed volume and the first
        // moment -- which is exactly what a periodic neighbour needs: its share
        // of this face is the ring carried back onto its own side of the box,
        // not the ring the owner sees. 5.401 (N2).
        const bool shifted = faceImage_[static_cast<std::size_t>(f)].x != 0.0
            || faceImage_[static_cast<std::size_t>(f)].y != 0.0
            || faceImage_[static_cast<std::size_t>(f)].z != 0.0
            || hasPeriodicRotation(f);
        // The neighbour's share of this face is the ring as the neighbour sees
        // it. For a translation that is a subtraction of a constant; for a
        // rotation it is a rigid turn about the cyclic axis, which is not a
        // constant shift at all - hence a map instead of a vector.
        auto fanOf = [&](const std::function<Vector(const Vector&)>& back,
                         scalar& fv, Vector& fm, Vector& raw)
        {
            fv = 0;
            fm = Vector::zero();
            raw = Vector::zero();
            const Vector w0 = back(points_[static_cast<std::size_t>(verts[0])]);
            for (std::size_t i = 1; i + 1 < verts.size(); ++i)
            {
                const Vector pi = back(points_[verts[i]]);
                const Vector pj = back(points_[verts[i + 1]]);
                const Vector a = pi - w0;
                const Vector b = pj - w0;
                const scalar tV = dot(w0, cross(a, b)) / 6.0;
                fv += tV;
                fm += tV * ((w0 + pi + pj) / 4.0);
                raw += cross(a, b);
            }
        };
        scalar fv = 0;
        Vector fm = Vector::zero();
        Vector raw = Vector::zero();
        fanOf([](const Vector& p) { return p; }, fv, fm, raw);
        // fan orientation may agree or disagree with the oriented normal;
        // match sign against dot(rawNormal, Sf)
        const scalar s = dot(raw, sf_[static_cast<std::size_t>(f)]) >= 0 ? 1.0 : -1.0;
        const label o = owner_[static_cast<std::size_t>(f)];
        cellVolumes_[static_cast<std::size_t>(o)] += s * fv;
        moment[static_cast<std::size_t>(o)] += fm * s;
        if (f < nInternalFaces())
        {
            const label nb = neighbour_[static_cast<std::size_t>(f)];
            if (shifted)
            {
                scalar fvN = 0;
                Vector fmN = Vector::zero();
                Vector rawN = Vector::zero();
                fanOf([&](const Vector& p) { return imageBack(f, p); }, fvN, fmN, rawN);
                const scalar sN = dot(rawN, sf_[static_cast<std::size_t>(f)]) >= 0 ? 1.0 : -1.0;
                cellVolumes_[static_cast<std::size_t>(nb)] -= sN * fvN;
                moment[static_cast<std::size_t>(nb)] -= fmN * sN;
            }
            else
            {
                cellVolumes_[static_cast<std::size_t>(nb)] -= s * fv;
                moment[static_cast<std::size_t>(nb)] -= fm * s;
            }
        }
    }
    for (label c = 0; c < nCells_; ++c)
    {
        // the signs of volume and moment cancel, so the quotient is the
        // centroid even for a cell whose decomposition came out negative
        cellCentres_[static_cast<std::size_t>(c)]
            = moment[static_cast<std::size_t>(c)] / cellVolumes_[static_cast<std::size_t>(c)];
        cellVolumes_[static_cast<std::size_t>(c)] = std::abs(cellVolumes_[static_cast<std::size_t>(c)]);
        if (cellVolumes_[static_cast<std::size_t>(c)] <= 0)
        {
            cfFatal("polyMesh: degenerate cell volume for cell " + std::to_string(c));
        }
    }

    distVec_.resize(static_cast<std::size_t>(nF));
    invDist_.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f)
    {
        const label o = owner_[static_cast<std::size_t>(f)];
        if (f < nInternalFaces())
        {
            const label nb = neighbour_[static_cast<std::size_t>(f)];
            distVec_[static_cast<std::size_t>(f)] = imageForward(f, cellCentres_[static_cast<std::size_t>(nb)])
                - cellCentres_[static_cast<std::size_t>(o)];
        }
        else
        {
            distVec_[static_cast<std::size_t>(f)] = faceCentres_[static_cast<std::size_t>(f)] - cellCentres_[static_cast<std::size_t>(o)];
        }
        const scalar d = mag(distVec_[static_cast<std::size_t>(f)]);
        if (d <= 0)
        {
            cfFatal("polyMesh: zero owner-neighbour distance at face " + std::to_string(f));
        }
        invDist_[static_cast<std::size_t>(f)] = 1.0 / d;
    }

    geomCalculated_ = true;
}

const Field<scalar>& polyMesh::cellVolumes() const { calcGeometry(); return cellVolumes_; }
const Field<Vector>& polyMesh::cellCentres() const { calcGeometry(); return cellCentres_; }
const Field<Vector>& polyMesh::faceCentres() const { calcGeometry(); return faceCentres_; }
const Field<Vector>& polyMesh::faceSf() const { calcGeometry(); return sf_; }
const Field<scalar>& polyMesh::faceAreas() const { calcGeometry(); return magSf_; }

Vector polyMesh::minX() const
{
    if (points_.empty()) cfFatal("polyMesh: minX of a mesh with no points");
    Vector m = points_[0];
    for (const Vector& p : points_)
    {
        m.x = std::min(m.x, p.x);
        m.y = std::min(m.y, p.y);
        m.z = std::min(m.z, p.z);
    }
    return m;
}

Vector polyMesh::maxX() const
{
    if (points_.empty()) cfFatal("polyMesh: maxX of a mesh with no points");
    Vector m = points_[0];
    for (const Vector& p : points_)
    {
        m.x = std::max(m.x, p.x);
        m.y = std::max(m.y, p.y);
        m.z = std::max(m.z, p.z);
    }
    return m;
}

void polyMesh::applyPeriodicImage(label face, const Vector& offset)
{
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic image on face " + std::to_string(face)
                + ", the mesh has " + std::to_string(nFaces()));
    }
    if (face >= nInternalFaces())
    {
        cfFatal("polyMesh: periodic image on boundary face " + std::to_string(face)
                + ": a periodic connection is an internal face whose neighbour"
                  " is reached through a translation");
    }
    std::size_t u = static_cast<std::size_t>(face);
    if (offset.x == 0.0 && offset.y == 0.0 && offset.z == 0.0)
    {
        cfFatal("polyMesh: periodic image of zero length at face "
                + std::to_string(face));
    }
    if (faceImage_[u].x != 0.0 || faceImage_[u].y != 0.0 || faceImage_[u].z != 0.0
        || faceRot_[u].angle != 0)
    {
        cfFatal("polyMesh: face " + std::to_string(face) + " is already periodic");
    }
    faceImage_[u] = offset;
    ++nPeriodic_;
    geomCalculated_ = false;
}

void polyMesh::setPeriodicImage(label face, const Vector& offset)
{
    applyPeriodicImage(face, offset);
}

const Vector& polyMesh::periodicImage(label face) const
{
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic image of face " + std::to_string(face)
                + ", the mesh has " + std::to_string(nFaces()) + " faces");
    }
    return faceImage_[static_cast<std::size_t>(face)];
}

namespace
{
/// Right-handed rotation of p by `angle` about the line through `centre` in
/// direction `axis` (Rodrigues). An isometry, which is what lets the cyclic
/// connection be validated by comparing areas at all.
Vector rotateAbout(const Vector& p, const Vector& axis, const Vector& centre, scalar angle)
{
    const scalar n = mag(axis);
    if (n == 0) return p;
    const Vector k = axis / n;
    const Vector v = p - centre;
    const scalar c = std::cos(angle), sn = std::sin(angle);
    return centre + v * c + cross(k, v) * sn + k * (dot(k, v) * (1 - c));
}
} // namespace

void polyMesh::setPeriodicRotation(label face, const Vector& axis,
                                   const Vector& centre, scalar angleRad)
{
    const std::size_t u = static_cast<std::size_t>(face);
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic rotation on out-of-range face " + std::to_string(face));
    }
    if (face < nInternalFaces() && neighbour_[u] == owner_[u])
    {
        cfFatal("polyMesh: periodic rotation connects a cell to itself at face "
                + std::to_string(face));
    }
    if (face >= nInternalFaces())
    {
        cfFatal("polyMesh: periodic rotation on boundary face " + std::to_string(face)
                + ": a periodic connection is an internal face whose neighbour is reached"
                  " through the transform");
    }
    if (mag(axis) <= 0)
    {
        cfFatal("polyMesh: periodic rotation at face " + std::to_string(face)
                + " has a zero axis");
    }
    if (angleRad == 0)
    {
        cfFatal("polyMesh: periodic rotation at face " + std::to_string(face)
                + " has a zero angle: use a translational periodic connection for that");
    }
    if (faceImage_[u].x != 0.0 || faceImage_[u].y != 0.0 || faceImage_[u].z != 0.0
        || faceRot_[u].angle != 0)
    {
        cfFatal("polyMesh: face " + std::to_string(face) + " is already periodic");
    }
    faceRot_[u] = PeriodicRotation{axis, centre, angleRad};
    ++nPeriodic_;
    ++nPeriodicRot_;
    geomCalculated_ = false;
}

Vector polyMesh::imageForward(label face, const Vector& p) const
{
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic image of face " + std::to_string(face)
                + ", the mesh has " + std::to_string(nFaces()) + " faces");
    }
    const std::size_t u = static_cast<std::size_t>(face);
    if (faceRot_[u].angle != 0) return rotateAbout(p, faceRot_[u].axis, faceRot_[u].centre, faceRot_[u].angle);
    return p + faceImage_[u];
}

Vector polyMesh::imageBack(label face, const Vector& p) const
{
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic image of face " + std::to_string(face)
                + ", the mesh has " + std::to_string(nFaces()) + " faces");
    }
    const std::size_t u = static_cast<std::size_t>(face);
    if (faceRot_[u].angle != 0) return rotateAbout(p, faceRot_[u].axis, faceRot_[u].centre, -faceRot_[u].angle);
    return p - faceImage_[u];
}

Vector polyMesh::imageVector(label face, const Vector& v) const
{
    if (face < 0 || face >= nFaces())
    {
        cfFatal("polyMesh: periodic image of face " + std::to_string(face)
                + ", the mesh has " + std::to_string(nFaces()) + " faces");
    }
    const std::size_t u = static_cast<std::size_t>(face);
    if (faceRot_[u].angle != 0) return rotateAbout(v, faceRot_[u].axis, Vector::zero(), faceRot_[u].angle);
    return v;
}

// ------------------------------------------------------------------
// 5.445 (increment 3, part 3): patch-level rotational cyclic
// ------------------------------------------------------------------

void polyMesh::setPatchCyclicRotation(label patchA, label patchB,
                                      const Vector& axis, const Vector& centre,
                                      scalar angleRad)
{
    if (patchA < 0 || patchA >= nPatches() || patchB < 0 || patchB >= nPatches())
    {
        cfFatal("polyMesh: cyclic pair (" + std::to_string(patchA) + ", "
                + std::to_string(patchB) + ") is outside the "
                + std::to_string(nPatches()) + " patches");
    }
    if (patchA == patchB)
    {
        cfFatal("polyMesh: patch '" + patches_[static_cast<std::size_t>(patchA)].name
                + "' cannot be its own cyclic partner: the turn would map the cut"
                  " onto itself, which is a reflection, not a rotation");
    }
    if (mag(axis) <= 0)
        cfFatal("polyMesh: cyclic pair has a zero axis");
    if (angleRad == 0)
        cfFatal("polyMesh: cyclic pair has a zero angle: that is a coincident patch");

    const Patch& a = patches_[static_cast<std::size_t>(patchA)];
    const Patch& b = patches_[static_cast<std::size_t>(patchB)];
    if (a.size != b.size)
    {
        cfFatal("polyMesh: cyclic pair '" + a.name + "'/" + b.name + "' has "
                + std::to_string(a.size) + " and " + std::to_string(b.size)
                + " faces: a rotation is a bijection, so the two sides must match");
    }
    if (a.size == 0)
        cfFatal("polyMesh: cyclic pair '" + a.name + "'/" + b.name + "' is empty");
    for (label patch : {patchA, patchB})
    {
        const Patch& pp = patches_[static_cast<std::size_t>(patch)];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
        {
            if (faceCyclic_[static_cast<std::size_t>(f)].partner >= 0)
            {
                cfFatal("polyMesh: cyclic pair '" + a.name + "'/" + b.name
                        + "' reuses an already-paired face");
            }
        }
    }

    // geometry for the match (lazy caches; pairing changes no geometry, so no
    // invalidation)
    const Field<Vector>& fc = faceCentres();
    const Field<Vector>& sfv = faceSf();

    // characteristic length of the pair for the match tolerance: the face
    // diagonal scale sqrt(area), against the sector radius
    scalar len = 0;
    for (label f = a.start; f < a.start + a.size; ++f)
        len = std::max(len, std::sqrt(magSf_[static_cast<std::size_t>(f)]));
    const scalar tol = 1e-7 * std::max(1.0, len);

    std::vector<char> used(static_cast<std::size_t>(b.size), 0);
    for (label f = a.start; f < a.start + a.size; ++f)
    {
        const std::size_t fu = static_cast<std::size_t>(f);
        const Vector want = rotateAbout(fc[fu], axis, centre, angleRad);
        label hit = -1;
        for (label g = b.start; g < b.start + b.size; ++g)
        {
            const std::size_t gu = static_cast<std::size_t>(g);
            if (used[static_cast<std::size_t>(g - b.start)]) continue;
            if (mag(fc[gu] - want) <= tol)
            {
                // an isometry carries the whole face, not just its centre:
                // equal areas, and the oriented normals must oppose once turned
                // (the two sides of a cut face each other across the domain).
                const Vector turned = rotateAbout(sfv[fu], axis, Vector::zero(), angleRad);
                const scalar area = magSf_[fu];
                if (std::abs(magSf_[gu] - area) > 1e-7 * std::max(1.0, area)
                    || dot(turned, sfv[gu]) > -0.99 * area * area)
                {
                    cfFatal("polyMesh: cyclic face " + std::to_string(f) + " found a"
                            " centre match at face " + std::to_string(g)
                            + " but the turned area/normal disagrees: the pair is not"
                              " a rigid rotation of each other");
                }
                hit = g;
                used[static_cast<std::size_t>(g - b.start)] = 1;
                break;
            }
        }
        if (hit < 0)
        {
            cfFatal("polyMesh: cyclic face " + std::to_string(f) + " of patch '" + a.name
                    + "' has no partner in patch '" + b.name + "' after the turn:"
                      " the two cuts are not a rotational match");
        }
        // store the turn that brings the PARTNER side into THIS face's frame:
        // for an A face that is -angle (B = +angle(A)); for the B face +angle.
        faceCyclic_[fu] = CyclicFace{hit, axis, centre, -angleRad};
        faceCyclic_[static_cast<std::size_t>(hit)] = CyclicFace{f, axis, centre, angleRad};
        nCyclic_ += 2;
    }
}

label polyMesh::cyclicPartner(label face) const
{
    if (face < 0 || face >= nFaces()) return -1;
    return faceCyclic_[static_cast<std::size_t>(face)].partner;
}

Vector polyMesh::cyclicImage(label face, const Vector& p) const
{
    const std::size_t u = static_cast<std::size_t>(face);
    const CyclicFace& c = faceCyclic_[u];
    if (c.partner < 0)
        cfFatal("polyMesh: cyclicImage on unpaired face " + std::to_string(face));
    return rotateAbout(p, c.axis, c.centre, c.angle);
}

Vector polyMesh::cyclicImageVector(label face, const Vector& v) const
{
    const std::size_t u = static_cast<std::size_t>(face);
    const CyclicFace& c = faceCyclic_[u];
    if (c.partner < 0)
        cfFatal("polyMesh: cyclicImageVector on unpaired face " + std::to_string(face));
    return rotateAbout(v, c.axis, Vector::zero(), c.angle);
}

scalar polyMesh::cyclicWeight(label face) const
{
    const std::size_t u = static_cast<std::size_t>(face);
    const CyclicFace& c = faceCyclic_[u];
    if (c.partner < 0)
        cfFatal("polyMesh: cyclicWeight on unpaired face " + std::to_string(face));
    const label o = owner_[u];
    const label po = owner_[static_cast<std::size_t>(c.partner)];
    const Vector d = cyclicImage(face, cellCentres()[static_cast<std::size_t>(po)])
        - cellCentres()[static_cast<std::size_t>(o)];
    const scalar d2 = dot(d, d);
    if (d2 <= 0)
        cfFatal("polyMesh: cyclic face " + std::to_string(face)
                + " has its owner and its partner's image at the same point");
    const scalar w = dot(faceCentres()[u] - cellCentres()[static_cast<std::size_t>(o)], d) / d2;
    return std::min(1.0, std::max(0.0, w));
}

void polyMesh::movePoints(const Field<Vector>& newPoints)
{
    if (newPoints.size() != points_.size())
        cfFatal("polyMesh::movePoints: point count changed; topology is fixed in ALE");
    points_ = newPoints;
    // Invalidate every lazy cache. The next cellVolumes()/faceSf()/... call
    // recomputes all geometry from the new points, so the caller always sees
    // a consistent moving mesh.
    geomCalculated_ = false;
}

} // namespace cf
