#include "cf/fvm/PolyMesh.h"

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
    faceImage_.assign(static_cast<std::size_t>(nFaces()), Vector::zero());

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
    geomCalculated_ = true;

    const label nF = nFaces();

    // face centres and raw fan normals
    faceCentres_.resize(static_cast<std::size_t>(nF));
    sf_.resize(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f)
    {
        const auto& verts = faces_[static_cast<std::size_t>(f)];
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
                += faceCentres_[static_cast<std::size_t>(f)] - faceImage_[static_cast<std::size_t>(f)];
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
            d = est[static_cast<std::size_t>(nb)] + faceImage_[static_cast<std::size_t>(f)]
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
        const Vector shiftN = faceImage_[static_cast<std::size_t>(f)];
        auto fanOf = [&](const Vector& shift, scalar& fv, Vector& fm, Vector& raw)
        {
            fv = 0;
            fm = Vector::zero();
            raw = Vector::zero();
            const Vector w0 = points_[static_cast<std::size_t>(verts[0])] - shift;
            for (std::size_t i = 1; i + 1 < verts.size(); ++i)
            {
                const Vector pi = points_[verts[i]] - shift;
                const Vector pj = points_[verts[i + 1]] - shift;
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
        fanOf(Vector::zero(), fv, fm, raw);
        // fan orientation may agree or disagree with the oriented normal;
        // match sign against dot(rawNormal, Sf)
        const scalar s = dot(raw, sf_[static_cast<std::size_t>(f)]) >= 0 ? 1.0 : -1.0;
        const label o = owner_[static_cast<std::size_t>(f)];
        cellVolumes_[static_cast<std::size_t>(o)] += s * fv;
        moment[static_cast<std::size_t>(o)] += fm * s;
        if (f < nInternalFaces())
        {
            const label nb = neighbour_[static_cast<std::size_t>(f)];
            if (shiftN.x != 0.0 || shiftN.y != 0.0 || shiftN.z != 0.0)
            {
                scalar fvN = 0;
                Vector fmN = Vector::zero();
                Vector rawN = Vector::zero();
                fanOf(shiftN, fvN, fmN, rawN);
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
            distVec_[static_cast<std::size_t>(f)] = cellCentres_[static_cast<std::size_t>(nb)]
                + faceImage_[static_cast<std::size_t>(f)]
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
}

const Field<scalar>& polyMesh::cellVolumes() const { calcGeometry(); return cellVolumes_; }
const Field<Vector>& polyMesh::cellCentres() const { calcGeometry(); return cellCentres_; }
const Field<Vector>& polyMesh::faceCentres() const { calcGeometry(); return faceCentres_; }
const Field<Vector>& polyMesh::faceSf() const { calcGeometry(); return sf_; }
const Field<scalar>& polyMesh::faceAreas() const { calcGeometry(); return magSf_; }

Vector polyMesh::minX() const
{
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
    if (faceImage_[u].x != 0.0 || faceImage_[u].y != 0.0 || faceImage_[u].z != 0.0)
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
    return faceImage_[static_cast<std::size_t>(face)];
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
