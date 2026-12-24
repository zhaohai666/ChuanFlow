#include "cf/fvm/PolyhedralAmr.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <string>

#include "cf/common/Error.h"

namespace cf
{
namespace
{
struct FaceEntry
{
    label cell = -1;
    std::vector<label> verts;
    label patch = -1;
};

using Key = std::vector<label>;

Key makeKey(const std::vector<label>& v)
{
    if (v.size() < 3) cfFatal("polyhedralAmr: child face needs at least three vertices");
    Key k(v.begin(), v.end());
    std::sort(k.begin(), k.end());
    return k;
}

Vector faceNormal(const std::vector<label>& v, const std::vector<Vector>& pts)
{
    const Vector a = pts[static_cast<std::size_t>(v[1])] - pts[static_cast<std::size_t>(v[0])];
    const Vector b = pts[static_cast<std::size_t>(v[2])] - pts[static_cast<std::size_t>(v[0])];
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

void addOrientedTetFaces(const std::array<label, 4>& n, const std::vector<Vector>& pts,
                         label basePatch, label cell, std::vector<FaceEntry>& out)
{
    const std::array<std::array<int, 3>, 4> trips{{{1, 2, 3}, {0, 2, 3}, {0, 1, 3}, {0, 1, 2}}};
    const std::array<int, 4> opposite{{0, 1, 2, 3}};
    for (int q = 0; q < 4; ++q)
    {
        std::vector<label> f{n[static_cast<std::size_t>(trips[static_cast<std::size_t>(q)][0])],
                             n[static_cast<std::size_t>(trips[static_cast<std::size_t>(q)][1])],
                             n[static_cast<std::size_t>(trips[static_cast<std::size_t>(q)][2])]};
        Vector c = Vector::zero();
        for (label v : f) c = c + pts[static_cast<std::size_t>(v)];
        c = c / 3.0;
        const Vector opp = pts[static_cast<std::size_t>(n[static_cast<std::size_t>(opposite[static_cast<std::size_t>(q)])])];
        Vector nrm = faceNormal(f, pts);
        if ((c - opp).x * nrm.x + (c - opp).y * nrm.y + (c - opp).z * nrm.z < 0)
            std::swap(f[1], f[2]);
        out.push_back(FaceEntry{cell, std::move(f), q == 0 ? basePatch : -1});
    }
}

scalar cellVolumeFromFaces(const std::vector<FaceEntry>& entries, label cell,
                           const std::vector<Vector>& pts)
{
    // Divergence theorem around the cell centroid, using each outward face.
    // The cell centroid is not known before its faces; use origin-averaged
    // tetrahedra (p0, p1, p2, 0) with signed orientation instead.
    scalar vol = 0;
    for (const FaceEntry& e : entries)
    {
        if (e.cell != cell) continue;
        const Vector& a = pts[static_cast<std::size_t>(e.verts[0])];
        const Vector& b = pts[static_cast<std::size_t>(e.verts[1])];
        const Vector& c = pts[static_cast<std::size_t>(e.verts[2])];
        vol += (a.x * (b.y * c.z - b.z * c.y)
              - a.y * (b.x * c.z - b.z * c.x)
              + a.z * (b.x * c.y - b.y * c.x)) / 6.0;
    }
    return vol;
}
} // namespace

std::vector<char> PolyhedralAmr::selectByBox(const polyMesh& mesh,
                                             const Vector& lo, const Vector& hi)
{
    std::vector<char> sel(static_cast<std::size_t>(mesh.nCells()), 0);
    const auto& cc = mesh.cellCentres();
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const Vector& p = cc[static_cast<std::size_t>(c)];
        sel[static_cast<std::size_t>(c)] =
            (p.x >= lo.x - 1e-12 && p.x <= hi.x + 1e-12
          && p.y >= lo.y - 1e-12 && p.y <= hi.y + 1e-12
          && p.z >= lo.z - 1e-12 && p.z <= hi.z + 1e-12) ? 1 : 0;
    }
    return sel;
}

PolyhedralAmrOptions PolyhedralAmr::parse(const Dictionary& d)
{
    PolyhedralAmrOptions o;
    for (const auto& k : d.keys())
        if (k != "all" && k != "box") cfFatal("polyAmr: unknown key '" + k + "'");
    if (d.has("all"))
    {
        const auto w = d.getWord("all");
        if (w != "true" && w != "false") cfFatal("polyAmr: all must be true or false");
        o.all = (w == "true");
    }
    if (!o.all)
    {
        if (!d.has("box")) cfFatal("polyAmr: needs box (lo hi) or all true");
        const auto b = d.getScalarList("box");
        if (b.size() != 6) cfFatal("polyAmr: box needs six numbers (x0 y0 z0 x1 y1 z1)");
        o.boxLo = {b[0], b[1], b[2]};
        o.boxHi = {b[3], b[4], b[5]};
        if (o.boxHi.x <= o.boxLo.x || o.boxHi.y <= o.boxLo.y || o.boxHi.z <= o.boxLo.z)
            cfFatal("polyAmr: box upper corner must exceed lower corner");
    }
    return o;
}

PolyhedralAmrResult PolyhedralAmr::refine(const polyMesh& mesh,
                                          const std::vector<char>& selected)
{
    if (selected.size() != static_cast<std::size_t>(mesh.nCells()))
        cfFatal("polyhedralAmr: selection size differs from cell count");
    PolyhedralAmrResult r;
    r.originalCells = mesh.nCells();
    std::vector<Vector> pts(mesh.points().begin(), mesh.points().end());
    const auto& faces = mesh.faces();
    const auto& owner = mesh.owner();
    const auto& neigh = mesh.neighbour();
    const auto& fPatch = mesh.facePatchMap();

    std::vector<label> selectedCellOf(mesh.nFaces(), 0);
    std::vector<label> faceCentre(mesh.nFaces(), -1);
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        if (!selected[static_cast<std::size_t>(c)]) continue;
        ++r.selectedCells;
        ++selectedCellOf[static_cast<std::size_t>(c)];
        for (label f : mesh.cells()[static_cast<std::size_t>(c)])
        {
            if (faceCentre[static_cast<std::size_t>(f)] < 0)
            {
                faceCentre[static_cast<std::size_t>(f)] = static_cast<label>(pts.size());
                pts.push_back(mesh.faceCentres()[static_cast<std::size_t>(f)]);
            }
        }
    }
    if (r.selectedCells == 0)
    {
        r.mesh = mesh;
        r.originalVolume = 0;
        for (scalar v : mesh.cellVolumes()) r.originalVolume += v;
        r.newVolume = r.originalVolume;
        r.newCells = mesh.nCells();
        r.newPoints = mesh.nPoints();
        r.newFaces = mesh.nFaces();
        r.newInternalFaces = mesh.nInternalFaces();
        r.newBoundaryFaces = mesh.nBoundaryFaces();
        r.originalBoundaryArea = 0;
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
            r.originalBoundaryArea += mesh.faceAreas()[static_cast<std::size_t>(f)];
        r.newBoundaryArea = r.originalBoundaryArea;
        r.minVolume = mesh.cellVolumes().empty() ? 0 : *std::min_element(mesh.cellVolumes().begin(), mesh.cellVolumes().end());
        return r;
    }

    std::vector<std::vector<FaceEntry>> cellFaces;
    cellFaces.resize(static_cast<std::size_t>(mesh.nCells()));
    label nextCell = 0;

    // Unselected cells: keep their polyhedral shape, but replace any shared
    // face with a selected neighbour by the same face-centre triangle fan.
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        if (selected[static_cast<std::size_t>(c)]) continue;
        const label newId = nextCell++;
        for (label f : mesh.cells()[static_cast<std::size_t>(c)])
        {
            const bool isOwner = owner[static_cast<std::size_t>(f)] == c;
            bool touched = false;
            {
                const label other = isOwner ? (f < mesh.nInternalFaces() ? neigh[static_cast<std::size_t>(f)] : -1)
                                            : owner[static_cast<std::size_t>(f)];
                touched = other >= 0 && selected[static_cast<std::size_t>(other)];
            }
            const auto& fv = faces[static_cast<std::size_t>(f)];
            std::vector<label> oriented(fv.begin(), fv.end());
            if (!isOwner) std::reverse(oriented.begin(), oriented.end());
            if (!touched)
            {
                cellFaces[static_cast<std::size_t>(newId)].push_back(
                    FaceEntry{newId, std::move(oriented), fPatch[static_cast<std::size_t>(f)]});
            }
            else
            {
                const label fc = faceCentre[static_cast<std::size_t>(f)];
                for (std::size_t e = 0; e < oriented.size(); ++e)
                {
                    std::vector<label> tri{fc, oriented[e], oriented[(e + 1) % oriented.size()]};
                    cellFaces[static_cast<std::size_t>(newId)].push_back(
                        FaceEntry{newId, std::move(tri), fPatch[static_cast<std::size_t>(f)]});
                }
            }
        }
    }

    // Selected cells: one cell centre, tets over the face-centre fan.
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        if (!selected[static_cast<std::size_t>(c)]) continue;
        const label cc = static_cast<label>(pts.size());
        pts.push_back(mesh.cellCentres()[static_cast<std::size_t>(c)]);
        for (label f : mesh.cells()[static_cast<std::size_t>(c)])
        {
            const bool isOwner = owner[static_cast<std::size_t>(f)] == c;
            const auto& fv = faces[static_cast<std::size_t>(f)];
            std::vector<label> oriented(fv.begin(), fv.end());
            if (!isOwner) std::reverse(oriented.begin(), oriented.end());
            const label fc = faceCentre[static_cast<std::size_t>(f)];
            const label basePatch = fPatch[static_cast<std::size_t>(f)];
            for (std::size_t e = 0; e < oriented.size(); ++e)
            {
                const label a = oriented[e];
                const label b = oriented[(e + 1) % oriented.size()];
                const label newId = nextCell++;
                std::array<label, 4> nodes{cc, fc, a, b};
                const Vector& p0 = pts[static_cast<std::size_t>(cc)];
                const Vector& p1 = pts[static_cast<std::size_t>(fc)];
                const Vector& p2 = pts[static_cast<std::size_t>(a)];
                const Vector& p3 = pts[static_cast<std::size_t>(b)];
                const Vector u{p1.x - p0.x, p1.y - p0.y, p1.z - p0.z};
                const Vector v{p2.x - p0.x, p2.y - p0.y, p2.z - p0.z};
                const Vector w{p3.x - p0.x, p3.y - p0.y, p3.z - p0.z};
                const scalar sixVol = u.x * (v.y * w.z - v.z * w.y)
                                    - u.y * (v.x * w.z - v.z * w.x)
                                    + u.z * (v.x * w.y - v.y * w.x);
                if (std::abs(sixVol) < 1e-20)
                    cfFatal("polyhedralAmr: degenerate tetrahedron from non-star-shaped cell");
                if (sixVol < 0) std::swap(nodes[2], nodes[3]);
                cellFaces.resize(static_cast<std::size_t>(newId + 1));
                addOrientedTetFaces(nodes, pts, basePatch, newId,
                                    cellFaces[static_cast<std::size_t>(newId)]);
            }
        }
    }
    r.newCells = nextCell;
    cellFaces.resize(static_cast<std::size_t>(nextCell));

    std::map<Key, std::vector<FaceEntry>> byKey;
    for (label c = 0; c < nextCell; ++c)
        for (const FaceEntry& e : cellFaces[static_cast<std::size_t>(c)])
            byKey[makeKey(e.verts)].push_back(e);

    std::vector<std::vector<label>> internalFaces;
    std::vector<label> internalOwner, internalNeighbour;
    struct BoundaryFace { label owner = -1; std::vector<label> verts; };
    std::map<label, std::vector<BoundaryFace>> boundaryByPatch;
    for (auto& kv : byKey)
    {
        auto& es = kv.second;
        if (es.size() == 1)
        {
            if (es[0].patch < 0)
                cfFatal("polyhedralAmr: unpaired internal face (open mesh)");
            boundaryByPatch[es[0].patch].push_back(BoundaryFace{es[0].cell, es[0].verts});
        }
        else if (es.size() == 2)
        {
            const FaceEntry* a = &es[0];
            const FaceEntry* b = &es[1];
            if (a->cell == b->cell)
                cfFatal("polyhedralAmr: duplicate face inside one cell");
            // The owner side is the lower cell id; its outward orientation is
            // the polyMesh owner->neighbour orientation.
            const FaceEntry* o = a->cell < b->cell ? a : b;
            const FaceEntry* n = a->cell < b->cell ? b : a;
            Vector no = faceNormal(o->verts, pts);
            Vector nn = faceNormal(n->verts, pts);
            if (no.x * nn.x + no.y * nn.y + no.z * nn.z >= 0)
                cfFatal("polyhedralAmr: adjacent cells agree on face normal");
            internalFaces.push_back(o->verts);
            internalOwner.push_back(o->cell);
            internalNeighbour.push_back(n->cell);
        }
        else
        {
            cfFatal("polyhedralAmr: non-manifold face shared by more than two cells");
        }
    }

    const label nInternalFaces = static_cast<label>(internalOwner.size());
    std::vector<std::vector<label>> allFaces = std::move(internalFaces);
    std::vector<label> allOwner = std::move(internalOwner);
    std::vector<label> allNeighbour = std::move(internalNeighbour);
    std::vector<polyMesh::Patch> patches;
    for (const auto& oldPatch : mesh.patches())
    {
        const auto it = boundaryByPatch.find(mesh.patchIdByName(oldPatch.name));
        if (it == boundaryByPatch.end()) continue;
        polyMesh::Patch p;
        p.name = oldPatch.name;
        p.type = oldPatch.type;
        p.start = static_cast<label>(allFaces.size());
        p.size = static_cast<label>(it->second.size());
        for (auto& bf : it->second)
        {
            allFaces.push_back(std::move(bf.verts));
            allOwner.push_back(bf.owner);
        }
        patches.push_back(std::move(p));
    }

    // Every boundary face must belong to a declared patch.
    label accounted = 0;
    for (const auto& p : patches) accounted += p.size;
    if (accounted != static_cast<label>(allFaces.size()) - nInternalFaces)
        cfFatal("polyhedralAmr: boundary face carries an unknown patch id");

    Field<Vector> pointField(pts.size(), Vector::zero());
    for (std::size_t i = 0; i < pts.size(); ++i) pointField[i] = pts[i];
    Field<label> ownerField(allOwner.size(), 0);
    for (std::size_t i = 0; i < allOwner.size(); ++i) ownerField[i] = allOwner[i];
    Field<label> neighbourField(allNeighbour.size(), 0);
    for (std::size_t i = 0; i < allNeighbour.size(); ++i) neighbourField[i] = allNeighbour[i];
    r.mesh.emplace(std::move(pointField), std::move(allFaces),
                   std::move(ownerField), std::move(neighbourField), std::move(patches),
                   std::vector<std::pair<label, Vector>>{});

    r.newPoints = r.mesh->nPoints();
    r.newFaces = r.mesh->nFaces();
    r.newInternalFaces = r.mesh->nInternalFaces();
    r.newBoundaryFaces = r.mesh->nBoundaryFaces();
    r.originalVolume = 0;
    for (scalar v : mesh.cellVolumes()) r.originalVolume += v;
    r.newVolume = 0;
    r.minVolume = 1e300;
    for (scalar v : r.mesh->cellVolumes())
    {
        r.newVolume += v;
        r.minVolume = std::min(r.minVolume, v);
    }
    r.volumeError = std::abs(r.newVolume - r.originalVolume);
    r.originalBoundaryArea = 0;
    for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
        r.originalBoundaryArea += mesh.faceAreas()[static_cast<std::size_t>(f)];
    r.newBoundaryArea = 0;
    for (label f = r.mesh->nInternalFaces(); f < r.mesh->nFaces(); ++f)
        r.newBoundaryArea += r.mesh->faceAreas()[static_cast<std::size_t>(f)];
    return r;
}

} // namespace cf
