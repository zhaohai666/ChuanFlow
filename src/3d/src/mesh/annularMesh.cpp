#include "cf/fvm/AnnularMesh.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>
#include <vector>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

constexpr scalar piScalar = 3.14159265358979323846;

struct FaceRef
{
    std::vector<label> verts;
    label owner = -1;
    label nbr = -1;
};

using FaceKey = std::tuple<label, label, label, label>;

FaceKey makeKey(const std::vector<label>& v)
{
    std::vector<label> s = v;
    std::sort(s.begin(), s.end());
    return {s[0], s[1], s[2], s[3]};
}

} // namespace

void AnnularSpec::validate(const std::string& who) const
{
    if (!std::isfinite(r0) || !std::isfinite(r1) || !(r0 > 0) || !(r1 > r0))
        cfFatal(who + ": annulus needs 0 < r0 < r1 (got " + std::to_string(r0)
                + " .. " + std::to_string(r1) + ")");
    if (!std::isfinite(z0) || !std::isfinite(z1) || !(z1 > z0))
        cfFatal(who + ": annulus needs z0 < z1");
    if (nr < 1 || nt < 3 || nz < 1)
        cfFatal(who + ": annulus cells need nr >= 1, nt >= 3, nz >= 1");
    if (!std::isfinite(centre.x) || !std::isfinite(centre.y))
        cfFatal(who + ": annulus centre must be finite");
}

AnnularSpec readAnnularSpec(const Dictionary& dict, const std::string& who)
{
    AnnularSpec s;
    if (dict.has("centre"))
    {
        const auto c = dict.getScalarList("centre");
        if (c.size() != 2)
            cfFatal(who + ": centre needs two components (x y)");
        s.centre = Vector{c[0], c[1], 0.0};
    }
    const auto r = dict.getScalarList("r");
    if (r.size() != 2) cfFatal(who + ": needs r (r0 r1)");
    s.r0 = r[0];
    s.r1 = r[1];
    const auto z = dict.getScalarList("z");
    if (z.size() != 2) cfFatal(who + ": needs z (z0 z1)");
    s.z0 = z[0];
    s.z1 = z[1];
    const auto n = dict.getScalarList("cells");
    if (n.size() != 3) cfFatal(who + ": needs cells (nr nt nz)");
    s.nr = static_cast<label>(n[0]);
    s.nt = static_cast<label>(n[1]);
    s.nz = static_cast<label>(n[2]);
    if (dict.has("inner"))
    {
        const Dictionary& d = dict.getDict("inner");
        s.innerName = d.getWordOr("name", s.innerName);
        s.innerType = d.getWordOr("type", s.innerType);
    }
    if (dict.has("outer"))
    {
        const Dictionary& d = dict.getDict("outer");
        s.outerName = d.getWordOr("name", s.outerName);
        s.outerType = d.getWordOr("type", s.outerType);
    }
    if (dict.has("back"))
    {
        const Dictionary& d = dict.getDict("back");
        s.backName = d.getWordOr("name", s.backName);
        s.backType = d.getWordOr("type", s.backType);
    }
    if (dict.has("front"))
    {
        const Dictionary& d = dict.getDict("front");
        s.frontName = d.getWordOr("name", s.frontName);
        s.frontType = d.getWordOr("type", s.frontType);
    }
    s.validate(who);
    return s;
}

polyMesh buildAnnularMesh(const AnnularSpec& spec)
{
    spec.validate("annularMesh");
    const label nr = spec.nr, nt = spec.nt, nz = spec.nz;
    const std::size_t nPts = static_cast<std::size_t>(nr + 1)
                           * static_cast<std::size_t>(nt)
                           * static_cast<std::size_t>(nz + 1);
    Field<Vector> points(nPts, Vector::zero());
    auto pointAt = [&](label i, label k, label l) -> label
    {
        return static_cast<label>(static_cast<std::size_t>(i)
            + static_cast<std::size_t>(nr + 1)
                * (static_cast<std::size_t>(k)
                   + static_cast<std::size_t>(nt) * static_cast<std::size_t>(l)));
    };
    auto cellId = [&](label i, label k, label l) -> label
    {
        return static_cast<label>(static_cast<std::size_t>(i)
            + static_cast<std::size_t>(nr)
                * (static_cast<std::size_t>(k)
                   + static_cast<std::size_t>(nt) * static_cast<std::size_t>(l)));
    };
    auto radiusAt = [&](label i) -> scalar
    {
        return spec.r0 + (spec.r1 - spec.r0)
               * static_cast<scalar>(i) / static_cast<scalar>(nr);
    };
    for (label l = 0; l <= nz; ++l)
    {
        const scalar z = spec.z0 + (spec.z1 - spec.z0)
                         * static_cast<scalar>(l) / static_cast<scalar>(nz);
        for (label k = 0; k < nt; ++k)
        {
            const scalar th = 2.0 * piScalar * static_cast<scalar>(k)
                              / static_cast<scalar>(nt);
            const scalar c = std::cos(th), s = std::sin(th);
            for (label i = 0; i <= nr; ++i)
            {
                const scalar r = radiusAt(i);
                points[static_cast<std::size_t>(pointAt(i, k, l))] =
                    Vector{spec.centre.x + r * c, spec.centre.y + r * s, z};
            }
        }
    }

    std::map<FaceKey, std::size_t> faceIndex;
    std::vector<FaceRef> faceRefs;
    auto addFace = [&](const std::vector<label>& verts, label owner)
    {
        const FaceKey key = makeKey(verts);
        auto it = faceIndex.find(key);
        if (it == faceIndex.end())
        {
            faceIndex.emplace(key, faceRefs.size());
            faceRefs.push_back({verts, owner, -1});
        }
        else
        {
            FaceRef& fr = faceRefs[it->second];
            if (fr.nbr != -1) cfFatal("annularMesh: non-manifold face");
            fr.nbr = owner;
        }
    };

    for (label l = 0; l < nz; ++l)
    {
        for (label k = 0; k < nt; ++k)
        {
            const label kn = (k + 1) % nt;
            for (label i = 0; i < nr; ++i)
            {
                const label c = cellId(i, k, l);
                const label v000 = pointAt(i, k, l);
                const label v100 = pointAt(i + 1, k, l);
                const label v010 = pointAt(i, kn, l);
                const label v110 = pointAt(i + 1, kn, l);
                const label v001 = pointAt(i, k, l + 1);
                const label v101 = pointAt(i + 1, k, l + 1);
                const label v011 = pointAt(i, kn, l + 1);
                const label v111 = pointAt(i + 1, kn, l + 1);
                addFace({v000, v010, v011, v001}, c); // inner radial
                addFace({v100, v110, v111, v101}, c); // outer radial
                addFace({v000, v100, v101, v001}, c); // theta low
                addFace({v010, v110, v111, v011}, c); // theta high
                addFace({v000, v100, v110, v010}, c); // z low
                addFace({v001, v101, v111, v011}, c); // z high
            }
        }
    }

    std::vector<FaceRef> internal;
    std::vector<FaceRef> inner, outer, back, front;
    // Classify boundary faces by their radial/z position: the face vertex
    // average is exact for these planar rectangular faces.
    for (auto& fr : faceRefs)
    {
        if (fr.nbr != -1)
        {
            if (fr.owner > fr.nbr) std::swap(fr.owner, fr.nbr);
            internal.push_back(fr);
            continue;
        }
        Vector c = Vector::zero();
        for (const label v : fr.verts)
            c = c + points[static_cast<std::size_t>(v)];
        c = c / static_cast<scalar>(fr.verts.size());
        // Radial faces are chordal planes: all their vertices sit at the same
        // radius r0 or r1 even though the face centre is closer to the axis.
        const Vector& p0 = points[static_cast<std::size_t>(fr.verts[0])];
        const scalar rv = std::sqrt((p0.x - spec.centre.x) * (p0.x - spec.centre.x)
                                  + (p0.y - spec.centre.y) * (p0.y - spec.centre.y));
        const scalar tol = 1e-10 * std::max({spec.r1, spec.z1 - spec.z0, 1.0});
        if (std::abs(c.z - spec.z0) < tol) back.push_back(fr);
        else if (std::abs(c.z - spec.z1) < tol) front.push_back(fr);
        else if (std::abs(rv - spec.r0) < tol
                 && std::abs(rv - spec.r0) < std::abs(rv - spec.r1)) inner.push_back(fr);
        else if (std::abs(rv - spec.r1) < tol) outer.push_back(fr);
        else cfFatal("annularMesh: boundary face not on any declared surface");
    }

    std::vector<std::vector<label>> faces;
    Field<label> owner, neighbour;
    std::vector<polyMesh::Patch> patches;
    faces.reserve(faceRefs.size());
    for (const auto& fr : internal)
    {
        faces.push_back(fr.verts);
        owner.push_back(fr.owner);
        neighbour.push_back(fr.nbr);
    }
    struct Group
    {
        std::vector<FaceRef>* list;
        const std::string* name;
        const std::string* type;
    };
    Group groups[4] = {{&inner, &spec.innerName, &spec.innerType},
                       {&outer, &spec.outerName, &spec.outerType},
                       {&back, &spec.backName, &spec.backType},
                       {&front, &spec.frontName, &spec.frontType}};
    for (const Group& g : groups)
    {
        if (g.list->empty()) continue;
        polyMesh::Patch p;
        p.name = *g.name;
        p.type = *g.type;
        p.start = static_cast<label>(faces.size());
        p.size = static_cast<label>(g.list->size());
        for (const auto& fr : *g.list)
        {
            faces.push_back(fr.verts);
            owner.push_back(fr.owner);
        }
        patches.push_back(std::move(p));
    }
    return polyMesh(std::move(points), std::move(faces), std::move(owner),
                    std::move(neighbour), std::move(patches));
}

} // namespace cf
