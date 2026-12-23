#include "cf/fvm/StlGeometry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <queue>
#include <sstream>
#include <tuple>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

struct GridKey
{
    long long x, y, z;
    bool operator<(const GridKey& o) const
    {
        return std::tie(x, y, z) < std::tie(o.x, o.y, o.z);
    }
};

GridKey gridKey(const Vector& p, scalar tol)
{
    return GridKey{static_cast<long long>(std::floor(p.x / tol)),
                   static_cast<long long>(std::floor(p.y / tol)),
                   static_cast<long long>(std::floor(p.z / tol))};
}

scalar triArea(const StlTriangle& t)
{
    return 0.5 * static_cast<scalar>(mag(cross(t.b - t.a, t.c - t.a)));
}

/// Signed volume contribution relative to the origin.
scalar triVolume(const StlTriangle& t)
{
    return static_cast<scalar>(dot(t.a, cross(t.b, t.c))) / 6.0;
}

} // namespace

std::vector<StlTriangle> readAsciiStl(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in) cfFatal("stlRepair: cannot open input '" + path + "'");
    std::ostringstream ss;
    ss << in.rdbuf();
    const std::string text = ss.str();
    if (text.find('\0') != std::string::npos || text.empty())
        cfFatal("stlRepair: input is empty or binary (ASCII STL required)");
    std::istringstream ts(text);
    std::string tok;
    if (!(ts >> tok) || tok != "solid")
        cfFatal("stlRepair: ASCII STL must start with 'solid'");
    {
        std::string name;
        std::getline(ts, name);
    }

    std::vector<StlTriangle> tris;
    std::vector<Vector> pending;
    bool inFacet = false;
    while (ts >> tok)
    {
        if (tok == "facet")
        {
            if (inFacet) cfFatal("stlRepair: nested facet");
            // skip "normal nx ny nz"
            std::string nk;
            ts >> nk;
            if (nk != "normal") cfFatal("stlRepair: facet expects 'normal'");
            double nx, ny, nz;
            if (!(ts >> nx >> ny >> nz) || !std::isfinite(nx)
                || !std::isfinite(ny) || !std::isfinite(nz))
                cfFatal("stlRepair: malformed facet normal");
            inFacet = true;
            pending.clear();
        }
        else if (tok == "vertex")
        {
            if (!inFacet) cfFatal("stlRepair: vertex outside facet");
            double x, y, z;
            if (!(ts >> x >> y >> z)) cfFatal("stlRepair: malformed vertex");
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
                cfFatal("stlRepair: non-finite vertex coordinate");
            pending.push_back(Vector{x, y, z});
            if (pending.size() > 3) cfFatal("stlRepair: facet with >3 vertices");
        }
        else if (tok == "endfacet")
        {
            if (!inFacet || pending.size() != 3)
                cfFatal("stlRepair: endfacet without three vertices");
            tris.push_back(StlTriangle{pending[0], pending[1], pending[2]});
            inFacet = false;
        }
        else if (tok == "outer")
        {
            std::string loop;
            if (!(ts >> loop) || loop != "loop")
                cfFatal("stlRepair: expected 'outer loop'");
        }
        else if (tok == "endloop")
        {
        }
        else if (tok == "endsolid")
        {
            std::string rest;
            std::getline(ts, rest);
            break;
        }
        else if (tok == "solid")
        {
            cfFatal("stlRepair: unexpected nested solid");
        }
        else
        {
            cfFatal("stlRepair: unexpected token '" + tok + "'");
        }
    }
    if (inFacet) cfFatal("stlRepair: unterminated facet");
    if (tris.empty()) cfFatal("stlRepair: STL contains no facets");
    return tris;
}

StlRepairResult repairStl(const std::vector<StlTriangle>& raw, scalar tolerance)
{
    if (!(tolerance > 0) || !std::isfinite(tolerance))
        cfFatal("stlRepair: tolerance must be finite and > 0");
    StlRepairResult out;
    out.stats.trianglesIn = static_cast<int>(raw.size());
    out.stats.verticesRaw = 3 * out.stats.trianglesIn;

    // 1) weld vertices within tolerance using a 27-neighbour spatial hash.
    std::map<GridKey, std::vector<int>> buckets;
    std::vector<Vector> verts;
    const scalar tol2 = tolerance * tolerance;
    auto weld = [&](const Vector& p) -> int {
        const GridKey k = gridKey(p, tolerance);
        for (long long dx = -1; dx <= 1; ++dx)
            for (long long dy = -1; dy <= 1; ++dy)
                for (long long dz = -1; dz <= 1; ++dz)
                {
                    const auto it = buckets.find(GridKey{k.x + dx, k.y + dy, k.z + dz});
                    if (it == buckets.end()) continue;
                    for (int id : it->second)
                        if (mag2(verts[static_cast<std::size_t>(id)] - p) <= tol2)
                            return id;
                }
        const int id = static_cast<int>(verts.size());
        verts.push_back(p);
        buckets[k].push_back(id);
        return id;
    };

    struct Work
    {
        StlTriangle t;
        int a, b, c;
    };
    std::vector<Work> work;
    for (const StlTriangle& t : raw)
    {
        const int ia = weld(t.a), ib = weld(t.b), ic = weld(t.c);
        if (ia == ib || ib == ic || ia == ic)
        {
            ++out.stats.droppedDegenerate;
            continue;
        }
        const Vector ta = verts[static_cast<std::size_t>(ia)];
        const Vector tb = verts[static_cast<std::size_t>(ib)];
        const Vector tc = verts[static_cast<std::size_t>(ic)];
        const scalar lmax = std::max(
            std::max(mag(tb - ta), mag(tc - ta)), mag(tc - tb));
        if (triArea(StlTriangle{ta, tb, tc}) <= 1e-14 * std::max(scalar(1), lmax * lmax))
        {
            ++out.stats.droppedDegenerate;
            continue;
        }
        work.push_back(Work{StlTriangle{ta, tb, tc}, ia, ib, ic});
    }

    // 2) drop duplicate facets keyed by the sorted vertex triple.
    std::map<std::array<int, 3>, int> seen;
    std::vector<Work> unique;
    for (const Work& w : work)
    {
        std::array<int, 3> key{w.a, w.b, w.c};
        std::sort(key.begin(), key.end());
        if (seen.count(key))
        {
            ++out.stats.droppedDuplicate;
            continue;
        }
        seen[key] = static_cast<int>(unique.size());
        unique.push_back(w);
    }

    // 3) consistent orientation per connected component across shared edges.
    const int n = static_cast<int>(unique.size());
    std::vector<bool> flip(static_cast<std::size_t>(n), false);
    std::vector<bool> visited(static_cast<std::size_t>(n), false);
    struct EdgeRef
    {
        int tri;
        int from;
        int to;
    };
    std::map<std::pair<int, int>, std::vector<EdgeRef>> edges;
    for (int i = 0; i < n; ++i)
    {
        const auto& w = unique[static_cast<std::size_t>(i)];
        const int v[3] = {w.a, w.b, w.c};
        for (int e = 0; e < 3; ++e)
        {
            int p = v[e], q = v[(e + 1) % 3];
            const auto key = std::make_pair(std::min(p, q), std::max(p, q));
            edges[key].push_back(EdgeRef{i, p, q});
        }
    }
    for (const auto& kv : edges)
        if (kv.second.size() > 2) ++out.stats.nonManifoldEdges;

    int components = 0;
    for (int seed = 0; seed < n; ++seed)
    {
        if (visited[static_cast<std::size_t>(seed)]) continue;
        ++components;
        std::vector<int> comp;
        std::queue<int> q;
        q.push(seed);
        visited[static_cast<std::size_t>(seed)] = true;
        while (!q.empty())
        {
            const int cur = q.front();
            q.pop();
            comp.push_back(cur);
            const auto& w = unique[static_cast<std::size_t>(cur)];
            const int v[3] = {w.a, w.b, w.c};
            for (int e = 0; e < 3; ++e)
            {
                int p = v[e], d = v[(e + 1) % 3];
                const auto key = std::make_pair(std::min(p, d), std::max(p, d));
                for (const EdgeRef& r : edges[key])
                {
                    if (r.tri == cur) continue;
                    // Canonical direction (low->high) of this edge on each face;
                    // a flip reverses it. Shared edges must end up opposite.
                    const bool curDir = (p < d) != flip[static_cast<std::size_t>(cur)];
                    const bool nbForward = (r.from < r.to);
                    const bool nbFlip = (nbForward == curDir);
                    if (!visited[static_cast<std::size_t>(r.tri)])
                    {
                        flip[static_cast<std::size_t>(r.tri)] = nbFlip;
                        visited[static_cast<std::size_t>(r.tri)] = true;
                        q.push(r.tri);
                    }
                }
            }
        }
        // Closed component? all its edges must have exactly two incident faces.
        bool compClosed = true;
        for (int ti : comp)
        {
            const auto& w = unique[static_cast<std::size_t>(ti)];
            const int v[3] = {w.a, w.b, w.c};
            for (int e = 0; e < 3; ++e)
            {
                int p = v[e], d = v[(e + 1) % 3];
                const auto key = std::make_pair(std::min(p, d), std::max(p, d));
                if (edges[key].size() != 2) compClosed = false;
            }
        }
        if (compClosed)
        {
            scalar vol = 0;
            for (int ti : comp)
            {
                StlTriangle t = unique[static_cast<std::size_t>(ti)].t;
                if (flip[static_cast<std::size_t>(ti)]) std::swap(t.b, t.c);
                vol += triVolume(t);
            }
            if (vol < 0)
                for (int ti : comp)
                    flip[static_cast<std::size_t>(ti)] =
                        !flip[static_cast<std::size_t>(ti)];
        }
    }
    out.stats.components = components;

    // 4) assemble final triangles, count flips and diagnostics.
    scalar area = 0, vol = 0;
    Vector bmin{1e300, 1e300, 1e300}, bmax{-1e300, -1e300, -1e300};
    std::vector<bool> used(verts.size(), false);
    for (int i = 0; i < n; ++i)
    {
        StlTriangle t = unique[static_cast<std::size_t>(i)].t;
        if (flip[static_cast<std::size_t>(i)])
        {
            std::swap(t.b, t.c);
            ++out.stats.orientationFlips;
        }
        out.triangles.push_back(t);
        area += triArea(t);
        vol += triVolume(t);
        for (const Vector& p : {t.a, t.b, t.c})
        {
            bmin.x = std::min(bmin.x, p.x);
            bmin.y = std::min(bmin.y, p.y);
            bmin.z = std::min(bmin.z, p.z);
            bmax.x = std::max(bmax.x, p.x);
            bmax.y = std::max(bmax.y, p.y);
            bmax.z = std::max(bmax.z, p.z);
        }
        used[static_cast<std::size_t>(unique[static_cast<std::size_t>(i)].a)] = true;
        used[static_cast<std::size_t>(unique[static_cast<std::size_t>(i)].b)] = true;
        used[static_cast<std::size_t>(unique[static_cast<std::size_t>(i)].c)] = true;
    }
    int usedV = 0;
    for (bool u : used) usedV += u ? 1 : 0;
    int openE = 0;
    for (const auto& kv : edges)
        if (kv.second.size() == 1) ++openE;

    auto& st = out.stats;
    st.trianglesOut = n;
    st.verticesWelded = static_cast<int>(verts.size());
    st.verticesUsed = usedV;
    st.edges = static_cast<int>(edges.size());
    st.openEdges = openE;
    st.closed = (n > 0 && openE == 0 && st.nonManifoldEdges == 0);
    st.watertight = st.closed;
    st.area = area;
    st.volume = vol;
    st.bboxMin = bmin;
    st.bboxMax = bmax;
    return out;
}

void writeAsciiStl(const std::string& path, const std::vector<StlTriangle>& tris)
{
    std::ofstream os(path);
    if (!os) cfFatal("stlRepair: cannot write output '" + path + "'");
    os << "solid repaired\n";
    for (const StlTriangle& t : tris)
    {
        Vector nrm = cross(t.b - t.a, t.c - t.a);
        const scalar len = mag(nrm);
        if (len > 0) nrm = nrm / len;
        else nrm = Vector::zero();
        os << " facet normal " << nrm.x << ' ' << nrm.y << ' ' << nrm.z << "\n";
        os << "  outer loop\n";
        for (const Vector& p : {t.a, t.b, t.c})
            os << "   vertex " << p.x << ' ' << p.y << ' ' << p.z << "\n";
        os << "  endloop\n endfacet\n";
    }
    os << "endsolid repaired\n";
}

} // namespace cf
