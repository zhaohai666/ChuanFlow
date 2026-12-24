#include "cf/fvm/PrismLayerMesh.h"
#include "cf/common/Error.h"
#include <array>
#include <cmath>
#include <fstream>
#include <vector>

namespace cf
{
double writePrismLayerGmsh(const PrismLayerOptions& opt)
{
    if (opt.nx < 1 || opt.ny < 1 || opt.nLayers < 1)
        cfFatal("prism: nx, ny and nLayers must be positive integers");
    if (!(opt.firstHeight > 0) || !(opt.growthRatio >= 1)
        || !std::isfinite(opt.firstHeight + opt.growthRatio))
        cfFatal("prism: firstHeight must be positive and growthRatio >= 1");
    if (!(opt.hi.x > opt.lo.x) || !(opt.hi.y > opt.lo.y) || !(opt.hi.z > opt.lo.z))
        cfFatal("prism: base/hi bounds must be strictly above lo");

    std::vector<double> zs(static_cast<std::size_t>(opt.nLayers) + 1, opt.lo.z);
    double h = opt.firstHeight, total = 0.0;
    for (int k = 0; k < opt.nLayers; ++k)
    {
        total += h;
        zs[static_cast<std::size_t>(k) + 1] = zs[static_cast<std::size_t>(k)] + h;
        h *= opt.growthRatio;
    }
    // Scale/clamp the stack into the declared z-extent only when the requested
    // heights exceed it; keep the requested geometric stack otherwise.
    if (total > (opt.hi.z - opt.lo.z))
    {
        const double scale = (opt.hi.z - opt.lo.z) / total;
        for (std::size_t k = 1; k < zs.size(); ++k)
            zs[k] = opt.lo.z + (zs[k] - opt.lo.z) * scale;
        total = opt.hi.z - opt.lo.z;
    }
    const int nx1 = opt.nx + 1, ny1 = opt.ny + 1;
    auto nid = [&](int i, int j, int k) -> int
    {
        return 1 + i + nx1 * (j + ny1 * k);
    };
    std::ofstream f(opt.output);
    if (!f) cfFatal("prism: cannot open output '" + opt.output + "'");
    f << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n";
    const int nNodes = nx1 * ny1 * (opt.nLayers + 1);
    f << nNodes << "\n";
    for (int k = 0; k <= opt.nLayers; ++k)
        for (int j = 0; j < ny1; ++j)
            for (int i = 0; i < nx1; ++i)
            {
                const double x = opt.lo.x + (opt.hi.x - opt.lo.x) * i / opt.nx;
                const double y = opt.lo.y + (opt.hi.y - opt.lo.y) * j / opt.ny;
                f << nid(i, j, k) << " " << x << " " << y << " "
                  << zs[static_cast<std::size_t>(k)] << "\n";
            }
    f << "$EndNodes\n$Elements\n";
    const int nElem = 2 * opt.nx * opt.ny * opt.nLayers;
    f << nElem << "\n";
    int eid = 1;
    for (int k = 0; k < opt.nLayers; ++k)
        for (int j = 0; j < opt.ny; ++j)
            for (int i = 0; i < opt.nx; ++i)
            {
                const int n00 = nid(i, j, k), n10 = nid(i + 1, j, k);
                const int n01 = nid(i, j + 1, k), n11 = nid(i + 1, j + 1, k);
                const int t00 = nid(i, j, k + 1), t10 = nid(i + 1, j, k + 1);
                const int t01 = nid(i, j + 1, k + 1), t11 = nid(i + 1, j + 1, k + 1);
                // Gmsh prism (type 6): bottom triangle 0-1-2, top 3-4-5.
                f << eid++ << " 6 2 0 0 " << n00 << " " << n10 << " " << n11 << " "
                  << t00 << " " << t10 << " " << t11 << "\n";
                f << eid++ << " 6 2 0 0 " << n00 << " " << n11 << " " << n01 << " "
                  << t00 << " " << t11 << " " << t01 << "\n";
            }
    f << "$EndElements\n";
    return total;
}

double writeSurfacePrismLayerGmsh(const SurfacePrismOptions& opt)
{
    if (opt.vertices.size() < 3 || opt.triangles.empty())
        cfFatal("surfacePrism: need at least 3 vertices and one triangle");
    if (opt.nLayers < 1 || !(opt.firstHeight > 0) || !(opt.growthRatio >= 1)
        || !std::isfinite(opt.firstHeight + opt.growthRatio))
        cfFatal("surfacePrism: nLayers >= 1, firstHeight > 0, growthRatio >= 1");
    const std::size_t nV = opt.vertices.size();
    for (const auto& t : opt.triangles)
        for (int k = 0; k < 3; ++k)
            if (t[k] < 0 || static_cast<std::size_t>(t[k]) >= nV)
                cfFatal("surfacePrism: triangle vertex index out of range");
    // area-weighted vertex normals
    std::vector<Vector> normal(nV, Vector::zero());
    for (const auto& t : opt.triangles)
    {
        const Vector e1 = opt.vertices[static_cast<std::size_t>(t[1])]
                        - opt.vertices[static_cast<std::size_t>(t[0])];
        const Vector e2 = opt.vertices[static_cast<std::size_t>(t[2])]
                        - opt.vertices[static_cast<std::size_t>(t[0])];
        const Vector n = 0.5 * cross(e1, e2);
        for (int k = 0; k < 3; ++k) normal[static_cast<std::size_t>(t[k])] += n;
    }
    for (std::size_t i = 0; i < nV; ++i)
    {
        const scalar m = mag(normal[i]);
        if (!(m > 1e-30)) cfFatal("surfacePrism: degenerate vertex normal at vertex "
                                   + std::to_string(i));
        normal[i] = normal[i] / m;
    }
    std::vector<double> zs(static_cast<std::size_t>(opt.nLayers) + 1, 0.0);
    double h = opt.firstHeight, total = 0.0;
    for (int k = 0; k < opt.nLayers; ++k)
    {
        total += h;
        zs[static_cast<std::size_t>(k) + 1] = total;
        h *= opt.growthRatio;
    }
    auto nid = [&](std::size_t v, int k) -> int
    {
        return 1 + static_cast<int>(v) + static_cast<int>(nV) * k;
    };
    std::ofstream f(opt.output);
    if (!f) cfFatal("surfacePrism: cannot open output '" + opt.output + "'");
    f << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n";
    f << (nV * static_cast<std::size_t>(opt.nLayers + 1)) << "\n";
    for (int k = 0; k <= opt.nLayers; ++k)
        for (std::size_t i = 0; i < nV; ++i)
        {
            const Vector p = opt.vertices[i] + normal[i] * zs[static_cast<std::size_t>(k)];
            f << nid(i, k) << " " << p.x << " " << p.y << " " << p.z << "\n";
        }
    f << "$EndNodes\n$Elements\n";
    f << (opt.triangles.size() * static_cast<std::size_t>(opt.nLayers)) << "\n";
    int eid = 1;
    for (int k = 0; k < opt.nLayers; ++k)
        for (const auto& t : opt.triangles)
        {
            const std::size_t a = static_cast<std::size_t>(t[0]);
            const std::size_t b = static_cast<std::size_t>(t[1]);
            const std::size_t c = static_cast<std::size_t>(t[2]);
            f << eid++ << " 6 2 0 0 " << nid(a, k) << " " << nid(b, k) << " " << nid(c, k)
              << " " << nid(a, k + 1) << " " << nid(b, k + 1) << " " << nid(c, k + 1) << "\n";
        }
    f << "$EndElements\n";
    return total;
}

} // namespace cf
