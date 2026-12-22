#include "cf/multiphase/VofFilm.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

#include "cf/common/Error.h"

namespace cf::vof
{

namespace
{

Vector unit(const Vector& v, const char* what)
{
    const scalar m = mag(v);
    if (!(m > 0) || !std::isfinite(m))
        cfFatal(std::string("vof: film ") + what + " must be a non-zero finite vector");
    return v * (1.0 / m);
}

struct Edge
{
    label f = -1;
    label g = -1;
    scalar length = 0;
    scalar s = 0; // direction . tangent(f -> g)
};

} // namespace

scalar filmVelocity(scalar delta, const FilmControls& c)
{
    const Vector dir = unit(c.direction, "direction");
    Vector gdir = Vector::zero();
    if (c.gravityDir.x != 0 || c.gravityDir.y != 0 || c.gravityDir.z != 0)
        gdir = unit(c.gravityDir, "gravityDir");
    const scalar gT = c.gravity * dot(gdir, dir);
    return c.rho * gT * delta * delta / (3.0 * c.mu) + c.shear * delta / (2.0 * c.mu);
}

FilmStepResult stepFilm(const polyMesh& mesh, Field<scalar>& delta,
                        const FilmControls& c, scalar dt)
{
    if (!(c.rho > 0) || !std::isfinite(c.rho))
        cfFatal("vof: film rho must be finite and positive");
    if (!(c.mu > 0) || !std::isfinite(c.mu))
        cfFatal("vof: film mu must be finite and positive");
    if (!(dt > 0))
        cfFatal("vof: film dt must be positive");
    if (c.patch < 0 || c.patch >= mesh.nPatches())
        cfFatal("vof: film patch is not in the mesh");
    if (static_cast<label>(delta.size()) != mesh.nFaces())
        cfFatal("vof: film delta must hold one value per face");
    if (c.evaporation.enabled)
    {
        if (!(c.evaporation.heatFlux > 0)
            || !std::isfinite(c.evaporation.heatFlux))
            cfFatal("vof: film evaporation heatFlux must be finite and positive (W/m2)");
        if (!(c.evaporation.latentHeat > 0)
            || !std::isfinite(c.evaporation.latentHeat))
            cfFatal("vof: film evaporation latentHeat must be finite and positive (J/kg)");
    }

    const Vector dir = unit(c.direction, "direction");
    const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(c.patch)];
    const Field<Vector>& fc = mesh.faceCentres();
    const Field<Vector>& sf = mesh.faceSf();
    const Field<Vector>& pts = mesh.points();
    const auto& faces = mesh.faces();

    // shared-edge adjacency among the patch faces
    std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const auto& loop = faces[static_cast<std::size_t>(f)];
        const std::size_t m = loop.size();
        for (std::size_t i = 0; i < m; ++i)
        {
            label a = loop[i], b = loop[(i + 1) % m];
            if (a > b) std::swap(a, b);
            edgeFaces[{a, b}].push_back(f);
        }
    }
    std::vector<Edge> edges;
    for (const auto& kv : edgeFaces)
    {
        if (kv.second.size() != 2) continue;
        const label f = kv.second[0], g = kv.second[1];
        const Vector pa = pts[static_cast<std::size_t>(kv.first.first)];
        const Vector pb = pts[static_cast<std::size_t>(kv.first.second)];
        const scalar len = mag(pa - pb);
        if (!(len > 0)) continue;
        const std::size_t uf = static_cast<std::size_t>(f);
        const scalar am = mag(sf[uf]);
        if (!(am > 0)) cfFatal("vof: film patch face has zero area");
        const Vector nw = sf[uf] * (1.0 / am);
        Vector t = fc[static_cast<std::size_t>(g)] - fc[uf];
        t = t - nw * dot(t, nw);
        const scalar tm = mag(t);
        if (!(tm > 0)) continue;
        t = t * (1.0 / tm);
        Edge e;
        e.f = f;
        e.g = g;
        e.length = len;
        e.s = dot(dir, t);
        edges.push_back(e);
    }

    scalar minPitch = 0;
    for (const Edge& e : edges)
    {
        const Vector d = fc[static_cast<std::size_t>(e.g)] - fc[static_cast<std::size_t>(e.f)];
        const scalar pitch = std::abs(dot(d, dir));
        if (pitch > 1e-12 && (minPitch == 0 || pitch < minPitch)) minPitch = pitch;
    }
    if (minPitch == 0) minPitch = 1.0;

    scalar uMax = 0;
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (delta[u] <= 0) continue;
        const scalar uf = filmVelocity(delta[u], c);
        if (uf < -1e-12)
            cfFatal("vof: film velocity is negative along direction; reverse the"
                    " declared direction");
        uMax = std::max(uMax, std::max(uf, 0.0));
    }

    int substeps = 1;
    if (edges.empty()) substeps = 1;
    else
    {
        const scalar courant = uMax * dt / minPitch;
        substeps = std::max(1, static_cast<int>(std::ceil(courant / 0.5)));
    }
    const scalar dtSub = dt / static_cast<scalar>(substeps);

    for (int sub = 0; sub < substeps; ++sub)
    {
        const Field<scalar> old = delta;
        for (const Edge& e : edges)
        {
            const label donor = e.s >= 0 ? e.f : e.g;
            const std::size_t ud = static_cast<std::size_t>(donor);
            const scalar u = filmVelocity(old[ud], c);
            const scalar q = u * old[ud] * e.length * e.s; // m3/s, f -> g
            const std::size_t uwf = static_cast<std::size_t>(e.f);
            const std::size_t uwg = static_cast<std::size_t>(e.g);
            delta[uwf] -= dtSub * q / mesh.faceAreas()[uwf];
            delta[uwg] += dtSub * q / mesh.faceAreas()[uwg];
        }
    }

    FilmStepResult res;
    res.substeps = substeps;
    if (c.evaporation.enabled)
    {
        const scalar evapDelta = dt * c.evaporation.heatFlux
                                 / (c.rho * c.evaporation.latentHeat);
        for (label f = p.start; f < p.start + p.size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            if (!(delta[u] > 0)) continue;
            const scalar rem = std::min(delta[u], evapDelta);
            delta[u] -= rem;
            if (rem > 0)
            {
                res.evaporatedVolume += rem * mesh.faceAreas()[u];
                if (delta[u] <= 1e-15) ++res.dryFaces;
            }
        }
        res.evaporatedMass = c.rho * res.evaporatedVolume;
    }
    scalar area = 0;
    res.minDelta = 0;
    res.maxDelta = 0;
    bool first = true;
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (delta[u] < 0 && delta[u] > -1e-14) delta[u] = 0; // round-off guard
        const scalar dlt = delta[u];
        const scalar A = mesh.faceAreas()[u];
        area += A;
        res.volume += dlt * A;
        if (first)
        {
            res.minDelta = res.maxDelta = dlt;
            first = false;
        }
        else
        {
            res.minDelta = std::min(res.minDelta, dlt);
            res.maxDelta = std::max(res.maxDelta, dlt);
        }
        if (dlt > 0)
        {
            ++res.activeFaces;
            res.maxSpeed = std::max(res.maxSpeed, filmVelocity(dlt, c));
        }
    }
    res.meanDelta = area > 0 ? res.volume / area : 0;
    res.maxCourant = uMax * dtSub / minPitch;
    return res;
}

} // namespace cf::vof
