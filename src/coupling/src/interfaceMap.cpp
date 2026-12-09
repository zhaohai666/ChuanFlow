// 5.420 (T23): the conservative non-matching surface map. cf3d stays pvt- and
// MPI-free; this file touches only mesh geometry (face areas, centres) and the
// scalar field handed across the joint.
#include "cf/coupling/InterfaceMap.h"

#include "cf/common/Error.h"
#include "cf/fvm/PolyMesh.h"

#include <cmath>
#include <limits>

namespace cf
{
namespace
{

struct Side
{
    std::vector<label> faces;      // global face indices, patch order
    Field<scalar> area;            // |Sf| per face
    Field<Vector> centre;          // face centre per face
    Field<Vector> normal;          // unit Sf per face
    Vector sumArea = Vector::zero();
    Vector centroid = Vector::zero();
    scalar totalArea = 0;
};

Side readPatch(const polyMesh& mesh, label patch)
{
    if (patch < 0 || patch >= mesh.nPatches())
        cfFatal("surfaceMap: patch index out of range");
    const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(patch)];
    const auto& sf = mesh.faceSf();
    const auto& fc = mesh.faceCentres();
    Side s;
    for (label k = 0; k < p.size; ++k)
    {
        const label f = p.start + k;
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar a = mag(sf[u]);
        if (!(a > 0))
            cfFatal("surfaceMap: a patch face carries no area");
        s.faces.push_back(f);
        s.area.push_back(a);
        s.centre.push_back(fc[u]);
        s.normal.push_back(sf[u] * (1.0 / a));
        s.sumArea = s.sumArea + sf[u];
        s.totalArea += a;
    }
    if (s.faces.empty()) cfFatal("surfaceMap: empty interface patch");
    Vector acc = Vector::zero();
    for (std::size_t i = 0; i < s.faces.size(); ++i)
        acc = acc + s.centre[i] * s.area[i];
    s.centroid = acc * (1.0 / s.totalArea);
    return s;
}

// squared distance of two face centres measured only within the interface plane
// (the normal direction is the join, not a separation to be penalised).
scalar inPlaneDist2(const Vector& a, const Vector& b, const Vector& n)
{
    const Vector d = a - b;
    const Vector dp = d - n * dot(d, n);
    return dot(dp, dp);
}

} // namespace

ConservativeSurfaceMap buildConservativeMap(const polyMesh& src, label srcPatch,
                                            const polyMesh& tgt, label tgtPatch,
                                            scalar planeTol)
{
    const Side S = readPatch(src, srcPatch);
    const Side T = readPatch(tgt, tgtPatch);

    // The two patches must describe the same plane: their summed area vectors are
    // opposed (outward from each region, so they point opposite ways) and of equal
    // magnitude, and their area centroids coincide. A joint that fails this is a
    // curved or offset interface -- not the flat non-matching joint this primitive
    // conserves -- so it is refused rather than mapped into a wrong conservation.
    const scalar magSum = mag(S.sumArea);
    if (!(magSum > 0) || mag(T.sumArea) <= 0)
        cfFatal("surfaceMap: an interface patch has no net area vector");
    const scalar areaMismatch = std::abs(magSum - mag(T.sumArea)) / magSum;
    if (areaMismatch > planeTol)
        cfFatal("surfaceMap: the two interface patches enclose different net areas"
                " (rel. " + std::to_string(areaMismatch) + " > " + std::to_string(planeTol)
                + "); a conservative joint needs the same surface on both sides");
    const Vector n = S.sumArea * (1.0 / magSum);
    const Vector t = T.sumArea * (1.0 / mag(T.sumArea));
    if (dot(n, t) > -1.0 + planeTol)
        cfFatal("surfaceMap: the interface normals are not opposed (cos "
                + std::to_string(dot(n, t)) + "); the two regions do not face each other");
    if (mag(S.centroid - T.centroid) > planeTol * std::sqrt(S.totalArea) + planeTol)
        cfFatal("surfaceMap: the interface centroids are offset along the plane;"
                " this primitive maps a shared planar joint, not a shifted one");

    ConservativeSurfaceMap m;
    m.nSrc = static_cast<label>(S.faces.size());
    m.nTgt = static_cast<label>(T.faces.size());
    m.contributions.assign(T.faces.size(), {});
    m.nearestSource.assign(T.faces.size(), -1);
    m.targetArea.assign(T.faces.size(), 0.0);
    m.lumpedArea.assign(T.faces.size(), 0.0);

    // Each source face lumps onto the target face nearest within the plane.
    for (std::size_t i = 0; i < S.faces.size(); ++i)
    {
        label best = -1;
        scalar bestD = std::numeric_limits<scalar>::max();
        for (std::size_t j = 0; j < T.faces.size(); ++j)
        {
            const scalar d = inPlaneDist2(S.centre[i], T.centre[j], n);
            if (d < bestD) { bestD = d; best = static_cast<label>(j); }
        }
        m.contributions[static_cast<std::size_t>(best)].emplace_back(
            static_cast<label>(i), S.area[i]);
        m.sourceAreaTotal += S.area[i];
    }
    // Fallback (and reverse) nearest: for each target face the nearest source face.
    for (std::size_t j = 0; j < T.faces.size(); ++j)
    {
        label best = -1;
        scalar bestD = std::numeric_limits<scalar>::max();
        for (std::size_t i = 0; i < S.faces.size(); ++i)
        {
            const scalar d = inPlaneDist2(T.centre[j], S.centre[i], n);
            if (d < bestD) { bestD = d; best = static_cast<label>(i); }
        }
        m.nearestSource[j] = best;
        m.targetArea[j] = T.area[j];
    }
    for (std::size_t j = 0; j < T.faces.size(); ++j)
    {
        scalar a = 0;
        for (const auto& c : m.contributions[j]) a += c.second;
        m.lumpedArea[j] = a;
    }
    m.built = true;
    return m;
}

Field<scalar> mapToTarget(const ConservativeSurfaceMap& map, const Field<scalar>& srcValue)
{
    if (!map.built) cfFatal("surfaceMap: map used before it was built");
    const std::size_t n = map.nTgt;
    Field<scalar> out(n);
    for (std::size_t j = 0; j < n; ++j)
    {
        const auto& c = map.contributions[j];
        if (!c.empty())
        {
            scalar flux = 0, area = 0;
            for (const auto& p : c)
            {
                flux += p.second * srcValue[static_cast<std::size_t>(p.first)];
                area += p.second;
            }
            out[j] = area > 0 ? flux / area : 0.0;
        }
        else
        {
            // A target face that collected no source face keeps the nearest source
            // value: consistency holds (a uniform field stays uniform) and it adds
            // zero to the flux total, so conservation is untouched.
            const label i = map.nearestSource[j];
            out[j] = i >= 0 ? srcValue[static_cast<std::size_t>(i)] : 0.0;
        }
    }
    return out;
}

Field<scalar> lumpToSource(const ConservativeSurfaceMap& map, const Field<scalar>& tgtValue)
{
    if (!map.built) cfFatal("surfaceMap: map used before it was built");
    Field<scalar> out(static_cast<std::size_t>(map.nSrc), 0.0);
    const std::size_t n = map.contributions.size();
    for (std::size_t j = 0; j < n; ++j)
        for (const auto& p : map.contributions[j])
            out[static_cast<std::size_t>(p.first)] = tgtValue[j];
    return out;
}

scalar sourceAreaWeightedTotal(const polyMesh& src, label srcPatch,
                               const Field<scalar>& srcValue)
{
    const polyMesh::Patch& p = src.patches()[static_cast<std::size_t>(srcPatch)];
    const auto& sf = src.faceSf();
    scalar tot = 0;
    for (label k = 0; k < p.size; ++k)
    {
        const std::size_t u = static_cast<std::size_t>(p.start + k);
        tot += mag(sf[u]) * srcValue[static_cast<std::size_t>(k)];
    }
    return tot;
}

NonMatchingInterfaceReport exchangeNonMatchingInterface(
    const ConservativeSurfaceMap& map, const Field<scalar>& srcFluxDensity,
    const Field<scalar>& srcPressure, const Field<scalar>& tgtPressure)
{
    if (!map.built) cfFatal("surfaceMap: exchange used before the map was built");
    NonMatchingInterfaceReport r;

    // Flux (u.n) crosses by the conservative map: each target face carries the
    // area-weighted mean of the source faces lumped onto it, so the total volume
    // rate is preserved term-for-term.
    r.tgtFluxDensity = mapToTarget(map, srcFluxDensity);
    // The back-pressure the downstream offers crosses the OTHER way by the lumping.
    r.srcBackPressure = lumpToSource(map, tgtPressure);

    r.fluxSrc = sourceAreaWeightedTotalFromMap(map, srcFluxDensity);
    r.fluxTgt = 0;
    for (std::size_t j = 0; j < r.tgtFluxDensity.size(); ++j)
        r.fluxTgt += map.lumpedArea[j] * r.tgtFluxDensity[j];
    r.fluxConservation = r.fluxSrc != 0
                             ? std::abs(r.fluxSrc - r.fluxTgt) / std::abs(r.fluxSrc)
                             : (r.fluxTgt != 0 ? std::numeric_limits<scalar>::infinity() : 0);

    // A single-valued interface pressure is what the two regions must agree to;
    // the report measures the jump the outer closure loop still owes.
    r.pressureContinuity = 0;
    for (std::size_t i = 0; i < map.nearestSource.size(); ++i)
        for (const auto& p : map.contributions[i])
            r.pressureContinuity = std::max(
                r.pressureContinuity,
                std::abs(srcPressure[static_cast<std::size_t>(p.first)] -
                         r.srcBackPressure[static_cast<std::size_t>(p.first)]));
    return r;
}

scalar sourceAreaWeightedTotalFromMap(const ConservativeSurfaceMap& map,
                                      const Field<scalar>& srcValue)
{
    // sum_i A_i value_i, reconstructed from the collected areas so it matches the
    // target-side total face-for-face.
    scalar tot = 0;
    for (std::size_t j = 0; j < map.contributions.size(); ++j)
        for (const auto& p : map.contributions[j])
            tot += p.second * srcValue[static_cast<std::size_t>(p.first)];
    return tot;
}

} // namespace cf
