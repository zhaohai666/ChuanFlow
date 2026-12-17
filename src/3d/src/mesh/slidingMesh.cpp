#include "cf/fvm/SlidingMesh.h"

#include <algorithm>
#include <cmath>

#include "cf/common/Error.h"

namespace cf
{
namespace
{

constexpr scalar piScalar = 3.14159265358979323846;

scalar wrapAngle(scalar a)
{
    while (a < 0) a += 2.0 * piScalar;
    while (a >= 2.0 * piScalar) a -= 2.0 * piScalar;
    return a;
}

scalar wrapSigned(scalar a)
{
    while (a > piScalar) a -= 2.0 * piScalar;
    while (a <= -piScalar) a += 2.0 * piScalar;
    return a;
}

struct Basis
{
    Vector n, e1, e2;
};

Basis makeBasis(const Vector& axis)
{
    const scalar m = mag(axis);
    if (!(m > 0) || !std::isfinite(m))
        cfFatal("slidingMesh: axis must be finite and non-zero");
    Basis b;
    b.n = axis / m;
    // Pick the coordinate axis least aligned with n as the seed, then
    // project it into the plane so (e1, e2, n) is right-handed and for the
    // z axis (the sliding/overset cases) e1 = x, e2 = y.
    Vector ref = Vector{1, 0, 0};
    if (std::abs(b.n.y) < std::abs(b.n.x) && std::abs(b.n.y) <= std::abs(b.n.z))
        ref = Vector{0, 1, 0};
    else if (std::abs(b.n.z) < std::abs(b.n.x) && std::abs(b.n.z) < std::abs(b.n.y))
        ref = Vector{0, 0, 1};
    Vector t = ref - b.n * dot(b.n, ref);
    b.e1 = t / mag(t);
    b.e2 = cross(b.n, b.e1);
    return b;
}

scalar angleOf(const Basis& b, const Vector& origin, const Vector& p, scalar* radius)
{
    const Vector r = p - origin;
    const Vector rp = r - b.n * dot(b.n, r);
    const scalar rr = mag(rp);
    if (radius) *radius = rr;
    if (!(rr > 0)) return 0.0;
    return wrapAngle(std::atan2(dot(rp, b.e2), dot(rp, b.e1)));
}

scalar intervalOverlap(scalar c1, scalar w1, scalar c2, scalar w2)
{
    // intervals [c - w/2, c + w/2] on the circle: sum the shifted overlaps
    const scalar a1 = c1 - 0.5 * w1, a2 = c1 + 0.5 * w1;
    const scalar b1 = c2 - 0.5 * w2, b2 = c2 + 0.5 * w2;
    scalar total = 0;
    for (int k = -1; k <= 1; ++k)
    {
        const scalar lo = std::max(a1, b1 + 2.0 * piScalar * k);
        const scalar hi = std::min(a2, b2 + 2.0 * piScalar * k);
        if (hi > lo) total += hi - lo;
    }
    return total;
}

std::vector<SlidingInterfaceFace> patchFaces(const polyMesh& mesh,
                                             const std::string& patch,
                                             const Basis& basis,
                                             const Vector& origin)
{
    const label pid = mesh.patchIdByName(patch);
    const polyMesh::Patch& p = mesh.patches()[static_cast<std::size_t>(pid)];
    const auto& centres = mesh.faceCentres();
    const auto& areas = mesh.faceAreas();
    const auto& faces = mesh.faces();
    std::vector<SlidingInterfaceFace> out;
    out.reserve(static_cast<std::size_t>(p.size));
    for (label f = p.start; f < p.start + p.size; ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        SlidingInterfaceFace info;
        info.face = f;
        info.cell = mesh.owner().size() > u ? mesh.owner()[u] : -1;
        scalar r = 0;
        info.theta = angleOf(basis, origin, centres[u], &r);
        info.radius = r;
        info.area = areas[u];
        scalar lo = 0, hi = 0;
        bool first = true;
        for (const label v : faces[u])
        {
            scalar rv = 0;
            const scalar a = angleOf(basis, origin, mesh.points()[static_cast<std::size_t>(v)], &rv);
            const scalar d = wrapSigned(a - info.theta);
            if (first) { lo = hi = d; first = false; }
            else { lo = std::min(lo, d); hi = std::max(hi, d); }
        }
        info.width = hi - lo;
        if (!(info.width > 0) || info.width >= 2.0 * piScalar)
            cfFatal("slidingMesh: face " + std::to_string(f)
                    + " has a degenerate angular interval");
        if (info.width > piScalar)
            cfFatal("slidingMesh: face " + std::to_string(f)
                    + " spans more than half a turn");
        out.push_back(info);
    }
    return out;
}

} // namespace

SlidingInterface buildSlidingInterface(const polyMesh& donorMesh,
                                       const std::string& donorPatch,
                                       const polyMesh& targetMesh,
                                       const std::string& targetPatch,
                                       const Vector& axis, const Vector& origin)
{
    const Basis basis = makeBasis(axis);
    SlidingInterface itf;
    itf.donor = patchFaces(donorMesh, donorPatch, basis, origin);
    itf.target = patchFaces(targetMesh, targetPatch, basis, origin);
    if (itf.donor.empty() || itf.target.empty())
        cfFatal("slidingMesh: an interface patch has no faces");
    // both sides must sit on the same cylindrical surface
    scalar rD = 0, rT = 0;
    for (const auto& f : itf.donor) rD += f.area * f.radius;
    for (const auto& f : itf.target) rT += f.area * f.radius;
    scalar aD = 0, aT = 0;
    for (const auto& f : itf.donor) aD += f.area;
    for (const auto& f : itf.target) aT += f.area;
    rD /= aD;
    rT /= aT;
    if (std::abs(rD - rT) > 1e-6 * std::max(rD, rT))
        cfFatal("slidingMesh: the two interface patches are at different radii ("
                + std::to_string(rD) + " vs " + std::to_string(rT) + ")");

    itf.weight.assign(itf.target.size(),
                      std::vector<scalar>(itf.donor.size(), 0.0));
    for (std::size_t i = 0; i < itf.target.size(); ++i)
    {
        scalar covered = 0;
        for (std::size_t j = 0; j < itf.donor.size(); ++j)
        {
            const scalar ov = intervalOverlap(itf.target[i].theta, itf.target[i].width,
                                              itf.donor[j].theta, itf.donor[j].width);
            itf.weight[i][j] = ov / itf.target[i].width;
            covered += ov;
        }
        if (std::abs(covered - itf.target[i].width) > 1e-9 * itf.target[i].width)
            cfFatal("slidingMesh: donor faces do not cover target face "
                    + std::to_string(i) + " (overlap " + std::to_string(covered)
                    + " of " + std::to_string(itf.target[i].width) + ")");
    }
    return itf;
}

std::vector<scalar> transferSliding(const SlidingInterface& itf,
                                    const Field<scalar>& donorCellValues)
{
    std::vector<scalar> out(itf.target.size(), 0.0);
    for (std::size_t i = 0; i < itf.target.size(); ++i)
    {
        scalar v = 0;
        for (std::size_t j = 0; j < itf.donor.size(); ++j)
        {
            const label c = itf.donor[j].cell;
            if (c < 0 || static_cast<std::size_t>(c) >= donorCellValues.size())
                cfFatal("slidingMesh: donor cell out of range");
            v += itf.weight[i][j] * donorCellValues[static_cast<std::size_t>(c)];
        }
        out[i] = v;
    }
    return out;
}

SlidingTransferStats slidingTransferStats(const SlidingInterface& itf,
                                          const Field<scalar>& donorCellValues,
                                          const std::vector<scalar>& targetValues)
{
    SlidingTransferStats st;
    for (std::size_t i = 0; i < itf.target.size(); ++i)
    {
        scalar row = 0;
        for (const scalar w : itf.weight[i]) row += w;
        st.rowError = std::max(st.rowError, std::abs(row - 1.0));
        st.areaTarget += itf.target[i].area;
        st.integralTarget += itf.target[i].area * targetValues[i];
    }
    for (std::size_t j = 0; j < itf.donor.size(); ++j)
    {
        const label c = itf.donor[j].cell;
        const scalar v = donorCellValues[static_cast<std::size_t>(c)];
        st.areaDonor += itf.donor[j].area;
        st.integralDonor += itf.donor[j].area * v;
    }
    st.conservationError = std::abs(st.integralTarget - st.integralDonor)
                           / std::max(std::abs(st.integralDonor), 1e-30);
    if (!targetValues.empty())
    {
        st.minValue = *std::min_element(targetValues.begin(), targetValues.end());
        st.maxValue = *std::max_element(targetValues.begin(), targetValues.end());
    }
    return st;
}

} // namespace cf
