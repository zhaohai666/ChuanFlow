#include "cf/fvm/PatchMapping.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

struct Vec2
{
    scalar x = 0, y = 0;
};

scalar cross2(const Vec2& a, const Vec2& b) { return a.x * b.y - a.y * b.x; }

std::vector<Vec2> clipConvex(const std::vector<Vec2>& subject,
                             const std::vector<Vec2>& clip)
{
    // Orient the clip polygon CCW in the 2D plane.
    std::vector<Vec2> c = clip;
    scalar a2 = 0;
    for (std::size_t i = 0; i < c.size(); ++i)
    {
        const Vec2& p = c[i];
        const Vec2& q = c[(i + 1) % c.size()];
        a2 += p.x * q.y - p.y * q.x;
    }
    if (a2 < 0) std::reverse(c.begin(), c.end());

    std::vector<Vec2> out = subject;
    for (std::size_t e = 0; e < c.size() && !out.empty(); ++e)
    {
        const Vec2& a = c[e];
        const Vec2& b = c[(e + 1) % c.size()];
        std::vector<Vec2> in;
        in.swap(out);
        auto side = [&](const Vec2& p) {
            return cross2(Vec2{b.x - a.x, b.y - a.y}, Vec2{p.x - a.x, p.y - a.y});
        };
        Vec2 prev = in.back();
        scalar sp = side(prev);
        for (const Vec2& cur : in)
        {
            const scalar sc = side(cur);
            const bool pin = sp >= -1e-15;
            const bool cin = sc >= -1e-15;
            if (pin != cin)
            {
                const scalar denom = sp - sc;
                if (std::abs(denom) > 0)
                {
                    const scalar t = sp / denom;
                    out.push_back(Vec2{prev.x + t * (cur.x - prev.x),
                                       prev.y + t * (cur.y - prev.y)});
                }
            }
            if (cin) out.push_back(cur);
            prev = cur;
            sp = sc;
        }
    }
    return out;
}

scalar polygonArea(const std::vector<Vec2>& p)
{
    if (p.size() < 3) return 0;
    scalar a2 = 0;
    for (std::size_t i = 0; i < p.size(); ++i)
    {
        const Vec2& a = p[i];
        const Vec2& b = p[(i + 1) % p.size()];
        a2 += a.x * b.y - a.y * b.x;
    }
    return 0.5 * std::abs(a2);
}

std::vector<Vec2> quad2d(const PatchSpec& s, const Vector& e1,
                         const Vector& e2, const Vector& origin,
                         int i, int j)
{
    const Vector p00 = s.point(i, j);
    const Vector p10 = s.point(i + 1, j);
    const Vector p11 = s.point(i + 1, j + 1);
    const Vector p01 = s.point(i, j + 1);
    auto proj = [&](const Vector& p) {
        const Vector d = p - origin;
        return Vec2{dot(d, e1), dot(d, e2)};
    };
    return {proj(p00), proj(p10), proj(p11), proj(p01)};
}

bool finiteVec(const Vector& x)
{
    return std::isfinite(x.x) && std::isfinite(x.y) && std::isfinite(x.z);
}

} // namespace

void PatchSpec::validate(const std::string& role) const
{
    if (!finiteVec(origin) || !finiteVec(u) || !finiteVec(v))
        cfFatal("patchMap " + role + ": origin/u/v must be finite");
    if (!(mag(u) > 1e-14) || !(mag(v) > 1e-14))
        cfFatal("patchMap " + role + ": u and v must be nonzero");
    if (!(mag(cross(u, v)) > 1e-12 * mag(u) * mag(v)))
        cfFatal("patchMap " + role + ": u and v must be non-collinear");
    if (nu < 1 || nv < 1)
        cfFatal("patchMap " + role + ": nu and nv must be >= 1");
    if (!values.empty()
        && values.size() != static_cast<std::size_t>(nu * nv))
        cfFatal("patchMap " + role + ": values needs nu*nv entries");
}

PatchMappingResult buildPatchMapping(const PatchSpec& donor,
                                     const PatchSpec& receiver)
{
    donor.validate("donor");
    receiver.validate("receiver");
    const Vector cD = cross(donor.u, donor.v);
    const Vector cR = cross(receiver.u, receiver.v);
    const Vector nD = cD / mag(cD);
    const Vector nR = cR / mag(cR);
    if (std::abs(dot(nD, nR)) < 1.0 - 1e-9)
        cfFatal("patchMap: donor and receiver planes must be parallel");
    const Vector e1 = receiver.u / mag(receiver.u);
    const Vector e2 = cross(nR, e1) / mag(cross(nR, e1));
    const Vector origin = receiver.origin;

    const int nDfaces = donor.faceCount();
    const int nRfaces = receiver.faceCount();
    PatchMappingResult out;
    out.donorFaces = nDfaces;
    out.receiverFaces = nRfaces;
    out.overlapArea.assign(static_cast<std::size_t>(nDfaces * nRfaces), 0.0);
    out.toReceiver.assign(static_cast<std::size_t>(nDfaces * nRfaces), 0.0);
    out.toDonor.assign(static_cast<std::size_t>(nDfaces * nRfaces), 0.0);
    out.receiverCoverage.assign(static_cast<std::size_t>(nRfaces), 0.0);
    out.donorCoverage.assign(static_cast<std::size_t>(nDfaces), 0.0);

    const scalar aD = donor.faceArea();
    const scalar aR = receiver.faceArea();
    out.donorArea = donor.area();
    out.receiverArea = receiver.area();
    out.overlapAreaTotal = 0;
    for (int j = 0; j < nRfaces; ++j)
    {
        const int jj = j / receiver.nu;
        const int ji = j % receiver.nu;
        const auto rq = quad2d(receiver, e1, e2, origin, ji, jj);
        for (int i = 0; i < nDfaces; ++i)
        {
            const int ii = i / donor.nu;
            const int ij = i % donor.nu;
            const auto dq = quad2d(donor, e1, e2, origin, ij, ii);
            const scalar area = polygonArea(clipConvex(dq, rq));
            const std::size_t idx = static_cast<std::size_t>(j * nDfaces + i);
            out.overlapArea[idx] = area;
            out.toReceiver[idx] = area / aR;
            out.toDonor[idx] = area / aD;
            out.overlapAreaTotal += area;
            out.receiverCoverage[static_cast<std::size_t>(j)] += area / aR;
            out.donorCoverage[static_cast<std::size_t>(i)] += area / aD;
        }
    }
    out.donorCoverageTotal = 0;
    for (const scalar c : out.donorCoverage) out.donorCoverageTotal += c * aD;
    out.donorCoverageTotal /= std::max(out.donorArea, 1e-300);
    out.receiverCoverageTotal = 0;
    for (const scalar c : out.receiverCoverage) out.receiverCoverageTotal += c * aR;
    out.receiverCoverageTotal /= std::max(out.receiverArea, 1e-300);
    return out;
}

std::vector<scalar> mapDonorToReceiver(const PatchMappingResult& map,
                                       const PatchSpec& donor,
                                       const PatchSpec& receiver)
{
    std::vector<scalar> out;
    if (donor.values.empty()) return out;
    out.assign(static_cast<std::size_t>(receiver.faceCount()), 0.0);
    for (int j = 0; j < receiver.faceCount(); ++j)
    {
        scalar sum = 0;
        for (int i = 0; i < donor.faceCount(); ++i)
            sum += map.toReceiver[static_cast<std::size_t>(j * donor.faceCount() + i)]
                   * donor.values[static_cast<std::size_t>(i)];
        out[static_cast<std::size_t>(j)] = sum;
    }
    return out;
}

std::vector<scalar> mapReceiverToDonor(const PatchMappingResult& map,
                                       const PatchSpec& donor,
                                       const PatchSpec& receiver)
{
    std::vector<scalar> out;
    if (receiver.values.empty()) return out;
    out.assign(static_cast<std::size_t>(donor.faceCount()), 0.0);
    for (int i = 0; i < donor.faceCount(); ++i)
    {
        scalar sum = 0;
        for (int j = 0; j < receiver.faceCount(); ++j)
            sum += map.toDonor[static_cast<std::size_t>(j * donor.faceCount() + i)]
                   * receiver.values[static_cast<std::size_t>(j)];
        out[static_cast<std::size_t>(i)] = sum;
    }
    return out;
}

} // namespace cf
