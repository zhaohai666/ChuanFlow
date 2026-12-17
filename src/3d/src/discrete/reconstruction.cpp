#include "cf/fvm/Reconstruction.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "cf/common/Error.h"

namespace cf
{
namespace reconstruction
{

Limiter parseLimiter(const std::string& name)
{
    if (name == "minmod") return Limiter::Minmod;
    if (name == "vanLeer") return Limiter::VanLeer;
    if (name == "MC" || name == "mc") return Limiter::MC;
    if (name == "superbee") return Limiter::Superbee;
    cfFatal("reconstruction: unknown limiter '" + name + "'");
    return Limiter::Minmod; // unreachable; keeps -Wreturn-type quiet
}

const char* limiterName(Limiter limiter)
{
    switch (limiter)
    {
        case Limiter::Minmod:   return "minmod";
        case Limiter::VanLeer:  return "vanLeer";
        case Limiter::MC:       return "MC";
        case Limiter::Superbee: return "superbee";
    }
    return "unknown";
}

scalar limiterPhi(scalar r, Limiter limiter)
{
    if (r <= 0.0) return 0.0; // opposite-signed gradients: no extrapolation
    switch (limiter)
    {
        case Limiter::Minmod:
            return std::min(r, 1.0);
        case Limiter::VanLeer:
            return 2.0 * r / (1.0 + r);
        case Limiter::MC:
            return std::min(std::min(2.0 * r, 0.5 * (1.0 + r)), 2.0);
        case Limiter::Superbee:
            return std::max(std::min(2.0 * r, 1.0), std::min(r, 2.0));
    }
    return 0.0;
}

scalar limitedSlope(scalar a, scalar b, scalar c, Limiter limiter)
{
    const scalar s1 = b - a; // upwind-biased slope ~ gP*dx
    if (s1 == 0.0) return 0.0;
    const scalar s2 = c - b; // face slope ~ gC*L
    const scalar r = s2 / s1; // audit's rP = gC/gP
    return limiterPhi(r, limiter) * s1; // audit's phi(rP)*gP, scaled by dx
}

Field<scalar> upwindFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                               const Field<scalar>& phi)
{
    if (cellData.size() < static_cast<std::size_t>(mesh.nCells()) ||
        phi.size() < static_cast<std::size_t>(mesh.nFaces()))
        cfFatal("reconstruction: field/flux size does not match the mesh");

    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    const Field<label>& own = mesh.owner();
    const Field<label>& nb = mesh.neighbour();
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = own[u];
        if (f >= mesh.nInternalFaces() || phi[u] >= 0.0)
            faceData[u] = cellData[static_cast<std::size_t>(o)];
        else
            faceData[u] = cellData[static_cast<std::size_t>(nb[u])];
    }
    return faceData;
}

Field<scalar> musclFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                              const Field<scalar>& phi, Limiter limiter)
{
    if (cellData.size() < static_cast<std::size_t>(mesh.nCells()) ||
        phi.size() < static_cast<std::size_t>(mesh.nFaces()))
        cfFatal("reconstruction: field/flux size does not match the mesh");

    const label nInternal = mesh.nInternalFaces();
    const Field<Vector>& centre = mesh.cellCentres();
    const Field<Vector>& fcentre = mesh.faceCentres();
    // Audit: use the raw owner->neighbour centre vector d = cN - cO. Never the
    // clamped makeInternalOwnerWeights, which would break linear-field exactness.
    const Field<Vector>& delta = mesh.deltaCoeffVec(); // d for internal faces
    const Field<label>& own = mesh.owner();
    const Field<label>& nb = mesh.neighbour();
    const std::vector<std::vector<label>>& cellFaces = mesh.cells();

    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = own[u];

        if (f >= nInternal)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)]; // zeroGradient
            continue;
        }

        const label n = nb[u];
        const label up   = phi[u] >= 0.0 ? o : n;
        const label down = phi[u] >= 0.0 ? n : o;
        const Vector& cu = centre[static_cast<std::size_t>(up)];
        const Vector& d = delta[u]; // d = cN - cO, L = |d|, e = d/L
        const scalar dUD = mag(d);
        const Vector e = d / dUD;
        // flow direction along the centre line (upwind -> downwind)
        const Vector flowE = phi[u] >= 0.0 ? e : -e;

        // The stencil needs the cell just upstream of the upwind cell. Scan
        // the upwind cell's own faces and keep the neighbour that lies farthest
        // upstream along the owner->neighbour centre line.
        label far = -1;
        scalar best = -std::numeric_limits<scalar>::max();
        for (const label g : cellFaces[static_cast<std::size_t>(up)])
        {
            if (g == f) continue;
            const std::size_t v = static_cast<std::size_t>(g);
            label other = -1;
            if (own[v] == up)
            {
                if (g < nInternal) other = nb[v]; // boundary face has no cell
            }
            else if (nb[v] == up)
            {
                other = own[v];
            }
            if (other < 0) continue;
            const scalar score = dot(cu - centre[static_cast<std::size_t>(other)], flowE);
            // the neighbour must actually lie upstream (a transverse neighbour
            // scores ~0 and must not be mistaken for an upstream cell)
            if (score > 1e-12 && score > best)
            {
                best = score;
                far = other;
            }
        }

        const scalar Tu = cellData[static_cast<std::size_t>(up)];
        const scalar Td = cellData[static_cast<std::size_t>(down)];
        scalar value = Tu;
        if (far >= 0)
        {
            const scalar L = limitedSlope(cellData[static_cast<std::size_t>(far)], Tu, Td,
                                          limiter);
            const scalar r = mag(fcentre[u] - cu) / dUD; // 0.5 on a uniform mesh
            value = Tu + L * r;
        }
        else
        {
            // No upstream cell (first cell along the flow): linear ghost cell
            // T_ghost = 2*Tu - Td makes s1 == s2, which keeps the slope exact
            // on linear fields and first order at the domain inlet.
            const scalar L = limitedSlope(2.0 * Tu - Td, Tu, Td, limiter);
            const scalar r = mag(fcentre[u] - cu) / dUD;
            value = Tu + L * r;
        }
        // Monotonicity clamp: a face value may never leave the range of the
        // two cells that share the face (TVD on discontinuities).
        value = std::min(std::max(value, std::min(Tu, Td)), std::max(Tu, Td));
        faceData[u] = value;
    }
    return faceData;
}

namespace
{

/// 5.495: one cell-step along the flow direction `flowE` (sign +1 downstream,
/// -1 upstream) from `cell`, skipping `cameFrom`. Returns -1 when no face
/// neighbour lies strictly in that direction (transverse neighbours project
/// to ~0 and are rejected by the 1e-12 threshold, as in the MUSCL upstream
/// scan above).
label stepAlong(const polyMesh& mesh, label cell, label cameFrom,
                const Vector& flowE, scalar sign)
{
    const Field<label>& own = mesh.owner();
    const Field<label>& nb = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const Field<Vector>& centre = mesh.cellCentres();
    const std::vector<std::vector<label>>& cellFaces = mesh.cells();
    const Vector cc = centre[static_cast<std::size_t>(cell)];
    label bestCell = -1;
    scalar best = 1e-12;
    for (const label f : cellFaces[static_cast<std::size_t>(cell)])
    {
        const std::size_t u = static_cast<std::size_t>(f);
        if (f >= nInternal) continue;
        label other = -1;
        if (own[u] == cell) other = nb[u];
        else if (nb[u] == cell) other = own[u];
        if (other < 0 || other == cameFrom) continue;
        const scalar score =
            sign * dot(centre[static_cast<std::size_t>(other)] - cc, flowE);
        if (score > best)
        {
            best = score;
            bestCell = other;
        }
    }
    return bestCell;
}

/// 5.495: the five-cell flow-ordered line stencil around an internal face.
/// cell[0..4] holds offsets {-2,-1,0,+1,+2}: index 2 is the upwind cell U,
/// index 3 the downwind cell D, index 1/0 the upstream UU/UUU cells, index 4
/// the downstream DD cell; -1 marks a cell outside the domain. x[k] is the
/// signed distance along the flow direction from the face centre (negative
/// upstream, positive downstream).
struct FaceLine
{
    bool ok = false;
    label cell[5] = {-1, -1, -1, -1, -1};
    scalar x[5] = {0, 0, 0, 0, 0};
};

FaceLine faceLine(const polyMesh& mesh, const Field<scalar>& phi, label f)
{
    FaceLine ln;
    const label o = mesh.owner()[static_cast<std::size_t>(f)];
    const label n = mesh.neighbour()[static_cast<std::size_t>(f)];
    const Field<Vector>& centre = mesh.cellCentres();
    const Vector co = centre[static_cast<std::size_t>(o)];
    const Vector cn = centre[static_cast<std::size_t>(n)];
    const Vector d = cn - co;
    const scalar L = mag(d);
    if (!(L > 0)) return ln;
    const Vector e = d / L;
    const scalar p = phi[static_cast<std::size_t>(f)];
    const Vector flowE = p >= 0.0 ? e : (e * -1.0);
    const label U = p >= 0.0 ? o : n;
    const label D = p >= 0.0 ? n : o;
    const Vector xf = mesh.faceCentres()[static_cast<std::size_t>(f)];
    const auto pos = [&](label c)
    {
        return dot(centre[static_cast<std::size_t>(c)] - xf, flowE);
    };
    ln.cell[2] = U;
    ln.x[2] = pos(U);
    ln.cell[3] = D;
    ln.x[3] = pos(D);
    label prev = D;
    label cur = U;
    for (int k = 1; k <= 2; ++k)
    {
        const label nx = stepAlong(mesh, cur, prev, flowE, -1.0);
        if (nx < 0) break;
        prev = cur;
        cur = nx;
        ln.cell[2 - k] = cur;
        ln.x[2 - k] = pos(cur);
    }
    const label dd = stepAlong(mesh, D, U, flowE, 1.0);
    if (dd >= 0)
    {
        ln.cell[4] = dd;
        ln.x[4] = pos(dd);
    }
    ln.ok = true;
    return ln;
}

} // namespace

std::string canonicalDivScheme(const std::string& scheme)
{
    if (scheme == "QUICK" || scheme == "quick") return "quick";
    if (scheme == "NVD" || scheme == "nvd") return "nvd";
    if (scheme == "WENO" || scheme == "weno") return "weno";
    return scheme;
}

bool isLimitedDivScheme(const std::string& scheme)
{
    return scheme == "minmod" || scheme == "vanLeer" || scheme == "MC"
        || scheme == "superbee";
}

bool isDeferredDivScheme(const std::string& scheme)
{
    const std::string c = canonicalDivScheme(scheme);
    return isLimitedDivScheme(scheme) || c == "quick" || c == "nvd"
        || c == "weno";
}

bool isKnownDivScheme(const std::string& scheme)
{
    const std::string c = canonicalDivScheme(scheme);
    return scheme == "upwind" || scheme == "linear" || scheme == "blend"
        || isLimitedDivScheme(scheme) || c == "quick" || c == "nvd"
        || c == "weno";
}

Field<scalar> quickFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                              const Field<scalar>& phi)
{
    if (cellData.size() < static_cast<std::size_t>(mesh.nCells())
        || phi.size() < static_cast<std::size_t>(mesh.nFaces()))
        cfFatal("reconstruction: field/flux size does not match the mesh");
    const label nInternal = mesh.nInternalFaces();
    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = mesh.owner()[u];
        if (f >= nInternal)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)]; // zeroGradient
            continue;
        }
        const FaceLine ln = faceLine(mesh, phi, f);
        if (!ln.ok)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)];
            continue;
        }
        const scalar TU = cellData[static_cast<std::size_t>(ln.cell[2])];
        const scalar TD = cellData[static_cast<std::size_t>(ln.cell[3])];
        scalar xUU = ln.x[1];
        scalar TUU = 0.0;
        if (ln.cell[1] >= 0)
            TUU = cellData[static_cast<std::size_t>(ln.cell[1])];
        else
        {
            // linearly extrapolated ghost upstream cell (linear exact)
            xUU = 2.0 * ln.x[2] - ln.x[3];
            TUU = 2.0 * TU - TD;
        }
        const scalar xU = ln.x[2];
        const scalar xD = ln.x[3];
        const scalar denU = (xU - xUU) * (xU - xD);
        const scalar denD = (xD - xUU) * (xD - xU);
        const scalar denUU = (xUU - xU) * (xUU - xD);
        if (denU == 0.0 || denD == 0.0 || denUU == 0.0)
        {
            faceData[u] = TU;
            continue;
        }
        // quadratic Lagrange weights at x = 0
        const scalar wUU = (xU * xD) / denUU;
        const scalar wU = (xUU * xD) / denU;
        const scalar wD = (xUU * xU) / denD;
        faceData[u] = wUU * TUU + wU * TU + wD * TD;
    }
    return faceData;
}

Field<scalar> nvdFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                            const Field<scalar>& phi)
{
    if (cellData.size() < static_cast<std::size_t>(mesh.nCells())
        || phi.size() < static_cast<std::size_t>(mesh.nFaces()))
        cfFatal("reconstruction: field/flux size does not match the mesh");
    const label nInternal = mesh.nInternalFaces();
    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = mesh.owner()[u];
        if (f >= nInternal)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)];
            continue;
        }
        const FaceLine ln = faceLine(mesh, phi, f);
        if (!ln.ok)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)];
            continue;
        }
        const scalar TU = cellData[static_cast<std::size_t>(ln.cell[2])];
        const scalar TD = cellData[static_cast<std::size_t>(ln.cell[3])];
        scalar TUU = 0.0;
        if (ln.cell[1] >= 0)
            TUU = cellData[static_cast<std::size_t>(ln.cell[1])];
        else
            TUU = 2.0 * TU - TD; // linear ghost at the inflow
        const scalar denom = TD - TUU;
        if (denom == 0.0)
        {
            faceData[u] = TU; // no normalized variation: upwind
            continue;
        }
        const scalar c = (TU - TUU) / denom;
        scalar F = c; // outside (0,1): first-order upwind, bounded
        if (c > 0.0 && c < 1.0)
            F = std::min(std::min(3.0 * c, 0.75 * c + 0.375), 1.0);
        faceData[u] = TUU + F * denom;
    }
    return faceData;
}

Field<scalar> wenoFaceValues(const polyMesh& mesh, const Field<scalar>& cellData,
                             const Field<scalar>& phi, scalar epsilon)
{
    if (cellData.size() < static_cast<std::size_t>(mesh.nCells())
        || phi.size() < static_cast<std::size_t>(mesh.nFaces()))
        cfFatal("reconstruction: field/flux size does not match the mesh");
    if (!(epsilon > 0.0) || !std::isfinite(epsilon))
        cfFatal("reconstruction: WENO epsilon must be finite and positive");
    const label nInternal = mesh.nInternalFaces();
    Field<scalar> faceData(static_cast<std::size_t>(mesh.nFaces()), 0.0);
    for (label f = 0; f < mesh.nFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const label o = mesh.owner()[u];
        if (f >= nInternal)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)];
            continue;
        }
        const FaceLine ln = faceLine(mesh, phi, f);
        if (!ln.ok)
        {
            faceData[u] = cellData[static_cast<std::size_t>(o)];
            continue;
        }
        scalar x[5], v[5];
        for (int k = 0; k < 5; ++k)
        {
            x[k] = ln.x[k];
            if (ln.cell[k] >= 0)
                v[k] = cellData[static_cast<std::size_t>(ln.cell[k])];
        }
        const scalar TU = v[2];
        const scalar TD = v[3];
        if (ln.cell[1] < 0)
        {
            x[1] = 2.0 * x[2] - x[3];
            v[1] = 2.0 * TU - TD;
        }
        if (ln.cell[0] < 0)
        {
            x[0] = 2.0 * x[1] - x[2];
            v[0] = 2.0 * v[1] - TU;
        }
        if (ln.cell[4] < 0)
        {
            x[4] = 2.0 * x[3] - x[2];
            v[4] = 2.0 * TD - TU;
        }
        const scalar d[3] = {0.1, 0.6, 0.3};
        scalar vcand[3], beta[3];
        bool ok = true;
        for (int k = 0; k < 3; ++k)
        {
            const scalar xa = x[k], xb = x[k + 1], xc = x[k + 2];
            const scalar d1 = xb - xa, d2 = xc - xb, dtot = xc - xa;
            if (!(d1 > 0.0) || !(d2 > 0.0) || !(dtot > 0.0))
            {
                ok = false;
                break;
            }
            // quadratic through the three points: p(x) = A + B x + C x^2
            const scalar s1 = (v[k + 1] - v[k]) / d1;
            const scalar s2 = (v[k + 2] - v[k + 1]) / d2;
            const scalar C = (s2 - s1) / dtot;
            const scalar B = s1 - C * (xa + xb);
            const scalar A = v[k] - B * xa - C * xa * xa;
            vcand[k] = A; // p(0): the face-centre value of this candidate
            // Jiang-Shu smoothness indicator in the local stencil span
            const scalar intP1 =
                B * B * (xc - xa) + 2.0 * B * C * (xc * xc - xa * xa)
                + (4.0 / 3.0) * C * C * (xc * xc * xc - xa * xa * xa);
            const scalar intP2 = 4.0 * C * C * (xc - xa);
            const scalar h = 0.5 * dtot;
            beta[k] = h * intP1 + h * h * h * intP2;
            if (!(beta[k] >= 0.0) || !std::isfinite(beta[k])) beta[k] = 0.0;
        }
        if (!ok)
        {
            faceData[u] = TU;
            continue;
        }
        scalar sumA = 0.0, sumAV = 0.0;
        for (int k = 0; k < 3; ++k)
        {
            const scalar denom = epsilon + beta[k];
            const scalar a = d[k] / (denom * denom);
            sumA += a;
            sumAV += a * vcand[k];
        }
        faceData[u] = sumA > 0.0 ? sumAV / sumA : TU;
    }
    return faceData;
}

} // namespace reconstruction
} // namespace cf
