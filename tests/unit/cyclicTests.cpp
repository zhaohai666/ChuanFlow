// Unit tests for 5.445 (increment 3, part 3) and 5.643 (FL6): the patch-level
// rotational cyclic. Two witnesses of different strength. (1) Pure diffusion
// across the cut: the cyclic face value is the internal-face interpolation
// split between two owners, so a scalar Laplace solve on the sector must be
// theta-independent to round-off -- the coupling itself is exact. (2)
// Taylor-Couette on a 90-degree sector joined by the turn against the full
// ring: after 5.643 the cut is assembled as the ring seam it stands for (full
// owner->image-partner chord coefficient, flux-sign-aware upwind convection,
// partner rotation on the vector diffusion RHS, full-chord pressure-correction
// flux), so the sector/ring fixed-point gap falls from 1.3e-3 to 3.6e-7 with
// theta spread 2.1e-6 and pressure-difference gap 1.1e-6 at the tightened
// linear tolerance. The refusals still stop a pairing from meaning "two walls
// that face each other".
#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdlib>
#include <iostream>
#include <vector>

#include "cf/common/Error.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"
#include "cf/fvm/SimpleSolver.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                      \
    do {                                                                      \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }  \
        else          { std::cout << "ok:   " << (msg) << "\n"; }             \
    } while (0)

namespace
{

bool threwError(const std::function<void()>& fn)
{
    try { fn(); }
    catch (const Error&) { return true; }
    return false;
}

/// An annulus r in [ri, ro], one cell thick in z, nt cells around a sector of
/// `sectorAngle` radians. wrap=true closes the ring with ordinary internal
/// faces (the full-annulus reference: sectorAngle must be 2 pi); wrap=false
/// leaves two radial boundary patches cutA/cutB for the cyclic pairing.
struct Annulus
{
    polyMesh mesh;
    label inner = -1, outer = -1, cutA = -1, cutB = -1, front = -1, back = -1;
    int nr = 0, nt = 0;
};

Annulus buildAnnulus(scalar ri, scalar ro, scalar zlen, int nr, int nt,
                     scalar sectorAngle, bool wrap)
{
    const int na = wrap ? nt : nt + 1;
    const auto pidx = [&](int i, int j, int k)
    {
        return static_cast<label>((i * na + (wrap ? j % nt : j)) * 2 + k);
    };
    const auto cell = [&](int i, int j) { return static_cast<label>(i * nt + j); };

    std::vector<std::vector<label>> faces;
    Field<label> owner, neighbour;
    const auto addInternal = [&](std::vector<label> v, label o, label n)
    {
        faces.push_back(std::move(v));
        owner.push_back(o);
        neighbour.push_back(n);
    };
    const auto addBoundary = [&](std::vector<label> v, label o)
    {
        faces.push_back(std::move(v));
        owner.push_back(o);
    };
    // the quad at constant r_i of column j (j wraps in the closed ring)
    const auto rFace = [&](int i, int j)
    {
        const int j2 = wrap ? (j + 1) % nt : j + 1;
        return std::vector<label>{pidx(i, j, 0), pidx(i, j, 1),
                                  pidx(i, j2, 1), pidx(i, j2, 0)};
    };
    // the quad at constant theta_j of row i
    const auto tFace = [&](int i, int j)
    {
        return std::vector<label>{pidx(i, j, 0), pidx(i + 1, j, 0),
                                  pidx(i + 1, j, 1), pidx(i, j, 1)};
    };

    // internal faces first
    for (int i = 1; i < nr; ++i)
        for (int j = 0; j < nt; ++j)
            addInternal(rFace(i, j), cell(i - 1, j), cell(i, j));
    for (int j = 1; j < nt; ++j)
        for (int i = 0; i < nr; ++i)
            addInternal(tFace(i, j), cell(i, j - 1), cell(i, j));
    if (wrap)
        for (int i = 0; i < nr; ++i)
            addInternal(tFace(i, 0), cell(i, 0), cell(i, nt - 1));

    const label nInt = static_cast<label>(faces.size());

    std::vector<polyMesh::Patch> patches;
    const auto startPatch = [&](const char* name, const char* type)
    {
        polyMesh::Patch p;
        p.name = name;
        p.type = type;
        p.start = static_cast<label>(faces.size());
        p.size = 0;
        patches.push_back(p);
        return static_cast<label>(patches.size() - 1);
    };
    const auto endPatch = [&](label id)
    {
        patches[static_cast<std::size_t>(id)].size
            = static_cast<label>(faces.size())
              - patches[static_cast<std::size_t>(id)].start;
    };

    label innerId = -1, outerId = -1, cutAId = -1, cutBId = -1;
    label frontId = -1, backId = -1;
    innerId = startPatch("inner", "wall");
    for (int j = 0; j < nt; ++j) addBoundary(rFace(0, j), cell(0, j));
    endPatch(innerId);

    outerId = startPatch("outer", "wall");
    for (int j = 0; j < nt; ++j) addBoundary(rFace(nr, j), cell(nr - 1, j));
    endPatch(outerId);

    if (!wrap)
    {
        cutAId = startPatch("cutA", "patch");
        for (int i = 0; i < nr; ++i) addBoundary(tFace(i, 0), cell(i, 0));
        endPatch(cutAId);

        cutBId = startPatch("cutB", "patch");
        for (int i = 0; i < nr; ++i) addBoundary(tFace(i, nt), cell(i, nt - 1));
        endPatch(cutBId);
    }

    frontId = startPatch("front", "symmetry");
    for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nt; ++j)
        {
            const int j2 = wrap ? (j + 1) % nt : j + 1;
            addBoundary(std::vector<label>{pidx(i, j, 0), pidx(i + 1, j, 0),
                                           pidx(i + 1, j2, 0), pidx(i, j2, 0)},
                        cell(i, j));
        }
    endPatch(frontId);

    backId = startPatch("back", "symmetry");
    for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nt; ++j)
        {
            const int j2 = wrap ? (j + 1) % nt : j + 1;
            addBoundary(std::vector<label>{pidx(i, j, 1), pidx(i + 1, j, 1),
                                           pidx(i + 1, j2, 1), pidx(i, j2, 1)},
                        cell(i, j));
        }
    endPatch(backId);

    const label nPts = static_cast<label>((nr + 1) * na * 2);
    Field<Vector> pts(static_cast<std::size_t>(nPts), Vector::zero());
    int w = 0;
    for (int i = 0; i <= nr; ++i)
    {
        const scalar r = ri + (ro - ri) * i / nr;
        for (int j = 0; j < na; ++j)
        {
            const scalar th = sectorAngle * j / nt;
            const Vector p{r * std::cos(th), r * std::sin(th), 0.0};
            pts[static_cast<std::size_t>(w++)] = p;
            pts[static_cast<std::size_t>(w++)] = Vector{p.x, p.y, zlen};
        }
    }
    polyMesh mesh(std::move(pts), std::move(faces), std::move(owner),
                  std::move(neighbour), std::move(patches));
    return Annulus{std::move(mesh), innerId, outerId, cutAId, cutBId,
                   frontId, backId, nr, nt};
}

/// Run steady Taylor-Couette (inner cylinder at omega, outer at rest) on an
/// annulus and return the radial profiles: u_theta and p at the cell-centre
/// radius of each radial row, both averaged over the angular index.
struct Profile
{
    std::vector<scalar> r, uTheta, pRow, spread;
    std::vector<Vector> u;
};

Profile runCouette(Annulus& a, scalar ri, scalar ro, scalar omega, scalar nu,
                   bool cyclicCuts)
{
    polyMesh& m = a.mesh;
    volVectorField U(m, "U");
    volScalarField p(m, "p");
    surfaceScalarField phi(m, "phi", 0.0);

    U.setPatchValue(a.inner, "fixedValue", Vector::zero());
    // the moving wall carries a tangential velocity that varies along the
    // patch -- exactly what the per-face prescription is for
    for (label f = m.patches()[static_cast<std::size_t>(a.inner)].start;
         f < m.patches()[static_cast<std::size_t>(a.inner)].start
             + m.patches()[static_cast<std::size_t>(a.inner)].size; ++f)
    {
        const Vector& c = m.faceCentres()[static_cast<std::size_t>(f)];
        U.setFaceValue(f, Vector{-omega * c.y, omega * c.x, 0.0});
    }
    U.setPatchValue(a.outer, "fixedValue", Vector::zero());
    // the thin direction stays zero-gradient rather than symmetry: the normal
    // component of a symmetry face loses its diagonal (coeff 0 against the
    // tangential 1), which trips SIMPLE's shared-rAU component assertion. The
    // flow here has no z forcing and starts at rest in z, so it stays 2D.
    U.setPatchValue(a.front, "zeroGradient", Vector::zero());
    U.setPatchValue(a.back, "zeroGradient", Vector::zero());
    p.setPatchValue(a.inner, "zeroGradient", 0.0);
    p.setPatchValue(a.outer, "zeroGradient", 0.0);
    p.setPatchValue(a.front, "symmetry", 0.0);
    p.setPatchValue(a.back, "symmetry", 0.0);
    if (cyclicCuts)
    {
        U.setPatchValue(a.cutA, "cyclic", Vector::zero());
        U.setPatchValue(a.cutB, "cyclic", Vector::zero());
        p.setPatchValue(a.cutA, "cyclic", 0.0);
        p.setPatchValue(a.cutB, "cyclic", 0.0);
    }
    phi.correctBoundaryFlux(U);

    SimpleControls ctl;
    ctl.maxIterations = 30000;
    ctl.continuityTol = 1e-12;
    ctl.pcorrTol = 1e-13;
    ctl.momentumTol = 1e-12;
    ctl.linearTol = 1e-12;
    ctl.linearMaxIter = 5000;
    // relaxP 0.05 against relaxU 1.0: the Couette radial balance limit-cycles
    // at relaxP 0.3 (measured: dU pinned at 1.1e-2 through 3500 sweeps); 0.05
    // closes to the pcorr floor. The corrected non-orthogonal Laplacian is
    // left out of this anchor: its deferred correction carries an
    // iteration-dependent nonlinearity that pins SIMPLE short of convergence
    // on this curved mesh (documented in README 5.445).
    ctl.relaxU = 0.7;
    ctl.relaxP = 0.05;
    ctl.pRelaxStart = 0.05;
    ctl.pressureFreePredictor = true;
    Schemes sc;
    sc.laplacian = "linear";
    const SimpleResult res = solveIncompressibleSimple(m, U, p, phi, nu, sc, ctl);
    if (!res.converged)
        std::cout << "note: SIMPLE stopped at iter " << res.iterations
                  << " continuity " << res.finalContinuityError << "\n";

    const label nCells = m.nCells();
    std::vector<scalar> uSum(static_cast<std::size_t>(a.nr), 0.0);
    std::vector<scalar> pSum(static_cast<std::size_t>(a.nr), 0.0);
    std::vector<scalar> uMax(static_cast<std::size_t>(a.nr), -1e300);
    std::vector<scalar> uMin(static_cast<std::size_t>(a.nr), 1e300);
    for (label c = 0; c < nCells; ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const Vector& x = m.cellCentres()[u];
        const scalar r = std::sqrt(x.x * x.x + x.y * x.y);
        const Vector et{-x.y / r, x.x / r, 0.0};
        const scalar ut = dot(U.internalField()[u], et);
        const int i = static_cast<int>(c) / a.nt;
        uSum[static_cast<std::size_t>(i)] += ut;
        pSum[static_cast<std::size_t>(i)] += p.internalField()[u];
        uMax[static_cast<std::size_t>(i)] = std::max(uMax[static_cast<std::size_t>(i)], ut);
        uMin[static_cast<std::size_t>(i)] = std::min(uMin[static_cast<std::size_t>(i)], ut);
    }
    Profile pr;
    for (label c = 0; c < nCells; ++c)
        pr.u.push_back(U.internalField()[static_cast<std::size_t>(c)]);
    for (int i = 0; i < a.nr; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        pr.r.push_back(0.5 * (ri + (ro - ri) * i / a.nr
                              + ri + (ro - ri) * (i + 1) / a.nr));
        pr.uTheta.push_back(uSum[u] / a.nt);
        pr.pRow.push_back(pSum[u] / a.nt);
        pr.spread.push_back(uMax[u] - uMin[u]);
    }
    return pr;
}

} // namespace

int main()
{
    const scalar ri = 0.5, ro = 1.0, omega = 1.0, nu = 0.1;
    const scalar twoPi = 6.283185307179586;
    const scalar quarter = twoPi / 4.0;

    // ---- the refusals: a pairing that cannot mean cyclic dies ----
    {
        Annulus a = buildAnnulus(ri, ro, 0.1, 4, 2, quarter, false);
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.cutA, Vector{0, 0, 1},
                                          Vector::zero(), quarter);
        }), "a patch as its own partner refused");
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.front, Vector{0, 0, 1},
                                          Vector::zero(), quarter);
        }), "mismatched patch sizes refused");
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector::zero(),
                                          Vector::zero(), quarter);
        }), "zero axis refused");
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector{0, 0, 1},
                                          Vector::zero(), 0.0);
        }), "zero angle refused");
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector{0, 0, 1},
                                          Vector::zero(), quarter * 0.99);
        }), "an angle that misses the partner refused");
        // inner/outer are concentric arcs: the turn maps each onto itself, so
        // no face of one matches a face of the other -- the isometry check, not
        // just the size check, has to catch this
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.inner, a.outer, Vector{0, 0, 1},
                                          Vector::zero(), quarter);
        }), "concentric arcs refused as partners");
        // a cyclic boundary without a pairing is refused at declaration
        {
            Annulus b = buildAnnulus(ri, ro, 0.1, 4, 2, quarter, false);
            CHECK(threwError([&] {
                volVectorField U(b.mesh, "U");
                U.setPatchValue(b.cutA, "cyclic", Vector::zero());
            }), "cyclic BC without mesh pairing refused");
        }
        // double pairing
        a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector{0, 0, 1},
                                      Vector::zero(), quarter);
        CHECK(threwError([&] {
            a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector{0, 0, 1},
                                          Vector::zero(), quarter);
        }), "re-pairing an already-patched cut refused");
    }

    // ---- the pairing geometry: weights, images, flux-cancelling normals ----
    {
        Annulus a = buildAnnulus(ri, ro, 0.1, 8, 4, quarter, false);
        a.mesh.setPatchCyclicRotation(a.cutA, a.cutB, Vector{0, 0, 1},
                                      Vector::zero(), quarter);
        CHECK(a.mesh.nCyclicFaces() == 16, "both sides of every cut row is paired");
        const polyMesh& m = a.mesh;
        bool half = true, cancel = true, turned = true;
        for (label f = m.patches()[static_cast<std::size_t>(a.cutA)].start;
             f < m.patches()[static_cast<std::size_t>(a.cutA)].start
                 + m.patches()[static_cast<std::size_t>(a.cutA)].size; ++f)
        {
            const std::size_t u = static_cast<std::size_t>(f);
            if (std::abs(m.cyclicWeight(f) - 0.5) > 1e-12) half = false;
            const label g = m.cyclicPartner(f);
            // the two sides of a cut face each other: Sf_A = -R_partner->A(Sf_B)
            const Vector sfA = m.faceSf()[u];
            const Vector sfB = m.faceSf()[static_cast<std::size_t>(g)];
            const Vector turnedB = m.cyclicImageVector(f, sfB);
            if (mag(sfA + turnedB) > 1e-12 * mag(sfA)) cancel = false;
            // a vector on the B side seen from A: e_theta(90 deg) -> e_theta(0)
            const Vector vB{-1.0, 0.0, 0.0};
            const Vector vA = m.cyclicImageVector(f, vB);
            if (mag(vA - Vector{0.0, 1.0, 0.0}) > 1e-12) turned = false;
        }
        CHECK(half, "the cut faces sit at the midpoint of the owner-partner line");
        CHECK(cancel, "paired normals oppose under the turn (fluxes cancel)");
        CHECK(turned, "the partner frame turns vectors with the mesh");
    }

    // ---- pure diffusion across the cut is exact: theta-independence to
    // round-off, because the cyclic face value is the internal-face
    // interpolation and the boundary coefficient against the (1-w) split is
    // the full-face transmissibility ----
    {
        Annulus d = buildAnnulus(ri, ro, 0.1, 8, 4, quarter, false);
        d.mesh.setPatchCyclicRotation(d.cutA, d.cutB, Vector{0, 0, 1},
                                      Vector::zero(), quarter);
        polyMesh& m = d.mesh;
        volScalarField T(m, "T", 0.5);
        T.setPatchValue(d.inner, "fixedValue", 1.0);
        T.setPatchValue(d.outer, "fixedValue", 0.0);
        T.setPatchValue(d.front, "zeroGradient", 0.0);
        T.setPatchValue(d.back, "zeroGradient", 0.0);
        T.setPatchValue(d.cutA, "cyclic", 0.0);
        T.setPatchValue(d.cutB, "cyclic", 0.0);
        // fvMatrix bakes the boundary contribution at assembly, so the cut
        // coupling is a fixed-point iteration over sweeps: iterate to rest.
        fvMatrix::Controls ctl;
        ctl.tol = 1e-14;
        ctl.maxIter = 200000;
        scalar chg = 1;
        for (int sweep = 0; sweep < 300 && chg > 1e-13; ++sweep)
        {
            fvMatrix eqn(m, viewOf(T), "T");
            fvm::laplacian(eqn, 1.0, "none", -1);
            const auto rep = eqn.solve(ctl);
            if (sweep == 299 && !rep.converged)
                std::cout << "FAIL: diffusion linear solve did not converge\n";
            const Field<scalar>& sol = eqn.solution()[0];
            chg = 0;
            for (label c = 0; c < m.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                chg = std::max(chg, std::abs(sol[u] - T.internalField()[u]));
                T.internalField()[u] = sol[u];
            }
        }
        scalar spread = 0;
        for (int i = 0; i < d.nr; ++i)
        {
            scalar mx = -1e300, mn = 1e300;
            for (int j = 0; j < d.nt; ++j)
            {
                const scalar v = T.internalField()[static_cast<std::size_t>(i * d.nt + j)];
                mx = std::max(mx, v);
                mn = std::min(mn, v);
            }
            spread = std::max(spread, mx - mn);
        }
        CHECK(spread < 1e-12, "diffusion through the cyclic cut is theta-exact");
    }

    // ---- A1: sector + cyclic against the full ring, same radial profile ----
    Annulus sec = buildAnnulus(ri, ro, 0.1, 8, 4, quarter, false);
    sec.mesh.setPatchCyclicRotation(sec.cutA, sec.cutB, Vector{0, 0, 1},
                                    Vector::zero(), quarter);
    Profile ps = runCouette(sec, ri, ro, omega, nu, true);

    Annulus full = buildAnnulus(ri, ro, 0.1, 8, 16, twoPi, true);
    Profile pf = runCouette(full, ri, ro, omega, nu, false);

    scalar maxDiff = 0, maxSpread = 0, maxExact = 0, maxPDiff = 0;
    for (int i = 0; i < sec.nr; ++i)
    {
        const std::size_t u = static_cast<std::size_t>(i);
        maxDiff = std::max(maxDiff, std::abs(ps.uTheta[u] - pf.uTheta[u]));
        maxSpread = std::max(maxSpread, ps.spread[u]);
        // closed form: u = a r + b/r with u(ri)=omega ri, u(ro)=0
        const scalar aa = omega * ri * ri / (ri * ri - ro * ro);
        const scalar bb = omega * ri * ri * ro * ro / (ro * ro - ri * ri);
        maxExact = std::max(maxExact,
                            std::abs(ps.uTheta[u] - (aa * ps.r[u] + bb / ps.r[u]))
                                / (omega * ri));
        maxPDiff = std::max(maxPDiff,
                            std::abs((ps.pRow[u] - ps.pRow[0]) - (pf.pRow[u] - pf.pRow[0])));
    }
    std::cout << "sector-vs-full uMax diff: " << maxDiff
              << ", theta spread: " << maxSpread
              << ", vs closed form: " << maxExact
              << ", pressure-difference diff: " << maxPDiff << "\n";
    // measured 2026-12: before 5.643 diff 1.3e-3, spread 1.9e-3, pressure
    // diff 5.7e-4; after the full-chord seam assembly and flux-sign-aware
    // cyclic convection, diff 3.55e-7, spread 2.05e-6, pressure diff 1.12e-6
    // (relaxU 0.7 stable recipe, linear-solve floor 1e-12).
    CHECK(maxDiff < 2e-6, "the cyclic sector matches the full ring to 2e-6");
    CHECK(maxSpread < 1e-5, "the sector's residual theta spread stays at the seam floor");
    CHECK(maxExact < 0.035, "both runs sit within 3.5% of the Couette closed form");
    CHECK(maxPDiff < 5e-6, "the radial pressure difference agrees to 5e-6");

    // ---- the cut flux closes: what leaves the sector enters it back ----
    {
        // rebuild a run just to read phi: rerun the sector solve is expensive;
        // instead check the algebraic closure the pairing guarantees at any
        // field: for a linear U field the face values cancel pairwise.
        polyMesh& m = sec.mesh;
        volVectorField U(m, "U", Vector::zero());
        for (label c = 0; c < m.nCells(); ++c)
        {
            const Vector& x = m.cellCentres()[static_cast<std::size_t>(c)];
            U.internalField()[static_cast<std::size_t>(c)] = Vector{-x.y, x.x, 0.0};
        }
        U.setPatchValue(sec.cutA, "cyclic", Vector::zero());
        U.setPatchValue(sec.cutB, "cyclic", Vector::zero());
        U.setPatchValue(sec.inner, "zeroGradient", Vector::zero());
        U.setPatchValue(sec.outer, "zeroGradient", Vector::zero());
        U.setPatchValue(sec.front, "zeroGradient", Vector::zero());
        U.setPatchValue(sec.back, "zeroGradient", Vector::zero());
        surfaceScalarField phi(m, "phi", 0.0);
        phi.correctBoundaryFlux(U);
        scalar sumA = 0, sumB = 0;
        const auto& pa = m.patches()[static_cast<std::size_t>(sec.cutA)];
        const auto& pb = m.patches()[static_cast<std::size_t>(sec.cutB)];
        for (label f = pa.start; f < pa.start + pa.size; ++f)
            sumA += phi.values()[static_cast<std::size_t>(f)];
        for (label f = pb.start; f < pb.start + pb.size; ++f)
            sumB += phi.values()[static_cast<std::size_t>(f)];
        CHECK(std::abs(sumA + sumB) < 1e-14 * std::max(1.0, std::abs(sumA)),
              "solid-body flux through the cut closes to round-off");
    }

    if (failures)
    {
        std::cout << failures << " cyclic test(s) FAILED\n";
        return 1;
    }
    std::cout << "all cyclic tests passed\n";
    return 0;
}
