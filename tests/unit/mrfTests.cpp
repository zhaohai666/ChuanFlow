// Unit tests for 5.444 (M1), the rotating frame (MRF): the two closed forms
// that witness each term on its own -- solid-body rotation (centrifugal is an
// exact gradient: U stays at rest, p becomes the paraboloid) and the rotating
// duct (Coriolis on a plug flow tilts the cross-channel pressure slope by
// exactly -2 omega U0) -- plus the refusals that stop a zone name from
// silently meaning "no rotation".
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/MrfZone.h"
#include "cf/fvm/PisoSolver.h"
#include "cf/fvm/PressureCorrection.h"
#include "cf/fvm/SimpleSolver.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                    \
    do {                                                                    \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; } \
        else          { std::cout << "ok:   " << (msg) << "\n"; }            \
    } while (0)

namespace
{

bool threwError(const std::function<void()>& fn)
{
    try { fn(); }
    catch (const Error&) { return true; }
    return false;
}

polyMesh box(const Vector& size, const Vector& cells, const BlockSides& s)
{
    return BlockMesh::create(Vector::zero(), size,
                             static_cast<label>(cells.x), static_cast<label>(cells.y),
                             static_cast<label>(cells.z), s);
}

} // namespace

int main()
{
    // ---- the refusals: a rotating zone that cannot mean anything dies ----
    {
        polyMesh m = box(Vector{0.2, 0.2, 0.1}, Vector{4, 4, 1}, BlockSides{});
        std::vector<label> all(static_cast<std::size_t>(m.nCells()));
        for (std::size_t i = 0; i < all.size(); ++i)
            all[i] = static_cast<label>(i);

        // zero axis
        CHECK(threwError([&] {
            MrfZone z;
            MrfZone::Zone zz;
            zz.name = "a"; zz.cells = all; zz.axis = Vector::zero(); zz.omega = 1.0;
            z.addZone(m, zz);
        }), "zero axis refused");

        // zero omega: a frame that does not rotate is the inertial frame
        CHECK(threwError([&] {
            MrfZone z;
            MrfZone::Zone zz;
            zz.name = "a"; zz.cells = all; zz.axis = Vector{0, 0, 1}; zz.omega = 0.0;
            z.addZone(m, zz);
        }), "zero omega refused");

        // two zones sharing a cell
        CHECK(threwError([&] {
            MrfZone z;
            MrfZone::Zone a;
            a.name = "a"; a.cells = all; a.axis = Vector{0, 0, 1}; a.omega = 1.0;
            z.addZone(m, a);
            MrfZone::Zone b;
            b.name = "b"; b.cells = all; b.axis = Vector{0, 0, 1}; b.omega = 2.0;
            z.addZone(m, b);
        }), "overlapping rotating zones refused");

        // the dict path: both speeds, unknown key, no speed
        CHECK(threwError([&] {
            const Dictionary d = Dictionary::parseString(
                "rotor { cells (0 1 2); origin (0 0 0); axis (0 0 1);"
                " omega 1; rpm 2; }");
            MrfZone::fromDict(m, d);
        }), "omega together with rpm refused");
        CHECK(threwError([&] {
            const Dictionary d = Dictionary::parseString(
                "rotor { cells (0 1 2); origin (0 0 0); axis (0 0 1);"
                " omega 1; blade 3; }");
            MrfZone::fromDict(m, d);
        }), "unknown zone key refused");
        CHECK(threwError([&] {
            const Dictionary d = Dictionary::parseString(
                "rotor { cells (0 1 2); origin (0 0 0); axis (0 0 1); }");
            MrfZone::fromDict(m, d);
        }), "a zone with no speed refused");
    }

    // ---- zone ownership: outside the box the frame does not exist ----
    {
        polyMesh m = box(Vector{0.2, 0.2, 0.1}, Vector{4, 4, 1}, BlockSides{});
        MrfZone z;
        MrfZone::Zone zz;
        zz.name = "half";
        const auto& cc = m.cellCentres();
        for (label c = 0; c < m.nCells(); ++c)
            if (cc[static_cast<std::size_t>(c)].x < 0.1)
                zz.cells.push_back(c);
        zz.origin = Vector{0.1, 0.1, 0.0};
        zz.axis = Vector{0, 0, 1};
        zz.omega = 5.0;
        z.addZone(m, zz);
        CHECK(!zz.cells.empty() &&
              static_cast<label>(zz.cells.size()) < m.nCells(),
              "the half-domain zone owns some but not all cells");
        int outside = 0;
        for (label c = 0; c < m.nCells(); ++c)
        {
            const Vector a = z.acceleration(c, Vector{1.0, 0.0, 0.0});
            const bool in = z.zoneOf(c) >= 0;
            if (!in)
            {
                ++outside;
                if (a.x != 0 || a.y != 0 || a.z != 0 || z.head(c) != 0.0)
                    CHECK(false, "a cell outside the zone carries rotation");
            }
        }
        CHECK(outside > 0, "cells outside the zone read zero acceleration and zero head");
    }

    // ---- A1: solid-body rotation, the centrifugal closed form ----
    //
    // A closed box at rest in the rotating frame is an exact steady solution:
    // U = 0 with p = |omega x r|^2 / 2 + C (the Coriolis term vanishes at rest
    // and the centrifugal term is an exact gradient the pressure absorbs).
    //
    // The witness cannot be bit-level, and the reason is the scheme's own
    // boundary closure, not the rotation: the Dirichlet Poisson carries the
    // wall face with the one-sided difference (p_f - p_c)/(h/2), which is off
    // by omega^2 h / 4 against the true wall gradient of a quadratic, while
    // the predictor flux through a no-slip wall is exactly zero. The two
    // closure halves cannot both be exact for a paraboloid on any bounded
    // mesh (OpenFOAM's pEqn carries the identical one-sided boundary); the
    // solved field is the paraboloid plus a global O(h/R) correction. The
    // assertions below are therefore set at the measured closure level, and
    // the separation from every wrong term assembly stays wide: a missing
    // centrifugal leaves the fluid flying outward (uMax of the tip-speed
    // scale), a wrong factor 2 or a sign flip leaves p - head varying by
    // O(headMax). A2's interior-column slope is the near-exact witness.
    //
    // Two controls make the iteration's fixed point the discrete momentum
    // balance:
    //   * pressureFreePredictor with relaxU = 1: HbyA = U + rAU grad p^n is
    //     then the full pressure-free response, so the Poisson reads
    //     L p = div flux(rAU force) = L head (up to the closure above).
    //     Without the option the predictor carries the deferred response and
    //     the fixed point is (2 - relaxU) L p = div flux(rAU force): with
    //     relaxU 0.7 the pressure lands at 1/1.3 of the head and a residual
    //     velocity compensates (measured: uMax 3.2e-2, piezo spread 16% of
    //     headMax). The channel cannot see this -- its p is harmonic -- the
    //     paraboloid is exactly the field that can.
    //   * the wall pressure BC carries the head: d(head)/dn = omega^2 r.n is
    //     not zero on the walls, so a zeroGradient p boundary contradicts the
    //     closed form at the boundary cells. The faces are prescribed the
    //     exact paraboloid value (fixedValue with per-face overrides).
    {
        BlockSides s;
        s.xmin = {"left", "wall"};
        s.xmax = {"right", "wall"};
        s.ymin = {"bottom", "wall"};
        s.ymax = {"top", "wall"};
        s.zmin = {"front", "wall"};
        s.zmax = {"back", "wall"};
        polyMesh m = box(Vector{0.2, 0.2, 0.1}, Vector{8, 8, 1}, s);

        const scalar om = 5.0;
        const Vector origin{0.1, 0.1, 0.0};
        const auto headAt = [&](const Vector& x)
        {
            const Vector r = x - origin;
            return 0.5 * om * om * (r.x * r.x + r.y * r.y);
        };

        volVectorField U(m, "U");
        volScalarField p(m, "p");
        surfaceScalarField phi(m, "phi", 0.0);
        for (const char* n : {"left", "right", "bottom", "top", "front", "back"})
        {
            U.setPatchValue(m.patchIdByName(n), "fixedValue", Vector::zero());
            p.setPatchValue(m.patchIdByName(n), "fixedValue", 0.0);
        }
        const auto& fc = m.faceCentres();
        for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
            p.setFaceValue(f, headAt(fc[static_cast<std::size_t>(f)]));
        phi.correctBoundaryFlux(U);

        MrfZone z;
        MrfZone::Zone zz;
        zz.name = "whole";
        for (label c = 0; c < m.nCells(); ++c)
            zz.cells.push_back(c);
        zz.origin = origin;
        zz.axis = Vector{0, 0, 1};
        zz.omega = om;
        z.addZone(m, zz);

        // The startup gain of the local-response Poisson against the whole-
        // domain centrifugal source is exactly the regime pRelaxStart exists
        // for (SimpleSolver.h: K ~ 70 on the elongated channel). momentumTol
        // is the honest stop: the predictor continuity can close while the
        // pressure is still ramping toward the paraboloid, and momentumTol = 0
        // would let that early state be reported as converged.
        SimpleControls ctl;
        ctl.maxIterations = 4000;
        ctl.continuityTol = 1e-12;
        ctl.pcorrTol = 1e-12;
        ctl.linearTol = 1e-11;
        ctl.linearMaxIter = 5000;
        ctl.relaxU = 1.0;
        ctl.relaxP = 0.3;
        ctl.pRelaxStart = 0.05;
        ctl.momentumTol = 1e-7;
        ctl.pressureFreePredictor = true;
        ctl.mrf = &z;
        // nu 0.1: the local-response gain against a whole-domain centrifugal
        // source is what pRelaxStart ramps, but at nu 0.01 the rAU of this
        // 8x8x1 box leaves the coupled iteration in a limit cycle (measured:
        // dU pinned at 1.38 for 4000 sweeps); an order of magnitude more
        // diffusion bounds rAU and it settles in ~80 sweeps. nu does not move
        // the fixed point -- at rest the momentum balance is force = grad p
        // whatever the diffusion.
        Schemes sc;
        const SimpleResult res = solveIncompressibleSimple(m, U, p, phi, 0.1, sc, ctl);

        bool finite = res.converged;
        for (const Vector& u : U.internalField())
            if (!std::isfinite(u.x) || !std::isfinite(u.y) || !std::isfinite(u.z))
                finite = false;
        for (const scalar x : p.internalField())
            if (!std::isfinite(x)) finite = false;
        CHECK(finite, "solid-body rotation converges to a finite field");
        if (!finite) return 1;   // NaN comparisons would fake the checks below

        scalar uMax = 0.0;
        for (const Vector& u : U.internalField()) uMax = std::max(uMax, mag(u));
        scalar piezoMin = 1e300, piezoMax = -1e300, headMax = 0.0;
        for (label c = 0; c < m.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar piezo = p.internalField()[u] - z.head(c);
            piezoMin = std::min(piezoMin, piezo);
            piezoMax = std::max(piezoMax, piezo);
            headMax = std::max(headMax, z.head(c));
        }
        const scalar spread = piezoMax - piezoMin;
        const scalar tipSpeed = om * std::sqrt(2.0) * 0.1;   // omega * r_max
        CHECK(uMax < 0.01 * tipSpeed,
              "the fluid at rest in the frame stays at rest (centrifugal absorbed)");
        CHECK(spread < 0.2 * headMax,
              "p tracks the paraboloid to within the boundary closure defect");
        std::cout << "info: solid-body uMax " << uMax << " (tip " << tipSpeed
                  << ") piezoSpread " << spread << " (" << spread / headMax
                  << " of headMax) iters " << res.iterations << "\n";
    }

    // ---- A2: the rotating duct, the Coriolis closed form ----
    //
    // A plug U0 x^2 in a frame rotating at omega about +z needs, at rest in
    // the frame, dp/dy = omega^2 y - 2 omega U0: the centrifugal head plus
    // the Coriolis on the plug. The tilt -2 omega U0 IS the witness -- no
    // Coriolis leaves the slope at omega^2 y alone, a flipped sign doubles
    // the error to 4 omega U0, a missing factor 2 halves the tilt.
    //
    // It runs as a PISO transient, not a steady SIMPLE duct, and the reason
    // is measured, not stylistic: the steady duct with a whole-domain
    // centrifugal source is exactly the elongated-channel regime whose
    // local-response gain K ~ 70 (SimpleSolver.h) diverges the pressure
    // loop at any relaxation (dp 1.8 -> 66 -> 3790 per sweep, and the same
    // with the Coriolis removed -- it is the Poisson, not the rotation).
    // PISO's rAU <= dt (fvm::ddt puts V/dt on the diagonal) bounds every
    // correction, and the same duct closes continuity to 1e-10 per step.
    //
    // The walls are no-slip (the momentum diagonal must stay component-
    // shared: a symmetry face drops the normal component's wall diagonal
    // and the solver's rAU = V/aDiag assumption cfFatals), so a boundary
    // layer grows from t = 0 and the plug core only lives for a few hundred
    // steps at nu 1e-4. Forty steps (delta ~ 2 mm < dy) is the window, and
    // the witness averages each row's pressure over the interior columns:
    // the wall cells carry a checkerboard the core does not, and the
    // column mean of the linear ramp is exact while single-cell differences
    // are not (measured: 1.8e-4 vs 3e-1 at the same step).
    {
        const scalar Lx = 0.1, H = 0.1, U0 = 0.3, om = 2.0, dt = 1e-3, NU = 1e-4;
        const label nx = 8, ny = 16;
        BlockSides s;
        s.xmin = {"left", "inlet"};
        s.xmax = {"right", "outlet"};
        s.ymin = {"bottom", "wall"};
        s.ymax = {"top", "wall"};
        s.zmin = {"front", "symmetry"};
        s.zmax = {"back", "symmetry"};
        polyMesh m = box(Vector{Lx, H, 0.1}, Vector{double(nx), double(ny), 1.0}, s);
        const auto pAt = [&](const Vector& x)
        {
            return om * om * (x.x * x.x + x.y * x.y) / 2.0 - 2.0 * om * U0 * x.y;
        };

        volVectorField U(m, "U");
        volScalarField p(m, "p");
        surfaceScalarField phi(m, "phi", 0.0);
        U.setPatchValue(m.patchIdByName("left"), "fixedValue", Vector{U0, 0, 0});
        p.setPatchValue(m.patchIdByName("left"), "zeroGradient", 0.0);
        U.setPatchValue(m.patchIdByName("right"), "zeroGradient", Vector::zero());
        p.setPatchValue(m.patchIdByName("right"), "fixedValue", 0.0);
        for (const char* n : {"bottom", "top"})
        {
            U.setPatchValue(m.patchIdByName(n), "fixedValue", Vector::zero());
            p.setPatchValue(m.patchIdByName(n), "fixedValue", 0.0);
        }
        for (const char* n : {"front", "back"})
        {
            U.setPatchValue(m.patchIdByName(n), "zeroGradient", Vector::zero());
            p.setPatchValue(m.patchIdByName(n), "zeroGradient", 0.0);
        }
        // the closed form on every boundary face and in every cell: the
        // pressure starts where its own boundary conditions say it is
        const auto& fc = m.faceCentres();
        for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
            p.setFaceValue(f, pAt(fc[static_cast<std::size_t>(f)]));
        for (Vector& u : U.internalField()) u = Vector{U0, 0.0, 0.0};
        phi.correctBoundaryFlux(U);
        updatePhiInternal(m, U, phi);
        const auto& cc = m.cellCentres();
        for (label c = 0; c < m.nCells(); ++c)
            p.internalField()[static_cast<std::size_t>(c)] = pAt(cc[static_cast<std::size_t>(c)]);

        MrfZone z;
        MrfZone::Zone zz;
        zz.name = "whole";
        for (label c = 0; c < m.nCells(); ++c)
            zz.cells.push_back(c);
        zz.origin = Vector::zero();
        zz.axis = Vector{0, 0, 1};
        zz.omega = om;
        z.addZone(m, zz);

        PisoControls ctl;
        ctl.dt = dt;
        ctl.correctors = 2;
        ctl.continuityTol = 1e-8;   // the probe closed at 2e-10; the default
                                    // 1e-10 is the linear noise floor here
        ctl.mrf = &z;
        Schemes sc;
        sc.ddt = "Euler";
        bool ok = true;
        for (int n = 0; n < 40; ++n)
        {
            const PisoStepResult res =
                solveTransientIncompressiblePiso(m, U, p, phi, NU, sc, ctl);
            if (!res.converged) ok = false;
        }
        CHECK(ok, "the rotating duct closed continuity on every step");

        // rows j = 5 and j = 10 (y = 0.034 and 0.066), averaged over the
        // interior columns; the closed form's slope at the midpoint y is
        // omega^2 y - 2 omega U0
        scalar pLo = 0.0, pHi = 0.0;
        label cnt = 0;
        for (label i = 2; i < nx - 1; ++i)
        {
            pLo += p.internalField()[static_cast<std::size_t>(i + 5 * nx)];
            pHi += p.internalField()[static_cast<std::size_t>(i + 10 * nx)];
            ++cnt;
        }
        const scalar dy = H / ny;
        const scalar yLo = (5 + 0.5) * dy, yHi = (10 + 0.5) * dy;
        const scalar got = (pHi - pLo) / cnt / (yHi - yLo);
        const scalar want = om * om * 0.5 * (yLo + yHi) - 2.0 * om * U0;
        const scalar err = got - want;
        CHECK(std::abs(err) < 0.05,
              "the cross-channel slope carries -2 omega U0 (Coriolis, sign and factor)");
        std::cout << "info: duct core slope " << got << " want " << want
                  << " err " << err << " (2 omega U0 = " << 2.0 * om * U0 << ")\n";
    }

    if (failures)
    {
        std::cout << failures << " test(s) FAILED\n";
        return 1;
    }
    std::cout << "all mrf unit tests passed\n";
    return 0;
}
