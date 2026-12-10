// Unit tests for 5.446 (increment 4), the ALE relative flux inside the
// pressure-velocity coupling: every flux the SIMPLE/PISO step closes on is
// phi = (U - U_m).Sf, the pressure equation of a deforming mesh carries the
// dV/dt the mesh actually swept, the momentum history term is priced on the
// OLD volume, and the step reports the Geometric Conservation Law defect.
//
// The witnesses are the two closed forms ALE is defined by:
//   * a uniform velocity on a rigidly translating mesh is an exact fixed
//     point (round-off level), and the flux it carries is the relative one --
//     the plain run without the hook differs by exactly U_m.Sf, so the hook
//     is shown to have moved the flux, not just to have left the answer;
//   * a piston cavity whose mesh expands self-similarly keeps the fluid at
//     the piston speed with a flat pressure, its total volume matches the
//     analytic A*L(t), and the GCL residual sits at round-off; the twin run
//     without the dV/dt closure instead ramps pressure -- the closure is what
//     makes the cavity solvable, not decoration.
// Uniform expansion (the aleApp's second arm) is the truncation witness: the
// GCL defect is first order in dt, so halving dt halves it.
//
// The refusals guard the combinations the relative flux does not carry: a
// total-pressure face (absolute Bernoulli speed), a cyclic cut (one-sided
// mesh velocity across a paired face), a volume change declared without a
// mesh velocity, and BDF2 history on a deforming mesh.
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

#include "cf/common/Error.h"
#include "cf/fvm/Ale.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PisoSolver.h"
#include "cf/fvm/PressureCorrection.h"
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

polyMesh box(const Vector& size, const Vector& cells, const BlockSides& s)
{
    return BlockMesh::create(Vector::zero(), size,
                             static_cast<label>(cells.x), static_cast<label>(cells.y),
                             static_cast<label>(cells.z), s);
}

scalar uDeviation(const volVectorField& U, const Vector& want)
{
    scalar e = 0.0;
    for (const Vector& u : U.internalField()) e = std::max(e, mag(u - want));
    return e;
}

scalar pSpread(const volScalarField& p)
{
    scalar lo = 1e300, hi = -1e300;
    for (const scalar x : p.internalField()) { lo = std::min(lo, x); hi = std::max(hi, x); }
    return hi - lo;
}

} // namespace

int main()
{
    // ---- the refusals: an ALE hook that could mean two things dies ----
    {
        BlockSides s;
        s.xmin = {"left", "wall"}; s.xmax = {"right", "wall"};
        s.ymin = {"bottom", "wall"}; s.ymax = {"top", "wall"};
        s.zmin = {"front", "symmetry"}; s.zmax = {"back", "symmetry"};
        polyMesh m = box(Vector{0.5, 0.2, 0.2}, Vector{4, 2, 1}, s);
        volVectorField U(m, "U");
        volScalarField p(m, "p");
        surfaceScalarField phi(m, "phi", 0.0);
        U.setPatchValue(m.patchIdByName("left"), "fixedValue", Vector{1, 0, 0});
        U.setPatchValue(m.patchIdByName("right"), "fixedValue", Vector::zero());
        p.setPatchValue(m.patchIdByName("right"), "fixedValue", 0.0);

        // a vertex velocity that is not per-vertex
        Field<Vector> badVel(3, Vector{0.1, 0, 0});
        CHECK(threwError([&] { faceMeshVelocity(m, badVel); }),
              "a mesh vertex velocity of the wrong length is refused");

        PisoControls pc;
        pc.meshVertexVel = &badVel;
        CHECK(threwError([&] { solveTransientIncompressiblePiso(m, U, p, phi, 0.01, Schemes{}, pc); }),
              "PISO refuses a mesh vertex velocity that is not per-vertex");

        // a volume change with no mesh velocity to close against
        Field<scalar> oldVol(static_cast<std::size_t>(m.nCells()), 0.1);
        pc.meshVertexVel = nullptr;
        pc.cellVolumesOld = &oldVol;
        CHECK(threwError([&] { solveTransientIncompressiblePiso(m, U, p, phi, 0.01, Schemes{}, pc); }),
              "cellVolumesOld without meshVertexVel is refused");

        // old volumes of the wrong length
        Field<Vector> vel(static_cast<std::size_t>(m.nPoints()), Vector{0.1, 0, 0});
        Field<scalar> badVol(3, 0.1);
        pc.meshVertexVel = &vel;
        pc.cellVolumesOld = &badVol;
        CHECK(threwError([&] { solveTransientIncompressiblePiso(m, U, p, phi, 0.01, Schemes{}, pc); }),
              "PISO refuses cellVolumesOld that is not per-cell");
        pc.cellVolumesOld = nullptr;

        // BDF2 history on a deforming mesh
        oldVol = Field<scalar>(static_cast<std::size_t>(m.nCells()), 0.1);
        Field<Vector> UOldOld(static_cast<std::size_t>(m.nCells()), Vector::zero());
        Schemes bdf; bdf.ddt = "backward";
        pc.cellVolumesOld = &oldVol;
        pc.uTimeOldOld = &UOldOld;
        pc.dtPrev = pc.dt;
        CHECK(threwError([&] { solveTransientIncompressiblePiso(m, U, p, phi, 0.01, bdf, pc); }),
              "a deforming mesh with a BDF2 history is refused, not downgraded");
        pc.cellVolumesOld = nullptr;
        pc.uTimeOldOld = nullptr;

        // total pressure + ALE
        U.setPatchTotalPressure(m.patchIdByName("left"), 10.0, Vector{1, 0, 0}, p);
        CHECK(threwError([&] { solveTransientIncompressiblePiso(m, U, p, phi, 0.01, Schemes{}, pc); }),
              "a total-pressure patch with an ALE mesh velocity is refused");
        U.setPatchValue(m.patchIdByName("left"), "fixedValue", Vector{1, 0, 0});

        // cyclic + ALE: a single 90-degree annular sector cell whose radial
        // cuts are a valid rotational pair (the quarter turn about z carries
        // cutA onto cutB with opposing turned normals), then the declaration.
        Field<Vector> sp(8, Vector::zero());
        sp[0] = Vector{1, 0, 0}; sp[1] = Vector{2, 0, 0};
        sp[2] = Vector{2, 0, 1}; sp[3] = Vector{1, 0, 1};
        sp[4] = Vector{0, 1, 0}; sp[5] = Vector{0, 2, 0};
        sp[6] = Vector{0, 2, 1}; sp[7] = Vector{0, 1, 1};
        std::vector<std::vector<label>> sf = {
            {0, 1, 2, 3}, {4, 5, 6, 7}, {0, 3, 7, 4},
            {1, 2, 6, 5}, {0, 1, 5, 4}, {3, 2, 6, 7}};
        Field<label> own, nb;
        for (int i = 0; i < 6; ++i) own.push_back(0);
        std::vector<polyMesh::Patch> pats(6);
        const char* nm[6] = {"cutA", "cutB", "inner", "outer", "front", "back"};
        const char* ty[6] = {"patch", "patch", "wall", "wall", "symmetry", "symmetry"};
        for (int i = 0; i < 6; ++i)
        {
            pats[static_cast<std::size_t>(i)].name = nm[i];
            pats[static_cast<std::size_t>(i)].type = ty[i];
            pats[static_cast<std::size_t>(i)].start = i;
            pats[static_cast<std::size_t>(i)].size = 1;
        }
        polyMesh sm(std::move(sp), std::move(sf), std::move(own),
                    std::move(nb), std::move(pats));
        sm.setPatchCyclicRotation(sm.patchIdByName("cutA"), sm.patchIdByName("cutB"),
                                  Vector{0, 0, 1}, Vector::zero(), 1.5707963267948966);
        volVectorField Us(sm, "U");
        volScalarField ps(sm, "p");
        surfaceScalarField phis(sm, "phi", 0.0);
        Us.setPatchValue(sm.patchIdByName("cutA"), "cyclic", Vector::zero());
        Field<Vector> svel(static_cast<std::size_t>(sm.nPoints()), Vector{0.1, 0, 0});
        PisoControls pc2;
        pc2.meshVertexVel = &svel;
        CHECK(threwError([&] { solveTransientIncompressiblePiso(sm, Us, ps, phis, 0.01, Schemes{}, pc2); }),
              "a cyclic patch with an ALE mesh velocity is refused");
        SimpleControls sc;
        sc.meshVertexVel = &svel;
        CHECK(threwError([&] { solveIncompressibleSimple(sm, Us, ps, phis, 0.01, Schemes{}, sc); }),
              "SIMPLE refuses the same incompatible boundaries");
    }

    // ---- A1: SIMPLE, uniform flow on a rigidly translating mesh ----
    //
    // U = U0 uniform, mesh velocity Um constant: every cell's closed relative
    // flux sums to (U0 - Um) . sum Sf = 0 exactly, so the fixed point is the
    // initial field with a flat pressure. The plain twin carries the absolute
    // flux and agrees with the ALE one on U and p but differs on phi by
    // exactly Um . Sf -- the witness that the hook moved the flux it claims to.
    {
        BlockSides s;
        s.xmin = {"left", "wall"}; s.xmax = {"right", "wall"};
        s.ymin = {"bottom", "wall"}; s.ymax = {"top", "wall"};
        s.zmin = {"front", "wall"}; s.zmax = {"back", "wall"};
        polyMesh m = box(Vector{1.0, 0.2, 0.2}, Vector{8, 2, 2}, s);
        const Vector U0{0.7, 0.05, 0.0}, Um{0.25, 0.0, 0.0};

        volVectorField U(m, "U");
        volScalarField p(m, "p");
        surfaceScalarField phi(m, "phi", 0.0);
        for (label patch = 0; patch < m.nPatches(); ++patch)
            U.setPatchValue(patch, "fixedValue", U0);
        p.setPatchValue(m.patchIdByName("right"), "fixedValue", 0.0);
        for (Vector& u : U.internalField()) u = U0;
        phi.correctBoundaryFlux(U);
        updatePhiInternal(m, U, phi);

        const Field<Vector> vel(static_cast<std::size_t>(m.nPoints()), Um);
        SimpleControls ctl;
        ctl.maxIterations = 50;
        ctl.continuityTol = 1e-12;
        ctl.pcorrTol = 1e-12;
        ctl.momentumTol = 1e-10;
        ctl.linearTol = 1e-11;
        ctl.meshVertexVel = &vel;
        Schemes sc;
        const SimpleResult res = solveIncompressibleSimple(m, U, p, phi, 0.01, sc, ctl);

        CHECK(res.converged, "the translating-mesh plug flow is a fixed point of SIMPLE");
        const scalar dev = uDeviation(U, U0);
        CHECK(dev < 1e-10, "U stays exactly U0 on the translating mesh");
        CHECK(pSpread(p) < 1e-10, "the pressure stays flat");
        scalar phiErr = 0.0;
        const auto& sf = m.faceSf();
        for (label f = 0; f < m.nInternalFaces(); ++f)
            phiErr = std::max(phiErr, std::abs(phi.values()[static_cast<std::size_t>(f)]
                                               - dot(U0 - Um, sf[static_cast<std::size_t>(f)])));
        CHECK(phiErr < 1e-13,
              "the internal flux is the RELATIVE one, (U0 - Um) . Sf, to round-off");
        std::cout << "info: SIMPLE ALE uDev " << dev << " pSpread " << pSpread(p)
                  << " phiRelErr " << phiErr << " iters " << res.iterations << "\n";

        // the plain twin: same answer for U and p, absolute flux on phi
        volVectorField U2(m, "U2");
        volScalarField p2(m, "p2");
        surfaceScalarField phi2(m, "phi2", 0.0);
        for (label patch = 0; patch < m.nPatches(); ++patch)
            U2.setPatchValue(patch, "fixedValue", U0);
        p2.setPatchValue(m.patchIdByName("right"), "fixedValue", 0.0);
        for (Vector& u : U2.internalField()) u = U0;
        phi2.correctBoundaryFlux(U2);
        updatePhiInternal(m, U2, phi2);
        SimpleControls ctl2 = ctl;
        ctl2.meshVertexVel = nullptr;
        solveIncompressibleSimple(m, U2, p2, phi2, 0.01, sc, ctl2);
        scalar dPhi = 0.0;
        for (label f = 0; f < m.nInternalFaces(); ++f)
            dPhi = std::max(dPhi, std::abs(phi.values()[static_cast<std::size_t>(f)]
                                           - phi2.values()[static_cast<std::size_t>(f)]));
        const scalar want = std::abs(dot(Um, sf[0]));   // x-normal face: Um . Sf
        CHECK(dPhi > 0.5 * want,
              "the hook really moved the flux: ALE and plain phi differ by U_m . Sf");
    }

    // ---- A1b: PISO, the mesh actually translating ----
    {
        BlockSides s;
        s.xmin = {"left", "wall"}; s.xmax = {"right", "wall"};
        s.ymin = {"bottom", "wall"}; s.ymax = {"top", "wall"};
        s.zmin = {"front", "wall"}; s.zmax = {"back", "wall"};
        polyMesh m = box(Vector{1.0, 0.2, 0.2}, Vector{8, 2, 2}, s);
        const Vector U0{0.7, 0.05, 0.0}, Um{0.25, 0.0, 0.0};
        const scalar dt = 1e-3;

        volVectorField U(m, "U");
        volScalarField p(m, "p");
        surfaceScalarField phi(m, "phi", 0.0);
        for (label patch = 0; patch < m.nPatches(); ++patch)
            U.setPatchValue(patch, "fixedValue", U0);
        p.setPatchValue(m.patchIdByName("right"), "fixedValue", 0.0);
        for (Vector& u : U.internalField()) u = U0;
        phi.correctBoundaryFlux(U);
        updatePhiInternal(m, U, phi);

        const Field<Vector> vel(static_cast<std::size_t>(m.nPoints()), Um);
        PisoControls ctl;
        ctl.dt = dt;
        ctl.continuityTol = 1e-10;
        ctl.meshVertexVel = &vel;
        Schemes sc;
        sc.ddt = "Euler";
        bool ok = true;
        scalar gclMax = 0.0;
        for (int n = 0; n < 20; ++n)
        {
            const Field<scalar> oldVol = m.cellVolumes();
            Field<Vector> pts = m.points();
            for (Vector& x : pts) x = x + Um * dt;
            m.movePoints(pts);
            ctl.cellVolumesOld = &oldVol;
            const PisoStepResult res = solveTransientIncompressiblePiso(m, U, p, phi, 0.01, sc, ctl);
            if (!res.converged) ok = false;
            gclMax = std::max(gclMax, res.gclResidualMax);
        }
        CHECK(ok, "the translating mesh closed ALE continuity on every PISO step");
        CHECK(gclMax < 1e-12, "a rigid translation is GCL-exact (dV=0, sweep=0)");
        CHECK(uDeviation(U, U0) < 1e-9, "U stays exactly U0 through 20 moving steps");
        CHECK(pSpread(p) < 1e-9, "the pressure stays flat through 20 moving steps");
        std::cout << "info: PISO rigid uDev " << uDeviation(U, U0)
                  << " pSpread " << pSpread(p) << " gclMax " << gclMax << "\n";
    }

    // ---- A2: the piston cavity, the volume closed form ----
    //
    // A 1D cavity, left face fixed, piston face at x = L(t) = L0 + s t moving
    // at +s; the mesh vertices move linearly, Um(x0) = s x0 / L0, so every
    // cell keeps dV/dt = s V_c / L0 exactly (the face-vertex average is exact
    // in 1D) and the GCL residual is round-off. The fluid answer is U = s
    // uniform with a flat pressure: the relative convection carries
    // -s dV/dt per cell and the old-volume history term carries +s dV/dt, and
    // they cancel only when BOTH the pressure-equation source and the history
    // correction are in. The twin run without cellVolumesOld has no closure:
    // its pressure ramps against the shrinking cells.
    {
        const scalar L0 = 1.0, A = 0.1, S = 0.1, dt = 0.01;
        const int nSteps = 20;
        BlockSides s;
        s.xmin = {"left", "wall"}; s.xmax = {"piston", "wall"};
        s.ymin = {"bottom", "wall"}; s.ymax = {"top", "wall"};
        s.zmin = {"front", "wall"}; s.zmax = {"back", "wall"};

        const auto run = [&](bool withClosure, scalar& gclMax, scalar& dev,
                             scalar& spread, bool& ok)
        {
            polyMesh m = box(Vector{L0, A, A}, Vector{10, 1, 1}, s);
            volVectorField U(m, "U");
            volScalarField p(m, "p");
            surfaceScalarField phi(m, "phi", 0.0);
            for (label patch = 0; patch < m.nPatches(); ++patch)
                U.setPatchValue(patch, "fixedValue", Vector{S, 0, 0});
            p.setPatchValue(m.patchIdByName("piston"), "fixedValue", 0.0);
            for (Vector& u : U.internalField()) u = Vector{S, 0, 0};
            const auto& pts0 = m.points();
            Field<Vector> vel(static_cast<std::size_t>(m.nPoints()), Vector::zero());
            for (std::size_t i = 0; i < pts0.size(); ++i)
                vel[i] = Vector{S * pts0[i].x / L0, 0.0, 0.0};
            // the initial flux is the relative one: seeding the absolute phi
            // and letting the first step discover ALE is a startup transient
            // the run then decays for tens of steps (measured: dp 9e-3 at the
            // first step, ~0.7x per step after)
            const Field<Vector> fm = faceMeshVelocity(m, vel);
            phi.correctBoundaryFlux(U, &fm);
            updatePhiInternal(m, U, phi, &fm);

            PisoControls ctl;
            ctl.dt = dt;
            ctl.continuityTol = 1e-10;
            ctl.linearTol = 1e-12;   // the fixed point is exact; the residual
                                     // here is linear-iteration noise, so the
                                     // solve is tightened to show it
            ctl.meshVertexVel = &vel;
            Schemes sc;
            sc.ddt = "Euler";
            ok = true;
            for (int n = 0; n < nSteps; ++n)
            {
                const Field<scalar> oldVol = m.cellVolumes();
                Field<Vector> pts = m.points();
                for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = pts[i] + vel[i] * dt;
                m.movePoints(pts);
                ctl.cellVolumesOld = withClosure ? &oldVol : nullptr;
                const PisoStepResult res =
                    solveTransientIncompressiblePiso(m, U, p, phi, 0.01, sc, ctl);
                if (!res.converged) ok = false;
                gclMax = std::max(gclMax, res.gclResidualMax);
            }
            dev = uDeviation(U, Vector{S, 0, 0});
            spread = pSpread(p);
            // the analytic volume of the whole cavity
            scalar volTot = 0.0;
            for (const scalar v : m.cellVolumes()) volTot += v;
            const scalar want = A * A * (L0 + S * nSteps * dt);
            return std::abs(volTot - want) / want;
        };

        scalar gclMax = 0.0, dev = 0.0, spread = 0.0;
        bool ok = false;
        const scalar volErr = run(true, gclMax, dev, spread, ok);
        CHECK(ok, "the piston cavity closed ALE continuity on every step");
        CHECK(volErr < 1e-12, "the cavity volume matches A * L(t) analytically");
        CHECK(gclMax < 1e-12, "the piston motion is GCL-exact to round-off");
        CHECK(dev < 1e-9, "the fluid rides the piston speed exactly");
        CHECK(spread < 1e-9, "the pressure stays flat with the dV/dt closure");
        std::cout << "info: piston volErr " << volErr << " gclMax " << gclMax
                  << " uDev " << dev << " pSpread " << spread << "\n";

        scalar gcl2 = 0.0, dev2 = 0.0, spread2 = 0.0;
        bool ok2 = false;
        run(false, gcl2, dev2, spread2, ok2);
        CHECK(spread2 > 100.0 * std::max(spread, 1e-30) && spread2 > 1e-4,
              "without the dV/dt closure the cavity pressure ramps instead of resting");
        std::cout << "info: piston twin (no closure) pSpread " << spread2
                  << " uDev " << dev2 << "\n";
    }

    // ---- A3: uniform expansion, the truncation witness ----
    //
    // The aleApp's expansion arm measured the GCL defect of a face-vertex
    // average against the true volume rate: first order in dt. The solver
    // inherits exactly that defect through the dV/dt source, so the witness
    // is twofold: the fluid at rest stays at rest to the level the defect
    // allows, and halving dt halves the reported GCL residual.
    {
        const scalar L = 0.5, rate = 0.2;
        const auto arm = [&](scalar dt, int nSteps, scalar& gclLast, scalar& uMax)
        {
            BlockSides s;
            s.xmin = {"x0", "wall"}; s.xmax = {"x1", "wall"};
            s.ymin = {"y0", "wall"}; s.ymax = {"y1", "wall"};
            s.zmin = {"z0", "wall"}; s.zmax = {"z1", "wall"};
            polyMesh m = box(Vector{L, L, L}, Vector{4, 4, 4}, s);
            volVectorField U(m, "U");
            volScalarField p(m, "p");
            surfaceScalarField phi(m, "phi", 0.0);
            for (label patch = 0; patch < m.nPatches(); ++patch)
                U.setPatchValue(patch, "fixedValue", Vector::zero());
            p.setPatchValue(m.patchIdByName("x1"), "fixedValue", 0.0);
            phi.correctBoundaryFlux(U);

            const auto& pts0 = m.points();
            Field<Vector> vel(static_cast<std::size_t>(m.nPoints()), Vector::zero());
            for (std::size_t i = 0; i < pts0.size(); ++i)
                vel[i] = pts0[i] * rate;

            PisoControls ctl;
            ctl.dt = dt;
            ctl.continuityTol = 1e-8;
            ctl.meshVertexVel = &vel;
            Schemes sc;
            sc.ddt = "Euler";
            for (int n = 0; n < nSteps; ++n)
            {
                const Field<scalar> oldVol = m.cellVolumes();
                Field<Vector> pts = m.points();
                for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = pts[i] + vel[i] * dt;
                m.movePoints(pts);
                ctl.cellVolumesOld = &oldVol;
                const PisoStepResult res =
                    solveTransientIncompressiblePiso(m, U, p, phi, 0.01, sc, ctl);
                gclLast = res.gclResidualMax;   // the last step, same final time
                for (const Vector& u : U.internalField()) uMax = std::max(uMax, mag(u));
            }
        };
        scalar gcl1 = 0.0, uMax1 = 0.0, gcl2 = 0.0, uMax2 = 0.0;
        arm(0.01, 10, gcl1, uMax1);
        arm(0.005, 20, gcl2, uMax2);
        CHECK(gcl1 > 0.0, "uniform expansion reports a nonzero GCL defect (honest)");
        CHECK(gcl1 / gcl2 > 1.5 && gcl1 / gcl2 < 2.5,
              "the GCL defect is first order in dt: halving dt halves it");
        // The bound is the measured response to the first-order GCL defect
        // (uMax ~ 2e-3 against the motion's own scale rate*L = 0.1, i.e. 2%);
        // a missing dV/dt closure instead leaves the fluid a full cell speed
        // off rest per step. The dt/2 arm must move the fluid less: the
        // response rides the defect it is forced by.
        CHECK(uMax1 < 5e-3, "the fluid at rest stays at rest to the defect level");
        CHECK(uMax2 < uMax1, "halving dt halves the defect and with it the drift");
        std::cout << "info: expansion gcl dt " << gcl1 << " dt/2 " << gcl2
                  << " ratio " << gcl1 / gcl2 << " uMax " << uMax1 << "/" << uMax2 << "\n";
    }

    if (failures)
    {
        std::cout << failures << " test(s) FAILED\n";
        return 1;
    }
    std::cout << "all ale-solver unit tests passed\n";
    return 0;
}
