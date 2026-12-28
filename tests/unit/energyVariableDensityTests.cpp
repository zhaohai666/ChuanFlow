// 5.668 (PVT3D-VD): variable-density buoyancy departing Boussinesq.
//
// The energy equation's buoyancy has always been the linearised Boussinesq
// deviation f = -beta (T - tRef) gravity. This increment adds an opt-in
// variable-density mode f = (rho_cell - rhoRef)/rhoRef * gravity, with rho_cell
// the provider's density flashed at each cell's own temperature. A synthetic
// provider with a closed-form rho(T) = rhoRef (1 - a (T-tRef) - b (T-tRef)^2)
// lets the checker re-derive the force from the defining formula:
//   * linear rho(T) (b=0) reproduces Boussinesq to round-off (consistency);
//   * nonlinear rho(T) (b!=0) keeps the curvature Boussinesq drops (departure);
//   * the default (mode off) is the Boussinesq path, byte-identical;
//   * loud refusals: no provider, non-positive referenceRho, zero gravity.
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Field.h"
#include "cf/common/Vector.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/EnergySolver.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/Properties.h"

using namespace cf;

namespace
{

int g_fail = 0;
void check(bool ok, const std::string& msg)
{
    if (!ok) { std::cerr << "FAIL: " << msg << "\n"; ++g_fail; }
}
bool close(scalar a, scalar b, scalar tol)
{
    return std::abs(a - b) <= tol * std::max(1.0, std::max(std::abs(a), std::abs(b)));
}

// Synthetic energy fluid with a closed-form per-cell density.
struct SyntheticFluid : public IEnergyFluid
{
    scalar rhoRef, a, b, tRef;
    Field<scalar> rhoCell;
    EnergyFluidState st;
    SyntheticFluid(label n, scalar rhoRef_, scalar a_, scalar b_, scalar tRef_)
        : rhoRef(rhoRef_), a(a_), b(b_), tRef(tRef_),
          rhoCell(static_cast<std::size_t>(n), rhoRef_)
    {
        st.rho = rhoRef; st.mu = 1e-3; st.cp = 4180; st.kappa = 0.6;
        st.beta = a; st.T = tRef;
    }
    EnergyFluidState fluidState() const override { return st; }
    bool refreshFluidState(scalar T) override { st.T = T; return true; }
    std::string fluidName() const override { return "syntheticVD"; }
    const Field<scalar>* densityField() const override { return &rhoCell; }
    bool refreshDensityField(const Field<scalar>& T) override
    {
        bool moved = false;
        for (std::size_t u = 0; u < rhoCell.size(); ++u)
        {
            const scalar dT = T[u] - tRef;
            const scalar r = rhoRef * (1.0 - a * dT - b * dT * dT);
            if (!(r == rhoCell[u])) moved = true;
            rhoCell[u] = r;
        }
        return moved;
    }
};

polyMesh makeBox(label nz)
{
    BlockSides s;
    s.xmin = {"sx0", "symmetry"}; s.xmax = {"sx1", "symmetry"};
    s.ymin = {"sy0", "symmetry"}; s.ymax = {"sy1", "symmetry"};
    s.zmin = {"sz0", "symmetry"}; s.zmax = {"sz1", "symmetry"};
    return BlockMesh::create(Vector::zero(), Vector{0.1, 0.1, 1.0}, 1, 1, nz, s);
}

// Build an energy model on a closed box, initialise a cosine T profile, and
// return the buoyancy force plus the per-cell temperature it was priced at.
struct Result
{
    Field<Vector> f;
    Field<scalar> T;
};
Result run(const EnergyProps& props, IEnergyFluid* fluid, label nz,
           scalar tRef, scalar amp)
{
    polyMesh mesh = makeBox(nz);
    surfaceScalarField phi(mesh, "phi", 0.0);
    EnergyProps p = props;
    p.initialT = tRef;
    p.initialMode = 1;
    p.initialAmplitude = amp;
    p.initialAxis = "z";
    EnergyModel model(mesh, phi, Schemes{}, p, 1e-6, nullptr, nullptr, nullptr,
                      nullptr, fluid, /*fluidOnline=*/true);
    model.initialize();
    Result r;
    r.f = *model.buoyancyForce();
    r.T = model.temperature().internalField();
    return r;
}

bool threw(const std::function<void()>& fn)
{
    try { fn(); } catch (const std::exception&) { return true; }
    return false;
}

} // namespace

int main()
{
    const scalar rhoRef = 1000.0, a = 2.0e-4, tRef = 300.0, amp = 10.0;
    const Vector g{0.0, 0.0, -9.81};
    const label nz = 12;

    EnergyProps base;
    base.rho = rhoRef; base.cp = 4180; base.kappa = 0.6;
    base.tRef = tRef; base.gravity = g;

    // ---- A. Boussinesq reference (mode off) ----
    EnergyProps bouss = base;
    bouss.beta = a;
    SyntheticFluid fb(nz, rhoRef, a, 0.0, tRef);
    Result rb = run(bouss, &fb, nz, tRef, amp);
    bool aOk = true;
    for (std::size_t u = 0; u < rb.f.size(); ++u)
    {
        const scalar dT = rb.T[u] - tRef;
        const scalar fz = -a * dT * g.z;
        if (!close(rb.f[u].z, fz, 1e-12)) aOk = false;
        if (!close(rb.f[u].x, 0.0, 1e-12) || !close(rb.f[u].y, 0.0, 1e-12)) aOk = false;
    }
    check(aOk, "A: Boussinesq force = -beta (T-tRef) g per cell");

    // ---- B. variable-density linear rho(T) reproduces Boussinesq ----
    EnergyProps vdLin = base;
    vdLin.variableDensityBuoyancy = true;
    vdLin.rhoRef = rhoRef;
    SyntheticFluid fl(nz, rhoRef, a, 0.0, tRef);
    Result rl = run(vdLin, &fl, nz, tRef, amp);
    bool bOk = true;
    scalar maxDiff = 0;
    for (std::size_t u = 0; u < rl.f.size(); ++u)
    {
        maxDiff = std::max(maxDiff, std::abs(rl.f[u].z - rb.f[u].z));
        if (!close(rl.f[u].z, rb.f[u].z, 1e-12)) bOk = false;
        // independent re-derivation from rho(T)
        const scalar dT = rl.T[u] - tRef;
        const scalar rho = rhoRef * (1.0 - a * dT);
        const scalar fz = (rho - rhoRef) / rhoRef * g.z;
        if (!close(rl.f[u].z, fz, 1e-12)) bOk = false;
    }
    check(bOk, "B: linear variable-density reproduces Boussinesq (maxDiff "
                   + std::to_string(maxDiff) + ")");

    // ---- C. variable-density nonlinear rho(T) departs by the curvature ----
    const scalar b = 5.0e-6;
    EnergyProps vdNl = base;
    vdNl.variableDensityBuoyancy = true;
    vdNl.rhoRef = rhoRef;
    SyntheticFluid fnl(nz, rhoRef, a, b, tRef);
    Result rn = run(vdNl, &fnl, nz, tRef, amp);
    bool cOk = true;
    scalar maxDep = 0;
    for (std::size_t u = 0; u < rn.f.size(); ++u)
    {
        const scalar dT = rn.T[u] - tRef;
        const scalar rho = rhoRef * (1.0 - a * dT - b * dT * dT);
        const scalar fz = (rho - rhoRef) / rhoRef * g.z;
        if (!close(rn.f[u].z, fz, 1e-12)) cOk = false;
        // departure from Boussinesq is exactly -b dT^2 * g
        const scalar dep = -b * dT * dT * g.z;
        if (!close(rn.f[u].z - rb.f[u].z, dep, 1e-10)) cOk = false;
        maxDep = std::max(maxDep, std::abs(rn.f[u].z - rb.f[u].z));
    }
    check(cOk, "C: nonlinear variable-density keeps curvature (maxDeparture "
                   + std::to_string(maxDep) + ")");
    check(maxDep > 1e-6, "C: the departure is non-trivial");

    // ---- D. loud refusals ----
    check(threw([&]{ EnergyProps p = base; p.variableDensityBuoyancy = true;
                     p.rhoRef = rhoRef; run(p, nullptr, nz, tRef, amp); }),
          "D: variable-density without a provider refuses");
    check(threw([&]{ EnergyProps p = base; p.variableDensityBuoyancy = true;
                     p.rhoRef = 0.0; p.validate(); }),
          "D: non-positive referenceRho refuses");
    check(threw([&]{ EnergyProps p = base; p.variableDensityBuoyancy = true;
                     p.rhoRef = rhoRef; p.gravity = Vector::zero(); p.validate(); }),
          "D: zero gravity refuses");
    // a provider without a per-cell density (default densityField null) refuses
    struct NoDensity : public IEnergyFluid
    {
        EnergyFluidState fluidState() const override { return EnergyFluidState{1000,1e-3,4180,0.6,2e-4,300}; }
        bool refreshFluidState(scalar) override { return false; }
        std::string fluidName() const override { return "noDensity"; }
    } nd;
    check(threw([&]{ EnergyProps p = base; p.variableDensityBuoyancy = true;
                     p.rhoRef = rhoRef; run(p, &nd, nz, tRef, amp); }),
          "D: provider without densityField refuses");

    if (g_fail) { std::cerr << g_fail << " CHECK(S) FAILED\n"; return 1; }
    std::cout << "ALL VARIABLE-DENSITY BUOYANCY CHECKS PASSED\n";
    return 0;
}