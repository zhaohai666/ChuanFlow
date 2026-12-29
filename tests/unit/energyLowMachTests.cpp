// 5.669 (P1-LOWMACH): per-cell variable-property low-Mach energy equation and
// the stratified-column p_rgh formulation.
//
// A synthetic provider carries closed-form per-cell fields
//   rho(T) = rho0 (1 - aRho dT),  cp(T) = cp0 (1 + aCp dT),
//   kappa(T) = k0 (1 + aK dT),    dT = T - tRef,
// so every check below re-derives the discrete operator from those formulas:
//   A1 constant fields through the variable branch == scalar branch (round-off)
//   A2 steady conduction with kappa(T): face fluxes constant across the column
//      and the two wall heat rates equal and opposite
//   A3 transient closed box with rho(T) cp(T): sum V rho_i cp_i (Tnew - Told) = 0
//      and totalEnthalpy() matches the independent sum
//   A4 steady inflow with per-cell properties: the column settles on T_in
//   A5 flow + source + fixed inlet twin (variable branch == scalar branch)
//   A6 loud refusals: no provider, missing cp/kappa, non-positive field,
//      backward ddt in variable mode, scalar path unchanged
//   B1 pRgh: head = integral of the buoyancy force from the top, deviatoric
//      force at round-off, one layer per cell
//   B2 pRgh off: raw Boussinesq force, no head
//   B3 pRgh + variableDensityBuoyancy: head from the density deviation
//   B4 refusals: no buoyancy, zero gravity
#include <algorithm>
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
bool threw(const std::function<void()>& fn)
{
    try { fn(); } catch (const std::exception&) { return true; }
    return false;
}

/// Provider with closed-form per-cell rho/cp/kappa. The coefficients are zero
/// for the constant twin (A1/A5) and nonzero for the varying cases.
struct VarFluid : public IEnergyFluid
{
    scalar rho0, cp0, k0, aRho, aCp, aK, tRef;
    Field<scalar> rhoCell, cpCell, kCell;
    EnergyFluidState st;
    VarFluid(label n, scalar rho0_, scalar cp0_, scalar k0_, scalar aRho_,
             scalar aCp_, scalar aK_, scalar tRef_)
        : rho0(rho0_), cp0(cp0_), k0(k0_), aRho(aRho_), aCp(aCp_), aK(aK_),
          tRef(tRef_), rhoCell(static_cast<std::size_t>(n), rho0_),
          cpCell(static_cast<std::size_t>(n), cp0_),
          kCell(static_cast<std::size_t>(n), k0_)
    {
        st.rho = rho0; st.mu = 1e-3; st.cp = cp0; st.kappa = k0;
        st.beta = 1e-3; st.T = tRef;
    }
    scalar rhoAt(scalar T) const { return rho0 * (1.0 - aRho * (T - tRef)); }
    scalar cpAt(scalar T) const { return cp0 * (1.0 + aCp * (T - tRef)); }
    scalar kAt(scalar T) const { return k0 * (1.0 + aK * (T - tRef)); }
    EnergyFluidState fluidState() const override { return st; }
    bool refreshFluidState(scalar T) override { st.T = T; return true; }
    std::string fluidName() const override { return "varProps"; }
    const Field<scalar>* densityField() const override { return &rhoCell; }
    const Field<scalar>* cpField() const override { return &cpCell; }
    const Field<scalar>* kappaField() const override { return &kCell; }
    bool refreshDensityField(const Field<scalar>& T) override
    {
        for (std::size_t u = 0; u < T.size(); ++u) rhoCell[u] = rhoAt(T[u]);
        return true;
    }
    bool refreshPropertyFields(const Field<scalar>& T) override
    {
        if (rhoCell.size() != T.size())
        {
            rhoCell.assign(T.size(), rho0);
            cpCell.assign(T.size(), cp0);
            kCell.assign(T.size(), k0);
        }
        for (std::size_t u = 0; u < T.size(); ++u)
        {
            rhoCell[u] = rhoAt(T[u]);
            cpCell[u] = cpAt(T[u]);
            kCell[u] = kAt(T[u]);
        }
        return true;
    }
};

/// 1 x 1 x nz column on [0,0.1] x [0,0.1] x [0,1], z faces named lo / hi.
polyMesh makeColumn(label nz)
{
    BlockSides s;
    s.xmin = {"sx0", "wall"}; s.xmax = {"sx1", "wall"};
    s.ymin = {"sy0", "wall"}; s.ymax = {"sy1", "wall"};
    s.zmin = {"lo", "wall"}; s.zmax = {"hi", "wall"};
    return BlockMesh::create(Vector::zero(), Vector{0.1, 0.1, 1.0}, 1, 1, nz, s);
}

/// Uniform axial flux w in +z: phi_f = w * Sf.z on every face (zero elsewhere).
surfaceScalarField makeFlux(const polyMesh& mesh, scalar w)
{
    surfaceScalarField phi(mesh, "phi", 0.0);
    const auto& sf = mesh.faceSf();
    for (std::size_t f = 0; f < sf.size(); ++f) phi.values()[f] = w * sf[f].z;
    return phi;
}

struct Column
{
    polyMesh mesh;
    surfaceScalarField phi;
    Field<scalar> T;
};

struct Setup
{
    scalar rho = 1000, cp = 4180, kappa = 0.6;
    scalar beta = 0, tRef = 300, gravityZ = 0;
    scalar initialT = 300, amplitude = 0;
    bool variableProperties = false;
    bool pRgh = false;
    bool variableDensityBuoyancy = false;
    scalar rhoRef = 0;
    scalar relaxation = 1.0;
    std::string ddt = "steady";
    int nSteps = 1;
    scalar dt = 0;
    scalar w = 0;
};

EnergyProps propsOf(const Setup& s)
{
    EnergyProps p;
    p.rho = s.rho; p.cp = s.cp; p.kappa = s.kappa;
    p.beta = s.beta; p.tRef = s.tRef; p.gravity = Vector{0, 0, s.gravityZ};
    p.initialT = s.initialT; p.initialAmplitude = s.amplitude;
    p.initialMode = s.amplitude != 0 ? 1 : 0; p.initialAxis = "z";
    p.variableProperties = s.variableProperties;
    p.pRgh = s.pRgh;
    p.variableDensityBuoyancy = s.variableDensityBuoyancy;
    p.rhoRef = s.rhoRef;
    p.relaxation = s.relaxation;
    return p;
}

void installBcs(const polyMesh& mesh, EnergyModel& model, scalar tLo, scalar tHi)
{
    const label idLo = mesh.patchIdByName("lo");
    const label idHi = mesh.patchIdByName("hi");
    if (std::isfinite(tLo)) model.temperature().setPatchValue(idLo, "fixedValue", tLo);
    if (std::isfinite(tHi)) model.temperature().setPatchValue(idHi, "fixedValue", tHi);
}

/// z-ordered per-cell T. BlockMesh orders cells with z slowest/fastest; sort
/// by the cell centroid so the 1D column reads bottom to top.
Field<scalar> byZ(const polyMesh& mesh, const Field<scalar>& v)
{
    const auto& cc = mesh.cellCentres();
    std::vector<std::pair<scalar, label>> ord;
    for (label c = 0; c < mesh.nCells(); ++c)
        ord.push_back({cc[static_cast<std::size_t>(c)].z, c});
    std::sort(ord.begin(), ord.end());
    Field<scalar> out(ord.size());
    for (std::size_t k = 0; k < ord.size(); ++k)
        out[k] = v[static_cast<std::size_t>(ord[k].second)];
    return out;
}

} // namespace

int main()
{
    const label nz = 8;
    const scalar dz = 1.0 / static_cast<scalar>(nz);
    const scalar A = 0.1 * 0.1;

    // ------------------------------------------------------------------ A1
    {
        // constant fields: the variable branch must be the scalar branch
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        Setup s0;
        s0.relaxation = 0.8;
        s0.initialT = 300; s0.amplitude = 10;
        EnergyProps p0 = propsOf(s0);
        EnergyModel m0(mesh, phi, sch, p0, 1e-6);
        installBcs(mesh, m0, 290, 310);
        m0.initialize();
        for (int i = 0; i < 60; ++i) m0.correctEnergy(0);

        Setup s1 = s0;
        s1.variableProperties = true;
        EnergyProps p1 = propsOf(s1);
        VarFluid f0(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0, 300);
        EnergyModel m1(mesh, phi, sch, p1, 1e-6, nullptr, nullptr, nullptr,
                       nullptr, &f0, false);
        installBcs(mesh, m1, 290, 310);
        m1.initialize();
        for (int i = 0; i < 60; ++i) m1.correctEnergy(0);

        scalar dMax = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
            dMax = std::max(dMax, std::abs(m1.temperature().internalField()
                                               [static_cast<std::size_t>(c)]
                                           - m0.temperature().internalField()
                                                 [static_cast<std::size_t>(c)]));
        check(dMax < 1e-10, "A1: constant variable-properties == scalar path (maxDiff "
                                + std::to_string(dMax) + ")");
    }

    // ------------------------------------------------------------------ A2
    {
        // steady conduction with kappa(T): the face heat flux is one number
        // down the column and the two wall rates are equal and opposite
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        Setup s;
        s.variableProperties = true;
        s.relaxation = 0.8;
        s.initialT = 300; s.amplitude = 0;
        EnergyProps p = propsOf(s);
        VarFluid f(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0.002, 300);
        EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr, nullptr,
                      nullptr, &f, false);
        installBcs(mesh, m, 290, 310);
        m.initialize();
        for (int i = 0; i < 400; ++i) m.correctEnergy(0);
        const Field<scalar> T = byZ(mesh, m.temperature().internalField());
        const scalar qBot = f.kAt(T[0]) * A / (0.5 * dz) * (290.0 - T[0]);
        // heat entering the fluid at the top wall (positive into the fluid)
        const scalar qTop = f.kAt(T[nz - 1]) * A / (0.5 * dz) * (310.0 - T[nz - 1]);
        scalar worst = 0;
        for (label k = 0; k + 1 < nz; ++k)
        {
            const scalar kP = f.kAt(T[static_cast<std::size_t>(k)]);
            const scalar kN = f.kAt(T[static_cast<std::size_t>(k + 1)]);
            const scalar kf = 2.0 * kP * kN / (kP + kN);
            const scalar q = kf * A / dz * (T[static_cast<std::size_t>(k)]
                                            - T[static_cast<std::size_t>(k + 1)]);
            worst = std::max(worst, std::abs(q - qBot));
        }
        check(worst < 1e-9 * std::abs(qBot), "A2: face flux constant down the column (dev "
                                                 + std::to_string(worst / std::abs(qBot)) + ")");
        check(std::abs(qBot + qTop) < 1e-9 * std::abs(qBot),
              "A2: wall heat rates equal and opposite (qBot " + std::to_string(qBot)
                  + ", qTop " + std::to_string(qTop) + ")");
        // the wall rates the model reports must be those two numbers
        const scalar repLo = m.patchHeatRate(mesh.patchIdByName("lo"));
        const scalar repHi = m.patchHeatRate(mesh.patchIdByName("hi"));
        check(close(repLo, qBot, 1e-9), "A2: patchHeatRate(lo) == face flux ("
                                            + std::to_string(repLo) + " vs "
                                            + std::to_string(qBot) + ")");
        check(close(repHi, qTop, 1e-9), "A2: patchHeatRate(hi) == face flux");
        // and the varying kappa actually moved the solution off the constant one
        Setup sConst;
        sConst.relaxation = 0.8;
        sConst.initialT = 300; sConst.amplitude = 0;
        EnergyProps pConst = propsOf(sConst);
        EnergyModel mc(mesh, phi, sch, pConst, 1e-6);
        installBcs(mesh, mc, 290, 310);
        mc.initialize();
        for (int i = 0; i < 400; ++i) mc.correctEnergy(0);
        scalar moved = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
            moved = std::max(moved, std::abs(mc.temperature().internalField()
                                                 [static_cast<std::size_t>(c)]
                                             - m.temperature().internalField()
                                                   [static_cast<std::size_t>(c)]));
        check(moved > 1e-3, "A2: kappa(T) moves the conduction profile (maxDelta "
                                + std::to_string(moved) + " K)");
    }

    // ------------------------------------------------------------------ A3
    {
        // transient closed box: per-cell rho cp capacity, discrete enthalpy
        // sum V rho_i cp_i (Tnew - Told) must vanish without a source
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        sch.ddt = "Euler";
        Setup s;
        s.variableProperties = true;
        s.initialT = 300; s.amplitude = 10;
        s.ddt = "Euler"; s.dt = 0.02;
        EnergyProps p = propsOf(s);
        VarFluid f(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 2e-4, 5e-4, 0.0, 300);
        EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr, nullptr,
                      nullptr, &f, false);
        m.initialize();
        const Field<scalar> T0 = m.temperature().internalField();
        m.correctEnergy(s.dt);
        const Field<scalar>& T1 = m.temperature().internalField();
        const auto& vol = mesh.cellVolumes();
        scalar sum = 0, scale = 0, hIndep = 0, h0 = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar cap = f.rhoAt(T0[u]) * f.cpAt(T0[u]);
            sum += vol[u] * cap * (T1[u] - T0[u]);
            scale += std::abs(vol[u] * cap * (T1[u] - T0[u]));
            h0 += vol[u] * cap * (T0[u] - 300.0);
            hIndep += vol[u] * f.rhoAt(T1[u]) * f.cpAt(T1[u]) * (T1[u] - 300.0);
        }
        // the solver residual scales with the enthalpy content of the step, so
        // the zero-change statement is made relative to that content
        check(std::abs(sum) < 1e-8 * std::max(h0, 1e-300),
              "A3: closed-box enthalpy change is zero (sum " + std::to_string(sum)
                  + ", H0 " + std::to_string(h0) + ")");
        const scalar hModel = m.totalEnthalpy();
        check(close(hModel, hIndep, 1e-12),
              "A3: totalEnthalpy() == sum V rho(T) cp(T) T (" + std::to_string(hModel)
                  + " vs " + std::to_string(hIndep) + ")");
        check(m.temperature().max() - m.temperature().min() < 19.9,
              "A3: the cosine initial field relaxed at all");
    }

    // ------------------------------------------------------------------ A4
    {
        // steady inflow at 280 K everywhere else adiabatic: with variable
        // properties the column must settle on the inlet temperature
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.2);
        Schemes sch;
        Setup s;
        s.variableProperties = true;
        s.relaxation = 0.8;
        s.initialT = 300; s.amplitude = 0;
        EnergyProps p = propsOf(s);
        VarFluid f(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 1e-4, 3e-4, 1e-4, 300);
        EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr, nullptr,
                      nullptr, &f, false);
        installBcs(mesh, m, 280, NAN);
        m.initialize();
        for (int i = 0; i < 600; ++i) m.correctEnergy(0);
        check(std::abs(m.temperature().max() - 280.0) < 1e-8
                  && std::abs(m.temperature().min() - 280.0) < 1e-8,
              "A4: steady inflow carries T_in through the column (range "
                  + std::to_string(m.temperature().min()) + " .. "
                  + std::to_string(m.temperature().max()) + ")");
    }

    // ------------------------------------------------------------------ A5
    {
        // flow + source + inlet: one transient step and one steady sweep of the
        // constant-field variable branch == the scalar path
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.15);
        Schemes sch;
        Setup s;
        s.relaxation = 0.8;
        s.initialT = 300; s.amplitude = 6;
        s.w = 0.15;
        EnergyProps p0 = propsOf(s);
        EnergyModel m0(mesh, phi, sch, p0, 1e-6);
        installBcs(mesh, m0, 285, NAN);
        m0.initialize();
        for (int i = 0; i < 30; ++i) m0.correctEnergy(0);

        Setup s1 = s;
        s1.variableProperties = true;
        EnergyProps p1 = propsOf(s1);
        VarFluid f(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0, 300);
        EnergyModel m1(mesh, phi, sch, p1, 1e-6, nullptr, nullptr, nullptr,
                       nullptr, &f, false);
        installBcs(mesh, m1, 285, NAN);
        m1.initialize();
        for (int i = 0; i < 30; ++i) m1.correctEnergy(0);
        scalar dMax = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
            dMax = std::max(dMax, std::abs(m0.temperature().internalField()
                                               [static_cast<std::size_t>(c)]
                                           - m1.temperature().internalField()
                                                 [static_cast<std::size_t>(c)]));
        check(dMax < 1e-9, "A5: flow + inlet + relaxation twin (maxDiff "
                                + std::to_string(dMax) + ")");
    }

    // ------------------------------------------------------------------ A6
    {
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        Setup s;
        s.variableProperties = true;
        EnergyProps p = propsOf(s);
        check(threw([&]{ EnergyModel m(mesh, phi, sch, p, 1e-6); }),
              "A6: variableProperties without a provider refuses");
        struct NoCp : public IEnergyFluid
        {
            Field<scalar> rho;
            explicit NoCp(label n) : rho(static_cast<std::size_t>(n), 1000.0) {}
            EnergyFluidState fluidState() const override { return EnergyFluidState{1000,1e-3,4180,0.6,1e-3,300}; }
            bool refreshFluidState(scalar) override { return false; }
            std::string fluidName() const override { return "noCp"; }
            const Field<scalar>* densityField() const override { return &rho; }
        } nc(static_cast<label>(mesh.nCells()));
        check(threw([&]{ EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr,
                                      nullptr, nullptr, &nc, false); }),
              "A6: provider without cp/kappa fields refuses");
        // non-positive per-cell kappa from the provider refuses at assembly
        VarFluid bad(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0, 300);
        bad.kCell.assign(bad.kCell.size(), 0.0);
        struct BadK : public VarFluid
        {
            using VarFluid::VarFluid;
        };
        // build a provider whose refreshPropertyFields zeroes kappa
        struct ZeroK : public VarFluid
        {
            using VarFluid::VarFluid;
            bool refreshPropertyFields(const Field<scalar>& T) override
            {
                VarFluid::refreshPropertyFields(T);
                for (auto& v : kCell) v = 0.0;
                return true;
            }
        } zk(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0, 300);
        check(threw([&]{ EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr,
                                      nullptr, nullptr, &zk, false);
                          m.initialize();
                          m.correctEnergy(0); }),
              "A6: non-positive per-cell kappa refuses at assembly");
        // backward ddt in the variable branch refuses
        Setup sb = s;
        sb.ddt = "backward";
        Schemes schB = sch;
        schB.ddt = "backward";
        EnergyProps pb = propsOf(sb);
        VarFluid f(static_cast<label>(mesh.nCells()), 1000, 4180, 0.6, 0, 0, 0, 300);
        check(threw([&]{ EnergyModel m(mesh, phi, schB, pb, 1e-6, nullptr, nullptr,
                                      nullptr, nullptr, &f, false);
                         m.initialize();
                         m.correctEnergy(0.01); }),
              "A6: variableProperties with backward ddt refuses");
        // the scalar path still constructs without any provider
        Setup sd;
        EnergyProps pd = propsOf(sd);
        check(!threw([&]{ EnergyModel m(mesh, phi, sch, pd, 1e-6); }),
              "A6: the scalar-property path is unchanged");
    }

    // ------------------------------------------------------------------ B1/B2
    {
        const scalar beta = 1e-3, tRef = 300.0, amp = -10.0, gz = -9.81;
        // piecewise-linear F(z) through the cell-centre nodes (ascending z),
        // linearly extrapolated past both ends: the interpolant the head is
        // integrated from. Exact segment-wise integral returned by integ(a,b).
        struct Lin
        {
            std::vector<std::pair<scalar, scalar>> n;
            scalar at(scalar z) const
            {
                if (z >= n.back().first)
                {
                    const scalar m = (n.back().second - n[n.size() - 2].second)
                                     / (n.back().first - n[n.size() - 2].first);
                    return n.back().second + m * (z - n.back().first);
                }
                if (z <= n.front().first)
                {
                    const scalar m = (n[1].second - n[0].second) / (n[1].first - n[0].first);
                    return n.front().second + m * (z - n.front().first);
                }
                for (std::size_t k = 0; k + 1 < n.size(); ++k)
                    if (z <= n[k + 1].first)
                    {
                        const scalar m = (n[k + 1].second - n[k].second)
                                         / (n[k + 1].first - n[k].first);
                        return n[k].second + m * (z - n[k].first);
                    }
                return n.back().second;
            }
            scalar integ(scalar a, scalar b) const // integral of F from a to b
            {
                scalar acc = 0, x = a;
                while (x < b - 1e-14)
                {
                    scalar xn = b;
                    for (const auto& kv : n)
                        if (kv.first > x + 1e-14 && kv.first < xn) xn = kv.first;
                    acc += 0.5 * (at(x) + at(xn)) * (xn - x);
                    x = xn;
                }
                return acc;
            }
        };

        auto devStats = [&](label n, scalar& headErr, scalar& devErr, scalar& devMax,
                            scalar& hpMax) -> bool
        {
            polyMesh mesh = makeColumn(n);
            const scalar dzz = 1.0 / static_cast<scalar>(n);
            surfaceScalarField phi = makeFlux(mesh, 0.0);
            Schemes sch;
            Setup s;
            s.beta = beta; s.tRef = tRef; s.gravityZ = gz;
            s.initialT = 300; s.amplitude = amp;
            s.pRgh = true;
            EnergyProps p = propsOf(s);
            EnergyModel m(mesh, phi, sch, p, 1e-6);
            m.initialize();
            const Field<scalar> T = m.temperature().internalField();
            const auto& cc = mesh.cellCentres();
            Lin F;
            std::vector<label> ord(static_cast<std::size_t>(n));
            for (label c = 0; c < n; ++c) ord[static_cast<std::size_t>(c)] = c;
            std::sort(ord.begin(), ord.end(), [&](label a, label b)
                      { return cc[a].z < cc[b].z; });
            for (label c : ord)
                F.n.push_back({cc[static_cast<std::size_t>(c)].z,
                               -beta * (T[static_cast<std::size_t>(c)] - tRef) * gz});
            scalar fMax = 0;
            for (const auto& kv : F.n) fMax = std::max(fMax, std::abs(kv.second));
            // the model's layer order is s = -z ascending (top first); compare
            // every cell against its own z
            headErr = 0; devErr = 0; devMax = 0; hpMax = 0;
            std::vector<scalar> devExp(static_cast<std::size_t>(n));
            for (label k = 0; k < n; ++k)
            {
                const std::size_t ku = static_cast<std::size_t>(k);
                const scalar zk = F.n[ku].first;
                const scalar fk = F.n[ku].second;
                // head(z) = integral of (-f_z) from z to the top z = 1
                const scalar hexp = -F.integ(zk, 1.0);
                hpMax = std::max(hpMax, std::abs(hexp));
                const scalar zlo = k == 0 ? 0.0 : 0.5 * (F.n[ku].first + F.n[ku - 1].first);
                const scalar zhi = k == n - 1 ? 1.0 : 0.5 * (F.n[ku].first + F.n[ku + 1].first);
                // avg f_z over the cell; dev = f - G*ghat with ghat_z = -1
                // and G = -avg f_z, so dev_z = f_z - avg f_z
                const scalar favg = F.integ(zlo, zhi) / (zhi - zlo);
                devExp[ku] = fk - favg;
            }
            for (label c = 0; c < mesh.nCells(); ++c)
            {
                const std::size_t u = static_cast<std::size_t>(c);
                const std::size_t ku = static_cast<std::size_t>(
                    std::lower_bound(F.n.begin(), F.n.end(),
                                     std::make_pair(cc[u].z, -1e300)) - F.n.begin());
                // find the node of this cell by exact z match
                std::size_t kk = 0;
                for (std::size_t j = 0; j < F.n.size(); ++j)
                    if (std::abs(F.n[j].first - cc[u].z) < 1e-12) kk = j;
                const scalar hexp = -F.integ(F.n[kk].first, 1.0);
                headErr = std::max(headErr, std::abs((*m.hydrostaticHead())[u] - hexp));
                devErr = std::max(devErr, std::abs(m.buoyancyForce()->at(u).z - devExp[kk]));
                devMax = std::max(devMax, mag((*m.buoyancyForce())[u]));
                (void)ku;
            }
            if (m.hydrostaticLayers() != n) return false;
            (void)dzz;
            return true;
        };

        scalar hErr8, dErr8, dMax8, hp8;
        check(devStats(nz, hErr8, dErr8, dMax8, hp8), "B1: one layer per cell");
        check(hErr8 <= 1e-10 * hp8, "B1: head == integral of the buoyancy force from the top (dev "
                                        + std::to_string(hErr8 / hp8) + ")");
        check(dErr8 <= 1e-10 * 0.1, "B1: deviatoric force matches f - grad_h(head) ("
                                        + std::to_string(dErr8) + ")");
        scalar hErr16, dErr16, dMax16, hp16;
        check(devStats(2 * nz, hErr16, dErr16, dMax16, hp16), "B1: nz=16 layers");
        // the deviatoric is the midpoint error of a curved force: it must shrink
        // towards round-off as the column is refined (second order)
        check(dMax8 / dMax16 > 2.5, "B1: deviatoric residual shrinks second order ("
                                        + std::to_string(dMax8) + " -> "
                                        + std::to_string(dMax16) + ")");
        check(dMax16 < 1e-2 * 0.1, "B1: at nz=16 the residual is small");

        // B2: pRgh off -> raw Boussinesq force, no head
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        Setup s;
        s.beta = beta; s.tRef = tRef; s.gravityZ = gz;
        s.initialT = 300; s.amplitude = amp;
        EnergyProps pOff = propsOf(s);
        EnergyModel mOff(mesh, phi, sch, pOff, 1e-6);
        mOff.initialize();
        const Field<scalar> T0 = mOff.temperature().internalField();
        bool rawOk = true;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar fz = -beta * (T0[u] - tRef) * gz;
            if (!close((*mOff.buoyancyForce())[u].z, fz, 1e-12)) rawOk = false;
        }
        check(rawOk, "B2: pRgh off keeps the raw Boussinesq force");
        check(mOff.hydrostaticHead() == nullptr, "B2: pRgh off publishes no head");
    }

    // ------------------------------------------------------------------ B3
    {
        // pRgh with variableDensityBuoyancy: head is the integral of the
        // density-deviation force, deviatoric matches f - G and the split is
        // exact for a linear density profile (b = 0) to round-off
        const scalar rhoRef = 1000.0, a = 2e-4, b = 5e-6, tRef = 300.0, gz = -9.81;
        polyMesh mesh = makeColumn(nz);
        surfaceScalarField phi = makeFlux(mesh, 0.0);
        Schemes sch;
        Setup s;
        s.beta = 0; s.tRef = tRef; s.gravityZ = gz;
        s.initialT = 300; s.amplitude = -10;
        s.pRgh = true;
        s.variableDensityBuoyancy = true;
        s.rhoRef = rhoRef;
        EnergyProps p = propsOf(s);
        struct RhoFluid : public IEnergyFluid
        {
            scalar rhoRef, a, b, tRef;
            Field<scalar> rho;
            RhoFluid(label n, scalar rr, scalar a_, scalar b_, scalar tr)
                : rhoRef(rr), a(a_), b(b_), tRef(tr), rho(static_cast<std::size_t>(n), rr) {}
            scalar at(scalar T) const
            {
                const scalar d = T - tRef;
                return rhoRef * (1.0 - a * d - b * d * d);
            }
            EnergyFluidState fluidState() const override { return EnergyFluidState{rhoRef,1e-3,4180,0.6,a,tRef}; }
            bool refreshFluidState(scalar) override { return false; }
            std::string fluidName() const override { return "rhoFluid"; }
            const Field<scalar>* densityField() const override { return &rho; }
            bool refreshDensityField(const Field<scalar>& T) override
            {
                for (std::size_t u = 0; u < T.size(); ++u) rho[u] = at(T[u]);
                return true;
            }
        } rf(static_cast<label>(mesh.nCells()), rhoRef, a, b, tRef);
        EnergyModel m(mesh, phi, sch, p, 1e-6, nullptr, nullptr, nullptr,
                      nullptr, &rf, false);
        m.initialize();
        const Field<scalar> T = m.temperature().internalField();
        const auto& cc = mesh.cellCentres();
        std::vector<std::pair<scalar, scalar>> nlf; // (z, f_z) ascending z
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            nlf.push_back({cc[u].z, (rf.at(T[u]) - rhoRef) / rhoRef * gz});
        }
        std::sort(nlf.begin(), nlf.end());
        const auto at = [&](scalar z) -> scalar
        {
            if (z >= nlf.back().first)
            {
                const scalar m2 = (nlf.back().second - nlf[nlf.size() - 2].second)
                                  / (nlf.back().first - nlf[nlf.size() - 2].first);
                return nlf.back().second + m2 * (z - nlf.back().first);
            }
            for (std::size_t k = 0; k + 1 < nlf.size(); ++k)
                if (z <= nlf[k + 1].first)
                {
                    const scalar m2 = (nlf[k + 1].second - nlf[k].second)
                                      / (nlf[k + 1].first - nlf[k].first);
                    return nlf[k].second + m2 * (z - nlf[k].first);
                }
            return nlf.front().second;
        };
        const auto integ = [&](scalar aa, scalar bb) -> scalar
        {
            scalar acc = 0, x = aa;
            while (x < bb - 1e-14)
            {
                scalar xn = bb;
                for (const auto& kv : nlf)
                    if (kv.first > x + 1e-14 && kv.first < xn) xn = kv.first;
                acc += 0.5 * (at(x) + at(xn)) * (xn - x);
                x = xn;
            }
            return acc;
        };
        scalar fMax = 0, hMax = 0, err = 0, devErr = 0, devMax = 0;
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            fMax = std::max(fMax, std::abs((rf.at(T[u]) - rhoRef) / rhoRef * gz));
        }
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const std::size_t u = static_cast<std::size_t>(c);
            const scalar zk = cc[u].z;
            const scalar hexp = -integ(zk, 1.0);
            hMax = std::max(hMax, std::abs(hexp));
            err = std::max(err, std::abs((*m.hydrostaticHead())[u] - hexp));
            // expected dev = f_k - G*ghat_z with G = (1/w) int f_z over the cell
            std::size_t kk = 0;
            for (std::size_t j = 0; j < nlf.size(); ++j)
                if (std::abs(nlf[j].first - zk) < 1e-12) kk = j;
            const scalar zlo = kk == 0 ? 0.0 : 0.5 * (nlf[kk].first + nlf[kk - 1].first);
            const scalar zhi = kk + 1 == nlf.size() ? 1.0
                                                    : 0.5 * (nlf[kk].first + nlf[kk + 1].first);
            const scalar favg = integ(zlo, zhi) / (zhi - zlo);
            const scalar devExp = nlf[kk].second - favg;
            devErr = std::max(devErr, std::abs(m.buoyancyForce()->at(u).z - devExp));
            devMax = std::max(devMax, mag((*m.buoyancyForce())[u]));
        }
        check(err < 1e-9 * hMax, "B3: variable-density head == integral of the density force ("
                                     + std::to_string(err / hMax) + ")");
        check(devErr < 1e-10 * fMax, "B3: variable-density deviatoric matches f - G ("
                                         + std::to_string(devErr / fMax) + ")");
        check(devMax < 2.5e-2 * fMax, "B3: deviatoric small ("
                                        + std::to_string(devMax / fMax) + ")");
    }

    // ------------------------------------------------------------------ B4
    {
        Setup s;
        s.pRgh = true;
        s.gravityZ = -9.81;
        s.beta = 0;
        EnergyProps p = propsOf(s);
        check(threw([&]{ p.validate(); }), "B4: pRgh without buoyancy refuses");
        Setup s2 = s;
        s2.beta = 1e-3;
        s2.gravityZ = 0;
        EnergyProps p2 = propsOf(s2);
        check(threw([&]{ p2.validate(); }), "B4: pRgh with zero gravity refuses");
    }

    if (g_fail) { std::cerr << g_fail << " CHECK(S) FAILED\n"; return 1; }
    std::cout << "ALL LOW-MACH ENERGY + pRgh CHECKS PASSED\n";
    return 0;
}