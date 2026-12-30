// 5.712 (K3-2): kernel-level witness for the unified Crank-Nicolson theta
// split in fvMatrix / fvm::ddtScheme. Every scalar and vector transport
// equation (turbulence, VOF alpha, cavitation alpha, SIMPLE momentum) shares
// this one body, so the discrete amplification of a cosine eigenmode on a
// closed cell-centred box is checked here independently of any app.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "cf/common/Error.h"
#include "cf/fvm/BlockMesh.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/SimpleSolver.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                     \
    do {                                                                     \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; } \
        else         { std::cout << "ok:   " << (msg) << "\n"; }             \
    } while (0)

namespace
{

polyMesh closedBox(label n = 40)
{
    BlockSides s;
    s.xmin = {"sx0", "symmetry"};
    s.xmax = {"sx1", "symmetry"};
    s.ymin = {"sy0", "symmetry"};
    s.ymax = {"sy1", "symmetry"};
    s.zmin = {"sz0", "symmetry"};
    s.zmax = {"sz1", "symmetry"};
    return BlockMesh::create(Vector::zero(), Vector{1.0, 0.2, 0.1}, n, 1, 1, s);
}

Schemes cnSchemes(scalar theta)
{
    Schemes s;
    s.ddt = "CrankNicolson";
    s.cnTheta = theta;
    s.div = "upwind";
    s.laplacian = "corrected";
    s.grad = "corrected";
    return s;
}

Field<scalar> cosine(const polyMesh& mesh, label n, scalar amp)
{
    const double pi = 3.14159265358979323846;
    Field<scalar> f(static_cast<std::size_t>(mesh.nCells()), 0.0);
    for (label c = 0; c < mesh.nCells(); ++c)
        f[static_cast<std::size_t>(c)] =
            amp * std::cos(pi * (static_cast<double>(c) + 0.5) / static_cast<double>(n));
    return f;
}

Field<scalar> zeroPhi(const polyMesh& mesh)
{
    return Field<scalar>(static_cast<std::size_t>(mesh.nFaces()), 0.0);
}

/// Step a scalar cosine mode once through fvm::ddtScheme + pure diffusion.
scalar scalarStep(const polyMesh& mesh, const Field<scalar>& phi,
                  const Field<scalar>& gammaFace, const Field<scalar>& old,
                  scalar dt, const Schemes& schemes)
{
    volScalarField T(mesh, "T", 0.0);
    T.internalField() = old;
    fvMatrix eqn(mesh, viewOf(T), "TEqn");
    eqn.schemes() = schemes;
    eqn.schemes().relaxation = 1.0;
    fvm::ddtScheme(eqn, old, dt, schemes, "k", fvm::TimeHistory<scalar>{}, "cnUnit");
    fvm::div(eqn, phi, schemes.div);
    fvm::laplacianFace(eqn, gammaFace, schemes.laplacian, -1);
    eqn.solve(fvMatrix::Controls{1e-14, 2000, 2, "", nullptr});
    return eqn.solution()[0][0];
}

/// One step of the vector (3-component) arm with a distinct amplitude/theta
/// per component; all components share the same discrete eigenvalue.
Field<Vector> vectorStep(const polyMesh& mesh, const Field<scalar>& phi,
                         const Field<scalar>& gammaFace,
                         const Field<Vector>& old, scalar dt,
                         const Schemes& schemes)
{
    volVectorField U(mesh, "U", Vector::zero());
    U.internalField() = old;
    fvMatrix eqn(mesh, viewOf(U), "UEqn");
    eqn.schemes() = schemes;
    eqn.schemes().relaxation = 1.0;
    fvm::ddtScheme(eqn, old, dt, schemes, "U", fvm::TimeHistory<Vector>{}, "cnUnit");
    fvm::div(eqn, phi, schemes.div);
    fvm::laplacianFace(eqn, gammaFace, schemes.laplacian, -1);
    eqn.solve(fvMatrix::Controls{1e-14, 2000, 2, "", nullptr});
    Field<Vector> out(old.size(), Vector::zero());
    for (std::size_t u = 0; u < out.size(); ++u)
        for (int c = 0; c < 3; ++c) out[u][c] = eqn.solution()[static_cast<std::size_t>(c)][u];
    return out;
}

} // namespace

int main()
{
    const label n = 40;
    const polyMesh mesh = closedBox(n);
    const Field<scalar> phi = zeroPhi(mesh);
    const scalar alpha = 0.5;
    const Field<scalar> gammaFace(static_cast<std::size_t>(mesh.nFaces()), alpha);
    const double pi = 3.14159265358979323846;
    const double dx = 1.0 / static_cast<double>(n);
    const double lambdaD = 4.0 * std::sin(pi / (2.0 * n)) * std::sin(pi / (2.0 * n))
                           / (dx * dx);
    const double a = alpha * lambdaD;
    const double peak0 = std::cos(pi / (2.0 * n));
    const double tEnd = 0.2;
    const double semiDiscrete = peak0 * std::exp(-a * tEnd);

    // ---- 1. scalar CN theta=0.5: exact discrete amplification + order 2 ----
    std::cout << "1. scalar CN theta=0.5 amplification (a=" << a << ")\n";
    // Each step advances the entire cosine mode; scaling the mode amplitude
    // from the reported cell-0 peak preserves its exact eigenmode shape.
    auto runLadder = [&](scalar theta, bool euler) -> std::vector<double>
    {
        std::vector<double> out;
        for (double dt : {0.02, 0.01, 0.005, 0.0025})
        {
            const int steps = static_cast<int>(std::round(tEnd / dt));
            Schemes s = cnSchemes(theta);
            if (euler) s.ddt = "Euler";
            const double g = euler ? 1.0 / (1.0 + dt * a)
                                   : (1.0 - (1.0 - theta) * dt * a)
                                     / (1.0 + theta * dt * a);
            double amp = 1.0;
            for (int k = 0; k < steps; ++k)
                amp = scalarStep(mesh, phi, gammaFace, cosine(mesh, n, amp), dt, s)
                      / std::cos(pi / (2.0 * n));
            out.push_back(amp * std::cos(pi / (2.0 * n)));
            CHECK(std::abs(out.back() - peak0 * std::pow(g, steps)) < 1e-10,
                  "dt=" + std::to_string(dt) + " matches analytic theta amplification");
        }
        return out;
    };

    const auto cn = runLadder(0.5, false);
    {
        const double dt = 0.02;
        const int steps = static_cast<int>(std::round(tEnd / dt));
        const double g = (1.0 - 0.5 * dt * a) / (1.0 + 0.5 * dt * a);
        std::cout << "   CN dt=0.02 got=" << cn[0] << " expect=" << peak0 * std::pow(g, steps) << "\n";
        CHECK(std::abs(cn[0] - peak0 * std::pow(g, steps)) < 1e-10,
              "CN dt=0.02 matches (1-(1-theta)dt a)/(1+theta dt a)");
    }
    std::vector<double> eCn;
    for (std::size_t i = 1; i < cn.size(); ++i)
        eCn.push_back(std::abs(cn[i - 1] - cn[i]));
    CHECK(std::log2(eCn[0] / eCn[1]) > 1.9 && std::log2(eCn[1] / eCn[2]) > 1.9,
          "scalar CN successive differences quarter (order ~2)");

    // ---- 2. theta=1 is byte-equivalent to Euler ----
    std::cout << "2. theta=1 vs implicit Euler\n";
    const auto eu = runLadder(1.0, false);
    const auto euReal = runLadder(1.0, true);
    for (std::size_t i = 0; i < eu.size(); ++i)
    {
        CHECK(std::abs(eu[i] - euReal[i]) < 1e-13,
              "theta=1 matches Euler at dt=" + std::to_string(0.02 / std::pow(2.0, i)));
    }

    // ---- 3. vector (3-component) arm ----
    std::cout << "3. vector CN theta=0.5\n";
    {
        const double dt = 0.01;
        const int steps = static_cast<int>(std::round(tEnd / dt));
        const double g = (1.0 - 0.5 * dt * a) / (1.0 + 0.5 * dt * a);
        Field<Vector> v(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
        for (label c = 0; c < mesh.nCells(); ++c)
        {
            const double cv = std::cos(pi * (static_cast<double>(c) + 0.5) / n);
            v[static_cast<std::size_t>(c)] = Vector{cv, 0.5 * cv, -0.25 * cv};
        }
        for (int k = 0; k < steps; ++k)
            v = vectorStep(mesh, phi, gammaFace, v, dt, cnSchemes(0.5));
        for (int comp = 0; comp < 3; ++comp)
        {
            const double amp = comp == 0 ? peak0 : (comp == 1 ? 0.5 * peak0 : -0.25 * peak0);
            const double expect = amp * std::pow(g, steps);
            CHECK(std::abs(v[0][comp] - expect) < 1e-10,
                  "vector comp " + std::to_string(comp) + " CN amplification exact");
        }
    }

    // ---- 4. SIMPLE momentum transient arm shares the same CN body ----
    std::cout << "4. SIMPLE momentum theta=1 vs Euler\n";
    {
        polyMesh sm = closedBox(10);
        Field<Vector> uOld(static_cast<std::size_t>(sm.nCells()), Vector::zero());
        for (label c = 0; c < sm.nCells(); ++c)
            uOld[static_cast<std::size_t>(c)] =
                Vector{0.1 * std::cos(pi * (static_cast<double>(c) + 0.5) / 10.0), 0.0, 0.0};
        auto simpleRun = [&](scalar theta, bool euler) -> Field<Vector>
        {
            Schemes s = cnSchemes(theta);
            if (euler) s.ddt = "Euler";
            volVectorField U(sm, "U", Vector::zero());
            U.internalField() = uOld;
            volScalarField p(sm, "p", 0.0);
            surfaceScalarField phi(sm, "phi", 0.0);
            SimpleControls ctl;
            ctl.dt = 0.01;
            ctl.uTimeOld = &uOld;
            ctl.bodyForce = Vector{1.0, 0.0, 0.0};
            ctl.maxIterations = 4;
            ctl.continuityTol = 1e-10;
            ctl.pcorrTol = 1e-10;
            ctl.momentumTol = 1e-10;
            ctl.linearTol = 1e-10;
            solveIncompressibleSimple(sm, U, p, phi, 0.01, s, ctl);
            return U.internalField();
        };
        const Field<Vector> eu = simpleRun(1.0, true);
        const Field<Vector> cn1 = simpleRun(1.0, false);
        const Field<Vector> cn05 = simpleRun(0.5, false);
        double diff1 = 0.0, diff05 = 0.0;
        for (std::size_t u = 0; u < eu.size(); ++u)
        {
            diff1 = std::max(diff1, mag(cn1[u] - eu[u]));
            diff05 = std::max(diff05, mag(cn05[u] - eu[u]));
        }
        CHECK(diff1 < 1e-12, "SIMPLE momentum cnTheta=1 matches implicit Euler");
        CHECK(diff05 > 1e-6 && std::isfinite(diff05),
              "SIMPLE momentum cnTheta=0.5 takes a distinct finite step");
    }

    // ---- 5. loud refusal on out-of-range cnTheta ----
    std::cout << "4. cnTheta range guard\n";
    for (double bad : {0.4, 1.2})
    {
        bool threw = false;
        try
        {
            volScalarField T(mesh, "T", 0.0);
            fvMatrix eqn(mesh, viewOf(T), "TEqn");
            eqn.beginCnSplit(cosine(mesh, n, 1.0), bad);
        }
        catch (const cf::Error&) { threw = true; }
        CHECK(threw, "cnTheta=" + std::to_string(bad) + " refused with cfFatal");
    }

    (void)semiDiscrete;
    if (failures)
    {
        std::cout << "\n" << failures << " CHECK(S) FAILED\n";
        return 1;
    }
    std::cout << "\nALL UNIFIED CN KERNEL CHECKS PASSED\n";
    return 0;
}
