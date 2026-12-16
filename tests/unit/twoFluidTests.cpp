// 5.433 (T35 increment A): self-check of the fully-implicit main
// pressure-velocity(-holdup-mass) assembly. The analytic block-tridiagonal
// Jacobian of assembleImplicitPV is re-derived by central differences of the
// residual (frozen coefficient state Xc, perturbed unknown state X), and the
// degenerate single-phase cells are shown to carry nonsingular replacement
// rows the block-Thomas solver can pivot.
#include <cmath>
#include <iostream>
#include <vector>

#include "cf/1d/TwoFluid.h"
#include "cf/common/BlockTridiagonal.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"

using namespace cf;

static int failures = 0;

#define CHECK(cond, msg)                                                     \
    do {                                                                     \
        if (!(cond)) { ++failures; std::cout << "FAIL: " << (msg) << "\n"; }\
        else         { std::cout << "ok:   " << (msg) << "\n"; }             \
    } while (0)

namespace
{

// analytic entry A[row][colblock](r,c) of the block-tridiagonal
double jEntry(const BlockTridiagonal& J, int row, int col, int r, int c)
{
    if (col == row) return J.D(row, r, c);
    if (col == row - 1) return J.L(row, r, c);
    if (col == row + 1) return J.U(row, r, c);
    return 0.0;
}

// 5.485 (LIVECL): central-difference anchor of the live-closure assembly on
// the frozen-coefficient problem G(X) = R(X; Xold, Xc). The exact derivative
// is J + dvR dvX^T with the wall-friction and drag resultants (and their
// columns) priced at X. Returns the worst error ratio (must stay < 1 for the
// mixed tolerance used by the other anchors).
double liveJacobianWorst(const TwoFluidPipe& sim, double dt,
                         const std::vector<double>& X,
                         const std::vector<double>& Xold, bool saddle,
                         double mScale, double& wFd, double& wAn, int& wRow,
                         int& wCol, int& wR, int& wK)
{
    const int n = static_cast<int>(X.size() / 4);
    std::vector<double> R, dvR, dvX;
    BlockTridiagonal J;
    sim.assembleImplicitPV(dt, X, Xold, X, R, J, dvR, dvX, saddle, true);
    const std::vector<double> dvRb = dvR, dvXb = dvX;
    double worst = 0.0;
    wRow = wCol = wR = wK = -1;
    wFd = wAn = 0.0;
    std::vector<double> rowScale(4 * n, 0.0);
    for (int row = 0; row < n; ++row)
        for (int col = std::max(0, row - 1);
             col <= std::min(n - 1, row + 1); ++col)
            for (int r = 0; r < 4; ++r)
                for (int k = 0; k < 4; ++k)
                    rowScale[4 * row + r] = std::max(
                        rowScale[4 * row + r],
                        std::abs(jEntry(J, row, col, r, k))
                        + std::abs(dvRb[4 * row + r])
                        * std::abs(dvXb[4 * col + k]));
    for (int col = 0; col < n; ++col)
        for (int k = 0; k < 4; ++k)
        {
            const double base = X[4 * col + k];
            const double s = k == 0 || k == 1
                                 ? std::max(1.0, std::abs(base))
                             : k == 2 ? 1.0 : mScale;
            const double h = 1e-6 * s;
            std::vector<double> Xp = X, Xm = X;
            Xp[4 * col + k] += h;
            Xm[4 * col + k] -= h;
            std::vector<double> Rp, Rm;
            BlockTridiagonal Jt;
            sim.assembleImplicitPV(dt, Xp, Xold, X, Rp, Jt, dvR, dvX,
                                   saddle, true);
            sim.assembleImplicitPV(dt, Xm, Xold, X, Rm, Jt, dvR, dvX,
                                   saddle, true);
            for (int row = std::max(0, col - 1);
                 row <= std::min(n - 1, col + 1); ++row)
                for (int r = 0; r < 4; ++r)
                {
                    const double fd
                        = (Rp[4 * row + r] - Rm[4 * row + r]) / (2 * h);
                    const double an = jEntry(J, row, col, r, k)
                                    + dvRb[4 * row + r] * dvXb[4 * col + k];
                    const double tol = 1e-6 * std::max(std::abs(fd),
                                                       std::abs(an))
                                     + 1e-9 * rowScale[4 * row + r]
                                     + 1e-12 * std::abs(R[4 * row + r]) / h;
                    const double err = std::abs(fd - an) / tol;
                    if (err > worst)
                    {
                        worst = err;
                        wRow = row; wCol = col; wR = r; wK = k;
                        wFd = fd; wAn = an;
                    }
                }
        }
    return worst;
}

} // namespace

int main()
{
    const Dictionary caseDict = Dictionary::parseFile(
        CF_CASE_DIR "/twoFluidSixEquation/case.dict");
    const TwoFluidCase c = loadTwoFluidCase(caseDict);
    const int n = static_cast<int>(c.pipes.front().sections);
    const double dt = 0.01;

    TwoFluidPipe sim(c);
    // the old-time-level state, then advance a few explicit steps so the
    // assembly is checked on a developing (non-uniform) field
    std::vector<double> Xold;
    {
        const auto a = sim.cellAlpha();
        const auto m = sim.cellGasMass();
        const auto ug = sim.cellGasVelocity();
        const auto ul = sim.cellLiquidVelocity();
        Xold.resize(4 * n);
        for (int i = 0; i < n; ++i)
        {
            Xold[4 * i + 0] = ug[i];
            Xold[4 * i + 1] = ul[i];
            Xold[4 * i + 2] = a[i];
            Xold[4 * i + 3] = m[i];
        }
    }
    for (int k = 0; k < 5; ++k) sim.step(dt);
    std::vector<double> X(4 * n);
    {
        const auto a = sim.cellAlpha();
        const auto m = sim.cellGasMass();
        const auto ug = sim.cellGasVelocity();
        const auto ul = sim.cellLiquidVelocity();
        for (int i = 0; i < n; ++i)
        {
            X[4 * i + 0] = ug[i];
            X[4 * i + 1] = ul[i];
            X[4 * i + 2] = a[i];
            X[4 * i + 3] = m[i];
        }
    }

    // ---- anchor 1: analytic J + rank-one vM == central FD of R ----------
    // (the residual carries the live chain-average mixture velocity, so its
    // exact derivative is the frozen-coefficient core J plus the rank-one
    // carrier dvR * dvX^T)
    {
        std::vector<double> R, dvR, dvX;
        BlockTridiagonal J;
        sim.assembleImplicitPV(dt, X, Xold, X, R, J, dvR, dvX);
        const double dx = c.pipes.front().length / n;
        const double mScale = std::max(1e-6, c.fluid.rhoG * dx);
        double worst = 0.0;
        int wRow = -1, wCol = -1, wR = -1, wK = -1;
        double wFd = 0.0, wAn = 0.0;
        // per-row entry scale: FD cannot resolve analytic entries far
        // below 1e-9 of the largest entry in the same row (truncation of
        // the central difference on the row's own curvature)
        std::vector<double> rowScale(4 * n, 0.0);
        for (int row = 0; row < n; ++row)
            for (int col = std::max(0, row - 1);
                 col <= std::min(n - 1, row + 1); ++col)
                for (int r = 0; r < 4; ++r)
                    for (int k = 0; k < 4; ++k)
                    {
                        const double e = std::abs(jEntry(J, row, col, r, k))
                                       + std::abs(dvR[4 * row + r])
                                       * std::abs(dvX[4 * col + k]);
                        rowScale[4 * row + r]
                            = std::max(rowScale[4 * row + r], e);
                    }
        for (int col = 0; col < n; ++col)
        {
            for (int k = 0; k < 4; ++k)
            {
                const double base = X[4 * col + k];
                const double s = k == 0 || k == 1
                                     ? std::max(1.0, std::abs(base))
                                 : k == 2 ? 1.0 : mScale;
                const double h = 1e-6 * s;
                std::vector<double> Xp = X, Xm = X;
                Xp[4 * col + k] += h;
                Xm[4 * col + k] -= h;
                std::vector<double> Rp, Rm;
                BlockTridiagonal Jt;
                sim.assembleImplicitPV(dt, Xp, Xold, X, Rp, Jt, dvR, dvX);
                sim.assembleImplicitPV(dt, Xm, Xold, X, Rm, Jt, dvR, dvX);
                for (int row = std::max(0, col - 1);
                     row <= std::min(n - 1, col + 1); ++row)
                {
                    for (int r = 0; r < 4; ++r)
                    {
                        const double fd
                            = (Rp[4 * row + r] - Rm[4 * row + r]) / (2 * h);
                        const double an = jEntry(J, row, col, r, k)
                                        + dvR[4 * row + r] * dvX[4 * col + k];
                        // mixed tolerance: relative on real entries, plus an
                        // FD round-off floor eps*|R|/h (structurally zero
                        // entries only ever see that floor)
                        const double tol = 1e-6 * std::max(std::abs(fd),
                                                           std::abs(an))
                                         + 1e-9 * rowScale[4 * row + r]
                                         + 1e-12 * std::abs(R[4 * row + r]) / h;
                        const double err = std::abs(fd - an) / tol;
                        if (err > worst)
                        {
                            worst = err;
                            wRow = row; wCol = col; wR = r; wK = k;
                            wFd = fd; wAn = an;
                        }
                    }
                }
            }
        }
        CHECK(worst < 1.0, "implicitPV analytic Jacobian matches FD");
        std::cout << "  worst FD ratio (tol=1): " << worst
                  << " at row " << wRow << " col " << wCol
                  << " r " << wR << " k " << wK
                  << " fd " << wFd << " an " << wAn << "\n";
    }

    // ---- anchor 2: structural zeros (continuity rows carry no u column) ----
    {
        std::vector<double> R, dvR, dvX;
        BlockTridiagonal J;
        sim.assembleImplicitPV(dt, X, Xold, X, R, J, dvR, dvX);
        bool clean = true;
        for (int i = 0; i < n; ++i)
            for (int r = 2; r < 4; ++r)
                for (int k = 0; k < 2; ++k)
                {
                    if (J.D(i, r, k) != 0.0) clean = false;
                    if (i > 0 && J.L(i, r, k) != 0.0) clean = false;
                    if (i + 1 < n && J.U(i, r, k) != 0.0) clean = false;
                }
        CHECK(clean, "holdup/gas-mass rows carry no velocity columns");
    }

    // ---- anchor 3: degenerate single-phase cells pivot and solve ----
    {
        std::vector<double> Xd = X, Xcd = X;
        // cell 0 fully liquid (no gas), cell 1 fully gas (no liquid)
        Xd[4 * 0 + 2] = 1.0; Xd[4 * 0 + 3] = 0.0;
        Xd[4 * 1 + 2] = 1e-13;
        Xcd[4 * 0 + 2] = 1.0; Xcd[4 * 0 + 3] = 0.0;
        Xcd[4 * 1 + 2] = 1e-13;
        std::vector<double> R, dvR, dvX;
        BlockTridiagonal J;
        sim.assembleImplicitPV(dt, Xd, Xold, Xcd, R, J, dvR, dvX);
        CHECK(J.D(0, 0, 0) == 1.0 && J.D(0, 0, 1) == -1.0
                  && J.D(0, 3, 3) == 1.0,
              "no-gas cell carries the uG-uL=0 and mG=0 replacement rows");
        CHECK(J.D(1, 1, 0) == -1.0 && J.D(1, 1, 1) == 1.0,
              "no-liquid cell carries the uL-uG=0 replacement row");
        std::vector<double> b = R, x;
        const SolverReport rep = solveBlockTridiagonal(J, b, x);
        CHECK(rep.converged, "degenerate block system solves");
        if (rep.converged)
        {
            // the replacement rows are satisfied exactly by the solve
            CHECK(std::abs((x[0] - x[1]) - R[0])
                      <= 1e-9 * (1.0 + std::abs(R[0])),
                  "solved update respects the uG-uL replacement row");
            CHECK(std::abs(x[3] - R[3]) <= 1e-9 * (1.0 + std::abs(R[3])),
                  "solved update respects the mG=0 replacement row");
        }
    }

    // ---- anchor 1b: the frozen-problem Jacobian on the cold uniform state
    // at coarse dt (the Newton driver differentiates G(X) = R(X; Xc) with Xc
    // held fixed, so the FD must freeze the coefficients too) ----
    {
        TwoFluidPipe sim2(c);
        std::vector<double> Xi = Xold;
        std::vector<double> R, dvR, dvX;
        BlockTridiagonal J;
        const double dtCoarse = 0.5;
        sim2.assembleImplicitPV(dtCoarse, Xi, Xold, Xi, R, J, dvR, dvX);
        const std::vector<double> dvRc = dvR, dvXc = dvX;
        double worst = 0.0;
        int wRow = -1, wCol = -1, wR = -1, wK = -1;
        double wFd = 0.0, wAn = 0.0;
        std::vector<double> rowScale(4 * n, 0.0);
        for (int row = 0; row < n; ++row)
            for (int col = std::max(0, row - 1);
                 col <= std::min(n - 1, row + 1); ++col)
                for (int r = 0; r < 4; ++r)
                    for (int k = 0; k < 4; ++k)
                        rowScale[4 * row + r] = std::max(
                            rowScale[4 * row + r],
                            std::abs(jEntry(J, row, col, r, k))
                            + std::abs(dvRc[4 * row + r])
                            * std::abs(dvXc[4 * col + k]));
        const double dx = c.pipes.front().length / n;
        const double mScale = std::max(1e-6, c.fluid.rhoG * dx);
        for (int col = 0; col < n; ++col)
            for (int k = 0; k < 4; ++k)
            {
                const double s = k == 0 || k == 1
                                     ? std::max(1.0, std::abs(Xi[4 * col + k]))
                                 : k == 2 ? 1.0 : mScale;
                const double h = 1e-6 * s;
                std::vector<double> Xp = Xi, Xm = Xi;
                Xp[4 * col + k] += h;
                Xm[4 * col + k] -= h;
                std::vector<double> Rp, Rm;
                BlockTridiagonal Jt;
                sim2.assembleImplicitPV(dtCoarse, Xp, Xold, Xi, Rp, Jt,
                                        dvR, dvX);
                sim2.assembleImplicitPV(dtCoarse, Xm, Xold, Xi, Rm, Jt,
                                        dvR, dvX);
                for (int row = std::max(0, col - 1);
                     row <= std::min(n - 1, col + 1); ++row)
                    for (int r = 0; r < 4; ++r)
                    {
                        const double fd
                            = (Rp[4 * row + r] - Rm[4 * row + r]) / (2 * h);
                        const double an = jEntry(J, row, col, r, k)
                                        + dvRc[4 * row + r] * dvXc[4 * col + k];
                        const double tol = 1e-6 * std::max(std::abs(fd),
                                                           std::abs(an))
                                         + 1e-9 * rowScale[4 * row + r]
                                         + 1e-12 * std::abs(R[4 * row + r]) / h;
                        const double err = std::abs(fd - an) / tol;
                        if (err > worst)
                        {
                            worst = err;
                            wRow = row; wCol = col; wR = r; wK = k;
                            wFd = fd; wAn = an;
                        }
                    }
            }
        CHECK(worst < 1.0, "cold coarse-dt Jacobian matches FD");
        std::cout << "  worst cold FD ratio: " << worst
                  << " at row " << wRow << " col " << wCol
                  << " r " << wR << " k " << wK
                  << " fd " << wFd << " an " << wAn << "\n";
    }

    // ---- anchor 3b (J1 / 5.449): the saddle-point assembly ----
    // (i) the live-pressure columns are structurally present on the interior
    // cells (the lagged mode leaves them exactly zero);
    // (ii) the saddle Jacobian is re-derived by central differences of the
    // saddle residual - the exact derivative of the frozen-coefficient
    // problem G(X) = R(X; Xold, Xc) with the pressure priced at the LIVE
    // iterate.
    {
        std::vector<double> Rl, Rs, dvR, dvX;
        BlockTridiagonal Jl, Js;
        sim.assembleImplicitPV(dt, X, Xold, X, Rl, Jl, dvR, dvX, false);
        sim.assembleImplicitPV(dt, X, Xold, X, Rs, Js, dvR, dvX, true);
        bool cols = false;
        bool laggedZero = true;
        for (int i = 1; i + 1 < n; ++i)
        {
            if (Js.L(i, 0, 3) != 0.0 && Js.L(i, 1, 3) != 0.0) cols = true;
            if (Jl.L(i, 0, 3) != 0.0 || Jl.L(i, 1, 3) != 0.0
                || Jl.L(i, 0, 2) != 0.0 || Jl.L(i, 1, 2) != 0.0)
                laggedZero = false;
        }
        CHECK(cols, "saddle momentum rows carry the neighbour pressure "
                    "columns into alpha and mG");
        CHECK(laggedZero, "lagged momentum rows carry no pressure columns");
        const double dx = c.pipes.front().length / n;
        const double mScale = std::max(1e-6, c.fluid.rhoG * dx);
        // the rank-one vM carrier rides the LIVE iterate too in the saddle
        // mode: snapshot it at the base state X (the FD assembles overwrite
        // dvR/dvX), the exact derivative is Js + dvRb dvXb^T
        const std::vector<double> dvRb = dvR, dvXb = dvX;
        double worst = 0.0;
        int wRow = -1, wCol = -1, wR = -1, wK = -1;
        double wFd = 0.0, wAn = 0.0;
        std::vector<double> rowScale(4 * n, 0.0);
        for (int row = 0; row < n; ++row)
            for (int col = std::max(0, row - 1);
                 col <= std::min(n - 1, row + 1); ++col)
                for (int r = 0; r < 4; ++r)
                    for (int k = 0; k < 4; ++k)
                        rowScale[4 * row + r] = std::max(
                            rowScale[4 * row + r],
                            std::abs(jEntry(Js, row, col, r, k))
                            + std::abs(dvRb[4 * row + r])
                            * std::abs(dvXb[4 * col + k]));
        for (int col = 0; col < n; ++col)
            for (int k = 0; k < 4; ++k)
            {
                const double base = X[4 * col + k];
                const double s = k == 0 || k == 1
                                     ? std::max(1.0, std::abs(base))
                                 : k == 2 ? 1.0 : mScale;
                const double h = 1e-6 * s;
                std::vector<double> Xp = X, Xm = X;
                Xp[4 * col + k] += h;
                Xm[4 * col + k] -= h;
                std::vector<double> Rp, Rm;
                BlockTridiagonal Jt;
                sim.assembleImplicitPV(dt, Xp, Xold, X, Rp, Jt, dvR, dvX,
                                       true);
                sim.assembleImplicitPV(dt, Xm, Xold, X, Rm, Jt, dvR, dvX,
                                       true);
                for (int row = std::max(0, col - 1);
                     row <= std::min(n - 1, col + 1); ++row)
                    for (int r = 0; r < 4; ++r)
                    {
                        const double fd
                            = (Rp[4 * row + r] - Rm[4 * row + r]) / (2 * h);
                        const double an = jEntry(Js, row, col, r, k)
                                        + dvRb[4 * row + r]
                                        * dvXb[4 * col + k];
                        const double tol = 1e-6 * std::max(std::abs(fd),
                                                           std::abs(an))
                                         + 1e-9 * rowScale[4 * row + r]
                                         + 1e-12 * std::abs(Rs[4 * row + r]) / h;
                        const double err = std::abs(fd - an) / tol;
                        if (err > worst)
                        {
                            worst = err;
                            wRow = row; wCol = col; wR = r; wK = k;
                            wFd = fd; wAn = an;
                        }
                    }
            }
        CHECK(worst < 1.0, "saddle Jacobian (pressure columns included) "
                           "matches FD");
        std::cout << "  worst saddle FD ratio (tol=1): " << worst
                  << " at row " << wRow << " col " << wCol
                  << " r " << wR << " k " << wK
                  << " fd " << wFd << " an " << wAn << "\n";
    }

    // ---- anchor 3c (5.485 / LIVECL): the live wall-friction and drag
    // assembly. Both phases' Churchill wall friction and the interfacial drag
    // are priced at the iterate X (the gas density is the live inventory
    // density mG/(ag dx)); the analytic columns d/duG, d/duL, d/dalpha and
    // d/dmG are re-derived by central differences of the residual. ----
    {
        const double dx = c.pipes.front().length / n;
        const double mScale = std::max(1e-6, c.fluid.rhoG * dx);
        for (int variant = 0; variant < 2; ++variant)
        {
            const bool saddle = variant == 1;
            double fd = 0.0, an = 0.0;
            int wr = -1, wc = -1, rr = -1, kk = -1;
            const double worst = liveJacobianWorst(sim, dt, X, Xold, saddle,
                                                   mScale, fd, an, wr, wc,
                                                   rr, kk);
            CHECK(worst < 1.0, saddle
                      ? "live+saddle Jacobian matches FD"
                      : "live Jacobian matches FD");
            std::cout << "  worst live FD ratio: " << worst
                      << " at row " << wr << " col " << wc
                      << " r " << rr << " k " << kk
                      << " fd " << fd << " an " << an << "\n";
        }
        // Schiller-Naumann liquid-disperse drag with the continuous-phase
        // density taken live from the gas inventory (rhoC = rhoGas, muC = muG,
        // droplet d_b = 2e-4 so the slip Re sits inside the 24/Re(1+0.15 Re^
        // 0.687) branch and the slip/alpha/rho slopes are all nonzero).
        TwoFluidCase cSN = c;
        cSN.closure.dragLawModel = 1;
        cSN.closure.dropletDiameter = 2e-4;
        cSN.closure.dragDispersePhase = 1;
        cSN.closure.dragRefDensity = 0.0;
        cSN.closure.dragRefViscosity = 0.0;
        TwoFluidPipe simSN(cSN);
        std::vector<double> XsnOld(4 * n), Xsn(4 * n);
        auto snap = [&](const TwoFluidPipe& s, std::vector<double>& out)
        {
            const auto a = s.cellAlpha();
            const auto m = s.cellGasMass();
            const auto ug = s.cellGasVelocity();
            const auto ul = s.cellLiquidVelocity();
            for (int i = 0; i < n; ++i)
            {
                out[4 * i + 0] = ug[i];
                out[4 * i + 1] = ul[i];
                out[4 * i + 2] = a[i];
                out[4 * i + 3] = m[i];
            }
        };
        snap(simSN, XsnOld);
        for (int k = 0; k < 5; ++k) simSN.step(dt);
        snap(simSN, Xsn);
        for (int variant = 0; variant < 2; ++variant)
        {
            const bool saddle = variant == 1;
            double fd = 0.0, an = 0.0;
            int wr = -1, wc = -1, rr = -1, kk = -1;
            const double worst = liveJacobianWorst(simSN, dt, Xsn, XsnOld,
                                                   saddle, mScale, fd, an,
                                                   wr, wc, rr, kk);
            CHECK(worst < 1.0, saddle
                      ? "live SN drag + saddle Jacobian matches FD"
                      : "live SN drag Jacobian matches FD");
            std::cout << "  worst live SN FD ratio: " << worst
                      << " at row " << wr << " col " << wc
                      << " r " << rr << " k " << kk
                      << " fd " << fd << " an " << an << "\n";
        }
    }

    // ---- anchor 4 (increment C): the implicit content riders on the coarse
    // CFL-violating arm stay bounded and their transported budgets close ----
    {
        const Dictionary rd = Dictionary::parseFile(
            CF_CASE_DIR "/twoFluidImplicitPV/caseRiders.dict");
        const TwoFluidCase rc = loadTwoFluidCase(rd);
        TwoFluidPipe simR(rc);
        const int nr = static_cast<int>(rc.pipes.front().sections);
        const double dxr = rc.pipes.front().length / nr;
        const double dtr = 0.5;
        const double wIn = rc.inlet.waterFraction;
        const double sIn = rc.inlet.sandFraction;
        bool bounded = true;
        double worstW = 0.0, worstS = 0.0;
        // the liquid-rider content flux the implicit transport solved:
        // upwind at the NEW time level, the inlet composition on inflow,
        // the interior fraction on outflow and on inlet backflow
        auto lflux = [&](const std::vector<double>& F,
                         const std::vector<double>& c, double cIn, int j)
        {
            if (j == 0) return F[0] >= 0 ? F[0] * cIn : F[0] * c[0];
            if (j == nr) return F[nr] * c[nr - 1];
            return F[j] >= 0 ? F[j] * c[j - 1] : F[j] * c[j];
        };
        for (int k = 0; k < 10; ++k)
        {
            const auto a0 = simR.cellAlpha();
            const auto w0 = simR.cellWater();
            const auto s0 = simR.cellSand();
            const auto b0 = simR.cellBed();
            simR.step(dtr);
            const auto a = simR.cellAlpha();
            const auto w = simR.cellWater();
            const auto s = simR.cellSand();
            const auto e = simR.cellEntrained();
            const auto b = simR.cellBed();
            const auto F = simR.faceLiquidFlux();
            for (int i = 0; i < nr; ++i)
            {
                if (!(a[i] >= 0.0 && a[i] <= 1.0)
                    || !(w[i] >= 0.0 && w[i] <= 1.0)
                    || !(s[i] >= 0.0 && s[i] <= 1.0)
                    || !(e[i] >= 0.0 && e[i] <= 1.0))
                    bounded = false;
            }
            double dw = 0.0, ds = 0.0;
            for (int i = 0; i < nr; ++i)
            {
                dw += (a[i] * w[i] - a0[i] * w0[i]) * dxr;
                // the sand budget counts the bed: deposition, erosion and
                // the supersaturation settle move content between them
                ds += (a[i] * s[i] + b[i] - (a0[i] * s0[i] + b0[i])) * dxr;
            }
            dw += dtr * (lflux(F, w, wIn, nr) - lflux(F, w, wIn, 0));
            ds += dtr * (lflux(F, s, sIn, nr) - lflux(F, s, sIn, 0));
            worstW = std::max(worstW, std::abs(dw));
            worstS = std::max(worstS, std::abs(ds));
        }
        CHECK(bounded, "content riders stay in [0, holdup] at coarse dt");
        const double tol = 1e-9 * dtr * 3.0 * dxr;
        std::cout << "  worst water budget: " << worstW
                  << ", sand+bed budget: " << worstS << "\n";
        CHECK(worstW <= tol, "water content budget closes per step");
        CHECK(worstS <= tol, "sand content + bed budget closes per step");
    }

    std::cout << (failures == 0 ? "ALL PASS\n" : "FAILURES\n");
    return failures == 0 ? 0 : 1;
}
