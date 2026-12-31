#include "cf/fvm/FvMatrix.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>

#include "cf/common/Error.h"
#include "cf/common/SparseDirect.h"
#include "cf/common/Log.h"
#include "cf/fvm/AmgPreconditioner.h"
#include "cf/fvm/GeometricMGPreconditioner.h"
#include "cf/fvm/Reconstruction.h"

namespace cf
{
namespace
{
/// FL2 (W4): the only reason the AMG path times anything is that the 5.418
/// boundary was a WALL-CLOCK claim ("iterations close, speedup does not"), and
/// an external stopwatch cannot say which of the two costs moved. These
/// accumulators are write-only evidence: nothing in the solve reads them, and
/// they are only touched when `linearSolver amg` was declared, so the default
/// and the `diagonal` arm never call the clock.
using Clock = std::chrono::steady_clock;

double secondsSince(const Clock::time_point& t0)
{
    return std::chrono::duration<double>(Clock::now() - t0).count();
}
} // namespace

FieldView viewOf(volScalarField& f)
{
    FieldView v;
    v.nComp = 1;
    volScalarField* p = &f;
    v.cell = [p](label c, int) { return p->internalField()[static_cast<std::size_t>(c)]; };
    v.lin = [p](label face, int, scalar& coeff, scalar& konst) { p->linearise(face, coeff, konst); };
    return v;
}

FieldView viewOf(volVectorField& f)
{
    FieldView v;
    v.nComp = 3;
    volVectorField* p = &f;
    v.cell = [p](label c, int comp) { return p->internalField()[static_cast<std::size_t>(c)][comp]; };
    v.lin = [p](label face, int comp, scalar& coeff, scalar& konst)
    { p->linearise(face, comp, coeff, konst); };
    return v;
}

fvMatrix::fvMatrix(const polyMesh& mesh, FieldView unknown, std::string name)
    : mesh_(mesh), unknown_(std::move(unknown)), name_(std::move(name))
{
    const std::size_t nc = static_cast<std::size_t>(mesh.nCells());
    for (int c = 0; c < unknown_.nComp; ++c)
    {
        builders_.emplace_back(mesh.nCells());
        diag_.emplace_back(nc, 0.0);
        rhs_.emplace_back(nc, 0.0);
        x_.emplace_back(nc, 0.0);
        matrices_.emplace_back();
    }
}

void fvMatrix::addDiag(label cell, int comp, scalar v)
{
    diag_[static_cast<std::size_t>(comp)][static_cast<std::size_t>(cell)] += v;
}

void fvMatrix::addRhs(label cell, int comp, scalar v)
{
    rhs_[static_cast<std::size_t>(comp)][static_cast<std::size_t>(cell)] += v;
}

void fvMatrix::addCorrection(label cell, int comp, scalar v)
{
    rhs_[static_cast<std::size_t>(comp)][static_cast<std::size_t>(cell)]
        += correctorScale_ * v;
}

void fvMatrix::addOffDiag(label row, label col, int comp, scalar v)
{
    builders_[static_cast<std::size_t>(comp)].add(row, col, v);
}

void fvMatrix::registerCorrector(
    std::function<void(fvMatrix&, const std::vector<Field<scalar>>&)> fn)
{
    correctors_.push_back(std::move(fn));
}

void fvMatrix::beginCnSplit(const std::vector<std::vector<double>>& oldField, scalar theta)
{
    if (cn_.active)
        cfFatal("fvMatrix '" + name_ + "': beginCnSplit called twice");
    if (!std::isfinite(theta) || !(theta >= 0.5 && theta <= 1.0))
        cfFatal("fvMatrix '" + name_ + "': cnTheta must lie in [0.5, 1.0]");
    if (static_cast<int>(oldField.size()) != unknown_.nComp)
        cfFatal("fvMatrix '" + name_ + "': beginCnSplit component count mismatch");
    for (int comp = 0; comp < unknown_.nComp; ++comp)
        if (oldField[static_cast<std::size_t>(comp)].size() != mesh_.nCells())
            cfFatal("fvMatrix '" + name_ + "': beginCnSplit old field size mismatch");
    cn_.active = true;
    cn_.theta = theta;
    cn_.oldField = oldField;
    cn_.baseDiag = diag_;
    cn_.baseRhs = rhs_;
    cn_.nCorrectors = correctors_.size();
}

void fvMatrix::assemble()
{
    baseRhs_ = rhs_;

    std::vector<double> diagVec;
    for (int comp = 0; comp < unknown_.nComp; ++comp)
    {
        const auto& d = diag_[static_cast<std::size_t>(comp)];
        diagVec.assign(d.begin(), d.end());
        matrices_[static_cast<std::size_t>(comp)] =
            builders_[static_cast<std::size_t>(comp)].finishWithDiagonal(diagVec);
    }

    if (cn_.active && cn_.theta != 1.0)
    {
        // 5.712 (K3-2): deferred theta split. theta=1 leaves the assembled
        // system untouched, so it is the implicit-Euler system bit for bit. Everything added before
        // beginCnSplit is the unsteady/base operator (A_u, rhs_u); everything
        // after is the spatial operator L(x) = A_s x - rhs_s(x). The old-time
        // L(xOld) is evaluated from the SAME assembled matrix and correctors,
        // then the implicit spatial matrix/rhs are scaled by theta and the
        // explicit old-time part is added to rhs:
        //   (A_u + theta A_s) x = rhs_u + theta rhs_s - (1-theta) L(xOld).
        const scalar theta = cn_.theta;
        const scalar oc = 1.0 - theta;
        auto transformedRhs = rhs_;
        const auto savedScale = correctorScale_;
        correctorScale_ = 1.0;
        std::vector<Field<scalar>> xOld;
        xOld.reserve(cn_.oldField.size());
        for (const auto& f : cn_.oldField)
            xOld.emplace_back(f.begin(), f.end());
        for (std::size_t j = cn_.nCorrectors; j < correctors_.size(); ++j)
            correctors_[j](*this, xOld);

        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            const std::size_t cu = static_cast<std::size_t>(comp);
            const auto& A = matrices_[cu];
            const auto& bd = cn_.baseDiag[cu];
            const auto& br = cn_.baseRhs[cu];
            const auto& xOld = cn_.oldField[cu];
            std::vector<double> ax;
            A.product(xOld, ax);

            Field<scalar> lOld(static_cast<std::size_t>(mesh_.nCells()), 0.0);
            for (std::size_t u = 0; u < lOld.size(); ++u)
                lOld[u] = ax[u] - bd[u] * xOld[u] - (rhs_[cu][u] - br[u]);

            // Scale the off-diagonal spatial couplings by theta; the diagonal
            // keeps its full unsteady part plus theta times the spatial part.
            SparseMatrix::Builder b(mesh_.nCells());
            const auto& rs = A.rowStart();
            const auto& cols = A.cols();
            const auto& vals = A.vals();
            for (label row = 0; row < mesh_.nCells(); ++row)
            {
                const std::size_t ru = static_cast<std::size_t>(row);
                for (label k = rs[ru]; k < rs[ru + 1]; ++k)
                {
                    const std::size_t ku = static_cast<std::size_t>(k);
                    if (cols[ku] == row) continue; // diagonal supplied below
                    b.add(row, cols[ku], theta * vals[ku]);
                }
            }
            Field<scalar> newDiag(lOld.size(), 0.0);
            for (std::size_t u = 0; u < newDiag.size(); ++u)
            {
                newDiag[u] = bd[u] + theta * (diag_[cu][u] - bd[u]);
                transformedRhs[cu][u] = br[u]
                    + theta * (transformedRhs[cu][u] - br[u]) - oc * lOld[u];
            }
            matrices_[cu] = b.finishWithDiagonal(
                std::vector<double>(newDiag.begin(), newDiag.end()));
            diag_[cu] = newDiag;
        }
        rhs_ = transformedRhs;
        correctorScale_ = savedScale;
        baseRhs_ = rhs_;
    }
}

void fvMatrix::applyOperator(const std::vector<Field<scalar>>& xIn,
                             std::vector<Field<scalar>>& out)
{
    assemble();
    rhs_ = baseRhs_;
    std::vector<Field<scalar>> x = xIn;
    const scalar savedScale = correctorScale_;
    for (std::size_t j = 0; j < correctors_.size(); ++j)
    {
        correctorScale_ = (cn_.active && j >= cn_.nCorrectors) ? cn_.theta : 1.0;
        correctors_[j](*this, x);
    }
    correctorScale_ = savedScale;

    out.resize(static_cast<std::size_t>(unknown_.nComp));
    for (int comp = 0; comp < unknown_.nComp; ++comp)
    {
        const std::size_t cu = static_cast<std::size_t>(comp);
        std::vector<double> ax;
        matrices_[cu].product(std::vector<double>(xIn[cu].begin(), xIn[cu].end()), ax);
        out[cu].assign(mesh_.nCells(), 0.0);
        for (std::size_t u = 0; u < out[cu].size(); ++u)
            out[cu][u] = ax[u] - rhs_[cu][u];
    }
}

SolverReport fvMatrix::solve(const Controls& ctl)
{
    // 5.418 (W4): opt-in vocabulary; empty keeps the silent native path.
    checkLinearSolverWord(ctl.linearSolver, "fvMatrix '" + name_ + "'");
    const bool amg = ctl.linearSolver == "amg";
    // 5.490 (NATGM): restarted GMRES with inverse-diagonal (`gmres`) or
    // ILU(0) (`gmresIlu`) preconditioning. It handles general matrices, so
    // both the symmetric and the non-symmetric equations may use it.
    const bool gmres = ctl.linearSolver == "gmres"
                       || ctl.linearSolver == "gmresIlu";
    const bool ilu = ctl.linearSolver == "gmresIlu";
    // 5.647 (P1-15): native CSR sparse LU direct solve on the pressure/
    // symmetric equations. No Krylov tolerance or iteration cap: the matrix
    // is factorised once per pass and each right-hand side is one back-solve.
    const bool direct = ctl.linearSolver == "direct";
    // 5.648 (P1-15): geometric V-cycle preconditioner on structured/rectilinear
    // cell-centre grids; same CG branch and pressure-only scope as AMG.
    const bool gmg = ctl.linearSolver == "gmg"
                     || ctl.linearSolver == "geometricMultigrid";
    const bool reportLinear = !ctl.linearSolver.empty();
    if (amg && !preferCG_)
        cfFatal("fvMatrix '" + name_ + "': linearSolver amg needs the symmetric"
                " CG branch, but the equation is marked non-symmetric");
    if (gmg && !preferCG_)
        cfFatal("fvMatrix '" + name_ + "': linearSolver gmg needs the symmetric"
                " CG branch, but the equation is marked non-symmetric");
    // restart length 120 (capped by the cell count): on the channel pressure
    // Poisson ILU(0)-GMRES(30) stalls at ~1600 steps while 120 converges in
    // under 100; the storage is O(n * restart)
    const int gmresRestart =
        std::max(1, std::min(120, static_cast<int>(mesh_.nCells())));

    assemble();

    const int passes = correctors_.empty() ? 1 : std::max(1, ctl.nonOrth + 1);

    // 5.418 (W4): one AMG hierarchy per component, built on first use and
    // REUSED across the non-orthogonal correction passes -- the passes only
    // re-assemble the rhs, the matrix is fixed, so the setup is paid once.
    // With an external cache (scalar pressure equations) an unchanged CSR
    // also reuses the hierarchy across sweeps/steps. The setup count is
    // printed below as the evidence of that reuse.
    std::vector<std::unique_ptr<AmgPreconditioner>> amgOwned;
    std::vector<const AmgPreconditioner*> amgPtr;
    std::vector<int> amgSetups;
    if (amg)
    {
        amgOwned.resize(static_cast<std::size_t>(unknown_.nComp));
        amgPtr.assign(static_cast<std::size_t>(unknown_.nComp), nullptr);
        amgSetups.assign(static_cast<std::size_t>(unknown_.nComp), 0);
    }

    // 5.648 (P1-15): one geometric MG hierarchy per component (same reuse
    // contract as AMG; built on first use, reused across non-orth passes).
    std::vector<std::unique_ptr<GeometricMGPreconditioner>> gmgOwned;
    std::vector<const GeometricMGPreconditioner*> gmgPtr;
    std::vector<int> gmgSetups;
    std::vector<bool> gmgStructured;
    if (gmg)
    {
        gmgOwned.resize(static_cast<std::size_t>(unknown_.nComp));
        gmgPtr.assign(static_cast<std::size_t>(unknown_.nComp), nullptr);
        gmgSetups.assign(static_cast<std::size_t>(unknown_.nComp), 0);
        gmgStructured.assign(static_cast<std::size_t>(unknown_.nComp), false);
    }

    // 5.490 (NATGM): one ILU(0) factorisation per component for this solve.
    // The matrix is fixed across the non-orthogonal passes (only the rhs is
    // re-assembled), so the factors are built once and reused. An unusable
    // factorisation (zero/non-finite pivot) is reported honestly and the
    // outer GMRES then runs on the inverse diagonal instead.
    std::vector<std::unique_ptr<Ilu0Preconditioner>> iluOwned;
    std::vector<bool> iluValid;
    if (ilu)
    {
        iluOwned.resize(static_cast<std::size_t>(unknown_.nComp));
        iluValid.assign(static_cast<std::size_t>(unknown_.nComp), false);
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            const std::size_t cu = static_cast<std::size_t>(comp);
            iluOwned[cu] = std::make_unique<Ilu0Preconditioner>(matrices_[cu]);
            iluValid[cu] = iluOwned[cu]->valid();
            if (!iluValid[cu])
                log::info("gmresIlu: comp ", comp, " ILU(0) invalid (",
                          iluOwned[cu]->zeroPivots(),
                          " zero pivots) fallback to inverse diagonal");
        }
    }

    SolverReport last;
    for (int pass = 0; pass < passes; ++pass)
    {
        rhs_ = baseRhs_;
        for (std::size_t j = 0; j < correctors_.size(); ++j)
        {
            correctorScale_ = (cn_.active && j >= cn_.nCorrectors) ? cn_.theta : 1.0;
            correctors_[j](*this, x_);
        }
        correctorScale_ = 1.0;

        const bool finalPass = (pass + 1 == passes);
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            Field<scalar> xOld = x_[static_cast<std::size_t>(comp)];
            SolverReport rep;
            if (direct)
            {
                const std::size_t cu = static_cast<std::size_t>(comp);
                SparseDirectSolver ds;
                ds.factorize(matrices_[cu], 1e-14);
                std::vector<double> xs;
                const bool solved = !ds.report().singular
                                    && ds.solve(rhs_[cu], xs);
                if (solved)
                {
                    x_[cu].assign(xs.begin(), xs.end());
                    std::vector<double> rcheck(static_cast<std::size_t>(rhs_[cu].size()), 0.0);
                    matrices_[cu].product(xs, rcheck);
                    double rmax = 0.0, bmax = 0.0;
                    for (std::size_t i = 0; i < rcheck.size(); ++i)
                    {
                        rmax = std::max(rmax, std::abs(rcheck[i] - rhs_[cu][i]));
                        bmax = std::max(bmax, std::abs(rhs_[cu][i]));
                    }
                    rep.iterations = 1;
                    rep.converged = true;
                    rep.finalResidual = rmax / std::max(bmax, 1e-30);
                }
                else
                {
                    // Honest fallback: singular direct factor -> native
                    // diagonal/BiCGStab from the same start, loudly logged.
                    log::warn("direct: comp ", comp, " singular (minPivot ",
                              ds.report().minPivotAbs, ") fallback to native diagonal");
                    rep = preferCG_ ? solveCG(matrices_[cu], rhs_[cu], x_[cu],
                                              ctl.tol, ctl.maxIter)
                                    : solveBiCGStab(matrices_[cu], rhs_[cu], x_[cu],
                                                    ctl.tol, ctl.maxIter);
                }
            }
            else if (gmres)
            {
                const std::size_t cu = static_cast<std::size_t>(comp);
                const Preconditioner* prec =
                    (ilu && iluValid[cu]) ? iluOwned[cu].get() : nullptr;
                rep = solveGMRES(matrices_[cu], rhs_[cu], x_[cu], ctl.tol,
                                 ctl.maxIter, gmresRestart, prec);
                if (ilu && prec && !rep.converged)
                {
                    // honest fallback: the SAME system from the SAME start
                    // with the inverse-diagonal preconditioner; both real
                    // iteration counts are printed and the better result kept
                    Field<scalar> xDiag = xOld;
                    const SolverReport drep =
                        solveGMRES(matrices_[cu], rhs_[cu], xDiag, ctl.tol,
                                   ctl.maxIter, gmresRestart, nullptr);
                    log::info("gmresIlu: iterations ", rep.iterations,
                              " (diagonal ", drep.iterations, ") fallback");
                    if (drep.converged
                        || drep.finalResidual < rep.finalResidual)
                    {
                        x_[cu] = xDiag;
                        rep = drep;
                    }
                }
            }
            else if (preferCG_)
            {
                if (gmg)
                {
                    const std::size_t cu = static_cast<std::size_t>(comp);
                    if (!gmgPtr[cu])
                    {
                        std::vector<Vector> centres;
                        const auto& cc = mesh_.cellCentres();
                        centres.assign(cc.begin(), cc.end());
                        auto built = std::make_unique<GeometricMGPreconditioner>(
                            matrices_[cu], centres);
                        ++gmgSetups[cu];
                        gmgStructured[cu] = built->structured();
                        gmgOwned[cu] = std::move(built);
                        gmgPtr[cu] = gmgOwned[cu].get();
                        if (!gmgStructured[cu])
                            log::warn("gmg: comp ", comp,
                                      " mesh is not a structured/rectilinear grid,"
                                      " fallback to native diagonal CG");
                    }
                    if (gmgStructured[cu])
                    {
                        rep = solveCGPreconditioned(matrices_[cu], rhs_[cu], x_[cu],
                                                    ctl.tol, ctl.maxIter, gmgPtr[cu]);
                        if (!rep.converged)
                        {
                            Field<scalar> xDiag = xOld;
                            const SolverReport drep =
                                solveCG(matrices_[cu], rhs_[cu], xDiag, ctl.tol, ctl.maxIter);
                            log::info("gmg: iterations ", rep.iterations,
                                      " (diagonal ", drep.iterations, ") fallback");
                            if (drep.converged || drep.finalResidual < rep.finalResidual)
                            {
                                x_[cu] = xDiag;
                                rep = drep;
                            }
                        }
                    }
                    else
                    {
                        rep = solveCG(matrices_[cu], rhs_[cu], x_[cu],
                                      ctl.tol, ctl.maxIter);
                    }
                }
                else if (amg)
                {
                    const std::size_t cu = static_cast<std::size_t>(comp);
                    const bool cacheable = ctl.amgCache && unknown_.nComp == 1;
                    if (!amgPtr[cu])
                    {
                        if (cacheable && ctl.amgCache->matches(matrices_[cu]))
                        {
                            amgPtr[cu] = ctl.amgCache->prec.get();
                            ++ctl.amgCache->reuses;
                        }
                        // FL2 (W4): the matrix moved but its SPARSITY did not, and
                        // the move is inside the declared ceiling: keep the one
                        // hierarchy alive and re-derive its numbers from the
                        // CURRENT matrix (never a stale operator).
                        else if (cacheable && ctl.amgCache->reuseTol > 0 &&
                                 ctl.amgCache->samePattern(matrices_[cu]) &&
                                 ctl.amgCache->drift(matrices_[cu]) <= ctl.amgCache->reuseTol &&
                                 ctl.amgCache->refresh(matrices_[cu]))
                        {
                            amgPtr[cu] = ctl.amgCache->prec.get();
                        }
                        else
                        {
                            const auto tSetup = Clock::now();
                            auto built = std::make_unique<AmgPreconditioner>(matrices_[cu]);
                            if (cacheable) ctl.amgCache->setupSeconds += secondsSince(tSetup);
                            ++amgSetups[cu];
                            if (cacheable)
                            {
                                ctl.amgCache->store(matrices_[cu], std::move(built));
                                amgPtr[cu] = ctl.amgCache->prec.get();
                            }
                            else
                            {
                                amgOwned[cu] = std::move(built);
                                amgPtr[cu] = amgOwned[cu].get();
                            }
                        }
                    }
                    const auto tSolve = Clock::now();
                    rep = solveCGPreconditioned(matrices_[cu], rhs_[cu], x_[cu],
                                                ctl.tol, ctl.maxIter, amgPtr[cu]);
                    if (amg && cacheable)
                    {
                        ctl.amgCache->cycleSeconds += secondsSince(tSolve);
                        ++ctl.amgCache->solves;
                    }
                    if (!rep.converged)
                    {
                        // honest fallback: the SAME system from the SAME
                        // start with the native diagonal preconditioner.
                        // Both iteration counts are printed; the diagonal
                        // result is taken when it converged or got closer.
                        Field<scalar> xDiag = xOld;
                        const SolverReport drep =
                            solveCG(matrices_[cu], rhs_[cu], xDiag, ctl.tol, ctl.maxIter);
                        log::info("amg: iterations ", rep.iterations,
                                  " (diagonal ", drep.iterations, ") fallback");
                        if (drep.converged || drep.finalResidual < rep.finalResidual)
                        {
                            x_[cu] = xDiag;
                            rep = drep;
                        }
                    }
                }
                else
                {
                    rep = solveCG(matrices_[static_cast<std::size_t>(comp)],
                                  rhs_[static_cast<std::size_t>(comp)],
                                  x_[static_cast<std::size_t>(comp)], ctl.tol, ctl.maxIter);
                }
            }
            else
            {
                rep = solveBiCGStab(matrices_[static_cast<std::size_t>(comp)],
                                    rhs_[static_cast<std::size_t>(comp)],
                                    x_[static_cast<std::size_t>(comp)], ctl.tol, ctl.maxIter);
            }
            if (reportLinear)
            {
                log::info(ctl.linearSolver, ": pass ", pass + 1, "/", passes,
                          " comp ", comp, " iterations ", rep.iterations,
                          " residual ", rep.finalResidual,
                          rep.converged ? " converged" : " NOT-converged");
            }
            if (finalPass && schemes_.relaxation < 1.0)
            {
                const scalar rl = schemes_.relaxation;
                auto& x = x_[static_cast<std::size_t>(comp)];
                for (std::size_t i = 0; i < x.size(); ++i)
                {
                    x[i] = xOld[i] + rl * (x[i] - xOld[i]);
                }
            }
            last = rep;
        }
    }

    if (amg)
    {
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            const std::size_t cu = static_cast<std::size_t>(comp);
            log::info("amg: comp ", comp, " setups ", amgSetups[cu],
                      " levels ", amgPtr[cu]->levels(),
                      " coarsest ", amgPtr[cu]->coarsestSize(),
                      " passes ", passes);
        }
    }
    if (gmg)
    {
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            const std::size_t cu = static_cast<std::size_t>(comp);
            log::info("gmg: comp ", comp, " setups ", gmgSetups[cu],
                      " levels ", gmgPtr[cu]->levels(),
                      " coarsest ", gmgPtr[cu]->coarsestSize(),
                      " structured ", gmgStructured[cu] ? 1 : 0,
                      " passes ", passes);
        }
    }
    if (gmres)
    {
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            const std::size_t cu = static_cast<std::size_t>(comp);
            const char* pre =
                ilu ? (iluValid[cu] ? "ILU(0)"
                                    : "inverse-diagonal (ILU fallback)")
                    : "inverse-diagonal";
            log::info(ctl.linearSolver, ": comp ", comp, " passes ", passes,
                      " restart ", gmresRestart, " preconditioner ", pre);
        }
    }

    if (!last.converged)
    {
        log::warn("fvMatrix '", name_, "': linear solver did not converge (",
                  last.iterations, " iters, residual ", last.finalResidual, ")");
    }
    return last;
}

void fvMatrix::explicitOperator(const Field<scalar>& xIn, int comp, Field<scalar>& h) const
{
    // OpenFOAM's H(): source minus off-diagonal product. The diagonal part
    // is subtracted from A*x so that x = rAU * H is the fixed-point solution
    // of A x = rhs.
    h = rhs_[static_cast<std::size_t>(comp)];
    const auto& A = matrices_[static_cast<std::size_t>(comp)];
    std::vector<double> ax;
    A.product(std::vector<double>(xIn.begin(), xIn.end()), ax);
    const auto& d = diag_[static_cast<std::size_t>(comp)];
    for (label c = 0; c < mesh_.nCells(); ++c)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        h[u] -= ax[u] - d[u] * xIn[u];
    }
}

Schemes loadSchemes(const Dictionary& caseDict)
{
    Schemes s;
    if (!caseDict.has("schemes")) return s;
    const Dictionary& d = caseDict.getDict("schemes");
    s.ddt = d.getWordOr("ddt", s.ddt);
    s.div = d.getWordOr("div", s.div);
    s.laplacian = d.getWordOr("laplacian", s.laplacian);
    s.grad = d.getWordOr("grad", s.grad);
    s.blendCoeff = d.getScalarOr("blendCoeff", s.blendCoeff);
    s.relaxation = d.getScalarOr("relaxation", s.relaxation);
    s.cnTheta = d.getScalarOr("cnTheta", s.cnTheta);
    if (!std::isfinite(s.cnTheta) || !(s.cnTheta >= 0.5 && s.cnTheta <= 1.0))
        cfFatal("schemes cnTheta '" + std::to_string(s.cnTheta)
                + "' is outside [0.5, 1.0]: 0.5 is pure Crank-Nicolson"
                  " (2nd order, A-stable), 1.0 is backward Euler");
    // 5.412 (T12): per-field ddt exceptions, e.g.
    //   schemes { ddt backward; ddtExceptions { T Euler; alpha Euler; } }
    // Validated here rather than at use: a misspelt word in a time scheme would
    // otherwise show up as a first-order Richardson slope, which reads as a
    // numerical finding instead of what it is - a typo.
    if (d.has("ddtExceptions"))
    {
        const Dictionary& e = d.getDict("ddtExceptions");
        for (const std::string& name : e.keys())
        {
            const Dictionary::Node& nd = e.find(name);
            if (nd.kind != Dictionary::Kind::word)
                cfFatal("schemes ddtExceptions '" + name + "' must be a word:"
                        " Euler, backward, CrankNicolson or steady");
            const std::string& w = nd.word;
            if (w != "steady" && w != "Euler" && w != "backward"
                && w != "CrankNicolson")
                cfFatal("schemes ddtExceptions '" + name + "' = '" + w +
                        "' is not a time scheme: the transient step honours"
                        " Euler, backward (BDF2) and CrankNicolson; 'steady'"
                        " means the field keeps the first-order step it has"
                        " always taken");
            // The name must belong to an equation the kernel addresses, or a
            // misspelling would sit in the dictionary doing nothing - which reads
            // as "my exception had no effect" and gets blamed on the scheme.
            static const char* const addressed[] = {
                "U", "T", "k", "epsilon", "omega", "gamma", "alpha",
                "R0", "R1", "R2", "R3", "R4", "R5", "R6",
            };
            bool known = false;
            for (const char* f : addressed)
                if (name == f) { known = true; break; }
            if (!known)
                cfFatal("schemes ddtExceptions names '" + name + "', which no"
                        " equation of this kernel answers to (the addressable names"
                        " are U, T, k, epsilon, omega, gamma, alpha and the"
                        " Reynolds stresses R0-R6)");
            s.ddtPerField[name] = w;
        }
    }
    if (!s.ddt.empty() && s.ddt != "steady" && s.ddt != "Euler"
        && s.ddt != "backward" && s.ddt != "CrankNicolson")
        cfFatal("schemes ddt '" + s.ddt + "' is not a time scheme: the transient"
                " step honours Euler, backward (BDF2) and CrankNicolson");
    // 5.427 (T30) / 5.495: the convection scheme word is validated where it is
    // read. The linear two-point family plus the second-order limited (TVD)
    // family and the QUICK / NVD / WENO high-order family; any other word is
    // a typo that would otherwise silently fall back to upwind and be mistaken
    // for the scheme the case asked for.
    if (!reconstruction::isKnownDivScheme(s.div))
        cfFatal("schemes div '" + s.div + "' is not a convection scheme: this"
                " kernel honours upwind / linear / blend (two-point), minmod /"
                " vanLeer / MC / superbee (limited TVD, deferred correction) and"
                " QUICK / NVD / WENO (high order, deferred correction)");
    return s;
}

} // namespace cf
