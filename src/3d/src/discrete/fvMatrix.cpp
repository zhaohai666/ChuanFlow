#include "cf/fvm/FvMatrix.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>

#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/AmgPreconditioner.h"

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
    rhs_[static_cast<std::size_t>(comp)][static_cast<std::size_t>(cell)] += v;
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

SolverReport fvMatrix::solve(const Controls& ctl)
{
    // 5.418 (W4): opt-in vocabulary; empty keeps the silent native path.
    checkLinearSolverWord(ctl.linearSolver, "fvMatrix '" + name_ + "'");
    const bool amg = ctl.linearSolver == "amg";
    const bool reportLinear = !ctl.linearSolver.empty();
    if (amg && !preferCG_)
        cfFatal("fvMatrix '" + name_ + "': linearSolver amg needs the symmetric"
                " CG branch, but the equation is marked non-symmetric");

    baseRhs_ = rhs_;

    std::vector<double> diagVec;
    for (int comp = 0; comp < unknown_.nComp; ++comp)
    {
        const auto& d = diag_[static_cast<std::size_t>(comp)];
        diagVec.assign(d.begin(), d.end());
        matrices_[static_cast<std::size_t>(comp)] =
            builders_[static_cast<std::size_t>(comp)].finishWithDiagonal(diagVec);
    }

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

    SolverReport last;
    for (int pass = 0; pass < passes; ++pass)
    {
        rhs_ = baseRhs_;
        for (auto& corr : correctors_) corr(*this, x_);

        const bool finalPass = (pass + 1 == passes);
        for (int comp = 0; comp < unknown_.nComp; ++comp)
        {
            Field<scalar> xOld = x_[static_cast<std::size_t>(comp)];
            SolverReport rep;
            if (preferCG_)
            {
                if (amg)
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
                        " Euler, backward or steady");
            const std::string& w = nd.word;
            if (w != "steady" && w != "Euler" && w != "backward")
                cfFatal("schemes ddtExceptions '" + name + "' = '" + w +
                        "' is not a time scheme: the transient step honours"
                        " Euler and backward (BDF2); 'steady' means the field"
                        " keeps the first-order step it has always taken");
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
        && s.ddt != "backward")
        cfFatal("schemes ddt '" + s.ddt + "' is not a time scheme: the transient"
                " step honours Euler and backward (BDF2)");
    // 5.427 (T30): the convection scheme word is validated where it is read. The
    // linear two-point family plus the second-order limited (TVD) family; any
    // other word is a typo that would otherwise silently fall back to upwind and
    // be mistaken for the scheme the case asked for.
    if (s.div != "upwind" && s.div != "linear" && s.div != "blend"
        && s.div != "minmod" && s.div != "vanLeer" && s.div != "MC"
        && s.div != "superbee")
        cfFatal("schemes div '" + s.div + "' is not a convection scheme: this"
                " kernel honours upwind / linear / blend (two-point) and minmod /"
                  " vanLeer / MC / superbee (second-order limited, deferred"
                    " correction)");
    return s;
}

} // namespace cf
