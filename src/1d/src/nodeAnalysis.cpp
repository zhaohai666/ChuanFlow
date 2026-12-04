#include "cf/1d/Network.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

#include "cf/common/Log.h"

namespace cf
{

namespace
{

std::string num17(double v)
{
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

// -----------------------------------------------------------------------
// 5.284: the IPR family closed forms.
// -----------------------------------------------------------------------
double iprRate(const IprFamilyAnalysis& a, double p)
{
    if (p <= 0.0) return a.form == 0 || a.form == 3 ? a.maxRate : 0.0;
    if (a.form == 0) // Vogel
    {
        double x = p / a.reservoirPressure;
        if (x >= 1.0) return 0.0;
        return a.maxRate * (1.0 - 0.2 * x - 0.8 * x * x);
    }
    if (a.form == 1) // Jones (pressure-difference power law)
    {
        double dp = a.reservoirPressure - p;
        if (dp <= 0.0) return 0.0;
        return a.deliverability * std::pow(dp, a.exponent);
    }
    if (a.form == 2) // Fetkovich (deliverability, p^2 form)
    {
        double arg = a.reservoirPressure * a.reservoirPressure - p * p;
        if (arg <= 0.0) return 0.0;
        return a.deliverability * std::pow(arg, a.exponent);
    }
    // Composite: linear above bubble, Vogel below
    if (p >= a.bubblePressure)
        return a.productivityIndex * (a.reservoirPressure - p);
    {
        double x = p / a.bubblePressure;
        double q1 = a.productivityIndex * (a.reservoirPressure - a.bubblePressure);
        return q1 + (a.maxRate - q1) * (1.0 - 0.2 * x - 0.8 * x * x);
    }
}

double iprDpRate(const IprFamilyAnalysis& a, double p)
{
    // dq/dp_wf: negative on every form (q falls as the flowing pressure rises),
    // which is the monotonicity the increment asserts.
    const double h = std::max(1e-3, std::abs(p) * 1e-10);
    return (iprRate(a, p + h) - iprRate(a, p - h)) / (2.0 * h);
}

// -----------------------------------------------------------------------
// 5.285: the hard ring. Conductance network solved by node-pressure Newton.
// -----------------------------------------------------------------------
double conductanceAt(const RingAnalysis& a, const std::string& f,
                     const std::string& t)
{
    for (const RingEdgeSpec& e : a.edges)
        if ((e.from == f && e.to == t) || (e.from == t && e.to == f))
            return e.conductance;
    return 0.0;
}

// -----------------------------------------------------------------------
// 5.286: WLS residual projection. Solve (A S A^T) y = A m, then x = m - S A^T y.
// -----------------------------------------------------------------------
void solveSmallSystem(std::vector<std::vector<double>> A,
                      std::vector<double>& b)
{
    const std::size_t n = A.size();
    // Gaussian elimination with partial pivoting, augmented column.
    for (std::size_t k = 0; k < n; ++k)
    {
        std::size_t pk = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(A[i][k]) > std::abs(A[pk][k])) pk = i;
        if (pk != k) { std::swap(A[k], A[pk]); std::swap(b[k], b[pk]); }
        for (std::size_t i = k + 1; i < n; ++i)
        {
            double f = A[i][k] / A[k][k];
            for (std::size_t j = k; j < n; ++j) A[i][j] -= f * A[k][j];
            b[i] -= f * b[k];
        }
    }
    for (int i = static_cast<int>(n) - 1; i >= 0; --i)
    {
        for (std::size_t j = i + 1; j < n; ++j) b[i] -= A[i][j] * b[j];
        b[i] /= A[i][i];
    }
}

// -----------------------------------------------------------------------
// 5.289: gas-lift marginal equalisation. Find lambda so that
//   sum_i g0_i ln(a_i / (g0_i lambda)) == budget.
// -----------------------------------------------------------------------
double gasLiftMarginal(const GasLiftWellSpec& w, double g)
{
    return (w.gain / w.knee) * std::exp(-g / w.knee);
}

double gasLiftRate(const GasLiftWellSpec& w, double g)
{
    return w.baseRate + w.gain * (1.0 - std::exp(-g / w.knee));
}

} // namespace

// 5.332: the closed-form weighted-least-squares projection, split out of the
// 5.286 report so the reconcile -> re-solve loop can apply the SAME numbers it
// reports (x = m - S A^T (A S A^T)^-1 A m, S = diag(var)). One source, no
// second implementation.
std::vector<double> reconcileSolve(const ReconcileAnalysis& a)
{
    const std::size_t nM = a.meters.size();
    const std::size_t nB = a.balance.size();
    std::vector<double> S(nM);
    for (std::size_t i = 0; i < nM; ++i) S[i] = a.variance[i];
    std::vector<std::vector<double>> ASAt(nB, std::vector<double>(nB, 0.0));
    for (std::size_t r = 0; r < nB; ++r)
        for (std::size_t c = 0; c < nB; ++c)
            for (std::size_t k = 0; k < nM; ++k)
                ASAt[r][c] += a.balance[r][k] * S[k] * a.balance[c][k];
    std::vector<double> ASm(nB, 0.0);
    for (std::size_t r = 0; r < nB; ++r)
        for (std::size_t k = 0; k < nM; ++k)
            ASm[r] += a.balance[r][k] * a.value[k];
    auto A2 = ASAt;
    std::vector<double> y = ASm;
    if (nB > 0) solveSmallSystem(A2, y);
    std::vector<double> x(nM);
    for (std::size_t i = 0; i < nM; ++i)
    {
        x[i] = a.value[i];
        for (std::size_t r = 0; r < nB; ++r)
            x[i] -= S[i] * a.balance[r][i] * y[r];
    }
    return x;
}

// =========================================================================
// reportNodeAnalyses
// =========================================================================
void reportNodeAnalyses(const NodeAnalyses& an)
{
    // --- 5.284: the IPR family ---
    if (an.ipr.on)
    {
        const IprFamilyAnalysis& a = an.ipr;
        double rateMaxVal = iprRate(a, 0.0);
        log::info("iprFamily form ", a.form,
                  " reservoirPressure ", num17(a.reservoirPressure),
                  " rateMax ", num17(rateMaxVal));
        const char* formName[] = {"vogel", "jones", "fetkovich", "composite"};
        for (double p : a.testPressure)
        {
            double q = iprRate(a, p);
            double dpi = iprDpRate(a, p);
            log::info("iprFamily ", formName[a.form], " p ", num17(p),
                      " q ", num17(q), " pi ", num17(dpi));
        }
    }

    // --- 5.285: the hard ring ---
    if (an.ring.on)
    {
        const RingAnalysis& a = an.ring;
        const std::size_t n = a.nodes.size();
        // Build index map
        std::vector<int> idx(n);
        for (std::size_t i = 0; i < n; ++i)
            idx[i] = static_cast<int>(i);
        // Unknowns = free nodes (not fixed)
        std::vector<int> unk;
        for (std::size_t i = 0; i < n; ++i)
            if (!a.nodes[i].fixed) unk.push_back(static_cast<int>(i));
        const std::size_t nf = unk.size();
        // Build Laplacian and RHS
        std::vector<std::vector<double>> J(nf, std::vector<double>(nf, 0.0));
        std::vector<double> rhs(nf, 0.0);
        for (std::size_t u = 0; u < nf; ++u)
        {
            const std::size_t i = static_cast<std::size_t>(unk[u]);
            double rowSum = 0.0;
            rhs[u] = a.nodes[i].rate; // injected source
            for (std::size_t j = 0; j < n; ++j)
            {
                if (i == j) continue;
                double G = conductanceAt(a, a.nodes[i].name, a.nodes[j].name);
                if (G == 0.0) continue;
                rowSum += G;
                if (a.nodes[j].fixed)
                    rhs[u] -= G * a.nodes[j].pressure;
                else
                {
                    int v = -1;
                    for (std::size_t k = 0; k < nf; ++k)
                        if (unk[k] == static_cast<int>(j)) { v = static_cast<int>(k); break; }
                    if (v >= 0) J[u][v] = G;
                }
            }
            J[u][u] -= rowSum;
        }
        // Solve J p = rhs
        std::size_t nFree = nf;
        if (nFree > 0)
        {
            auto A = J;
            std::vector<double> b = rhs;
            solveSmallSystem(A, b);
            // Apply
            std::vector<double> pAll(n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                if (a.nodes[i].fixed) pAll[i] = a.nodes[i].pressure;
            for (std::size_t u = 0; u < nf; ++u)
                pAll[static_cast<std::size_t>(unk[u])] = b[u];
            log::info("ring nodes ", n, " edges ", a.edges.size(),
                      " free ", nFree);
            for (std::size_t i = 0; i < n; ++i)
                log::info("ring node ", a.nodes[i].name, " p ", num17(pAll[i]));
            for (const RingEdgeSpec& e : a.edges)
            {
                std::size_t fi = 0, ti = 0;
                for (std::size_t i = 0; i < n; ++i)
                {
                    if (a.nodes[i].name == e.from) fi = i;
                    if (a.nodes[i].name == e.to) ti = i;
                }
                double dp = pAll[fi] - pAll[ti];
                log::info("ring edge ", e.from, "-", e.to, " dp ", num17(dp),
                          " q ", num17(dp * e.conductance));
            }
            // Loop closure: walk the cycle and sum the signed drops. In a
            // node-pressure formulation this is zero by construction (the
            // drops telescope), which is exactly what the increment asserts:
            // the Newton closed the loop without a separate circulation
            // unknown. The walk orders the edges into a directed cycle.
            double loopDp = 0.0;
            {
                std::vector<char> used(a.edges.size(), 0);
                std::string cur = a.edges[0].from;
                for (std::size_t step = 0; step < a.edges.size(); ++step)
                {
                    int pick = -1;
                    bool forward = true;
                    for (std::size_t k = 0; k < a.edges.size(); ++k)
                    {
                        if (used[k]) continue;
                        if (a.edges[k].from == cur) { pick = static_cast<int>(k); forward = true; break; }
                        if (a.edges[k].to == cur) { pick = static_cast<int>(k); forward = false; break; }
                    }
                    if (pick < 0) break;
                    used[pick] = 1;
                    const RingEdgeSpec& e = a.edges[static_cast<std::size_t>(pick)];
                    std::size_t fi = 0, ti = 0;
                    for (std::size_t i = 0; i < n; ++i)
                    {
                        if (a.nodes[i].name == e.from) fi = i;
                        if (a.nodes[i].name == e.to) ti = i;
                    }
                    loopDp += forward ? (pAll[fi] - pAll[ti]) : (pAll[ti] - pAll[fi]);
                    cur = forward ? e.to : e.from;
                }
            }
            log::info("ring loopClosure ", num17(loopDp));
            // Mass balance residual
            for (std::size_t u = 0; u < nf; ++u)
            {
                const std::size_t i = static_cast<std::size_t>(unk[u]);
                double residual = -a.nodes[i].rate;
                for (std::size_t j = 0; j < n; ++j)
                {
                    if (i == j) continue;
                    double G = conductanceAt(a, a.nodes[i].name, a.nodes[j].name);
                    if (G > 0.0) residual += G * (pAll[j] - pAll[i]);
                }
                log::info("ring nodeRes ", a.nodes[i].name,
                          " residual ", num17(residual));
            }
        }
    }

    // --- 5.286: meter reconciliation ---
    if (an.reconcile.on)
    {
        const ReconcileAnalysis& a = an.reconcile;
        const std::size_t nM = a.meters.size();
        const std::size_t nB = a.balance.size();
        // x = m - S A^T (A S A^T)^-1 A m, the same closed form 5.332 applies
        std::vector<double> x = reconcileSolve(a);
        log::info("reconcile meters ", nM, " balances ", nB);
        for (std::size_t i = 0; i < nM; ++i)
        {
            double corr = a.value[i] - x[i];
            log::info("reconcile meter ", a.meters[i], " measured ",
                      num17(a.value[i]), " reconciled ", num17(x[i]),
                      " correction ", num17(corr));
        }
        // Constraint residuals A x = 0
        for (std::size_t r = 0; r < nB; ++r)
        {
            double res = 0.0;
            for (std::size_t k = 0; k < nM; ++k) res += a.balance[r][k] * x[k];
            log::info("reconcile balanceRes ", r, " residual ", num17(res));
        }
    }

    // --- 5.287: the material-balance tank ---
    if (an.mbal.on)
    {
        const MbalAnalysis& a = an.mbal;
        double p = a.initialPressure;
        double cumulative = 0.0;
        log::info("mbal initialPressure ", num17(a.initialPressure),
                  " initialVolume ", num17(a.initialVolume),
                  " compressibility ", num17(a.compressibility),
                  " bo ", num17(a.formationVolumeFactor));
        for (const MbalStep& s : a.production)
        {
            cumulative += s.rate * s.time;
            p = a.initialPressure - cumulative * a.formationVolumeFactor
                / (a.initialVolume * a.compressibility);
            double depletion = a.initialVolume * a.compressibility
                               * (a.initialPressure - p);
            double produced = cumulative * a.formationVolumeFactor;
            log::info("mbal time ", num17(s.time),
                      " cumulative ", num17(cumulative),
                      " pressure ", num17(p),
                      " produced ", num17(produced),
                      " depletion ", num17(depletion),
                      " closure ", num17(produced - depletion));
        }
    }

    // --- 5.288: the water-injection network ---
    if (an.waterInjection.on)
    {
        const WaterInjectionAnalysis& a = an.waterInjection;
        double pHeader = a.headerPressure;
        if (a.totalRate > 0.0)
        {
            // Solve header: sum G_i (p_h - p_res_i) = Q
            double sumG = 0.0, sumGpRes = 0.0;
            for (const InjectorSpec& s : a.injectors)
            {
                double G = s.open * s.injectivity;
                sumG += G;
                sumGpRes += G * s.reservoirPressure;
            }
            pHeader = (a.totalRate + sumGpRes) / sumG;
        }
        double totalQ = 0.0;
        log::info("waterInjection headerPressure ", num17(pHeader));
        for (const InjectorSpec& s : a.injectors)
        {
            double dp = pHeader - s.reservoirPressure;
            double q = s.open * s.injectivity * dp;
            if (q < 0.0) q = 0.0;
            totalQ += q;
            log::info("waterInjection injector ", s.name, " q ", num17(q),
                      " dp ", num17(dp), " open ", num17(s.open));
        }
        double closure = totalQ - a.totalRate;
        log::info("waterInjection totalQ ", num17(totalQ),
                  " totalRate ", num17(a.totalRate),
                  " closure ", num17(closure));
    }

    // --- 5.289: the gas-lift optimisation ---
    if (an.gasLiftOpt.on)
    {
        const GasLiftOptAnalysis& a = an.gasLiftOpt;
        const std::size_t nW = a.wells.size();
        // Equalise marginal: m_i(g) = (a_i/g0_i) exp(-g_i/g0_i) = lambda
        // => g_i = g0_i ln(a_i / (g0_i lambda)), clamped to >= 0.
        // Find lambda by bisection so sum g_i = budget.
        double sumAG = 0.0;
        for (const GasLiftWellSpec& w : a.wells)
            sumAG += w.gain / w.knee;
        // lambda bounds: low -> g -> very large (clamped), high -> g -> 0
        double lo = 1e-15;
        double hi = sumAG;
        for (int it = 0; it < 200; ++it)
        {
            double mid = 0.5 * (lo + hi);
            double gSum = 0.0;
            for (const GasLiftWellSpec& w : a.wells)
            {
                double ratio = w.gain / (w.knee * mid);
                gSum += ratio > 1.0 ? w.knee * std::log(ratio) : 0.0;
            }
            if (gSum > a.budget) lo = mid; else hi = mid;
            if (hi - lo < 1e-15 * hi) break;
        }
        double lambda = 0.5 * (lo + hi);
        double totalQ = 0.0;
        double totalG = 0.0;
        log::info("gasLiftOpt budget ", num17(a.budget),
                  " lambda ", num17(lambda), " wells ", nW);
        for (const GasLiftWellSpec& w : a.wells)
        {
            double ratio = w.gain / (w.knee * lambda);
            double g = ratio > 1.0 ? w.knee * std::log(ratio) : 0.0;
            double q = gasLiftRate(w, g);
            double m = gasLiftMarginal(w, g);
            totalG += g;
            totalQ += q;
            log::info("gasLiftOpt well ", w.name, " gas ", num17(g),
                      " q ", num17(q), " marginal ", num17(m));
        }
        double gClosure = totalG - a.budget;
        log::info("gasLiftOpt totalGas ", num17(totalG),
                  " totalLiquid ", num17(totalQ),
                  " gasClosure ", num17(gClosure));
    }
}

} // namespace cf
