#include <algorithm>
#include <cmath>
#include <map>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/activityModels.h"

namespace cf::pvt
{

namespace
{

/// Declared fractions -> mole fractions (non-negative, finite, positive sum).
std::vector<scalar> normaliseX(const std::vector<scalar>& xin,
                               const char* who)
{
    scalar sum = 0.0;
    for (const double v : xin)
    {
        if (!(v >= 0.0) || !std::isfinite(v))
            cfFatal(std::string("pvt: ") + who
                    + " mole fractions must be non-negative and finite");
        sum += v;
    }
    if (!(sum > 0.0)) cfFatal(std::string("pvt: ") + who + " needs a positive fraction sum");
    std::vector<scalar> x(xin.size());
    for (std::size_t i = 0; i < xin.size(); ++i) x[i] = xin[i] / sum;
    return x;
}

void checkSquare(const std::vector<std::vector<scalar>>& m, std::size_t n,
                 const char* who)
{
    if (m.size() != n)
        cfFatal(std::string("pvt: ") + who + " parameter matrix size mismatch");
    for (const auto& row : m)
        if (row.size() != n)
            cfFatal(std::string("pvt: ") + who + " parameter matrix must be square");
}

void finish(ActivityResult& res, const std::vector<scalar>& x)
{
    res.gamma.resize(res.lnGamma.size());
    res.gE_RT = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        res.lnGamma[i] = res.lnGammaC[i] + res.lnGammaR[i];
        res.gamma[i] = std::exp(res.lnGamma[i]);
        res.gE_RT += x[i] * res.lnGamma[i];
    }
}

} // namespace

ActivityResult nrtlActivity(const NrtlParams& m, const std::vector<scalar>& xin,
                            scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: nrtl temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "nrtl");
    const std::size_t n = x.size();
    checkSquare(m.a, n, "nrtl tau a");
    checkSquare(m.b, n, "nrtl tau b");
    checkSquare(m.alpha, n, "nrtl alpha");

    std::vector<std::vector<scalar>> tau(n, std::vector<scalar>(n, 0.0));
    std::vector<std::vector<scalar>> g(n, std::vector<scalar>(n, 1.0));
    for (std::size_t i = 0; i < n; ++i)
    {
        tau[i][i] = 0.0;
        g[i][i] = 1.0;
        for (std::size_t j = 0; j < n; ++j)
        {
            if (i == j) continue;
            tau[i][j] = m.a[i][j] + m.b[i][j] / T;
            g[i][j] = std::exp(-m.alpha[i][j] * tau[i][j]);
        }
    }

    // S_j = sum_k xk G_kj ; C_j = sum_m xm tau_mj G_mj / S_j
    std::vector<scalar> s(n, 0.0), c(n, 0.0);
    for (std::size_t j = 0; j < n; ++j)
    {
        for (std::size_t k = 0; k < n; ++k) s[j] += x[k] * g[k][j];
        if (!(s[j] > 0.0)) cfFatal("pvt: nrtl denominator must be positive");
        for (std::size_t k = 0; k < n; ++k)
            c[j] += x[k] * tau[k][j] * g[k][j];
        c[j] /= s[j];
    }

    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        scalar t1 = 0.0, t2 = 0.0;
        for (std::size_t j = 0; j < n; ++j)
        {
            t1 += x[j] * tau[j][i] * g[j][i] / s[i];
            t2 += x[j] * g[i][j] / s[j] * (tau[i][j] - c[j]);
        }
        res.lnGammaR[i] = t1 + t2;
    }
    finish(res, x);
    return res;
}

ActivityResult uniquacActivity(const UniquacParams& m,
                               const std::vector<scalar>& xin, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: uniquac temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "uniquac");
    const std::size_t n = x.size();
    if (m.r.size() != n || m.q.size() != n)
        cfFatal("pvt: uniquac r/q size mismatch");
    checkSquare(m.u, n, "uniquac tau u");
    for (std::size_t i = 0; i < n; ++i)
        if (!(m.r[i] > 0.0) || !(m.q[i] > 0.0))
            cfFatal("pvt: uniquac r and q must be positive");

    scalar sumRX = 0.0, sumQX = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        sumRX += x[i] * m.r[i];
        sumQX += x[i] * m.q[i];
    }
    if (!(sumRX > 0.0) || !(sumQX > 0.0))
        cfFatal("pvt: uniquac mixture r/q sums must be positive");

    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);

    // Stavermann-Guggenheim combinatorial, z = 10.
    std::vector<scalar> l(n), phiOverX(n), thetaOverPhi(n), theta(n);
    scalar sumXL = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        l[i] = 5.0 * (m.r[i] - m.q[i]) - (m.r[i] - 1.0);
        phiOverX[i] = m.r[i] / sumRX;      // Phi_i / x_i, finite at x_i = 0
        thetaOverPhi[i] = (m.q[i] / sumQX) / phiOverX[i];
        theta[i] = m.q[i] * x[i] / sumQX;
        sumXL += x[i] * l[i];
    }
    for (std::size_t i = 0; i < n; ++i)
        res.lnGammaC[i] = std::log(phiOverX[i])
                        + 5.0 * m.q[i] * std::log(thetaOverPhi[i])
                        + l[i] - phiOverX[i] * sumXL;

    // Residual: tau_ij = exp(-u_ij / T), tau_ii = 1.
    std::vector<std::vector<scalar>> tau(n, std::vector<scalar>(n, 1.0));
    std::vector<scalar> s(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
        {
            if (i == j) continue;
            tau[i][j] = std::exp(-m.u[i][j] / T);
        }
    for (std::size_t j = 0; j < n; ++j)
    {
        for (std::size_t k = 0; k < n; ++k) s[j] += theta[k] * tau[k][j];
        if (!(s[j] > 0.0)) cfFatal("pvt: uniquac residual denominator must be positive");
    }
    for (std::size_t i = 0; i < n; ++i)
    {
        scalar sum2 = 0.0;
        for (std::size_t j = 0; j < n; ++j) sum2 += theta[j] * tau[i][j] / s[j];
        res.lnGammaR[i] = m.q[i] * (1.0 - std::log(s[i]) - sum2);
    }
    finish(res, x);
    return res;
}

ActivityResult wilsonActivity(const WilsonParams& m,
                              const std::vector<scalar>& xin, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: wilson temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "wilson");
    const std::size_t n = x.size();
    if (m.v.size() != n) cfFatal("pvt: wilson molarVolumes size mismatch");
    checkSquare(m.w, n, "wilson tau w");
    for (std::size_t i = 0; i < n; ++i)
        if (!(m.v[i] > 0.0)) cfFatal("pvt: wilson molar volumes must be positive");

    std::vector<std::vector<scalar>> lam(n, std::vector<scalar>(n, 1.0));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
        {
            if (i == j) continue;
            lam[i][j] = m.v[j] / m.v[i] * std::exp(-m.w[i][j] / T);
        }

    // s[k] = sum_j xj Lam_kj (row k); ln g_i = 1 - ln s_i
    //                          - sum_k xk Lam_ki / s_k
    std::vector<scalar> s(n, 0.0);
    for (std::size_t k = 0; k < n; ++k)
    {
        for (std::size_t j = 0; j < n; ++j) s[k] += x[j] * lam[k][j];
        if (!(s[k] > 0.0)) cfFatal("pvt: wilson denominator must be positive");
    }

    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        scalar sum2 = 0.0;
        for (std::size_t k = 0; k < n; ++k) sum2 += x[k] * lam[k][i] / s[k];
        res.lnGammaR[i] = 1.0 - std::log(s[i]) - sum2;
    }
    finish(res, x);
    return res;
}

namespace
{

/// Read a { row { col value; } } block into an n x n matrix. Values are a
/// scalar or a two-number (a b) list; `ab` selects which matrix each half
/// lands in (b may be null, in which case a list is refused).
void loadPairBlock(const Dictionary& bd, const std::map<std::string, std::size_t>& idx,
                   std::vector<std::vector<scalar>>& a,
                   std::vector<std::vector<scalar>>* b, const char* who)
{
    for (const std::string& ri : bd.keys())
    {
        if (idx.count(ri) == 0)
            cfFatal(std::string("pvt: ") + who + " row '" + ri
                    + "' is not a declared component");
        const Dictionary::Node& node = bd.find(ri);
        if (node.kind != Dictionary::Kind::block)
            cfFatal(std::string("pvt: ") + who + " row '" + ri + "' must be a block");
        const Dictionary& row = *node.block;
        for (const std::string& cj : row.keys())
        {
            if (idx.count(cj) == 0)
                cfFatal(std::string("pvt: ") + who + " column '" + cj
                        + "' is not a declared component");
            const Dictionary::Node& v = row.find(cj);
            const std::size_t i = idx.at(ri), j = idx.at(cj);
            if (v.kind == Dictionary::Kind::scalar)
            {
                a[i][j] = v.scalar;
            }
            else if (v.kind == Dictionary::Kind::list)
            {
                if (!b || v.numbers.size() != 2)
                    cfFatal(std::string("pvt: ") + who + " '" + ri + "/" + cj
                            + "' must be a number or an (a b) list");
                a[i][j] = v.numbers[0];
                (*b)[i][j] = v.numbers[1];
            }
            else
            {
                cfFatal(std::string("pvt: ") + who + " '" + ri + "/" + cj
                        + "' must be a number or an (a b) list");
            }
        }
    }
}

} // namespace

ActivityModels loadActivityModels(const Dictionary& ad, const Mixture& mix)
{
    ActivityModels am;
    const std::size_t n = mix.size();
    std::map<std::string, std::size_t> idx;
    for (std::size_t i = 0; i < n; ++i) idx[mix.components()[i].name] = i;

    if (ad.has("nrtl"))
    {
        am.hasNrtl = true;
        const Dictionary& nd = ad.getDict("nrtl");
        am.nrtl.a.assign(n, std::vector<scalar>(n, 0.0));
        am.nrtl.b.assign(n, std::vector<scalar>(n, 0.0));
        am.nrtl.alpha.assign(n, std::vector<scalar>(n, 0.3));
        if (nd.has("tau"))
            loadPairBlock(nd.getDict("tau"), idx, am.nrtl.a, &am.nrtl.b, "nrtl tau");
        if (nd.has("alpha"))
        {
            std::vector<std::vector<scalar>> decl(
                n, std::vector<scalar>(n, 0.0));
            std::vector<std::vector<bool>> set(n, std::vector<bool>(n, false));
            const Dictionary& abd = nd.getDict("alpha");
            loadPairBlock(abd, idx, decl, nullptr, "nrtl alpha");
            // loadPairBlock validated the shapes; record which pairs were
            // declared so the default 0.3 only fills the untouched ones.
            for (const std::string& ri : abd.keys())
            {
                const Dictionary& row = *abd.find(ri).block;
                for (const std::string& cj : row.keys())
                    set[idx.at(ri)][idx.at(cj)] = true;
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                {
                    if (!set[i][j]) continue;
                    if (set[j][i] && decl[i][j] != decl[j][i])
                        cfFatal("pvt: nrtl alpha must be symmetric");
                    am.nrtl.alpha[i][j] = decl[i][j];
                }
            // enforce the symmetry on the undirected pairs
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = i + 1; j < n; ++j)
                    if (set[i][j] || set[j][i])
                        am.nrtl.alpha[i][j] = am.nrtl.alpha[j][i] =
                            set[i][j] ? decl[i][j] : decl[j][i];
                }
    }

    if (ad.has("uniquac"))
    {
        am.hasUniquac = true;
        const Dictionary& ud = ad.getDict("uniquac");
        am.uniquac.r = ud.getScalarList("r");
        am.uniquac.q = ud.getScalarList("q");
        if (am.uniquac.r.size() != n || am.uniquac.q.size() != n)
            cfFatal("pvt: uniquac r/q need one value per component");
        am.uniquac.u.assign(n, std::vector<scalar>(n, 0.0));
        if (ud.has("tau"))
            loadPairBlock(ud.getDict("tau"), idx, am.uniquac.u, nullptr,
                          "uniquac tau");
    }

    if (ad.has("wilson"))
    {
        am.hasWilson = true;
        const Dictionary& wd = ad.getDict("wilson");
        am.wilson.v = wd.getScalarList("molarVolumes");
        if (am.wilson.v.size() != n)
            cfFatal("pvt: wilson molarVolumes need one value per component");
        am.wilson.w.assign(n, std::vector<scalar>(n, 0.0));
        if (wd.has("tau"))
            loadPairBlock(wd.getDict("tau"), idx, am.wilson.w, nullptr,
                          "wilson tau");
    }

    if (!am.hasNrtl && !am.hasUniquac && !am.hasWilson)
        cfFatal("pvt: activityModels needs at least one of nrtl/uniquac/wilson");
    return am;
}

} // namespace cf::pvt
