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

ActivityResult floryHugginsActivity(const FloryHugginsParams& m,
                                    const std::vector<scalar>& xin, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: floryHuggins temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "floryHuggins");
    const std::size_t n = x.size();
    if (m.r.size() != n) cfFatal("pvt: floryHuggins r size mismatch");
    checkSquare(m.chiA, n, "floryHuggins chi a");
    checkSquare(m.chiB, n, "floryHuggins chi b");
    for (std::size_t i = 0; i < n; ++i)
        if (!(m.r[i] > 0.0)) cfFatal("pvt: floryHuggins r must be positive");

    scalar sumRX = 0.0;
    for (std::size_t i = 0; i < n; ++i) sumRX += x[i] * m.r[i];
    if (!(sumRX > 0.0)) cfFatal("pvt: floryHuggins mixture r sum must be positive");

    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);

    std::vector<scalar> phi(n), phiOverX(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        phi[i] = m.r[i] * x[i] / sumRX;
        phiOverX[i] = m.r[i] / sumRX; // finite at x_i = 0
        res.lnGammaC[i] = std::log(phiOverX[i]) + 1.0 - phiOverX[i];
    }
    for (std::size_t i = 0; i < n; ++i)
    {
        scalar sum = 0.0;
        for (std::size_t j = 0; j < n; ++j)
        {
            if (i == j) continue;
            sum += (m.chiA[i][j] + m.chiB[i][j] / T) * phi[j];
        }
        res.lnGammaR[i] = m.r[i] * (1.0 - phi[i]) * sum;
    }
    finish(res, x);
    return res;
}

ActivityResult regularActivity(const RegularSolutionParams& m,
                               const std::vector<scalar>& xin, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: regular temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "regular");
    const std::size_t n = x.size();
    if (m.v.size() != n || m.delta.size() != n)
        cfFatal("pvt: regular molarVolumes/delta size mismatch");
    const scalar RT = kGasConstant * T;
    for (std::size_t i = 0; i < n; ++i)
        if (!(m.v[i] > 0.0) || !std::isfinite(m.delta[i]))
            cfFatal("pvt: regular needs positive molar volumes and finite delta");

    scalar sumVX = 0.0;
    for (std::size_t i = 0; i < n; ++i) sumVX += x[i] * m.v[i];
    if (!(sumVX > 0.0)) cfFatal("pvt: regular mixture volume sum must be positive");

    scalar deltaBar = 0.0;
    std::vector<scalar> phi(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        phi[i] = m.v[i] * x[i] / sumVX;
        deltaBar += phi[i] * m.delta[i];
    }
    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar d = m.delta[i] - deltaBar;
        res.lnGammaR[i] = m.v[i] * d * d / RT;
    }
    finish(res, x);
    return res;
}

ActivityResult freeVolumeActivity(const FreeVolumeParams& m,
                                  const std::vector<scalar>& xin, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: freeVolume temperature must be positive");
    const std::vector<scalar> x = normaliseX(xin, "freeVolume");
    const std::size_t n = x.size();
    if (m.v.size() != n || m.vStar.size() != n)
        cfFatal("pvt: freeVolume molarVolumes/coreVolumes size mismatch");
    for (std::size_t i = 0; i < n; ++i)
    {
        if (!(m.v[i] > 0.0) || !(m.vStar[i] > 0.0))
            cfFatal("pvt: freeVolume volumes must be positive");
        if (!(m.v[i] > m.vStar[i]))
            cfFatal("pvt: freeVolume needs coreVolumes strictly below the"
                    " molar volumes (positive free volume)");
    }

    ActivityResult res;
    res.lnGammaC.assign(n, 0.0);
    res.lnGammaR.assign(n, 0.0);
    res.lnGamma.assign(n, 0.0);

    if (m.configArm)
    {
        // Flory-Huggins combinatorial on the declared hard-core volumes.
        scalar sumSX = 0.0;
        for (std::size_t i = 0; i < n; ++i) sumSX += x[i] * m.vStar[i];
        if (!(sumSX > 0.0)) cfFatal("pvt: freeVolume core-volume sum must be positive");
        for (std::size_t i = 0; i < n; ++i)
        {
            const scalar t = m.vStar[i] / sumSX; // Phi*_i / x_i
            res.lnGammaC[i] = std::log(t) + 1.0 - t;
        }
    }
    // Elbro free-volume combinatorial on the declared free volumes V - V*.
    std::vector<scalar> vf(n);
    scalar sumVX = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        vf[i] = m.v[i] - m.vStar[i];
        sumVX += x[i] * vf[i];
    }
    if (!(sumVX > 0.0)) cfFatal("pvt: freeVolume free-volume sum must be positive");
    for (std::size_t i = 0; i < n; ++i)
    {
        const scalar t = vf[i] / sumVX; // PhiFV_i / x_i
        res.lnGammaR[i] = std::log(t) + 1.0 - t;
    }
    finish(res, x);
    return res;
}

ElectrolyteResult electrolyteActivity(const ElectrolyteParams& m,
                                      const std::vector<scalar>& molal, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: electrolyte temperature must be positive");
    const std::size_t ns = m.names.size();
    if (molal.size() != ns) cfFatal("pvt: electrolyte molality size mismatch");
    if (!(m.epsilon > 0.0) || !(m.rhoWater > 0.0))
        cfFatal("pvt: electrolyte needs a positive solvent permittivity and density");
    const bool born = m.epsilonRef > 0.0;
    if (born)
        for (std::size_t i = 0; i < ns; ++i)
            if (!(m.radius[i] > 0.0))
                cfFatal("pvt: electrolyte Born arm needs positive ionic radii");

    // SI constants (CODATA 2018; e, N_A, k_B are exact by definition).
    constexpr double e = 1.602176634e-19;
    constexpr double NA = 6.02214076e23;
    constexpr double kB = 1.380649e-23;
    constexpr double eps0 = 8.8541878128e-12;
    constexpr double angstrom = 1.0e-10;

    scalar ionicStrength = 0.0;
    for (std::size_t i = 0; i < ns; ++i)
    {
        if (!(molal[i] >= 0.0) || !std::isfinite(molal[i]))
            cfFatal("pvt: electrolyte molalities must be non-negative and finite");
        ionicStrength += 0.5 * molal[i] * m.z[i] * m.z[i];
    }
    const scalar sqI = std::sqrt(ionicStrength);
    const scalar kT = kB * T;
    const scalar A = std::sqrt(2.0 * M_PI * NA * m.rhoWater)
                   * std::pow(e * e / (4.0 * M_PI * kT * eps0 * m.epsilon), 1.5);
    const scalar B = std::sqrt(2.0 * NA * e * e * m.rhoWater
                               / (kT * eps0 * m.epsilon));

    ElectrolyteResult res;
    res.ionicStrength = ionicStrength;
    res.A = A;
    res.B = B;
    res.lnGammaDH.assign(ns, 0.0);
    res.lnGammaBorn.assign(ns, 0.0);
    res.lnGamma.assign(ns, 0.0);
    res.gamma.assign(ns, 1.0);
    // ln gBorn_i = e^2/(4 pi k_B T eps_0) * z_i^2/(2 r_i) * (1/eps - 1/eps_ref),
    // r_i in metres (declared in Angstrom).
    const scalar bornPref = born
                          ? e * e / (8.0 * M_PI * kT * eps0)
                              * (1.0 / m.epsilon - 1.0 / m.epsilonRef) / angstrom
                          : 0.0;
    for (std::size_t i = 0; i < ns; ++i)
    {
        const scalar d = m.dist[i] * angstrom;
        res.lnGammaDH[i] = -A * m.z[i] * m.z[i] * sqI / (1.0 + B * d * sqI);
        if (born && m.z[i] != 0.0)
            res.lnGammaBorn[i] = bornPref * m.z[i] * m.z[i] / m.radius[i];
        res.lnGamma[i] = res.lnGammaDH[i] + res.lnGammaBorn[i];
        res.gamma[i] = std::exp(res.lnGamma[i]);
    }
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

    if (ad.has("floryHuggins"))
    {
        am.hasFloryHuggins = true;
        const Dictionary& fd = ad.getDict("floryHuggins");
        am.floryHuggins.r = fd.getScalarList("r");
        if (am.floryHuggins.r.size() != n)
            cfFatal("pvt: floryHuggins r needs one value per component");
        am.floryHuggins.chiA.assign(n, std::vector<scalar>(n, 0.0));
        am.floryHuggins.chiB.assign(n, std::vector<scalar>(n, 0.0));
        if (fd.has("chi"))
        {
            const Dictionary& cd = fd.getDict("chi");
            std::vector<std::vector<scalar>> aDecl(
                n, std::vector<scalar>(n, 0.0));
            std::vector<std::vector<scalar>> bDecl(
                n, std::vector<scalar>(n, 0.0));
            std::vector<std::vector<bool>> set(n, std::vector<bool>(n, false));
            loadPairBlock(cd, idx, aDecl, &bDecl, "floryHuggins chi");
            for (const std::string& ri : cd.keys())
            {
                const Dictionary& row = *cd.find(ri).block;
                for (const std::string& cj : row.keys())
                    set[idx.at(ri)][idx.at(cj)] = true;
            }
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                {
                    if (set[i][j] && set[j][i]
                        && (aDecl[i][j] != aDecl[j][i] || bDecl[i][j] != bDecl[j][i]))
                        cfFatal("pvt: floryHuggins chi must be symmetric");
                    if (set[i][j] || set[j][i])
                    {
                        am.floryHuggins.chiA[i][j] = set[i][j] ? aDecl[i][j] : aDecl[j][i];
                        am.floryHuggins.chiB[i][j] = set[i][j] ? bDecl[i][j] : bDecl[j][i];
                    }
                }
        }
    }

    if (ad.has("regular"))
    {
        am.hasRegular = true;
        const Dictionary& rd = ad.getDict("regular");
        am.regular.v = rd.getScalarList("molarVolumes");
        am.regular.delta = rd.getScalarList("delta");
        if (am.regular.v.size() != n || am.regular.delta.size() != n)
            cfFatal("pvt: regular molarVolumes/delta need one value per component");
    }

    const auto loadFv = [&](const char* key, FreeVolumeParams& fv)
    {
        const Dictionary& fd = ad.getDict(key);
        fv.v = fd.getScalarList("molarVolumes");
        fv.vStar = fd.getScalarList("coreVolumes");
        if (fv.v.size() != n || fv.vStar.size() != n)
            cfFatal(std::string("pvt: ") + key
                    + " molarVolumes/coreVolumes need one value per component");
    };
    if (ad.has("floryFv"))
    {
        am.hasFloryFv = true;
        am.floryFv.configArm = true;
        loadFv("floryFv", am.floryFv);
    }
    if (ad.has("entropicFv"))
    {
        am.hasEntropicFv = true;
        am.entropicFv.configArm = false;
        loadFv("entropicFv", am.entropicFv);
    }

    if (ad.has("electrolyte"))
    {
        am.hasElectrolyte = true;
        const Dictionary& ed = ad.getDict("electrolyte");
        const Dictionary& sd = ed.getDict("solvent");
        am.electrolyte.epsilon = sd.getScalar("epsilon");
        am.electrolyte.rhoWater = sd.getScalar("rhoKgM3");
        am.electrolyte.epsilonRef
            = ed.has("referenceEpsilon") ? ed.getScalar("referenceEpsilon") : 0.0;
        if (!ed.has("species")) cfFatal("pvt: electrolyte needs a species { } block");
        const Dictionary& spd = ed.getDict("species");
        std::map<std::string, std::size_t> spIdx;
        for (const std::string& nm : spd.keys())
        {
            const Dictionary::Node& node = spd.find(nm);
            if (node.kind != Dictionary::Kind::block)
                cfFatal("pvt: electrolyte species '" + nm + "' must be a block");
            const Dictionary& s = *node.block;
            spIdx[nm] = am.electrolyte.names.size();
            am.electrolyte.names.push_back(nm);
            am.electrolyte.z.push_back(s.getScalar("charge"));
            am.electrolyte.radius.push_back(
                s.has("radius") ? s.getScalar("radius") : 0.0);
            am.electrolyte.dist.push_back(
                s.has("distance") ? s.getScalar("distance") : 0.0);
        }
        if (am.electrolyte.names.empty())
            cfFatal("pvt: electrolyte species block is empty");
        const std::size_t ns = am.electrolyte.names.size();
        for (std::size_t i = 0; i < ns; ++i)
        {
            if (!std::isfinite(am.electrolyte.z[i]))
                cfFatal("pvt: electrolyte charge must be finite");
            if (!(am.electrolyte.dist[i] >= 0.0))
                cfFatal("pvt: electrolyte distance of closest approach must be"
                        " non-negative");
            if (am.electrolyte.epsilonRef > 0.0
                && !(am.electrolyte.radius[i] > 0.0))
                cfFatal("pvt: electrolyte Born arm needs a positive radius for"
                        " species '" + am.electrolyte.names[i] + "'");
        }
        if (!ed.has("states")) cfFatal("pvt: electrolyte needs a states { } block");
        const Dictionary& std_ = ed.getDict("states");
        for (const std::string& st : std_.keys())
        {
            const Dictionary::Node& node = std_.find(st);
            if (node.kind != Dictionary::Kind::block)
                cfFatal("pvt: electrolyte state '" + st + "' must be a block");
            const Dictionary& row = *node.block;
            std::vector<scalar> m(ns, 0.0);
            for (const std::string& key : row.keys())
            {
                if (spIdx.count(key) == 0)
                    cfFatal("pvt: electrolyte state '" + st + "' uses undeclared"
                            " species '" + key + "'");
                m[spIdx[key]] = row.getScalar(key);
            }
            am.electrolyte.stateNames.push_back(st);
            am.electrolyte.molality.push_back(m);
        }
        if (am.electrolyte.stateNames.empty())
            cfFatal("pvt: electrolyte states block is empty");
    }

    if (!am.hasNrtl && !am.hasUniquac && !am.hasWilson && !am.hasFloryHuggins
        && !am.hasRegular && !am.hasFloryFv && !am.hasEntropicFv
        && !am.hasElectrolyte)
        cfFatal("pvt: activityModels needs at least one of nrtl/uniquac/wilson/"
                "floryHuggins/regular/floryFv/entropicFv/electrolyte");
    return am;
}

} // namespace cf::pvt
