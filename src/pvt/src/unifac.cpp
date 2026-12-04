#include <cmath>
#include <map>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/Unifac.h"

namespace cf::pvt
{

namespace
{

/// ln GAMMA_k for a subgroup composition X (group mole fractions, same
/// order as model.subgroups). Fredenslund et al. (1975) residual part:
///   ln GAMMA_k = Q_k [1 - ln(sum_m TH_m Psi_mk)
///                      - sum_m TH_m Psi_km / sum_n TH_n Psi_nm]
std::vector<scalar> groupLnGamma(const UnifacModel& m,
                                 const std::vector<scalar>& X, scalar T)
{
    const std::size_t ng = m.subgroups.size();
    scalar sumQX = 0.0;
    for (std::size_t k = 0; k < ng; ++k) sumQX += m.subgroups[k].Q * X[k];
    if (!(sumQX > 0.0)) cfFatal("pvt: unifac group area sum must be positive");

    std::vector<scalar> theta(ng);
    for (std::size_t k = 0; k < ng; ++k) theta[k] = m.subgroups[k].Q * X[k] / sumQX;

    // Psi between subgroups via their main groups.
    std::vector<std::vector<scalar>> psi(ng, std::vector<scalar>(ng, 0.0));
    for (std::size_t k = 0; k < ng; ++k)
        for (std::size_t n = 0; n < ng; ++n)
        {
            const int mk = m.subgroups[k].main, mn = m.subgroups[n].main;
            const scalar amn = m.a[mk][mn] + m.b[mk][mn] * T + m.c[mk][mn] * T * T;
            psi[k][n] = std::exp(-amn / T);
        }

    std::vector<scalar> out(ng, 0.0);
    for (std::size_t k = 0; k < ng; ++k)
    {
        scalar s1 = 0.0;
        for (std::size_t mm = 0; mm < ng; ++mm) s1 += theta[mm] * psi[mm][k];
        scalar s2 = 0.0;
        for (std::size_t mm = 0; mm < ng; ++mm)
        {
            scalar den = 0.0;
            for (std::size_t nn = 0; nn < ng; ++nn) den += theta[nn] * psi[nn][mm];
            s2 += theta[mm] * psi[k][mm] / den;
        }
        out[k] = m.subgroups[k].Q * (1.0 - std::log(s1) - s2);
    }
    return out;
}

} // namespace

UnifacResult unifacActivity(const UnifacModel& model,
                            const std::vector<scalar>& x, scalar T)
{
    if (!(T > 0.0)) cfFatal("pvt: unifac temperature must be positive");
    const std::size_t n = x.size();
    if (n != model.compGroups.size())
        cfFatal("pvt: unifac composition/component-group mismatch");
    for (std::size_t i = 0; i < n; ++i)
        if (!(x[i] >= 0.0) || !std::isfinite(x[i]))
            cfFatal("pvt: unifac mole fractions must be non-negative and finite");

    const std::size_t ng = model.subgroups.size();
    UnifacResult res;
    res.lnGammaC.resize(n);
    res.lnGammaR.resize(n);
    res.lnGamma.resize(n);
    res.gamma.resize(n);
    res.r.resize(n);
    res.q.resize(n);

    scalar sumR = 0.0, sumQ = 0.0, sumR34 = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        for (const auto& gs : model.compGroups[i])
        {
            res.r[i] += gs.second * model.subgroups[gs.first].R;
            res.q[i] += gs.second * model.subgroups[gs.first].Q;
        }
        sumR += x[i] * res.r[i];
        sumQ += x[i] * res.q[i];
        sumR34 += x[i] * std::pow(res.r[i], 0.75);
    }
    if (!(sumR > 0.0) || !(sumQ > 0.0))
        cfFatal("pvt: unifac mixture r/q sums must be positive");

    // --- combinatorial ---
    for (std::size_t i = 0; i < n; ++i)
    {
        if (model.dortmund || model.lyngby)
        {
            // Weidlich & Gmehling (1987): V' on r^(3/4), V on r, F on q.
            // Mod-UNIFAC (Lyngby) shares this arm; it differs from Dortmund
            // only in the fitted parameter tables, which the case declares.
            const scalar Vp = sumR34 > 0.0 ? std::pow(res.r[i], 0.75) / sumR34 : 0.0;
            if (Vp <= 0.0)
            {
                res.lnGammaC[i] = 0.0; // x_i = 0: the r^(3/4) term is inactive
                continue;
            }
            const scalar V = res.r[i] / sumR;
            const scalar F = res.q[i] / sumQ;
            const scalar vf = V / F;
            res.lnGammaC[i] = 1.0 - Vp + std::log(Vp) - 5.0 * res.q[i] * (1.0 - vf + std::log(vf));
        }
        else
        {
            const scalar phiOverX = res.r[i] / sumR;
            const scalar thetaOverPhi = (res.q[i] / sumQ) / phiOverX;
            const scalar li = 5.0 * (res.r[i] - res.q[i]) - (res.r[i] - 1.0);
            scalar sumXL = 0.0;
            for (std::size_t j = 0; j < n; ++j)
            {
                const scalar lj = 5.0 * (res.r[j] - res.q[j]) - (res.r[j] - 1.0);
                sumXL += x[j] * lj;
            }
            res.lnGammaC[i] = std::log(phiOverX) + 5.0 * res.q[i] * std::log(thetaOverPhi)
                            + li - phiOverX * sumXL;
        }
    }

    // --- residual: mixture group solution minus each pure-component one ---
    std::vector<scalar> Xmix(ng, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (const auto& gs : model.compGroups[i]) Xmix[gs.first] += x[i] * gs.second;
    const std::vector<scalar> lnGmix = groupLnGamma(model, Xmix, T);

    for (std::size_t i = 0; i < n; ++i)
    {
        std::vector<scalar> Xi(ng, 0.0);
        for (const auto& gs : model.compGroups[i]) Xi[gs.first] = gs.second;
        const std::vector<scalar> lnGi = groupLnGamma(model, Xi, T);
        res.lnGammaR[i] = 0.0;
        for (const auto& gs : model.compGroups[i])
            res.lnGammaR[i] += gs.second * (lnGmix[gs.first] - lnGi[gs.first]);
        res.lnGamma[i] = res.lnGammaC[i] + res.lnGammaR[i];
        res.gamma[i] = std::exp(res.lnGamma[i]);
    }

    res.gE_RT = 0.0;
    for (std::size_t i = 0; i < n; ++i) res.gE_RT += x[i] * res.lnGamma[i];
    return res;
}

UnifacModel loadUnifacModel(const Dictionary& ud, const Mixture& mix)
{
    UnifacModel m;
    const std::string modelWord = ud.getWordOr("model", "original");
    if (modelWord == "dortmund") m.dortmund = true;
    else if (modelWord == "lyngby") m.lyngby = true;
    else if (modelWord != "original")
        cfFatal("pvt: unifac model must be 'original', 'dortmund' or 'lyngby',"
                " got '"
                + modelWord + "'");

    if (!ud.has("groups")) cfFatal("pvt: unifac needs a groups { } block");
    const Dictionary& gd = ud.getDict("groups");
    std::map<std::string, int> subIndex;
    std::map<std::string, int> mainIndex;
    for (const std::string& key : gd.keys())
    {
        const Dictionary::Node& node = gd.find(key);
        if (node.kind != Dictionary::Kind::block)
            cfFatal("pvt: unifac group '" + key + "' must be a block of R/Q/main");
        const Dictionary& gb = *node.block;
        UnifacSubgroup sg;
        sg.name = key;
        sg.R = gb.getScalar("R");
        sg.Q = gb.getScalar("Q");
        const std::string mainName = gb.getWord("main");
        if (!(sg.R > 0.0)) cfFatal("pvt: unifac subgroup '" + key + "' needs R > 0");
        if (!(sg.Q > 0.0)) cfFatal("pvt: unifac subgroup '" + key + "' needs Q > 0");
        if (mainIndex.count(mainName) == 0)
        {
            mainIndex[mainName] = static_cast<int>(m.mainGroups.size());
            m.mainGroups.push_back(mainName);
        }
        sg.main = mainIndex[mainName];
        subIndex[key] = static_cast<int>(m.subgroups.size());
        m.subgroups.push_back(sg);
    }
    if (m.subgroups.empty()) cfFatal("pvt: unifac groups block is empty");

    const std::size_t nm = m.mainGroups.size();
    m.a.assign(nm, std::vector<scalar>(nm, 0.0));
    m.b.assign(nm, std::vector<scalar>(nm, 0.0));
    m.c.assign(nm, std::vector<scalar>(nm, 0.0));
    if (ud.has("interactions"))
    {
        const Dictionary& id = ud.getDict("interactions");
        for (const std::string& mi : id.keys())
        {
            if (mainIndex.count(mi) == 0)
                cfFatal("pvt: unifac interaction main group '" + mi
                        + "' is not declared in groups");
            const Dictionary::Node& nodeI = id.find(mi);
            if (nodeI.kind != Dictionary::Kind::block)
                cfFatal("pvt: unifac interaction row '" + mi + "' must be a block");
            const Dictionary& row = *nodeI.block;
            for (const std::string& mj : row.keys())
            {
                if (mainIndex.count(mj) == 0)
                    cfFatal("pvt: unifac interaction main group '" + mj
                            + "' is not declared in groups");
                const Dictionary::Node& v = row.find(mj);
                const int i = mainIndex[mi], j = mainIndex[mj];
                if (v.kind == Dictionary::Kind::scalar)
                {
                    m.a[i][j] = v.scalar;
                }
                else if (v.kind == Dictionary::Kind::list)
                {
                    if (v.numbers.size() != 3)
                        cfFatal("pvt: unifac interaction '" + mi + "/" + mj
                                + "' list must be (a b c)");
                    m.a[i][j] = v.numbers[0];
                    m.b[i][j] = v.numbers[1];
                    m.c[i][j] = v.numbers[2];
                }
                else
                {
                    cfFatal("pvt: unifac interaction '" + mi + "/" + mj
                            + "' must be a number or an (a b c) list");
                }
            }
        }
    }

    if (!ud.has("componentGroups"))
        cfFatal("pvt: unifac needs a componentGroups { } block");
    const Dictionary& cg = ud.getDict("componentGroups");
    m.compGroups.resize(mix.size());
    for (std::size_t i = 0; i < mix.size(); ++i)
    {
        const std::string& name = mix.components()[i].name;
        if (!cg.has(name))
            cfFatal("pvt: unifac componentGroups is missing component '" + name + "'");
        const Dictionary::Node& node = cg.find(name);
        if (node.kind != Dictionary::Kind::block)
            cfFatal("pvt: unifac componentGroups '" + name + "' must be a block");
        const Dictionary& row = *node.block;
        for (const std::string& sg : row.keys())
        {
            if (subIndex.count(sg) == 0)
                cfFatal("pvt: unifac component '" + name + "' uses undeclared"
                        " subgroup '" + sg + "'");
            const double count = row.getScalar(sg);
            if (!(count > 0.0))
                cfFatal("pvt: unifac subgroup count for '" + sg + "' in '" + name
                        + "' must be positive");
            m.compGroups[i].push_back({subIndex[sg], count});
        }
        if (m.compGroups[i].empty())
            cfFatal("pvt: unifac component '" + name + "' has no groups");
    }
    return m;
}

} // namespace cf::pvt
