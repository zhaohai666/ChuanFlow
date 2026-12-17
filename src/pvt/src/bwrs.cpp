#include <algorithm>
#include <cmath>
#include <map>

#include "cf/common/Error.h"
#include "cf/pvt/Bwrs.h"

namespace cf::pvt
{

namespace
{

// Kernel unit system: p kPa, rho kmol/m3, T K, Ru kPa m3/(kmol K). The
// numeric value equals kGasConstant because 1 J/mol == 1 kPa m3/kmol.
constexpr scalar kRuKmol = 8.314462618;

// Imperial -> kernel SI conversion of the Starling (1973) table rows:
//   ft3/lbmol -> m3/kmol : 0.028316846592 / 0.45359237
//   psi -> kPa           : 6.894757293
//   degR interval -> K   : 1.8 (degR = 5/9 K as a temperature interval)
constexpr scalar kV = 0.028316846592 / 0.45359237;
constexpr scalar kP = 6.894757293;
constexpr scalar kT = 1.8;

struct ImperialRow
{
    scalar Bo, Ao, Co, gamma, b, a, alpha, c, Do, d, Eo;
};

// Starling (1973) table, verbatim imperial numbers in the source order
// Bo, Ao, Co, gamma, b, a, alpha, c, Do, d, Eo.
BwrsCoeffs convertRow(const ImperialRow& r)
{
    BwrsCoeffs k;
    const scalar v2 = kV * kV;
    const scalar v3 = v2 * kV;
    k.B0 = r.Bo * kV;
    k.A0 = r.Ao * kP * v2;
    k.C0 = r.Co * kP * v2 / (kT * kT);
    k.D0 = r.Do * kP * v2 / (kT * kT * kT);
    k.E0 = r.Eo * kP * v2 / (kT * kT * kT * kT);
    k.b = r.b * v2;
    k.a = r.a * kP * v3;
    k.c = r.c * kP * v3 / (kT * kT);
    k.d = r.d * kP * v3 / kT;
    k.alpha = r.alpha * v3;
    k.gamma = r.gamma * v2;
    k.declared = true;
    return k;
}

void bwrsCheckCoeffs(const BwrsCoeffs& k)
{
    if (!std::isfinite(k.B0) || !std::isfinite(k.A0) || !std::isfinite(k.C0)
        || !std::isfinite(k.D0) || !std::isfinite(k.E0)
        || !std::isfinite(k.b) || !std::isfinite(k.a) || !std::isfinite(k.c)
        || !std::isfinite(k.d) || !std::isfinite(k.alpha)
        || !std::isfinite(k.gamma))
        cfFatal("pvt: bwrs coefficients must be finite");
}

} // namespace

BwrsCoeffs bwrsCoefficients(const Component& comp, bool& found)
{
    // Six rows transcribed from Starling's 1973 table (pychemqt lib/EoS/
    // BWRS.py, ids 2/3/4/6/46/49): methane, ethane, propane, n-butane,
    // nitrogen, carbon dioxide. Every value stays in the original imperial
    // unit system until convertRow() applies the documented factors.
    static const std::map<std::string, ImperialRow> table = {
        // methane
        {"methane", {0.723251, 7520.29, 2.71092e8, 1.48640, 0.925404,
                     2574.89, 0.468828, 4.37222e8, 1.07737e10, 4.74891e4,
                     3.01122e10}},
        // ethane
        {"ethane", {0.826059, 13439.3, 29.5195e8, 2.99656, 3.11206,
                    22404.5, 0.909681, 68.1826e8, 25.747e10, 70.2189e4,
                    1468.19e10}},
        // propane
        {"propane", {0.964762, 18634.7, 79.6178e8, 4.56182, 5.46248,
                     40066.4, 2.01402, 274.461e8, 45.3708e10, 1505.20e4,
                     2560.53e10}},
        // n-butane
        {"nButane", {1.56588, 32544.7, 137.436e8, 7.54122, 9.14066, 71181.8,
                     4.00985, 700.044e8, 33.3159e10, 3642.38e4, 230.902e10}},
        // nitrogen
        {"nitrogen", {0.677022, 4185.05, 1.37936e8, 1.10011, 0.833470,
                      1404.59, 0.302696, 0.844317e8, 1.95183e10, 3.11894e4,
                      121.648e10}},
        // carbon dioxide
        {"carbonDioxide", {0.394117, 6592.03, 29.5902e8, 1.64916, 0.97443,
                           5632.85, 0.395525, 27.4668e8, 40.9151e10,
                           5.99297e4, 1.02898e10}},
    };
    const auto it = table.find(comp.name);
    found = it != table.end();
    return found ? convertRow(it->second) : BwrsCoeffs{};
}

BwrsCoeffs bwrsMix(const std::vector<BwrsCoeffs>& pure,
                   const std::vector<scalar>& x,
                   const std::vector<std::vector<scalar>>& kij)
{
    const std::size_t n = pure.size();
    if (n == 0) cfFatal("pvt: bwrs mix needs at least one component");
    if (x.size() != n)
        cfFatal("pvt: bwrs mix composition size does not match the coefficient rows");
    if (!kij.empty() && (kij.size() != n))
        cfFatal("pvt: bwrs kij matrix size does not match the composition");

    scalar sum = 0.0;
    for (const scalar xi : x)
    {
        if (!std::isfinite(xi) || xi < 0.0)
            cfFatal("pvt: bwrs mix mole fractions must be finite and non-negative");
        sum += xi;
    }
    if (std::abs(sum - 1.0) > 1e-9)
        cfFatal("pvt: bwrs mix mole fractions must sum to 1");
    for (const BwrsCoeffs& k : pure)
    {
        bwrsCheckCoeffs(k);
        if (k.A0 < 0.0 || k.C0 < 0.0 || k.D0 < 0.0 || k.E0 < 0.0 || k.gamma < 0.0)
            cfFatal("pvt: bwrs pure coefficients A0, C0, D0, E0 and gamma"
                    " must be non-negative");
    }
    if (!kij.empty())
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            if (kij[i].size() != n)
                cfFatal("pvt: bwrs kij matrix must be square");
            for (std::size_t j = 0; j < n; ++j)
            {
                const scalar v = kij[i][j];
                if (!std::isfinite(v))
                    cfFatal("pvt: bwrs kij values must be finite");
                if (std::abs(v - kij[j][i]) > 1e-12)
                    cfFatal("pvt: bwrs kij matrix must be symmetric");
                if (i == j && v != 0.0)
                    cfFatal("pvt: bwrs kij diagonal must be zero");
                if (!(v > -1.0 && v < 1.0))
                    cfFatal("pvt: bwrs kij must lie strictly between -1 and 1");
            }
        }
    }

    BwrsCoeffs m;
    m.declared = true;
    m.B0 = 0.0;
    for (std::size_t i = 0; i < n; ++i) m.B0 += x[i] * pure[i].B0;

    scalar A0 = 0.0, C0 = 0.0, D0 = 0.0, E0 = 0.0;
    scalar a3 = 0.0, b3 = 0.0, c3 = 0.0, d3 = 0.0, alpha3 = 0.0;
    scalar g2 = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        a3 += x[i] * std::cbrt(pure[i].a);
        b3 += x[i] * std::cbrt(pure[i].b);
        c3 += x[i] * std::cbrt(pure[i].c);
        d3 += x[i] * std::cbrt(pure[i].d);
        alpha3 += x[i] * std::cbrt(pure[i].alpha);
        g2 += x[i] * std::sqrt(pure[i].gamma);
        for (std::size_t j = 0; j < n; ++j)
        {
            const scalar k = kij.empty() ? 0.0 : kij[i][j];
            const scalar w = x[i] * x[j];
            const scalar base = 1.0 - k;
            A0 += w * std::sqrt(pure[i].A0 * pure[j].A0) * base;
            const scalar base3 = base * base * base;
            C0 += w * std::sqrt(pure[i].C0 * pure[j].C0) * base3;
            D0 += w * std::sqrt(pure[i].D0 * pure[j].D0) * base3 * base;
            E0 += w * std::sqrt(pure[i].E0 * pure[j].E0) * base3 * base * base;
        }
    }
    m.A0 = A0; m.C0 = C0; m.D0 = D0; m.E0 = E0;
    m.a = a3 * a3 * a3;
    m.b = b3 * b3 * b3;
    m.c = c3 * c3 * c3;
    m.d = d3 * d3 * d3;
    m.alpha = alpha3 * alpha3 * alpha3;
    m.gamma = g2 * g2;
    return m;
}

scalar bwrsPressure(const BwrsCoeffs& k, scalar T, scalar rho)
{
    if (!(T > 0.0)) cfFatal("pvt: bwrs temperature must be positive");
    if (!(rho > 0.0)) cfFatal("pvt: bwrs density must be positive");
    bwrsCheckCoeffs(k);

    const scalar t2 = T * T;
    const scalar t3 = t2 * T;
    const scalar t4 = t3 * T;
    const scalar r2 = rho * rho;
    const scalar r3 = r2 * rho;
    return kRuKmol * T * rho
         + (k.B0 * kRuKmol * T - k.A0 - k.C0 / t2 + k.D0 / t3 - k.E0 / t4) * r2
         + (k.b * kRuKmol * T - k.a - k.d / T) * r3
         + k.alpha * (k.a + k.d / T) * r3 * r3
         + (k.c * r3 / t2) * (1.0 + k.gamma * r2)
             * std::exp(-k.gamma * r2);
}

BwrsState bwrsDensitySolve(const BwrsCoeffs& k, scalar T, scalar pKPa,
                           int maxIter)
{
    if (!(T > 0.0)) cfFatal("pvt: bwrs temperature must be positive");
    if (!(pKPa > 0.0)) cfFatal("pvt: bwrs pressure must be positive");
    if (maxIter <= 0) cfFatal("pvt: bwrs maxIter must be positive");
    bwrsCheckCoeffs(k);

    BwrsState s;
    scalar rho = pKPa / (kRuKmol * T); // ideal-gas start
    scalar res = bwrsPressure(k, T, rho) - pKPa;
    int iter = 0;
    for (; iter < maxIter && std::abs(res) > 1e-10; ++iter)
    {
        const scalar h = 1e-6 * rho;
        const scalar slope = (bwrsPressure(k, T, rho + h)
                            - bwrsPressure(k, T, rho - h)) / (2.0 * h);
        if (!std::isfinite(slope) || slope == 0.0) break;
        const scalar step = -res / slope;
        bool accepted = false;
        scalar rhoNew = rho;
        scalar resNew = res;
        scalar lambda = 1.0;
        for (int ls = 0; ls < 40; ++ls)
        {
            rhoNew = std::max(rho + lambda * step, 1e-9);
            resNew = bwrsPressure(k, T, rhoNew) - pKPa;
            if (std::abs(resNew) < std::abs(res))
            {
                accepted = true;
                break;
            }
            lambda *= 0.5;
        }
        if (!accepted) break;
        rho = rhoNew;
        res = resNew;
    }
    s.rho = rho;
    s.Z = pKPa / (kRuKmol * T * rho);
    s.residual = res;
    s.iterations = iter;
    s.converged = std::abs(res) <= 1e-10;
    return s;
}

} // namespace cf::pvt
