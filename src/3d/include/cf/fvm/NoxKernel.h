// 5.662 (P1): the quasi-steady extended Zeldovich thermal-NO kernel, shared by
// the chflow-3d-nox point app (5.599) and the chflow-3d-combustion field
// post-pass. One published analytic formula, so a uniform-temperature
// combustion cell reproduces the point kernel character for character.
//
// Extended Zeldovich (O+N2->N+NO, N+O2->NO+O, N+OH->NO+H) with the N atom in
// quasi-steady state: lambda = k2[O2]+k3[OH], r1 = k1[O][N2], nSteady = r1/lambda,
// and the integrated NO over a residence time tEnd is
//   NO(tEnd) = NO0 + 2 r1 tEnd - nSteady (1 - exp(-lambda tEnd)).
// Rates are m3/(kmol s), concentrations kmol/m3, T in K. Header-only and
// dependency-free so both apps and the checker rebuild it from the same math.
#ifndef CF_FVM_NOX_KERNEL_H
#define CF_FVM_NOX_KERNEL_H

#include <cmath>

namespace cf
{
namespace nox
{

struct ZeldovichRates
{
    double k1 = 0, k2 = 0, k3 = 0;
    double lambda = 0;     // 1/s, N-atom decay rate
    double r1 = 0;         // kmol/(m3 s), O+N2 -> N+NO
    double nSteady = 0;    // kmol/m3, quasi-steady N
    double noRate = 0;     // kmol/(m3 s), = 2 r1 at steady N
};

inline ZeldovichRates rates(double T, double O, double OH, double O2, double N2)
{
    ZeldovichRates r;
    r.k1 = 1.8e11 * std::exp(-38370.0 / T);
    r.k2 = 1.8e10 * std::exp(-4685.0 / T);
    r.k3 = 7.1e10 * std::exp(-450.0 / T);
    r.lambda = r.k2 * O2 + r.k3 * OH;
    r.r1 = r.k1 * O * N2;
    r.nSteady = r.lambda > 0 ? r.r1 / r.lambda : 0.0;
    r.noRate = r.lambda > 0 ? 2.0 * r.r1 : 0.0;
    return r;
}

/// Integrated NO after residence time tEnd at temperature T and radical pool
/// (O, OH, O2, N2). Requires lambda > 0 (a non-degenerate radical pool); the
/// caller validates that before calling. Clamped non-negative downstream.
inline double noFinal(double T, double O, double OH, double O2, double N2,
                      double NO0, double tEnd)
{
    const ZeldovichRates r = rates(T, O, OH, O2, N2);
    const double decay = std::exp(-r.lambda * tEnd);
    return NO0 + 2.0 * r.r1 * tEnd - r.nSteady * (1.0 - decay);
}

} // namespace nox
} // namespace cf

#endif