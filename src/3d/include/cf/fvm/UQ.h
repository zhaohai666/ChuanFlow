#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cf
{

/// 5.680 (K7): minimal uncertainty-quantification toolkit for 3D runs.
/// Deterministic xorshift64* stream + Box-Muller normal samples, and
/// sample statistics with linear-interpolated percentiles (type 7:
/// index p*(n-1) blended between neighbours). Header-only, stdlib only.

class UqRng
{
public:
    explicit UqRng(std::uint64_t seed)
        : state_(seed == 0 ? 0x9e3779b97f4a7c15ULL : seed) {}

    std::uint64_t next()
    {
        std::uint64_t x = state_;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        state_ = x;
        return x * 2685821657736338717ULL;
    }

    /// Uniform in (0, 1): 53 random bits shifted half a step off the ends.
    double uniform()
    {
        return (static_cast<double>(next() >> 11) + 0.5)
             * (1.0 / 9007199254740992.0);
    }

    /// Standard normal via Box-Muller (u1 in (0,1) guards log, u2 in (0,1)).
    double normal()
    {
        const double u1 = uniform();
        const double u2 = uniform();
        const double pi = 3.14159265358979323846;
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * pi * u2);
    }

private:
    std::uint64_t state_;
};

struct UqStatistics
{
    int samples = 0;
    double mean = 0.0;
    double stddev = 0.0;   // sample standard deviation (n-1); 0 for n=1
    double min = 0.0;
    double p05 = 0.0;
    double p50 = 0.0;
    double p95 = 0.0;
    double max = 0.0;
};

inline double uqPercentile(const std::vector<double>& sorted, double p)
{
    const int n = static_cast<int>(sorted.size());
    if (n <= 0) return 0.0;
    if (n == 1) return sorted[0];
    const double pos = p * static_cast<double>(n - 1);
    const int lo = std::max(0, std::min(n - 1, static_cast<int>(pos)));
    const int hi = std::max(0, std::min(n - 1, lo + 1));
    const double w = pos - static_cast<double>(lo);
    return sorted[static_cast<std::size_t>(lo)] * (1.0 - w)
         + sorted[static_cast<std::size_t>(hi)] * w;
}

inline UqStatistics summarizeUq(const std::vector<double>& values)
{
    UqStatistics st;
    const int n = static_cast<int>(values.size());
    st.samples = n;
    if (n <= 0) return st;
    double sum = 0.0;
    for (double v : values) sum += v;
    st.mean = sum / static_cast<double>(n);
    double ss = 0.0;
    for (double v : values)
    {
        const double d = v - st.mean;
        ss += d * d;
    }
    st.stddev = n > 1 ? std::sqrt(ss / static_cast<double>(n - 1)) : 0.0;
    std::vector<double> sorted = values;
    std::sort(sorted.begin(), sorted.end());
    st.min = sorted.front();
    st.max = sorted.back();
    st.p05 = uqPercentile(sorted, 0.05);
    st.p50 = uqPercentile(sorted, 0.50);
    st.p95 = uqPercentile(sorted, 0.95);
    return st;
}

} // namespace cf
