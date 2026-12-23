// chflow-3d-broadband (5.602 BROADBAND): radix-2 FFT one-sided acoustic PSD,
// OASPL and spectral centroid from a pressure time history.
#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"

using namespace cf;

namespace
{
constexpr double kTwoPi = 6.28318530717958647692;
std::string num(double v)
{
    std::ostringstream os;
    os << std::setprecision(12) << v;
    return os.str();
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: chflow-3d-broadband <case.dict>\n";
        return 2;
    }
    try
    {
        const Dictionary caseDict = Dictionary::parseFile(argv[1]);
        if (!caseDict.has("broadband"))
            cfFatal("broadband: needs a broadband{} declaration");
        const Dictionary& d = caseDict.getDict("broadband");
        for (const auto& key : d.keys())
            if (key != "sampleRate" && key != "pressure" && key != "referencePressure")
                cfFatal("broadband: unknown key '" + key + "'");
        if (!d.has("sampleRate")) cfFatal("broadband: needs sampleRate");
        if (!d.has("pressure")) cfFatal("broadband: needs pressure");
        const double fs = d.getScalar("sampleRate");
        if (!(fs > 0) || !std::isfinite(fs))
            cfFatal("broadband: sampleRate must be positive and finite");
        const double pref = d.has("referencePressure") ? d.getScalar("referencePressure") : 2e-5;
        if (!(pref > 0) || !std::isfinite(pref))
            cfFatal("broadband: referencePressure must be positive and finite");
        std::vector<double> p = d.getScalarList("pressure");
        const std::size_t n = p.size();
        if (n < 8 || (n & (n - 1)) != 0)
            cfFatal("broadband: pressure needs a power-of-two length >= 8");
        if (n > 1u << 22)
            cfFatal("broadband: pressure length > 2^22");
        for (double v : p)
            if (!std::isfinite(v))
                cfFatal("broadband: non-finite pressure sample");

        double mean = 0.0;
        for (double v : p) mean += v;
        mean /= static_cast<double>(n);
        double ms = 0.0;
        for (double v : p)
        {
            v -= mean;
            ms += v * v;
        }
        ms /= static_cast<double>(n);
        const double rms = std::sqrt(ms);
        const double spl = 20.0 * std::log10(std::max(rms, 1e-300) / pref);

        std::vector<std::complex<double>> x(n);
        for (std::size_t i = 0; i < n; ++i)
            x[i] = std::complex<double>(p[i] - mean, 0.0);
        // Bit-reversal permutation.
        for (std::size_t i = 1, j = 0; i < n; ++i)
        {
            std::size_t bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap(x[i], x[j]);
        }
        // Iterative Cooley-Tukey radix-2 FFT.
        for (std::size_t len = 2; len <= n; len <<= 1)
        {
            const double ang = -kTwoPi / static_cast<double>(len);
            const std::complex<double> wlen(std::cos(ang), std::sin(ang));
            for (std::size_t i = 0; i < n; i += len)
            {
                std::complex<double> w(1.0, 0.0);
                for (std::size_t j = 0; j < len / 2; ++j)
                {
                    const auto u = x[i + j];
                    const auto v = x[i + j + len / 2] * w;
                    x[i + j] = u + v;
                    x[i + j + len / 2] = u - v;
                    w *= wlen;
                }
            }
        }
        const double df = fs / static_cast<double>(n);
        double sumP = 0.0, sumFreqP = 0.0, peakPower = -1.0, peakFreq = 0.0;
        double powerFreq = 0.0;
        for (std::size_t k = 0; k < n; ++k)
            powerFreq += std::norm(x[k]) / (static_cast<double>(n) * static_cast<double>(n));
        for (std::size_t k = 0; k <= n / 2; ++k)
        {
            const double pk = std::norm(x[k]) / (static_cast<double>(n) * static_cast<double>(n));
            const double oneSided = (k == 0 || k == n / 2) ? pk : 2.0 * pk;
            sumP += oneSided;
            sumFreqP += (static_cast<double>(k) * df) * oneSided;
            if (k > 0 && oneSided > peakPower)
            {
                peakPower = oneSided;
                peakFreq = static_cast<double>(k) * df;
            }
        }
        const double centroid = sumP > 0 ? sumFreqP / sumP : 0.0;
        const double peakLevel = 10.0 * std::log10(std::max(peakPower, 1e-300) / (pref * pref));
        const double parsevalError = sumP - ms;
        std::cout << "broadband: n " << n << " sampleRate " << num(fs)
                  << " nyquist " << num(fs / 2.0) << " df " << num(df)
                  << " mean " << num(mean) << " referencePressure " << num(pref) << "\n";
        std::cout << "broadband: rms " << num(rms) << " spl " << num(spl)
                  << " powerTime " << num(ms) << " powerFreq " << num(sumP)
                  << " parsevalError " << num(parsevalError) << "\n";
        std::cout << "broadband: peakFreq " << num(peakFreq) << " peakPower " << num(peakPower)
                  << " peakLevel " << num(peakLevel) << " centroid " << num(centroid) << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "broadband fatal: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
