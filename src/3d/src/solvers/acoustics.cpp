#include "cf/fvm/Acoustics.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

namespace cf
{

namespace
{
bool truthy(const std::string& w)
{
    return w == "yes" || w == "true" || w == "on" || w == "1";
}

std::vector<Vector> vecList(const Dictionary& d, const std::string& key)
{
    std::vector<Vector> out;
    if (!d.has(key)) return out;
    const auto v = d.getScalarList(key);
    if (v.size() % 3 != 0) cfFatal("acoustics: '" + key + "' must be a multiple of 3");
    for (std::size_t i = 0; i + 2 < v.size(); i += 3)
        out.push_back(Vector{v[i], v[i + 1], v[i + 2]});
    return out;
}

label nearestCell(const polyMesh& mesh, const Vector& x)
{
    const auto& cc = mesh.cellCentres();
    label best = 0;
    scalar bestD = 1e300;
    for (label c = 0; c < mesh.nCells(); ++c)
    {
        const scalar d = mag(cc[static_cast<std::size_t>(c)] - x);
        if (d < bestD) { bestD = d; best = c; }
    }
    return best;
}

/// In-place radix-2 FFT (size power of two).
void fft(std::vector<scalar>& re, std::vector<scalar>& im)
{
    const std::size_t n = re.size();
    for (std::size_t i = 1, j = 0; i < n; ++i)
    {
        std::size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { std::swap(re[i], re[j]); std::swap(im[i], im[j]); }
    }
    for (std::size_t len = 2; len <= n; len <<= 1)
    {
        const scalar ang = -2.0 * 3.14159265358979323846 / static_cast<scalar>(len);
        const std::complex<scalar> wlen(std::cos(ang), std::sin(ang));
        for (std::size_t i = 0; i < n; i += len)
        {
            std::complex<scalar> w(1.0, 0.0);
            for (std::size_t j = 0; j < len / 2; ++j)
            {
                const std::size_t u = i + j, v = i + j + len / 2;
                const std::complex<scalar> a(re[u], im[u]);
                const std::complex<scalar> b = std::complex<scalar>(re[v], im[v]) * w;
                const std::complex<scalar> s = a + b, d = a - b;
                re[u] = s.real(); im[u] = s.imag();
                re[v] = d.real(); im[v] = d.imag();
                w *= wlen;
            }
        }
    }
}
} // namespace

AcousticConfig acousticsFromCase(const Dictionary& caseDict)
{
    AcousticConfig c;
    if (!caseDict.has("acoustics")) return c;
    c.enabled = true;
    const Dictionary& d = caseDict.getDict("acoustics");
    c.probes = vecList(d, "probes");
    c.observers = vecList(d, "observers");
    if (c.observers.empty()) c.observers.push_back(Vector{5.0, 0.0, 0.0});
    c.c = d.getScalarOr("c", c.c);
    c.rho0 = d.getScalarOr("rho0", c.rho0);
    c.pref = d.getScalarOr("referencePressure", c.pref);
    c.outputDir = d.getWordOr("output", c.outputDir);
    c.sampleStride = static_cast<label>(d.getScalarOr("sampleStride", 1.0));
    if (d.has("fwh")) { const std::string w = d.getWord("fwh"); c.fwh = truthy(w); }
    if (d.has("quadrupole")) { const std::string w = d.getWord("quadrupole"); c.quadrupole = truthy(w); }
    if (d.has("broadband")) { const std::string w = d.getWord("broadband"); c.broadband = truthy(w); }
    if (!(c.c > 0) || !(c.rho0 > 0) || !(c.pref > 0) || c.sampleStride < 1)
        cfFatal("acoustics: c, rho0, referencePressure must be positive and sampleStride >= 1");
    for (const auto& o : c.observers)
        if (!(mag(o) > 0)) cfFatal("acoustics: observer at the origin has no far-field direction");
    return c;
}

AcousticSampler::AcousticSampler(const AcousticConfig& cfg, const polyMesh& mesh)
    : cfg_(cfg)
{
    for (const auto& x : cfg_.probes) probeCells_.push_back(nearestCell(mesh, x));
    for (const auto& patch : mesh.patches())
    {
        if (patch.type != "wall") continue;
        for (label f = patch.start; f < patch.start + patch.size; ++f)
            wallFaces_.push_back(f);
    }
    const auto& sf = mesh.faceSf();
    for (const label f : wallFaces_)
    {
        wallSf_.push_back(sf[static_cast<std::size_t>(f)]);
        wallOwner_.push_back(mesh.owner()[static_cast<std::size_t>(f)]);
    }
    cellVol_.clear();
    for (label c = 0; c < mesh.nCells(); ++c)
        cellVol_.push_back(mesh.cellVolumes()[static_cast<std::size_t>(c)]);
}

void AcousticSampler::sample(scalar t, const volScalarField& p, const volVectorField& U)
{
    if (!cfg_.enabled) return;
    if ((sched_++ % cfg_.sampleStride) != 0) return;
    AcousticRecord r;
    r.t = t;
    for (const label c : probeCells_)
        r.probeP.push_back(p.internalField()[static_cast<std::size_t>(c)]);
    for (std::size_t i = 0; i < wallFaces_.size(); ++i)
    {
        const scalar pc = p.internalField()[static_cast<std::size_t>(wallOwner_[i])];
        r.wallForce += (-pc) * wallSf_[i];
    }
    // Lighthill stress integrand rho0 * integral u_i u_j dV
    scalar xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
    for (std::size_t c = 0; c < cellVol_.size(); ++c)
    {
        const Vector u = U.internalField()[c];
        const scalar v = cellVol_[c];
        xx += u.x * u.x * v;
        yy += u.y * u.y * v;
        zz += u.z * u.z * v;
        xy += u.x * u.y * v;
        xz += u.x * u.z * v;
        yz += u.y * u.z * v;
    }
    r.quadIxx = cfg_.rho0 * xx;
    r.quadIyy = cfg_.rho0 * yy;
    r.quadIzz = cfg_.rho0 * zz;
    r.quadIxy = cfg_.rho0 * xy;
    r.quadIxz = cfg_.rho0 * xz;
    r.quadIyz = cfg_.rho0 * yz;
    hist_.push_back(std::move(r));
}

AcousticSummary AcousticSampler::finish() const
{
    AcousticSummary sum;
    sum.samples = static_cast<label>(hist_.size());
    if (hist_.empty()) return sum;

    try { std::filesystem::create_directories(cfg_.outputDir); }
    catch (const std::exception& e)
    { cfFatal(std::string("acoustics: cannot create output directory: ") + e.what()); }

    const std::size_t n = hist_.size();
    std::vector<scalar> dtv;
    for (std::size_t i = 1; i < n; ++i)
    {
        const scalar d = hist_[i].t - hist_[i - 1].t;
        if (d > 0) dtv.push_back(d);
    }
    const scalar dtMean = dtv.empty() ? 1.0 : dtv[0];
    const scalar fs = 1.0 / dtMean;

    // ---- probe histories ----
    for (std::size_t ip = 0; ip < cfg_.probes.size(); ++ip)
    {
        std::ostringstream fn;
        fn << cfg_.outputDir << "/probe_" << ip << ".csv";
        std::ofstream of(fn.str());
        of << "time,p\n" << std::setprecision(12);
        for (const auto& r : hist_)
            if (ip < r.probeP.size()) of << r.t << "," << r.probeP[ip] << "\n";
    }
    // source histories
    {
        std::ofstream of(cfg_.outputDir + "/sources.csv");
        of << "time,Fx,Fy,Fz,Txx,Tyy,Tzz,Txy,Txz,Tyz\n" << std::setprecision(12);
        for (const auto& r : hist_)
            of << r.t << "," << r.wallForce.x << "," << r.wallForce.y << "," << r.wallForce.z
               << "," << r.quadIxx << "," << r.quadIyy << "," << r.quadIzz
               << "," << r.quadIxy << "," << r.quadIxz << "," << r.quadIyz << "\n";
    }

    // ---- compact FWH loading + Lighthill quadrupole at observers ----
    for (std::size_t io = 0; io < cfg_.observers.size(); ++io)
    {
        const Vector xo = cfg_.observers[io];
        const scalar rr = mag(xo);
        const Vector nhat = xo / rr;
        std::ostringstream fn;
        fn << cfg_.outputDir << "/observer_" << io << ".csv";
        std::ofstream of(fn.str());
        of << "time,pFwh,pQuad\n" << std::setprecision(12);
        scalar fsum = 0, qsum = 0;
        label cnt = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const std::size_t im = i > 0 ? i - 1 : 0;
            const std::size_t ip = i + 1 < n ? i + 1 : n - 1;
            const scalar dtt = hist_[ip].t - hist_[im].t;
            const scalar dtS = (dtt > 0) ? dtt : dtMean;
            const Vector dF = (hist_[ip].wallForce - hist_[im].wallForce) / dtS;
            const scalar pFwh = dot(nhat, dF) / (4.0 * 3.14159265358979323846 * cfg_.c * rr)
                              + dot(nhat, hist_[i].wallForce) / (4.0 * 3.14159265358979323846 * rr * rr);
            auto d2 = [&](scalar a, scalar b, scalar c)
            {
                return dtt > 0 ? (a - 2.0 * b + c) / (0.25 * dtt * dtt) : 0.0;
            };
            const scalar txx = d2(hist_[ip].quadIxx, hist_[i].quadIxx, hist_[im].quadIxx);
            const scalar tyy = d2(hist_[ip].quadIyy, hist_[i].quadIyy, hist_[im].quadIyy);
            const scalar tzz = d2(hist_[ip].quadIzz, hist_[i].quadIzz, hist_[im].quadIzz);
            const scalar txy = d2(hist_[ip].quadIxy, hist_[i].quadIxy, hist_[im].quadIxy);
            const scalar txz = d2(hist_[ip].quadIxz, hist_[i].quadIxz, hist_[im].quadIxz);
            const scalar tyz = d2(hist_[ip].quadIyz, hist_[i].quadIyz, hist_[im].quadIyz);
            const scalar nxy = nhat.x * nhat.y, nxz = nhat.x * nhat.z, nyz = nhat.y * nhat.z;
            const scalar Tnn = nhat.x * nhat.x * txx + nhat.y * nhat.y * tyy
                             + nhat.z * nhat.z * tzz + 2.0 * (nxy * txy + nxz * txz + nyz * tyz);
            const scalar pQuad = Tnn / (4.0 * 3.14159265358979323846 * cfg_.c * cfg_.c * rr);
            of << hist_[i].t << "," << pFwh << "," << pQuad << "\n";
            if (cfg_.fwh) { fsum += pFwh * pFwh; }
            if (cfg_.quadrupole) { qsum += pQuad * pQuad; }
            ++cnt;
        }
        if (io == 0)
        {
            sum.fwhRms = cnt ? std::sqrt(fsum / static_cast<scalar>(cnt)) : 0;
            sum.quadRms = cnt ? std::sqrt(qsum / static_cast<scalar>(cnt)) : 0;
        }
    }

    // ---- broadband probe spectrum ----
    if (cfg_.broadband && !cfg_.probes.empty() && n >= 8)
    {
        std::size_t m = 1;
        while (m < n) m <<= 1;
        if (m > (1u << 20)) m = 1u << 20;
        std::vector<scalar> re(m, 0.0), im(m, 0.0);
        scalar mean = 0;
        for (std::size_t i = 0; i < n && i < m; ++i) mean += hist_[i].probeP[0];
        mean /= static_cast<scalar>(std::min(n, m));
        scalar p2 = 0;
        for (std::size_t i = 0; i < n && i < m; ++i)
        {
            const scalar w = 0.5 * (1.0 - std::cos(2.0 * 3.14159265358979323846 * static_cast<scalar>(i)
                                                   / static_cast<scalar>(std::max<std::size_t>(1, m - 1))));
            const scalar v = (hist_[i].probeP[0] - mean) * w;
            re[i] = v;
            p2 += (hist_[i].probeP[0] - mean) * (hist_[i].probeP[0] - mean);
        }
        fft(re, im);
        std::ofstream of(cfg_.outputDir + "/broadband_probe0.csv");
        of << "freq,dB\n" << std::setprecision(12);
        scalar peak = -1, peakF = 0;
        for (std::size_t k = 1; k < m / 2; ++k)
        {
            const scalar mag2 = re[k] * re[k] + im[k] * im[k];
            const scalar spl = 10.0 * std::log10(std::max(mag2, 1e-300) / (cfg_.pref * cfg_.pref)
                                                  + 1e-300);
            const scalar f = static_cast<scalar>(k) * fs / static_cast<scalar>(m);
            of << f << "," << spl << "\n";
            if (mag2 > peak) { peak = mag2; peakF = f; }
        }
        const scalar rms = std::sqrt(p2 / static_cast<scalar>(std::min(n, m)));
        sum.broadbandSpl = 20.0 * std::log10(std::max(rms, 1e-300) / cfg_.pref);
        sum.peakFreq = peakF;
    }
    return sum;
}

} // namespace cf
