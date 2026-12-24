#include "cf/fvm/SolverDiagnostics.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <sstream>

#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/turbulence/WallFunction.h"

namespace cf
{

namespace
{
bool truthy(const std::string& w)
{
    return w == "yes" || w == "true" || w == "on" || w == "1";
}

Vector readVector(const Dictionary& d, const std::string& key, const Vector& fallback)
{
    if (!d.has(key)) return fallback;
    const auto v = d.getScalarList(key);
    if (v.size() != 3) cfFatal("diagnostics: '" + key + "' must have 3 components");
    return Vector{v[0], v[1], v[2]};
}

std::string readToggle(const Dictionary& d, const std::string& key, bool& out)
{
    if (!d.has(key)) return "";
    const std::string w = d.getWord(key);
    if (truthy(w)) { out = true; return w; }
    if (w == "no" || w == "false" || w == "off" || w == "0") { out = false; return w; }
    cfFatal("diagnostics: '" + key + "' must be a boolean word, got '" + w + "'");
    return w;
}

AdaptiveDtConfig parseAdaptive(const Dictionary& d)
{
    AdaptiveDtConfig c;
    c.enabled = true;
    c.maxCo = d.getScalarOr("maxCo", c.maxCo);
    c.minDt = d.getScalarOr("minDt", c.minDt);
    c.maxDt = d.getScalarOr("maxDt", c.maxDt);
    c.maxIncrease = d.getScalarOr("maxIncrease", c.maxIncrease);
    if (!(c.maxCo > 0) || !(c.minDt > 0) || !(c.maxDt >= c.minDt) || !(c.maxIncrease >= 1))
        cfFatal("diagnostics adaptiveDt: require maxCo>0, minDt>0, maxDt>=minDt, maxIncrease>=1");
    return c;
}
} // namespace

std::string chflowVersion()
{
    return "ChuanFlow 0.1.0";
}

AdaptiveDtConfig adaptiveDtFromDict(const Dictionary& d, bool present)
{
    if (!present) return AdaptiveDtConfig{};
    return parseAdaptive(d);
}

scalar maxCourant(const polyMesh& mesh, const surfaceScalarField& phi, scalar dt)
{
    const label nC = mesh.nCells();
    if (nC <= 0 || dt <= 0) return 0.0;
    std::vector<scalar> sumAbs(static_cast<std::size_t>(nC), 0.0);
    const auto& fv = phi.values();
    const auto& own = mesh.owner();
    const auto& nei = mesh.neighbour();
    const label nF = static_cast<label>(fv.size());
    for (label f = 0; f < nF; ++f)
    {
        const scalar a = std::abs(fv[static_cast<std::size_t>(f)]);
        if (!(a > 0)) continue;
        const label o = own[static_cast<std::size_t>(f)];
        if (o >= 0 && o < nC) sumAbs[static_cast<std::size_t>(o)] += a;
        if (f < mesh.nInternalFaces())
        {
            const label n = nei[static_cast<std::size_t>(f)];
            if (n >= 0 && n < nC) sumAbs[static_cast<std::size_t>(n)] += a;
        }
    }
    scalar coMax = 0;
    const auto& vol = mesh.cellVolumes();
    for (label c = 0; c < nC; ++c)
    {
        const scalar v = vol[static_cast<std::size_t>(c)];
        if (!(v > 0)) continue;
        const scalar co = 0.5 * dt * sumAbs[static_cast<std::size_t>(c)] / v;
        if (co > coMax) coMax = co;
    }
    return coMax;
}

scalar nextAdaptiveDt(const AdaptiveDtConfig& cfg, scalar dt, scalar co)
{
    if (!cfg.enabled || !(dt > 0)) return dt;
    if (!(co > 0) || !std::isfinite(co)) return std::min(cfg.maxDt, dt * cfg.maxIncrease);
    scalar factor = 0.9 * cfg.maxCo / co;
    factor = std::max(0.5, std::min(cfg.maxIncrease, factor));
    // do not grow if the step is already comfortably below the target
    if (co < 0.5 * cfg.maxCo && factor > 1.0) factor = std::min(factor, cfg.maxIncrease);
    scalar out = dt * factor;
    out = std::max(cfg.minDt, std::min(cfg.maxDt, out));
    return out;
}

ForceCoeffs computeForceCoeffs(const polyMesh& mesh,
                               const volVectorField& U,
                               const volScalarField& p,
                               scalar nu,
                               const RansModel* turb,
                               const std::string& patchName,
                               scalar rho,
                               const Vector& freestream,
                               const Vector& liftDir,
                               scalar aRef)
{
    ForceCoeffs fc;
    const label pid = mesh.patchIdByName(patchName);
    if (pid < 0) cfFatal("forceCoeffs: patch '" + patchName + "' not found");
    const auto& patch = mesh.patches()[static_cast<std::size_t>(pid)];
    // face -> wall index in the turbulence model, for wall viscosity lookup
    std::vector<label> wallIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
    if (turb)
    {
        const auto& wf = turb->wallFaces();
        for (std::size_t i = 0; i < wf.size(); ++i) wallIndex[static_cast<std::size_t>(wf[i])] = static_cast<label>(i);
    }
    const auto& sf = mesh.faceSf();
    const auto& own = mesh.owner();
    const auto& dcv = mesh.deltaCoeffVec();
    const Vector uHat = (mag(freestream) > 0) ? freestream / mag(freestream) : Vector{1, 0, 0};
    const Vector lHat = (mag(liftDir) > 0) ? liftDir / mag(liftDir) : Vector{0, 1, 0};
    scalar areaSum = 0;
    for (label fi = patch.start; fi < patch.start + patch.size; ++fi)
    {
        const std::size_t f = static_cast<std::size_t>(fi);
        const label c = own[f];
        const std::size_t cu = static_cast<std::size_t>(c);
        const Vector sfv = sf[f];
        const scalar area = mag(sfv);
        if (!(area > 0)) continue;
        areaSum += area;
        const Vector n = sfv / area;
        // pressure force on the wall body = -p * Sf
        fc.force += (-p.internalField()[cu]) * sfv;
        // near-wall shear: tangential velocity of the owner cell / wall distance
        const Vector Uc = U.internalField()[cu];
        const Vector Ut = Uc - n * dot(Uc, n);
        scalar y = dot(dcv[f], n);
        if (!(y > 0)) y = mag(dcv[f]);
        if (y > 0)
        {
            scalar nutW = 0;
            if (turb && wallIndex[f] >= 0)
            {
                const auto& wn = turb->wallNut();
                nutW = wn[static_cast<std::size_t>(wallIndex[f])];
            }
            fc.force += (nu + nutW) * Ut / y * area;
        }
    }
    fc.area = areaSum;
    const scalar dyn = 0.5 * rho * mag(freestream) * mag(freestream) * aRef;
    if (dyn > 0)
    {
        fc.cd = dot(fc.force, uHat) / dyn;
        fc.cl = dot(fc.force, lHat) / dyn;
    }
    return fc;
}

Field<scalar> jumpErrorIndicator(const polyMesh& mesh,
                                 const Field<scalar>& field,
                                 ErrorStats& stats)
{
    const label nC = mesh.nCells();
    Field<scalar> e(static_cast<std::size_t>(nC), 0.0);
    if (nC <= 0) { stats = {}; return e; }
    scalar fmin = field[0], fmax = field[0];
    for (label c = 0; c < nC; ++c)
    {
        const scalar v = field[static_cast<std::size_t>(c)];
        if (v < fmin) fmin = v;
        if (v > fmax) fmax = v;
    }
    const scalar range = std::max(fmax - fmin, 1e-300);
    const auto& own = mesh.owner();
    const auto& nei = mesh.neighbour();
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
    {
        const label o = own[static_cast<std::size_t>(f)];
        const label n = nei[static_cast<std::size_t>(f)];
        const scalar jump = std::abs(field[static_cast<std::size_t>(o)] - field[static_cast<std::size_t>(n)]) / range;
        if (jump > e[static_cast<std::size_t>(o)]) e[static_cast<std::size_t>(o)] = jump;
        if (jump > e[static_cast<std::size_t>(n)]) e[static_cast<std::size_t>(n)] = jump;
    }
    scalar sum = 0, mx = 0;
    std::vector<scalar> vals;
    vals.reserve(static_cast<std::size_t>(nC));
    for (label c = 0; c < nC; ++c)
    {
        const scalar v = e[static_cast<std::size_t>(c)];
        sum += v;
        mx = std::max(mx, v);
        vals.push_back(v);
    }
    std::sort(vals.begin(), vals.end());
    const std::size_t idx = static_cast<std::size_t>(0.95 * static_cast<double>(vals.size() - 1));
    stats.mean = sum / static_cast<scalar>(nC);
    stats.max = mx;
    stats.p95 = vals[idx];
    return e;
}

YPlusStats wallYPlusStats(const polyMesh& mesh,
                          const volVectorField& U,
                          scalar nu,
                          const RansModel* turb)
{
    YPlusStats st;
    if (turb && !turb->wallFaces().empty())
    {
        const auto& yp = turb->wallYPlus();
        scalar sum = 0, mx = 0;
        for (std::size_t i = 0; i < yp.size(); ++i)
        {
            sum += yp[i];
            mx = std::max(mx, yp[i]);
        }
        st.faces = static_cast<label>(yp.size());
        st.mean = st.faces ? sum / static_cast<scalar>(st.faces) : 0;
        st.max = mx;
        return st;
    }
    // laminar fallback: every wall patch face evaluated by WallState
    const auto& sf = mesh.faceSf();
    const auto& own = mesh.owner();
    const auto& dcv = mesh.deltaCoeffVec();
    scalar sum = 0, mx = 0;
    for (const auto& patch : mesh.patches())
    {
        if (patch.type != "wall") continue;
        for (label fi = patch.start; fi < patch.start + patch.size; ++fi)
        {
            const std::size_t f = static_cast<std::size_t>(fi);
            const scalar area = mag(sf[f]);
            if (!(area > 0)) continue;
            const Vector n = sf[f] / area;
            const Vector Uc = U.internalField()[static_cast<std::size_t>(own[f])];
            const Vector Ut = Uc - n * dot(Uc, n);
            scalar y = dot(dcv[f], n);
            if (!(y > 0)) y = mag(dcv[f]);
            const WallState ws = wallState(mag(Ut), y, nu);
            sum += ws.yPlus;
            mx = std::max(mx, ws.yPlus);
            ++st.faces;
        }
    }
    if (st.faces > 0) st.mean = sum / static_cast<scalar>(st.faces);
    st.max = mx;
    return st;
}

Field<scalar> wallYPlusField(const polyMesh& mesh,
                             const volVectorField& U,
                             scalar nu,
                             const RansModel* turb,
                             YPlusStats* statsOut)
{
    Field<scalar> yp(static_cast<std::size_t>(mesh.nCells()), 0.0);
    if (turb && !turb->wallFaces().empty())
    {
        const auto& wf = turb->wallFaces();
        const auto& wv = turb->wallYPlus();
        scalar sum = 0, mx = 0;
        for (std::size_t i = 0; i < wf.size(); ++i)
        {
            const label c = mesh.owner()[static_cast<std::size_t>(wf[i])];
            if (wv[i] > yp[static_cast<std::size_t>(c)]) yp[static_cast<std::size_t>(c)] = wv[i];
            sum += wv[i];
            mx = std::max(mx, wv[i]);
        }
        if (statsOut) { statsOut->faces = static_cast<label>(wf.size()); statsOut->mean = sum / static_cast<scalar>(wf.size()); statsOut->max = mx; }
        return yp;
    }
    const auto& sf = mesh.faceSf();
    const auto& own = mesh.owner();
    const auto& dcv = mesh.deltaCoeffVec();
    scalar sum = 0, mx = 0;
    label faces = 0;
    for (const auto& patch : mesh.patches())
    {
        if (patch.type != "wall") continue;
        for (label fi = patch.start; fi < patch.start + patch.size; ++fi)
        {
            const std::size_t f = static_cast<std::size_t>(fi);
            const scalar area = mag(sf[f]);
            if (!(area > 0)) continue;
            const Vector n = sf[f] / area;
            const label c = own[f];
            const Vector Uc = U.internalField()[static_cast<std::size_t>(c)];
            const Vector Ut = Uc - n * dot(Uc, n);
            scalar y = dot(dcv[f], n);
            if (!(y > 0)) y = mag(dcv[f]);
            const WallState ws = wallState(mag(Ut), y, nu);
            if (ws.yPlus > yp[static_cast<std::size_t>(c)]) yp[static_cast<std::size_t>(c)] = ws.yPlus;
            sum += ws.yPlus;
            mx = std::max(mx, ws.yPlus);
            ++faces;
        }
    }
    if (statsOut) { statsOut->faces = faces; statsOut->mean = faces ? sum / static_cast<scalar>(faces) : 0; statsOut->max = mx; }
    return yp;
}

DiagnosticsConfig diagnosticsFromCase(const Dictionary& caseDict)
{
    DiagnosticsConfig c;
    if (caseDict.has("version"))
    {
        const auto v = caseDict.getWord("version");
        if (!truthy(v) && v != "no" && v != "false" && v != "off" && v != "0")
            cfFatal("diagnostics: version must be a boolean word");
        c.version = truthy(v);
    }
    if (caseDict.has("errorEstimate"))
    {
        c.errorEstimate = true;
        const Dictionary& d = caseDict.getDict("errorEstimate");
        c.errorField = d.getWordOr("field", "p");
        if (c.errorField != "p" && c.errorField != "U")
            cfFatal("diagnostics errorEstimate: field must be p or U");
    }
    if (caseDict.has("forceCoeffs"))
    {
        c.forceCoeffs = true;
        const Dictionary& d = caseDict.getDict("forceCoeffs");
        c.forcePatches = d.getWordList("patches");
        if (c.forcePatches.empty()) cfFatal("diagnostics forceCoeffs: patches list is empty");
        c.rho = d.getScalarOr("rho", 1.0);
        c.aRef = d.getScalarOr("aRef", 1.0);
        c.freestream = readVector(d, "freestream", Vector{1, 0, 0});
        c.liftDir = readVector(d, "liftDir", Vector{0, 1, 0});
        if (!(c.rho > 0) || !(c.aRef > 0) || !(mag(c.freestream) > 0))
            cfFatal("diagnostics forceCoeffs: rho, aRef and |freestream| must be positive");
        for (const auto& p : c.forcePatches)
            if (p.empty()) cfFatal("diagnostics forceCoeffs: empty patch name");
    }
    if (caseDict.has("outputTime"))
    {
        c.outputTime = true;
        const Dictionary& d = caseDict.getDict("outputTime");
        c.outputInterval = d.getScalar("interval");
        c.outputDir = d.getWordOr("directory", "postProcessing");
        if (!(c.outputInterval > 0)) cfFatal("diagnostics outputTime: interval must be positive");
    }
    if (caseDict.has("adaptiveDt"))
    {
        c.adaptive = parseAdaptive(caseDict.getDict("adaptiveDt"));
    }
    if (caseDict.has("yPlus"))
    {
        bool v = false;
        readToggle(caseDict, "yPlus", v);
        c.yPlus = v;
    }
    return c;
}

} // namespace cf
