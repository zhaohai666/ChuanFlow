#include "cf/fvm/MeshQualityCheck.h"

#include <algorithm>
#include <cmath>
#include <sstream>

#include "cf/common/Error.h"
#include "cf/common/Log.h"

namespace cf
{

MeshQualityReport checkPolyMeshQuality(const polyMesh& mesh)
{
    MeshQualityReport r;
    r.cells = mesh.nCells();
    r.faces = mesh.nFaces();
    if (r.cells <= 0) { r.ok = false; r.message = "mesh has no cells"; return r; }
    const auto& vol = mesh.cellVolumes();
    r.minVolume = vol[0];
    r.maxVolume = vol[0];
    for (label c = 0; c < r.cells; ++c)
    {
        const scalar v = vol[static_cast<std::size_t>(c)];
        r.minVolume = std::min(r.minVolume, v);
        r.maxVolume = std::max(r.maxVolume, v);
        if (!(v > 0)) ++r.negativeVolumes;
    }
    r.volumeRatio = (r.minVolume > 0) ? r.maxVolume / r.minVolume : 1e300;

    const auto& fa = mesh.faceAreas();
    r.minFaceArea = fa[0];
    for (label f = 0; f < r.faces; ++f)
    {
        const scalar a = fa[static_cast<std::size_t>(f)];
        r.minFaceArea = std::min(r.minFaceArea, a);
        if (!(a > 0)) ++r.zeroFaces;
    }
    const auto& sf = mesh.faceSf();
    const auto& own = mesh.owner();
    const auto& nei = mesh.neighbour();
    const auto& cc = mesh.cellCentres();
    scalar sumAng = 0;
    label cnt = 0;
    for (label f = 0; f < mesh.nInternalFaces(); ++f)
    {
        const std::size_t u = static_cast<std::size_t>(f);
        const scalar a = mag(sf[u]);
        if (!(a > 0)) continue;
        const Vector d = cc[static_cast<std::size_t>(nei[u])] - cc[static_cast<std::size_t>(own[u])];
        if (!(mag(d) > 0)) continue;
        scalar cs = dot(sf[u] / a, d / mag(d));
        cs = std::max(-1.0, std::min(1.0, cs));
        const scalar ang = std::acos(cs) * 180.0 / 3.14159265358979323846;
        r.maxNonOrthoDeg = std::max(r.maxNonOrthoDeg, ang);
        sumAng += ang;
        ++cnt;
    }
    r.meanNonOrthoDeg = cnt ? sumAng / static_cast<scalar>(cnt) : 0;
    if (r.negativeVolumes > 0 || r.zeroFaces > 0)
    {
        r.ok = false;
        r.message = "negative cell volume or zero-area face";
    }
    return r;
}

MeshQualityGate meshQualityGateFromCase(const Dictionary& caseDict)
{
    MeshQualityGate g;
    if (!caseDict.has("meshQuality")) return g;
    g.enabled = true;
    const Dictionary& d = caseDict.getDict("meshQuality");
    for (const std::string& k : d.keys())
        if (k != "maxNonOrthoDeg" && k != "minVolume" && k != "maxVolumeRatio" && k != "abort")
            cfFatal("meshQuality: unknown key '" + k + "'");
    g.maxNonOrthoDeg = d.getScalarOr("maxNonOrthoDeg", g.maxNonOrthoDeg);
    g.minVolume = d.getScalarOr("minVolume", g.minVolume);
    g.maxVolumeRatio = d.getScalarOr("maxVolumeRatio", g.maxVolumeRatio);
    if (d.has("abort"))
    {
        const std::string w = d.getWord("abort");
        if (w == "yes" || w == "true" || w == "on") g.abortOnFail = true;
        else if (w == "no" || w == "false" || w == "off") g.abortOnFail = false;
        else cfFatal("meshQuality: abort must be a boolean word");
    }
    if (!(g.maxNonOrthoDeg >= 0 && g.maxNonOrthoDeg < 90) || !(g.minVolume > 0)
        || !(g.maxVolumeRatio >= 1))
        cfFatal("meshQuality: require 0 <= maxNonOrthoDeg < 90, minVolume > 0, maxVolumeRatio >= 1");
    return g;
}

MeshQualityReport applyMeshQualityGate(const polyMesh& mesh, const MeshQualityGate& gate)
{
    MeshQualityReport r = checkPolyMeshQuality(mesh);
    if (!gate.enabled) return r;
    if (r.minVolume < gate.minVolume || r.volumeRatio > gate.maxVolumeRatio
        || r.maxNonOrthoDeg > gate.maxNonOrthoDeg || r.negativeVolumes > 0 || r.zeroFaces > 0)
    {
        std::ostringstream os;
        os << "mesh quality gate failed: minVol=" << r.minVolume
           << " ratio=" << r.volumeRatio << " maxNonOrthoDeg=" << r.maxNonOrthoDeg
           << " negativeVolumes=" << r.negativeVolumes << " zeroFaces=" << r.zeroFaces;
        r.ok = false;
        r.message = os.str();
    }
    log::info("meshQuality: cells ", r.cells, " minVol ", r.minVolume,
              " ratio ", r.volumeRatio, " minFaceArea ", r.minFaceArea,
              " maxNonOrthoDeg ", r.maxNonOrthoDeg, " meanNonOrthoDeg ",
              r.meanNonOrthoDeg, r.ok ? " ok" : " FAIL");
    if (!r.ok && gate.abortOnFail) cfFatal("meshQuality: " + r.message);
    return r;
}

} // namespace cf
