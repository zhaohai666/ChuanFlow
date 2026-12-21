#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/common/Log.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{
namespace app
{

/// 5.560 (PROFTIME): the parsed form of a `profile{}` block: a piecewise-linear
/// spatial table along one coordinate, plus the optional `time{ t (...); factor
/// (...); }` multiplier table.
struct ProfileSpec
{
    int axis = -1;
    std::string coord;
    std::vector<double> pos, cu, cv, cw;
    bool hasTime = false;
    std::vector<double> tt, tf;
};

/// Piecewise-linear table lookup: linear between stations, constant past the
/// ends. Every caller validates that xs is strictly ascending and finite.
inline scalar profileTable(const std::vector<double>& xs,
                           const std::vector<double>& ys, scalar s)
{
    if (s <= xs.front()) return ys.front();
    if (s >= xs.back()) return ys.back();
    std::size_t hi = 1;
    while (hi + 1 < xs.size() && xs[hi] < s) ++hi;
    const double r = (s - xs[hi - 1]) / (xs[hi] - xs[hi - 1]);
    return ys[hi - 1] + r * (ys[hi] - ys[hi - 1]);
}

/// The temporal factor at time t: 1 for a profile without a time{} table.
inline scalar profileTimeFactor(const ProfileSpec& sp, scalar t)
{
    return sp.hasTime ? profileTable(sp.tt, sp.tf, static_cast<double>(t)) : 1.0;
}

/// Parse and validate one `profile{}` block. Shared by the parse-time
/// application and by the transient per-step re-evaluation, so both read the
/// same rules and the same messages.
inline ProfileSpec parseProfileSpec(const std::string& name, const Dictionary& pd)
{
    if (!pd.has("profile"))
        cfFatal("profile inlet '" + name + "' declares UType profile but no"
                " profile{} block");
    const Dictionary& pf = pd.getDict("profile");
    for (const std::string& k : pf.keys())
    {
        if (k == "coord" || k == "positions" || k == "u" || k == "v"
            || k == "w" || k == "time")
            continue;
        cfFatal("profile inlet '" + name + "': unknown key '" + k + "'");
    }
    ProfileSpec sp;
    if (!pf.has("coord"))
        cfFatal("profile inlet '" + name + "' declares no coord (x, y or z)");
    sp.coord = pf.getWord("coord");
    if (sp.coord == "x") sp.axis = 0;
    else if (sp.coord == "y") sp.axis = 1;
    else if (sp.coord == "z") sp.axis = 2;
    else
        cfFatal("profile inlet '" + name + "': coord must be x, y or z, got '"
                + sp.coord + "'");
    if (!pf.has("positions"))
        cfFatal("profile inlet '" + name + "' declares no positions");
    sp.pos = pf.getScalarList("positions");
    if (sp.pos.size() < 2)
        cfFatal("profile inlet '" + name + "': positions needs at least two"
                " entries");
    for (std::size_t i = 0; i < sp.pos.size(); ++i)
    {
        if (!std::isfinite(sp.pos[i]))
            cfFatal("profile inlet '" + name + "': positions are not finite");
        if (i > 0 && !(sp.pos[i] > sp.pos[i - 1]))
            cfFatal("profile inlet '" + name + "': positions must be"
                    " strictly ascending (entry " + std::to_string(i) + ")");
    }
    auto component = [&](const char* key, bool required) -> std::vector<double>
    {
        if (!pf.has(key))
        {
            if (required)
                cfFatal("profile inlet '" + name + "' declares no " +
                        std::string(key) + " values");
            return std::vector<double>(sp.pos.size(), 0.0);
        }
        const auto vals = pf.getScalarList(key);
        if (vals.size() != sp.pos.size())
            cfFatal("profile inlet '" + name + "': key '" + std::string(key)
                    + "' carries " + std::to_string(vals.size())
                    + " values for " + std::to_string(sp.pos.size())
                    + " positions");
        for (const double v : vals)
            if (!std::isfinite(v))
                cfFatal("profile inlet '" + name + "': '" + std::string(key)
                        + "' is not finite");
        return vals;
    };
    sp.cu = component("u", true);
    sp.cv = component("v", false);
    sp.cw = component("w", false);
    if (pf.has("time"))
    {
        // 5.560 (PROFTIME): the optional temporal multiplier. Face velocity is
        // spatial(tabulated coord) * factor(t); factor is piecewise linear in
        // t with constant extrapolation past both ends, like the spatial table.
        const Dictionary& tm = pf.getDict("time");
        for (const std::string& k : tm.keys())
        {
            if (k == "t" || k == "factor") continue;
            cfFatal("profile inlet '" + name + "': time{} carries unknown key '"
                    + k + "' (a time table is t (...) and factor (...))");
        }
        if (!tm.has("t") || !tm.has("factor"))
            cfFatal("profile inlet '" + name + "': time{} needs both t (...) and"
                    " factor (...): the multiplier is a pair of tables");
        sp.tt = tm.getScalarList("t");
        sp.tf = tm.getScalarList("factor");
        if (sp.tt.size() < 2)
            cfFatal("profile inlet '" + name + "': time.t needs at least two"
                    " entries");
        if (sp.tf.size() != sp.tt.size())
            cfFatal("profile inlet '" + name + "': time.t carries "
                    + std::to_string(sp.tt.size()) + " entries for "
                    + std::to_string(sp.tf.size()) + " factors");
        for (std::size_t i = 0; i < sp.tt.size(); ++i)
        {
            if (!std::isfinite(sp.tt[i]) || !std::isfinite(sp.tf[i]))
                cfFatal("profile inlet '" + name + "': time table is not finite"
                        " (entry " + std::to_string(i) + ")");
            if (i > 0 && !(sp.tt[i] > sp.tt[i - 1]))
                cfFatal("profile inlet '" + name + "': time.t must be strictly"
                        " ascending (entry " + std::to_string(i) + ")");
        }
        sp.hasTime = true;
    }
    return sp;
}

/// Write the patch faces as spatial(coord) * factor: the fixedValue boundary
/// plus one value per face (the path adoptFaceValuesFrom already carries).
inline void writeProfileFaces(const polyMesh& mesh, label patch,
                              const ProfileSpec& sp, volVectorField& U,
                              scalar factor)
{
    U.setPatchValue(patch, "fixedValue", Vector::zero());
    const auto& centres = mesh.faceCentres();
    const auto& mp = mesh.patches()[static_cast<std::size_t>(patch)];
    for (label f = mp.start; f < mp.start + mp.size; ++f)
    {
        const double s = centres[static_cast<std::size_t>(f)][sp.axis];
        U.setFaceValue(f, Vector{profileTable(sp.pos, sp.cu, s) * factor,
                                 profileTable(sp.pos, sp.cv, s) * factor,
                                 profileTable(sp.pos, sp.cw, s) * factor});
    }
}

/// One patch whose profile carries a time{} multiplier table, kept by the
/// transient app so it can re-write the faces at the new time level.
struct TimeProfilePatch
{
    label patch = -1;
    std::string name;
    ProfileSpec spec;
};

/// Collect the patches whose `profile{}` declares a time{} table. The whole
/// profile block is re-validated here (parse time), so an app that cannot
/// honour time dependence still refuses the declaration loudly.
inline std::vector<TimeProfilePatch> collectTimeProfiles(const polyMesh& mesh,
                                                         const Dictionary& caseDict)
{
    std::vector<TimeProfilePatch> out;
    if (!caseDict.has("patches")) return out;
    const Dictionary& ps = caseDict.getDict("patches");
    for (const auto& name : ps.keys())
    {
        const Dictionary& pd = ps.getDict(name);
        if (pd.getWordOr("UType", "") != "profile") continue;
        if (!pd.has("profile")) continue;
        if (!pd.getDict("profile").has("time")) continue;
        TimeProfilePatch tp;
        tp.name = name;
        tp.patch = mesh.patchIdByName(name);
        tp.spec = parseProfileSpec(name, pd);
        out.push_back(tp);
    }
    return out;
}

/// Re-write every collected patch at time t: U_f(t) = spatial(coord_f) * factor(t).
inline void applyTimeProfiles(const std::vector<TimeProfilePatch>& tps,
                              const polyMesh& mesh, volVectorField& U, scalar t)
{
    for (const TimeProfilePatch& tp : tps)
        writeProfileFaces(mesh, tp.patch, tp.spec, U, profileTimeFactor(tp.spec, t));
}

/// 5.540 (BCFAM): opt-in boundary families named by a patch's existing
/// `UType` key in the case's `patches{}` block. The old vocabulary
/// (fixedValue / zeroGradient / fixedGradient / totalPressure) is untouched;
/// a case that names none of these three takes the original parse path and its
/// solve stays byte for byte what it was.
///
///   UType slip           - inviscid slip wall: impermeable, zero tangential
///                          shear (Fields.h slip BC). `U` and `wallVelocity`
///                          are refused: the tangential value is the owner's.
///   UType movingWall     - a wall sliding tangentially at `wallVelocity
///                          (vx vy vz)`: written as the no-penetration
///                          Dirichlet face, so the momentum diffusion against
///                          the moving face drives the Couette shear. A normal
///                          component is refused -- an incompressible steady
///                          wall cannot push fluid through itself, and the
///                          moving-mesh path (ALE) is a separate declaration.
///   UType massFlowInlet  - prescribed mass rate entering through the patch:
///                          `massFlow` [kg/s] and optional `rho` [kg/m3]
///                          (default 1) give the volumetric rate the
///                          incompressible solver carries; the rate is spread
///                          uniformly over the patch faces normal to each face
///                          (total inward flux = massFlow / rho exactly).
///   UType profile        - a general velocity profile over an open patch:
///                          `profile { coord x|y|z; positions (...); u (...);
///                          [v (...);] [w (...);] }` gives the velocity vector
///                          as a piecewise-linear function of the face-centre
///                          coordinate along coord (constant extrapolation
///                          past the table ends), written as the fixedValue
///                          boundary plus per-face values. The existing
///                          adoptFaceValuesFrom path carries them onto HbyA.
///
/// Returns true when the entry asked for one of these (the velocity boundary
/// is written here); false leaves the caller's original rules in charge. Keys
/// that belong to a family are refused when the entry names another type, so
/// a silently ignored key cannot make a case believe it declared a law.
inline bool applyVelocityBoundaryFamily(const polyMesh& mesh, label patch,
                                        const std::string& name, const Dictionary& pd,
                                        volVectorField& U)
{
    const std::string uType = pd.getWordOr("UType", "");
    const bool isWall
        = mesh.patches()[static_cast<std::size_t>(patch)].type == "wall";

    if (uType == "slip")
    {
        if (pd.has("U"))
            cfFatal("slip wall '" + name + "' declares both U and UType slip: a"
                    " slip wall takes no prescribed velocity, the tangential"
                    " value is the owner cell's");
        if (pd.has("wallVelocity"))
            cfFatal("slip wall '" + name + "' declares wallVelocity: an inviscid"
                    " slip wall does not move (use UType movingWall)");
        if (!isWall)
            cfFatal("UType slip on patch '" + name + "' which is not a wall"
                    " patch: the slip law zeroes the normal velocity of a wall"
                    " face");
        U.setPatchValue(patch, "slip", Vector::zero());
        return true;
    }

    if (uType == "movingWall")
    {
        if (pd.has("U"))
            cfFatal("moving wall '" + name + "' declares both U and UType"
                    " movingWall: the wall velocity is wallVelocity");
        if (!isWall)
            cfFatal("UType movingWall on patch '" + name + "' which is not a"
                    " wall patch");
        if (!pd.has("wallVelocity"))
            cfFatal("moving wall '" + name + "' declares no wallVelocity"
                    " (vx vy vz)");
        const auto wl = pd.getScalarList("wallVelocity");
        if (wl.size() != 3)
            cfFatal("moving wall '" + name + "': wallVelocity needs three"
                    " components");
        const Vector wv{wl[0], wl[1], wl[2]};
        if (!std::isfinite(wv.x) || !std::isfinite(wv.y) || !std::isfinite(wv.z))
            cfFatal("moving wall '" + name + "': wallVelocity is not finite");
        const scalar speed = mag(wv);
        const auto& mp = mesh.patches()[static_cast<std::size_t>(patch)];
        for (label f = mp.start; f < mp.start + mp.size; ++f)
        {
            const Vector& sf = mesh.faceSf()[static_cast<std::size_t>(f)];
            const scalar a = mag(sf);
            if (!(a > 0))
                cfFatal("moving wall '" + name + "': zero-area face "
                        + std::to_string(f));
            if (speed > 0
                && std::abs(dot(wv, sf / a)) > 1e-9 * speed)
                cfFatal("moving wall '" + name + "': wallVelocity has a normal"
                        " component at face " + std::to_string(f) + "; an"
                        " incompressible wall carries tangential motion only"
                        " (the normal velocity of an impermeable wall is zero)");
        }
        // The tangential Dirichlet face IS the no-penetration moving wall: the
        // momentum diffusion sees U = wallVelocity against the wall face, and
        // the face flux is zero because the normal component is zero.
        U.setPatchValue(patch, "fixedValue", wv);
        log::info("movingWall ", name, " wallVelocity (", wv.x, ", ", wv.y, ", ",
                  wv.z, ")");
        return true;
    }

    if (uType == "massFlowInlet")
    {
        if (pd.has("U"))
            cfFatal("mass-flow inlet '" + name + "' declares both U and UType"
                    " massFlowInlet: the face speed follows from massFlow and"
                    " rho");
        if (!pd.has("massFlow"))
            cfFatal("mass-flow inlet '" + name + "' declares UType massFlowInlet"
                    " but no massFlow [kg/s]");
        const scalar mdot = pd.getScalar("massFlow");
        if (!(mdot > 0) || !std::isfinite(mdot))
            cfFatal("mass-flow inlet '" + name + "': massFlow must be finite"
                    " and positive (the rate entering the domain)");
        const scalar rho = pd.getScalarOr("rho", 1.0);
        if (!(rho > 0) || !std::isfinite(rho))
            cfFatal("mass-flow inlet '" + name + "': rho must be finite and"
                    " positive");
        U.setPatchMassFlow(patch, mdot / rho);
        log::info("massFlowInlet ", name, " massFlow ", mdot, " rho ", rho,
                  " volumetric ", mdot / rho, " area ", U.patchArea(patch));
        return true;
    }

    if (uType == "profile")
    {
        if (pd.has("U"))
            cfFatal("profile inlet '" + name + "' declares both U and UType"
                    " profile: the velocity is the profile table, not one U"
                    " vector");
        const std::string mpType
            = mesh.patches()[static_cast<std::size_t>(patch)].type;
        if (mpType == "wall" || mpType == "symmetry" || mpType == "empty"
            || mpType == "cyclic")
            cfFatal("UType profile on patch '" + name + "' which is a " + mpType
                    + " face: a profile prescribes an open-patch velocity");
        // 5.560 (PROFTIME): the block (including an optional time{} table) is
        // parsed by the same helper the transient app calls every step.
        const ProfileSpec sp = parseProfileSpec(name, pd);
        // fixedValue patch with a per-face value: the general face-wise
        // prescription the solvers' adoptFaceValuesFrom path already carries.
        // With a time table the boundary starts at factor(t = 0); the
        // transient app then re-writes it at every new time level.
        writeProfileFaces(mesh, patch, sp, U, profileTimeFactor(sp, 0.0));
        const label nFaces = mesh.patches()[static_cast<std::size_t>(patch)].size;
        log::info("profile inlet ", name, " coord ", sp.coord, " points ",
                  sp.pos.size(), " faces ", nFaces);
        if (sp.hasTime)
            log::info("profile time ", name, " t ", sp.tt.front(), " .. ",
                      sp.tt.back(), " sample ", sp.tt.size(), " factor0 ",
                      sp.tf.front());
        return true;
    }

    if (pd.has("wallVelocity"))
        cfFatal("patch '" + name + "' declares wallVelocity but UType is '" +
                (uType.empty() ? std::string("<absent>") : uType) +
                "': wallVelocity is the movingWall wall speed");
    if (pd.has("massFlow"))
        cfFatal("patch '" + name + "' declares massFlow but UType is '" +
                (uType.empty() ? std::string("<absent>") : uType) +
                "': massFlow is the massFlowInlet rate");
    if (pd.has("rho"))
        cfFatal("patch '" + name + "' declares rho but UType is '" +
                (uType.empty() ? std::string("<absent>") : uType) +
                "': rho only prices massFlow on a massFlowInlet");
    if (pd.has("profile"))
        cfFatal("patch '" + name + "' declares profile but UType is '" +
                (uType.empty() ? std::string("<absent>") : uType) +
                "': profile{} is the UType profile velocity table");
    return false;
}

} // namespace app
} // namespace cf
