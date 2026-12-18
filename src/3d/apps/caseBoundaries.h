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
        if (!pd.has("profile"))
            cfFatal("profile inlet '" + name + "' declares UType profile but no"
                    " profile{} block");
        const Dictionary& pf = pd.getDict("profile");
        for (const std::string& k : pf.keys())
        {
            if (k == "coord" || k == "positions" || k == "u" || k == "v"
                || k == "w")
                continue;
            cfFatal("profile inlet '" + name + "': unknown key '" + k + "'");
        }
        if (!pf.has("coord"))
            cfFatal("profile inlet '" + name + "' declares no coord (x, y or z)");
        const std::string coord = pf.getWord("coord");
        int axis = -1;
        if (coord == "x") axis = 0;
        else if (coord == "y") axis = 1;
        else if (coord == "z") axis = 2;
        else
            cfFatal("profile inlet '" + name + "': coord must be x, y or z, got '"
                    + coord + "'");
        if (!pf.has("positions"))
            cfFatal("profile inlet '" + name + "' declares no positions");
        const auto pos = pf.getScalarList("positions");
        if (pos.size() < 2)
            cfFatal("profile inlet '" + name + "': positions needs at least two"
                    " entries");
        for (std::size_t i = 0; i < pos.size(); ++i)
        {
            if (!std::isfinite(pos[i]))
                cfFatal("profile inlet '" + name + "': positions are not finite");
            if (i > 0 && !(pos[i] > pos[i - 1]))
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
                return std::vector<double>(pos.size(), 0.0);
            }
            const auto vals = pf.getScalarList(key);
            if (vals.size() != pos.size())
                cfFatal("profile inlet '" + name + "': key '" + std::string(key)
                        + "' carries " + std::to_string(vals.size())
                        + " values for " + std::to_string(pos.size())
                        + " positions");
            for (const double v : vals)
                if (!std::isfinite(v))
                    cfFatal("profile inlet '" + name + "': '" + std::string(key)
                            + "' is not finite");
            return vals;
        };
        const std::vector<double> cu = component("u", true);
        const std::vector<double> cv = component("v", false);
        const std::vector<double> cw = component("w", false);
        auto interp = [&](const std::vector<double>& vals, double s) -> double
        {
            if (s <= pos.front()) return vals.front();
            if (s >= pos.back()) return vals.back();
            std::size_t hi = 1;
            while (hi + 1 < pos.size() && pos[hi] < s) ++hi;
            const double t = (s - pos[hi - 1]) / (pos[hi] - pos[hi - 1]);
            return vals[hi - 1] + t * (vals[hi] - vals[hi - 1]);
        };
        // fixedValue patch with a per-face value: the general face-wise
        // prescription the solvers' adoptFaceValuesFrom path already carries.
        U.setPatchValue(patch, "fixedValue", Vector::zero());
        const auto& centres = mesh.faceCentres();
        const auto& mp = mesh.patches()[static_cast<std::size_t>(patch)];
        for (label f = mp.start; f < mp.start + mp.size; ++f)
        {
            const double s = centres[static_cast<std::size_t>(f)][axis];
            U.setFaceValue(f, Vector{interp(cu, s), interp(cv, s), interp(cw, s)});
        }
        log::info("profile inlet ", name, " coord ", coord, " points ", pos.size(),
                  " faces ", mp.size);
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
