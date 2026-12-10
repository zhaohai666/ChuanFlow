// Increment 5.444 (M1): loading the `rotatingFrame {}` block. The physics
// lives in the solvers (they add the acceleration to their own momentum row);
// what lives here is the bookkeeping -- which cells rotate about which axis at
// which speed, the per-cell caches that turn that into an acceleration, and
// the refusals that stop a zone name from silently meaning "no rotation".
#include "cf/fvm/MrfZone.h"

#include <algorithm>
#include <cmath>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

namespace
{

Vector readVector(const Dictionary& d, const std::string& key,
                  const std::string& zone)
{
    if (!d.has(key))
        cfFatal("rotating zone '" + zone + "': '" + key + "' is required (three"
                " numbers)");
    const auto v = d.getScalarList(key);
    if (v.size() != 3)
        cfFatal("rotating zone '" + zone + "': '" + key + "' needs three"
                " numbers, got " + std::to_string(v.size()));
    for (const scalar x : v)
        if (!std::isfinite(x))
            cfFatal("rotating zone '" + zone + "': '" + key + "' carries a"
                    " non-finite number");
    return Vector{v[0], v[1], v[2]};
}

} // namespace

void MrfZone::addZone(const polyMesh& mesh, Zone z)
{
    if (z.cells.empty())
        cfFatal("rotating zone '" + z.name + "': owns no cells");
    const scalar am = mag(z.axis);
    if (!(am > 0.0) || !std::isfinite(am))
        cfFatal("rotating zone '" + z.name + "': axis must be a finite"
                " non-zero vector");
    z.axis = z.axis / am;
    if (!(std::abs(z.omega) > 0.0) || !std::isfinite(z.omega))
        cfFatal("rotating zone '" + z.name + "': omega must be a finite"
                " non-zero rad/s -- a frame that does not rotate is the"
                  " inertial frame, and saying so is what an absent block does");
    for (const scalar v : z.cells)
    {
        if (v < 0 || v >= mesh.nCells())
            cfFatal("rotating zone '" + z.name + "': cell " + std::to_string(v)
                    + " is outside the mesh (0.." + std::to_string(mesh.nCells() - 1) + ")");
    }
    // The ownership map is the CellSetGroup's: two rotating zones sharing a
    // cell would put two different accelerations on one momentum row, and the
    // group that T6 built refuses it here rather than in the residual later.
    group_.add(mesh, CellSet(z.name, z.cells));

    const Vector w = z.axis * z.omega;
    if (centAccel_.size() < static_cast<std::size_t>(mesh.nCells()))
    {
        centAccel_.resize(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
        omegaCell_.resize(static_cast<std::size_t>(mesh.nCells()), Vector::zero());
        head_.resize(static_cast<std::size_t>(mesh.nCells()), 0.0);
    }
    const auto& cc = mesh.cellCentres();
    scalar rMax = 0.0;
    for (const label c : z.cells)
    {
        const std::size_t u = static_cast<std::size_t>(c);
        const Vector r = cc[u] - z.origin;
        const Vector wxr = cross(w, r);
        centAccel_[u] = -cross(w, wxr);
        omegaCell_[u] = w;
        head_[u] = 0.5 * mag2(wxr);
        rMax = std::max(rMax, mag(wxr));
    }
    tipRadii_.push_back(rMax);
    zones_.push_back(std::move(z));
}

MrfZone MrfZone::fromDict(const polyMesh& mesh, const Dictionary& dict)
{
    MrfZone out;
    for (const std::string& name : dict.keys())
    {
        const Dictionary& zd = dict.getDict(name);
        Zone z;
        z.name = name;
        const int howMany = (zd.has("box") ? 1 : 0) + (zd.has("cells") ? 1 : 0)
                          + (zd.has("region") ? 1 : 0);
        if (howMany != 1)
            cfFatal("rotating zone '" + name + "': exactly one of box / cells /"
                    " region must say which cells the frame owns (got "
                    + std::to_string(howMany) + ")");
        CellSet set;
        if (zd.has("box"))
        {
            const auto b = zd.getScalarList("box");
            if (b.size() != 6)
                cfFatal("rotating zone '" + name + "': box needs six numbers"
                        " (min xyz max xyz), got " + std::to_string(b.size()));
            set = cellSetFromBox(mesh, name, Vector{b[0], b[1], b[2]},
                                 Vector{b[3], b[4], b[5]});
        }
        else if (zd.has("cells"))
        {
            const auto cs = zd.getScalarList("cells");
            std::vector<label> ids;
            ids.reserve(cs.size());
            for (const scalar v : cs)
            {
                if (std::abs(v - std::nearbyint(v)) > 1e-9)
                    cfFatal("rotating zone '" + name + "': cell ids must be"
                            " whole numbers");
                ids.push_back(static_cast<label>(v));
            }
            set = cellSetFromLabels(mesh, name, ids);
        }
        else
        {
            set = cellSetFromRegion(mesh, zd.getWord("region"));
        }
        z.cells = set.cells;
        z.origin = readVector(zd, "origin", name);
        z.axis = readVector(zd, "axis", name);
        const int howSpeed = (zd.has("omega") ? 1 : 0) + (zd.has("rpm") ? 1 : 0);
        if (howSpeed != 1)
            cfFatal("rotating zone '" + name + "': exactly one of omega"
                    " (rad/s) / rpm must say how fast the frame turns (got "
                    + std::to_string(howSpeed) + ")");
        if (zd.has("omega"))
        {
            z.omega = zd.getScalar("omega");
        }
        else
        {
            z.omega = zd.getScalar("rpm") * (2.0 * 3.14159265358979323846 / 60.0);
        }
        for (const std::string& k : zd.keys())
        {
            if (k == "box" || k == "cells" || k == "region" || k == "origin"
                || k == "axis" || k == "omega" || k == "rpm") continue;
            cfFatal("rotating zone '" + name + "' declares unknown key '" + k + "'");
        }
        out.addZone(mesh, std::move(z));
    }
    if (out.zones_.empty())
        cfFatal("rotatingFrame: the block declares no zone");
    return out;
}

scalar MrfZone::volume(const polyMesh& mesh) const
{
    return group_.volume(mesh);
}

scalar MrfZone::zoneVolume(label zone, const polyMesh& mesh) const
{
    if (!(zone >= 0 && zone < static_cast<label>(zones_.size())))
        cfFatal("rotatingFrame: zone " + std::to_string(zone) + " does not"
                " exist (the case declares " + std::to_string(zones_.size()) + ")");
    return group_.sets()[static_cast<std::size_t>(zone)].volume(mesh);
}

scalar MrfZone::tipRadius(label zone) const
{
    if (!(zone >= 0 && zone < static_cast<label>(zones_.size())))
        cfFatal("rotatingFrame: zone " + std::to_string(zone) + " does not"
                " exist (the case declares " + std::to_string(zones_.size()) + ")");
    return tipRadii_[static_cast<std::size_t>(zone)];
}

} // namespace cf
