// Increment 5.407 (T7, §11): loading the `porous {}` block. The physics lives in
// the solvers (they own the diagonal); what lives here is the bookkeeping --
// which cells, how much resistance, and the refusals that stop a zone name from
// silently meaning "no resistance".
#include "cf/fvm/PorousZone.h"

#include <cmath>
#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

PorousZone PorousZone::fromDict(const polyMesh& mesh, const Dictionary& dict)
{
    PorousZone out;
    for (const std::string& name : dict.keys())
    {
        const Dictionary& zd = dict.getDict(name);
        Zone z;
        z.name = name;
        const int howMany = (zd.has("box") ? 1 : 0) + (zd.has("cells") ? 1 : 0)
                          + (zd.has("region") ? 1 : 0);
        if (howMany != 1)
            cfFatal("porous zone '" + name + "': exactly one of box / cells /"
                    " region must say which cells the zone owns (got "
                    + std::to_string(howMany) + ")");
        CellSet set;
        if (zd.has("box"))
        {
            const auto b = zd.getScalarList("box");
            if (b.size() != 6)
                cfFatal("porous zone '" + name + "': box needs six numbers"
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
                    cfFatal("porous zone '" + name + "': cell ids must be"
                            " whole numbers");
                ids.push_back(static_cast<label>(v));
            }
            set = cellSetFromLabels(mesh, name, ids);
        }
        else
        {
            set = cellSetFromRegion(mesh, zd.getWord("region"));
        }
        z.cells = set.cells; // the id list the builder proved out
        const bool hasK = zd.has("permeability");
        const bool hasC = zd.has("inertialResistance");
        if (!hasK && !hasC)
            cfFatal("porous zone '" + name + "': needs at least one of"
                    " `permeability` (m2, the Darcy term) and"
                    " `inertialResistance` (1/m, the Forchheimer term): a zone"
                      " with neither is not a porous medium, it is a comment");
        if (hasK)
        {
            const scalar K = zd.getScalar("permeability");
            if (!(K > 0) || !std::isfinite(K))
                cfFatal("porous zone '" + name + "': permeability must be a"
                        " finite positive m2 (0 would mean an impermeable wall,"
                        " which is a boundary condition, not a zone)");
            z.invK = 1.0 / K;
        }
        if (hasC)
        {
            const scalar c = zd.getScalar("inertialResistance");
            if (!(c >= 0) || !std::isfinite(c))
                cfFatal("porous zone '" + name + "': inertialResistance must"
                        " be a finite non-negative 1/m");
            z.inertial = c;
        }
        // The ownership map is the cellSet group's, not a second one written
        // here: overlapping zones are refused by the abstraction that T6 exists
        // to provide, so any other model that groups cells gets the same check.
        out.group_.add(mesh, set);
        out.zones_.push_back(std::move(z));
    }
    if (out.zones_.empty())
        cfFatal("porous: the block declares no zone");
    return out;
}

scalar PorousZone::volume(const polyMesh& mesh) const
{
    return group_.volume(mesh);
}

scalar PorousZone::zoneVolume(label zone, const polyMesh& mesh) const
{
    if (!(zone >= 0 && zone < static_cast<label>(zones_.size())))
        cfFatal("porous: zone " + std::to_string(zone) + " does not exist (the"
                " case declares " + std::to_string(zones_.size()) + ")");
    return group_.sets()[static_cast<std::size_t>(zone)].volume(mesh);
}

scalar PorousZone::gradientPaPerM(scalar u, scalar rho, scalar mu, label c) const
{
    scalar ik = 0, ic = 0;
    resistance(c, ik, ic);
    const scalar a = std::abs(u);
    return mu * ik * a + rho * ic * a * a;
}

} // namespace cf
