#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/fvm/CellSet.h"

namespace cf
{

class Dictionary;
class polyMesh;

/// Increment 5.407 (T7, §11): the Darcy-Forchheimer momentum sink of a cell
/// region, the porous-medium pair Fluent states as
///     grad(p) = - (mu/K) u  -  C2 rho |u| u
/// and OpenFOAM as `-D U - invK2 mag(U) U`.
///
/// The hook is expressed in the solver's own kinematic units so it costs the
/// solvers nothing they do not already carry: an implementation returns the
/// Darcy coefficient 1/K (1/m2) and the Forchheimer coefficient C (1/m) for a
/// cell, and the row adds `V * (nu/K + C |u|)` to its own diagonal, where nu is
/// the kinematic viscosity the laplacian is already using and |u| is the
/// velocity of the sweep being assembled. That lag (the coefficient sees the
/// previous sweep, the diagonal is implicit) is the industry treatment, not a
/// shortcut: with the quadratic term on the diagonal the sink stays monotone and
/// the linear system keeps its M-matrix shape.
class IPorousResistance
{
public:
    virtual ~IPorousResistance() = default;
    /// 1/K [1/m2] and C [1/m] for cell `c`; both zero outside every zone.
    virtual void resistance(label c, scalar& invK, scalar& inertial) const = 0;
};

/// The case-level `porous { ... }` block: one entry per zone, each naming its
/// cells one of the three ways 5.406 offers (box / cells / region) and giving
/// at least one of `permeability` (m2) and `inertialResistance` (1/m).
class PorousZone : public IPorousResistance
{
public:
    struct Zone
    {
        std::string name;
        std::vector<label> cells;
        scalar invK = 0;    // 1/m2, 0 when the case declares no permeability
        scalar inertial = 0; // 1/m
    };

    PorousZone() = default;
    /// Loads and validates. A mesh is needed to resolve cells and to count
    /// volumes, and the mesh is NOT modified -- the zone is a model, not a
    /// property of the grid.
    static PorousZone fromDict(const polyMesh& mesh, const Dictionary& dict);

    void resistance(label c, scalar& invK, scalar& inertial) const override
    {
        const label s = group_.owner(c);   // -1 outside every zone, O(1)
        if (s < 0) { invK = 0; inertial = 0; return; }
        const Zone& z = zones_[static_cast<std::size_t>(s)];
        invK = z.invK;
        inertial = z.inertial;
    }

    label zoneOf(label c) const { return group_.owner(c); }
    std::size_t nZones() const { return zones_.size(); }
    const Zone& zone(std::size_t i) const { return zones_.at(i); }
    /// m3, the cells the zones own in total (they cannot share a cell).
    scalar volume(const polyMesh& mesh) const;

    /// The volume one zone owns. A body set that cannot state its own volume is
    /// not auditable: 16 cells of an 80-cell duct must be exactly one fifth of
    /// the duct, and a mesh-named body must be the whole body.
    scalar zoneVolume(label zone, const polyMesh& mesh) const;
    /// Pa per m of zone length at a uniform speed: mu/K u + C rho u^2. Reported
    /// by the apps so a case states its own pressure gradient in the log.
    scalar gradientPaPerM(scalar u, scalar rho, scalar mu, label c) const;

private:
    std::vector<Zone> zones_;
    CellSetGroup group_; // the ownership map, and the overlap refusal
};

} // namespace cf
