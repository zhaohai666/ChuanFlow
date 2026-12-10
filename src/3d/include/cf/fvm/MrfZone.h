#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/CellSet.h"

namespace cf
{

class Dictionary;
class polyMesh;

/// Increment 5.444 (M1): the multiple-reference-frame momentum source.
///
/// Fluent states the rotating-frame momentum equation as
///     grad(p) = ... - 2 omega x U_rel - omega x (omega x r)
/// (Coriolis + centrifugal), and OpenFOAM's fvOptions carries the same two
/// terms as explicit momentum sources. This hook is that pair, expressed in
/// the solver's own units: an implementation returns the ACCELERATION
/// [m/s2] a cell at velocity U needs added to the momentum right-hand side.
///
/// The two terms are treated by their own natures:
///   * the centrifugal term -omega x (omega x r) is the exact gradient of
///     +|omega x r|^2 / 2, so a pressure projection absorbs it completely:
///     the solved p carries the static head rho|omega x r|^2/2 and the
///     velocity sees no spurious acceleration (solid-body rotation is the
///     witness: U stays at rest, p becomes the paraboloid);
///   * the Coriolis term -2 omega x U depends on the velocity being solved,
///     so it rides the right-hand side lagged on the sweep being assembled
///     -- the same one-sweep lag the porous sink uses, which keeps the
///     linear system monotone instead of silently coupling components.
class IMrfSource
{
public:
    virtual ~IMrfSource() = default;
    /// [m/s2] to add to cell `c`'s momentum at velocity U; zero outside
    /// every rotating zone.
    virtual Vector acceleration(label c, const Vector& U) const = 0;
};

/// The case-level `rotatingFrame { ... }` block: one entry per zone, each
/// naming its cells the way 5.406 offers (box / cells / region) and giving
/// the axis (origin + axis direction) and the speed (omega [rad/s] or rpm).
class MrfZone : public IMrfSource
{
public:
    struct Zone
    {
        std::string name;
        std::vector<label> cells;
        Vector origin;      // a point on the rotation axis [m]
        Vector axis;        // unit rotation direction
        scalar omega = 0;   // angular speed [rad/s], signed along the axis
    };

    MrfZone() = default;

    /// Loads and validates. Like the porous zone this is a model, not a
    /// property of the grid: the mesh is not modified.
    static MrfZone fromDict(const polyMesh& mesh, const Dictionary& dict);

    /// Programmatic entry (the unit tests build zones without a dict). Runs
    /// the same validations as the dict path and refuses a cell shared with
    /// another zone -- two frames owning one cell is two answers for one row.
    void addZone(const polyMesh& mesh, Zone z);

    Vector acceleration(label c, const Vector& U) const override
    {
        const std::size_t u = static_cast<std::size_t>(c);
        if (u >= omegaCell_.size()) return Vector::zero();
        const Vector& w = omegaCell_[u];
        if (w.x == 0 && w.y == 0 && w.z == 0) return Vector::zero();
        return centAccel_[u] - scalar(2) * cross(w, U);
    }

    /// The centrifugal potential |omega x r|^2 / 2 [m2/s2] at cell `c`, zero
    /// outside every zone. The piezometric pressure p - rho*head is the
    /// constant of solid-body rotation, so a report can state the rotation's
    /// pressure content without carrying the paraboloid.
    scalar head(label c) const
    {
        const std::size_t u = static_cast<std::size_t>(c);
        return u < head_.size() ? head_[u] : 0.0;
    }

    label zoneOf(label c) const { return group_.owner(c); }
    std::size_t nZones() const { return zones_.size(); }
    const Zone& zone(std::size_t i) const { return zones_.at(i); }
    /// m3, the cells the zones own in total (they cannot share a cell).
    scalar volume(const polyMesh& mesh) const;
    scalar zoneVolume(label zone, const polyMesh& mesh) const;
    /// Largest perpendicular distance from the axis among the zone's cells
    /// [m] -- the tip radius the apps report, because tip speed (omega*r)
    /// is the number that says whether the rotation is resolved.
    scalar tipRadius(label zone) const;

private:
    std::vector<Zone> zones_;
    std::vector<scalar> tipRadii_; // per zone, computed at addZone
    CellSetGroup group_;   // the ownership map, and the overlap refusal
    Field<Vector> centAccel_;  // per cell: -omega x (omega x r), zero outside
    Field<Vector> omegaCell_;  // per cell: omega vector, zero outside
    Field<scalar> head_;       // per cell: |omega x r|^2 / 2
};

} // namespace cf
