#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{


/// Increment 5.406 (T6, §11): a named subset of cells.
///
/// The 3D kernel had patch (face) sets since 5.401 but no body of cells: every
/// region-dependent model -- a porous zone, a rotating zone, an initialisation
/// band, a probe volume -- needs one, and without it each model would invent
/// its own "which cells do I own" loop and none of them could be cross-checked
/// against the others. A CellSet is that loop, once, with the membership
/// questions answered against the mesh it was built from.
///
/// Three ways to say it, all refused loudly when they say nothing:
///   * a bounding box (`fromBox`) -- the cell centre inside the box
///   * an explicit cell list (`fromLabels`)
///   * a region name the mesh itself carries (`fromRegion`, gmsh volume
///     physical groups; `polyMesh::cellRegions`)
///
/// Volumes are counted, not estimated: `volume(mesh)` sums the mesh's own cell
/// volumes, so a set covering the domain measures the domain volume the
/// divergence theorem already reports.
struct CellSet
{
    std::string name;
    std::vector<label> cells;

    CellSet() = default;
    CellSet(std::string n, std::vector<label> c)
        : name(std::move(n)), cells(std::move(c)) {}

    label size() const { return static_cast<label>(cells.size()); }
    /// m3, the mesh's own cell volumes summed over the set.
    scalar volume(const polyMesh& mesh) const;
};

/// The cells whose centre lies inside [min, max] (inclusive: a zone flush with
/// the domain face owns the cells touching it). Refuses an inverted box and a
/// box that catches nothing.
CellSet cellSetFromBox(const polyMesh& mesh, const std::string& name,
                       const Vector& min, const Vector& max);

/// The listed cells. Refuses an empty list, an out-of-range label and a
/// duplicated label (a cell owned twice is a zone measured twice).
CellSet cellSetFromLabels(const polyMesh& mesh, const std::string& name,
                          const std::vector<label>& labels);

/// The cells whose mesh region name equals `name`. Refuses with an explicit
/// message when the mesh carries no region information at all -- a silent
/// empty set would let a zone name that does not exist read as "no resistance".
CellSet cellSetFromRegion(const polyMesh& mesh, const std::string& name);

/// Membership bookkeeping for a group of sets -- the part a model would
/// otherwise re-implement as a per-cell owner array. `add` refuses a cell that is
/// already in another set (overlapping zones would compound their resistances in
/// silence) and refuses a set that was built against a different mesh; `owner`
/// answers "which set is cell c in" in O(1), which is what a per-cell assembly
/// loop needs, since the alternative is a linear scan of the zones per cell.
class CellSetGroup
{
public:
    CellSetGroup() = default;

    void add(const polyMesh& mesh, const CellSet& set);
    bool empty() const { return sets_.empty(); }
    std::size_t size() const { return sets_.size(); }
    const std::vector<CellSet>& sets() const { return sets_; }
    /// the set index a cell belongs to, or -1
    label owner(label c) const
    {
        return (c >= 0 && c < static_cast<label>(owner_.size()))
                 ? owner_[static_cast<std::size_t>(c)] : -1;
    }
    /// the group's total volume, m3
    scalar volume(const polyMesh& mesh) const;

private:
    std::vector<CellSet> sets_;
    std::vector<label> owner_; // per cell, -1 when outside
};

} // namespace cf
