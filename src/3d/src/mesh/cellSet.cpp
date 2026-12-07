// Increment 5.406 (T6, §11): the cell-set builders and the overlap bookkeeping.
#include "cf/fvm/CellSet.h"

#include <algorithm>
#include <cmath>
#include <set>

#include "cf/common/Error.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

scalar CellSet::volume(const polyMesh& mesh) const
{
    const Field<scalar>& v = mesh.cellVolumes();
    scalar s = 0;
    for (const label c : cells) s += v[static_cast<std::size_t>(c)];
    return s;
}

CellSet cellSetFromBox(const polyMesh& mesh, const std::string& name,
                       const Vector& min, const Vector& max)
{
    if (!(min.x <= max.x && min.y <= max.y && min.z <= max.z))
        cfFatal("cellSet '" + name + "': the box is inverted (a min above its"
                " max owns nothing)");
    for (const Vector v : {min, max})
        if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z))
            cfFatal("cellSet '" + name + "': the box corners must be finite");

    const Field<Vector>& c = mesh.cellCentres();
    std::vector<label> cells;
    for (label i = 0; i < mesh.nCells(); ++i)
    {
        const Vector& x = c[static_cast<std::size_t>(i)];
        if (x.x >= min.x && x.x <= max.x && x.y >= min.y && x.y <= max.y
            && x.z >= min.z && x.z <= max.z)
            cells.push_back(i);
    }
    if (cells.empty())
        cfFatal("cellSet '" + name + "': the box catches no cell centre (a"
                " zone that owns nothing would read as no resistance at all)");
    return CellSet(name, std::move(cells));
}

CellSet cellSetFromLabels(const polyMesh& mesh, const std::string& name,
                          const std::vector<label>& labels)
{
    if (labels.empty())
        cfFatal("cellSet '" + name + "': an empty cell list is not a zone");
    const std::set<label> uniq(labels.begin(), labels.end());
    if (uniq.size() != labels.size())
        cfFatal("cellSet '" + name + "': the cell list repeats a cell (a cell"
                " owned twice is a zone measured twice)");
    for (const label c : labels)
        if (!(c >= 0 && c < mesh.nCells()))
            cfFatal("cellSet '" + name + "': cell " + std::to_string(c)
                    + " is outside the mesh of " + std::to_string(mesh.nCells())
                    + " cells");
    return CellSet(name, labels);
}

CellSet cellSetFromRegion(const polyMesh& mesh, const std::string& name)
{
    const std::vector<std::string>& regions = mesh.cellRegions();
    if (regions.empty())
        cfFatal("cellSet '" + name + "': the mesh carries no cell regions (a"
                " region name needs a gmsh volume physical group; a box or a"
                " cell list does not)");
    std::vector<label> cells;
    for (std::size_t i = 0; i < regions.size(); ++i)
        if (regions[i] == name) cells.push_back(static_cast<label>(i));
    if (cells.empty())
        cfFatal("cellSet '" + name + "': no cell of this mesh is in region '"
                + name + "'");
    return CellSet(name, std::move(cells));
}

void CellSetGroup::add(const polyMesh& mesh, const CellSet& set)
{
    if (owner_.empty()) owner_.assign(static_cast<std::size_t>(mesh.nCells()), -1);
    for (const label c : set.cells)
    {
        if (c < 0 || c >= static_cast<label>(owner_.size()))
            cfFatal("cellSet '" + set.name + "': cell " + std::to_string(c)
                    + " is outside the mesh of " + std::to_string(owner_.size())
                    + " cells (a set built against another mesh cannot be asked"
                      " to own cells in this one)");
        label& slot = owner_[static_cast<std::size_t>(c)];
        if (slot >= 0)
            cfFatal("cellSet '" + set.name + "': cell " + std::to_string(c)
                    + " is already in cellSet '" + sets_[static_cast<std::size_t>(slot)].name
                    + "': two zones on one cell would multiply their"
                      " resistances in silence");
        slot = static_cast<label>(sets_.size());
    }
    sets_.push_back(set);
}

scalar CellSetGroup::volume(const polyMesh& mesh) const
{
    scalar s = 0;
    for (const CellSet& c : sets_) s += c.volume(mesh);
    return s;
}

} // namespace cf
