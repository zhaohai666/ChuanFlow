#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// CGNS writer (ADF binary container, pure C++ -- no HDF5/CGNS library needed).
///
/// Writes the SIDS tree ParaView / CGNS tools read for post-processing:
///   CGNSLibraryVersion_t, CGNSBase_t (3D, 3D), Zone_t (Unstructured),
///   ZoneType_t, GridCoordinates_t (CoordinateX/Y/Z), FlowSolution_t
///   (GridLocation CellCenter) with one DataArray_t per cell scalar and
///   three component DataArrays <name>X/<name>Y/<name>Z per cell vector.
/// Values are cell-centred R8, coordinates are vertex R8. ADF pointers are
/// the 12-character block/offset hex form, chunks never cross a 4096-byte
/// block and the file is padded to a whole number of blocks.
///
/// Added fields are referenced, not copied: they must outlive write().
class CgnsWriter
{
public:
    explicit CgnsWriter(const polyMesh& mesh) : mesh_(mesh) {}

    void addCellScalar(const std::string& name, const Field<scalar>& values);
    void addCellVector(const std::string& name, const Field<Vector>& values);

    void write(const std::string& path) const;

private:
    const polyMesh& mesh_;
    std::vector<std::pair<std::string, const Field<scalar>*>> scalars_;
    std::vector<std::pair<std::string, const Field<Vector>*>> vectors_;
};

} // namespace cf
