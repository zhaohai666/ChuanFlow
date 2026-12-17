#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// EnSight Gold ASCII writer: a `.case` file, a `.geo` geometry file with one
/// unstructured part of `nfaced` polyhedral cells, and one variable file per
/// cell field (`.scl` for scalars, `.vec` for vectors; per-element data).
///
/// write(prefix) produces:
///   <prefix>.case
///   <prefix>.geo
///   <prefix>_<field>.scl / <prefix>_<field>.vec
///
/// Cell faces are oriented outward per cell (owner order kept, neighbour order
/// reversed), vertices are 1-based within the single part. Field descriptions
/// follow the EnSight variable-name rules (<= 19 characters, no reserved
/// characters, not starting with a digit); invalid names are a fatal error.
///
/// Added fields are referenced, not copied: they must outlive write().
class EnSightWriter
{
public:
    explicit EnSightWriter(const polyMesh& mesh) : mesh_(mesh) {}

    void addCellScalar(const std::string& name, const Field<scalar>& values);
    void addCellVector(const std::string& name, const Field<Vector>& values);

    void write(const std::string& prefix) const;

private:
    const polyMesh& mesh_;
    std::vector<std::pair<std::string, const Field<scalar>*>> scalars_;
    std::vector<std::pair<std::string, const Field<Vector>*>> vectors_;
};

} // namespace cf
