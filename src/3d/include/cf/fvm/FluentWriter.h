#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// Fluent legacy ASCII case/data writer (`.cas` + `.dat`).
///
/// write(prefix) produces:
///   <prefix>.cas  Scheme-like mesh sections: (0)(1)(2 3), node declaration
///                 + node zone (10), cell declaration + polyhedral cell zone
///                 (12), polygonal face declaration + one face zone per patch
///                 (13), zone sections (39); connectivity in upper-case hex.
///   <prefix>.dat  data sections (300), one per registered cell field:
///                 pressure p -> subsection 1, velocity U -> 2, temperature
///                 T -> 5, other fields numbered from 100 upwards (the mapping
///                 is recorded in (0 "...") comment sections).
///
/// Boundary face zones map the patch type: wall->3 wall, symmetry->7
/// symmetry, inlet->10 velocity-inlet, outlet->5 pressure-outlet, cyclic->
/// 24 interface, empty/other->7 symmetry. .dat stores cell-centred values;
/// face data and residuals (301) are not written.
///
/// Added fields are referenced, not copied: they must outlive write().
class FluentWriter
{
public:
    explicit FluentWriter(const polyMesh& mesh) : mesh_(mesh) {}

    void addCellScalar(const std::string& name, const Field<scalar>& values);
    void addCellVector(const std::string& name, const Field<Vector>& values);

    void write(const std::string& prefix) const;

private:
    const polyMesh& mesh_;
    std::vector<std::pair<std::string, const Field<scalar>*>> scalars_;
    std::vector<std::pair<std::string, const Field<Vector>*>> vectors_;
};

} // namespace cf
