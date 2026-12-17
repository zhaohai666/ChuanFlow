#pragma once

#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.501 (S2): overset/chimera assembly -- hole cutting and fringe donor
/// interpolation between a stationary background mesh and a rotating annular
/// component mesh.
///
/// The background is a structured box (BlockMesh), the component an annular
/// ring around a z-parallel axis through `centre` (AnnularMesh). The overset
/// steps mirror the classical chimera workflow:
///   * hole cutting: background cells whose centre lies inside the cylinder
///     r < holeRadius, z0 <= z <= z1 around the component axis are blanked;
///   * fringe: component cells whose centre lies outside the hole
///     (r > holeRadius); they receive their value from the background;
///   * donor interpolation: for a fringe-cell centre p, the eight background
///     cell centres surrounding p in the structured box are combined with the
///     trilinear weights of p in the cell-centre lattice. The weights are a
///     partition of unity, reproduce every linear function exactly, and are
///     re-evaluated at each rotation state (the donor stencil moves with p).
struct OversetOptions
{
    Vector centre = Vector::zero(); // (x, y) of the component axis
    scalar holeRadius = 0;          // > 0
    scalar z0 = 0, z1 = 0;          // component axial extent (z0 < z1)
    void validate() const;
};

struct BoxGrid
{
    Vector mn = Vector::zero(), mx = Vector::zero();
    label n[3] = {1, 1, 1};
    void validate() const;
};

/// Boolean per background cell: inside the hole cylinder (blanked).
std::vector<char> oversetBlanked(const polyMesh& bg, const OversetOptions& opt);
/// Boolean per component cell: outside the hole radius (fringe, needs a donor).
std::vector<char> oversetFringe(const polyMesh& comp, const OversetOptions& opt);

struct TrilinearStencil
{
    label cell[8] = {-1, -1, -1, -1, -1, -1, -1, -1};
    scalar weight[8] = {0, 0, 0, 0, 0, 0, 0, 0};
};

/// The 8-cell trilinear stencil of a point in the structured box (refuses a
/// point outside the box). `cell` indexes the BlockMesh cell numbering
/// i + nx * (j + ny * k).
TrilinearStencil trilinearStencil(const BoxGrid& grid, const Vector& p);
/// Interpolated background value at p.
scalar trilinearSample(const BoxGrid& grid, const Field<scalar>& bgValues,
                       const Vector& p);

} // namespace cf
