#pragma once

#include <vector>

#include "cf/fvm/Fields.h"

namespace cf::vof
{

/// 5.499 (VOFANGLE): wall contact angle (wetting) as a normal boundary
/// condition on the interface cells that touch a declared wall patch.
///
/// `thetaDeg` is the contact angle measured through the liquid (phase 1,
/// alpha = 1) inside the domain: 0 deg is complete wetting, 90 deg is neutral
/// and 180 deg is non-wetting. With `n` the unit interface normal pointing
/// towards increasing alpha (into the liquid) and `nw` the outward wall normal
/// (out of the fluid, into the solid), the wetting condition is
///
///     -n . nw = cos(theta)
///
/// `applyContactAngle` keeps the wall-parallel direction of the cell normal and
/// replaces its wall-normal component so the condition holds exactly:
///
///     t = (n - (n . nw) nw)/|...|,   n' = sin(theta) t - cos(theta) nw
///
/// Other cells are untouched and stay byte-identical. The modified normals are
/// what `interfaceCurvature` reads, so the curvature (and the CSF force) near
/// the wall reflects the wetting condition instead of the unconstrained
/// gradient.
struct ContactAngleWall
{
    label patch = -1;
    scalar thetaDeg = 90.0;
};

/// Return the normal field with the wetting condition imposed on the
/// wall-adjacent interface cells of the listed patches.
Field<Vector> applyContactAngle(const polyMesh& mesh, const Field<Vector>& normal,
                                const std::vector<ContactAngleWall>& walls);

struct ContactAngleState
{
    int cells = 0;              ///< wall-adjacent cells carrying an interface
    scalar meanCos = 0;         ///< mean of -n . nw over those cells
    scalar maxDeviation = 0;    ///< max |(-n . nw) - cos(theta)|
    Field<scalar> cosTheta;     ///< -n . nw on those cells, 0 elsewhere
};

/// Measure the wetting condition on the wall-adjacent interface cells of the
/// listed patches. An applied field reads maxDeviation = 0 to round-off.
ContactAngleState contactAngleState(const polyMesh& mesh, const Field<Vector>& normal,
                                    const std::vector<ContactAngleWall>& walls);

} // namespace cf::vof
