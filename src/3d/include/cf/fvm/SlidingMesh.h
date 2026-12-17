#pragma once

#include <string>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.501 (S1): transient sliding mesh -- rotating zone + conservative
/// azimuthal-overlap interface (the role of OpenFOAM's AMI / Fluent's sliding
/// mesh interface).
///
/// Two conforming full-ring zones share the cylindrical surface r = r_m: the
/// rotor mesh is turned rigidly by omega*dt per step (MeshMotion.h), while the
/// stator stays still. After any turn the rotor interface faces no longer line
/// up with the stator interface faces, so the coupling is built from the
/// azimuthal overlap of each rotor face's angular interval with the stator
/// faces' intervals:
///
///     w_ij = overlap(theta_i(target), theta_j(donor)) / width_i
///
/// The weights are row-stochastic (sum_j w_ij = 1, so a constant field is
/// transferred exactly) and conservative with the face areas as measure
/// (sum_i area_i w_ij = area_j: the integral of the field is preserved).
/// Faces are planar chordal quads of the annular mesh (AnnularMesh.h), so the
/// angular interval of a face is the exact span of its vertices; overlapping
/// intervals on the circle are summed over the 2*pi shifts.
struct SlidingInterfaceFace
{
    scalar theta = 0;   // face-centre angle [rad], in [0, 2*pi)
    scalar width = 0;   // angular half-extent * 2 [rad]
    scalar radius = 0;  // face-centre radius from the axis [m]
    scalar area = 0;    // |Sf| [m2]
    label cell = -1;    // owner cell of the face
    label face = -1;    // mesh face index
};

struct SlidingInterface
{
    std::vector<SlidingInterfaceFace> donor;   // side A faces
    std::vector<SlidingInterfaceFace> target;  // side B faces
    // weight[i][j]: target face i takes donor face j with weight w_ij
    std::vector<std::vector<scalar>> weight;
};

/// Build the overlap weights between `donorPatch` of `donorMesh` and
/// `targetPatch` of `targetMesh`. Both patches must be full-ring cylindrical
/// faces around `axis` through `origin` at the same radius (within 1e-6) and
/// each target face must be covered by the donor faces.
SlidingInterface buildSlidingInterface(const polyMesh& donorMesh,
                                       const std::string& donorPatch,
                                       const polyMesh& targetMesh,
                                       const std::string& targetPatch,
                                       const Vector& axis, const Vector& origin);

/// Transfer donor-cell values onto the target faces: v_i = sum_j w_ij phi_j.
std::vector<scalar> transferSliding(const SlidingInterface& itf,
                                    const Field<scalar>& donorCellValues);

/// Diagnostics: largest |row sum - 1|, the area-weighted integral on both
/// sides, and the relative conservation error of the transfer.
struct SlidingTransferStats
{
    scalar rowError = 0;
    scalar areaDonor = 0, areaTarget = 0;
    scalar integralDonor = 0, integralTarget = 0;
    scalar conservationError = 0;
    scalar minValue = 0, maxValue = 0; // over the transferred target values
};

SlidingTransferStats slidingTransferStats(const SlidingInterface& itf,
                                          const Field<scalar>& donorCellValues,
                                          const std::vector<scalar>& targetValues);

} // namespace cf
