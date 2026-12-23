#pragma once

#include <string>
#include <vector>

#include "cf/common/Vector.h"

namespace cf
{

/// 5.590 (PATCHMAP, P1-14 non-conformal interface mapping): exact area-overlap
/// mapping between two planar convex patches discretised into `nu x nv`
/// parallelogram faces:
///     x(i,j) = origin + (i/nu) u + (j/nv) v
/// (cells are the unit squares in (xi,eta) mapped linearly). The donor and
/// receiver planes must be parallel (either normal orientation); their in-plane
/// grids may be translated, rotated and refined arbitrarily.
///
/// For every donor/receiver face pair the overlap polygon is obtained by
/// clipping the projected donor quad against the receiver quad in the receiver
/// plane; its area A_ij gives
///   receiverValue_j = sum_i A_ij / area_j * donorValue_i
/// (and the reversed donorValue_i = sum_j A_ij / area_i * receiverValue_j).
/// With full coverage the two directions conserve the interface integral
/// sum area*value exactly; partial coverage is reported explicitly.
struct PatchSpec
{
    Vector origin = Vector::zero();
    Vector u = Vector::zero(); // full edge vector (m), nonzero
    Vector v = Vector::zero(); // full edge vector (m), nonzero, independent
    int nu = 0;                // faces along u, >= 1
    int nv = 0;                // faces along v, >= 1
    std::vector<scalar> values; // optional face values (nu*nv in i-fastest order)

    void validate(const std::string& role) const;
    int faceCount() const { return nu * nv; }
    int faceIndex(int i, int j) const { return j * nu + i; }
    scalar area() const { return mag(cross(u, v)); }
    scalar faceArea() const { return area() / static_cast<scalar>(nu * nv); }
    Vector point(int i, int j) const
    {
        return origin + u * (static_cast<scalar>(i) / static_cast<scalar>(nu))
               + v * (static_cast<scalar>(j) / static_cast<scalar>(nv));
    }
    Vector centroid(int i, int j) const
    {
        return origin + u * ((static_cast<scalar>(i) + 0.5) / static_cast<scalar>(nu))
               + v * ((static_cast<scalar>(j) + 0.5) / static_cast<scalar>(nv));
    }
};

struct PatchMappingResult
{
    int donorFaces = 0;
    int receiverFaces = 0;
    // Row-major [j*nDonor + i]. `toReceiver` is normalised by receiver face
    // area (consistent average), `toDonor` by donor face area.
    std::vector<scalar> overlapArea; // A_ij, row-major [j*nDonor + i]
    std::vector<scalar> toReceiver;  // A_ij / receiver_face_area (row-major)
    std::vector<scalar> toDonor;     // A_ij / donor_face_area (row-major)
    std::vector<scalar> receiverCoverage; // sum_i A_ij / receiver_face_area
    std::vector<scalar> donorCoverage;    // sum_j A_ij / donor_face_area
    scalar donorArea = 0;
    scalar receiverArea = 0;
    scalar overlapAreaTotal = 0;
    scalar donorCoverageTotal = 0;
    scalar receiverCoverageTotal = 0;
};

/// Build the exact planar overlap mapping. Throws cfFatal for non-parallel
/// planes, degenerate patch edges or invalid face counts.
PatchMappingResult buildPatchMapping(const PatchSpec& donor,
                                     const PatchSpec& receiver);

/// Consistent receiver values from donor values (empty if donor.values empty).
std::vector<scalar> mapDonorToReceiver(const PatchMappingResult& map,
                                       const PatchSpec& donor,
                                       const PatchSpec& receiver);
/// Consistent donor values from receiver values (empty if receiver.values empty).
std::vector<scalar> mapReceiverToDonor(const PatchMappingResult& map,
                                       const PatchSpec& donor,
                                       const PatchSpec& receiver);

} // namespace cf
