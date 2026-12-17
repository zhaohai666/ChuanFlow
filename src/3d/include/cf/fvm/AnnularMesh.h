#pragma once

#include <string>

#include "cf/common/Dictionary.h"
#include "cf/common/Field.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.501 (S1/S2): structured full-ring annular-sector hex mesh.
///
/// The sliding-mesh and overset increments both need a rotating zone whose
/// geometry is analytic: an annulus r0 <= r <= r1 around a z-parallel axis
/// through (centre.x, centre.y), z0 <= z <= z1, split into (nr, nt, nz) cells
/// with vertices at theta_k = 2*pi*k/nt (the k = nt vertex coincides with
/// k = 0, so the ring closes on itself without a periodic patch).
///
/// Patches: `inner` (r = r0), `outer` (r = r1), `back` (z = z0) and `front`
/// (z = z1), with the types given in AnnularSpec. Cell `(i,k,l)` is centred on
/// the angular bisector theta = 2*pi*(k + 1/2)/nt; its exact centroid radius is
///   (2/3) cos(pi/nt) (r_i^2 + r_i r_{i+1} + r_{i+1}^2) / (r_i + r_{i+1}),
/// the area centroid of the chordal quad (the polyhedron the mesh builds).
///
/// The dictionary form read by `readAnnularSpec` is
///   zone { r (r0 r1); cells (nr nt nz); z (z0 z1); centre (cx cy); }
/// with `centre` optional (default 0 0). Every mesh is a single conforming
/// ring: no wedge/periodic patch, no multi-block interface, no non-conformal
/// faces.
struct AnnularSpec
{
    Vector centre = Vector::zero(); // z is ignored; the axis is (0,0,1)
    scalar r0 = 0, r1 = 1;
    scalar z0 = 0, z1 = 1;
    label nr = 1, nt = 8, nz = 1;
    std::string innerName = "inner", innerType = "wall";
    std::string outerName = "outer", outerType = "wall";
    std::string backName = "back", backType = "symmetry";
    std::string frontName = "front", frontType = "symmetry";
    void validate(const std::string& who) const;
};

AnnularSpec readAnnularSpec(const Dictionary& dict, const std::string& who);
polyMesh buildAnnularMesh(const AnnularSpec& spec);

} // namespace cf
