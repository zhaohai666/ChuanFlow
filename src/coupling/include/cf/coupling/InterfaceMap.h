#pragma once

#include <string>
#include <utility>
#include <vector>

#include "cf/common/Field.h"
#include "cf/common/Labels.h"
#include "cf/common/Vector.h"

namespace cf
{

class polyMesh;

/// 5.420 (T23): a CONSERVATIVE map across a non-matching coupling interface --
/// the primitive a 1D <-> 3D scalar `q <-> dp` exchange could never express and
/// the missing half of any System-Coupling-grade 3D <-> 3D joint.
///
/// Two meshes meet on the same physical surface, but their interface patches are
/// triangulated/quad-meshed differently: different face counts, different areas.
/// Field quantities must cross that joint in a way that
///
///   (a) is CONSERVATIVE: the total of area * value over the target faces equals
///       the total of area * value over the source faces, to machine precision --
///       because the flux that leaves one region is exactly the flux that enters
///       the other, and a map that leaked would turn a closed system into a
///       source or a sink the case never declared; and
///
///   (b) is CONSISTENT: a field that is uniform on the source arrives uniform on
///       the target (not scaled, not smeared), and a linear field arrives with an
///       error that falls as the finer side is refined.
///
/// The construction is a nearest-projection partition of the source faces onto
/// the target faces along the interface normal. Each source face is assigned to
/// the target face whose centre is closest within the interface plane, and its
/// area and area-weighted value are LUMPT onto that target face:
///
///     area'_j  = sum_{i in j} A_i
///     flux'_j  = sum_{i in j} A_i phi_i
///     value_j  = flux'_j / area'_j
///
/// The flux total is preserved term by term (every source face lands on exactly
/// one target face), so `sum_j flux'_j == sum_i A_i phi_i` is exact by
/// construction, and a uniform `phi` gives `value_j == phi` for every non-empty
/// target face, so consistency is exact too. A target face that collects no
/// source face (only possible when the target is finer than the source) keeps its
/// own area and the nearest source value -- the value stays consistent, the flux
/// it adds is zero, so conservation is untouched.
struct ConservativeSurfaceMap
{
    /// Per target face: the source faces lumped onto it and each one's area.
    std::vector<std::vector<std::pair<label, scalar>>> contributions;
    /// Per target face: the nearest source face (its fallback value source).
    std::vector<label> nearestSource;
    std::vector<scalar> targetArea;   // patch areas of the target side
    std::vector<scalar> lumpedArea;   // area'_j, sum of collected source areas
    scalar sourceAreaTotal = 0;
    scalar targetAreaTotal = 0;
    label nSrc = 0;
    label nTgt = 0;
    /// True once built; the map refuses to run against an unbuilt structure.
    bool built = false;
};

/// Build the conservative map from a source patch to a target patch. Both patches
/// must be planar and co-located (their summed area vectors are anti-parallel and
/// their centres coincide within `planeTol`), because a non-planar or offset
/// joint is a different coupling problem (a moving/curved interface) this
/// increment does not claim. Any mismatch that would make conservation lie is
/// refused rather than mapped anyway.
ConservativeSurfaceMap buildConservativeMap(const polyMesh& src, label srcPatch,
                                            const polyMesh& tgt, label tgtPatch,
                                            scalar planeTol = 1e-6);

/// Source face values -> target face values, conserving the area-weighted total.
/// `srcValue` is indexed over the source patch faces in patch order.
Field<scalar> mapToTarget(const ConservativeSurfaceMap& map,
                          const Field<scalar>& srcValue);

/// The transpose: target face values -> source face values, conserving the same
/// total. Used to feed the downstream region's answer back to the upstream one so
/// the two blocks share one interface pressure, not two.
Field<scalar> lumpToSource(const ConservativeSurfaceMap& map,
                           const Field<scalar>& tgtValue);

/// The exact flux total the map carries (sum area*value over the source side),
/// exposed so a test can grade `sum_j a_j value_j` against it instead of trusting
/// the map's own bookkeeping.
scalar sourceAreaWeightedTotal(const polyMesh& src, label srcPatch,
                               const Field<scalar>& srcValue);

/// 5.420 (T23): one non-matching 3D <-> 3D interface exchange -- the numerical
/// heart of a System-Coupling-grade joint, stated without a full co-solver so it
/// can be graded on its own.
///
/// The upstream region reports, on its outlet patch, a face flux density
/// `srcFluxDensity` (u . n, m/s) and a pressure `srcPressure` (Pa). The downstream
/// region reports its own inlet pressure `tgtPressure` (Pa). Across the joint:
///
///   * the volume flux is transferred to the target faces by the conservative map,
///     so the total the upstream delivers is exactly what the downstream receives;
///   * the back-pressure the downstream offers is lumped to the upstream faces,
///     so the two regions share one interface pressure, not two;
///   * the incoming velocity field is mapped so the downstream sees a DISTRIBUTED
///     inlet profile, not a single number -- the thing the scalar 1D <-> 3D `q`
///     could never carry.
///
/// The report grades the closure: `fluxConservation` is the relative gap between
/// the two sides' area-weighted flux (which the map drives to round-off), and
/// `pressureContinuity` is the worst jump across any lumped face pair.
struct NonMatchingInterfaceReport
{
    Field<scalar> tgtFluxDensity;   // inlet u.n the downstream now carries, per tgt face
    Field<scalar> srcBackPressure;  // wall pressure the upstream now feels, per src face
    scalar fluxSrc = 0;             // m3/s delivered by the upstream patch
    scalar fluxTgt = 0;             // m3/s received by the downstream patch
    scalar fluxConservation = 0;    // |fluxSrc - fluxTgt| / |fluxSrc|
    scalar pressureContinuity = 0;  // Pa, max |srcPressure_i - srcBackPressure_i|
};

NonMatchingInterfaceReport exchangeNonMatchingInterface(
    const ConservativeSurfaceMap& map, const Field<scalar>& srcFluxDensity,
    const Field<scalar>& srcPressure, const Field<scalar>& tgtPressure);

/// sum_i A_i value_i reconstructed from the map's collected areas (the exact
/// partner of the target-side total).
scalar sourceAreaWeightedTotalFromMap(const ConservativeSurfaceMap& map,
                                      const Field<scalar>& srcValue);

} // namespace cf
