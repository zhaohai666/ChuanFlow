#pragma once

#include <string>
#include <vector>

#include "cf/common/Vector.h"
#include "cf/fvm/StlGeometry.h"

namespace cf
{

/// 5.670–5.705 (BRAPSTEP, P1-14 CAD/B-rep import): planar + circular-arc /
/// cylindrical / conical subset of an ISO 10303-21 (STEP Part 21) B-rep solid,
/// triangulated for the 3D mesh front-end.
///
/// Scope (what is read):
///   MANIFOLD_SOLID_BREP -> CLOSED_SHELL -> ADVANCED_FACE (one
///   FACE_OUTER_BOUND plus optional FACE_INNER_BOUND holes on PLANE faces ->
///   EDGE_LOOP -> ORIENTED_EDGE -> EDGE_CURVE on a LINE or a full/partial
///   CIRCLE) with surface PLANE, CYLINDRICAL_SURFACE, CONICAL_SURFACE,
///   a bound-free closed SPHERICAL_SURFACE/TOROIDAL_SURFACE face, a
///   SPHERICAL_SURFACE cap/hemisphere bounded by one full CIRCLE or spherical
///   zone bounded by two coaxial full CIRCLEs (aligned angular frames and equal
///   boundary discretisation), and since 5.740 (SURFSWEEP) the two swept
///   surfaces: SURFACE_OF_LINEAR_EXTRUSION on a CIRCLE swept curve whose axis
///   aligns with the extrusion vector, and SURFACE_OF_REVOLUTION on a LINE
///   generator lying in an axial half-plane (both bounded by two coaxial
///   circular bounds joined by seam LINEs); and since 5.741 (OFFSETSURF) an
///   OFFSET_SURFACE over an analytic basis (PLANE shifted along its normal,
///   CYLINDRICAL/SPHERICAL radius + distance, CONICAL base radius +
///   distance/cos(semi-angle), TOROIDAL minor radius + distance), resolved to
///   the equivalent analytic surface and tessellated by the same branches;
///   and since 5.742 (BSPLINE) a non-rational B_SPLINE_CURVE_WITH_KNOTS edge
///   on a PLANE loop (de Boor evaluation, adaptive chord-height sampling)
///   and on SURFACE_OF_LINEAR_EXTRUSION as a planar profile perpendicular to
///   the extrusion vector (strip between two translated B-spline bounds
///   joined by seam LINEs); and since 5.743 (NURBS) the rational
///   RATIONAL_B_SPLINE_CURVE written as a STEP complex entity instance
///   (B_SPLINE_CURVE + B_SPLINE_CURVE_WITH_KNOTS + RATIONAL_B_SPLINE_CURVE
///   [+ BOUNDED_CURVE / CURVE / GEOMETRIC_REPRESENTATION_ITEM /
///   REPRESENTATION_ITEM('name')]), evaluated by homogeneous de Boor with
///   positive finite weights, sharing the same PLANE-loop edge and extrusion
///   profile paths (boundary weights must match the swept profile); and since
///   5.744 (BSSURF) a bound-free closed B_SPLINE_SURFACE_WITH_KNOTS face
///   (closed in both parameter directions with coincident seam control rows
///   and columns, no bounds, u_closed and v_closed .T.), evaluated by
///   tensor-product de Boor on a uniform per-knot-span grid doubled until a
///   5-point cell flatness test passes tol/2, wrapped in both directions and
///   oriented by positive signed volume; and since 5.745 (NURBSURF) the
///   rational RATIONAL_B_SPLINE_SURFACE written as a STEP complex entity
///   instance (B_SPLINE_SURFACE + B_SPLINE_SURFACE_WITH_KNOTS +
///   RATIONAL_B_SPLINE_SURFACE((weights)) [+ BOUNDED_SURFACE / SURFACE /
///   GEOMETRIC_REPRESENTATION_ITEM / REPRESENTATION_ITEM('name')]), evaluated
///   by homogeneous tensor-product de Boor with a positive finite weight grid
///   matching the control net and coincident seam control points and weights.
///   and since 5.746 (BSREV) a SURFACE_OF_REVOLUTION whose swept_curve is a
///   non-rational or rational B-spline meridian generator in an axial
///   half-plane, revolved between two full coaxial circular bounds and two
///   matching seam B-spline copies (monotone axial coordinate and radius
///   bounded by the endpoint circle radii); and since 5.747 (BSPOLE) a
///   bound-free pole-closed B_SPLINE_SURFACE_WITH_KNOTS or
///   RATIONAL_B_SPLINE_SURFACE (u periodic, v clamped at both ends with
///   coincident pole control columns, non-coincident poles and no collapsed
///   interior control row/column), tessellated by the same adaptive grid with
///   one triangle per pole cell; and since 5.748 (BSTRIM) bound-carrying
///   trimmed B-spline / rational B-spline faces whose FACE_OUTER_BOUND and
///   FACE_BOUND loops carry SURFACE_CURVE + PCURVE axis-aligned rectangular
///   parameter bounds (aligned to surface knot breaks, optional inner holes),
///   tessellated with global per-surface adaptive subdivisions; and since
///   5.749 (BREPASM) the AP214/AP210 assembly product structure
///   NEXT_ASSEMBLY_USAGE_OCCURRENCE -> PRODUCT_DEFINITION_SHAPE ->
///   SHAPE_DEFINITION_REPRESENTATION -> ADVANCED_BREP_SHAPE_REPRESENTATION
///   with REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION whose
///   ITEM_DEFINED_TRANSFORMATION holds the parent/child AXIS2_PLACEMENT_3D
///   frames, composing a rigid placement per solid instance (including nested
///   subassemblies) and reporting non-identity instances as `placedSolids`.
///   Vertices VERTEX_POINT ->
///   CARTESIAN_POINT, directions DIRECTION / VECTOR. Circular loop boundaries
///   (cap faces) are discretised with chord sagitta <= tolerance; a
///   cylindrical/conical/swept lateral face (full or partial circular bounds
///   sharing one angular interval) is tessellated between its two circular
///   bounds with the same angular count.
///   `segments = clamp(ceil(span/(2*acos(1-tol/r))), 1, 4096)`. Multiple
///   MANIFOLD_SOLID_BREP solids in one file are tessellated into one STL and
///   reported separately (`solids`); without a NAUO product structure all
///   geometry stays bit-exact in its original coordinates.
///
/// Every face loop is projected into its own plane and ear-clipped (concave
/// polygons included, collinear vertices dropped); planar inner loops are
/// merged with zero-width bridges and triangulated as a polygon with holes;
/// holes must lie inside the outer loop and must not overlap. The triangle winding
/// follows (face sameSense, bound orientation, loop signed area) so a valid
/// solid comes out with outward normals and a positive signed volume.
///
/// What is refused loudly (not silently approximated):
///   - bound-carrying or trimmed B-spline/NURBS surfaces, other curved surfaces, oblique
///     extrusions, extrusions of non-CIRCLE/B-spline profiles, revolutions
///     of non-LINE/non-B-spline profiles, generators perpendicular to the
///     axis or collapsing the radius to the axis, generators outside an axial
///     plane or non-monotone along the axis, B-spline generator radius
///     exceeding the circular bounds or seam curves not matching the generator,
///     offset surfaces with a non-analytic or nested OFFSET_SURFACE basis,
///     offsets whose distance collapses a basis radius to <= 0,
///   - B-spline profiles that leave the extrusion-perpendicular plane, profi-
///     les/bounds whose knots, degree or control points do not agree, non-
///     planar B-spline edges whose vertices miss the curve endpoints,
///     malformed knot vectors or multiplicities, rational weights whose
///     count or sign/finiteness is invalid or whose top-bound weights differ
///     from the swept profile, B-spline surfaces carrying bounds, not closed
///     in both directions or with mismatched seam control rows/columns or
///     weights, pole-closed surfaces with unclamped pole knots, split pole
///     columns, coincident poles or collapsed interior rows/columns, rational
///     surfaces with a malformed/non-positive weight grid, trimmed loops that
///     are non-rectangular, off knot breaks, outside/overlapping holes or whose
///     PCURVE/3D curve is missing, malformed or off the surface,
///   - assembly structures with a cycle, missing/conflicting placement
///     (ITEM_DEFINED_TRANSFORMATION / REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION),
///     non-axis2 ITEM_DEFINED_TRANSFORMATION frames, malformed NAUO links
///     or product-definition links, solids outside the assembly hierarchy,
///     or a non-identity representation placement,
///   - spherical faces with more than two circle bounds or partial arcs,
///     spherical zones whose two circles are not coaxial/aligned or whose
///     boundary segment counts differ, bound-carrying toroidal faces (only
///     whole closed ring tori are tessellated), torus minor radius >= major radius,
///   - other non-linear edges (ELLIPSE, ...),
///   - inner bounds on curved faces, holes outside the outer loop or overlapping,
///   - circular bounds with mismatched angular intervals, mismatched radii/stations,
///   - OPEN_SHELL / SHELL_BASED_SURFACE_MODEL / FACETED_BREP (other solids),
///   - complex-entity instances other than the rational B-spline curve above
///     (`#id = ( A() B() )`), missing references,
///   - vertices outside the face plane (beyond tolerance),
///   - degenerate faces (zero area) and non-simple loops (no ear found),
///   - edges whose two vertices do not lie along their LINE,
///   - loops whose end vertex does not meet the next edge's start.
struct BrepImportResult
{
    int solids = 0;
    int faces = 0;
    int planarFaces = 0;
    int cylindricalFaces = 0;
    int sphericalFaces = 0;
    int toroidalFaces = 0;
    int extrudedFaces = 0;   // 5.740: SURFACE_OF_LINEAR_EXTRUSION (CIRCLE profile)
    int revolvedFaces = 0;   // 5.740/5.746: SURFACE_OF_REVOLUTION (LINE/B-spline generator)
    int offsetFaces = 0;     // 5.741: OFFSET_SURFACE over an analytic basis
    int splineEdges = 0;     // 5.742/5.743/5.746: B-spline (rational/complex) edges
    int splineSurfaces = 0;  // 5.744/5.745/5.747/5.748: closed, pole-closed or trimmed B-spline (rational) surface faces
    int trimmedFaces = 0;    // 5.748: bound-carrying trimmed B-spline face patches
    int placedSolids = 0;    // 5.749: assembly instances with a non-identity placement
    int circleEdges = 0;
    int edges = 0;
    int vertices = 0;
    int triangles = 0;
    int points = 0;   // welded unique triangle vertices
    scalar area = 0;
    scalar volume = 0;
    Vector bboxMin = Vector::zero();
    Vector bboxMax = Vector::zero();
    std::vector<StlTriangle> tris;
};

/// Parse an ASCII STEP Part 21 file containing planar-faceted
/// MANIFOLD_SOLID_BREP solids and triangulate every face. `tolerance` is the
/// absolute length used for vertex welding, loop closure and planarity.
BrepImportResult importStepBrep(const std::string& path, scalar tolerance);

} // namespace cf