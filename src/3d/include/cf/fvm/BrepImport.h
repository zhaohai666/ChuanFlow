#pragma once

#include <string>
#include <vector>

#include "cf/common/Vector.h"
#include "cf/fvm/StlGeometry.h"

namespace cf
{

/// 5.670/5.701 (BRAPSTEP, P1-14 CAD/B-rep import): planar + full circular
/// cylindrical subset of an ISO 10303-21 (STEP Part 21) B-rep solid,
/// triangulated for the 3D mesh front-end.
///
/// Scope (what is read):
///   MANIFOLD_SOLID_BREP -> CLOSED_SHELL -> ADVANCED_FACE (one
///   FACE_OUTER_BOUND -> EDGE_LOOP -> ORIENTED_EDGE -> EDGE_CURVE on a LINE
///   or a full CIRCLE) with surface PLANE, CYLINDRICAL_SURFACE or CONICAL_SURFACE
///   (AXIS2_PLACEMENT_3D), vertices VERTEX_POINT -> CARTESIAN_POINT,
///   directions DIRECTION / VECTOR. Circular loop boundaries (cap faces) are
///   discretised with chord sagitta <= tolerance; a cylindrical/conical lateral face
///   (full or partial circular bounds sharing one angular interval) is
///   tessellated between its two circular bounds with the same angular count. `segments = max(8, ceil(2*pi/(2*acos(1-tol/r))))` (capped 4096).
///
/// Every face loop is projected into its own plane and ear-clipped (concave
/// polygons included, collinear vertices dropped); the triangle winding
/// follows (face sameSense, bound orientation, loop signed area) so a valid
/// solid comes out with outward normals and a positive signed volume.
///
/// What is refused loudly (not silently approximated):
///   - other curved surfaces (SPHERICAL_SURFACE, TOROIDAL_SURFACE,
///     B-spline/NURBS/revolved/extruded/offset surfaces) and partial circle arcs,
///   - other non-linear edges (ELLIPSE, B_SPLINE_CURVE_WITH_KNOTS, ...),
///   - faces with an inner bound (holes) or more than one bound,
///   - OPEN_SHELL / SHELL_BASED_SURFACE_MODEL / FACETED_BREP (other solids),
///   - complex-entity instances `#id = ( A() B() )`, missing references,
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