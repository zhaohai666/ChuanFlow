#pragma once

#include <string>
#include <vector>

#include "cf/common/Vector.h"

namespace cf
{

/// 5.591 (STLREPAIR, P1-14 CAD import/geometry repair): repair of a rigid
/// triangulated ASCII STL surface. The repair pipeline is fully deterministic:
///   1. weld coincident vertices within `tolerance` (spatial hash);
///   2. drop degenerate facets (repeated vertex or zero area);
///   3. drop duplicate facets (same three welded vertices, any order);
///   4. orient every connected component consistently across shared edges and
///      flip closed components whose signed volume is negative.
/// Diagnostics report raw/welded vertex and triangle counts, removed facets,
/// connected components, open and non-manifold edges, orientation flips,
/// surface area, signed volume, bounding box and closed/watertight status.
struct StlTriangle
{
    Vector a = Vector::zero();
    Vector b = Vector::zero();
    Vector c = Vector::zero();
};

struct StlGeometryStats
{
    int trianglesIn = 0;
    int verticesRaw = 0;
    int verticesWelded = 0;
    int droppedDegenerate = 0;
    int droppedDuplicate = 0;
    int orientationFlips = 0;
    int trianglesOut = 0;
    int verticesUsed = 0;
    int components = 0;
    int edges = 0;
    int openEdges = 0;
    int nonManifoldEdges = 0;
    bool closed = false;
    bool watertight = false;
    scalar area = 0;
    scalar volume = 0;
    Vector bboxMin = Vector::zero();
    Vector bboxMax = Vector::zero();
};

struct StlRepairResult
{
    std::vector<StlTriangle> triangles;
    StlGeometryStats stats;
};

/// Parse an ASCII STL file. Loudly rejects binary input, malformed facet
/// structure, non-finite coordinates and files without facets.
std::vector<StlTriangle> readAsciiStl(const std::string& path);

/// Repair the triangle soup with vertex welding tolerance `tolerance` (> 0).
StlRepairResult repairStl(const std::vector<StlTriangle>& raw, scalar tolerance);

/// Write the repaired triangles as ASCII STL.
void writeAsciiStl(const std::string& path, const std::vector<StlTriangle>& tris);

} // namespace cf
