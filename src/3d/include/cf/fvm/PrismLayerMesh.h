#pragma once
#include <string>
#include "cf/common/Vector.h"

namespace cf
{
/// 5.656 (P1-14): structured flat-plate inflation mesh writer. A rectangular
/// base surface [lo.x,lo.y] x [hi.x,hi.y] at z=lo.z is triangulated (nx*ny
/// quads -> 2*nx*ny triangles) and extruded through nLayers prism layers with
/// geometric growth (firstHeight, growthRatio). The result is a Gmsh 2.2 ASCII
/// mesh of linear 6-node prisms that the existing gmsh loader and 3D solvers
/// consume directly.
struct PrismLayerOptions
{
    Vector lo{0.0, 0.0, 0.0};
    Vector hi{1.0, 1.0, 0.1};
    int nx = 4;
    int ny = 2;
    double firstHeight = 0.01;
    double growthRatio = 1.2;
    int nLayers = 3;
    std::string output = "prismLayer.msh";
};

/// Returns total inflated thickness (sum of all layer heights).
double writePrismLayerGmsh(const PrismLayerOptions& opt);
} // namespace cf
