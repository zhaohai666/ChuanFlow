#pragma once

#include <optional>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// 5.659 (P1-16): conforming local refinement of an arbitrary polyhedral mesh.
/// Every marked cell is decomposed around its cell centre into tetrahedra, one
/// per face-triangle of its face-centre fan. An unmarked neighbour's shared
/// face is triangulated into the same face-centre fan, so the refined and
/// unrefined sides meet on identical triangular faces with no hanging nodes.
/// The operator preserves the closed volume and the boundary patch identity of
/// every inherited face; it does not require the mesh to be hexahedral.
struct PolyhedralAmrOptions
{
    bool all = false;
    Vector boxLo = Vector::zero();
    Vector boxHi = Vector::zero(); // cell-centre box when all == false
};

struct PolyhedralAmrResult
{
    std::optional<polyMesh> mesh;
    label originalCells = 0;
    label selectedCells = 0;
    label newCells = 0;
    label newPoints = 0;
    label newFaces = 0;
    label newInternalFaces = 0;
    label newBoundaryFaces = 0;
    scalar originalVolume = 0;
    scalar newVolume = 0;
    scalar volumeError = 0;
    scalar originalBoundaryArea = 0;
    scalar newBoundaryArea = 0;
    scalar minVolume = 0;
};

class PolyhedralAmr
{
public:
    static std::vector<char> selectByBox(const polyMesh& mesh,
                                         const Vector& lo, const Vector& hi);
    static PolyhedralAmrResult refine(const polyMesh& mesh,
                                      const std::vector<char>& selected);
    static PolyhedralAmrOptions parse(const Dictionary& dict);
};

} // namespace cf
