#pragma once

// 5.659 (P1-14): mesh quality gate wired into the 3D main solvers. The
// checker inspects the actual polyMesh the solver is about to run on
// (negative/small volumes, zero faces, internal-face non-orthogonality and
// cell volume ratio) and either reports or refuses the case.

#include <string>

#include "cf/common/Dictionary.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

struct MeshQualityReport
{
    label cells = 0;
    label faces = 0;
    label negativeVolumes = 0;
    label zeroFaces = 0;
    scalar minVolume = 0;
    scalar maxVolume = 0;
    scalar volumeRatio = 0;
    scalar minFaceArea = 0;
    scalar maxNonOrthoDeg = 0;
    scalar meanNonOrthoDeg = 0;
    bool ok = true;
    std::string message;
};

MeshQualityReport checkPolyMeshQuality(const polyMesh& mesh);

struct MeshQualityGate
{
    bool enabled = false;
    scalar maxNonOrthoDeg = 85.0;
    scalar minVolume = 1e-15;
    scalar maxVolumeRatio = 1e8;
    bool abortOnFail = true;
};

MeshQualityGate meshQualityGateFromCase(const Dictionary& caseDict);
MeshQualityReport applyMeshQualityGate(const polyMesh& mesh, const MeshQualityGate& gate);

} // namespace cf
