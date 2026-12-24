#pragma once

// 5.659 (P1-11): spatial transport of population-balance moments. The 0D
// MixturePbm kernel is lifted to a 3D field solve: M0..M3 are advected by the
// solver flux, diffused with D, and driven by the same nucleation/breakage
// source used by the mixturePbm closure. Mass (M1) conservation is reported
// over the domain.

#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

struct SpatialPbmConfig
{
    bool enabled = false;
    scalar diffusivity = 1e-5;
    scalar d0 = 1e-4;
    scalar alpha0 = 0.01;
    scalar J = 0.0;
    scalar breakage = 0.0;
    scalar nFrag = 2.0;
    scalar dt = 1e-3;
    int steps = 1;
    std::string inletPatch;
    scalar inletValue = -1.0; // <0: use alpha0
};

SpatialPbmConfig spatialPbmFromCase(const Dictionary& caseDict);

struct SpatialPbmResult
{
    std::vector<Field<scalar>> moments; // 4 fields, M0..M3
    scalar volumeIntegralM0 = 0;
    scalar volumeIntegralM1 = 0;
    scalar massInitial = 0;
    scalar massFinal = 0;
    scalar massError = 0;
    bool valid = false;
};

SpatialPbmResult solveSpatialPbm(const polyMesh& mesh,
                                 const surfaceScalarField& phi,
                                 const SpatialPbmConfig& cfg);

} // namespace cf
