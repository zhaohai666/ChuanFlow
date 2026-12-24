#pragma once

// 5.659 (P1-9): solver diagnostics wired into the 1D/3D main solvers.
// Every function here is a real field-level operation on the solver's own
// mesh/fields; the apps only parse the case block and call them, so the
// diagnostics can be checked directly and also run inside simpleFoam/pisoFoam.

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"
#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{

struct AdaptiveDtConfig
{
    bool enabled = false;
    scalar maxCo = 0.5;
    scalar minDt = 1e-8;
    scalar maxDt = 1.0;
    scalar maxIncrease = 1.5;
};
AdaptiveDtConfig adaptiveDtFromDict(const Dictionary& d, bool present);

/// Max cell Courant number from the solver's face flux: 0.5*dt*sum|phi|/V.
scalar maxCourant(const polyMesh& mesh, const surfaceScalarField& phi, scalar dt);

/// Next dt from the adaptive controller: grow toward maxCo (capped by
/// maxIncrease), shrink when maxCo is exceeded, then clamp to [minDt,maxDt].
scalar nextAdaptiveDt(const AdaptiveDtConfig& cfg, scalar dt, scalar co);

struct ForceCoeffs
{
    Vector force{0, 0, 0};
    scalar cd = 0, cl = 0, area = 0;
};

/// Pressure + wall-shear force on a wall patch, integrated from the solver
/// fields. Pressure acts as -p*Sf (Sf points out of the fluid into the wall);
/// viscous shear uses (nu + nutWall) U_t/ y with the model's wall viscosity
/// when a turbulence model is present.
ForceCoeffs computeForceCoeffs(const polyMesh& mesh,
                               const volVectorField& U,
                               const volScalarField& p,
                               scalar nu,
                               const RansModel* turb,
                               const std::string& patchName,
                               scalar rho,
                               const Vector& freestream,
                               const Vector& liftDir,
                               scalar aRef);

struct ErrorStats
{
    scalar mean = 0, max = 0, p95 = 0;
};

/// Gradient-jump error indicator on a cell scalar field: for every cell the
/// maximum jump to an internal neighbour, normalised by the field range.
Field<scalar> jumpErrorIndicator(const polyMesh& mesh,
                                 const Field<scalar>& field,
                                 ErrorStats& stats);

struct YPlusStats
{
    scalar mean = 0, max = 0;
    label faces = 0;
};

/// y+ on the wall faces of the mesh: from the turbulence model when present,
/// otherwise from the same WallState inversion with molecular viscosity.
YPlusStats wallYPlusStats(const polyMesh& mesh,
                          const volVectorField& U,
                          scalar nu,
                          const RansModel* turb);
Field<scalar> wallYPlusField(const polyMesh& mesh,
                             const volVectorField& U,
                             scalar nu,
                             const RansModel* turb,
                             YPlusStats* stats = nullptr);

struct DiagnosticsConfig
{
    bool version = false;
    bool errorEstimate = false;
    std::string errorField = "p";
    bool forceCoeffs = false;
    std::vector<std::string> forcePatches;
    scalar rho = 1, aRef = 1;
    Vector freestream{1, 0, 0};
    Vector liftDir{0, 1, 0};
    bool outputTime = false;
    scalar outputInterval = 0;
    std::string outputDir = "postProcessing";
    bool yPlus = false;
    AdaptiveDtConfig adaptive;
    /// Time-averaged force coefficients carried across steps (transient).
    mutable Vector forceAccum{0, 0, 0};
    mutable scalar timeAccum = 0;
    mutable label samples = 0;
};

/// Parse the diagnostics blocks from a case dictionary. Unknown words in
/// scalar diagnostics and non-positive intervals are rejected at load time.
DiagnosticsConfig diagnosticsFromCase(const Dictionary& caseDict);

/// ChuanFlow library version reported by the version diagnostic.
std::string chflowVersion();

} // namespace cf
