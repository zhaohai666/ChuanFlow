#pragma once

// 5.659 (P1-18): far-field acoustics sampled from the 3D flow time loop.
// pisoFoam samples the resolved pressure/velocity fields on probes, observers
// and wall patches at every time step; finish() evaluates compact FWH loading,
// Lighthill quadrupole and broadband probe spectra from that field history.
// The standalone fwh/quadrupole/broadband apps remain the analytical point
// evaluators; this module is the field-time-sampling path.

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

struct AcousticConfig
{
    bool enabled = false;
    std::vector<Vector> probes;
    std::vector<Vector> observers;
    scalar c = 343.0;
    scalar rho0 = 1.2;
    scalar pref = 2e-5;
    std::string outputDir = "postProcessing/acoustics";
    bool fwh = true;
    bool quadrupole = true;
    bool broadband = true;
    label sampleStride = 1;
};

AcousticConfig acousticsFromCase(const Dictionary& caseDict);

struct AcousticRecord
{
    scalar t = 0;
    std::vector<scalar> probeP;
    Vector wallForce{0, 0, 0};
    scalar quadrupoleI = 0; // integral rho u_i u_j dV -> traced as (xx,yy,zz,xy,xz,yz)
    scalar quadIxx = 0, quadIyy = 0, quadIzz = 0;
    scalar quadIxy = 0, quadIxz = 0, quadIyz = 0;
};

struct AcousticSummary
{
    label samples = 0;
    scalar fwhRms = 0, quadRms = 0;
    scalar broadbandSpl = 0, peakFreq = 0;
};

class AcousticSampler
{
public:
    explicit AcousticSampler(const AcousticConfig& cfg, const polyMesh& mesh);

    void sample(scalar t, const volScalarField& p, const volVectorField& U);

    /// Evaluate FWH/quadrupole/broadband from the sampled history, write CSV
    /// files under outputDir and return scalar summaries for the log.
    AcousticSummary finish() const;

private:
    AcousticConfig cfg_;
    std::vector<label> probeCells_;
    std::vector<label> wallFaces_;
    std::vector<Vector> wallSf_;
    std::vector<label> wallOwner_;
    std::vector<scalar> cellVol_;
    label sched_ = 0;
    std::vector<AcousticRecord> hist_;
};

} // namespace cf
