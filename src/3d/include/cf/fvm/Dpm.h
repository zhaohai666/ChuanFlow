#pragma once

#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/PolyMesh.h"

namespace cf
{

/// D8 increment 2: one-way Lagrangian particles in a solved 3D velocity field.
/// The carrier is frozen: particles sample U but never write momentum or
/// continuity back. This increment owns only the particle side.

/// One injection stream. By default every particle in it shares the same
/// diameter, density and launch state; streams are declared as `stream0{}
/// stream1{}` blocks inside `dpm{}` (multi-stream injection is already supported).
///
/// 5.663 (P1): two opt-in per-stream upgrades lift the single-diameter / single
/// direction launch to a spray:
///  - `sizeDistribution{ model rosinRammler|lognormal; meanDiameter; spread;
///    minDiameter; maxDiameter; }` samples each particle's diameter by
///    deterministic stratified inverse CDF (u_k=(k+0.5)/count), clamped to
///    [minDiameter,maxDiameter]:
///      * rosinRammler: F(d)=1-exp(-(d/dMean)^n),
///        d_k=dMean*(-ln(1-u_k))^(1/n);
///      * lognormal (5.686): meanDiameter is the median (geometric mean) d50,
///        spread is the geometric standard deviation sigma_g >= 1,
///        ln d ~ N(ln d50, ln(sigma_g)^2), d_k=d50*exp(ln(sigma_g)*z_k)
///        with z_k the standard-normal quantile of u_k.
///    No RNG seed: the k-th diameter is rebuilt from the declaration alone.
///  - `coneAngle <deg>` (FULL apex angle) spreads the launch direction over a
///    cone of half-angle theta=coneAngle/2 about the stream velocity axis, at
///    preserved speed. Deterministic golden-ratio spiral: f_k=(k+0.5)/count,
///    polar alpha_k=theta*sqrt(f_k) (uniform solid angle), azimuth
///    phi_k=2*pi*frac(k*0.6180339887498949). Absent both, the launch is the old
///    single diameter / single direction bit for bit.
struct DpmStream
{
    Vector point = Vector::zero();
    Vector velocity = Vector::zero();
    scalar diameter = 0;
    scalar density = 0;
    int count = 0;
    // 5.663 (P1): opt-in Rosin-Rammler size distribution.
    bool rosinRammler = false;
    // 5.686 (P1): opt-in lognormal size distribution (mutually exclusive).
    bool lognormal = false;
    scalar rrMeanDiameter = 0;  // dMean, m (>0)
    scalar rrSpread = 0;        // n, dimensionless (>0)
    scalar rrMinDiameter = 0;   // clamp lower bound, m (>=0)
    scalar rrMaxDiameter = 0;   // clamp upper bound, m (>min)
    // 5.663 (P1): opt-in full cone apex angle, degrees (>=0; 0 = no spread).
    scalar coneAngle = 0;
};

/// 5.500 (DPMHEAT): opt-in particle heat transfer and evaporation, declared as
/// a nested `heatTransfer{ ... }` block inside `dpm{}`. Absent keeps the
/// standing one-way/two-way path and its printed output byte-identical.
///
/// The gas-side heat transfer is the Ranz & Marshall (1952) sphere law with
/// the carrier temperature supplied either as a constant `carrierT` or as an
/// analytic linear field `carrierT + gradient . (x - reference)`:
///
///   Pr = gasCp * mu / gasK
///   Nu = 2 + 0.6 Re^(1/2) Pr^(1/3)
///   h  = Nu gasK / d,   A = pi d^2,   Qdot = h A (Tg - Tp)
///
/// `ranzMarshall` only: mass and diameter are held fixed and the particle
/// temperature relaxes by the exact exponential of the linear relaxation
///     Tp' = Tg + (Tp - Tg) exp(-dt h A / (m cp_p)).
///
/// `evaporation`: a subcooled particle (Tp < Tsat) heats by explicit Euler
///     Tp' = min(Tp + dt Qdot / (m cp_p), Tsat),
/// and once at Tsat it evaporates isothermally at the heat-limited rate
///     mDot = h A (Tg - Tsat) / latentHeat   (kg/s, Tg > Tsat; 0 otherwise),
///     m' = m - dt mDot,   d' = (6 m' / (pi rho_p))^(1/3).
/// When the mass is exhausted the particle becomes `evaporated` and its
/// evaporatedMass is the full initial mass. No energy/continuity source is
/// fed back to the carrier (the heat is one-way, documented boundary).
/// 5.571 (DPMRAD): optional grey-body radiative exchange of a particle with
/// large surroundings at `ambientT`:
///   Qrad = emissivity sigma A (ambientT^4 - Tp^4),  sigma = 5.670374419e-8
/// Declared as `radiation{ emissivity; ambientT; }` inside `heatTransfer{}`.
/// Absent leaves the 5.500/5.571 path byte-identical.  With it, the temperature
/// update is the implicit-Euler root of
///   m cp (T' - T)/dt = hA (Tg - T') + eps sigma A (Tamb^4 - T'^4),
/// solved by bisection (the left side is strictly increasing in T') rather
/// than the closed exponential of the linear-only path.
struct DpmRadiation
{
    bool enabled = false;
    scalar emissivity = 0; // 0 < eps <= 1
    scalar ambientT = 0;   // K, positive
};

/// 5.585 (DPMSPECIES): one declared liquid component inside a nested
/// `heatTransfer{ components{ name { ... } } }` table.  The particle carries a
/// component mass vector; at Tsat the vapour split uses constant relative
/// volatility alpha_i:
///   Z_i = (m_i / m) alpha_i / sum_j (m_j / m) alpha_j
///   L_mix = sum_i Z_i L_i,   mDot = Qdot / L_mix,   dm_i = dm Z_i
/// so the more volatile component is depleted first.  `latentHeat`/`Tsat`
/// stay the single-component path; components requires model evaporation and
/// at least two entries, massFraction summing to 1.
struct DpmComponent
{
    std::string name;
    scalar massFraction = 0; // > 0, sum over components = 1
    scalar latentHeat = 0;   // J/kg, > 0
    scalar volatility = 1;   // constant relative volatility alpha_i, > 0
};

struct DpmHeatTransfer
{
    bool enabled = false;
    std::string model = "ranzMarshall"; // ranzMarshall | evaporation
    scalar carrierT = 0;                // K at `reference`
    scalar particleT = 0;               // K initial particle temperature
    scalar gasK = 0;                    // W/(m K)
    scalar gasCp = 0;                   // J/(kg K)
    scalar particleCp = 0;              // J/(kg K)
    scalar latentHeat = 0;              // J/kg (evaporation)
    scalar Tsat = 0;                    // K (evaporation)
    Vector gradient = Vector::zero();   // K/m, carrier temperature slope
    Vector reference = Vector::zero();  // m
    DpmRadiation radiation;             // 5.571: optional radiative exchange
    std::vector<DpmComponent> components; // 5.585: optional multi-component
    bool multiComponent() const { return !components.empty(); }
};

/// 5.573 (DPMWALL): opt-in wall interaction with a normal restitution,
/// a deposition threshold and a kinetic erosion yield.
///
///   v_N = max(0, -u . n_in)          normal impact speed (n_in into fluid)
///   v_N < criticalVelocity          -> deposited (sticks, status wall)
///   otherwise, if erosion{} given:  yield = coefficient * v_N^exponent
///                                    eroded = min(m_p, m_p * yield)
///   restitution e > 0               -> u' = u - (1+e)(u.n)n (rebound)
///                                      e == 0 -> sticks (status wall)
/// A fully eroded particle becomes status eroded. With no wallInteraction{}
/// the standing wall path (stop on first wall hit) is byte-identical.
/// 5.578 (DPMECRC): optional E/CRC impact-angle erosion inside `erosion{}`:
///   ER = C * BH^(-0.59) * Fs * Vp^n * F(theta)
///   F(theta) = 5.40 theta - 10.11 theta^2 + 10.93 theta^3
///              - 6.33 theta^4 + 1.42 theta^5        (theta in radians)
///   theta = atan2(vN, sqrt(max(0, Vp^2 - vN^2)))    (0 grazing .. pi/2 normal)
/// where Vp = |u| is the impact speed and BH is the wall Brinell hardness.
/// `model normal` keeps the 5.573 yield = coefficient * vN^exponent verbatim.
struct DpmErosion
{
    bool enabled = false;
    std::string model = "normal"; // normal | eCrc
    scalar coefficient = 0; // dimensionless yield coefficient, >= 0 (C for eCrc, default 2.17e-7)
    scalar exponent = 0;    // > 0 (n for eCrc, default 2.41)
    scalar hardness = 0;    // BH, > 0 (eCrc only)
    scalar shapeFactor = 0; // Fs, > 0 (eCrc only)
};

struct DpmWallInteraction
{
    bool enabled = false;
    scalar restitution = 0;       // 0 <= e <= 1
    scalar criticalVelocity = 0;  // m/s, >= 0
    DpmErosion erosion;
};

/// One recorded wall impact (only when wallInteraction is enabled).
struct DpmWallImpact
{
    int id = 0;
    int step = 0;
    std::string wall;
    scalar vN = 0;
    scalar massBefore = 0;
    scalar erodedMass = 0;
    scalar restitution = 0;
    std::string outcome; // deposited | rebound | stick | eroded
    bool hasAngle = false; // 5.578: true only for the eCrc impact-angle model
    scalar angleRad = 0;
    scalar speed = 0;
};

/// The full `dpm{ ... }` declaration. `drag` currently accepts only the
/// published Schiller-Naumann sphere law; anything else is refused rather
/// than silently replaced.
struct DpmConfig
{
    std::vector<DpmStream> streams;
    scalar dt = 0;            // s
    int maxSteps = 0;
    scalar carrierRho = 0;    // kg/m3, needed by the particle Reynolds number
    Vector gravity = Vector::zero();
    std::string drag = "schillerNaumann";
    int reportEvery = 100;    // steps between trajectory samples
    int traceId = 0;          // particle whose trajectory is printed
    int traceSteps = 4;       // print EVERY step of this many first steps

    // Two-way option. Absent (the default) keeps the increment-2 one-way path
    // byte for byte: one frozen carrier solve and one trajectory pass.
    bool twoWay = false;
    int outerIterations = 5;  // carrier <-> trajectory Picard sweeps
    scalar twoWayRelax = 0.5; // relaxation of the cell force between sweeps
    scalar twoWayTol = 1e-3;  // relative change of the cell force to stop

    DpmHeatTransfer heat;     // 5.500: opt-in Ranz-Marshall / evaporation
    DpmWallInteraction wallInteraction; // 5.573: opt-in wall interaction
    /// 5.654 (P1-11): field-level DPM population closure. One block turns on
    /// TAB-Weber breakup, Smoluchowski coalescence, Kelvin-Voigt DEM contact
    /// and a QMOM-compatible moment report for the tracked particle cloud.
    struct Population
    {
        bool enabled = false;
        scalar breakupWe = 12.0;   // critical Weber number
        scalar surfaceTension = 0.07; // N/m
        scalar coalescenceKernel = 0.0; // >0 enables contact coalescence
        scalar demStiffness = 0.0; // N/m, >0 enables DEM contact impulse
        scalar demRestitution = 1.0; // (0,1]
        /// 5.659 (P1-11): continuous daughter trajectories and multi-step
        /// soft-sphere DEM time integration. Both are opt-in so the historical
        /// post-processing closure stays byte-identical when omitted.
        bool continuousBreakup = false;
        int continuousSteps = 4; // drag/body steps for daughters after a split
        int demSteps = 1;        // substeps of Kelvin-Voigt contact force
    } population;

    void validate() const;
};

DpmConfig readDpmConfig(const Dictionary& caseDict);

/// Schiller & Naumann (1935) drag coefficient of a rigid sphere:
///   Cd = 24/Re (1 + 0.15 Re^0.687),   Re <= 1000
///   Cd = 0.44,                        Re > 1000
/// The Stokes limit Cd = 24/Re is recovered algebraically as Re -> 0; the
/// implementation switches to its exact linear form below Re = 1e-6 so that
/// a zero relative velocity does not ask for 0/0.
scalar sphereDragCoefficient(scalar reynolds);

/// Acceleration due to drag alone, m/s2:
///   a = (3 rho_f Cd / (4 rho_p d)) (U_f - U_p)
/// which in the Stokes branch is exactly (U_f - U_p) / tau_p with
/// tau_p = rho_p d^2 / (18 mu). The buoyancy-corrected body term is added by
/// the integrator, not here, so a checker can grade the two separately.
Vector particleDragAcceleration(const Vector& uFluid, const Vector& uParticle,
                                scalar carrierRho, scalar rhoParticle,
                                scalar diameter, scalar mu);

enum class DpmStatus
{
    active,
    outlet,
    wall,
    evaporated,
    eroded,
    expired,
    coalesced,
};

const char* dpmStatusName(DpmStatus status);

/// Nearest cell-centre location with a mesh bounding-box guard. Sampling is
/// zero order: the owning cell's velocity is the particle's carrier velocity.
/// This stays defined all the way to the outlet face, where a strict inside
/// test would reject a particle the mesh still owns.
label locateDpmCell(const polyMesh& mesh, const Vector& point);

struct DpmParticle
{
    int id = 0;
    int stream = 0;
    DpmStatus status = DpmStatus::active;
    Vector x0 = Vector::zero();
    Vector u0 = Vector::zero();
    Vector x = Vector::zero();
    Vector u = Vector::zero();
    scalar age = 0;
    label cell = -1;
    scalar diameter = 0;
    scalar rhoParticle = 0;
    // 5.500 (DPMHEAT): fixed-point for heat/evaporation; untouched at zero
    // when the case declares no heatTransfer{} block.
    scalar temperature = 0;
    scalar mass = 0;
    scalar mass0 = 0;
    scalar diameter0 = 0;
    scalar evaporatedMass = 0;
    std::vector<scalar> componentMass; // 5.585: per-component mass (kg)
    scalar erodedMass = 0;   // 5.573: cumulative wall-eroded mass
    int wallHits = 0;        // 5.573: number of wall impacts
};

/// One frozen-flow sample of the traced particle, before its velocity update.
struct DpmSample
{
    int id = 0;
    int step = 0;
    scalar t = 0;
    Vector x = Vector::zero();
    Vector u = Vector::zero();
    Vector uFluid = Vector::zero();
    scalar reynolds = 0;
    scalar cd = 0;
    Vector dragAcceleration = Vector::zero();
    // 5.500 (DPMHEAT): heat-state sample, zero when heat is disabled.
    scalar temperature = 0;
    scalar temperatureFluid = 0;
    scalar diameter = 0;
    scalar mass = 0;
    scalar prandtl = 0;
    scalar nusselt = 0;
    scalar heatTransferCoeff = 0;
    scalar heatFlux = 0;       // total conv + rad into the particle, W
    scalar evaporationRate = 0;
    scalar radiationFlux = 0;  // 5.571: eps sigma A (Tamb^4 - Tp^4), W
};

struct DpmResult
{
    std::vector<DpmParticle> particles;
    std::vector<DpmWallImpact> wallImpacts; // 5.573: only when enabled
    int wallImpactsCount = 0;
    int depositedCount = 0;
    int erodedCount = 0;
    scalar totalDepositedMass = 0;
    scalar totalErodedMass = 0;
    std::vector<DpmSample> samples;
    label outletCount = 0;
    label wallCount = 0;
    label evaporatedCount = 0;
    label expiredCount = 0;
    scalar totalEvaporated = 0; // 5.500: total mass evaporated over all particles (kg)
    std::vector<scalar> evaporatedByComponent; // 5.585: per-component totals (kg)

    /// Drag reaction impulse (kg m/s) accumulated in every cell over the
    /// trajectories: sum_particles m_p integral(a_drag dt). The app converts
    /// it to a cell acceleration with
    ///   -impulse / (rho_f * V_cell * sourceWindow).
    /// Only the drag reaction is fed back: particle gravity is an external
    /// body force, not momentum taken from the carrier.
    std::vector<Vector> cellDragImpulse;
    /// Longest participating particle lifetime (s), used as the steady
    /// averaging window. Zero when no particle moved.
    scalar sourceWindow = 0;
    /// 5.654 (P1-11): population/contact diagnostics.
    int breakupCount = 0;
    int coalescenceCount = 0;
    int demContacts = 0;
    int continuousSplits = 0;
    int demSubSteps = 0;
    scalar demMaxOverlap = 0;
    std::vector<scalar> pbmMoments; // M0..M3 over tracked particles / domain volume
    scalar pbmNodes[2] = {0, 0};
    scalar pbmWeights[2] = {0, 0};
    bool pbmQuadratureOk = false;
};

/// `mu` is the carrier's dynamic viscosity (rho_f * nu); the app owns it
/// because the SIMPLE case declares nu, not mu.
DpmResult runDpm(const polyMesh& mesh, const volVectorField& U,
                 const DpmConfig& cfg, scalar mu);

} // namespace cf
