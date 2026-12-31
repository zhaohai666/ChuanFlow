#pragma once

#include <memory>
#include <string>
#include <vector>

#include "cf/1d/Network.h"
#include "cf/1d/Transient.h"
#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/common/Rheology.h"
#include "cf/fvm/EnergySolver.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/GeneralizedNewtonian.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/PolyMesh.h"
#include "cf/fvm/SimpleSolver.h"
#include "cf/turbulence/TurbulenceModel.h"

namespace cf
{
namespace coupling
{

/// The constitutive law the 1D case declared on one coupled edge, read from
/// the same three keys the 1D parser validates (`flowIndex`, `consistency`,
/// `yieldStress`). This is only a forwarding of the declaration: the 1D
/// kernels do the checking and keep the law out of their own wall rows, while
/// the coupling apps hand it to the 3D block that actually solves the fluid.
/// A case that declares nothing answers Newtonian.
Rheology readPartnerRheology(const Dictionary& caseDict,
                             const std::string& edgeName);

/// Numerical controls of the block's algebraic viscosity law, read from
/// `detail { generalizedNewtonian { shearFloor; regularization; relaxation; } }`.
/// Everything not named stays at the struct's default, so an existing case
/// does not need a new block to keep the equation it already solves.
GeneralizedNewtonianControls readGeneralizedNewtonianControls(
    const Dictionary& caseDict);

// ---- 5.78 / A8 increment 1: a two-phase partner block -------------------
// The interface only ever asks an element for lossAt(q) -> dp, so a partner
// that carries two fluids needs no change at the interface at all: the phase
// fraction lives INSIDE the 3D region, where it prices two things the FVM
// kernel already has hooks for -- the cell-centred body force (IEnergyCoupling)
// and the per-face viscosity (IEddyViscosity). A case that declares no phases
// takes neither hook and solves bit for bit the equation it always solved.
struct PhaseConfig
{
    bool enabled = false;
    scalar rhoL = 0;                  // kg/m3, liquid
    scalar rhoG = 0;                  // kg/m3, gas
    scalar muL = 0;                   // Pa.s, liquid (default: case mu)
    scalar muG = 0;                   // Pa.s, gas    (default: case mu)
    Vector gravity = Vector::zero();  // m/s2, in the mesh's lab frame
    scalar alpha0 = 0;                // uniform liquid fraction
    /// Equal-width bands of liquid fraction along the flow axis, inlet first.
    /// Empty means the uniform `alpha0`. Frozen field: the interface sees a
    /// snapshot of a stratified/slug column, not an evolving front.
    std::vector<scalar> alphaBands;
    /// Let the phase fraction also price the wall law (per-face mixture
    /// viscosity). With this off the block keeps its single constant nu.
    bool viscosityMix = false;
    /// 5.661 (P0): lift the partner from a FROZEN alpha snapshot to a
    /// TRANSPORTED VOF-style field. With `transport yes` the block solves a
    /// steady advection(-diffusion) equation for the liquid fraction inside
    /// every SIMPLE sweep, using the velocity it just solved: the momentum
    /// advects alpha, and alpha prices the momentum back through the mixed
    /// density body force and (with viscosityMix) the face viscosity. That is
    /// the field-level two-way coupling the q-dp interface alone never had.
    /// The inlet fraction is prescribed (`alphaInlet`, default alpha0) and the
    /// outlet is zero-gradient, so the duct fills with what the 1D line hands
    /// it rather than keeping a frozen column. Absent `transport`, every case
    /// keeps the frozen field bit for bit.
    bool transport = false;
    scalar alphaInlet = 0;   // liquid fraction imposed on the inlet patch
    scalar diffusivity = 0;  // m2/s, optional alpha diffusion (0 = pure advection)
    /// §5.719 (P0-2): the EE/drift-flux interface transport. VOF semantics (the
    /// default, slipVelocity 0) make alpha ride the mixture flux with no slip
    /// of its own; a non-zero `slipVelocity` is the Wallis drift velocity
    /// u_s in j_l = alpha*j + alpha*(1-alpha)*u_s, so the liquid flux through
    /// every face carries an extra alpha*(1-alpha)*u_s*A term and the steady
    /// holdup separates from the inlet composition: the duct fills to the root
    /// of alpha*u + u_s*alpha*(1-alpha) = alphaInlet*u instead of alphaInlet.
    /// The declared inlet composition is the flux fraction of the feed (the
    /// drift is zero ON the inlet plane, where the mixture is made); inside the
    /// duct and on the outlet the drift develops. Requires |u_s| below the
    /// plug speed (else the face flux is not monotone in alpha and the upwind
    /// solve has no bounded root) - refused loudly, with the numbers.
    scalar slipVelocity = 0; // m/s, Wallis drift velocity of the liquid phase
};

/// Read `phases{ rhoL; rhoG; muL; muG; gravity (gx gy gz); alpha (...);
/// viscosityMix yes; }` from ONE detail{} dictionary. An omitted phase
/// property means "the 1D case's own fluid value" (filled in by PhaseField,
/// which knows rho and nu). Every declaration that would be silently ignored
/// is refused instead.
PhaseConfig readPhases(const Dictionary& detailDict);

/// The frozen phase field reduced to what the SIMPLE loop asks for: a
/// cell-centred acceleration `g * rho_m/rho_ref` (so the kinematic pressure
/// multiplied by rho_ref carries the physical `rho_m*g` head), and a per-face
/// mixture viscosity. Both are algebraic, so the once-per-sweep refresh hooks
/// are no-ops; the field is built once from the mesh and the declaration.
class PhaseField : public IEnergyCoupling, public IEddyViscosity
{
public:
    PhaseField(const polyMesh& mesh, int axis, int flowSign,
               scalar rhoRef, scalar nuRef, const PhaseConfig& cfg);

    /// 5.661 (P0): arm the transported-alpha path. Called by DetailBlock only
    /// when `phases transport yes` is declared, AFTER the inlet/outlet patches
    /// and the flow axis are known. It binds the block's own velocity and flux
    /// fields (whose references stay valid for the block's lifetime) and builds
    /// the alpha field's boundary conditions: fixedValue alphaInlet on the
    /// inlet, zeroGradient everywhere else. A frozen field never calls this and
    /// keeps its empty correctEnergy, so its solve is bit for bit the old one.
    void initTransport(const volVectorField& U, const surfaceScalarField& phi,
                       label inletPatch, label outletPatch, const Schemes& schemes,
                       scalar alphaInlet, scalar diffusivity,
                       scalar slipVelocity = 0);

    const Field<Vector>* buoyancyForce() const override { return &buoy_; }
    /// Frozen field: no-op (algebraic). Transported field: one steady
    /// advection(-diffusion) pass for alpha against the current flux, then the
    /// mixture body force / face viscosity / means are rebuilt from it -- the
    /// two-way field-level exchange, refreshed once per SIMPLE sweep.
    void correctEnergy(scalar dt) override;
    const Field<scalar>& nuEffFace() const override { return nuFace_; }
    void correctTurbulence(scalar dt) override {}

    scalar alphaMean() const { return alphaMean_; }
    scalar rhoMean() const { return rhoMean_; }
    scalar muMean() const { return muMean_; }
    /// Analytic head the declared field must add to the measured drop:
    /// -sum_cells V_c rho_m,c (g . flowDir) / A, i.e. -L <rho_m> g_flow.
    scalar bodyDropPa() const { return bodyDropPa_; }
    const Field<scalar>& alphaCell() const { return alpha_; }
    /// §5.731 (MULTICKPT): install a checkpointed liquid-fraction field into
    /// the transported alpha path and rebuild the mixture state it prices
    /// (buoyancy, face viscosity, volume means, body drop). The first sweep of
    /// a restarted block asks buoyancyForce() before correctEnergy() runs, so
    /// the derived state has to follow the restored field at once.
    void restoreAlpha(const Field<scalar>& alpha);

    /// 5.661 (P0): the transported-field ledger. All zero / false for a frozen
    /// field. `alphaOutlet` is the flux-weighted liquid fraction leaving the
    /// outlet patch; `fluxImbalance` is |net alpha flux out - in| / inlet flux,
    /// the discrete conservation statement of the steady transport solve.
    bool transported() const { return transport_; }
    scalar alphaInlet() const { return alphaInlet_; }
    scalar alphaOutlet() const { return alphaOutlet_; }
    scalar alphaFluxImbalance() const { return fluxImbalance_; }
    /// §5.719: the declared Wallis drift velocity (0 = VOF, no slip) and the
    /// mixture density the 1D side's alpha feedback prices its gravity with.
    scalar slipVelocity() const { return slipVelocity_; }
    scalar mixtureDensity(scalar alpha) const
    {
        return alpha * rhoL_ + (1.0 - alpha) * rhoG_;
    }

private:
    /// Rebuild buoy_, nuFace_, the volume means and bodyDropPa_ from alpha_.
    /// Shared by the frozen constructor and every transported refresh so the
    /// two paths price the mixture identically.
    void rebuildMixing();

    Field<scalar> alpha_;
    Field<Vector> buoy_;
    Field<scalar> nuFace_;
    scalar alphaMean_ = 0;
    scalar rhoMean_ = 0;
    scalar muMean_ = 0;
    scalar bodyDropPa_ = 0;

    // ---- 5.661 (P0) transported-alpha state (inert unless initTransport) ----
    bool transport_ = false;
    const polyMesh* mesh_ = nullptr;
    scalar rhoRef_ = 0, nuRef_ = 0;
    scalar rhoL_ = 0, rhoG_ = 0, muL_ = 0, muG_ = 0;
    scalar alphaInlet_ = 0, diffusivity_ = 0;
    scalar slipVelocity_ = 0;
    scalar inletArea_ = 0;
    int axis_ = 0, flowSign_ = 1;
    Vector gravity_ = Vector::zero();
    bool viscosityMix_ = false;
    label inletPatch_ = -1, outletPatch_ = -1;
    const volVectorField* U_ = nullptr;
    const surfaceScalarField* phi_ = nullptr;
    Schemes schemes_;
    std::unique_ptr<volScalarField> alphaField_;
    scalar alphaOutlet_ = 0;
    scalar fluxImbalance_ = 0;
};

/// 5.79 / A8 increment 2: a COMPRESSIBLE partner region. ICoupledElement still
/// hands it ONE volume rate, so `qMag` is defined at the INLET section; the
/// isothermal ideal-gas EOS then fixes the density at every other station and
/// the outlet volume rate is a RESULT, not an input. `pRef` is the absolute
/// inlet pressure declared by the case: `lossAt(qMag)` carries no pressure, so
/// the partner cannot read the network's node pressure (see 5.79 boundary 1).
struct CompressibleConfig
{
    bool enabled = false;
    scalar pRef = 0;   // Pa, absolute pressure at the inlet section
    scalar RsT = 0;    // m2/s2, R_specific * T of the isothermal gas
    scalar mu = 0;     // Pa.s; 0 -> the case's own fluid.mu
};

/// Read `compressible{ pRef; RsT; mu; }` from ONE detail{} dictionary.
CompressibleConfig readCompressible(const Dictionary& detailDict);

/// D8 increment 1: an OPTIONAL conjugate-heat pass over a coupled edge.
/// The 1D side has no temperature field of its own (Network.h/Transient.h are
/// hydraulic), so this increment gives the coupled edge a lumped thermal node:
/// `C dT1/dt = rho cp q (Tsource - T1) + Qwall`, where `Qwall` is the heat the
/// 3D energy solve reports through the declared wall patch. Each interface
/// pass hands `T1` to the 3D inlet as a fixed temperature and reads `Qwall`
/// back as a line heat rate `q' = Qwall / length`. An undeclared case builds no
/// energy model, calls no thermal hook and solves exactly the old hydraulic
/// problem bit for bit.
struct ThermalCouplingConfig
{
    bool enabled = false;
    scalar sourceTemperature = 0;   // K, 1D fluid entering the lumped node
    scalar initial1dTemperature = 0;// K, the node's starting temperature
    scalar capacity1d = 0;          // J/K, lumped heat capacity of the 1D node
    scalar relax = 1.0;             // Picard relaxation of T1 between passes
    scalar tolerance = 1e-6;        // K, absolute agreement of the T1 balance
    scalar length = 0;              // m, length Qwall is divided by to get q'
    std::string wallPatch;          // 3D patch held at `wallTemperature`
    scalar wallTemperature = 0;     // K
    EnergyProps energy;             // the 3D energy{} block of the detail dict

    void validate() const;
};

/// Read `thermal{ ... }` plus the `energy{ ... }` it needs from ONE detail{}
/// dictionary. `enabled false` (or an absent block) leaves every field at its
/// default; a detail dict that declares energy without thermal is refused
/// instead of silently solving a field nobody reads.
ThermalCouplingConfig readThermalCoupling(const Dictionary& detailDict);

/// What the 3D partner measured on the last thermal pass. Zero/disabled for
/// every analytic element and every case without `thermal{}`.
struct ThermalLedger
{
    bool enabled = false;
    scalar inletTemperature = 0;  // K, the T the interface handed the 3D inlet
    scalar wallHeatRate = 0;      // W through the declared wall patch, into the fluid
    scalar inletHeatRate = 0;     // W conducted through the fixed-T inlet patch
    scalar enthalpyOut = 0;       // W, rho cp net enthalpy flux out of the block
    scalar heatBalance = 0;       // W, Qwall + Qinlet + source - enthalpyOut
    scalar length = 0;            // m, section over which q' is quoted
};

/// The along-duct isothermal march, station by station. `p2Slope` is the
/// analytic d(p^2)/dx; a checker rebuilds it from the dict alone and compares
/// every printed station against it, so the field cannot be a lookup table.
struct CompressibleMeasure
{
    label sections = 0;
    scalar length = 0;    // m, first-to-last CELL CENTRE span (5.78's anchor)
    scalar height = 0;    // m, wall-to-wall spacing of the plane duct
    scalar width = 0;     // m, the other transverse extent
    scalar area = 0;      // m2, W*H
    scalar pIn = 0, pOut = 0, dpPa = 0;
    scalar rhoIn = 0, rhoOut = 0;
    scalar qIn = 0, qOut = 0, massRate = 0;
    scalar uIn = 0, uOut = 0;
    scalar p2Slope = 0;   // Pa2/m
    std::vector<scalar> xStation, pStation, rhoStation, qStation, uStation;
};

/// What an element's inlet carries beyond the number of cubic metres per second
/// it was asked for: the shape the interface declared, that rate read back as
/// the section integral of the condition the element actually got, the
/// momentum-flux factor `<ux^2>/<ux>^2` off the same faces, and the same factor
/// measured on the solved field at the first and last cross-section of the span
/// whose drop the element reports. An analytic pipe law has no section to
/// distribute over and answers with the defaults. A block the case left `flat`
/// answers 1 for `betaImposed` -- a plug is a plug -- but not for the other two:
/// its own field is already fuller than the plug at its first cross-section and
/// fuller still at its last (1.0959 then 1.1956 on the transient profile case).
struct ProfileLedger
{
    std::string shape = "flat";
    scalar fluxImposed = 0;
    scalar betaImposed = 1;
    scalar betaIn = 1;
    scalar betaOut = 1;
    scalar inletArea = 0;
    /// How far above its own first station the highest pressure station of this
    /// solve sits, in Pa, and where along the region that happens. A constant-area
    /// duct can only pull its pressure down, so a positive rise is the entry region
    /// handing part of the drop back -- the price of an inlet fuller than the
    /// region's own profile. Read off the solve it belongs to, so a time level
    /// reports the rise it asked for rather than the one the last level left.
    scalar pRisePa = 0;
    scalar pRiseX = 0;
    /// What this region's own changing profile is worth in Pa:
    /// `rho*(betaOut - betaIn)*q|q|/A^2` -- the difference of the two momentum
    /// fluxes through a constant-area region whose rate is the same at both
    /// sections while its shape factor is not. It is an imbalance inside the
    /// momentum budget, not a pressure drop: the drop the block reports also
    /// carries the wall friction, and how the two compare is measured, not
    /// identified here. The 1D row states it as its own term only when the case
    /// charges it -- see `TransientCoupledControls::convectiveIntoRowPerEdge`.
    /// Signed
    /// (positive when the region had to grow a fuller profile than the one it was
    /// handed, negative when it shed the excess) and read off the same solve as
    /// the two betas, so every time level reports the account it asked for.
    scalar dpConvectivePa = 0;
};

/// The partner model behind a coupled 1D element (`NetworkPipe::coupledResistance`):
/// it states the pressure drop of a region at a given volume rate, and knows
/// nothing about the network. Purely virtual so the interface itself can be
/// regressed against an analytic law; the production implementation is a 3D
/// solve (`DetailBlock`).
class ICoupledElement
{
public:
    virtual ~ICoupledElement() = default;

    /// Pressure drop in Pa across the region when it carries `qMag` m3/s.
    /// Always positive: the element resists the flow, whichever way it runs.
    virtual scalar lossAt(scalar qMag) = 0;

    /// Called once at the start of every time level - before its first pass and
    /// never inside one - so a partner that carries its own history can take it
    /// there: the field as the interface left it at the accepted level is then
    /// the `u^n` every sweep of this level accelerates away from, no matter how
    /// many times the level gets re-solved. `qPrev` is the committed rate
    /// through this edge at the start of the level, so the partner does not have
    /// to read the network to know what it is stepping from.
    ///
    /// The default ignores the level, which is every analytic law and every
    /// quasi-steady block: they are asked for a drop at an *instant* and have no
    /// history to take, and that is exactly why the interface has been able to
    /// keep their region's momentum in its own row instead of in the coefficient
    /// (see `solveTransientCoupled1d3d`).
    virtual void beginTimeLevel(double dt, scalar qPrev)
    {
        (void)dt;
        (void)qPrev;
    }

    /// Whether the drop the last `lossAt` reported is the answer of a momentum
    /// balance that carries the region's own `du/dt`. The interface then splits
    /// that drop into the friction of the rate and the acceleration of the
    /// region's history, iterates the resistance refresh on the friction part
    /// alone, and grades its own momentum row, `R*q + M*(q - qPrev)/dt`, against
    /// the whole drop. Refreshing on the whole drop instead would put the
    /// region's `M*dq/dt` into the coefficient, where the 1D row already carries
    /// an inertance of its own, and the map the interface iterates would stop
    /// having a positive crossing whenever the step is shorter than `M/R`.
    ///
    /// False - every quasi-steady partner, every analytic law, every steady
    /// exchange - keeps the whole drop as the chord, which is what every case
    /// until now ran.
    virtual bool unsteadyDrop() const { return false; }

    /// What the region's own acceleration was worth in the drop the last
    /// `lossAt` reported, in Pa and signed with the acceleration: the part of
    /// that drop that is not the friction of the rate. Zero for every
    /// quasi-steady partner, whose whole drop is friction by construction.
    virtual scalar lastInertialDrop() const { return 0; }

    /// The region's hydraulic inertance `rho*Volume/Area^2` in kg/m4 -- the same
    /// quantity the 1D side calls `rho*L/A`, measured on the geometry that
    /// actually holds the fluid. Negative means the partner states no region of
    /// its own, which is every analytic law and every steady case: there the
    /// 1D pipe's nominal bore is the only description of the volume, so it is
    /// also the only source of the number.
    virtual scalar regionInertance() const { return -1; }

    /// The same quantity over only the part of the region the reported drop is
    /// measured across. A partner that states no region states no slab either.
    virtual scalar probeInertance() const { return -1; }

    /// Diagnostics of the last `lossAt`, recorded into the interface history so
    /// a regression can tell "the partner needed more sweeps" from "the
    /// interface stalled". An analytic law is exact at the rate it was given,
    /// so the defaults say one cost-free, converged evaluation.
    virtual label lastSweeps() const { return 0; }
    virtual bool lastConverged() const { return true; }

    /// What the element's inlet was handed besides the rate, as the element
    /// itself measures it. The default is the flat distribution: an analytic law
    /// has no section to distribute over, and a block the case left unnamed
    /// spreads its rate evenly across the inlet faces it wrote.
    virtual ProfileLedger profileLedger() const { return {}; }

    /// The fluid this element's region is made of. An analytic law has no
    /// region to hold a fluid and answers Newtonian; a 3D block answers the
    /// law the 1D case declared on its coupled edge. Reporting it here is what
    /// lets a regression tell "the interface forwarded a different n" from
    /// "the block solved a different wall stress".
    virtual Rheology rheology() const { return {}; }

    /// Hand the partner the 1D side's temperature for this interface pass.
    /// The default is a no-op: an analytic law, or a block whose case declared
    /// no `thermal{}`, has no temperature field to move.
    virtual void setThermalBoundary(scalar /*temperature*/) {}

    /// The wall heat / enthalpy account of the last solve, read back as a
    /// ledger just like `profileLedger()`. Disabled for every partner that
    /// carries no energy model.
    virtual ThermalLedger thermalLedger() const { return {}; }

    /// §5.719 (P0-2): the 3D alpha profile feeding the 1D row. When the case
    /// arms `couple { feedback { alpha yes; } }`, the interface writes the
    /// partner's flux-weighted outlet holdup into the coupled pipe's row law
    /// as a mixed-density gravity head `rhoMix(alphaOutlet)*g*elevation` - the
    /// first 1D equation that consumes the partner's phase field. The defaults
    /// below are every analytic law and every unconfigured block: no holdup to
    /// feed, refused loudly if the case asked for it anyway.
    virtual bool feedbackAlphaReady() const { return false; }
    /// Why `feedbackAlphaReady` is false. Empty when ready.
    virtual std::string feedbackAlphaBlocked() const
    {
        return "the partner has no transported phase field to report a holdup"
               " from";
    }
    /// The flux-weighted liquid fraction the last solve left at the outlet
    /// patch (0 when not ready).
    virtual scalar feedbackAlphaHoldup() const { return 0; }
    /// The mixed density that holdup prices: alpha*rhoL + (1-alpha)*rhoG on the
    /// partner's own phase declaration (0 when not ready).
    virtual scalar feedbackAlphaRhoMix() const { return 0; }

    /// §5.717 (P1-5): the block's own checkpointable state, appended to the
    /// interface checkpoint under `tag`. Default: nothing beyond the config
    /// the constructor already owns.
    virtual void saveState(Checkpoint& /*cp*/, const std::string& /*tag*/) const {}
    /// The inverse of `saveState`: a size or flag mismatch refuses loudly,
    /// never silently defaults.
    virtual void restoreState(const Checkpoint& /*cp*/, const std::string& /*tag*/) {}
    /// Physics whose warm-start state the checkpoint cannot carry. §5.731:
    /// turbulence (only the models whose transported state is k, the
    /// dissipation variable and nut), energy (T), phases (alpha) and the
    /// stateless compressible march are all carried; models with auxiliary
    /// transported/stress fields are refused loudly instead of restoring half
    /// a state the next solve would drift away from.
    virtual std::string checkpointUnsupportedPhysics() const { return {}; }
};

/// What the last solve of a `DetailBlock` produced. Every number is measured on
/// the 3D field, so a regression can tell "the block reported a different drop"
/// from "the block stopped conserving".
struct BlockMeasure
{
    label cells = 0;
    label sweeps = 0;         // SIMPLE outer iterations
    bool converged = false;

    scalar dpPa = 0;          // rho * (volume-weighted p of the first cross-section
                              // minus that of the last) -- the drop the network is charged
    scalar imposedQ = 0;      // m3/s the block was asked to carry
    scalar fluxIn = 0;        // signed sum of phi over the inlet patch
    scalar fluxOut = 0;       // ... over the outlet patch
    scalar planeFluxMin = 0;  // min/max over every cross-section plane, including the
    scalar planeFluxMax = 0;  // patch ones: the discrete continuity statement

    scalar probeSlope = 0;    // Pa/m, least-squares slope of rho*p over the probe
                              // cross-sections: the developed-region gradient
    scalar probeSpread = 0;   // Pa, max distance of a probe value to that line
    label probeSections = 0;

    scalar inletArea = 0;     // m2, |sum Sf| over the inlet patch
    scalar plugSpeed = 0;     // m/s, the imposed uniform inlet velocity
    scalar uxMax = 0;         // m/s, largest streamwise velocity in the block
    scalar uxCentre = 0;      // m/s, ... restricted to the probe cross-sections

    /// Turbulence the block last solved with: zeros for a laminar block, and
    /// otherwise the numbers that say whether the wall layer is inside the
    /// wall-function band the model is valid in.
    std::string turbModel;    // "" when laminar
    scalar nutMax = 0;        // m2/s, largest eddy viscosity in the region
    scalar wallYPlusMax = 0;  // first cell's y+, max over the wall faces
    scalar wallUTau = 0;      // m/s, area-weighted mean friction velocity

    /// What the region's own momentum is worth, measured on the mesh: the
    /// hydraulic inertance `rho*V/A^2` (kg/m4, the same quantity as the 1D
    /// side's `rho*L/A` but taken from the geometry that holds the fluid).
    scalar inertance = 0;

    /// Unsteady partner only (`unsteady` true): the block solved a momentum
    /// balance that carries its own `du/dt`, so its reported drop is now worth
    /// more than the friction of the rate it was handed, and the extra is
    /// measured rather than assumed.
    bool unsteady = false;
    scalar dpFrictionPa = 0;    // dpPa minus the acceleration below: what the
                                // network is charged as a resistance
    scalar dpInertialPa = 0;    // rho/A * sum V_c (u_x - u_x_old)/dt over the
                                // slab the drop is measured across, signed along
                                // the flow: the force the region's own history
                                // asks for
    scalar dqPrev = 0;          // m3/s between the rate just imposed and the
                                // committed rate the level started from
    scalar inertanceDynamic = 0; // dpInertialPa / (dqPrev/dt), kg/m4: the
                                 // inertance the block's own acceleration is
                                 // worth, measured from the field it solved
    scalar betaProfile = 0;     // <u_x^2>/<u_x>^2 over the probe cross-sections,
                                // volume-weighted: the momentum-flux correction
                                // the flat-rate 1D picture does not see
    scalar dtLevel = 0;         // s, the level this solve belongs to
    scalar inertanceProbe = 0;  // rho*V_probe/A^2, kg/m4: the inertance of the
                                // slab the drop above is measured across, which
                                // is what the acceleration can belong to

    /// What the interface handed the inlet, and what the region's own field says
    /// about its shape downstream of it. A rate is one number; a rate spread over
    /// a section is a number and a shape, and the shape is what decides how far
    /// the region has to run before it is developed. `betaImposed` describes the
    /// condition as applied (it is the identity the mapping has to satisfy), the
    /// stations describe what the solve did with it.
    std::string inletShape;     // "flat" | "parabolic" | "power1over7"
    scalar fluxImposed = 0;     // m3/s, the integral of the imposed profile over
                                // the inlet section: the rate the shape carries
    scalar betaImposed = 0;     // <ux^2>/<ux>^2 over the inlet faces as imposed;
                                // 1.0 exactly for a flat profile
    scalar momentumFluxImposedPa = 0; // rho*beta*q^2/A, Pa: the streamwise
                                // momentum the section carries per unit area
    scalar betaIn = 0;          // the same factor measured on the solved field at
    scalar betaOut = 0;         // ... the first and the last cross-section
    /// (x, beta) down the region, first and last station always present: the
    /// shape relaxing toward the developed value, station by station.
    std::vector<std::pair<scalar, scalar>> betaStations;
    /// (x, p) on the same stations as above, Pa: the shape's price. In a
    /// constant-area duct the wall shear can only pull the pressure down, so a
    /// station pair whose pressure rises while the one above falls is the entry
    /// region returning part of the drop -- which is what an inlet that is
    /// fuller than the region's own developed profile can do.
    std::vector<std::pair<scalar, scalar>> pressureStations;

    /// 5.419 (T22): the unified-PVT provider the block's own SIMPLE solve was
    /// fed, or empty when the case typed a constant `nu`. A live provider makes
    /// the block's momentum diffusion come from the same `cf_pvt` flash the 1D
    /// line and `chflow-pvt` report, and it prices the kinematic-to-Pascal
    /// scale and the region's inertance at the flashed density, so the interface
    /// and the block can no longer disagree about what the fluid weighs.
    /// These numbers grade THAT claim against the solve, not against a guess:
    /// `rhoPa` is the volume-weighted mean density the drop was converted with
    /// (equal to the typed `rho` when no provider is present), `nuLo`/`nuHi` are
    /// the span of the provider's per-cell kinematic viscosity, and `propsMoved`
    /// is the cell count that moved past tolerance on the last online refresh.
    std::string propsModel;   // "" when the case declared no `properties{}`
    scalar rhoPa = 0;         // kg/m3, the density the drop is priced at
    scalar nuLo = 0;          // m2/s, min of `nuCell` over the region
    scalar nuHi = 0;          // m2/s, max of `nuCell` over the region
    label propsMoved = 0;     // cells whose nu moved past `propsTol` last refresh
    long propsUpdates = 0;    // online re-asks this solve performed

    /// 5.661 (P0): the transported-alpha (VOF-style) partner ledger. False /
    /// zero for every frozen-phase or single-phase block. `alphaMean` is the
    /// volume-weighted liquid fraction of the solved field, `alphaInlet` the
    /// fraction imposed on the inlet, `alphaOutlet` the flux-weighted fraction
    /// leaving the outlet, and `alphaFluxImbalance` the relative net alpha-flux
    /// imbalance of the steady transport solve -- the discrete conservation
    /// statement a checker re-derives from the reported section fluxes.
    bool phaseTransport = false;
    scalar alphaMean = 0;
    scalar alphaInlet = 0;
    scalar alphaOutlet = 0;
    scalar alphaFluxImbalance = 0;
    scalar phaseBodyDropPa = 0;  // the mixed-density head the field adds
};

/// One steady incompressible duct, solved in 3D and reduced to the single number
/// the 1D network needs: its pressure drop at an imposed volume rate.
///
/// The boundary conditions come from the mesh's own patch types and nothing else
/// -- `inlet` carries the plug velocity implied by the rate, `outlet` carries the
/// pressure reference, `wall` sticks, everything else is a zero-gradient/symmetry
/// side -- because the coupling must not need a second, easily-inconsistent
/// description of the same interface. The pressure is reported in Pa: the 3D
/// kernel's p is kinematic (p/rho, the momentum equation is forced by
/// `bodyForce` in m/s2), while the 1D network works in Pa.
///
/// Each `lossAt` call re-solves from the previous solution, so a sweep of rates
/// costs far less than the same number of cold starts.
///
/// `turb` is the block's own turbulence configuration: a `kEpsilon` or
/// `kOmegaSST` model makes the reported drop a genuine power law of the rate
/// (`dp/q ~ q^(m-1)`), which is what turns the interface into a nonlinear
/// fixed point instead of the one-shot contraction a laminar duct gives.
/// `laminar` -- what a case without a `turbulence{}` block asks for -- gives up
/// the model entirely and solves exactly the equation it always did.
class DetailBlock : public ICoupledElement
{
public:
    /// `props` (5.419 / T22) is the unified-PVT provider for the block's own
    /// SIMPLE solve: a non-null it makes the momentum diffusion and the
    /// kinematic-pressure-to-Pascal scale come from the same `cf_pvt` flash the
    /// 1D line uses, instead of the typed `nu`/`rho`. It is null for every case
    /// that has ever run, so the old constant-property solve is bit for bit
    /// intact. A provider owns the block's ONLY per-face viscosity, so a case
    /// that also declares turbulence, a shear-thinning law, a mixed phase
    /// viscosity or a compressible march is refused rather than resolved by
    /// precedence.
    DetailBlock(polyMesh mesh, scalar nu, scalar rho, const Schemes& schemes,
                const SimpleControls& ctl, scalar probeMin, scalar probeMax,
                const TurbulenceConfig& turb,
                const std::string& inletShape = "flat",
                const Rheology& rheology = Rheology{},
                const GeneralizedNewtonianControls& gnCtl = {},
                const PhaseConfig& phases = PhaseConfig{},
                const CompressibleConfig& compressible = CompressibleConfig{},
                const ThermalCouplingConfig& thermal = ThermalCouplingConfig{},
                std::unique_ptr<IProperties> props = nullptr);

    DetailBlock(const DetailBlock&) = delete;
    DetailBlock& operator=(const DetailBlock&) = delete;

    scalar lossAt(scalar qMag) override;

    /// Takes the level's history when the case asks the region to carry a real
    /// `du/dt` (`schemes{ ddt Euler; }`): the field as it stands is the previous
    /// level's answer, and it is copied once here so that every pass of this
    /// level - however many the interface needs - accelerates away from the same
    /// `u^n`. A laminar-or-steady-scheme block ignores the call.
    void beginTimeLevel(double dt, scalar qPrev) override;
    bool unsteadyDrop() const override { return unsteady_; }

    /// The acceleration the region's own field was solved against: the volume
    /// integral of `rho*du/dt` over the slab the drop is measured across, per
    /// unit section. Zero for a quasi-steady block, which has no history.
    scalar lastInertialDrop() const override { return measure_.dpInertialPa; }

    /// `rho*V/A^2` of the region, measured on the block's own mesh: the
    /// inertance the 1D momentum row would otherwise have to guess from the
    /// nominal bore of the pipe standing in for this region.
    scalar regionInertance() const override { return inertance_; }

    /// `rho*V/A^2` over the probe slab alone: the momentum of exactly the fluid
    /// whose pressure difference `lossAt` reports.
    scalar probeInertance() const override { return inertanceProbe_; }

    const BlockMeasure& measure() const { return measure_; }
    const polyMesh& mesh() const { return mesh_; }
    const volVectorField& U() const { return U_; }
    const volScalarField& p() const { return p_; }

    /// The fluid of this block, straight from the coupled edge's declaration.
    Rheology rheology() const override { return rheology_; }

    /// D8 increment 1: write the 1D temperature onto the 3D inlet patch and
    /// hand the wall heat rate back on the next ledger read. No-op for every
    /// block whose case declared no `thermal{}`.
    void setThermalBoundary(scalar temperature) override;
    ThermalLedger thermalLedger() const override;

    /// The per-face viscosity law the last solve assembled, or null when the
    /// block is Newtonian (which is every case that declares no fluid).
    const GeneralizedNewtonianViscosity* generalizedNewtonian() const
    {
        return nonNewtonian_.get();
    }
    /// Null for every case that declares no phases (5.78).
    const PhaseField* phases() const { return phase_.get(); }
    /// Empty (`enabled == false`) for every case that declares no
    /// `compressible{}` (5.79).
    const CompressibleMeasure& compressibleMeasure() const
    {
        return compressMeasure_;
    }
    bool compressible() const { return compressCfg_.enabled; }

    /// 5.419 (T22): the unified-PVT provider this block's SIMPLE solve was fed,
    /// or null for a case that typed a constant `nu`. When present, the block's
    /// `nuCell`/`rhoCell` price the momentum diffusion and the reported Pascal
    /// drop, so a regression can read the same numbers off the block that
    /// `chflow-pvt` reports for the same composition, temperature and pressure.
    const IProperties* properties() const { return props_.get(); }
    /// The density the drop is converted at: the provider's volume-weighted mean
    /// when present, the typed `rho` otherwise (bit for bit the old number).
    scalar pressureDensity() const { return rhoEff_; }

    label lastSweeps() const override { return measure_.sweeps; }
    bool lastConverged() const override { return measure_.converged; }

    /// §5.719 (P0-2): the alpha feedback only a transported, gravity-free
    /// phase field can serve. A block whose phases{} declares a gravity body
    /// force is refused with the reason spelled out, because the 1D row would
    /// price the same head the block's buoyancy already charges.
    bool feedbackAlphaReady() const override
    {
        return phase_ && phase_->transported()
            && phaseCfg_.gravity == Vector::zero();
    }
    std::string feedbackAlphaBlocked() const override
    {
        if (!phase_ || !phase_->transported())
            return "the partner has no transported phase field to report a"
                   " holdup from";
        return "the partner's phases{} declares a gravity body force; alpha"
               " feedback prices the same mixed-density head on the 1D row and"
               " would charge it twice (drop `gravity` from the block's"
               " phases{})";
    }
    scalar feedbackAlphaHoldup() const override
    {
        return feedbackAlphaReady() ? phase_->alphaOutlet() : 0;
    }
    scalar feedbackAlphaRhoMix() const override
    {
        return feedbackAlphaReady()
            ? phase_->mixtureDensity(phase_->alphaOutlet()) : 0;
    }


    /// The shape this block was handed, the rate and the factor read back off
    /// the inlet faces it wrote, and the factor its own field carries at the two
    /// ends of the span whose drop it reports -- all straight out of the last
    /// measure.
    ProfileLedger profileLedger() const override
    {
        ProfileLedger ledger;
        ledger.shape = measure_.inletShape;
        ledger.fluxImposed = measure_.fluxImposed;
        ledger.betaImposed = measure_.betaImposed;
        ledger.betaIn = measure_.betaIn;
        ledger.betaOut = measure_.betaOut;
        ledger.inletArea = measure_.inletArea;
        // What the region's own changing profile is worth in Pa: both sections
        // carry the same rate through the same area, so the two momentum fluxes
        // differ only by the shape factor -- positive when the region had to grow
        // a fuller profile than the one it was handed, negative when it shed the
        // excess. Reported, never collected: no term of the 1D row answers for it.
        const scalar qLedger = measure_.fluxImposed;
        if (measure_.inletArea > 0)
            ledger.dpConvectivePa =
                rho_ * (measure_.betaOut - measure_.betaIn)
                * (qLedger >= 0 ? qLedger * qLedger : -qLedger * qLedger)
                / (measure_.inletArea * measure_.inletArea);
        const std::vector<std::pair<scalar, scalar>>& ps = measure_.pressureStations;
        if (!ps.empty())
        {
            std::size_t kMax = 0;
            for (std::size_t k = 1; k < ps.size(); ++k)
                if (ps[k].second > ps[kMax].second) kMax = k;
            ledger.pRisePa = ps[kMax].second - ps[0].second;
            ledger.pRiseX = ps[kMax].first;
        }
        return ledger;
    }

    /// The eddy-viscosity model the block solves with, or null when it is
    /// laminar. Lives as long as the block, and holds references to its fields.
    const RansModel* turbulence() const { return turbModel_.get(); }

    /// The solved energy (temperature) model, or null when the block declared
    /// no `thermal{}`/`energy{}` pass. The VTU dump borrows its temperature
    /// field; no field is invented where the solver never solved one.
    const EnergyModel* energy() const { return energy_.get(); }

private:
    void buildSections();
    void buildInletProfile();
    void applyBoundary(scalar qMag);
    void measure(const SimpleResult& res, scalar qMag);
    /// 5.79: an isothermal gas duct marched along the mesh's own cross-
    /// sections. Owns the whole `lossAt` answer, so neither SIMPLE nor
    /// `applyBoundary` runs when `compressible{}` is declared.
    void solveCompressibleDuct(scalar qMag);

    polyMesh mesh_;
    scalar nu_;
    scalar rho_;
    /// 5.419 (T22): the density the block's Pascal drop and inertance are priced
    /// at. Equal to `rho_` for every case that types a constant (the old,
    /// bit-identical path); the provider's volume-weighted mean `rhoCell` when a
    /// unified-PVT `properties{}` block is declared, so the same flash that
    /// feeds the momentum diffusion also sets the pressure dimension.
    scalar rhoEff_;
    Schemes schemes_;
    SimpleControls ctl_;
    scalar probeMin_;
    scalar probeMax_;
    TurbulenceConfig turb_;

    label inletPatch_ = -1;
    label outletPatch_ = -1;
    int axis_ = 0;
    /// +1 when the flow runs along +axis_, -1 along -axis_; taken from the
    /// inlet patch's outward normal, so every measured sign follows the mesh.
    int flowSign_ = 1;
    scalar inletArea_ = 0;

    /// The shape the interface hands the inlet. `inletShape_ == "flat"` keeps the
    /// condition the coupling has always written -- one vector over the whole
    /// patch -- and any other shape writes a value per face instead, scaled so
    /// that the section integral is exactly the rate the network delivered.
    /// The weights are taken once from the mesh: they do not depend on the rate.
    std::string inletShape_ = "flat";
    /// The transverse axes this section is confined by no-slip walls. A profile
    /// varies across a wall, not across a symmetry side -- varying across the
    /// latter would ask the mesh for shear where the condition forbids it -- so
    /// the shape is applied along these axes and flat along every other one.
    std::vector<int> wallAxes_;
    std::vector<label> inletFaces_;
    std::vector<scalar> inletWeights_;   // u_f / (q/A), area-weighted mean 1

    /// `rho*V/A^2` of the region, measured on the mesh (kg/m4). The formula
    /// assumes a constant section, which `buildSections` checks rather than
    /// trusts: a region whose planes differ in area cannot be reduced to one
    /// inertance, and the block says so instead of reporting a wrong one.
    scalar inertance_ = 0;
    /// The same quantity over the probe slab only, `rho*V_probe/A^2`: the
    /// inertance of the fluid whose pressure difference is actually reported.
    scalar inertanceProbe_ = 0;

    /// Cross-section groups along the flow axis: cell indices sharing a centre
    /// coordinate, ordered the way the flow meets them, with the section's
    /// coordinate alongside.
    std::vector<std::vector<label>> sections_;
    std::vector<scalar> sectionX_;
    /// Axis-normal face groups at every cross-stream plane, patch planes
    /// included: the discrete continuity statement inside the region.
    std::vector<std::vector<label>> planes_;

    volVectorField U_;
    volScalarField p_;
    surfaceScalarField phi_;
    BlockMeasure measure_;

    /// The level the block is currently solving, and the field it accelerates
    /// away from. `unsteady_` is the case's own statement (`schemes ddt`), read
    /// once here, and it only becomes true at the first `beginTimeLevel`: a
    /// block asked to step in time but driven at an instant is a contradiction
    /// the block refuses rather than a quasi-steady answer it never claimed.
    bool unsteady_ = false;
    double levelDt_ = 0;
    scalar levelQPrev_ = 0;
    Field<Vector> UOldLevel_;

    /// §5.717 (P1-5) + §5.731: the block's warm-start state (velocity,
    /// pressure, face fluxes, unsteady history, turbulence k/dissipation/nut
    /// and their inlet values, energy temperature, phase fraction) rides the
    /// interface checkpoint under `tag`. Physics meta keys guard the restart
    /// against a file written for a different model configuration.
    void saveState(Checkpoint& cp, const std::string& tag) const override;
    void restoreState(const Checkpoint& cp, const std::string& tag) override;
    std::string checkpointUnsupportedPhysics() const override;

    /// §5.731: the turbulence model is created lazily on the first lossAt()
    /// (it reads the inlet speed applyBoundary() has just written), so a
    /// restored turbulence state is held here until the model exists and then
    /// installed before the first sweep solves anything.
    bool turbPending_ = false;
    Field<scalar> turbK_;
    Field<scalar> turbDiss_;
    Field<scalar> turbNut_;
    scalar turbInletK_ = 0;
    scalar turbInletDiss_ = 0;

    /// A non-Newtonian declaration replaces the constant `nu` the SIMPLE
    /// solver assembles with a per-face apparent viscosity. Both viscosity
    /// models hold references to the fields above, so both are declared after
    /// them and die before them.
    Rheology rheology_;
    GeneralizedNewtonianControls gnCtl_;
    std::unique_ptr<GeneralizedNewtonianViscosity> nonNewtonian_;
    std::unique_ptr<RansModel> turbModel_;

    /// 5.78: the frozen two-phase field. Only built when the case declares
    /// `phases{}`; otherwise both SIMPLE hooks stay null and the old solve
    /// is untouched. Declared after the fields above because it holds no
    /// reference to them (it only reads the mesh geometry once).
    PhaseConfig phaseCfg_;
    std::unique_ptr<PhaseField> phase_;

    /// 5.79: mutually exclusive with the phase field and with every other
    /// owner of the block's density / viscosity, because the compressible
    /// duct computes its own state station by station instead of solving the
    /// constant-density FVM equations.
    CompressibleConfig compressCfg_;
    CompressibleMeasure compressMeasure_;

    /// 5.101's thermal twin: owned only when `thermal.enabled`, so an
    /// undeclared case keeps both the null energy pointer and its old solve.
    ThermalCouplingConfig thermalCfg_;
    label thermalWallPatch_ = -1;
    scalar thermalInletT_ = 0;
    /// Declared after the flux it reads; dies before the mesh and flux it
    /// borrows. The SIMPLE loop gets this as its ONE energy hook.
    std::unique_ptr<EnergyModel> energy_;

    /// 5.419 (T22): the unified-PVT provider this block's SIMPLE solve is fed.
    /// Null for every case that types a constant `nu`. When present it owns the
    /// block's only per-face viscosity law, so no turbulence / shear-thinning /
    /// mixed-phase / compressible owner may be declared alongside it.
    std::unique_ptr<IProperties> props_;
};

// ------------------------------------------------------------------
// The partitioned outer loop
// ------------------------------------------------------------------

/// One edge's side of one interface exchange: the network was solved while the
/// pipe carried `resistance`, delivered `q`, and the partner reported `dpPa` for
/// exactly that rate. `residual` is the mismatch between what the network
/// charged and what the partner reported, relative to the partner's number:
/// zero for that edge at the common solution.
struct EdgeExchange
{
    label edge = -1;
    std::string name;
    scalar resistance = 0;
    scalar q = 0;
    scalar dpPa = 0;
    scalar residual = 0;
    /// J5 (5.453): the sign of the network's rate through this edge under
    /// the flow-sign diagram (+1 along the drawing, -1 against it); always
    /// +1 while the diagram is off, so every shipped reading is unchanged.
    int flowSign = 1;
    label sweeps = 0;
    bool blockConverged = false;
    /// The inertance the 1D momentum row carries for this edge (kg/m4), and so
    /// the region's share of the ramp's time constant. 0 where no time level is
    /// being solved -- every steady exchange.
    scalar inertance = 0;

    /// Unsteady partner only: what the partner reported splits into the part the
    /// rate's friction is worth and the part the region's acceleration is worth,
    /// `dpFrictionPa + dpInertialPa == dpPa`, both measured on the block's own
    /// field. `residual` is then the mismatch against the friction part, which is
    /// what the resistance refresh and the interface accelerator iterate on; the
    /// region's history is charged to the row, not to the coefficient, and the
    /// disagreement between the two sides' momentum is `rowError` below.
    bool unsteady = false;
    scalar dpFrictionPa = 0;
    scalar dpInertialPa = 0;
    scalar qPrev = 0;      // the committed rate this level accelerates from
    scalar dq = 0;         // q - qPrev, signed with the magnitudes both sides
                           // work in
    /// What the 1D momentum row charges for this edge at the rate the step
    /// delivers - `resistance*q + inertance*dq/dt`, plus this edge's shape term
    /// `convectiveRowPa` where the case charges the row with it - against the
    /// drop the partner's own momentum balance reports. `rowError` is the
    /// relative disagreement. For a quasi-steady partner it stays 0 because there is
    /// nothing on the 3D side to compare the row against: the region's inertance
    /// is then a convention the 1D side declares and can only be read in the
    /// path it takes. For a partner that carries its own `du/dt` the row is a
    /// claim the two sides are graded on, level by level, and no amount of
    /// interface iteration changes the grade.
    scalar rowDropPa = 0;
    scalar rowError = 0;

    /// The drop the coefficient this edge is iterated against is worth: the
    /// friction half when the partner carries its own `du/dt`, its whole drop
    /// otherwise, and on an edge whose row has taken the shape account, that
    /// number minus it. `residual` is `|resistance*q - chordPa| / chordPa`, so
    /// the chord and the row always add up to the same physical statement --
    /// which is what makes moving a term from one to the other a relabeling at
    /// a fixed rate rather than a new solve.
    scalar chordPa = 0;

    /// The shape this edge's rate arrived in, and what it is worth. `betaImposed`
    /// is the declared profile read back off the inlet faces; `betaIn` and
    /// `betaOut` are the same factor measured on the solved field at the first
    /// and last cross-section the block reports between. A plug inlet arrives
    /// short of the region's own profile and the two numbers differ in one
    /// direction, a Poiseuille inlet arrives fuller than the span it is handed
    /// and they differ in the other -- so the pair says which way the region had
    /// to move, which is more than a single imposed rate can say. What that
    /// movement is worth in the reported drop is not measured here; the only
    /// shape quantity priced by a number this interface solves is the imposed
    /// one, `rho*betaImposed*q^2/A`. An edge the case left flat reads 1 for
    /// `betaImposed` everywhere.
    /// `fluxImposed` is the section integral the inlet condition really carries,
    /// so it equals `q` whenever a shape was traded for a shape and not for a
    /// different amount of fluid.
    /// `pRisePa` is what that trade costs the reported drop directly: the highest
    /// station pressure of the same solve above its own first station, at `pRiseX`.
    /// In a constant-area duct the wall can only pull pressure down, so a rise is
    /// the entry region returning part of it, and it appears on the level that
    /// asked for the full inlet -- which is the one thing a run-end measurement
    /// cannot tell apart.
    std::string inletShape = "flat";
    scalar fluxImposed = 0;
    scalar betaImposed = 1;
    scalar betaIn = 1;
    scalar betaOut = 1;
    scalar inletArea = 0;
    scalar pRisePa = 0;
    scalar pRiseX = 0;
    /// `rho*(betaOut - betaIn)*q|q|/A^2` for this edge's last solve: the
    /// momentum-flux imbalance the region's own profile change asks for, at a
    /// rate both its sections agree on. Signed -- see `ProfileLedger`.
    /// Whether the row pays it is the case's decision, edge by edge: where the
    /// case only reports it this number is on the line and in no equation, and
    /// where the case charges the row `chordPa` has already given it up, so the
    /// two together still add up to what the block measured.
    scalar dpConvectivePa = 0;
    /// The part of `dpConvectivePa` this edge's 1D momentum row actually
    /// carries: the whole number where the case charges the row, 0 where it only
    /// reports it. `rowDropPa` contains it, `chordPa` does not.
    scalar convectiveRowPa = 0;

    /// D8 increment 1: the temperature/line-heat exchange on this pass.
    /// `inletTemperature` is what this side handed the 3D inlet, `wallHeatRate`
    /// is what the 3D energy solve reported through the declared wall patch,
    /// and `lineHeatFlux` is that heat per declared length (W/m). `t1d` is the
    /// 1D lumped node's temperature at the start of the pass; `thermalResidual`
    /// is the K the node still has to move for its enthalpy balance to close.
    /// All seven stay at zero/default on an edge with no `thermal{}`.
    bool thermalOn = false;
    scalar inletTemperature = 0;
    scalar wallHeatRate = 0;
    scalar inletHeatRate = 0;
    scalar enthalpyOut = 0;
    scalar lineHeatFlux = 0;
    scalar t1d = 0;
    scalar thermalResidual = 0;
    scalar thermalBalance = 0;

    /// §5.719 (P0-2): the alpha feedback on this pass. Off (and all zeros)
    /// unless the case declared `couple { feedback { alpha yes; } }` and the
    /// edge's partner carries a transported phase field. `holdup3d` is the
    /// flux-weighted liquid fraction the partner's last solve left at the
    /// outlet; `rhoMix1d` is the mixed density the 1D row currently prices its
    /// gravity with; `holdupHeadPa` is that density's static head over the
    /// pipe's declared elevation, signed along the drawing (positive uphill).
    /// `rowDpPa` is the network's own signed drop for the edge, so a checker
    /// can read `rowDpPa - holdupHeadPa*flowSign == dpPa` as the interface's
    /// split statement: the 1D row owns the holdup gravity, the partner owns
    /// everything else.
    bool alphaFeedbackOn = false;
    scalar holdup3d = 0;
    scalar rhoMix1d = 0;
    scalar holdupHeadPa = 0;
    scalar rowDpPa = 0;
};

/// One pass of the steady interface: every coupled edge evaluated against the
/// same network solve.
struct OuterIteration
{
    label iteration = 0;
    std::vector<EdgeExchange> edges;
    scalar networkResidual = 0;
};

struct CoupledControls
{
    label maxOuterIterations = 40;
    scalar relax = 1.0;    // interface relaxation; < 1 damps a strongly
                           // nonlinear (e.g. turbulent) partner
    scalar tolerance = 1e-9; // relative interface residual, per edge

    /// Interface quasi-Newton over the whole coefficient vector (Aitken/IQN).
    /// Off by default: for a linear partner one refresh is already the fixed
    /// point, and the plain step is exactly that refresh. The accelerated step
    /// is for partners whose drop is not proportional to their rate - for those,
    /// the plain step's interface map can have a derivative above 1 and cannot
    /// converge at all, however many passes it is given.
    bool accelerate = false;
    label qnHistory = 8;      // secant pairs the operator is built from
    scalar qnLimit = 100.0;   // safeguard: max |step| / |residual|

    /// J5 (5.453): the flow-sign diagram. The partner law is a magnitude
    /// statement (`lossAt(|q|) > 0`, "it resists the flow whichever way it
    /// runs"), so on a reversed edge the network's own SIGNED drop must be
    /// priced against the signed branch of that law or the interface
    /// residual compares a negative dpTotal to a positive dpBlock forever.
    /// With this on the interface carries the per-edge sign of the network
    /// rate and closes the q-dp statement on the side of the diagram the
    /// flow actually runs. Off (the default) the residual is the old
    /// magnitude-only comparison, byte-identical for every shipped arm.
    bool flowSignDiagram = false;

    /// §5.719 (P0-2): feed the partner's outlet holdup back into the 1D row.
    /// With `feedback { alpha yes; }` the coupled pipe's loss gains the
    /// mixed-density static head `rhoMix(alphaOutlet)*g*elevation` the partner
    /// reports each pass (relaxed with the interface relaxation), and the
    /// interface residual splits accordingly: the 1D row owns that head, the
    /// partner owns everything else. The partner must not price a gravity body
    /// force of its own at the same time - that would charge the same head
    /// twice - so a block whose phases{} declares gravity is refused. Off by
    /// default: every shipped arm is bit for bit the old interface.
    bool feedbackAlpha = false;
};

struct CoupledResult
{
    std::vector<OuterIteration> history;
    SteadyNetworkResult network;
    std::vector<label> edges;             // pipe indices, in interface order
    std::vector<EdgeExchange> state;      // the reported network's per-edge state
    scalar residual = 0;                  // the worst edge: what the stop used
    label iterations = 0;
    bool converged = false;
};

/// Gauss-Seidel on the interface: the 1D network is asked for the rate through
/// each coupled edge given the drop coefficients it currently carries, every
/// detailed model is then run at its own rate and answers with its own drop, and
/// the coefficients are refreshed. The fixed point is the state where, at every
/// edge, the drop the network charges equals the drop the detailed model reports
/// at the rate the network delivers - which is exactly the
/// continuity-plus-momentum statement at that interface.
///
/// All partners are evaluated against the *same* network solve, so one pass
/// costs one network solve plus one solve per detailed region; the edges are
/// refreshed together and the pass stops on the worst edge, which is what makes
/// a second region actually couple rather than run in its own loop.
///
/// For a laminar partner the reported drop is linear in the rate, so one
/// refresh lands on the fixed point; the relaxation and the residual are here
/// for the nonlinear ones.
///
/// `net` is mutated: every coupled pipe ends at its converged coefficient, so
/// `result.network` and `net` describe the same state. `blocks` is used, not
/// owned, and must be the same length as `edges`.
CoupledResult solveCoupled1d3d(OneDNetwork& net,
                               const std::vector<label>& edges,
                               std::vector<ICoupledElement*> blocks,
                               const CoupledControls& ctl,
                               const SteadyControls& netCtl);

// ------------------------------------------------------------------
// the transient partitioned loop
// ------------------------------------------------------------------

/// Controls for the interface exchanges inside one time step of a transient
/// run: the same statement as `CoupledControls`, applied repeatedly instead of
/// once.
struct TransientCoupledControls
{
    /// §5.717 (P1-5): optional checkpoint/restart of the coupled transient
    /// state (1D network + interface coefficients + thermal node + signs).
    /// `every` uses the same step count as the interface loop; absent means
    /// no checkpointing, so existing cases are byte-identical.
    std::string checkpointPrefix;
    std::string checkpointRestartFrom;
    long long checkpointEvery = 0;

    label maxSubIterations = 8;
    scalar relax = 1.0;
    scalar tolerance = 1e-4;
    /// As in `CoupledControls`, but the secant history is rebuilt inside every
    /// time step: the interface problem there depends on the step's own history
    /// term, so a pair from the previous step measures a different map.
    bool accelerate = false;
    label qnHistory = 8;
    scalar qnLimit = 100.0;

    /// J5 (5.453): the flow-sign diagram for the transient interface (see
    /// `CoupledControls::flowSignDiagram`). On top of the signed q-dp
    /// comparison it gives the reversal itself a continuous convention: the
    /// edge sign is latched level by level, a rate falling through zero is
    /// priced at a tiny floor instead of refusing the step, and the step's
    /// rate change counts the full |q|+|qPrev| when the flow crossed. Off
    /// (the default) the loop is byte-identical, zero rate included.
    bool flowSignDiagram = false;

    /// Where the detailed region's inertance comes from. Asked of the network
    /// (false, the default) the momentum row uses the coupled pipe's own
    /// `rho*L/A`, which is only as good as the bore the case typed in for the
    /// region. Asked of the partner (true) every coupled edge takes the
    /// `rho*V/A^2` its block measured on the region's actual geometry instead,
    /// and the term stays implicit in the same row.
    ///
    /// The two agree exactly when the pipe's nominal bore is the region's
    /// equal-area one, and disagree by the shape error of every other bore --
    /// which is the point: an irregular region has no single bore to name. That
    /// error moves the path, not the destination: the operating point carries no
    /// inertia, so both readings relax to the same rate while their first steps
    /// differ by the inertial split. What does NOT work is putting the region's
    /// momentum into the interface
    /// coefficient instead, where the partner would report
    /// `R(q)*q + M*(q - qPrev)/dt`: the coefficient then reads `a - c/R`, and a
    /// region whose rate is falling through a step reports a non-positive one
    /// whenever `dt` is below its own time constant `M/R` -- which is every
    /// transient that resolves the ramp it is iterating on.
    bool inertiaFromPartner = false;

    /// The same decision made per edge, indexed exactly like the caller's
    /// `edges`: 0 keeps that edge on the network's own `rho*L/A`, 1 asks that
    /// edge's partner for its `rho*V/A^2`, 2 asks it for the inertance of only
    /// the slab its reported drop is measured across, `rho*V_probe/A^2`. Empty
    /// (the default) leaves every edge to the switch above, so a run that names
    /// one source for the whole interface reads the same as before.
    ///
    /// Source 2 is a different question from source 1, and it is only a question
    /// at all once the partner carries its own `du/dt`: the drop handed to the
    /// interface is measured between two probe sections, so the momentum that
    /// belongs to it is the slab's, while the duct the pipe stands for is longer
    /// than the slab by whatever the probe leaves out. A quasi-steady partner can
    /// report both numbers but cannot say which one its drop is worth, so only a
    /// time-accurate one can be graded on the choice.
    ///
    /// Mixing is not a cosmetic generalisation of that switch. The two sources
    /// are two different measurements of two different things, and a network
    /// whose edges are described by drawings of uneven quality is the normal
    /// industrial case: one region is a machined duct the block can measure, the
    /// next is a drawing whose nominal bore the case typed in. Per-edge is what
    /// lets one run say "trust the block here, trust the drawing there" - and it
    /// is falsifiable per edge, because each edge's momentum row then answers to
    /// its own source while its neighbour's choice is free to disagree.
    std::vector<int> inertiaFromPartnerPerEdge;

    /// Which edges charge their own 1D momentum row with the shape account,
    /// indexed exactly like the caller's `edges`: 1 moves
    /// `rho*(betaOut - betaIn)*q|q|/A^2` out of the partner's friction chord and
    /// into the row as its own term, 0 leaves the row answering for
    /// `R*q + M*dq/dt` alone -- the behaviour every case until now relied on.
    /// Empty (the default) is all zeros.
    ///
    /// This is a split of one statement, not an extra burden on it: a charged
    /// edge's chord is reduced by the same number its row gains, so at the rate
    /// the step delivers the two edges' `rowDrop` agree, and what differs is the
    /// *derivative* the network solves with -- the chord stays linear in the
    /// rate while the row's new term is quadratic. On a rate the network pins
    /// from outside, that difference cannot be reached, and the charge is
    /// therefore a relabeling that can be graded as one; on a rate the network
    /// chooses, it is a different trajectory.
    ///
    /// One edge cannot be charged while the chord keeps paying for it, so a
    /// charged edge whose friction does not survive the reduction is a fatal,
    /// not a silent fallback: the case asked the block for a momentum flux the
    /// region's wall cannot account for.
    std::vector<int> convectiveIntoRowPerEdge;

    /// The optional conjugate-heat pass, read from the 3D detail dict and
    /// handed to the interface as well as to each partner block. Disabled by
    /// default: every existing case keeps the hydraulic-only loop.
    ThermalCouplingConfig thermal;
};

/// One interface exchange inside one time step: every coupled edge evaluated
/// against the same uncommitted step. `newtonResidual` is that 1D step's own
/// convergence, shared by the edges because it is one solve.
struct TransientInterfacePass
{
    label pass = 0;
    std::vector<EdgeExchange> edges;
    double newtonResidual = 0;
};

/// A time step every interface agreed on, with the whole 1D state at it, so a
/// caller can read the transient response without solving anything again.
struct TransientCoupledStep
{
    double t = 0;                    // the time the step arrives at
    label passes = 0;
    std::vector<EdgeExchange> edges; // the accepted pass, one per coupled edge
    std::vector<double> pressure;    // every node, at the accepted state
    std::vector<double> flowRate;    // every pipe, at the accepted state
    std::vector<TransientInterfacePass> history;
    /// D8 increment 1: worst absolute T1-balance mismatch over the coupled
    /// edges at this accepted step (K). Zero on a case without `thermal{}`.
    scalar thermalResidual = 0;
};

struct TransientCoupledResult
{
    std::vector<label> edges;
    std::vector<std::string> nodeNames;
    std::vector<std::string> pipeNames;
    std::vector<TransientCoupledStep> steps;
    std::vector<EdgeExchange> state;  // the last step's accepted per-edge state
    scalar residual = 0;              // the worst edge at that last step
};

/// Advance a transient 1D network whose coupled pipes are handed to detailed
/// models, exchanging rate for drop inside every time step: the step is solved
/// with the coefficients the interface currently carries, every partner is run
/// at the rate that step delivers through its own edge, and the coefficients are
/// refreshed from the drops reported - all without committing the step, so a
/// refresh re-solves the same step from the same start. The step commits once
/// every edge agrees, and the coefficients carry into the next step, where the
/// same statement has to hold at the new rates.
///
/// A partner that is only asked at an *instant* - every quasi-steady block and
/// every analytic law, which is every case until the region's own `du/dt` was
/// wanted - reports a drop that depends on nothing but the rate, and that is what
/// keeps the interface stable. A time-accurate partner would report its region's
/// inertial term `M*(q - qPrev)/dt` inside that drop, so the coefficient the
/// network solves for would read `a - c/R` - and a region whose rate falls through
/// a step hands the network a non-positive one whenever `dt` is below its own time
/// constant `M/R`, which is every transient that resolves the ramp it iterates on.
/// The interface avoids the same failure from the other side: it refreshes on the
/// friction part of what the partner reports, so the coefficient keeps depending on
/// the rate alone, and charges the acceleration part to the momentum row, where an
/// inertance already sits.
///
/// `inertiaFromPartner` - or `inertiaFromPartnerPerEdge`, which makes the same
/// decision edge by edge inside one run - decides where that row's number comes
/// from: the coupled pipe's nominal `rho*L/A`, the block's `rho*V/A^2` over the
/// whole region, or the block's `rho*V_probe/A^2` over only the slab the reported
/// drop is measured across. When the bore is the equal-area one and the source is
/// the region's, the first two are the same number and the trajectory is identical
/// to machine precision; otherwise they differ by exactly the error a bore carries
/// for a region that has no bore, and for a quasi-steady partner that error lives
/// in the path (the first step's inertial split, the ramp's time constant) rather
/// than in the operating point both relax to.
///
/// The split is falsifiable on its own as well: the ramp's time constant is
/// `(M_X + M_By)/(m_X R_X + m_By R_By)`, so a region whose inertance is read
/// wrong by a shape factor ramps wrong by that factor's share of the loop. With
/// `schemes{ ddt Euler; }` the block also states which inertance its own
/// acceleration was worth (`inertanceDynamic`, against the installed row), so the
/// choice of source stops being a convention and becomes a graded claim - one no
/// amount of interface iteration can change.
///
/// A step any edge cannot agree on is fatal: continuing would commit a state
/// whose sides disagree, and the rest of the series would inherit it.
///
/// `net` is mutated: it ends at the last committed step, with every coupled pipe
/// carrying the coefficient that step was solved with. `blocks` is used, not
/// owned, and must be the same length as `edges`.
TransientCoupledResult solveTransientCoupled1d3d(TransientNetwork& net,
                                                 const std::vector<label>& edges,
                                                 std::vector<ICoupledElement*> blocks,
                                                 const TransientCoupledControls& ctl,
                                                 double dt, double endTime);

} // namespace coupling
} // namespace cf
