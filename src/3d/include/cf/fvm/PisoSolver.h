#pragma once

#include "cf/fvm/EddyViscosity.h"
#include "cf/fvm/EnergyCoupling.h"
#include "cf/fvm/MrfZone.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/Properties.h"
#include "cf/fvm/FvMatrix.h"

namespace cf
{

/// Controls for one step of the transient incompressible coupling; plays the
/// role of OpenFOAM's pisoFoam fvSolution + controlDict pair.
/// 5.413 (T9): dual (pseudo-)time iteration inside ONE physical time step.
///
/// PISO's correctors iterate the pressure-velocity coupling at a FIXED physical
/// time level, but they do not re-solve the momentum: the momentum is assembled
/// once per step (pisoSolver.cpp), so a stiff step - fast transient, coarse
/// physical dt, a body force or a porous sink that depends on the very velocity
/// it is solving for - converges to whatever H(U) happened to be when the
/// momentum was written. Dual time fixes that by iterating the WHOLE step: the
/// momentum is re-assembled from the current velocity, with an extra
///
///     (V / dtau) * (U - U_innerPrev)
///
/// term, until the velocity stops moving. Nothing about the physics changes: at
/// an inner fixed point U == U_innerPrev, the pseudo term is identically zero,
/// and the equations left standing are exactly the physical-time discretisation
/// the single pass solves. Dual time therefore buys a *converged* answer to the
/// same system, not a different system. The single pass is an *unfinished* version
/// of that system, so dual time does move the answer at fixed dt - by 3.1e-3 of the
/// peak pressure on the Forchheimer case - and the acceptance anchors are the two
/// limits that prove the movement is convergence rather than a new model: dtau -> inf
/// reproduces the single pass to 3.5e-6 relative, and the converged inner answer lands
/// on the single pass's own dt-refinement ladder one rung finer (1.5e-8 relative at
/// two separate rungs), i.e. the inner iteration buys exactly a step-size halving.
///
/// dtau is a pseudo-time step, so it must not be confused with the physical one:
/// localTimeScale takes dtau_c = cfl * V_c / sum_f |phi_f|, the convective bound the
/// steady solvers use, and localTimeScale off takes dtau = dt everywhere - the plain
/// "iterate the step until it stops changing" reading, and the recommended setting.
///
/// Two regimes of dtau are deliberately not offered. Below dt the run is refused
/// (see pisoSolver.cpp): the pseudo term is absent from the pressure equation, so a
/// stiff pseudo step converges onto a biased answer. Above dt the term only weakens,
/// which is why larger cfl drifts back toward the single pass rather than past it -
/// the projection coefficient rAU comes out of the same diagonal, so a dtau that is
/// much larger than dt leaves the momentum lag partly repriced and much smaller than
/// dt takes pressure authority away from the projection. dtau = dt is where the two
/// errors cross, and the family is monotone on either side of it.
struct DualTimeControls
{
    bool on = false;
    scalar innerTol = 1e-6;       // relative max|dU|/max|U| that ends the loop
    int maxInner = 20;            // inner passes at most (>= 2 when on)
    scalar cfl = 5.0;             // pseudo-time CFL for the local scale
    bool localTimeScale = true;
};

struct PisoControls
{
    scalar dt = 0.01;
    /// 5.678 (K3): theta weight of the Crank-Nicolson momentum arm
    /// (`schemes { ddt CrankNicolson; }` and/or ddtExceptions U=CrankNicolson).
    /// 0.5 is pure Crank-Nicolson (second order, A-stable); 1.0 is backward
    /// Euler and is assembled bit for bit as the Euler arm. Values outside
    /// [0.5, 1.0] are refused in the solver (theta < 0.5 is not A-stable).
    /// Ignored unless the U time scheme is CrankNicolson.
    scalar cnTheta = 0.5;
    int correctors = 2;             // pressure-velocity correctors per step
    scalar continuityTol = 1e-10;   // stop correcting below this max|div(phi)|
    scalar linearTol = 1e-8;
    int linearMaxIter = 2000;
    int nonOrthCorrectors = 2;
    /// 5.418 (W4): opt-in linear solver for the PRESSURE Poisson equation
    /// only; empty keeps every existing step bit for bit. See SimpleControls.
    /// 5.490 (NATGM): `gmres` / `gmresIlu` also cover the momentum solve.
    std::string linearSolver;
    /// FL2 (W4): AMG setup-reuse ceiling, exactly as in SimpleControls (see the
    /// comment there). Zero -- every existing case -- keeps the 5.418 bit-exact
    /// reuse rule; only consulted when linearSolver is `amg`.
    scalar amgReuseTol = 0;
    /// 5.418 (W4): optional cross-step AMG setup cache owned by the caller
    /// (the app). Null -- every existing caller -- leaves the step function
    /// with a cache local to the step, still reused across its pressure
    /// correctors. Only consulted when linearSolver is `amg`.
    AmgSetupCache* amgCache = nullptr;
    Vector bodyForce = Vector::zero(); // acceleration (m/s2), i.e. -grad(p)/rho

    /// Optional per-cell acceleration (m/s2) added to `bodyForce`, null for
    /// none. It enters the momentum equation as a source, so it is carried by
    /// `HbyA` and therefore reaches the flux through the interpolated response
    /// - the same pairing the pressure uses between its cell gradient and its
    /// face normal gradient. A surface force needs that pairing: the pressure
    /// balances it where the momentum equation is written (cells) and where
    /// continuity is closed (faces), and a force that reaches only one of the
    /// two leaves the other to accelerate the fluid.
    const Field<Vector>* cellForce = nullptr;

    /// 5.407 (T7): an optional Darcy-Forchheimer zone (see PorousZone.h), the
    /// same hook and the same lag SIMPLE applies. Null leaves the row unchanged.
    const IPorousResistance* porous = nullptr;

    /// 5.444 (M1): an optional rotating frame (see MrfZone.h), the same hook
    /// and the same lag SIMPLE applies: centrifugal on the right-hand side
    /// (an exact gradient the projection absorbs), Coriolis lagged on the
    /// velocity of the pass being assembled. Null leaves the row unchanged.
    const IMrfSource* mrf = nullptr;

    /// 5.409 (T14): fluid properties (nu per cell, rho per cell) supplied by the
    /// case instead of the scalar `nu` argument. Null -- every existing case --
    /// leaves the assembly on the path it has always taken, bit for bit. Declared
    /// together with a turbulence model is refused: the turbulence face field
    /// already carries the laminar nu, so adding a second viscosity would be a
    /// silent doubling rather than a model.
    IProperties* props = nullptr;

    /// 5.415 (W3): re-ask the provider about the state of THIS step before the
    /// momentum equation is assembled, so a transient run's viscosity follows
    /// its own pressure (and temperature, when `temperature` is supplied)
    /// instead of staying at the state the case was loaded with. False -- every
    /// case that has ever run -- keeps the old single post-run update.
    bool propsOnline = false;
    scalar propsTol = 1e-6;
    const Field<scalar>* temperature = nullptr;

    /// 5.482 (VARDEN): variable-density (low-Mach) momentum and EOS density
    /// coupling. Non-null switches the step from the kinematic equation
    ///   dU/dt + div(phi,U) - laplacian(nu,U) = -grad(p_kin) + f
    /// to the mass-based one (rho from `props->rhoCell()`, mu = rho*nu):
    ///   rho dU/dt + div(rho_f phi, U) - div(mu grad U) = -grad(p) + rho f,
    ///   (rho(p) - rho(pStart)) V/dt + div(rho_f phi) = 0,  p in Pa,
    ///   phi still volumetric (m3/s). The last term is linearised as
    ///   d(rho)/dp * V/dt * (p - pStart): a diagonal mass-storage term from
    ///   `densityEos->drhoDpCell()`, so the EOS density closes mass
    ///   conservation instead of entering only through the lagged face flux.
    /// At the start of each step `densityEos->refreshDensity(p, T, propsTol)`
    /// re-prices rho from the ABSOLUTE pressure field p [Pa] (one EOS lag per
    /// step: density frozen while the momentum and pressure equations of that
    /// step are solved), and `drhoDpCell()` must be finite and non-negative.
    /// Null -- every existing case -- keeps the kinematic step bit for bit.
    /// Requires `props`; the options it does not carry (dual time, porous,
    /// mrf, cellForce, continuitySource, cellInvRho, ALE, backflow patch,
    /// total-pressure patches, backward ddt) are refused in the solver rather
    /// than silently dropped.
    IDensityFromPressure* densityEos = nullptr;

    /// Optional per-cell 1/rho multiplying the momentum response rAU, so the
    /// pressure correction (and the flux built from rAUf) sees the mixture
    /// density of a two-phase field. Null (the only value every existing case
    /// leaves it at) keeps the step byte-for-byte the unit-density projection.
    const Field<scalar>* cellInvRho = nullptr;

    /// 5.650 (P1-11): per-cell kinematic Wood compressibility `rho_mix * beta`
    /// [s^2/m^2] adding the pressure storage C = betaK V/dt to the pressure
    /// equation (div U = -betaK Dp/Dt, p is the kinematic pressure m^2/s^2).
    /// Null keeps every existing step bit for bit. Only the non-variable-density
    /// path is supported; combining it with densityEos is refused.
    const Field<scalar>* compressibility = nullptr;

    /// 5.415 (T11): per-cell EXTENSIVE source added to the right-hand side of
    /// the pressure equation, the projection target div(u) = source/V. The
    /// axisymmetric wedge needs it because the constraint in cylindrical
    /// components is div(u) = -u_r/r, not div(u) = 0 (Ferziger & Peric, ch. 4);
    /// WedgeSource::continuitySource assembles it. Null -- every case that has
    /// ever run -- leaves the Poisson right-hand side exactly as it is.
    const Field<scalar>* continuitySource = nullptr;

    /// 5.401 (N1): second-order backward differencing in time. When the case
    /// asks for `schemes { ddt backward; }` the momentum needs three time
    /// levels, so the caller supplies the level BEFORE `U` at the start of the
    /// step together with the step that separated them. Null / dtPrev <= 0
    /// means there is no quadratic to fit -- the first step of a run -- and the
    /// step is taken with first-order Euler, which is what every second-order
    /// transient scheme does on its own start-up.
    const Field<Vector>* uTimeOldOld = nullptr;
    scalar dtPrev = 0.0;

    /// 5.413 (T9): dual time. Default off -- every existing case takes the
    /// single-pass step it has always taken, bit for bit.
    DualTimeControls dual;

    /// 5.401 (N3): a pressure outlet lets the flow leave at a prescribed static
    /// pressure with the velocity extrapolated out of the domain -- and when the
    /// gradient reverses, something must say what the fluid carries back IN.
    /// `backflowPatch` is that patch; every face of it the flux enters through
    /// is given `backflowVelocity` instead of the extrapolated interior value
    /// (the role of Fluent's "backflow: uniform" and of OpenFOAM's
    /// pressureOutletVelocity). -1 leaves the outlet's velocity purely
    /// extrapolated, which is the documented behaviour every existing case
    /// relies on.
    label backflowPatch = -1;
    Vector backflowVelocity = Vector::zero();

    /// 5.446 (A1): ALE mesh velocity, per vertex (the layout Ale.h's
    /// meshVertexVelocity returns). Null -- every case that has ever run --
    /// keeps the absolute flux bit for bit. With it, every flux in the step
    /// (predictor, boundary closure, momentum convection, backflow) carries the
    /// RELATIVE flux phi = (U - U_m).Sf, so a uniform field on a translating
    /// mesh is a fixed point of the correctors. A total-pressure or cyclic
    /// patch combined with it is refused (Ale.h's rejectAleIncompatibleBcs).
    const Field<Vector>* meshVertexVel = nullptr;

    /// 5.446 (A2): the cell volumes BEFORE the mesh moved to its current
    /// geometry (the caller moves the mesh, then steps). Requires
    /// `meshVertexVel`. With it the step closes continuity on the ALE identity
    ///   div(phi_rel) = -dV/dt,   dV/dt = (V_new - V_old) / dt,
    /// prices the momentum history term on the OLD volume (fvm::ddt assembles
    /// V_new U - V_new U_old; the step subtracts (dV/dt) U_old so the fixed
    /// point of a rigidly translating fluid in a deforming cavity is exact),
    /// and reports the per-cell GCL residual dV/dt - sum_f U_m,f.Sf_f (max in
    /// PisoStepResult::gclResidualMax and the step log). Without it the mesh is
    /// taken as volume-preserving and the closure stays div(phi_rel) = 0.
    /// A BDF2 history (uTimeOldOld + dtPrev) with a deforming mesh is refused:
    /// the quadratic levels would need V_old and V_oldOld, and the caller
    /// carries only one old geometry.
    const Field<scalar>* cellVolumesOld = nullptr;
};

struct PisoStepResult
{
    int correctorsUsed = 0;
    scalar predictedContinuityError = 0; // before the correction
    scalar continuityError = 0;          // after the last correction
    scalar pressureCorrectionMax = 0;
    bool converged = false;              // continuityTol reached
    int backflowFaces = 0;               // 5.401 (N3): outlet faces the flow
                                         // re-entered through this step
    /// max|div(phi)| recorded after each corrector, so callers can see the
    /// residual contract across the corrector loop
    std::vector<scalar> correctorResiduals;

    /// 5.413 (T9): how many inner passes the step took, the relative velocity
    /// defect the last one left, and whether that defect reached innerTol. A
    /// step that exhausted maxInner is NOT converged, and callers must not
    /// report it as one.
    int innerIterations = 1;
    scalar dualDefect = 0.0;
    bool dualConverged = true;

    /// 5.415 (W3): online property updates this step performed, and the cell
    /// count the last one moved past `propsTol`.
    long propsUpdates = 0;
    label propsMoved = 0;

    /// 5.482 (VARDEN): EOS density refreshes this step performed and the cell
    /// count whose density the last refresh moved past `propsTol`.
    long densityUpdates = 0;
    label densityMoved = 0;

    /// 5.446 (A2): max |dV/dt - sum_f U_m,f.Sf_f| over the cells, the Geometric
    /// Conservation Law defect of the mesh motion this step was given. 0 when
    /// the step has no ALE mesh velocity or no old volumes.
    scalar gclResidualMax = 0;
};

/// Transient incompressible pressure-velocity coupling (PISO) for
///   dU/dt + div(phi,U) - laplacian(nu,U) = -grad(p) + f,   div(U) = 0
/// assembled on ChuanFlow's own operators, structured after pisoFoam:
///   1. momentum once per step, with the previous step's flux and p^n;
///   2. HbyA = rAU*(H(U) + V grad(p^n))/V, the pressure-free momentum response;
///   3. per corrector: flux predictor from HbyA, an implicit Poisson for the
///      FULL p with the face-interpolated response rAUf, then
///      U = HbyA - rAU grad(p) and phi -= rAUf SnGrad(p)|Sf| (pEqn.flux()).
/// rAU = V/aDiag is the physical momentum response. Because fvm::ddt puts V/dt
/// on the momentum diagonal, rAU <= dt bounds every correction, so no
/// under-relaxation is needed (unlike steady SIMPLE, which is Jacobi-scaled and
/// lag-limited - see SimpleSolver.h). Time accuracy is first order with the
/// default Euler ddt and second order with `backward` (5.401, see below).
/// rAUf is formed once per step; HbyA is rebuilt from the velocity the
/// previous corrector corrected at the top of every later corrector. That is
/// the standard PISO neighbour correction: a second corrector sees the
/// neighbours' pressure corrections through the momentum off-diagonal and so
/// reduces the time-splitting error, rather than re-solving the same fixed
/// point.
/// Time accuracy is second order when `schemes.ddt == "backward"` and the
/// caller carries `uTimeOldOld` + `dtPrev` (5.401); the momentum diagonal then
/// carries 3V/(2 dt) instead of V/dt, so rAU = V/aDiag stays bounded -- by
/// 2 dt/3 rather than dt -- and every stability argument below holds a fortiori. The closed flux is never carried into the next full-p equation (that
/// would invert L(p) ~ 0 and collapse p). Non-orthogonal correction work stays
/// inside the Poisson solve (`ctl.nonOrthCorrectors`).
/// Solving for p rather than accumulating a correction p' is what keeps this
/// collocated arrangement usable: p' accumulation feeds a bell-shaped pressure
/// mode that the interpolated gradient is blind to, while here the pressure
/// enters the flux only through the compact SnGrad - the operator the Poisson
/// equation inverts - so the mode cannot be pumped.
/// Measured limit (tests/cases/startedChannel): the step is exact and steady for
/// a diffusion number nu*dt/min(cell edge)^2 <= 0.5; above it a streamwise
/// pressure ramp plus cross-flow roll - the Poisson equation's weakest mode on
/// a stretched mesh, damped only by viscosity - grows per step out of roundoff
/// until the linear solves break down near nu*dt/dy^2 = 1. Keep the diffusion
/// number at or below 0.5; the app reports the breakdown instead of hiding it.
/// Solves one time step. `turb` (null for laminar) is advanced with the
/// previous step's velocity and flux before the momentum equation, and the
/// momentum diffusion then uses its face-wise nu + nut, so the wall shear of a
/// wall-function mesh comes from the law of the wall rather than from the
/// viscosity of the first cell.
/// `energy` (null when the case has no thermal field) is advanced after the
/// correctors, with the flux the step closed on, and its Boussinesq
/// acceleration forces the momentum equation of the next step. `cellForce`
/// stays the hook for forces the caller supplies itself - the VOF surface
/// tension - and both add.
/// 5.413 (T9): read `dualTime{}` out of a `piso{}` block into ctl.dual, with the
/// declaration validated where it is written: an inner tolerance of zero asks for
/// an infinite loop, maxInner below 2 asks for a pass that is not an iteration,
/// and a non-positive CFL asks for a pseudo step of zero - all three would either
/// hang or silently do nothing, and neither is a thing a case should be allowed to
/// say. Absent the block, ctl.dual keeps its default (off), so every case that
/// never heard of dual time takes exactly the step it takes today.
class Dictionary;
void loadDualTime(const Dictionary& pisoBlock, PisoControls& ctl);

PisoStepResult solveTransientIncompressiblePiso(polyMesh& mesh,
                                                volVectorField& U,
                                                volScalarField& p,
                                                surfaceScalarField& phi,
                                                scalar nu,
                                                const Schemes& schemes,
                                                const PisoControls& ctl,
                                                IEddyViscosity* turb = nullptr,
                                                IEnergyCoupling* energy = nullptr);

} // namespace cf
