#pragma once

#include "cf/common/Vector.h"
#include "cf/fvm/EddyViscosity.h"
#include "cf/fvm/EnergyCoupling.h"
#include "cf/fvm/MrfZone.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/Properties.h"
#include "cf/fvm/FvMatrix.h"

namespace cf
{

/// Controls for the steady incompressible pressure-velocity coupling,
/// playing the role of OpenFOAM's simpleFoam fvSolution block.
struct SimpleControls
{
    int maxIterations = 200;
    scalar continuityTol = 1e-6;  // max |div(phi)| / domain scale
    scalar pcorrTol = 0;          // max pressure change between sweeps; the
                                  // honest outer stop: the predictor flux is
                                  // HbyA-only, so its divergence floors at the
                                  // HbyA/pressure-flux imbalance and the
                                  // continuityTol branch is often unreachable
                                  // (0 disables)
    scalar momentumTol = 0;       // max |U - U_old| / max|U|; required in both
                                  // stop branches (0 disables). Continuity
                                  // cannot see the momentum balance, so without
                                  // it a streamwise-uniform case -- every phi
                                  // zero -- reads continuity 0 and stops on the
                                  // first iteration, before the wall shear has
                                  // been felt
    /// 5.669 (P1-LOWMACH): velocity scale the relative momentum change is
    /// measured against once max|U| has fallen below it (0 -- default --
    /// keeps the historical dU / max|U|). At a rest state max|U| is round-off
    /// and the ratio to it is O(1) forever: the pRgh-stratified column sits
    /// at 1e-16 m/s and would never report settled. Setting the floor to the
    /// smallest velocity the case cares about turns the criterion into "the
    /// change is below momentumTol times that velocity".
    scalar momentumFloor = 0;
    scalar linearTol = 1e-7;
    int linearMaxIter = 2000;
    int nonOrthCorrectors = 2;
    /// 5.418 (W4): opt-in linear solver for the PRESSURE Poisson equation
    /// only (the momentum equation keeps its native path). Empty -- every
    /// case that has ever run -- is bit for bit the old solve. `amg` is the
    /// aggregation-AMG-preconditioned CG, `diagonal` the native solve with
    /// the iteration report on; 5.490 (NATGM) adds `gmres` / `gmresIlu`
    /// (restarted GMRES with inverse diagonal / ILU(0)), which also apply to
    /// the non-symmetric momentum equation. Unknown words are refused at
    /// parse time.
    std::string linearSolver;
    /// FL2 (W4): the AMG setup-reuse ceiling, in relative CSR-entry terms. Zero
    /// -- every case that has ever declared `linearSolver amg` -- keeps 5.418's
    /// rule exactly: reuse only when the assembled matrix is bit-identical,
    /// which for an upwind run it never is (registered reuse rate 0). With a
    /// positive value, a matrix whose SPARSITY is identical and whose entries
    /// moved by no more than this fraction refreshes the existing hierarchy
    /// (aggregates and coarse patterns frozen, Galerkin values, smoother
    /// diagonals and the coarsest factor re-derived from the CURRENT matrix).
    /// Only consulted when linearSolver is `amg`; declaring it any other way is
    /// refused, because a key that silently changes nothing is worse than none.
    scalar amgReuseTol = 0;
    scalar relaxU = 0.7;
    scalar relaxP = 0.3;
    scalar pRelaxStart = 0; // startup pressure-relaxation floor: the coupling
                            // starts at this factor and opens toward relaxP
                            // as the solved-pressure step shrinks relative
                            // to |p| (0 = relaxP from the first sweep)
    Vector bodyForce = Vector::zero(); // acceleration (m/s2), i.e. -grad(p)/rho

    /// Optional per-cell acceleration (m/s2) added to bodyForce; null means
    /// none. The counterpart of PisoControls::cellForce for a steady solve:
    /// it enters the momentum right-hand side as V*f, so HbyA and the flux
    /// see the same force the pressure balances. A null pointer takes the
    /// original expression unchanged (bit for bit).
    const Field<Vector>* cellForce = nullptr;

    /// 5.407 (T7): an optional Darcy-Forchheimer zone (see PorousZone.h). Null
    /// -- every case that has ever run -- leaves the momentum row untouched, bit
    /// for bit. With it the row takes V*(nu/K + C|u|) on its own diagonal from
    /// the velocity of the sweep being assembled.
    const IPorousResistance* porous = nullptr;

    /// 5.444 (M1): an optional rotating frame (see MrfZone.h). Null -- every
    /// case that has ever run -- leaves the momentum right-hand side untouched,
    /// bit for bit. With it the cell takes the centrifugal acceleration (an
    /// exact gradient, so the pressure absorbs it: solid-body rotation keeps
    /// U at rest and builds the paraboloid) and the Coriolis acceleration
    /// lagged on the velocity of the sweep being assembled -- the same
    /// one-sweep lag the porous sink uses.
    const IMrfSource* mrf = nullptr;

    /// 5.409 (T14): fluid properties (nu per cell, rho per cell) supplied by the
    /// case instead of the scalar `nu` argument. Null -- every existing case --
    /// leaves the assembly on the path it has always taken, bit for bit. Declared
    /// together with a turbulence model is refused: the turbulence face field
    /// already carries the laminar nu, so adding a second viscosity would be a
    /// silent doubling rather than a model.
    IProperties* props = nullptr;

    /// 5.415 (W3): the properties provider is re-asked about the state the
    /// sweep has reached, ON EVERY OUTER ITERATION, instead of once after the
    /// solve. `propsOnline` false -- every case that has ever run -- keeps the
    /// single post-solve update the apps do themselves. With it on, the
    /// momentum diffusion coefficient of the next sweep is the viscosity the
    /// fluid has at the pressure (and, when `temperature` is supplied, the
    /// temperature) of this one; `propsTol` is the relative change below which
    /// the face field is not rebuilt.
    bool propsOnline = false;
    scalar propsTol = 1e-6;
    /// Cell temperature [K] handed to the provider; null asks about pressure
    /// alone, which is what every existing case means.
    const Field<scalar>* temperature = nullptr;

    /// A physical time step for the momentum equation. Zero -- every case that
    /// has ever asked for a steady solve -- leaves the equation exactly as it
    /// was; with it, `fvm::ddt(UEqn, *uTimeOld, dt)` joins the balance, so the
    /// fixed point of the same iteration is one implicit-Euler step instead of
    /// a steady state.
    ///
    /// `uTimeOld` is the velocity the caller left at the previous time level,
    /// and it belongs to the *level*, not to the previous sweep: the sweeps of
    /// one step are iterations on the same step, so they all see one history.
    /// Putting V/dt on the diagonal bounds the response rAU = V/aDiag by dt,
    /// which is the damping steady SIMPLE has to buy with under-relaxation.
    /// Both halves are checked against each other rather than trusted: a step
    /// without a scheme, or a scheme without a field, is a contradiction the
    /// caller has to resolve.
    scalar dt = 0;
    const Field<Vector>* uTimeOld = nullptr;

    /// 5.417 (W4): build the predictor flux from the PRESSURE-FREE response.
    ///
    /// The deferred split solves the momentum equation with -V grad(p^n) on its
    /// right-hand side, so the solved field already carries the pressure
    /// response rAU (force - grad p^n); `correctFluxes` then subtracts
    /// rAUf snGrad(p) Sf a second time. On a streamwise-uniform flow with a
    /// volumetric sink that double counting is exact and measurable: the flux
    /// ends up (1 + rAUf pd) times the cell velocity, so continuity forces
    /// U = phi / (1 + rAUf pd) and a Darcy slab reads 1/(1+rAUf pd) of its
    /// closed form -- 0.0336631 instead of 0.04 on the 5.407 slab, where
    /// rAUf pd = 0.2. Removing the deferred response from the predictor
    /// (Hfree + relaxU rAU grad p^n) restores flux(HbyA) = flux(U).
    ///
    /// Off by default: it moves every case whose pressure gradient is a
    /// measurable share of rAUf, and the standing suite is its witness.
    bool pressureFreePredictor = false;

    /// 5.446 (A1): ALE mesh velocity, per vertex (the layout Ale.h's
    /// meshVertexVelocity returns). Null -- every case that has ever run --
    /// keeps the absolute flux bit for bit. With it, the predictor flux, the
    /// boundary closure and the momentum convection all carry the RELATIVE
    /// flux phi = (U - U_m).Sf, so a uniform field on a translating mesh is a
    /// fixed point of the iteration. A steady solve has no time level, so it
    /// cannot price a volume change: the mesh motion must be volume-preserving
    /// (a rigid translation/rotation); a deforming mesh belongs to PISO, which
    /// carries the dV/dt closure (PisoControls::cellVolumesOld). A
    /// total-pressure or cyclic patch combined with it is refused (see
    /// Ale.h's rejectAleIncompatibleBcs).
    const Field<Vector>* meshVertexVel = nullptr;

    /// 5.561 (SIMPLEOUT): the pressure-outlet backflow model, the steady twin
    /// of PisoControls::backflowPatch (5.401 N3). `backflowPatch` is the one
    /// `type pressureOutlet` patch of the case; after every sweep's velocity
    /// update the faces of it the closed flux ENTERS through get
    /// `backflowVelocity` in the cell behind them and the flux they carry is
    /// rebuilt from it, while leaving faces keep the extrapolated interior
    /// value (OutletBackflow.h). -1 -- every case without such a patch --
    /// leaves the sweep bit for bit unchanged.
    label backflowPatch = -1;
    Vector backflowVelocity = Vector::zero();
};

struct SimpleResult
{
    int iterations = 0;
    scalar finalContinuityError = 0;
    scalar finalMomentumResidual = 0;
    bool converged = false;
    /// 5.415 (W3): online property updates performed inside the sweep loop, and
    /// the cell count the last one moved past `propsTol`.
    long propsUpdates = 0;
    label propsMoved = 0;
    /// 5.561 (SIMPLEOUT): the most reversed pressure-outlet faces any one
    /// sweep fed back through (0 when the flow leaves everywhere or the case
    /// declares no backflow patch).
    int backflowFaces = 0;
};

/// Steady incompressible pressure-velocity coupling with consistent momentum
/// interpolation (Rhie-Chow), structured after OpenFOAM's incompressibleFluid
/// SIMPLE but implemented on ChuanFlow's own operators:
///   1. momentum:  div(phi,U) - laplacian(nuEff,U) = V (bodyForce -
///      grad(p^n)); the solved x is the physical response to the current
///      pressure iterate
///   2. HbyA:      the pressure-free blend (1-relaxU) UOld + relaxU x,
///      constrained to keep prescribed boundary fluxes (constrainHbyA)
///   3. flux:      phi = flux(HbyA) only -- no cell pressure gradient enters
///      the predictor; net-balance scaled when no patch carries a fixed p
///      (p.needReference() / adjustPhi)
///   4. pressure:  laplacian(rAUf, pFull) = div(phi) solved on the FULL
///      pressure under the case's own p boundary conditions, with the
///      physical momentum response rAU = V/aDiag (OpenFOAM's 1/UEqn.A());
///      a p'-correction pinned to 0 on pressure-fixed patches would freeze
///      whatever error p^n carries there and the fixed point absorbs it
///      through the boundary cells
///   5. correct:   phi -= rAUf SnGrad(pFull)|Sf with the SOLVED (unrelaxed)
///      pressure, so the reported flux is divergence-free; p then relaxes
///      toward it by aP and U = HbyA - aP rAU (grad(pFull) - grad(p^n)) --
///      the deferred split of OpenFOAM's U = HbyA - rAtU grad(p_relaxed)
/// The flux closure and the velocity response share one operator, so the
/// fixed point is the discrete momentum balance
/// aDiag U - offdiag U = V bodyForce - V grad(p) with p the physical
/// pressure pinned by its own boundary conditions (measured on the
/// verification channel: inlet p converges to the analytic 1.2).
/// Startup: on streamwise-elongated domains the sweep-1 predictor imbalance
/// is closed by the local-response Poisson at K x the physical pressure
/// (measured K ~ 70 on the 100x20 channel); a large pressure step feeds that
/// overshoot back through grad(p) and the coupling oscillates with gain ~ K.
/// pRelaxStart floors the pressure relaxation while the solved-pressure step
/// is large relative to |p|; as the step shrinks the factor opens toward
/// relaxP, where the fixed-point 2-cycle rate |1 - 2 relaxP| vanishes
/// (measured: the channel's continuity decays at exactly 1 - 2 relaxP per
/// sweep).
/// `turb` (null for laminar) is advanced once per outer iteration and supplies
/// the face-wise nu + nut for the momentum diffusion, so on a wall-function
/// mesh the wall shear is the law-of-the-wall value.
/// `energy` (null when the case has no thermal field) transports temperature
/// with the flux of the sweep just closed, once per outer iteration, and its
/// Boussinesq acceleration forces the momentum equation of the next one.
/// A case is converged when the pressure has stopped moving (pcorrTol -- the
/// |dp| branch is the primary signal here) or the predictor continuity is
/// below continuityTol, *and* the velocity has stopped changing at the
/// relative level momentumTol asks for.
SimpleResult solveIncompressibleSimple(polyMesh& mesh,
                                       volVectorField& U,
                                       volScalarField& p,
                                       surfaceScalarField& phi,
                                       scalar nu,
                                       const Schemes& schemes,
                                       const SimpleControls& ctl,
                                       IEddyViscosity* turb = nullptr,
                                       IEnergyCoupling* energy = nullptr);

} // namespace cf
