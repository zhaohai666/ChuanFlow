#pragma once

#include "cf/fvm/EddyViscosity.h"
#include "cf/fvm/EnergyCoupling.h"
#include "cf/fvm/PorousZone.h"
#include "cf/fvm/Properties.h"
#include "cf/fvm/FvMatrix.h"

namespace cf
{

/// Controls for one step of the transient incompressible coupling; plays the
/// role of OpenFOAM's pisoFoam fvSolution + controlDict pair.
struct PisoControls
{
    scalar dt = 0.01;
    int correctors = 2;             // pressure-velocity correctors per step
    scalar continuityTol = 1e-10;   // stop correcting below this max|div(phi)|
    scalar linearTol = 1e-8;
    int linearMaxIter = 2000;
    int nonOrthCorrectors = 2;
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

    /// 5.409 (T14): fluid properties (nu per cell, rho per cell) supplied by the
    /// case instead of the scalar `nu` argument. Null -- every existing case --
    /// leaves the assembly on the path it has always taken, bit for bit. Declared
    /// together with a turbulence model is refused: the turbulence face field
    /// already carries the laminar nu, so adding a second viscosity would be a
    /// silent doubling rather than a model.
    const IProperties* props = nullptr;

    /// Optional per-cell 1/rho multiplying the momentum response rAU, so the
    /// pressure correction (and the flux built from rAUf) sees the mixture
    /// density of a two-phase field. Null (the only value every existing case
    /// leaves it at) keeps the step byte-for-byte the unit-density projection.
    const Field<scalar>* cellInvRho = nullptr;

    /// 5.401 (N1): second-order backward differencing in time. When the case
    /// asks for `schemes { ddt backward; }` the momentum needs three time
    /// levels, so the caller supplies the level BEFORE `U` at the start of the
    /// step together with the step that separated them. Null / dtPrev <= 0
    /// means there is no quadratic to fit -- the first step of a run -- and the
    /// step is taken with first-order Euler, which is what every second-order
    /// transient scheme does on its own start-up.
    const Field<Vector>* uTimeOldOld = nullptr;
    scalar dtPrev = 0.0;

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
