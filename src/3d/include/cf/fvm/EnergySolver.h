#pragma once

#include <string>

#include "cf/common/Dictionary.h"
#include "cf/fvm/EnergyCoupling.h"
#include "cf/fvm/Fields.h"
#include "cf/fvm/FvMatrix.h"
#include "cf/fvm/Properties.h"

namespace cf
{

/// Settings of the incompressible energy equation, read from the case's
/// `energy{}` block:
///
///   dT/dt + div(u, T) - div(alpha grad T) = S
///   alpha = kappa/(rho cp) + nut/turbulentPrandtl      [m2/s]
///   S     = volumetricSource/(rho cp) + nu |S_ij|^2/cp + eps/cp  [K/s]
///
/// Everything the equation itself needs is in these units; the solvers stay
/// kinematic (density 1), so `rho` only scales the conductivity and the source,
/// and the buoyancy enters as an acceleration.
struct EnergyProps
{
    scalar rho = 1000;             // kg/m3
    scalar cp = 4180;              // J/(kg K)
    scalar kappa = 0.6;            // W/(m K) molecular conductivity
    scalar turbulentPrandtl = 0.9; // Pr_t of the eddy diffusivity
    scalar volumetricSource = 0;   // W/m3, uniform heat generation
    bool viscousDissipation = false;
    bool turbulentDissipation = false;
    scalar beta = 0;               // 1/K thermal expansion
    scalar tRef = 0;               // K, temperature the buoyancy force vanishes at
    Vector gravity = Vector::zero(); // m/s2, e.g. (0 0 -9.81)
    /// 5.668 (PVT3D-VD): opt-in variable-density buoyancy. When true the force is
    /// (rho_cell - rhoRef)/rhoRef * gravity with rho_cell the provider's density
    /// flashed at each cell's own temperature, departing the linearised
    /// Boussinesq deviation -beta (T - tRef) gravity. Needs a provider with a
    /// per-cell density (densityField) and a positive referenceRho. Default
    /// false keeps the Boussinesq path byte-identical.
    bool variableDensityBuoyancy = false;
    scalar rhoRef = 0;             // kg/m3, density the variable-density force vanishes at
    /// 5.669 (P1-LOWMACH): opt-in per-cell variable-property low-Mach energy
    /// equation. When true the assembled equation is the conservative
    /// enthalpy-flux form
    ///   d(rho cp T)/dt + div(rho cp phi T) - div(kappa_eff grad T) = q'''
    /// with rho_i, cp_i and kappa_i each read at that cell's own temperature
    /// from the provider (densityField/cpField/kappaField), the convective
    /// capacity flux (rho cp phi)_f upwinded, the face conductivity the
    /// harmonic mean of kappa_i + rho_i cp_i nut_i/Pr_t, and the transient
    /// diagonal V rho_i cp_i/dt (implicit Euler only). The momentum side still
    /// runs the solver's projection, whose volumetric flux is divergence-free;
    /// the EOS-consistent mass flux div(rho phi) = -drho/dt is supplied by the
    /// variable-density PISO arm (§5.482), so a low-Mach case belongs on that
    /// arm. Requires a provider carrying all three per-cell fields; default
    /// false keeps the scalar-property path byte-identical.
    bool variableProperties = false;
    /// 5.669 (P1-LOWMACH): stratified-column p_rgh formulation. The uniform
    /// `force` a projection can absorb is handled by the solver's own pRgh;
    /// this flag does the same for the buoyancy force when it varies with
    /// height. The hydrostatic head pHead [m2/s2] is integrated layer by layer
    /// along gravity from the datum (top) where it is zero,
    ///   pHead(s) = int_{s_top}^{s} f.g_hat ds',
    /// and buoyancyForce() then returns the deviatoric f - grad_h(pHead) that
    /// the momentum equation is actually forced with; the solved pressure is
    /// p_rgh and the physical pressure is p_rgh + pHead. On a gravity-aligned
    /// stratified column with a piecewise-linear force this split is exact, so
    /// a conduction state is held at rest instead of driving a spurious
    /// circulation. Needs an active buoyancy (beta or variableDensityBuoyancy)
    /// and nonzero gravity. Default false keeps the plain Boussinesq /
    /// variable-density force.
    bool pRgh = false;
    /// 5.711 (K3): theta weight of the Crank-Nicolson theta method on the
    /// scalar-property energy equation, opt-in through `schemes { ddt
    /// CrankNicolson; }` or `ddtExceptions { T CrankNicolson; }` and
    /// `energy { cnTheta; }`. theta=1-offCentering in [0.5, 1.0]: 0.5 is
    /// pure Crank-Nicolson (2nd order, A-stable), 1.0 is backward Euler and
    /// takes the byte-identical Euler assembly. Unused by every case that
    /// keeps the Euler/backward time arm.
    scalar cnTheta = 0.5;
    scalar relaxation = 0.8;       // steady under-relaxation of T
    scalar initialT = 0;           // K, uniform starting temperature
    int initialMode = 0;           // cosine mode of the starting perturbation
    scalar initialAmplitude = 0;   // K
    std::string initialAxis = "z"; // axis the mode is measured along

    /// F12 melting/solidification, opt-in through the `energy{ phaseChange{} }`
    /// sub-block. Without it the props, the validation and the solve are
    /// byte-for-byte the plain convection-diffusion model. With it the
    /// temperature equation carries the latent heat as an apparent heat
    /// capacity (Voller-Prakash enthalpy-porosity):
    ///   H(T) = cp T + L f_l(T),  f_l = clamp((T - Ts)/(Tl - Ts), 0, 1),
    /// linearised as cp dT/dt + L df_l/dT dT/dt, so the transient diagonal
    /// gains V (L/cp) df_l/dT / dt and the mushy zone of width Tl - Ts
    /// absorbs the latent heat between solidus and liquidus. The momentum
    /// side of the method - the Darcy term that stops the flow where f_l
    /// vanishes, -(1-f_l)^2/(f_l^3+eps) A_mush U - is applied by the app,
    /// which reads liquidFraction() back out.
    struct PhaseChange
    {
        bool enabled = false;
        scalar latent = 0;          // L, J/kg
        scalar Tsolidus = 0;        // K
        scalar Tliquidus = 0;       // K, must exceed the solidus
        scalar mushyConstant = 0;   // A_mush, 1/s^2 (Darcy prefactor)
        scalar mushyEpsilon = 1e-3; // regulariser of f_l^3 + eps

        static PhaseChange fromCase(const Dictionary& e);
        void validate() const;
    };
    PhaseChange phase;

    /// Read the case's `energy{}` block, then validate(). The apps check
    /// `caseDict.has("energy")` first: no block means the case has no thermal
    /// field at all.
    static EnergyProps fromCase(const Dictionary& caseDict);

    /// Refuse settings the equation cannot integrate: a non-finite property, a
    /// non-positive rho, cp or kappa (which would freeze the diffusivity or the
    /// source), a non-positive turbulent Prandtl, a relaxation factor outside
    /// (0, 1] that either discards the equation or amplifies every iterate, and
    /// a negative starting mode.
    void validate() const;

    /// kappa/(rho cp): the molecular thermal diffusivity [m2/s].
    scalar alphaMolecular() const { return kappa / (rho * cp); }
};

/// Wall-layer data the thermal wall function reads, in the turbulence model's
/// own face order (every boundary face of a "wall" patch). Null `faces` keeps
/// the wall flux molecular - the plain conduction through the wall-adjacent
/// cell, exact on a sublayer-resolving mesh, wrong by the log-law factor on a
/// wall-function mesh.
struct EnergyWallLayer
{
    const std::vector<label>* faces = nullptr;
    const Field<scalar>* uTau = nullptr;
    const Field<scalar>* yPlus = nullptr;
    const Field<scalar>* wallDist = nullptr;
};

/// Transport of temperature through the incompressible solvers' own flux, and
/// the Boussinesq acceleration the momentum equation is forced with.
///
/// The equation is assembled with the same fvm terms as every other transport
/// here (fvm::ddt, fvm::div over the continuity flux, fvm::laplacian over the
/// face-harmonic diffusivity), so the temperature sees exactly the flux that
/// closes continuity. Convection is upwind by that flux, which is what makes
/// the discrete total enthalpy balance hold to the linear-solver tolerance:
/// heat in through the boundaries plus heat generated equals enthalpy out.
///
/// Thermal boundary conditions are the scalar-field patch conditions:
///   fixedValue     - prescribed temperature
///   fixedGradient  - prescribed gradient along the outward face normal; the
///                    case files it as `heatFlux` (W/m2 INTO the fluid, so
///                    positive heats) and the app converts it with Fourier's
///                    law, grad = heatFlux/kappa
///   zeroGradient   - adiabatic
///
/// Buoyancy is the Boussinesq deviation only: `f = -beta (T - tRef) gravity`.
/// The reference hydrostatic (rho g) is not part of this force, so a case that
/// needs it carries it in the solver's own `force`. A uniform force is the one
/// the pressure of a projection solve can absorb - `tests/cases/energyBuoyantRest`
/// measures what "absorb" means here: in a box closed on every face the coupling
/// leaves a residual |U| of ~2.7e-4 m/s against the 2.45 m/s the same force
/// would reach unbalanced, and a case with no thermal field driven by an
/// equivalent `force` reproduces the same number, so the floor belongs to the
/// closed-box pressure-velocity coupling, not to the energy equation. A
/// stratified column whose hydrostatics vary with height is the `pRgh` flag's
/// business (§5.669): the hydrostatic head is integrated along gravity and
/// split off the pressure, so the momentum is forced only with the deviatoric
/// force and a conduction state holds at rest. The velocity remains the
/// solver's incompressible projection; a per-cell-property low-Mach energy
/// equation (`variableProperties`, §5.669) closes on the variable-density PISO
/// arm's mass flux.
///
/// The eddy diffusivity is the plain gradient-transport analogy with Pr_t. At
/// a wall face whose patch prescribes a fixed temperature and whose mesh does
/// not resolve the sublayer, the face diffusivity comes from the thermal wall
/// function instead: with u_tau from the momentum wall layer, the two-branch
/// thermal law of the wall (conductive T+ = Pr y+, log T+ = Prt/k ln(E y+) +
/// Prt P, Jayatilleke P) gives
///   alpha_face = u_tau y / T+(y+)
/// so the wall flux is rho cp u_tau (T_p - T_w) / T+(y+) - the standard
/// temperature wall treatment. In the sublayer limit T+ = Pr y+ makes
/// alpha_face = nu/Pr exactly the molecular diffusivity, so a resolved mesh
/// keeps plain conduction; a molecular Prandtl below 0.5 (liquid metals, where
/// the two-branch law breaks down) is refused.
class EnergyModel : public IEnergyCoupling
{
public:
    /// `phi` is the solver's continuity flux and is read on every correct().
    /// `nut`, `strainRate` and `turbDiss` are optional turbulence state, read
    /// as it stands when the equation is assembled (null for laminar);
    /// `turbDiss` is the model's turbulent dissipation rate eps. `wallLayer` is
    /// the turbulence model's wall faces (null keeps the wall flux molecular).
    /// The solver owns the mesh, flux and turbulence model, so this object must
    /// not outlive them.
    EnergyModel(const polyMesh& mesh, const surfaceScalarField& phi,
                const Schemes& schemes, const EnergyProps& props, scalar nu,
                const Field<scalar>* nut = nullptr,
                const Field<scalar>* strainRate = nullptr,
                const Field<scalar>* turbDiss = nullptr,
                const EnergyWallLayer* wallLayer = nullptr,
                IEnergyFluid* fluid = nullptr, bool fluidOnline = false);

    const EnergyProps& props() const { return props_; }

    /// 5.480 (PVT3D): the unified PVT state the energy equation is running on
    /// (uniform numbers; null when the case typed rho/cp/kappa by hand). At
    /// load this is the provider's declared state; with `fluidOnline` every
    /// correctEnergy() re-asks the provider at the volume-mean temperature
    /// before assembling, so the diffusivity and heat capacity of the step are
    /// the fluid's own at the temperature the field has reached.
    const EnergyFluidState& fluidState() const { return fluidState_; }
    long fluidUpdates() const { return fluidUpdates_; }
    long fluidMovedCount() const { return fluidMoved_; }

    volScalarField& temperature() { return t_; }
    const volScalarField& temperature() const { return t_; }

    /// Starting field: `initialT` everywhere, plus
    /// `initialAmplitude * cos(mode * pi * xi)` along `initialAxis`, xi the
    /// normalised coordinate over the mesh bounding box. With zeroGradient walls
    /// such a cosine is an exact eigenvector of the discrete diffusion operator,
    /// which is what makes a decay case analytically checkable.
    void initialize();

    /// §5.731 (MULTICKPT): rebuild the state derived from the temperature field
    /// (buoyancy/head and the liquid fraction) after a checkpoint restored
    /// `t_`, without assembling or solving the equation. A restarted block's
    /// first momentum sweep asks `buoyancyForce()` before `correctEnergy()` can
    /// run, so the force has to be the one the restored field implies.
    void refreshAfterRestore()
    {
        refreshBuoyancy();
        refreshLiquidFraction();
    }

    void correctEnergy(scalar dt) override;
    const Field<Vector>* buoyancyForce() const override;
    /// 5.669: hydrostatic head field [m2/s2] of the energy.pRgh formulation
    /// (null when pRgh is off). The solved pressure is p_rgh; the physical
    /// pressure is p_rgh + *hydrostaticHead().
    const Field<scalar>* hydrostaticHead() const { return hasHead_ ? &head_ : nullptr; }
    /// 5.669: after the head split, max |deviatoric force| over the cells
    /// (m/s2), i.e. the part of the buoyancy the p_rgh pressure still has to
    /// answer. Zero to round-off for a stratified piecewise-linear force.
    scalar hydrostaticResidual() const { return headResidual_; }
    /// 5.669: number of gravity-aligned cell layers the head was integrated over.
    label hydrostaticLayers() const { return headLayers_; }
    /// 5.415 (W3): the temperature the energy equation actually solved, so a
    /// properties provider can flash the fluid at the state the run reached.
    const Field<scalar>* temperatureField() const override { return &t_.internalField(); }

    /// Thermal diffusivity [m2/s] per cell: molecular plus nut/Pr_t.
    Field<scalar> alphaCell() const;

    /// Heat rate (W) entering the fluid through a patch, from the same face
    /// diffusion flux the equation is assembled with. Positive heats the
    /// fluid, so over all patches it balances the volumetric source and the
    /// net enthalpy flux.
    scalar patchHeatRate(label patch) const;
    /// integral of the whole source over the domain (W): uniform generation
    /// plus every dissipation term the case switched on.
    scalar volumetricHeatRate() const;
    /// rho cp times the net volumetric flux leaving through the boundary faces,
    /// each weighted by its own face temperature (W): the enthalpy the fluid
    /// carries out. With the patch heat rates it closes the discrete balance.
    scalar netEnthalpyRate() const;

    /// liquid fraction f_l(T) per cell, recomputed at every correctEnergy();
    /// all zero when the case declares no phaseChange block
    const Field<scalar>& liquidFraction() const { return fl_; }
    /// integral of rho (cp (T - tRef) + L f_l) over the domain (J): the
    /// apparent-capacity formulation conserves exactly this quantity against
    /// the boundary heat input
    scalar totalEnthalpy() const;

    /// 5.412 (T12): steps that ran the energy equation on three levels over the
    /// steps it advanced, plus whether the case asked for `backward` at all.
    /// An app publishes these so `schemes { ddt backward; }` on a run that only
    /// ever took Euler steps is visible instead of inferred.
    long thermalQuadraticSteps() const { return tHist_.quadratic; }
    long thermalSteps() const { return tHist_.total; }

    /// State of the thermal wall function on a patch's fixed-value wall faces:
    /// area-weighted u_tau, y+, T+ and the wall heat rate (W). `active` is
    /// false when the patch carries no such face or no wall layer was handed
    /// in; the heat rate then simply equals patchHeatRate.
    struct ThermalWallReport
    {
        scalar uTau = 0;
        scalar yPlus = 0;
        scalar tPlus = 0;
        scalar heatRate = 0;
        bool active = false;
    };
    ThermalWallReport wallLayerReport(label patch) const;

  private:
    /// Sources [K/s] per cell: volumetric generation, the molecular stress
    /// dissipation and the turbulent dissipation eps.
    Field<scalar> sourceRate() const;
    /// f = -beta (T - tRef) gravity over the current temperature.
    void refreshBuoyancy();
    /// f_l(T) over the current temperature; no-op when phase change is off.
    void refreshLiquidFraction();
    /// 5.480: copy the provider's current state into props_ (rho, cp, kappa,
    /// beta), refusing a non-positive transport number, and re-derive whether
    /// buoyancy is active. Called once at construction and on every online
    /// refresh.
    void applyFluidState();
    /// Volume-weighted mean temperature of the current field [K].
    scalar meanTemperature() const;
    /// Diffusivity [m2/s] per face: the harmonic mean of alphaCell(), with the
    /// thermal wall function's u_tau y/T+ at fixed-value wall faces. Shared by
    /// the assembled equation and the reported heat rates, so the two always
    /// agree. Only the scalar-property path uses it.
    Field<scalar> faceGamma() const;
    /// 5.669: per-cell conductivity [W/(m K)] of the variable-property path:
    /// kappa_i + rho_i cp_i nut_i / Pr_t.
    Field<scalar> cellConductivity() const;
    /// 5.669: convective capacity flux [W/(m2 K) ... i.e. rho cp phi, units
    /// W/K] on every face: phi_f times the upwind cell's rho cp. Shared by the
    /// assembled enthalpy convection and netEnthalpyRate.
    Field<scalar> faceEnergyFlux() const;
    /// 5.669: build the hydrostatic head from the assembled buoyancy force,
    /// fold it into head_ and leave the deviatoric force in buoyancy_.
    void refreshHydrostaticHead();

    const polyMesh& mesh_;
    const surfaceScalarField& phi_;
    Schemes schemes_;
    EnergyProps props_;
    scalar nu_;
    IEnergyFluid* fluid_ = nullptr;
    bool fluidOnline_ = false;
    long fluidUpdates_ = 0;
    long fluidMoved_ = 0;
    EnergyFluidState fluidState_;
    const Field<scalar>* nut_;
    const Field<scalar>* strainRate_;
    const Field<scalar>* eps_;
    EnergyWallLayer wallLayer_;
    volScalarField t_;
    /// 5.412 (T12): the temperature's own three-level history, rolled once per
    /// correctEnergy() with dt > 0, so an app cannot claim a second-order
    /// thermal step it never carried.
    fvm::ScalarHistory tHist_;
    Field<Vector> buoyancy_;
    bool hasBuoyancy_ = false;
    Field<scalar> fl_;
    Field<scalar> head_;
    bool hasHead_ = false;
    scalar headResidual_ = 0;
    label headLayers_ = 0;

    static constexpr scalar linearTol = 1e-13;
    static constexpr int linearMaxIter = 20000;
};

} // namespace cf
