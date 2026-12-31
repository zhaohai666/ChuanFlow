#pragma once

#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "cf/common/BlockTridiagonal.h"
#include "cf/common/Dictionary.h"
#include "cf/pvt/BlackOil.h"
#include "cf/pvt/ThreePhase.h"

namespace cf
{

/// M2 second increment: distributed 1D drift-flux two-fluid pipe model (the
/// OLGA-style three-equation core in its incompressible-phase limit). The
/// state along the pipe is the per-section liquid volume fraction alpha
/// (gas holds 1 - alpha) plus a passive water cut transported with the
/// liquid:
///   d(alpha)/dt + d(alpha vL)/dx = 0                 [liquid mass]
///   alpha_g = 1 - alpha (volume conservation)        [gas mass]
///   rho_m L du/dt = dp - sum(friction) - sum(rho_m g sin(theta) dx)
///                                                    [mixture momentum]
/// with a slip closure turning alpha into phase velocities. The algebraic
/// closures are the drift-flux form vG = C0 vM + vD (Zuber-Findlay) and the
/// constant-slip form vG = vM + alpha us (Wallis). The dynamic closure
/// carries a per-section slip state s = vG - vL derived from the two phase
/// momenta with the shared dp/dx eliminated (the reduced single-pressure
/// form of the two-momentum model):
///   K_s ds/dt = (1/rhoG - 1/rhoL)(rho_m du/dt + loss/dx) - D sigma,
/// K_s = 1 + alpha alpha_g (rhoG - rhoL)^2/(rhoL rhoG) the slip-inertia
/// factor, D = 1/(rhoL alpha) + 1/(rhoG alpha_g), sigma = C s |s| the
/// interfacial drag per unit volume (C = interfacialDrag, kg/m4) and loss
/// the per-cell friction + gravity pressure loss. The drag is treated
/// semi-implicitly (secant at the old slip), which is unconditionally
/// stable and relaxes s towards the terminal slip s* =
/// sign(drive) sqrt(|drive|/(C D)) with the geometric ratio
/// 1/(1 + dt C |s*| D / K_s). The mixture momentum feels the slip inertia
/// alpha alpha_g (rhoG - rhoL) ds/dt lagged one step; it vanishes at steady
/// state, so the steady holdups of the algebraic closures are reproduced.
/// The full closure (model full) solves the gas momentum per section
/// instead - the distributed pressure momentum form: the gas share of the
/// mixture row alpha_g dp (with the proportional wall split alpha_g fr
/// cancelling against the gas friction share) minus gas gravity minus the
/// interfacial drag drives the gas material acceleration
/// dvG/dt = du/dt + alpha ds/dt + vG dvG/dx, which with vG = vM + alpha s
/// reduces to
///   ds/dt = [(rho_m - rhoG)(g sinT + du/dt) - rhoG vG dvG/dx
///            - sigma/alpha_g]/(alpha rhoG),
/// terminal slip s* = sign(R) sqrt(alpha_g |R| / C) with
/// R = (rho_m - rhoG)(g sinT + du/dt): buoyancy, mixture acceleration and
/// the gas convection drive the slip, wall friction rides the pressure
/// field. At a uniform steady state the convective term vanishes identically
/// (steady fluxes are uniform, so rhoG and vG are).
/// Phases are incompressible and the area is constant, so the mixture
/// velocity is uniform along the pipe. With the gas EOS on (fluid gasR > 0)
/// the gas density becomes a per-section state evolved by gas mass
/// continuity on the fixed gas volume (1 - alpha, the sections stay full):
///   d(rhoG (1 - alpha))/dt + d(rhoG alpha_g vG)/dx = 0   [gas mass]
///   p_i = rhoG_i gasR T_i                                [ideal-gas EOS]
/// The gas volume flux alpha_g vG is a quadratic in alpha for all three
/// closures, so the same Godunov machinery transports gas mass; the
/// thermodynamic pressure p_i follows from the transported density and
/// feeds back (lagged one step) into every mixture density: the momentum
/// inertia/gravity/friction weights, the slip drive and the heat capacity.
/// The mixture momentum itself stays lumped (one velocity per pipe) - the
/// thermodynamic p_i is not a local momentum driver, so acoustic dynamics
/// and the friction pressure profile inside the pipe are beyond this
/// reduced form (the model-full slip ODE carries the mixture-row pressure
/// gradient as its drive; a per-section mixture momentum is the follow-up).
/// Holdup transport advances with the exact Godunov flux of the
/// quadratic liquid-flux function F(alpha) = alpha vL(alpha), so shocks
/// propagate at the Rankine-Hugoniot speed and the CFL-limited scheme is
/// monotone (alpha stays in [0, 1]).
/// Wall friction is the homogeneous Churchill law on mixture properties;
/// gravity uses the local mixture density.
/// With a thermal{} block the sections also carry a mixture temperature (the
/// phases stay in thermal equilibrium): implicit Euler on
///   C_i dT_i/dt = H_in,i - H_out,i + k' dx (T_wall,i - T_i),
/// C_i the section's phase-weighted rho*c capacity and the enthalpy flux
/// riding the phase volume fluxes of the step's transport, each phase
/// upwinded on its own flux direction (with slip the liquid no longer moves
/// at the mixture velocity; the slip-0 limit reproduces the homogeneous
/// mixture-weighted form). Implicit in T, so no CFL on top
/// of the transport one.
/// A case may chain several pipe segments (pipes{} block of named
/// sub-blocks in flow order - e.g. a vertical riser followed by a horizontal
/// flowline, a well trajectory). Each segment carries its own
/// length/diameter/roughness/angle/sections; the cells are concatenated and
/// every junction face is an ordinary interior face of the same Godunov
/// transport (the junction slip averages the two neighbouring states). The
/// chain needs a uniform bore: the mixture momentum is lumped on ONE
/// velocity, which requires a constant area. Per-section dx/slope/relative
/// roughness drive the friction, gravity head, thermal capacity and CFL per
/// cell; the fills' from/to coordinates measure the arc position from the
/// chain inlet.
/// With a hydrate{} block the sections also carry a hydrate volume fraction
/// h of the liquid+hydrate slurry (riding the liquid like the water cut).
/// Growth is driven by the subcooling dT = T_eq(p) - T with the equilibrium
/// curve ln(p[Pa]) = curveA + curveB / T_eq (curveB < 0), first order in
/// the free-water fraction and implicit in h:
///   dh/dt =  growthRate * dT * (water + h)   (dT > 0, growth)
///   dh/dt = -dissociationRate * |dT| * h     (dT < 0, dissociation)
/// (the implicit growth law converges to the full conversion h = water + h,
/// no separate nucleation threshold in this form). Formation consumes
/// gasContent kg of gas per m3 of hydrate - a real gas mass sink on the EOS
/// inventory, capped by the available gas - and moves the free-water volume
/// into hydrate 1:1 (the volume-preserving convention of the transient
/// network kernel). Formation releases latentHeat J/m3 (dissociation
/// absorbs it) as a source in the temperature equation. Requires the gas
/// EOS (fluid gasR > 0) and a thermal{} block: both p_i and T_i drive the
/// kinetics.
/// With an emulsion{} block the Newtonian liquid share of the wall law is
/// priced with an EMULSION viscosity built from the transported water cut
/// phi = water[i] (the liquid is oil carrying dispersed water):
///   brinkman:   mu_e = mu_oil (1 + 2.5 phi)      (Brinkman 1952, dilute)
///   richardson: mu_e = mu_oil^(1-phi) mu_water^phi (log-linear product rule)
/// mu_oil is the declared fluid muL, mu_water the declared emulsion muWater.
/// Both laws are exactly muL at phi = 0, so a dry line reproduces the
/// standing suite bit for bit; the declaration-off path never reads them.
/// The law prices the NEWTONIAN liquid share only: a declared power-law or
/// yield liquid carries its own wall law (5.75/5.77) and an emulsion
/// declaration alongside flowIndex > 0 is refused, not silently ignored.
/// With an inhibitor{} block the hydrate kinetics see a depressed
/// equilibrium line: the transported inhibitor mass fraction c of the
/// liquid (riding the liquid with the water-cut upwind rule, inlet
/// composition inhibitorFraction) lowers T_eq by the Hammerschmidt-style
/// linear term kDepression * c, so the subcooling drive becomes
///   dT = T_eq(p) - kDepression c - T.
/// The equilibrium curve itself stays the declared Clausius form; the
/// inhibitor is a pure offset of its evaluation point (thermodynamic
/// inhibition only - no kinetic rate modification, no partitioning).
/// With an inhibitorEquilibrium{} block (on top of inhibitor{} + hydrate{})
/// the depression is no longer the linear offset: the kinetics root the
/// declared curve at the water activity of the transported inhibitor,
///   aW = 1 / (1 + activityK w),  ln(p aW) = curveA + curveB / T_eq,
/// with w the inhibitor fraction on the declared basis (of the liquid for
/// basis liquid, of the free water for basis water, clamped to 1). The
/// rigorous root REPLACES the kDepression offset on this path (kDepression
/// stays a required inhibitor{} declaration); at w = 0 the activity is 1
/// and the declared curve is reproduced bit for bit.
/// With an entrainment{} block the sections also carry a droplet fraction d
/// of the liquid (the film-droplet split of annular flow; transport level
/// only in this increment - the closure, momentum and properties stay
/// mixture-based). The droplet content qd = alpha d rides the gas at its
/// velocity: the face flux qd vG upwinds on the gas direction, the film
/// flux F - qd vG completes the liquid flux F, so the volume balance
/// survives the split. d relaxes towards the equilibrium entrained
/// fraction E_eq = clamp((vG - vCrit)/vRef, 0, 1) with implicit Euler at
/// the exchange time relaxTime (vG from the closure's gas velocity). Inflow
/// boundaries carry entrainedFraction of the inflow liquid (rate faces
/// impose that share of the liquid rate; pressure ghosts inject
/// qd_ghost vG_ghost); junction mixing weights the droplet fraction with
/// the liquid volume flow like the water cut.
/// G1 (transient composition tracking / volatile oil): with a composition{}
/// block the liquid carries a multi-component mole-fraction vector z that
/// rides the liquid flux with the water-cut/sand upwind rule (N - 1
/// independent fractions per cell, the last closed by 1 - sum), inlet
/// composition zInlet forced at phaseRates faces and injected on backflow
/// at fixedPressure faces, junction mixing liquid-volume-flow weighted.
/// Every step each cell flashes its own (T_i, p_i, z_i) feed with the PR
/// tpFlash of the pvt layer (the same true flash the steady liveFlash uses,
/// 5.121) and the result - vapour fraction beta and the two PR phase mass
/// densities - is stored as a per-section DIAGNOSTIC field: it is reported
/// (comp/z columns) but NEVER rewrites the momentum, holdup or density
/// fields. That is the minimum verifiable slice of the benchmark's
/// "per-cell phase update": the composition evolves in time (fronts advect,
/// cells flash at their local state) while the standing suite stays
/// bit-identical on the undeclared path. Flash pressure: the cell's EOS
/// pressure p_i = rhoG_i gasR T_i when the gas EOS is on and the cell has
/// gas volume; where that is unavailable (gasR = 0, or a liquid-full cell)
/// the declared fixedPressure boundary pressure (outlet first, then inlet)
/// serves as the flash reference - a case with neither is refused at load.
/// The feed temperature is sectionTemperature(i) (the thermal{} field, or
/// the declared initial temperature when thermal is off).
/// E7c (5.183): with an acoustics{} block the EOS mode also carries a
/// linearized along-the-line pressure-wave state - the acoustic dynamics
/// the lumped mixture momentum cannot resolve (one velocity per pipe, the
/// thermodynamic p_i is not a local momentum driver, see above). The
/// subsystem is the standard linear acoustics of a quiescent duct (the
/// linearized Euler equations with the mean flow dropped - the textbook
/// pair dp'/dt + rho a^2 du'/dx = 0, du'/dt + (1/rho) dp'/dx = 0, e.g.
/// LeVeque, "Finite Volume Methods for Hyperbolic Problems", ch. 9): a
/// cell-centred acoustic pressure p'_i and a face-staggered acoustic
/// velocity u'_j advanced by the explicit staggered scheme (the u rows
/// first, then the p rows on the NEW face velocities - the symplectic /
/// leapfrog pairing that is neutrally stable, unlike forward Euler on
/// both rows). The default wave speed is Wood's homogeneous-mixture
/// speed: the gas compliance is the EOS-self-consistent derivative of
/// the kernel's own gas law p = rhoG gasR T (aG^2 = (dp/drho)_T =
/// gasR T, so rhoG aG^2 is the cell's EOS pressure), and the liquid
/// compliance uses a declared liquidSoundSpeed or, absent one, an
/// incompressible liquid (zero compliance - the kernel carries no liquid
/// EOS and invents none); a pure-gas cell degenerates to sqrt(gasR T)
/// exactly. The legacy pure-gas path remains selectable as aModel eos,
/// the full mixture law with a required aL as aModel wood, and a declared
/// soundSpeed replaces any model wholesale (the kernel carries no cV, so
/// it cannot derive gamma itself - that boundary is stated, not papered
/// over). The inertia is the local mixture density (mixtureRhoCell). One end
/// (declared openEnd) vents to a pressure-release boundary p' = 0 - the
/// depressurization valve of the scenario - the other end is a hard
/// wall u' = 0 (a rate boundary imposes its velocity, so it is
/// acoustically a wall; the mean core may still be sealed, in which
/// case the acoustic field is the whole story). The field starts at a
/// uniform declared initialGauge overpressure and vents from t = 0:
/// the release wave crosses the line in L/a, reflects off the hard
/// wall, returns in another L/a and the whole signal repeats with the
/// 4L/a quarter-wave period (events at a fixed cell spaced 2L/a).
/// APPLICABILITY, stated honestly: this is a LINEAR perturbation layer
/// superposed on the (unchanged) lumped mean state - it is reported
/// (pA cell key + aunode face lines) but never feeds back into the
/// momentum, holdup or EOS density fields (the distributed momentum
/// coupling is the follow-up the header note above already names), and
/// it models the wave content only, not the mean blowdown. Stability is
/// explicit and loud: the declared cfl bound (default 0.5, hard-capped
/// at 0.5 because the pressure-release end updates its face on a HALF
/// control volume) is checked against a_max dt / dx_min every step and
/// a violation is a cfFatal, not a silent wobble. The undeclared path
/// (no acoustics{} block, or enable false) never touches the new state
/// and stays byte-identical. 5.454 (J6) adds the FINITE-AMPLITUDE arm
/// (acoustics nonlinear true): the same staggered field advanced as the
/// barotropic isentropic system of the mixture, so a crest travels faster
/// than a trough and the front steepens. See TwoFluidAcousticBaro for the
/// closure and its consistency with the linear wave speed.

struct TwoFluidFluid
{
    double rhoL = 1000; // kg/m3
    double rhoG = 20;   // kg/m3 (with the EOS on: the gas density the
                        // injected rates and the initial state refer to)
    double muL = 0.01;  // Pa s
    double muG = 1e-5;  // Pa s
    double cL = 0;      // J/(kg K), needed when the thermal block is present
    double cG = 0;      // J/(kg K)
    double gasR = 0;    // J/(kg K) specific gas constant; > 0 switches the
                        // ideal-gas EOS on and rhoG becomes the per-section
                        // state evolved by gas mass continuity
    // 5.75 (A5): the LIQUID phase's power-law rheology. The mixture's wall
    // stress becomes tau_w = alpha K' gamma^n + (1 - alpha) muG gamma on the
    // Newtonian wall rate gamma = 8 vm/d, with K' = K ((3n+1)/4n)^n the
    // Rabinowitsch-corrected consistency -- so at alpha = 1 the wall reads
    // back the exact single-phase power-law pipe law, at n = 1 (and with no
    // declaration at all) the Newtonian mixture law this row has always
    // had. The apparent mixture viscosity tau_w/gamma drives the same
    // Churchill blend. flowIndex 0 (the default) means Newtonian.
    // 5.77 (A5 increment 3): the liquid share of the wall can also carry a
    // yield stress tau_0, so tau_w gains + alpha tau_0 and the distributed
    // static-wall threshold becomes sum_i (4 dx_i/d) alpha_i tau_0. A
    // pressure-driven column offered less than that is HELD at u = 0 by
    // the latch 5.49 gave the single-phase row: the wall law is not a
    // function at u = 0, so its row is replaced instead of inverted. Zero
    // declaration keeps the old law verbatim (bit for bit).
    double flowIndex = 0;    // n; 0 = Newtonian liquid
    double consistency = 0;  // K, Pa s^n; must be positive when n > 0
    double yieldStress = 0;  // tau_0, Pa; 0 = no static wall
};

struct TwoFluidGeo
{
    std::string name;
    double length = 0;   // m
    double diameter = 0; // m
    double roughness = 0;
    double angleDeg = 0; // from horizontal, positive = uphill inlet -> outlet
    int sections = 50;   // number of holdup cells along the pipe
};

struct TwoFluidClosure
{
    int model = 0;             // 0 = wallis (constant slip velocity),
                               // 1 = zuber (vG = C0 vM + vD),
                               // 2 = dynamic (transported slip state),
                               // 3 = full gas momentum (transported slip
                               // state driven by the per-cell gas momentum
                               // balance: buoyancy + mixture acceleration
                               // against the interfacial drag; the wall
                               // friction rides the pressure field through
                               // the proportional split)
    double slipVelocity = 0;   // wallis us, m/s (positive = gas runs ahead)
    double c0 = 1.0;           // zuber profile parameter
    double driftVelocity = 0;  // zuber vD, m/s
    double interfacialDrag = 0;// dynamic/full: kg/m4, drag law
                               // sigma = C s |s| per unit volume;
                               // required > 0 for models 2 and 3
    // 5.429 (T31): Re/morphology-dependent interfacial drag (opt-in). Off
    // (`dragLawModel = 0`, every standing case) the gas/liquid slip and the
    // six-equation momentum rows use the constant `interfacialDrag` C bit for
    // bit -- an isotropic secant that has to be hand-calibrated per system. With
    // a law declared, C is replaced per cell by a physical interfacial drag
    // coefficient built from a dispersed-inclusion correlation,
    //     C_i = (3/8) C_D(Re_i) rhoC alphaD_i / dropletDiameter   [kg/m4]
    //     Re_i = rhoC |uG-uL| dropletDiameter / muC
    // so the exchange rises with slip Reynolds number and with the interfacial
    // area concentration (droplet size + disperse fraction), and is calibrated
    // by geometry + phase properties instead of one number. `dragLawModel`:
    //   0 none (constant C), 1 Schiller-Naumann (24/Re(1+0.15Re^0.687), turbulent
    //   plateau 0.44). `dragDispersePhase` selects which phase is the disperse
    //   (0 gas / 1 liquid) whose volume fraction drives the area concentration.
    int dragLawModel = 0;
    double dropletDiameter = 0;   // m, inclusion diameter (form-drag length)
    double dragRefDensity = 0;    // kg/m3; 0 -> continuous-phase rho (L if gas disperse)
    double dragRefViscosity = 0;  // Pa.s; 0 -> continuous-phase mu
    int dragDispersePhase = 0;    // 0 gas (bubbly), 1 liquid (droplet/mist)
    // 5.410 (T3): separated-layer (stratified) closure for near-horizontal
    // sections. Opt-in; off leaves every standing case bit-for-bit. With it on,
    // the circular-segment geometry (area / wetted perimeter / interface chord
    // from the liquid area fraction) plus per-layer Churchill friction and a
    // shared pressure gradient are solved LOCALLY for the pair (uL, uG) under
    // the mixture constraint alpha uL + (1 - alpha) uG = vM. The solved slip
    // feeds the drift-flux transport (so the holdup rises above the no-slip
    // value lambdaL) and the solved gradient feeds cellFriction (so the wall
    // loss is priced per layer instead of on the mixture kinetic energy).
    bool stratified = false;
    double stratAngleDeg = 15.0;        // |inclination| tolerance for the
                                        // layer solution; beyond it the
                                        // section keeps the existing path
    double stratInterfaceFactor = 1.0;  // interface-roughness friction
                                        // amplification on the gas-side
                                        // interfacial shear (1 = smooth
                                        // interface, Andritsos-type knob)
    // 5.410 (T3): Andritsos-type WAVE amplification of the interfacial
    // friction. The smooth-interface factor above is the value AT the onset;
    // beyond it the interface is a rough, form-dragged surface whose amplitude
    // grows with the gas shear, priced on the same dimensionless group the
    // classical stability criterion uses,
    //     F^2 = rhoG uG^2 / ((rhoL - rhoG) g D),
    //     f_i *= 1 + waveCoupling * max(0, F^2 - waveOnset).
    // Both keys default to the smooth interface (0 / 0), so a case that
    // declares neither is token-for-token the constant-factor closure. The
    // published amplitude curve itself is NOT reproduced (its tabulated
    // constants are not verifiable under the rule this benchmark ledger
    // follows), so the coupling is a declared coefficient and the checker
    // pins the direction of its effect, not a literature value.
    double stratWaveCoupling = 0.0;
    double stratWaveOnset = 0.0;
    double stratFLimit = 0.0;           // KH-style stability cut on
                                        // F^2 = rhoG uG^2 / ((rhoL - rhoG) g D);
                                        // 0 = no cut (regime left to the
                                        // existence of the layer solution)
    // 5.415 (W2): the wall-friction law the LIQUID layer is priced with.
    //   0 = churchill -- the closed-duct law on the layer hydraulic diameter
    //       4 A_L / S_L, i.e. the interface treated as a second wall. This is
    //       the standing behaviour and stays the default.
    //   1 = film -- the free-surface film law on the layer THICKNESS
    //       delta = A_L / S_L: laminar tau = 3 mu u / delta, turbulent
    //       tau/rho u^2 = 0.0225 (nu / (u delta))^(1/4), taken as the larger of
    //       the two. A stratified layer has a free surface, not a second wall,
    //       and the closed-duct law prices its wall shear above the film
    //       correlation by ~20% at the WASP 4.14a state (see README 5.415).
    int stratLiquidFriction = 0;
    bool gravitySlip = false;  // shut-in-safe algebraic variant (opt-in):
                               // project the wallis/zuber drift by the local
                               // inclination (us * sinT, zero on horizontal)
                               // so a shut-in line does not drive a spurious
                               // axial countercurrent. The thermal step
                               // itself ALWAYS assembles the conservative
                               // receive-capacity form (max principle exact,
                               // 5.132) regardless of this flag. Default
                               // false keeps the historical drift scheme
                               // bit-for-bit.
};

/// One piecewise-constant inlet-rate point: from t on the phaseRates
/// boundary imposes vsl/vsg until the next point; the boundary's scalar
/// rates govern before the first point. The loader resolves missing keys
/// to "hold the previous rate" and sorts the points by t (t must be > 0,
/// the constructor reads the scalar rates at t = 0).
struct TwoFluidSchedulePoint
{
    double t = 0;   // s, when this rate pair takes over
    double vsl = 0; // m/s, imposed liquid superficial velocity
    double vsg = 0; // m/s, imposed gas superficial velocity
};

struct TwoFluidBoundary
{
    enum class Type { sealed, phaseRates, fixedPressure };
    Type type = Type::sealed;
    double vsl = 0;          // phaseRates: imposed liquid superficial velocity
    double vsg = 0;          // phaseRates: imposed gas superficial velocity
    std::vector<TwoFluidSchedulePoint> schedule; // inlet rate schedule
                                                 // (piecewise constant,
                                                 // see TwoFluidSchedulePoint)
    double pressure = 0;     // fixedPressure: Pa
    double alpha = 0;        // fixedPressure inlet: composition of the
                             // inflow ghost cell
    double waterFraction = 0;// water cut of the inflow liquid
    double hydrateFraction = 0; // hydrate fraction of the inflow liquid
    // 5.97 (D2 increment 2): deposited-wax fraction carried by the inflow
    // liquid. Gated on wax{} + a rate/pressure face; 0 when no wax. Named
    // distinctly from TwoFluidWax::waxFraction (the thermodynamic z).
    double waxDepositFraction = 0;
    double entrainedFraction = 0; // droplet fraction of the inflow liquid
                                  // (entrainment on): rate faces impose it
                                  // as that share of the liquid rate,
                                  // pressure ghosts inject it at the ghost
                                  // gas velocity
    double inhibitorFraction = 0; // inhibitor mass fraction of the inflow
                                  // liquid (inhibitor on)
    double sandFraction = 0;      // suspended sand fraction of the inflow
                                  // liquid (sand on)
    std::vector<double> zInlet;   // G1: mole fractions of the inflow liquid
                                  // in the declared component order
                                  // (composition on); empty = the declared
                                  // feed z0
    double temperature = 0;  // K, temperature of the inflow ghost cell
                             // (required on both ends when thermal is on,
                             // the unused one for potential backflow)
    double rhoGInjected = 0; // gas density the boundary injects, kg/m3
                             // (junction mixing); 0 = the fluid reference
                             // rhoG. Consulted at rate-type faces by the
                             // gas mass flux and the enthalpy advection.
};

/// Wall/formation heat exchange for the mixture temperature equation.
/// wallHeatTransfer is an overall coefficient per unit pipe length (W/(m K)):
/// the film, wall and cement resistances folded into one number, so the
/// exchange per section is k' dx (T_wall - T). The wall temperature is either
/// constant or a geothermal profile T = surfaceTemperature + gradient * d,
/// with d the true vertical depth below surface (inletDepth at s = 0,
/// decreasing uphill along the pipe).
struct TwoFluidThermal
{
    double wallHeatTransfer = 0;   // W/(m K), 0 = insulated wall
    int wallModel = 0;             // 0 = constant, 1 = geothermal
    double wallTemperature = 0;    // K (constant model)
    double surfaceTemperature = 0; // K (geothermal at depth 0)
    double geothermalGradient = 0; // K/m
    double inletDepth = 0;         // m below surface at s = 0
    // 5.521 (HTC): opt-in flow-regime wall film coefficient. When htcOn,
    // each section's internal film coefficient h_mix [W/(m2 K)] is computed
    // from the local two-phase state:
    //   h_mix = alpha hL + (1-alpha) hG,   h_p = Nu(Re_p, Pr_p) k_p / D,
    //   Re_p = rho_p |u_p| D / mu_p,      Pr_p = mu_p c_p / k_p,
    // with each phase's own centre velocity u_p (superficial/phase share),
    // density, viscosity (through the active viscosity closures) and declared
    // conductivity. The Nusselt number is the standard laminar fully
    // developed constant-wall-temperature 3.66 below Re = 2300, Gnielinski
    // above Re = 3000, and a linear bridge between; Pr uses fluid cL/cG.
    // The exchange per unit length is then the series combination of the
    // internal film g_film = h_mix pi D and the declared wallHeatTransfer
    // (outer conductance, W/(m K)): U' = 1/(1/g_film + 1/wallHeatTransfer);
    // with wallHeatTransfer = 0 the film alone is the conductance (there is
    // no declared outer resistance). Off (the default), the wall exchange
    // stays wallHeatTransfer * dx verbatim.
    bool htcOn = false;
    double liquidConductivity = 0; // W/(m K), kL
    double gasConductivity = 0;    // W/(m K), kG
    // 5.528 (HTFILM): opt-in flow-pattern film model inside htc{}.
    //   0 = mixed: the 5.521 phase-weighted h_mix = alpha hL + (1-alpha) hG;
    //   1 = stratified: smooth separated layers, liquid in the circular
    //       segment of area fraction alpha (half-angle theta solves
    //       (theta - sin theta cos theta)/pi = alpha), layer depth
    //       h_L = R(1 - cos theta), wetted perimeters P_L = 2 R theta on the
    //       wall and P_G = 2 R (pi - theta) dry, interface chord
    //       w_i = 2 R sin theta. Liquid-side conductance g_L = k_L P_L / h_L
    //       (conduction across the layer, Incropera & DeWitt ch. 3; the
    //       separated-flow film reading of Shoham 2006), gas-side
    //       g_G = Nu_Gn(Re_G, Pr_G) k_G / D_hG P_G with
    //       D_hG = 4 A_G / (P_G + w_i); h_mix = (g_L + g_G)/(pi D).
    //   2 = annular: uniform liquid film around the wall with interface
    //       radius r_i = R sqrt(1 - alpha); radial conduction across the
    //       film g_film = 2 pi k_L / ln(R/r_i) in series with the gas core
    //       g_G = Nu_Gn(Re_G, Pr_G) k_G / d_c * 2 pi r_i (d_c = 2 r_i);
    //       h_mix = (1/(1/g_film + 1/g_G))/(pi D). With alpha = 0 the film
    //       vanishes (h_mix = hG) and with alpha = 1 the single-phase liquid
    //       film hL is returned.
    int htcPattern = 0;
    // 5.567 (HTCREG): `pattern map` = the Mukherjee & Brill (1983) flow-
    // pattern map evaluated per section from the local superficial fluxes
    // and the declared surfaceTension; the mapped regime selects one of the
    // standing film laws per section:
    //   MB regime 0 (stratified)        -> film pattern 1 (stratified)
    //   MB regime 1 (annular / mist)    -> film pattern 2 (annular)
    //   MB regime 2 (slug)              -> film pattern 0 (mixed)
    //   MB regime 3 (bubble)            -> film pattern 0 (mixed)
    // The declared htcSurfaceTension (N/m, positive finite) is required.
    // htcMapRegime_/htcMapPattern_ hold each section's last verdict.
    // 5.562 (HTCPHASE): two heat-transfer-with-phase-change film laws as
    // further htc{} patterns:
    //   3 = boiling: Rohsenow nucleate boiling on the liquid-wetted wall
    //       (Incropera & DeWitt ch. 10; Cengel ch. 10):
    //         q'' = mu_l h_fg sqrt(g (rho_l - rho_v)/sigma)
    //               [ c_pl dT / (C_sf h_fg Pr_l^n) ]^3,  h_b = q''/dT,
    //       dT = declared wallSuperheat [K].
    //       The wall is weighted by holdup: h_mix = alpha h_b + (1-alpha) h_G
    //       (dry wall carries the gas convective film of 5.521).
    //   4 = condensation: Nusselt laminar film condensation on the outside
    //       of a horizontal tube (Incropera & DeWitt ch. 10; Cengel ch. 10):
    //         h_fg' = h_fg + 0.68 c_pl dT,
    //         h_c = 0.729 [ g rho_l(rho_l - rho_v) h_fg' k_l^3
    //                       / (mu_l dT D) ]^{1/4},  dT = declared subcooling,
    //       h_mix = (1-alpha) h_c + alpha h_L (liquid-covered wall keeps the
    //       single-phase liquid film).
    // Both blocks read the local mixture state (holdup, phase densities and
    // liquid viscosity/conductivity/cp); dT is an input, so h is fixed by the
    // current holdup only and the wall exchange stays linear in T.
    double htcLatentHeat = 0;           // J/kg, h_fg
    double htcSurfaceTension = 0;       // N/m, sigma (boiling)
    double htcContactCoefficient = 0;   // C_sf (boiling)
    double htcPrandtlExponent = 0;      // n (boiling)
    double htcTempDifference = 0;       // K, wall superheat / subcooling
    // 5.534 (THPHASE): opt-in phase thermal non-equilibrium + wall
    // boiling/condensation, declared as thermal{ phaseThermal{ ... } }.
    // Two-temperature model: liquid and gas carry separate temperatures
    // T_l, T_g with their own sensible capacities C_p = A dx alpha_p rho_p c_p,
    // their own upwind advective enthalpy on their own face flux, their
    // holdup-weighted share of the wall conductance alpha_p k' dx, and an
    // implicit interphase exchange K = interphaseHtc * a_i * A dx with
    // a_i = 6 alpha (1 - alpha) / interfacialDiameter (spherical dispersion,
    // zero in both single-phase limits). One implicit Euler solve on the 2n
    // system; the mixture temperature T = (C_l T_l + C_g T_g)/(C_l + C_g) is
    // what every downstream closure reads.
    // Wall phase change (same block): with wall temperature Tw and declared
    // saturationTemperature Tsat and latentHeat L:
    //   boiling when Tw > Tsat and liquid present:
    //     q_b = boilingHtc * (pi D dx) * alpha * (Tw - Tsat)  [W]
    //     gam_b = q_b / (L A)  [kg/(m2 s)], capped by the liquid mass
    //   condensation when Tw < Tsat and gas present:
    //     q_c = condensationHtc * (pi D dx) * (1-alpha) * (Tsat - Tw) [W]
    //     gam_c = q_c / (L A), capped by the gas inventory
    // net gam = gam_b - gam_c moves gasMass += gam dt and
    // alpha -= gam dt / (rhoL dx); latent heat is the signed phase-change
    // wall heat q_pc = L * gam * A, so total enthalpy (sensible + L m_gas)
    // balances the wall exchange while the sensible temperatures see only
    // the sensible wall split. Zero/absent block keeps the 5.521/5.528 path
    // byte for byte.
    bool phaseThermalOn = false;
    // 5.563 (TSATPRES): optional saturation curve inside phaseThermal:
    //   saturationCurve { pressure (p1 p2 ...); temperature (t1 t2 ...); }
    // Tsat(p) is piecewise linear in the cell pressure of the single-pressure
    // profile nodePressure() (fixedPressure anchor + friction/gravity losses,
    // averaged to the cell), constant outside the table. Needs a fixedPressure
    // inlet or outlet. Declare either saturationTemperature or saturationCurve.
    bool saturationCurveOn = false;
    std::vector<double> saturationCurveP; // Pa, strictly increasing
    std::vector<double> saturationCurveT; // K, > 0
    // 5.566 (TSATEOS): third Tsat(p) option -- pure-component Peng-Robinson
    // saturation temperature from the fugacity equality ln phi_L = ln phi_V
    // (cf::pvt::pureVaporPressure, the same PR kernel as the PVT layer),
    // inverted for T at the cell pressure of nodePressure():
    //   saturationEos { criticalTemperature Tc [K]; criticalPressure Pc [Pa];
    //                   acentricFactor omega [-]; }
    // Mutually exclusive with saturationTemperature and saturationCurve. Each
    // cell solves p_sat(T) = p_cell by bisection on the monotone p_sat(T)
    // curve inside (0, Tc); a cell pressure >= Pc is refused loudly (no
    // subcritical saturation temperature). Tsat feeds the same wall
    // boiling/condensation stage as the constant and curve options; the
    // incompressible closure (no EOS) still owns the cell pressure profile.
    bool saturationEosOn = false;
    double satEosTc = 0;    // K
    double satEosPc = 0;    // Pa
    double satEosOmega = 0; // -
    // 5.568 (PHASEFLASH): fourth phase-change threshold option -- the
    // multicomponent saturation route. `saturationFlash true;` inside
    // phaseThermal requires composition{} with eos pengRobinson and a
    // fixedPressure anchor: per cell and step the declared component set and
    // the transported liquid-carried composition compZ_ are flashed by the
    // 5.517 PVT route (cf::pvt::tpFlash) at the cell pressure of
    // nodePressure(); the bubble point (first T at fixed p where the flash
    // leaves single-phase liquid) and dew point (first T where it becomes
    // single-phase vapour) bracket the phase-change interval:
    //   wall boiling when Tw > T_bubble  (liquid present),
    //   wall condensation when Tw < T_dew (gas present),
    // so a wall temperature between T_bubble and T_dew exchanges sensible
    // heat only. Mutually exclusive with saturationTemperature,
    // saturationCurve and saturationEos. Default false keeps every existing
    // phaseThermal path byte-identical.
    bool phaseThermalSaturationFlash = false;
    double saturationTemperature = 0; // K, declared Tsat (or curve[0])
    double latentHeat = 0;            // J/kg
    double boilingHtc = 0;            // W/(m2 K)
    double condensationHtc = 0;       // W/(m2 K)
    double interphaseHtc = 0;         // W/(m2 K)
    double interfacialDiameter = 0;   // m
    double initialLiquidTemperature = 0; // K, 0 = initial temperature
    double initialGasTemperature = 0;    // K, 0 = initial temperature
    // 5.546 (PTHMOM): opt-in phase-change momentum coupling of the
    // phaseThermal wall boiling/condensation mass flux gam. The mass crossing
    // the wall-driven phase interface carries the donor phase's momentum:
    // boiling (gam > 0) delivers liquid momentum to the gas, condensation
    // (gam < 0) gas momentum to the liquid - equal and opposite, so the
    // mixture momentum row is untouched and the two-fluid slip closure (model
    // dynamic or full, the only closures with an evolved slip momentum row)
    // receives the receiving phase's acceleration as a semi-implicit damping
    // |gam|/(dx * m_recv) (dynamic: m_recv = alpha_g rhoG or alpha_l rhoL;
    // full: |gam|/(dx * alpha_l alpha_g rho_recv)) on the slip. gam is the
    // previous step's phaseThermalStep output (phaseGain_), one-step lagged
    // like every other source riding the step's final flash. The algebraic
    // wallis/zuber closures have no slip momentum row and are refused loudly.
    bool phaseThermalMomentum = false;
    // 5.565 (PHASEVOL): opt-in volumetric source of the wall phase change in
    // the linear acoustic pressure equation. Boiling (gam > 0) turns liquid
    // into vapour at rate gam/dx [kg/(m3 s)] per mixture volume, adding net
    // volume (1/rhoG - 1/rhoL) * gam/dx [1/s]; the linear acoustic continuity
    // dp'/dt = -rho a^2 du'/dx + rho a^2 qV receives that source
    // (qV = gam/dx (1/rhoG - 1/rhoL)) on both the explicit leapfrog and the
    // implicit-midpoint arm, with gam the same step's phaseThermalStep output
    // (phaseGain_). Needs an enabled linear acoustics{} block (nonlinear
    // refused) and a declared soundSpeed (phaseThermal forbids the EOS gasR
    // that would otherwise price the wave speed). Default false leaves every
    // existing path byte-identical.
    bool phaseThermalVolumeSource = false;
};

/// Radial formation conduction grid (D3). Without it the wall is an infinite
/// isothermal reservoir at wallTemperature(i); with it a finite rock mass
/// conducts radially from the bore wall r_w = diameter/2 out to a far field
/// r_e held at wallTemperature(i) (the constant/geothermal profile becomes
/// the FAR-FIELD boundary). The grid is M+1 nodes at geometric radii
/// rho_j = r_w (r_e/r_w)^(j/M); node 0 is the wall the fluid film sees, node
/// M is the far field. Cylindrical Fourier conduction between
/// nodes gives the face conductance g_j = 2 pi k dx / ln(rho_{j+1}/rho_j),
/// so the steady profile is the exact logarithm
///   T_j = T_w + (T_e - T_w) ln(rho_j/r_w) / ln(r_e/r_w)
/// at every node regardless of spacing, and the formation resistance per
/// unit length is ln(r_e/r_w)/(2 pi k). Each node stores heat with capacity
/// rhoC dx times its shell volume; the grid marches by implicit Euler,
/// staggered with the fluid temperature step (exact at steady state).
///
/// D3 increment 2: `semiInfinite yes` replaces the fixed Dirichlet far field
/// with the line-source (Theis) response of the rock OUTSIDE r_e. A step of
/// heat q' [W/m] injected at r = 0 raises the temperature at radius r by
/// q'/(4 pi k) E1(r^2/(4 alpha t)), alpha = k/rhoC; superposing the measured
/// per-step far-field flux by Duhamel gives a time-dependent rise
///   dT_e(t_n) = sum_m (q'_m - q'_{m-1}) F(t_n - t_m),
///   F(s) = E1(r_e^2/(4 alpha s))/(4 pi k),  F(0) = 0.
/// F(0) = 0 is why the current step's own flux cannot feed back into its own
/// boundary: the rise is explicit in the recorded history yet exact for a
/// piecewise-constant flux. Each section keeps its own geothermal far-field
/// offset, so a depth-varying T_e profile survives the superposition.
struct TwoFluidFormation
{
    double conductivity = 0; // W/(m K), radial rock conductivity k
    double outerRadius = 0;  // m, far-field radius r_e (> bore radius)
    double rhoC = 0;         // J/(m3 K), formation volumetric heat capacity
    int shells = 0;          // M radial intervals (M+1 nodes, node M = far)
    bool semiInfinite = false; // line-source outer field instead of T_e = const
};

/// E1(x) = integral_x^inf exp(-u)/u du, the Theis well function. Series for
/// x < 1, a continued fraction for x >= 1, and exactly 0 in the x -> inf
/// (s -> 0) limit. Exposed so the app can report probes the checker weighs
/// against an independent numerical quadrature.
double exponentialIntegralE1(double x);

struct TwoFluidFill
{
    double from = 0;  // m along the pipe (cells whose centre is inside)
    double to = 0;
    double alpha = 0;
    // J2 (5.450): optional per-block gas density. 0 keeps the fluid rhoG
    // (the shipped behaviour, byte-identical); a declared value prices the
    // initial gas inventory of the covered cells, hence their EOS pressure.
    double gas = 0;
};

/// 5.516 (FLUIDZONE): one initial fluid zone of the transient line. `from` /
/// `to` are metres along the pipe with the same cell-centre convention as
/// `initial.fills`; every section whose centre lies in [from, to] starts
/// filled with the zone's own mole-fraction vector z (same declared
/// component set, normalised at load). Sections no zone covers start at the
/// declared feed compositionZ0. The zone sets the INITIAL inventory only:
/// the pipe's transported liquid composition (compZ_) advects it, the
/// per-cell flash reprices it at every cell's own (T, p) from t = 0, and the
/// inlet boundary's inflow composition is still `zInlet` (defaults to the
/// declared feed).
struct TwoFluidZone
{
    std::string name;
    double from = 0;   // m along the pipe (cells whose centre is inside)
    double to = 0;
    std::vector<double> z; // normalised mole fractions, size = component count
};

/// 5.549 (TFLZONE): one transient fluid zone loaded from a PVT dictionary file.
/// `from` / `to` are metres along the pipe with the same cell-centre
/// convention as composition.zones and initial.fills; `file` is a dictionary
/// carrying `fluid pvt { compositional { composition { <comp> frac ... } } }`
/// (the steady fluidZones{} convention), whose composition vector is mapped onto the
/// case's declared compositionNames (the component sets must be identical;
/// missing, extra or unknown names, non-scalar or negative fractions, custom
/// component blocks and sums further than 1e-8 from 1 are refused loudly).
/// Every section whose centre lies in [from, to] starts with that zone's z
/// (and, like composition.zones, the zone only sets the INITIAL inventory:
/// the transported compZ_ advects and mixes it across zone interfaces).
/// `coupledFlash` optionally overrides the case-level composition.coupledFlash
/// for the zone's sections (true = coupled fixed point, false = lagged PR
/// closure, absent = inherit); coupledFlash true requires
/// composition{ eos pengRobinson; } and every section carries its own route.
/// 5.552 (ZONEPVT): a zone file may instead (or additionally) carry a
/// tabulated TWO-PHASE PVT table inside fluid pvt:
///   pressure ( p0 p1 ... ); rhoL ( ... ); rhoG ( ... );
///   muL ( ... ); muG ( ... );
/// -- all five lists of equal length (>= 2), pressures positive and strictly
/// ascending, rho/mu positive finite, rhoG strictly ascending (the density ->
/// pressure inversion) and rhoL > rhoG at every node. The table prices the
/// zone's cells at their own pressure: p is inverted from the cell gas
/// inventory density rhoG(p) = mG/((1-alpha) dx), piecewise linear with the
/// end nodes clamped (the end segment's slope prices dp/drho); rhoL/muL/muG
/// are piecewise-linear in p, clamped at the ends. A tabulated zone inherits
/// the case compositionZ0 when its file carries no compositional block. The
/// single-phase bare rho/mu table, blackoil and constant-rho files stay
/// refused. Zones may leave gaps (unclaimed sections keep the declared feed
/// compositionZ0, the declared fluid constants and the case-level flash
/// route). Default (tabulated false, empty) -> every existing output
/// byte-identical.
struct TwoFluidFluidZone
{
    std::string name;
    double from = 0;   // m along the pipe (cells whose centre is inside)
    double to = 0;
    std::string file;  // declared PVT dictionary path (verbatim, reported)
    std::vector<double> z; // normalised mole fractions in compositionNames order
    int coupledFlash = -1; // -1 inherit, 0 lagged, 1 coupled fixed point
    // 5.552 (ZONEPVT): optional two-phase tabulated phase PVT (empty/false on
    // every zone file that declares only a compositional block).
    bool tabulated = false;
    std::vector<double> tabP, tabRhoL, tabRhoG, tabMuL, tabMuG;
};

/// 5.519 (DISTFEED): one distributed feed source along the transient line.
/// `from` / `to` are metres along the pipe with the same cell-centre
/// convention as initial.fills and composition.zones; every section whose
/// centre lies in [from, to] receives the source, split between the covered
/// sections in proportion to their lengths (so the injection per metre is
/// uniform across the window). `liquidRate` (in-situ m3/s) adds liquid volume
/// carrying `waterFraction` water and, when composition{} is declared, the
/// normalised mole fractions `z`; `gasRate` (kg/s) adds gas mass to the cell
/// gas inventory. Both rates are totals across the whole window and may be
/// zero (a declared no-op). The source enters after the transport / implicit
/// content pass of each step (explicit operator split): it adds inventories
/// only (no momentum or energy source), uses the nominal bore area, and in
/// composition{} cases the injected gas carries no separate tracer - the
/// liquid-carried composition vector is moved by the liquid feed's z.
/// Default (empty) -> no source and byte-identical output.
struct TwoFluidDistFeed
{
    std::string name;
    double from = 0;          // m along the pipe (cells whose centre is inside)
    double to = 0;
    double liquidRate = 0;    // m3/s in-situ, total across the covered sections
    double gasRate = 0;       // kg/s, total across the covered sections
    double waterFraction = 0; // water cut of the injected liquid [0, 1]
    std::vector<double> z;    // normalised mole fractions, size = component count
    // 5.551 (FEEDSRC): optional distributed momentum and energy sources. The
    // injected liquid/gas mass carries the declared axial velocities into the
    // lumped mixture momentum row (per-area momentum source rhoL sL dx uL_inj
    // + sG uG_inj, Pa, summed over the covered sections - the pressure-drive
    // convention, positive along +x), and, when `temperature` is declared, the
    // injected mass enters the thermal solve as a conductance to the injection
    // temperature (W/K weight rhoL cL area dx sL + cG area sG). Default zero /
    // absent -> no source and byte-identical output.
    double liquidVelocity = 0; // m/s, axial momentum per injected liquid mass
    double gasVelocity = 0;    // m/s, axial momentum per injected gas mass
    double temperature = 0;    // K, injection temperature of the fed mass
    bool liquidVelocityDeclared = false;
    bool gasVelocityDeclared = false;
    bool temperatureDeclared = false;
};

/// 5.527 (GLTRANS): transient gas lift on a serial two-fluid wellbore. One
/// injection-pressure-operated (IPO) valve sits at the declared point `at`,
/// fed by a lumped casing gas volume at the declared casing state; the valve
/// bellows/port force balance and the isentropic nozzle ARE the 5.89 pair
/// (GasLiftValve.h), so the opening pressure Pvo, closing pressure Pvc and the
/// mass rate through the port are the same published laws:
///   F_open  = Pc (Ab - Ap) + Pt Ap,  F_close = Pd Ab + St (Ab - Ap),
///   Pvo = Pd/(1-R) + St - R/(1-R) Pt,  Pvc = Pd + St (1-R),
///   mdot = Cd Ap sqrt(2 rhoUp pUp k/(k-1) [r^(2/k) - r^((k+1)/k)]),
/// with R = Ap/Ab, r = Pt/Pc (choked at r* = (2/(k+1))^(k/(k-1))) - Guo,
/// Lyons & Ghalambor, "Petroleum Production Engineering" (2007) sec. 13.5
/// Eqs (13.42)-(13.43); API RP 11V6; the CAMCO/Unocal valve manuals. All
/// pressures are ABSOLUTE (the two-fluid EOS pressure is absolute).
///
/// The casing is a lumped isothermal ideal-gas volume V_c at T_c with gas
/// constant the declared fluid.gasR: its pressure Pc(t) obeys the mass balance
///   V_c/(gasR T_c) dPc/dt = supplyRate - mdot(Pc, Pt),
/// advanced by implicit Euler each step (monotone scalar root, bisection to
/// 1e-12 relative). Pt is the gas-EOS pressure of the injection cell after
/// the step's transport. The valve carries ONE bit of history: it opens when
/// the closed-port casing prediction reaches Pvo(Pt), and closes only when an
/// open-step solution falls to Pvc(Pt) or below - provided Pvo >= Pvc; when
/// the production pressure makes Pvo < Pvc ("runs open") an open valve stays
/// open, and no within-step chatter is resolved. The port injects gas mass
/// into the injection cell after the transport (explicit operator split,
/// same convention as feed{}): gasMass += dt mdot / area, no momentum or
/// energy source, and in composition{} cases the lift gas carries no separate
/// tracer. Undeclared -> no source, no report lines, output byte-identical.
struct TwoFluidGasLift
{
    double at = 0;              // m along the pipe (the cell containing it)
    double casingVolume = 0;    // m3, lumped casing gas volume V_c
    double casingTemperature = 0; // K, casing gas temperature T_c
    double casingPressure = 0;  // Pa absolute, initial casing pressure Pc(0)
    double supplyRate = 0;      // kg/s surface gas supply into the casing
    double domePressure = 0;    // Pa absolute, nitrogen dome charge Pd
    double areaRatio = 0;       // R = Ap/Ab in (0, 1)
    double springPressure = 0;  // Pa, spring preload St (0 = none)
    double portArea = 0;        // m2, port flow area Ap
    double dischargeCoeff = 0;  // Cd in (0, 1]
    double kappa = 0;           // cp/cv of the lift gas (> 1)
};

/// Slug-body detection over the transported holdup field: a statistics
/// layer, not a two-regime model. A body is a maximal run of consecutive
/// sections with alpha >= alphaThreshold whose total length reaches
/// minLength; slugBodies() reports each run's face positions, length and
/// liquid inventory. The detection rides the holdup the transport already
/// solves and adds no physics - it is the bookkeeping a slug-tracking
/// capability reports and verifies its models against.
struct TwoFluidSlug
{
    double alphaThreshold = 0.5; // liquid fraction a body needs
    double minLength = 0;        // m, shortest run that counts
};

struct TwoFluidSlugBody
{
    double rear = 0;      // m along the pipe (face coordinate)
    double front = 0;     // m
    double length = 0;    // m
    double inventory = 0; // liquid volume per m2 of bore, sum alpha dx
};

/// O2 (5.161): OLGA-style full-front slug tracking. A set of Lagrangian
/// slug objects rides beside the Eulerian holdup field. Each object carries
/// a front face xF, a rear face xR, a liquid inventory re-estimated every
/// step from the field over [xR, xF], and the two face velocities. Objects
/// are GENERATED from the same maximal-run scan slugBodies() reports (so
/// the two agree at birth within one cell), the front advances at the
/// declared slug migration velocity (constant slugVelocity, or the 5.142
/// gas-cap ejection value), the rear at the local liquid transport velocity
/// at the rear cell. Two objects MERGE when the trailing front reaches the
/// leading rear (volumes add, the front of the leader and the rear of the
/// trailer survive); an object retires at the outlet (OUT) when its rear
/// crosses the domain end. Simplifications, stated honestly: one dimension,
/// no inter-slug transfer of entrained liquid, a merge is full coalescence,
/// the front pins at the outlet while the rear drains through it, and the
/// discharge volume is the liquid flux integrated over the outlet face
/// while the span covers it.
struct TwoFluidSlugTracking
{
    double alphaThreshold = 0.5; // liquid fraction a run needs to be tracked
    double minLength = 0;        // m, shortest run that is generated
    int velocityMode = 0;        // 0 = constant, 1 = gasCap (the 5.142 law)
    double slugVelocity = 0;     // m/s, constant migration velocity (mode 0)
    double gasCapTime = 0;       // s, cap-pressure relaxation (mode 1)
    double maxSlugVelocity = 0;  // m/s optional ejection clamp (0 = none)
    // E7b (5.182): opt-in Bendiksen front closure. frontMode 1 replaces the
    // declared velocityMode law (they are mutually exclusive, loudly
    // rejected at load time) with the translational-velocity correlation of
    // Bendiksen (1984), "An experimental investigation of the motion of
    // long bubbles in slug flow in horizontal pipes", Int. J. Multiphase
    // Flow 10, 469-483:
    //   v_front = C0 v_m + V_d,
    //   V_d default = 0.35 sin(theta_cell) sqrt(g D (rhoL - rhoG)/rhoL)
    // evaluated at the cell holding the front face. The default constants
    // are the turbulent branch Bendiksen recommends for mixture velocities
    // above roughly 5 m/s (C0 = 1.20, drift 0.35 sqrt(gD) sin(theta); the
    // sqrt((rhoL-rhoG)/rhoL) factor is the density-corrected Taylor-bubble
    // nose form used by the TUFFP-type unified models, reducing to
    // Bendiksen's air-water value). APPLICABILITY, stated honestly: the
    // correlation is a kinematic closure for turbulent slug flow; the
    // low-velocity laminar branch Bendiksen also measured (C0 = 1.05
    // + 0.15 sin(theta), V_d = (0.35 sin(theta) + 0.54 cos(theta))
    // sqrt(gD)) is NOT implemented - the coefficients are declarable, so a
    // user may pin them, but the defaults carry no laminar-branch term.
    // The drift uses the DECLARED rhoL/rhoG, not the EOS per-cell densities.
    int frontMode = 0;           // 0 = the velocityMode law, 1 = Bendiksen
    double bendiksenC0 = 1.2;    // distribution coefficient C0 (declared)
    double bendiksenVd = 0;      // m/s, declared constant drift velocity
    bool bendiksenVdDeclared = false; // false: V_d from the default law above
    // E7b (5.182): opt-in SLUG/FILM cell partition. A cell reports SLUG
    // (1) when its CENTRE lies inside [xR, xF] of a live tracked slug
    // object, FILM (0) otherwise, so the zone boundaries ride the moving
    // faces frame by frame. Purely diagnostic (read-only over the tracking
    // state); it never writes to the holdup field and leaves the existing
    // cell-row keys (including the closure slip `s`) untouched.
    // 5.474 (F3): opt-in SLUGCALC statistics output surface. Only when
    // `statsOut true;` is declared the app accumulates the slugTracking
    // event ledger (GEN/MERGE/OUT) into running Mean Slug Volume/Length and
    // Frequency on its `slugStats` line; the default (false) keeps every
    // pre-existing report byte-identical.
    bool statsOut = false;
    bool zoning = false;
};

struct TwoFluidSlugTrack
{
    int id = 0;              // generation order, kept through a merge
    double xR = 0;           // m, rear face arc position
    double xF = 0;           // m, front face arc position (pinned at outlet)
    double inv = 0;          // liquid per m2 of bore in [xR, xF], field re-estimate
    double uF = 0;           // m/s, front face velocity
    double uR = 0;           // m/s, rear face velocity
    double tBorn = 0;        // s, generation time
    double outVol = 0;       // m, liquid discharged through the outlet face
                             // while the span covered the outlet
    double capPressure = 0;  // Pa, gas-cap pressure behind the rear (mode 1)
};

struct TwoFluidSlugTrackEvent
{
    double t = 0;        // s, event time
    int id = 0;          // surviving object's id (trailer on a merge)
    int kind = 0;        // 1 GEN, 2 MERGE, 3 OUT
    double xR = 0;       // m, faces at the event instant
    double xF = 0;       // m
    double inv = 0;      // inventory at the event (MERGE: the exact sum)
    double uF = 0;       // m/s
    double uR = 0;       // m/s
    double outVol = 0;   // OUT only: accumulated discharge volume
    double duration = 0; // OUT only: t - tBorn
};

/// 5.533 (SLUGCAP): complete sub-cell slug capture. Where the 5.161 tracking
/// layer rides a declared front law on cell-lumped runs, this layer captures
/// the slug bodies directly from the holdup field at sub-cell precision and
/// follows them through their whole life cycle; it is read-only over the
/// transport's final field (it never writes the holdup back):
///   (1) sub-cell capture. A body is a maximal run of cells with
///       alpha >= alphaThreshold whose captured span reaches minLength. The
///       faces sit on the linear threshold crossing between cell centres
///       (rear: between the last film centre and the first body centre;
///       front: between the last body centre and the next film centre), so
///       the faces resolve the fronts inside a cell; a run touching a domain
///       end extrapolates the linear profile of its boundary cell and its
///       neighbour to the crossing, clipped at the domain face (a flat or
///       outward-rising profile holds the face at 0 / the outlet arc). The
///       inventory is the piecewise-constant field integral over [xR, xF]
///       (m3 per m2 of bore) and holdup = inv / L.
///   (2) emergent kinematics. No front law is declared: the faces ride the
///       field, and each matched body reports the speeds the field gave,
///       uF = (xF - xF_prev)/dt and uR = (xR - xR_prev)/dt.
///   (3) capture/shed budget. Every step a matched body sweeps its nose over
///       the film cell ahead (holdup aAhead) and its tail over the film cell
///       behind (aBehind): the liquid volumes captured into the slug and
///       left behind are accumulated as
///         captured += max(xF - xF_prev, 0) * aAhead,
///         shed     += max(xR - xR_prev, 0) * aBehind
///       (a face that retreats captures/sheds nothing; a domain end has no
///       film cell and contributes zero).
///   (4) life cycle. Bodies are matched to the live objects by span overlap
///       in flow order: an unmatched body is captured (INIT, fresh id), a
///       body overlapping several live objects coalesces them (MERGE, the
///       lowest id survives, the absorbed objects' outVol/captured/shed add
///       into it), a matched body continues its object. A body holding the
///       last cell has reached the outlet: the object is marked atOutlet and
///       accumulates the outlet liquid flux into outVol every such step; an
///       object no body holds retires as OUT when it ever reached the outlet
///       (with outVol and duration = t - tBorn), otherwise as DISSOLVE. The
///       event journal carries every INIT/MERGE/OUT/DISSOLVE.
/// Simplifications, stated honestly: one dimension, the bodies are
/// re-identified from the field every step (a body that splits off a live
/// object starts a fresh id), a merge is full coalescence over the new
/// span's field inventory, the outlet discharge is the outlet liquid flux
/// while the body covers the last cell, and the capture/shed sweeps weigh
/// the single film cell neighbouring the face.
struct TwoFluidSlugCapture
{
    double alphaThreshold = 0.5; // holdup that captures a cell, (0, 1)
    double minLength = 0.5;      // m, shortest captured body (>= 0)
};

struct TwoFluidSlugCap
{
    int id = 0;            // capture order, kept through a merge
    double xR = 0;         // m, rear face (sub-cell threshold crossing)
    double xF = 0;         // m, front face (outlet face when the last cell is held)
    double length = 0;     // m, xF - xR
    double inv = 0;        // m, liquid inventory over [xR, xF] (m3 per m2 of bore)
    double holdup = 0;     // inv / length
    double uF = 0;         // m/s, emergent front speed (dxF/dt from the field)
    double uR = 0;         // m/s, emergent rear speed (dxR/dt from the field)
    double tBorn = 0;      // s, INIT time
    double captured = 0;   // m, liquid swept into the nose over the slug's life
    double shed = 0;       // m, liquid swept out of the tail over the slug's life
    double outVol = 0;     // m, outlet liquid flux integrated while at the outlet
    bool atOutlet = false; // true once the body holds the outlet cell
};

struct TwoFluidSlugCapEvent
{
    double t = 0;        // s, event time (step end)
    int id = 0;          // surviving object's id
    int kind = 0;        // 1 INIT, 2 MERGE, 3 OUT, 4 DISSOLVE
    double xR = 0;       // m, faces at the event instant
    double xF = 0;
    double length = 0;   // m
    double inv = 0;      // m, field inventory at the event
    double holdup = 0;   // inv / length
    double uF = 0;       // m/s
    double uR = 0;       // m/s
    double captured = 0; // m, cumulative nose capture
    double shed = 0;     // m, cumulative tail shed
    double outVol = 0;   // OUT only: accumulated outlet discharge
    double duration = 0; // OUT / DISSOLVE only: t - tBorn
};

/// O3 (5.162): OLGA-aligned distributed purge (blowdown) wave - the riser
/// emptying stage of the severe-slugging cycle. The 5.142 terrain oscillator
/// is the lumped-parameter approximation; this layer distributes the blowdown
/// over the riser's cells. A gas cap state rides at the riser base: its
/// pressure relaxes (implicit Euler, gasCapTime) towards the EOS pressure of
/// the base cell - the same 5.142 relaxation idiom, but an independent state
/// that never touches the dynamicUs criteria. While the riser column is
/// continuous (every window cell at or above continuityAlpha) and the cap
/// falls below triggerFactor * rhoL * g * H of the column head, the column is
/// unsupported: a purge wave front is born at the riser base and travels up
/// the column at the declared constant uWave (mode constant) or at the
/// energy-balance value
///   u_wave = sqrt(2 max(triggerFactor rhoL g H_trig - p_cap, 0) / rhoL)
/// recomputed every step from the column head at the blowdown instant and
/// the live cap pressure (mode closed). Every window
/// cell the front has passed relaxes to the residual holdup alphaResidual -
/// the section is blown dry by the gas - and the displaced liquid leaves
/// through the riser top into the out accumulator (the flow pulse). When the
/// front crosses the riser top the purge COMPLETEs, the cycle counter grows
/// and the run returns to accumulation: the inflow refills the column, the
/// cap re-charges towards the EOS base pressure, and the next blowdown
/// triggers. Simplifications, stated honestly: one dimension, the front
/// thickness is one numerical cell (cell centres), alphaResidual is a
/// constant, the displaced liquid is vented at the top rather than sliding
/// down the pipe, and no inter-phase slip detail rides the front.
struct TwoFluidPurgeWave
{
    double triggerFactor = 1.0;   // fraction of the static head that still
                                  // supports the column (cap below it = blowdown)
    double continuityAlpha = 0.5; // alpha a window cell needs for a continuous column
    int waveMode = 0;             // 0 = closed (imbalance formula), 1 = constant
    double uWave = 0;             // m/s, constant-mode front speed (> 0 required)
    double gasCapTime = 0;        // s, cap-pressure relaxation (> 0, needs gasR)
    double alphaResidual = 0.05;  // residual liquid holdup behind the front
    int maxCycles = 0;            // purge cycles allowed (0 = unlimited)
    double riserStart = 0;        // m, arc of the riser window start
    double riserEnd = 0;          // m, arc of the riser window end (0 = chain end)
};

struct TwoFluidPurgeState
{
    int phase = 0;          // 0 NONE, 1 TRIGGER, 2 PROPAGATE, 3 COMPLETE
    double xWave = 0;       // m, arc of the wave front (0 while idle)
    double uWave = 0;       // m/s, front velocity used by the last step
    double capPressure = 0; // Pa, gas-cap state relaxing to the base EOS pressure
    double basePressure = 0;// Pa, EOS pressure of the base cell this step
    double head = 0;        // m, vertical liquid head of the window column
    int cycles = 0;         // purges completed
    double outVol = 0;      // m, liquid purged through the riser top (cumulative)
};

struct TwoFluidPurgeEvent
{
    double t = 0;         // s, event time
    int kind = 0;         // 1 TRIGGER, 2 COMPLETE
    double xWave = 0;     // m, front position at the event
    double head = 0;      // m, column head the trigger saw (TRIGGER)
    double capPressure = 0; // Pa, cap state at the event
    int cycle = 0;        // COMPLETE only: 1-based cycle number
    double outVol = 0;    // COMPLETE only: liquid purged during this cycle
    double duration = 0;  // COMPLETE only: t - t_trigger
    double period = 0;    // COMPLETE only: t - t_previousComplete (0 = first)
};

/// E6 (5.176): reduced 1D pigging (pipeline pig / scraper) transient element.
///
/// HONEST MODEL BOUNDARY. A pig is a single Lagrangian POINT object that
/// rides beside the Eulerian holdup field. The physics is a closed, declared
/// kinematic law -- NOT real multiphase pig mechanics:
///   * the blockage fraction beta and the push efficiency eta are DECLARED
///     constants (there is no bypass-flow, no seal-failure and no bend/
///     elevation-resistance model);
///   * the pig does NOT write back to the holdup field: the piled front
///     volume `holdupFront` is a diagnosed swept-liquid inventory, not a
///     redistribution of alpha (no local field <-> front exchange);
///   * the front is at the pig's face (a moving piston); it is not a resolved
///     two-region slug with a film, and inter-phase slip across it is absent;
///   * one pig per run, no pig launching/retrieval stations or multi-pig trains.
///
/// Discrete law (all quantities re-derivable from the reported field):
///   v_n = u0 (1 - beta clamp(H_{n-1}/C, 0, 1))  -- a growing front slows the
///                                                  pig (blockage rises);
///   x_n = min(x_{n-1} + v_n dt, endX);
///   swept_n = integral of alpha over [x_{n-1}, x_n] at the step's final field;
///   H_n = H_{n-1} + eta swept_n                 -- liquid piles up ahead;
///   at x_n >= endX: outVol = H_n (ARRIVE), the front slug is released, and
///                   the pig freezes (v = 0, event NONE afterwards).
/// Field inventory is untouched, so the undeclared path is byte-identical and
/// the declared run's whole report equals the undeclared twin once the `pig`
/// lines are stripped.
struct TwoFluidPigging
{
    double startX = 0;       // m, arc position where the pig is launched
    double endX = 0;         // m, arrival arc (0 = chain end)
    double pigVelocity = 0;  // m/s, declared base migration velocity u0 (> 0)
    double blockage = 0;     // fraction [0,1): v = u0 (1 - beta H/C)
    double pushEfficiency = 0; // fraction [0,1] of swept liquid piled ahead
    double frontCapacity = 0;  // m, front volume C that fully chokes (beta) the pig
};

struct TwoFluidPigState
{
    bool launched = false;  // a pig exists (set at construction when enabled)
    bool arrived = false;   // the pig reached endX and released its front
    double x = 0;           // m, current arc position
    double v = 0;           // m/s, velocity used by the last step
    double holdupFront = 0; // m, swept liquid piled ahead (per m2 of bore)
    double outVol = 0;      // m, cumulative front liquid released at arrival
};

/// E7c (5.183): linear along-the-line acoustics for the EOS mode (see the
/// class documentation for the derivation, the source and the honest
/// applicability boundary). All quantities are declarations - the kernel
/// carries no property table; the EOS-self-consistent wave speed
/// a = sqrt(gasR T) is the exact density derivative of the implemented
/// gas law p = rhoG gasR T (isothermal form), and a declared soundSpeed
/// replaces it wholesale when the case wants an adiabatic / bulk
/// correction the kernel cannot derive (no cV is declared).
struct TwoFluidAcoustics
{
    double initialGauge = 0;  // Pa, uniform initial acoustic overpressure
                              // (> 0 when enabled; the field vents from it)
    double soundSpeed = 0;    // m/s, declared wave speed (0 = the model
                              // path below per cell)
    std::string aModel = "twoPhase"; // wave-speed model:
                              // "twoPhase" (default) = Wood's homogeneous
                              // mixture speed, a^-2 = rho_m [alpha/(rhoL aL^2)
                              // + (1-alpha)/(rhoG gasR T)], with the EOS-exact
                              // gas compliance; absent a declared liquidSoundSpeed
                              // the liquid is taken incompressible (aL -> inf,
                              // zero liquid compliance) so no property table is
                              // invented. Pure-gas cells give exactly sqrt(gasR T).
                              // "eos" = the legacy pure-gas derivative
                              // a^2 = gasR T on EVERY cell; "wood" = the full
                              // Wood mixture speed with a declared aL required
                              // (see acousticsStep)
    double liquidSoundSpeed = 0; // m/s, the LIQUID phase sound speed aL
                              // for aModel wood - declared, never derived
                              // (the kernel invents no liquid EOS)
    double cfl = 0.5;         // stability bound on a_max dt / dx_min,
                              // (0, 0.5] (the pressure-release face updates
                              // on a half control volume)
    bool openAtInlet = false; // false: the OUTLET end vents (pressure
                              // release); true: the inlet does. The other
                              // end is a hard wall u' = 0.
    // 5.432 (T34): implicit-in-time acoustic pressure. false (default) runs
    // the explicit staggered leapfrog of 5.183 verbatim (byte-identical); true
    // advances the linear acoustic system with the unconditionally-stable
    // implicit midpoint (symplectic), which removes the acoustic CFL bound:
    // dt is no longer capped by a_max dx_min / cfl, so a coarse acoustic step
    // stays finite and energy-conserving instead of being refused. The system
    // is still the report-only linear layer; it does not feed momentum,
    // holdup or the EOS density on the undeclared path.
    bool implicitTime = false;
    // 5.454 (J6): FINITE-AMPLITUDE (nonlinear) pressure wave. false (default,
    // every existing case) keeps the linear perturbation layer of 5.183/5.432
    // verbatim - constant-per-cell rho and a, no advective terms, so a
    // compression and a rarefaction travel at the same speed and a wave shape
    // never distorts. true advances the SAME staggered cell-pressure /
    // face-velocity field as the barotropic isentropic system of the mixture:
    //   du/dt = -(1/rho_f) dp/dx - u du/dx
    //   drho/dt = -d(rho u)/dx,   p = P(rho) from the cell's own compliance
    // The barotropic law is the volume-additivity closure of the phases the
    // cell already holds (isothermal gas p = rhoG gasR T, and a liquid whose
    // compressibility is the declared liquidSoundSpeed or zero), anchored at
    // the step-0 mean state - see TwoFluidAcousticBaro. Its small-signal slope
    // at the anchor is the SAME number the linear arm uses (Wood's mixture
    // speed, or sqrt(gasR T) for a pure-gas cell), so the nonlinear arm is the
    // linear one plus amplitude effects, not a different model. Amplitude
    // effects that the linear layer structurally cannot produce: a crest and a
    // trough of the same wave travel at different speeds (steepening of the
    // compressive front, spreading of the rarefaction), and the mixture mass
    // the acoustic field carries is exactly conserved on a closed cavity.
    // With implicit true the same nonlinear system is advanced by the
    // implicit midpoint rule of 5.432 on the coupled (u, rho) block: a damped
    // block-Newton on the staggered residual with the barotropic pressure and
    // live inertia evaluated at the midpoint state (5.524). It has no CFL cap;
    // the explicit arm keeps its live-speed CFL check. The phase composition
    // (mass fractions, T) is frozen at the anchor - the acoustic wave does not
    // advect composition or write back holdup / gas inventory beyond the
    // sixEquation writeBack that the linear arm already has - and a state the
    // law cannot price (rarefaction to zero absolute pressure, or compression
    // past the gas-free limit) is a loud cfFatal, never a clamp.
    bool nonlinear = false;
    // 5.454 (J6): openEnd none - BOTH acoustic ends are hard walls (u' = 0), a
    // closed acoustic cavity: no venting, so the field's mixture mass is
    // exactly conserved and every wave reflects. Only the nonlinear arm reports
    // it; the linear arms keep their single vent end (the default outlet).
    bool sealedCavity = false;
    // 5.454 (J6): the SHAPE the field starts in. 0 (default, every existing
    // case) keeps the uniform initialGauge of 5.183 - right for a venting
    // depressurization, but a uniform perturbation of a static line is an
    // EQUILIBRIUM of the nonlinear system (dp/dx = 0, so nothing moves), so the
    // finite-amplitude arm needs a profile to have anything to propagate.
    // pulseWidth > 0 starts a Gaussian
    //   p'(x, 0) = initialGauge exp(-((x - pulseCentre L)/(pulseWidth L))^2)
    // applied to the ABSOLUTE pressure of each cell; the density follows from
    // the cell's own barotropic law, so the seed is thermodynamically
    // consistent instead of a density invented at the anchor.
    double pulseWidth = 0;      // fraction of the line length
    double pulseCentre = 0.25;  // fraction of the line length
    // "standing" (default): u' = 0, the hump splits into two counter-running
    // halves of half amplitude (the plucked-string initial condition).
    // "traveling": u' is seeded as the RIGHT-GOING simple wave of the same law,
    //   u = sqrt(C2) ln(p / pbar) - exactly int dp/(rho c), because rho c =
    //   p/sqrt(C2) for these parcels - which is what a finite-amplitude timing
    //   anchor wants: the hump runs one way, so each amplitude level can be
    //   timed against its OWN characteristic speed c(p) + u(p).
    std::string pulseMode = "standing";
    // 5.688 (P0): write the acoustic pressure-relief mass flow at the open
    // (pressure-release) end back into the mean phase inventories. Requires
    // sixEquation{ writeBack true; }. On each step the outward acoustic
    // velocity u_out = max(sign * uA_vent, 0) exports gas mass
    //   dmG = dt * rhoG * (1-alpha) * u_out
    // from the vent-adjacent cell's gasMass_ and liquid holdup
    //   dalpha = dt * alpha * u_out / dx,
    // both clamped at their bounds; alpha==0 leaves only gas relief and the
    // gas density drops as the mass leaves a fixed cell volume. False
    // (default) leaves the report-only / momentum-writeback arms bit for bit.
    bool reliefWriteBack = false;
};

/// 5.454 (J6): the per-cell anchor of the barotropic acoustic law the
/// finite-amplitude arm uses (the constants are taken once, from the mean
/// state of the first acoustic step - the layer rides the mean, it does not
/// re-solve it). Derivation, per unit MASS of mixture with fixed phase masses
/// (a parcel), volumes additive:
///   v(p) = x / rhoL(p) + (1 - x) gasR T / p,   v = 1 / rho
/// with x the LIQUID mass fraction. Linearising the liquid around the anchor
/// (rhoL(p) = rhoL0 (1 + (p - pbar)/(rhoL0 aL^2))) makes the specific volume
///   v(p) = E - C1 p + C2 / p
/// with   C1 = x / (rhoL0^2 aL^2)   (0 for an incompressible liquid: the
///        kernel invents no liquid EOS)   and   C2 = (1 - x) gasR T.
/// That is a quadratic in p, so the closure inverts in CLOSED FORM:
///   C1 p^2 + (1/rho - E) p - C2 = 0
///   p(rho) = [ (E - 1/rho) + sqrt((E - 1/rho)^2 + 4 C1 C2) ] / (2 C1),
///   p(rho) = C2 / (1/rho - E)                        when C1 = 0,
/// and the live wave speed follows from the same law,
///   c^2 = dp/drho = p^2 / ( rho^2 (C1 p^2 + C2) ).
/// CONSISTENCY, and this is the anchor that makes the arm honest: evaluated at
/// the anchor density, c^2 = 1 / ( rho_bar^2 (C1 + C2 / p_bar^2) ), which is
/// algebraically identical to the Wood homogeneous-mixture compliance the
/// LINEAR arm uses, 1/(rho a^2) = alpha/(rhoL aL^2) + alphaG/(rhoG gasR T)
/// (A. B. Wood, "A Textbook of Sound", 1930), because x = alpha rhoL / rho_bar
/// and (1 - x) gasR T = alphaG p_bar / rho_bar. A pure-gas cell (x = 0, C1 = 0)
/// degenerates to p = gasR T rho with c = sqrt(gasR T): the density law is
/// linear there and the only nonlinearity left is the advective transport,
/// which is exactly the finite-amplitude behaviour the linear layer drops.
struct TwoFluidAcousticBaro
{
    double C1 = 0;   // 1/(rho_L^2 aL^2) per unit liquid mass fraction, s^2/m^4
    double C2 = 0;   // (1 - x) gasR T, m^5/(kg s^2) - the gas compliance term
    double E = 0;    // so the specific volume is v(p) = E - C1 p + C2 / p
    double pbar = 0; // anchor mean pressure, Pa (the p' = 0 baseline)
    double rho0 = 0; // anchor mean mixture density, kg/m3 (the vent ghost)
    double a0 = 0;   // anchor small-signal speed: the linear arm's a, m/s
};


/// 5.229 (H1b): six-equation distributed phase momentum. The lumped single
/// mixture velocity row is replaced by one momentum row PER PHASE per cell
/// (the two-fluid six-equation model reduced to pressure + friction LAGGED
/// at the old state and the dynamic closure's interfacialDrag K = C|uG-uL|
/// semi-implicit through the origin secant, the same pricing the dynamic
/// closure slip row already uses). The phase rows drive on the cell's OWN
/// EOS pressure gradient (needs the gas EOS), so the mixture velocity is no
/// longer solved lumped: it is the arc-weighted mass-weighted average of the
/// phase velocities. With acoustics{} also declared, writeBack true lets the
/// linear acoustic face velocity superpose onto BOTH phase velocities after
/// each acoustic step (two-way coupling: the mean state feeds the acoustic
/// wave speed, the wave feeds back the phase momenta). Undeclared, the
/// whole path is byte-identical to the lumped row.
struct TwoFluidSixEquation
{
    bool writeBack = false; // superpose the acoustic face velocity onto the
                            // phase momenta after each acousticsStep
                            // (needs acoustics{} enabled)
    bool hasU0 = false;     // a phase-velocity initial condition was declared
    double uG0 = 0;         // m/s, initial gas velocity (with hasU0)
    double uL0 = 0;         // m/s, initial liquid velocity (with hasU0)
    /// 5.433 (T35 increment B): after the explicit warm-up step, correct the
    /// step to the fully-implicit [uG, uL, alpha, gasMass] block-tridiagonal
    /// Newton (assembleImplicitPV) - the main pressure-velocity coupling the
    /// lagged cellPressure() closed form never had. Undeclared (false), the
    /// explicit path is byte-identical.
    bool implicitPV = false;
    double newtonTol = 1e-8;     // scaled |dX| Newton stopping tolerance
    int newtonMaxIter = 15;      // Newton iteration cap (then a loud refusal)
    /// J1 (5.449): the full pressure-velocity SADDLE POINT. With implicitPV the
    /// momentum rows drive on the LAGGED old-time pressure; saddlePoint prices
    /// dpdx from the LIVE iterate p(alpha, gasMass) and adds the exact
    /// pressure-derivative columns ddpdx/dalpha, ddpdx/dmG to the momentum
    /// rows, so the acoustic stiffness dt*c/dx enters the Newton system and
    /// the acoustic CFL bound is lifted (the lagged variant's measured coarse
    /// dt divergence was the inconsistent Jacobian: new-p residual, no
    /// pressure columns). Needs implicitPV; the wall/drag secants and the
    /// flux/upwind branches stay frozen at the old time level. Undeclared
    /// (false), the lagged implicit path is byte-identical. On the
    /// fullyCoupled arm the live pressure columns are always present, so
    /// true is accepted as a redundant no-op (5.690).
    bool saddlePoint = false;
    /// 5.485 (LIVECL): complete the implicit two-fluid Newton by pricing the
    /// wall friction (both phases) and the interfacial drag at the LIVE
    /// iterate X and carrying their exact Jacobian columns (dw/duG, dw/duL,
    /// dw/dalpha, dw/dmG) into the block-tridiagonal system; the fan
    /// (holdup flux branch, face slip, upwind side) still stays frozen at the
    /// old time level. Needs implicitPV. Undeclared (false), every existing
    /// implicitPV / saddlePoint deck is byte-identical.
    bool liveClosures = false;
    /// 5.522 (SIXEQCONV): phase-velocity self-advection in the explicit
    /// six-equation momentum rows. Each phase's row gains the upwind
    /// conservative flux gradient of u^2/2, (F_R - F_L)/dx with
    /// F = u_donor^2 / 2 and the donor chosen by the sign of the face-mean
    /// velocity (zero-gradient end ghosts), so the acceleration carries
    /// -u du/dx alongside the pressure gradient, gravity, wall friction and
    /// interfacial drag. Both the explicit arm and the implicit block-Newton
    /// rows assemble the same flux law (5.523: the implicit rows freeze the
    /// donor branch at the old iterate and carry the exact neighbour velocity
    /// columns). Undeclared (false), the momentum rows stay byte-identical.
    bool convection = false;
    /// 5.543 (P0-1): MUSCL/TVD reconstruction of the explicit six-equation
    /// holdup faces and phase-velocity self-advection (second-order in smooth
    /// regions, first-order at extrema/shocks):
    ///   0 none (default; donor/Godunov first-order, all paths bit-identical)
    ///   1 minmod, 2 vanLeer, 3 MC, 4 superbee (same phi(r) forms as the 3D
    ///     reconstruction in src/3d/src/discrete/reconstruction.cpp).
    /// Applied to the interior holdup faces in transportStep and, when
    /// convection true, to the phase-velocity u^2/2 flux in
    /// sixEquationMomentumSolve. 5.544 (P0-1) extends the same limited slopes
    /// to the implicitPV block-Newton arm: the reconstructed faces enter its
    /// Lax-Friedrichs holdup flux (clamped to [0,1]) and its upwind u^2/2
    /// convection flux, with the slopes taken from the lagged coefficient
    /// state Xc = Xold (the same old-time lag as every upwind/LF branch of
    /// that scheme; the slopes enter as constant offsets so the Jacobian stays
    /// exact). 0 stays bit-identical.
    int limiter = 0;
    /// 5.545 (INTERMOM, P0-1): the cross-phase momentum flux of the
    /// interphase mass transfer (donor-velocity exchange). With
    /// `sixEquation{ interphaseMomentum true; }` and a massTransfer{} block
    /// the transferred mass carries the donor phase's momentum:
    ///   evaporation (Gamma > 0) moves liquid momentum into the gas at uL,
    ///   condensation (Gamma < 0) moves gas momentum into the liquid at uG,
    /// gas row -dt Gamma u_donor, liquid row +dt Gamma u_donor (equal and
    /// opposite, so the mixture momentum is untouched and only the phase
    /// split responds). Works on both six-equation momentum arms:
    ///   explicit arm (sixEquationMomentumSolve): old-time Gamma and donor
    ///     velocity enter the 2x2 phase solve (bG += Gamma uD, bL -= Gamma uD);
    ///   implicitPV arm (assembleImplicitPV): Gamma at the Newton iterate
    ///     with exact alpha/mG columns and the frozen donor branch - the
    ///     same exchange as massTransfer momentum true (declaring both is
    ///     refused so the source is never priced twice).
    /// Needs massTransfer{}; with implicitPV also needs massTransfer
    /// implicit true. Undeclared (false), every existing path is
    /// byte-identical.
    bool interphaseMomentum = false;
    /// 5.548 (FULLCPL, P0-1): the fully-coupled block Newton. One block-
    /// tridiagonal Newton over [uG, uL, alpha, gasMass, T] per cell: the
    /// energy row (the single-temperature section equation thermalStep
    /// assembles - conservative receive-capacity phase enthalpy advection on
    /// the step's own face fluxes, wall exchange, latent heat of the
    /// interphase transfer) enters the SAME residual/Jacobian as the two
    /// phase-momentum rows and the holdup/gas-mass transport, the EOS
    /// pressure is the LIVE ideal gas law p = mG gasR T / (ag dx) with its
    /// exact dp/dalpha, dp/dmG and dp/dT columns carried into both momentum
    /// rows (through the same face-gradient stencil as saddlePoint), and the
    /// mass-transfer source Gamma (with its exact alpha/mG columns and the
    /// latent-heat term L Gamma area) is priced at the Newton iterate. The
    /// temperature therefore feeds back on the pressure gradient inside the
    /// solve, and the transfer's latent heat feeds back on the temperature,
    /// instead of thermalStep running a lagged split solve afterwards (that
    /// split step is skipped for the deck when fullyCoupled is on).
    /// Needs implicitPV true and thermal{} enabled (single-temperature
    /// thermal block; phaseThermal{}, formation{}, hydrate/wax/freezeout
    /// latent-heat blocks and coupledFlash remain refused loudly; blackOil
    /// pressure closure is accepted since 5.694 and compositional fluidZones
    /// without coupledFlash true since 5.693). htc{} is accepted since 5.692
    /// (film coefficient refreshed from the post-transport state and held as
    /// the wall secant), saddlePoint is a redundant no-op (5.690) and
    /// massTransfer implicit false is priced with tauEff=tau+dt (5.691).
    /// Undeclared (false) every existing path is byte-identical.
    bool fullyCoupled = false;
};

struct TwoFluidPigEvent
{
    double t = 0;           // s, event time (ARRIVE)
    int kind = 0;           // 1 ARRIVE
    double x = 0;           // m, position at the event (endX)
    double v = 0;           // m/s, the velocity that carried it to endX
    double holdupFront = 0; // m, front volume released at arrival
    double outVol = 0;      // m, cumulative released volume at the event
};

/// Terrain-induced slugging, increment 1 (D6): the low-point pooling map and
/// its spill-fill initiation criterion. Like slug{} this is a statistics
/// layer over the holdup the transport already solves and the elevation the
/// chain already carries -- it adds no physics. A dip is a local minimum of
/// the chain's elevation polyline (a face lower than both neighbours); its
/// basin runs uphill on both sides to the nearest crest (or the chain end).
/// The pool spills when its liquid inventory reaches the geometric volume
/// the basin holds below the LOWER bounding crest -- the spill level. That
/// volume is pure geometry: each basin cell contributes the arc fraction
/// whose elevation lies below the spill level, so the capacity is the pipe
/// length submerged at the spill free surface, per unit bore area. The
/// initiation criterion is therefore volume conservation plus hydrostatics,
/// not a transcribed correlation: fill = inventory / capacity >= 1 means the
/// dip has filled to its spill point and any further liquid arrival must
/// leave over the crest as a slug. `head` is the hydrostatic lift rhoL g
/// depth a slug must overcome, depth being the dip bottom below the spill
/// level. minDepth filters out dips shallower than a chosen vertical drop.
struct TwoFluidTerrain
{
    double minDepth = 0; // m, smallest dip depth (spill level - bottom) reported
    /// D6 increment 2: kinematic velocity (m/s) of a captured terrain slug.
    /// 0 (default) keeps increment 1's read-only pooling map; > 0 enables the
    /// sealed capture / travel / discharge cycle (terrainSlugStep).
    double slugVelocity = 0;
    /// G2: gas-cap feedback on the travel velocity. With dynamicUs the lump
    /// no longer crawls at the constant slugVelocity: the gas pocket behind
    /// it pushes at a DECLARED cap pressure that relaxes towards the EOS
    /// pressure of the cell at the slug rear with time constant gasCapTime,
    /// and the travel velocity is the energy-balance ejection value
    ///   u_s = sqrt(2 max(p_cap - p_front, 0) / rhoL)
    /// where p_front is the downstream cell's EOS pressure plus the
    /// hydrostatic head rhoL g (z(front) - z(dip)) the front must still lift
    /// the column over the terrain ahead. The slug therefore accelerates on
    /// a high cap, decelerates climbing the rise (p_front grows with the
    /// elevation) and the cycle period becomes terrain-dependent -- the
    /// qualitative signature of severe slugging. Requires the EOS (gasR).
    /// maxSlugVelocity (optional) clamps the ejection value; the declared
    /// slugVelocity keeps its gate role (0 = no cycle at all).
    bool dynamicUs = false;
    double gasCapTime = 0;       // s, cap-pressure relaxation time (> 0)
    double maxSlugVelocity = 0;  // m/s optional clamp (0 = none)
    /// 5.455 (J7) `migrate`: the migration-velocity LAW of a captured slug.
    ///   absent / `kinematic` -- the declared constant `slugVelocity` (5.92),
    ///     which is what every existing case gets, byte for byte;
    ///   `mechanistic` -- the slug-body velocity of Per (1997) / Torres et al.
    ///     TNS-v2, u_s = C0 u_M + u_j, where u_M is the arc-length-weighted
    ///     MIXTURE velocity under the slug body, C0 the declared `driftC0`
    ///     (customary 1.2), and u_j the buoyancy drift
    ///       u_j = driftCo sqrt(g (rhoL - rhoG) D / rhoL) * sin(theta) * x_v,
    ///     driftCo default 0.35 (Drexler-Kordyban long-bubble rise), theta the
    ///     local inclination at the slug front (`driftAngle full` substitutes
    ///     sin(theta) := 1, the Dranfield-Topper horizontal value, rather than
    ///     the kernel claiming to know which regime a given case is in), and
    ///     x_v the Williams (1994) viscosity correction
    ///       x_v = 1 - 0.0042 (mu_eff/mu_w - 1)  for mu_eff > mu_w = 1 mPa s,
    ///       mu_eff = min(mu_L, mu_c),  mu_c = 5.86e-4 (sigma/sigma_w)^-1.034,
    ///     sigma DECLARED (`sigma`, Pa/m, sigma_w = 7.5 mN/m): undeclared, no
    ///     viscosity clamp is applied and the correction uses mu_L itself, so
    ///     declaring a sigma large enough to clamp mu_eff below mu_w switches
    ///     the retardation off entirely (it is a statement about a liquid
    ///     THICKER than water, applied to the clamped value).
    /// rhoG is the slug rear cell's own gas density, D the bore. The result is
    /// still capped by `maxSlugVelocity`. Declaring this together with
    /// `dynamicUs` is a refusal -- both are velocity laws.
    int migrate = 0; // 0 kinematic, 1 mechanistic
    double driftC0 = 1.2; // 5.455: distribution coefficient of `mechanistic`
    double driftCo = 0.35; // 5.455: drift coefficient of `mechanistic`
    bool driftFull = false; // 5.455 `driftAngle full`: sin(theta) := 1
    double sigma = 0; // 5.455: declared surface tension (Pa/m) for mu_c
    /// 5.455 (J7) `exchange`: a travelling slug no longer carries a frozen
    /// volume. At the FRONT it sweeps the film it overtakes -- a kinematically
    /// exact budget, since a body moving at u_s past liquid of area fraction
    /// alpha moving at u_L takes in (u_s - u_L) alpha per unit time, and never
    /// more than that cell holds; at the REAR it leaves film behind at a
    /// DECLARED first-order rate, `depositRate` (1/s) times its own inventory.
    /// The kernel carries no deposition correlation, so it does not invent one:
    /// the rate is an input, the exchange bookkeeping is the mechanism. Both
    /// legs move liquid only (gasMass_ untouched), and because every metre a
    /// lump gains is subtracted from a cell and every metre it loses is added
    /// to one, sum(alpha dx) + sum(active volume) is an exact invariant.
    bool exchange = false;
    double depositRate = 0; // 5.455: required > 0 when `exchange` is declared
    /// 5.455: the film the front is NOT allowed to sweep through (area
    /// fraction, default 0 = it may draw the cell clean). The purge wave of
    /// 5.162 already carries this concept as `alphaResidual`; here it keeps a
    /// swept cell able to carry liquid for the transport solver instead of
    /// leaving a dry hole in front of the lump.
    double filmFloor = 0;
};

struct TwoFluidTerrainDip
{
    double position = 0;    // m along the chain, arc of the dip face
    double depth = 0;       // m, spill level minus dip bottom (vertical)
    double basinLength = 0; // m, arc length of the basin (crest to crest)
    double inventory = 0;   // liquid per m2 of bore in the basin, sum alpha dx
    double capacity = 0;    // m, basin arc submerged below the spill level
    double fill = 0;        // inventory / capacity (>= 1 = spill point reached)
    double head = 0;        // Pa, rhoL g depth: the hydrostatic lift of a slug
    bool slugReady = false; // fill >= 1
    int dipFace = 0;        // face index of the dip (cell starting at the dip)
    int basinStart = 0;     // first basin cell (upstream crest, else 0)
    int basinEnd = 0;       // one past the last basin cell (downstream crest, else n)
};

/// D6 increment 2: a captured terrain slug, a lumped liquid volume (per m2 of
/// bore) that travels downstream at the declared kinematic velocity. On
/// capture the basin is drawn down to its spill capacity and the excess becomes
/// this lump; on reaching the outlet the lump is discharged into the downstream
/// reach's available holdup capacity (1 - alpha) dx, so alpha stays in [0, 1]
/// and the sealed total liquid sum(alpha dx) + sum(active volume) is conserved
/// exactly. This is a reduced kinematic cycle (constant travel velocity, no
/// shedding, no gas-pressure feedback): volume conservation + kinematics, not a
/// transcribed correlation.
struct TwoFluidTerrainSlug
{
    double front = 0;        // m along the chain, arc of the slug front
    double volume = 0;       // liquid per m2 of bore carried by the lump
    bool active = false;     // a lump is in flight
    double capturedFrom = 0; // basin inventory at the capture instant (diagnostic)
    double velocity = 0;     // m/s, current travel velocity (dynamicUs; the
                             // constant slugVelocity when undeclared)
    double capPressure = 0;  // Pa, gas-cap pressure behind the lump
                             // (dynamicUs; 0 when undeclared)
    double calcFront = 0;    // m, the front POSITION the reported velocity was
                             // computed AT (dynamicUs; 0 = the branch has not
                             // run this step, e.g. the capture frame). The
                             // reported "front" is the post-travel value, so
                             // independent checkers re-derive the ejection
                             // relation from this one to land on the same
                             // cell / elevation the kernel sampled.
    // 5.455 (J7), mechanistic `migrate` + `exchange` only; all zero otherwise.
    double advective = 0; // m/s, the C0 u_M term actually used this step
    double drift = 0;     // m/s, the u_j term actually used this step
    double xViscosity = 0; // -, the Williams viscosity correction applied
    double picked = 0;    // m of bore swept into the body during this step
    double deposited = 0; // m of bore left behind as film during this step
    double sweepAlpha = 0; // -, the area fraction the front found when it swept
    double sweepVelocity = 0; // m/s, the liquid phase velocity it swept past
                              // (both are the PRE-exchange values the law was
                              // evaluated on, so a checker re-derives
                              // pick = max(0, (us - sweepVelocity) *
                              // sweepAlpha) * dt without duplicating the
                              // closure's own flux formula, and closes the loop
                              // against the reported cell rows)
    double pickSum = 0;   // m, cumulative pickup over the lump's life
    double depSum = 0;    // m, cumulative deposition over the lump's life
};

/// Gas-hydrate kinetics (see the class documentation above). The equilibrium
/// curve ln(p[Pa]) = curveA + curveB / T_eq is the first-order Clausius
/// form of the dissociation line; the defaults anchor roughly on methane
/// hydrate (T_eq ~ 295 K at 3 MPa). gasContent is the stoichiometric gas
/// mass per m3 of hydrate (CH4 x 5.75 H2O ~ 122 kg/m3) and latentHeat the
/// formation heat release per m3 (~ 4.2e8 J/m3).
struct TwoFluidHydrate
{
    double curveA = 35.2;            // ln(p[Pa]) = curveA + curveB / T_eq
    double curveB = -5684.0;         // K (negative: p up -> T_eq up)
    double growthRate = 0.01;        // 1/(s K), first order in free water
    double dissociationRate = 0.01;  // 1/(s K), first order in h
    double gasContent = 122.0;       // kg gas consumed per m3 hydrate
    double latentHeat = 4.2e8;       // J released per m3 hydrate formed
    double initial = 0;              // initial hydrate fraction of the slurry
};

/// Wax precipitation / dissolution (5.96, D2 increment 1). A single
/// precipitating wax component obeys the ideal-solution van't Hoff solid-liquid
/// equilibrium x_sat(T) = exp[-(dHf/R)(1/T - 1/Tf)]. The declared mole fraction
/// z is the wax content of the liquid; supersaturation z > x_sat(T) drives
/// first-order precipitation at growthRate, undersaturation drives dissolution
/// at dissolutionRate. The precipitated (solid) wax volume fraction rides the
/// liquid as a deposited fraction; dissolution returns it to the liquid. The
/// latent heat of fusion is released into the section energy equation.
///
/// This increment is LOCAL: the deposited wax is wall-bound and is NOT
/// convected with the liquid, and the dissolved wax is a per-cell store rather
/// than a transported component. Wax transport, deposition changing the bore,
/// asphaltenes and scale are named boundaries of later increments.
struct TwoFluidWax
{
    double meltingTemperature = 323.75; // K, pure-wax Tf (n-C24H50: NIST)
    double fusionEnthalpy = 54890;      // J/mol, dHf (n-C24H50: NIST/Domalski)
    double waxFraction = 0;             // z, wax mole fraction of the liquid
    double growthRate = 0;              // 1/s, precipitation rate at full drive
    double dissolutionRate = 0;         // 1/s, dissolution rate at full drive
    double latentHeat = 0;              // J/m3 of wax precipitated (release)
    double initial = 0;                 // initial deposited wax volume fraction
    // 5.98 (D2 increment 3): thin-layer hydraulic feedback. feedback=no keeps
    // the bore and wall roughness exactly as declared (bit-for-bit old path).
    // feedback=yes replaces the wall-shear diameter per cell by
    //   d_eff = D sqrt(1 - w)      (deposit occupies fraction w of the bore
    //                              area; D sqrt(1-w) is the exact remaining
    //                              circular diameter)
    // and exposes the deposit's own roughness to the wall law. area(), the
    // transport face areas and the thermal area stay at D: the thin-layer
    // approximation keeps area change second order while the wall shear (and
    // the yield threshold) feel the deposit at first order.
    bool feedback = false;
    double depositRoughness = 0;        // m, absolute roughness of the exposed
                                        // deposit (relative = rough/d_eff)
    // Coutinho activity-coefficient solubility (regular solution /
    // Scatchard-Hildebrand, cf::pvt::coutinhoWaxSaturationMoleFraction).
    // activity=no keeps the ideal van't Hoff saturation bit for bit.
    // activity=yes replaces x_sat by x_sat / gamma_wax with
    //   ln gamma_wax = vWax (deltaWax - deltaOil)^2 / (R T) >= 0,
    // so the equilibrium solubility drops AT OR BELOW the ideal value and
    // more wax precipitates at the same T. All three parameters are SI:
    // deltaWax / deltaOil in Pa^0.5 (a declared 16.3 MPa^0.5 enters as
    // 1.63e4), vWax in m3/mol. With activity=yes all three are mandatory
    // and strictly positive (the parser refuses the incomplete set).
    bool activity = false;
    double deltaWax = 0;                // Pa^0.5, wax Hildebrand parameter
    double deltaOil = 0;                // Pa^0.5, oil Hildebrand parameter
    double vWax = 0;                    // m3/mol, wax liquid molar volume
};

/// 5.474 (F3): GENERIC FREEZEOUT / ICE precipitation primitive. The wax{}
/// block (5.96-5.98) hard-wires one species' NIST constants (n-C24H50) and
/// its activity arm; a `freezeout{}` block generalises the SAME three stages
/// to any declared species - ice (water), a hydrate-former, a wax cut - by
/// making the thermodynamic constants case inputs:
///   1. SOLUBILITY: van't Hoff ideal-solution solid-liquid equilibrium
///          x_sat(T) = exp[-(dHf/R)(1/T - 1/Tf)]
///      with declared meltingTemperature Tf (K) and fusionEnthalpy dHf
///      (J/mol). Defaults are water ice, Tf = 273.15 K and dHf = 6007 J/mol
///      (NIST Chemistry WebBook: ice fusion enthalpy ~6.01 kJ/mol at 0 C;
///      CRC Handbook 97th ed. gives 6.008 kJ/mol - both public).
///   2. SUPERSATURATION: the bulk dissolved fraction z is compared with the
///      equilibrium solubility; the reported supersaturation ratio is
///          S = z / x_sat(T)          (S > 1 supersaturated, < 1 undersat.)
///      and the equilibrium solid fraction is
///          w_eq = max(0, z - x_sat(T)).
///   3. DEPOSITION: first-order relaxation dw/dt = -k(w - w_eq), with
///      growthRate for precipitation and dissolutionRate otherwise, implicit
///      Euler w_new = (w/dt + k w_eq)/(1/dt + k), clamped to [0, z] - the
///      waxStep (5.96) recursion verbatim. Precipitation releases latentHeat
///      (J/m3) into thermalStep; feedback yes switches the wall-shear bore to
///      d_eff = D sqrt(1 - w_total) exactly as wax{ feedback yes; } (5.98).
/// The block is opt-in and independent of wax{} / asphaltene{} / scale{};
/// boundaries (recorded, not faked): single declared species, no activity
/// coefficient arm, no solid transport, no pressure dependence of x_sat.
struct TwoFluidFreezeout
{
    double meltingTemperature = 273.15; // K, Tf (default water ice: NIST)
    double fusionEnthalpy = 6007.0;     // J/mol, dHf (water ice: NIST/CRC)
    double dissolvedFraction = 0;       // z, bulk dissolved fraction [0,1]
    double growthRate = 0;              // 1/s, precipitation rate (>= 0)
    double dissolutionRate = 0;         // 1/s, dissolution rate (>= 0)
    double latentHeat = 0;              // J/m3 of solid precipitated
    double initial = 0;                 // initial solid fraction, [0, z]
    bool feedback = false;              // d_eff = D sqrt(1 - w_total)
    double depositRoughness = 0;        // m, exposed deposit roughness
};

/// 5.99 (D2 increment 4): asphaltene deposition driven by the DECLARED
/// asphaltene-onset pressure AOP. The onset pressure is an experimental
/// quantity of the declared fluid system (measured, e.g. by NIR / HPM) - the
/// kernel does not carry an AOP correlation, exactly as it does not carry a
/// kij or parachor table. Where the local cell-centre hydraulic pressure
/// p (nodePressure profile) sits below the onset, the equilibrium deposit is
/// the declared maximum fraction z_a (onsetWidth > 0 softens the step into a
/// linear ramp over (pAOP - p)/onsetWidth); above it the asphaltene is fully
/// soluble. First-order relaxation dw/dt = -k(w - w_eq) with implicit Euler,
/// identical structure to waxStep. The deposit is wall-bound LOCAL: it is
/// not convected and does not mix at junctions (transport is future work).
/// No latent heat: the energy equation is untouched.
struct TwoFluidAsphaltene
{
    double onsetPressure = 0;      // Pa, declared AOP of the fluid system
    double onsetWidth = 0;         // Pa, 0 = sharp onset step
    double asphalteneFraction = 0; // z_a, depositable volume fraction
    double growthRate = 0;         // 1/s, deposition rate below onset
    double dissolutionRate = 0;    // 1/s, redissolution rate above onset
    double initial = 0;            // initial deposited volume fraction
};

/// 5.99 (D2 increment 4): CaCO3 scale deposition driven by the saturation
/// ratio Omega = IAP / Ksp of the declared brine chemistry. The ion
/// activities [Ca2+] and [CO3 2-] and the solubility product are DECLARED
/// case inputs; the default Ksp cites calcite at 25 C, log Ksp = -8.480
/// (+/- 0.020) (Plummer & Busenberg 1982, USGS; the same -8.48 appears in
/// the geochemistry literature at large). SI = log10(Omega) is the standard
/// saturation index. Omega > 1 is supersaturated (scale deposits), Omega < 1
/// undersaturated (dissolution). The deposited fraction relaxes toward
///   s_eq = z_s * clamp(Omega - 1, 0, 1)
/// - a declared linear-yield model over Omega in [1, 2], since the deposit
/// fraction is a pipeline-geometry quantity, not a thermodynamic one; only
/// the DRIVE (Omega vs 1) is the verified physics. Same implicit-Euler
/// relaxation as waxStep, wall-bound local, no latent heat.
struct TwoFluidScale
{
    double calciumActivity = 0;    // declared a(Ca2+), mol/L scale
    double carbonateActivity = 0;  // declared a(CO3 2-), mol/L scale
    double solubilityProduct = 3.311e-9; // calcite 25 C: 10^-8.48
    double scaleFraction = 0;      // z_s, depositable volume fraction
    double growthRate = 0;         // 1/s, precipitation rate at full drive
    double dissolutionRate = 0;    // 1/s, dissolution rate
    double initial = 0;            // initial deposited volume fraction

    // 5.515 (CALCITEKIN): opt-in kinetic scale model. model 0 is the 5.99
    // declared-Omega relaxation above (bit-for-bit, default); model 1
    // replaces the relaxation with the Plummer-Wigley-Parkhurst (1978)
    // calcite rate law and the Plummer & Busenberg (1982) Ksp(T):
    //   k1 = 10^(0.198 - 444/T_K)
    //   k2 = 10^(2.84 - 2177/T_K)
    //   k3 = T <= 298.15 K ? 10^(-5.86 - 317/T_K)
    //                        : 10^(-1.1 - 1737/T_K)      [mmol cm^-2 s^-1]
    //   r_f = k1 a_H+ + k2 a_CO2 + k3 a_H2O            [mmol cm^-2 s^-1]
    //   SI  = log10(a_Ca2+ a_CO3 2- / Ksp(T))
    //   log10 Ksp(T) = -171.9065 - 0.077993 T + 2839.319/T
    //                  + 71.595 log10 T                  (T in K, 0-90 C)
    //   net = r_f * (1 - 10^((2/3) SI))  [mmol cm^-2 s^-1, + = dissolution]
    // The net surface flux is priced on the full wall area of the cell
    // (A = pi D dx * areaFactor, cell volume pi D^2 dx / 4) and turned into
    // deposit volume fraction with the declared molar volume Vm:
    //   ds/dt = -40 * areaFactor * Vm * net / D     [1/s]
    // (the 40 folds 1e-3 mmol->mol and 1e4 cm^-2->m^-2 times the 4/(pi D^2)).
    // Explicit Euler with the [0, z_s] clamp. The brine is HELD FIXED at its
    // declared pH/activities (infinite reservoir: no ion depletion, no
    // speciation, no pH buffering), the wall is uniformly reactive scaled by
    // areaFactor, and the deposit stays wall-bound local with no transport or
    // detachment (the 5.99 boundaries). PWP (1978) measured 5-60 C, so model 1
    // rejects temperatures outside [278.15, 333.15] K; the k3 branch switches
    // at exactly 25 C as in PHREEQC (0.58 % step). The default molarVolume is
    // calcite 36.93 cm^3/mol (M 100.09 g/mol / rho 2.71 g/cm^3). In model 1
    // solubilityProduct, growthRate and dissolutionRate are unused and a
    // declaration of them is refused; pH, co2Activity and a positive
    // scaleFraction are required.
    int model = 0;                 // 0 = 5.99 relaxation, 1 = PWP kinetics
    double pH = 7;                 // -log10(a_H+) (model 1)
    double co2Activity = 0;        // declared a(CO2 aq) (model 1)
    double waterActivity = 1;      // declared a(H2O) (model 1)
    double areaFactor = 1;         // wall-area multiplier (model 1)
    double molarVolume = 3.693e-5; // m^3/mol, calcite (model 1)
};

/// Film-droplet split of the liquid (annular flow, transport level only:
/// the closure, momentum and mixture properties stay untouched - the
/// droplet fraction rides the gas but does not feed back yet). E_eq is the
/// equilibrium entrained fraction the per-cell droplet fraction relaxes
/// towards: a linear ramp of the closure gas velocity between vCrit (no
/// entrainment below) and vCrit + vRef (full entrainment above), relaxed at
/// the exchange time constant relaxTime.
struct TwoFluidEntrainment
{
    double vCrit = 0;      // m/s, gas velocity where entrainment starts
    double vRef = 1;       // m/s, ramp width to full entrainment
    double relaxTime = 0;  // s, film <-> droplet exchange time constant
    double initial = 0;    // initial droplet fraction of the liquid
    // 5.564 (ENTRAINWAVE): opt-in equilibrium droplet fraction law.
    //   0 = linear (default, byte-identical to the pre-5.564 path):
    //       E_eq = clamp((vG - vCrit)/vRef, 0, 1);
    //   1 = ishiiMishima (Ishii & Mishima 1989; Holowach et al. 2002):
    //       E_eq = tanh(7.25e-7 We^1.25 Re_L^0.25),
    //       We = rhoG jG^2 D / sigma,  Re_L = rhoL jL D / muL,
    //       jG = (1-alpha) vG, jL = liquidFlux(alpha, s);
    //       with optional Kelvin-Helmholtz wave-inception gate
    //       (waveInception yes): E_eq = 0 unless the phase relative speed
    //       |vG - vL| exceeds the inviscid KH inception speed
    //       U_KH = (4 g sigma (rhoL - rhoG) / rhoG^2)^{1/4}
    //       (minimised dispersion of two semi-infinite layers, sigma k +
    //       g drho/k; deep-liquid limit rhoL >> rhoG).
    int law = 0;
    double surfaceTension = 0; // N/m, sigma (law ishiiMishima)
    bool waveInception = false; // KH gate (law ishiiMishima)
};

/// Emulsion mixing viscosity of the liquid (see the class documentation):
/// the water cut the transport already carries decides how far the declared
/// oil viscosity muL is priced up. model 0 = no law (the wall keeps its
/// Newtonian muL verbatim), 1 = brinkman, 2 = richardson. muWater is the
/// dispersed water's own viscosity (only richardson reads it; it is still
/// required so the declaration says what the emulsion is made of).
/// 5.531 (EMULRHEO): opt-in full emulsion constitutive closure on top of the
/// Krieger-Dougherty mixing viscosity: a percolating yield stress, a Maxwell
/// viscoelastic wall stress and a temperature-driven solid precipitation
/// kinetic. Every coefficient is a DECLARED key (the kernel carries no curve
/// fit table), the block is optional and absent/false leaves the 5.526 path
/// byte-identical.
///
///  * Yield: per-cell emulsion yield stress
///        tau_y = yieldStress * ((phi_eff - yieldThreshold) /
///                               (phi_max - yieldThreshold)) ^ yieldExponent
///    for phi_eff > yieldThreshold, 0 below; phi_eff is the dispersed liquid
///    fraction of the 5.526 law plus the precipitated solids fraction, and
///    phi_max is the declared packingLimit. It adds a * alpha to the liquid
///    wall stress (and to the static hold threshold), same convention as
///    5.77's fluid yieldStress.
///  * Viscoelastic: a Maxwell element carried as a per-section elastic stress
///    state tau_e (Pa). The wall friction freezes tau_e at the step start
///    (operator split, same lag convention as the other riders) and adds
///    alpha * tau_e to the wall stress; after the step the state updates by
///    implicit Euler on d tau_e/dt = G gamma - tau_e / lambda with the
///    section wall rate gamma = 8 |vM| / d:
///        tau_e_new = (tau_e_old + G gamma_new dt) / (1 + dt / lambda).
///    At steady shear it reproduces the Maxwell extra viscosity G lambda.
///  * Solids: precipitated solid volume fraction of the liquid s_i, an
///    implicit-Euler first-order relaxation toward a linear solubility
///    curve of the section temperature:
///        s_eq(T) = clamp(solidSlope (solidOnset - T), 0, solidCap)
///        s_new = (s_old + dt solidRate s_eq(T_new)) / (1 + dt solidRate)
///    s adds to phi_eff in both the Krieger-Dougherty viscosity and the
///    yield stress; a cell that reaches packingLimit is a loud cfFatal.
///    Requires a thermal{} block (it prices the section temperature).
struct TwoFluidEmulsionRheology
{
    bool on = false;          // false = absent or `enable false`
    // yield sub-model (all three keys together when any is declared)
    double yieldStress = 0;   // Pa, yield scale at packingLimit
    double yieldThreshold = 0;// phi_0, percolation threshold [0, phi_max)
    double yieldExponent = 0; // m > 0
    // viscoelastic Maxwell stress
    bool elasticOn = false;
    double elasticModulus = 0; // Pa, G > 0
    double relaxationTime = 0; // s, lambda > 0
    // temperature-driven solid precipitation
    bool solidsOn = false;
    double solidOnset = 0;    // K, zero-solubility temperature
    double solidSlope = 0;    // 1/K, s_eq = slope (onset - T)
    double solidCap = 0;      // max solid volume fraction of the liquid
    double solidRate = 0;     // 1/s, relaxation toward s_eq
    double solidInitial = 0;  // initial solid volume fraction of the liquid
};

struct TwoFluidEmulsion
{
    int model = 0;        // 0 = off, 1 = brinkman, 2 = richardson,
                          // 3 = kriegerDougherty (5.526)
    double muWater = 0;   // Pa s, dispersed-phase viscosity (> 0 when on)
    // 5.526 (EMULINV): opt-in phase inversion / dispersed-phase type switch
    // and the concentrated Krieger-Dougherty law. Without either key the two
    // original laws are bit for bit unchanged.
    //
    // `inversion true` selects the continuous liquid from the transported cell
    // water cut phi: below inversionWaterCut the emulsion is water-in-oil (oil
    // continuous, water droplets, phi_d = phi, mu_c = muOil); at or above it
    // the continuous/dispersed types swap to oil-in-water (water continuous,
    // oil droplets, phi_d = 1 - phi, mu_c = muWater). The threshold is a
    // DECLARED property of the crude/emulsifier system, never a built-in
    // "typical" number; no hysteresis/kinetics is claimed.
    //
    // `model kriegerDougherty` prices mu_e = mu_c (1 - phi_d / phi_max)^(-[eta] phi_max)
    // with BOTH phi_max (`packingLimit`, (0,1]) and [eta] (`intrinsicViscosity`,
    // > 0) declared keys (the formula is Krieger & Dougherty, Trans. Soc. Rheol.
    // 3 (1959) 137-152; also Macosko, Rheology: Principles, Measurements and
    // Applications (1994); Mewis & Wagner, Colloidal Suspension Rheology (2012)).
    // A cell whose dispersed fraction reaches packingLimit is a loud cfFatal,
    // never a clamp or a complex number.
    bool inversion = false;
    double inversionWaterCut = 0.5; // (0, 1), required when inversion is true
    double packingLimit = 0.0;      // phi_max, required by kriegerDougherty
    double intrinsicViscosity = 0.0; // [eta], required by kriegerDougherty
    TwoFluidEmulsionRheology rheology; // 5.531 (EMULRHEO), opt-in
};

/// G10: 1D sand / cuttings transport, a DECLARED reduced model in the
/// spirit of the wax/scale deposits (not a discrete-particle or bed-
/// geometry solver). The liquid carries a suspended sand volume fraction
/// S (transported on the liquid flux with the water-cut upwind rule, inlet
/// composition sandFraction) and the wall holds a static bed fraction B
/// (fraction of the cell's total volume, never transported). Per step the
/// two exchange by a one-sided switch on the mixture velocity:
///   vM < criticalVelocity: settling,  S_new = S / (1 + dt vt/(D/2)),
///                          dB = alpha (S - S_new)
///   vM >= criticalVelocity: erosion,  B_new = B / (1 + dt erodeRate
///                          (vM/uCrit - 1)),  dS = (B - B_new)/alpha
/// (implicit Euler on both sides, so S and B stay non-negative and the
/// cell's total sand volume S alpha + B changes only by transport). With
/// feedback the bed joins the deposit total that shrinks the effective
/// bore (5.98/5.99 thin-layer law: dEff = D sqrt(1 - deposits - B)).
struct TwoFluidSand
{
    double terminalVelocity = 0; // m/s, settling velocity vt (> 0)
    double criticalVelocity = 0; // m/s, deposition/erosion switch uCrit (> 0)
    double erodeRate = 0;        // 1/s, erosion rate coefficient (>= 0)
    double initial = 0;          // initial suspended fraction of the liquid
    double bedInitial = 0;       // initial bed fraction of the cell volume
    bool feedback = false;       // bed shrinks the effective bore
};

/// Thermodynamic hydrate inhibition (Hammerschmidt-style linear depression):
/// T_eq_eff = T_eq(p) - kDepression * c, with c the transported inhibitor
/// mass fraction of the liquid. kDepression is a DECLARED coefficient (K per
/// unit mass fraction) - the kernel carries no inhibitor chemistry table.
struct TwoFluidInhibitor
{
    double kDepression = 0; // K per unit mass fraction, > 0 when on
    double initial = 0;     // initial inhibitor fraction of the liquid
};

/// O4 (5.163): rigorous inhibitor phase equilibrium. The kinetics read the
/// equilibrium line at the water activity aW = 1/(1 + activityK w) of the
/// transported inhibitor instead of the Hammerschmidt offset:
///   T_eq(p, w) = curveB / (ln p + ln aW - curveA).
/// w is the inhibitor fraction on the declared basis (of the liquid mass
/// when basis liquid, of the free water when basis water). activityK is a
/// DECLARED coefficient (dimensionless activity constant) - the kernel
/// carries no inhibitor chemistry table.
struct TwoFluidInhibitorEquilibrium
{
    double activityK = 0;    // activity constant in aW = 1/(1+K w), > 0
    bool basisWater = false; // false: w = c; true: w = c / water cut
};

/// 5.187 (F-class): the transient flow-assurance risk report, the transient
/// counterpart of the steady `riskReport{}` (5.159 / P22). Three channels,
/// all READ-ONLY:
///
///  * EROSION -- the API RP 14E velocity limit Ve = C / sqrt(rho_m), C in the
///    published field-unit convention (ft/s at lb/ft3), priced at every
///    section's own mixture density and read at the worst vm/Ve.
///  * HYDRATE -- the declared Clausius-Clapeyron dissociation temperature
///    (Tref, pRef, dH; the same three numbers 5.127 / 5.159 use) against the
///    section's own temperature, worst subcooling and its K band. This is the
///    NON-BLOCKING hydrate reading: hydrate fraction h is a transported
///    thermodynamic field that enters no hydraulic term (see the class doc:
///    d_eff stays the wax/asphaltene/scale thin-layer law, the liquid
///    viscosity stays the emulsion law, the bore and the holdup stay as
///    declared). Formation that DOES move the hydraulics is the kinetic
///    `hydrate{}` block, whose only charges are the gas mass sink and the
///    latent heat, never a flow-area or viscosity penalty.
///  * CORROSION -- the declared CO2/H2S mole fractions at the highest section
///    pressure against the declared Pa bands, sour at 0.5 psia H2S partial.
///
/// Grammar (one optional pipe-level block):
///   riskReport
///   {
///       erosionC 100;
///       hydrate { Tref 288.15; pRef 3.0e6; dH 60000; }   // optional
///       corrosion { co2 0.05; h2s 0.001;                   // optional
///                   co2Low 1.0e4; co2High 1.0e5; }
///   }
/// The hydrate and corrosion channels need the gas EOS (they price a
/// pressure); a case declaring them without `gasR` is refused loudly. No
/// section of this block is read back by any equation.
struct TwoFluidRiskConfig
{
    bool declared = false;
    double erosionC = 100.0;      // API RP 14E C factor (> 0)
    bool hydrateOn = false;       // the three hydrate keys, all or none
    double hydrateTref = 0;       // K
    double hydratePRef = 0;       // Pa
    double hydrateDH = 0;         // J/mol
    double hydrateLowK = 3.0;     // K bands: NONE < low, LOW < medium, else HIGH
    double hydrateMediumK = 8.0;
    bool corrosionOn = false;     // co2 / h2s declared
    double co2Fraction = 0;       // mole fraction [0,1]
    double h2sFraction = 0;
    double co2LowPa = 1e4;        // CO2 partial-pressure bands (Pa)
    double co2HighPa = 1e5;
};

struct TwoFluidRiskReadout
{
    bool declared = false;
    std::string pipeName;
    // erosion
    int erosionSeg = -1;
    double erosionVm = 0;         // m/s
    double erosionRhoM = 0;       // kg/m3 at the worst section
    double erosionVelim = 0;      // m/s, API RP 14E Ve
    double erosionRatio = 0;      // vm / Ve
    int erosionOverCount = 0;     // sections over the limit
    // hydrate (non-blocking reading)
    bool hydrateOn = false;
    int hydrateSeg = -1;
    double hydrateP = 0;          // Pa at the worst (largest subcooling) section
    double hydrateT = 0;          // K
    double hydrateTeq = 0;        // K
    double hydrateSubcool = 0;    // K, Teq - T (negative = no risk)
    int hydrateGrade = 0;         // 0 NONE, 1 LOW, 2 MEDIUM, 3 HIGH
    // corrosion
    bool corrosionOn = false;
    double co2Partial = 0;        // Pa at the highest section pressure
    double h2sPartial = 0;
    int co2Band = 0;              // 0 LOW, 1 MEDIUM, 2 HIGH
    bool sour = false;
};

/// 5.227 (F-class): hydrate BLOCKAGE - the opt-in counterpart of the 5.186
/// NON-blocking reading. While the transported fraction h stays out of the
/// thin-layer diameter law, a declared `blockage{}` charges it two ways:
///
///  * DEPOSITION LAYER: hydrate builds a wall layer of thickness delta (m)
///    per section, grown by the declared deposition rate and stripped by the
///    declared erosion rate. The balance is the same implicit-Euler relaxation
///    the wax/scale steps use,
///        d delta_i / dt = depositionRate * h_i - erosionRate * delta_i
///    (equilibrium delta_eq = depositionRate * h / erosionRate), and the bore
///    loses the layer on both walls: d_eff = d_deposit - 2 * delta.
///  * PARTICLE BRIDGING: where the local fraction reaches the packing limit
///    (h_i >= packingFraction) the section bridges - the line plugs: the
///    mixture velocity is held at exactly 0 for every step the bridge stands
///    (the plug latch is re-read from the final field of every step, so it
///    releases when dissociation drops h back below the limit).
///
/// Grammar (one optional pipe-level block; needs hydrate{}):
///   blockage
///   {
///       packingFraction 0.6;     // (0,1], bridging limit on h
///       depositionRate 2.0e-5;   // m/s, radial layer growth (>= 0)
///       erosionRate 1.0e-4;      // 1/s, layer stripping (>= 0)
///   }
/// Undeclared, nothing runs: the passive twin is byte-identical to the 5.186
/// non-blocking arm.
// 5.411 (T4): plug-level blockage mechanics, the missing step between the 5.227
// wall layer (blockage{}, which narrows the bore and latches vM to zero at the
// packing limit) and a real hydrate plug. A plug occludes the WHOLE bore cross
// section, so it is an area fraction of the section volume rather than a
// thickness: it takes its volume out of the transported hydrate slurry
// (alpha * hydrate) and gives it back when it fails, which makes the hydrate
// budget of every section exactly conserved.
//
// Lifecycle. Below the critical wall shear the consifying hydrate grows the
// plug at cohesionGrowth per unit slurry fraction (with a (1 - phi) saturation
// and a maxFraction cap so the bore never closes); above it the same mass peels
// back off at shearBreak per unit excess shear. The shear that decides this is
// evaluated on the NARROWED bore and the area-corrected velocity
// (A_eff = A (1 - phi), so v_eff = vM / (1 - phi)), which closes the loop:
// plug grows -> throat narrows -> shear rises -> plug fails -> throat opens ->
// shear drops -> plug grows again. That is the four-stage sequence (block,
// pressure build-up, shear breakthrough, re-flow) rather than a latch.
struct TwoFluidPlug
{
    double criticalShear = 0;   // Pa, the wall shear the plug can hold
    double cohesionGrowth = 0;  // 1/s, consolidation rate per unit slurry
    double shearBreak = 0;      // 1/s, failure rate per unit excess shear
    double maxFraction = 0.95;  // area occlusion cap (0 < cap < 1)
    // 5.411: hysteresis, measured in the plug's own depth. The plug bursts at
    // the static threshold criticalShear and then keeps eroding until it has
    // been worn down to releaseFraction of the occlusion it had at the burst.
    // A shear-based band was tried first and is wrong in general: the throat
    // shear at an open bore (here 5.2 Pa) can already sit above any fraction of
    // criticalShear that still means something, and then the latch never lets go
    // - the plug is erased once and never reforms. Depth is the state variable
    // the latch actually acts on, so the band is meaningful at any rate point.
    // Without a band at all the growth term vanishes exactly at the threshold,
    // the plug parks at the marginal size, and the four-stage sequence dies at
    // stage three: blockage and pressure rise, no burst, no re-flow.
    double releaseFraction = 0.5;
    // 5.456 (J8): plug PROPAGATION. A plug grown to `detachFraction` of the bore
    // is no longer a roughness on the wall, it is a solid piston, and 5.411's
    // lifecycle left it parked in the cell that made it. `propagate true` lets
    // it DETACH (the cell's occlusion becomes a travelling lump of length
    // V = phi dx at full bore) and move when the differential pressure across
    // it beats the piston balance
    //     dp_mob = 4 criticalShear V / D
    // - the same `criticalShear` the burst latch uses, now read as the wall
    // shear the plug can carry over its own wetted length (force balance
    // dp * pi D^2/4 = tau * pi D L), so the increment adds no new strength
    // parameter. Short of that the plug sits still and the line keeps loading
    // it (the observed behaviour of a blocked flowline); once it gives, the
    // plug is extruded AT THE MIXTURE VELOCITY - the fluid behind a full-bore
    // piston has nowhere else to go, so the front advances with vM and the
    // checker reads it straight off the reported (vsl + vsg). While it travels
    // it can gather the occlusion it passes over at a declared rate
    // (`gatherRate`, 1/s, times that cell's own depth) and re-dissolve into the
    // slurry at the cell behind it at a declared rate (`dissolveRate`, 1/s).
    // All three legs move ONE inventory between three reservoirs - per-cell
    // occlusion, the travelling lumps, and the slurry the 5.411 law already
    // conserves - so plugBudget() * sections + sum(lump length) stays an exact
    // invariant, which is the same budget the 5.411 checker already pins.
    // Undeclared, the 5.411 lifecycle stands byte for byte.
    bool propagate = false;
    double detachFraction = 0; // occlusion a cell must reach (0 = maxFraction)
    double gatherRate = 0;     // 1/s, scavenging of the invaded cell's occlusion
    double dissolveRate = 0;   // 1/s, return of the lump to the rear slurry
    bool on = false;            // declared at all
};

/// 5.456 (J8): one detached, travelling hydrate plug. `volume` is metres of
/// full-bore solid (the occlusion-length the cell gave up), so the lump spans
/// [front - volume, front] and the ledger units match the per-cell occlusion
/// exactly. `mobilized` is the piston balance's verdict on the last step, `dp`
/// the differential it was weighed against, and the two sums are the
/// scavenging / dissolution books.
struct TwoFluidPlugTraveller
{
    double front = 0;      // m along the chain, arc of the plug's downstream face
    double volume = 0;     // m of full-bore solid
    bool active = false;   // in flight
    bool mobilized = false;// the last step's piston verdict
    double dp = 0;         // Pa, p(rear cell) - p(front cell) it was judged on
    double dpMob = 0;      // Pa, 4 criticalShear V / D it was judged against
    double speed = 0;      // m/s, the velocity the last step advanced it by
    double gathered = 0;   // m taken from the invaded cell during the last step
    double dissolved = 0;  // m returned to the slurry during the last step
    double gSum = 0;       // m, cumulative scavenging
    double dSum = 0;       // m, cumulative dissolution
    int fromCell = -1;     // the cell that released it (diagnostic)
};

struct TwoFluidBlockage
{
    double packingFraction = 0.6; // bridging limit on the local fraction
    double depositionRate = 0;    // m/s, layer growth per unit hydrate drive
    double erosionRate = 0;       // 1/s, layer removal per unit thickness
    TwoFluidPlug plug;            // 5.411 (T4): plug{} inside blockage{}
};

/// 5.228 (F-class): erosion / corrosion HYDRAULIC feedback - the opt-in
/// counterpart of the 5.187 read-only risk report. The report only prices
/// the risk; a declared `hydraulicFeedback{}` lets the risk move the bore:
///
///  * EROSION: where the frame's own |vm| exceeds the API RP 14E limit
///    Ve = 0.3048 * erosionC / sqrt(rho_m / 16.0184634) (the same law and
///    field-unit convention as riskReport), the wall wears: the section's
///    effective bore GROWS by erosionRate * dt (m/s of radial... declared
///    as a bore-diameter rate, m/s, applied explicitly every step).
///  * CORROSION: while the sour line holds - the declared H2S mole fraction
///    at the highest section EOS pressure is >= 3447 Pa (0.5 psia) - the
///    wall thins and the bore grows by corrosionRate * dt on every section.
///
/// The wear is an explicit accumulation (exactly erosionRate * dt per step
/// while the channel is active), so the checker re-derives it frame by
/// frame from the reported state. The enlarged d_eff feeds the SAME wall
/// law the wax/sand thin-layer feedback uses (a wider bore loses less
/// friction - the opposite sign of a deposit).
///
/// Grammar (one optional pipe-level block):
///   hydraulicFeedback
///   {
///       erosionC 100;            // API RP 14E C factor (> 0)
///       erosionRate 1.0e-5;      // m/s of bore growth above Ve (>= 0)
///       h2s 0.002;               // sour-gas mole fraction [0,1]
///       corrosionRate 5.0e-6;    // m/s of bore growth while sour (>= 0)
///   }
/// corrosionRate > 0 prices a pressure: the gas EOS (fluid gasR) is needed.
/// Undeclared, nothing runs: the passive twin is byte-identical to the 5.187
/// read-only arm.
struct TwoFluidHydraulicFeedback
{
    double erosionC = 100;        // API RP 14E C factor (> 0)
    double erosionRate = 0;       // m/s, bore growth above the limit
    double h2sFraction = 0;       // H2S mole fraction of the gas [0,1]
    double corrosionRate = 0;     // m/s, bore growth while sour
};

/// 5.230 (F-class): time-varying ambient temperature. The thermal{} wall is
/// either a constant or a fixed geothermal profile; a declared
/// `ambientSchedule{}` makes the ambient level move with time:
///     times[] and ambientT[] (equal length, times strictly ascending)
/// define a piecewise-linear ambient temperature, held (clamped) outside the
/// declared window. With wallModel constant the schedule IS the wall
/// temperature; with wallModel geothermal it replaces the surface
/// temperature and the gradient still adds the per-section depth offset.
/// The value is evaluated at the step's END time (the implicit-Euler source
/// point), and the frame reports it as the per-cell wallT column.
/// Grammar (one optional pipe-level block; needs thermal{}):
///   ambientSchedule
///   {
///       times    ( 0 3600 7200 );   // s, strictly ascending
///       ambientT ( 280 290 285 );   // K, one per time
///   }
/// Undeclared, wallTemperature(i) is the old expression verbatim.
struct TwoFluidAmbientSchedule
{
    std::vector<double> times;    // s, strictly ascending
    std::vector<double> ambientT; // K, same length
};

/// 5.272 (F-class): hydrate KINETICS DEPOSITION - the subcooling-driven
/// counterpart of the 5.227 fraction-driven blockage layer. The wall layer is
/// grown by the deposition kinetics themselves, not by the transported
/// fraction: the first-order saturating growth law
///     d delta_i / dt = growthRate * max(T_eq(p_i) - T_i, 0)
///                      * (1 - delta_i / deltaMax)
/// is advanced with its EXACT exponential solution
///     delta_n = deltaMax - (deltaMax - delta_{n-1})
///               * exp(-growthRate * dTsub_n * dt / deltaMax)
/// so for a constant subcooling the layer obeys the closed form
///     delta(t) = deltaMax * (1 - exp(-growthRate * dTsub * t / deltaMax))
/// (the analytical deposition-growth curve of Kim et al.-type kinetic
/// deposition models). The equilibrium line is the one the hydrate kinetics
/// read (declared curve, inhibitor-depressed when inhibitor{} is on). The
/// layer charges the bore linearly, d_eff = d_deposit - 2 * delta, the same
/// channel as the 5.227 blockage layer.
/// Grammar (one optional pipe-level block; needs hydrate{} and the gas EOS):
///   hydrateDeposit
///   {
///       growthRate 2.0e-6;   // m/s of layer per K of subcooling (>= 0)
///       deltaMax 0.01;       // m, saturation thickness (> 0)
///   }
/// Undeclared, nothing runs: the passive twin is byte-identical.
struct TwoFluidHydrateDeposit
{
    double growthRate = 0; // m/(s K), subcooling-driven layer growth
    double deltaMax = 0;   // m, saturation layer thickness (> 0)
};

/// 5.273 (F-class): wax BULK-PRECIPITATION (BP) DEPOSITION PROFILE. The 5.96
/// wax{} step precipitates locally out of the dissolved store; a declared
/// `waxDeposit{}` turns the same thermodynamic drive into a WALL layer whose
/// equilibrium is a profile along the line: where the section sits colder
/// below the wax appearance temperature, more of the saturable thickness is
/// claimed,
///     drive_i = clamp((Tf - T_i)/(Tf - Tref), 0, 1)
///     delta_eq,i = deltaMax * drive_i
/// and the layer relaxes to it by the wax/scale implicit-Euler idiom,
///     delta_n = (delta_{n-1} + dt * growthRate * delta_eq,n)/(1 + dt*growthRate).
/// In a cooling line (T decreasing along the flow) the equilibrium drive is
/// monotonic, so the deposition PROFILE is monotonic too - the checker
/// witnesses it frame by frame. With no wax source - Tf at or below every
/// section temperature - the drive is exactly 0, the layer never moves and
/// the run is the passive twin.
/// Grammar (one optional pipe-level block; needs thermal{}):
///   waxDeposit
///   {
///       meltingTemperature 320;  // K, wax appearance temperature Tf
///       referenceTemperature 300; // K, full-drive temperature (< Tf)
///       growthRate 1.0e-4;        // 1/s, relaxation to the profile
///       deltaMax 0.005;           // m, saturable thickness
///   }
struct TwoFluidWaxDeposit
{
    double meltingTemperature = 0;   // K, Tf (> referenceTemperature)
    double referenceTemperature = 0; // K, full-drive temperature
    double growthRate = 0;           // 1/s (>= 0)
    double deltaMax = 0;             // m (> 0)
};

/// 5.274 (F-class): asphaltene AFT TITRATION DEPOSITION. The asphaltene
/// filtration/flocculation titration (AFT) protocol injects n-alkane titrant
/// into the oil and reads the deposited fraction against the cumulative
/// titrant volume: flat below the onset, a LINEAR RAMP between the onset and
/// the completion volume, saturated above - the standard two-knee titration
/// curve. A declared `asphalteneTitration{}` runs the protocol on the clock:
///     V(t) = titrantRate * t
///     w(t) = depositFraction
///            * clamp((V - onsetVolume)/(completionVolume - onsetVolume), 0, 1)
/// Both knees are closed forms: the deposition starts exactly at
/// t = onsetVolume/titrantRate and completes at
/// t = completionVolume/titrantRate. Pure READOUT (the report line
/// `titration V w`): the titration prices a lab curve, it does not move the
/// bore - the pressure-driven 5.99 asphaltene{} deposit owns that channel.
/// Grammar (one optional pipe-level block):
///   asphalteneTitration
///   {
///       titrantRate 0.02;        // 1/s, cumulative volume fraction rate
///       onsetVolume 0.2;         // knee 1 (>= 0)
///       completionVolume 0.6;    // knee 2 (> onsetVolume)
///       depositFraction 0.05;    // z_a, plateau [0,1]
///   }
struct TwoFluidAsphalteneTitration
{
    double titrantRate = 0;        // 1/s (>= 0)
    double onsetVolume = 0;        // cumulative titrant volume fraction
    double completionVolume = 0;   // cumulative titrant volume fraction
    double depositFraction = 0;    // plateau deposit fraction [0,1]
};

/// 5.275 (F-class): scale DEPOSITION PROFILE - the spatial counterpart of
/// the uniform 5.99 scale{} relaxation. The brine chemistry is the declared
/// 5.99 one (calcium/carbonate activities, Ksp), but the solubility product
/// rides the section's own hydraulic pressure (the cell-centre average of
/// the node profile, the 5.99 asphaltene precedent) through the
/// Oddo-Tomson-type declared exponential
///     Ksp_i = Ksp * exp(pressureCoefficient * (p_i - referencePressure))
/// so the saturation ratio Omega_i = IAP / Ksp_i - and with it the
/// equilibrium layer thickness
///     delta_eq,i = deltaMax * clamp(Omega_i - 1, 0, 1)
/// - is a PROFILE along the line (the friction drop raises the drive
/// downstream). The layer relaxes by the same implicit-Euler idiom; the
/// layer charges the bore linearly (d_eff = d_deposit - 2 * delta). At
/// thermodynamic equilibrium - IAP == Ksp with a flat coefficient - every
/// Omega_i is exactly 1, the net deposition is exactly 0 and the run is the
/// passive twin.
/// Grammar (one optional pipe-level block; needs scale{}):
///   scaleDeposit
///   {
///       growthRate 1.0e-4;          // 1/s (>= 0)
///       deltaMax 0.004;             // m (> 0)
///       pressureCoefficient 0;      // 1/Pa, Ksp(p) exponent (default 0)
///       referencePressure 5.0e6;    // Pa (> 0 when the coefficient is on)
///   }
struct TwoFluidScaleDeposit
{
    double growthRate = 0;           // 1/s relaxation to the profile
    double deltaMax = 0;             // m, saturable thickness (> 0)
    double pressureCoefficient = 0;  // 1/Pa, declared Ksp(p) slope
    double referencePressure = 0;    // Pa, Ksp reference pressure
};

/// 5.276 (F-class): sand TRANSPORT CRITERION. The 5.158/G10 sand{} takes the
/// deposition/erosion switch velocity as DECLARED; a declared
/// `sandTransport{}` computes it from the particle-fluid force balance, the
/// closed-form critical velocity for incipient suspension of a grain,
///     v_crit,i = sqrt(4 g d_p (rho_s - rho_m,i) / (3 C_D rho_m,i))
/// priced at the section's own mixture density. Below the threshold the
/// suspended fraction settles out of the flow into the bed by the implicit
/// -Euler decay S_new = S/(1 + dt settlingRate) (exactly the closed form
/// S_n = S_0 (1 + dt settlingRate)^{-n}); at or above it the criterion says
/// "fully transported" and the local exchange is silent. The suspended and
/// bed fractions are cell-volume fractions, so S_i + B_i is conserved
/// exactly per cell. Opt-in and standalone: declaring it alongside sand{}
/// (which owns the same two fields with a declared switch) is refused.
/// Grammar (one optional pipe-level block):
///   sandTransport
///   {
///       grainDiameter 2.0e-4;    // m, d_p (> 0)
///       particleDensity 2650;    // kg/m3, rho_s (> mixture density)
///       dragCoefficient 0.44;    // C_D (> 0)
///       settlingRate 1.0e-3;     // 1/s (>= 0)
///       suspendedFraction 0.02;  // initial S, cell-volume fraction [0,1)
///   }
struct TwoFluidSandTransport
{
    double grainDiameter = 0;    // m
    double particleDensity = 0;  // kg/m3
    double dragCoefficient = 0;  // dimensionless
    double settlingRate = 0;     // 1/s
    double suspendedFraction = 0;// initial suspended fraction of the cell
};

/// 5.277 (F-class): slug STATISTICS on a SYNTHETIC PERIODIC train. The
/// emergent slug readers (5.160 slug{}, 5.161 slugTracking{}) measure the
/// field; a declared `slugStats{}` validates the statistics machinery
/// against a synthetic periodic slug train: fronts are born at the inlet on
/// the clock (every `period` seconds) and travel at the declared constant
/// `velocity`. The probe at arc position `probe` counts every front that
/// passes it; the measured statistics are the closed forms
///     frequency = velocity / (velocity * period) = 1 / period
///     wavelength = velocity * period
///     measured period = (t_last - t_first)/(count - 1) == period
/// The kernel detects the passages on its own accumulated clock, so the
/// checker re-derives the count frame by frame from the declared dt/period/
/// velocity/probe alone (no field read) and ties every reported statistic to
/// its analytical value at 1e-12. Pure readout: the synthetic train moves no
/// field. Grammar (one optional pipe-level block):
///   slugStats
///   {
///       period 10;      // s, generation period (> 0)
///       velocity 2.0;   // m/s, front velocity (> 0)
///       probe 100;      // m, probe arc position, 0 <= probe <= length
///   }
struct TwoFluidSlugStats
{
    double period = 0;   // s (> 0)
    double velocity = 0; // m/s (> 0)
    double probe = 0;    // m, [0, length]
};

struct TwoFluidSlugStatsReadout
{
    int count = 0;        // fronts passed the probe so far
    double firstT = 0;    // s, first passage time (0 before the first)
    double lastT = 0;     // s, most recent passage time
    double period = 0;    // s, measured (0 while count < 2)
    double length = 0;    // m, velocity * measured period (0 while count < 2)
    double frequency = 0; // 1/s, 1/measured period (0 while count < 2)
};

/// 5.278 (F-class): sand PRODUCTION RATE - the 1D productivity face of the
/// gaps list's Sand Production Rate (the 3D DPM grain line tracks
/// particles; here the reservoir hands sand to the wellbore through a
/// declared drawdown law). The release is priced per cell on the section's
/// OWN hydraulic pressure (the cell-centre average of the node profile, the
/// 5.275 scaleDeposit precedent):
///     drawdown_i = max(0, p_res - p_i - dp_crit)
///     m''_i      = Js * drawdown_i          [kg/(s m), per unit arc]
///     rate       = sum_i m''_i * dx_i       [kg/s, the pipe total]
///     cum_n      = cum_{n-1} + rate_n * dt  [kg, explicit Euler, so the
///                  checker re-derives it frame by frame]
/// Pure READOUT (the report line `sandprod t rate maxSeg cum p...`, the
/// 5.187 risk idiom): no momentum, holdup or sand field consumes the
/// released mass - the report prices the inflow, it does not charge it, so
/// the undeclared twin is byte-identical. maxSeg is the section of largest
/// m''; a TIE goes to the LOWEST index (the kernel's strict-greater scan).
/// The block coexists with sand{} and sandTransport{} by design: this face
/// owns no suspended/bed field, those own no pressure profile - the three
/// sand declarations are independent.
/// Grammar (one optional pipe-level block):
///   sandProduction
///   {
///       reservoirPressure 6.0e6;   // Pa, p_res (> 0)
///       drawdownCritical 0.2e6;    // Pa, dp_crit (>= 0)
///       productivity 1.0e-8;       // kg/(s Pa m), Js (> 0)
///   }
struct TwoFluidSandProduction
{
    double reservoirPressure = 0; // Pa, the far-field reservoir pressure
    double drawdownCritical = 0;  // Pa, drawdown threshold before sand flows
    double productivity = 0;      // kg/(s Pa m), specific rate per unit arc
};

/// 5.402 (P2-OLGA): the free water as a phase of its own. The two-fluid model
/// carries a water CUT (line 17: "a passive water cut transported with the
/// liquid") -- one liquid velocity, water going exactly where the oil goes. That
/// is the assumption OLGA drops: free water separates, moves at its own rate and
/// accumulates at low points, and the hydrostatic head then follows the local
/// oil/water mix rather than a fixed liquid density.
///
/// The declaration keeps the reduced single-pressure form the model already
/// uses for gas/liquid slip and applies it to the oil/water pair: the liquid
/// FLUX the closure produces is untouched, and it is split between the two
/// liquids by a transported water volume fraction aw = alpha * water with its
/// own velocity
///   vO = vL - water   * sW,   vW = vL + (1 - water) * sW
/// so alpha_o vO + alpha_w vW = alpha vL identically -- the holdup equation sees
/// exactly the liquid flux it saw before, and sW = 0 reproduces the passive-cut
/// transport token for token. sW (oil to water) relaxes on the same semi-implicit
/// quadratic drag as the gas/liquid slip, driven by the reduced two-momentum
/// difference of the two liquids:
///   K_W dsW/dt = (1/rhoO - 1/rhoW)(rho_m du/dt + loss/dx) - D_W C_W sW|sW|,
///   D_W = 1/(rhoO alpha_o) + 1/(rhoW alpha_w),
///   K_W = 1 + alpha_o alpha_w (rhoO - rhoW)^2 / (rhoO rhoW alpha^2).
/// rhoWater != rhoOil also makes the cell's liquid density composition-weighted
/// (fw rhoWater + (1-fw) rhoOil), so the mixture inertia, the gravity head and
/// the water column follow the separated profile.
struct TwoFluidWaterPhase
{
    bool on = false;
    double rhoWater = 0.0;        // kg/m3; the declared oil density is fluid.rhoL
    double interfacialDrag = 0.0; // kg/m4, the oil/water drag coefficient C_W
    // 5.530 (THCONS): opt-in three-phase independent volume conservation. With
    // this true the transport step replaces the closure liquid flux + water
    // drift split by three phase-volume fluxes built from each phase's own
    // face velocity (gas, oil, water) and upwinded on its own holdup, plus a
    // per-face volume-constraint correction that restores sum_k F_k = vM.
    // Each phase holdup then obeys its own conservative divergence; false /
    // absent leaves the 5.402 path byte-identical.
    bool threePhaseConservation = false;
    // 5.532 (WATMOMP): opt-in independent water-phase momentum. With this true
    // the water phase carries its own per-section velocity state (waterVel_)
    // and marches its own implicit-Euler momentum row - pressure gradient from
    // the mixture balance, its own gravity, its own Churchill wall friction
    // priced on muWater, and the oil/water drag against the volume-constrained
    // oil velocity - in place of the reduced oil/water slip ODE of 5.402.
    // muWater (Pa s, > 0) is the water wall-friction viscosity and is required
    // when waterMomentum is true. false / absent leaves the 5.402 path
    // byte-identical.
    bool waterMomentum = false;
    double muWater = 0.0;
};

// 5.736 (TFVALVE): a pipe valve as a concentrated form loss
//     dp_valve = K(t) * rho_m * |q| * q / (2 A^2)   (q = A * vM)
// riding the pipe-level mixture momentum row (TwoFluidPipe::momentumResidual
// is the single hookup for the serial Newton and the network Newton alike).
// K(t) follows the same schedule semantics as the network transient (5.405):
// the single-cycle close/open ramps or a piecewise-linear multi-segment
// event table (shared evaluators in ValveSchedule.h). K = 0 outside every
// ramp, so an undeclared valve leaves the residual bit for bit.
struct TwoFluidValve
{
    bool on = false;             // any valve declaration
    double closedK = 0;          // valveClose: closed loss coefficient
    double closeStart = -1;      // s; -1 disables the single-cycle schedule
    double closeEnd = -1;
    double openStart = -1;
    double openEnd = -1;
    bool eventsOn = false;       // valveSchedule table prices K(t) itself
    std::vector<double> eventT;  // s, ascending (equal times are a step)
    std::vector<double> eventK;  // dimensionless
    bool journal = false;        // phase-change event lines
};

/// One phase-change record of a journaling valve (same shape as the
/// transient ShutInRecord): emitted when the valve's phase changes, so the
/// app prints every transition even between two sampled frames.
struct TwoFluidValveRecord
{
    std::string pipe;  // pipe name
    std::string phase; // open / rampClose / closed / rampOpen
    double t = 0;      // s, when the phase took over
    double kv = 0;     // the loss coefficient the phase holds at t
};

struct TwoFluidCase
{
    TwoFluidFluid fluid;
    std::vector<TwoFluidGeo> pipes; // serial chain in flow order
    TwoFluidClosure closure;
    TwoFluidBoundary inlet;
    TwoFluidBoundary outlet;
    double alpha0 = 0;    // uniform initial liquid fraction
    double water0 = 0;    // uniform initial water cut of the liquid
    // 5.77: a pressure-driven pipe may start already moving, so the
    // moving -> held crossing is observable without a time-varying
    // boundary. 0 (the default) is "start from rest", exactly as before.
    double vm0 = 0;       // initial mixture velocity, m/s
    std::vector<TwoFluidFill> fills; // sub-range overrides of alpha0
    bool thermalOn = false;      // energy equation solved (thermal{} present)
    double temperature0 = 300;   // K, uniform initial temperature
    TwoFluidThermal thermal;
    bool formationOn = false;    // radial formation grid solved (formation{})
    TwoFluidFormation formation;
    bool hydrateOn = false;      // hydrate kinetics solved (hydrate{} present)
    TwoFluidHydrate hydrate;
    bool waxOn = false;          // wax precipitation solved (wax{} present)
    TwoFluidWax wax;
    // 5.474 (F3): generic freezeout / ice precipitation (freezeout{} present).
    // Opt-in and independent of wax{}: undeclared leaves every path exactly
    // as it was before this increment.
    bool freezeoutOn = false;
    TwoFluidFreezeout freezeout;
    bool asphalteneOn = false;   // asphaltene onset solved (asphaltene{})
    TwoFluidAsphaltene asphaltene;
    bool scaleOn = false;        // CaCO3 scale solved (scale{} present)
    TwoFluidScale scale;
    bool entrainmentOn = false;  // film-droplet split solved (entrainment{}
                                 // present)
    TwoFluidEntrainment entrainment;
    bool emulsionOn = false;     // emulsion mixing viscosity declared
                                 // (emulsion{} present)
    TwoFluidEmulsion emulsion;
    bool waterPhaseOn = false;   // free water solved as its own phase
                                 // (waterPhase{} present)
    TwoFluidWaterPhase waterPhase;
    bool inhibitorOn = false;    // thermodynamic hydrate inhibition declared
                                 // (inhibitor{} present; needs hydrate{})
    TwoFluidInhibitor inhibitor;
    bool inhibitorEquilibriumOn = false; // rigorous activity root declared
                                         // (inhibitorEquilibrium{} present;
                                         // needs inhibitor{} and hydrate{})
    TwoFluidInhibitorEquilibrium inhibitorEquilibrium;
    bool sandOn = false;         // sand/cuttings transport declared (sand{})
    TwoFluidSand sand;
    // G1: transient composition tracking + per-cell PR flash diagnostics
    // (composition{} present). The loader validated the feed: names are
    // known components, 2 <= N <= 8, z >= 0, sum within 1e-8 of 1
    // (auto-normalised to exactly 1).
    bool compositionOn = false;
    std::vector<std::string> compositionNames; // declared component order
    std::vector<double> compositionZ0;         // feed mole fractions z
    // 5.516 (FLUIDZONE): optional initial fluid zones along the line. Each
    // zone declares its own feed over a contiguous [from, to] metre range
    // (cell-centre convention as initial.fills) and a complete mole-fraction
    // vector over compositionNames; the loader rejects incomplete vectors,
    // unknown keys/components, negative entries, sums far from 1 and metric
    // overlaps, and the constructor rejects a zone that covers no section.
    // Empty (the undeclared default) -> every cell starts at compositionZ0
    // and the report stays byte-identical.
    std::vector<TwoFluidZone> compositionZones;
    // 5.549 (TFLZONE): optional transient fluid zones mapped from PVT files
    // (fluid pvt compositional composition). Mutually exclusive with
    // compositionZones (both claim the initial per-section composition); each
    // zone seeds compZ_ on its covered sections and may override the per-cell
    // coupled/lagged flash route. Empty -> byte-identical.
    std::vector<TwoFluidFluidZone> fluidZones;
    /// 5.655 (P1-1): opt-in transient multi-zone composition tracking readout.
    struct ZoneTracking { bool enabled = false; double threshold = 0.05; } zoneTracking;
    // 5.431 (T33): feed the per-cell flash into the equations as the no-slip
    // homogeneous mixture density, exactly the tested steady liveFlash (5.194)
    // recipe. Default off -> the flash stays diagnostic and every existing
    // case is bit-identical. This is a conservative reweighting of the already
    // conserved phase inventories; it never touches gasMass_ (so it cannot
    // drive the gas-mass guard) and is mass-conserving in the liveFlash sense.
    bool compositionFlashFeedback = false;
    // 5.483 (REALEOS): `composition { eos pengRobinson; }` - the transient gas
    // phase is priced by the Peng-Robinson EOS instead of the ideal-gas law
    // p = rhoG gasR T. Cell pressure: p_i = p_PR(rhoG_i, T_i, y_i) with rhoG_i
    // the inventory share gasMass_i/((1 - alpha_i) dx_i) and y_i the gas-phase
    // mole fractions of the cell's last flash; the flash liquid density prices
    // the liquid holdup, the mixture density and the interphase mass-transfer
    // exchange; the boundary ghost density is the PR vapour root at the
    // boundary (p, T, zInlet); the six-equation implicit pressure columns use
    // the PR isothermal derivative dp/drho in place of gasR T. Default off ->
    // every existing case is bit-identical.
    bool compositionRealGas = false;
    // 5.517 (EOSCPL): `composition{ coupledFlash true; }` closes the
    // flash-pressure loop at every compositionStep instead of lagging the
    // flash gas composition y one step behind the PR pressure. Per cell the
    // pair (p, y) is iterated to the fixed point
    //   p = p_PR(rhoG_inv, T, y),  (beta, x, y, rhoL, rhoG) = flash(z, T, p)
    // so the reported pressure, the flash vapour fraction, the flash phase
    // densities (liquid holdup density, flashFeedback mixture density, mass
    // transfer wV) and the gas composition y all belong to ONE EOS state at
    // the cell's gas inventory density. The six-equation implicit pressure
    // columns price the same coupled pressure at the Newton iterate (and its
    // total density derivative). Requires eos pengRobinson. Default off ->
    // the 5.483 lagged closure and every existing case stay byte-identical.
    bool compositionCoupledFlash = false;
    double compositionCoupledTol = 1e-10; // max |y_new - y_old|
    int compositionCoupledMaxIter = 50;
    // 5.550 (GASCOMP): `composition { gasComposition true; }` - independent
    // gas-phase composition tracer. The gas phase carries its own component
    // MASS fractions gasY_ transported upwind on the gas mass flux gmflux
    // (content mG*Y_k, same rule as the liquid-carried compZ_ but on the gas
    // phase), bounded in [0, 1] by the upwind convex combination and the
    // content clamp, seeded from the declared/zone-seeded overall composition
    // at t = 0 and fed by the boundary zInlet on inflow (mole -> mass).
    // With composition eos pengRobinson the tracer's mole fractions replace
    // the last-flash gas composition as the EOS gas composition y (so the PR
    // pressure prices the advected gas phase, not an equilibrium flash); the
    // per-cell flash still reports the equilibrium split of the transported
    // liquid composition compZ_. Refused with coupledFlash (the fixed point
    // assumes y = flash y), with sixEquation (the gas mass is not moved by
    // the default transport step there), without the gas EOS and without
    // composition{}; default off -> every existing output byte-identical.
    bool compositionGasPhase = false;
    // 5.518 (BLACKOIL): opt-in transient black-oil closure. The top-level
    // `blackOil { gasGravity; oilDensityStd; gorStd; waterCut;
    // waterDensity; waterViscosity; surfaceTension; relaxation?; }` block
    // carries the pvt::BlackOilFluid stream and prices the transient solve
    // with the published black-oil correlations (Standing bubble point,
    // Vazquez-Beggs Rs/Bo, Beggs-Robinson viscosities, DAK Z) at every
    // cell's own temperature (blackOilAtTemperature):
    //  - gas pressure closure: the cell inventory density rhoG = mG/(ag dx)
    //    is mapped to p by inverting rhoGas(p) = p M_g/(z(p) R T); the exact
    //    dp/drho (1/(drhoGas/dp)) feeds the implicit pressure columns;
    //  - liquid density: blackOilLiquid() volume-weighted live-oil/water
    //    density replaces the declared fluid.rhoL in every closure that
    //    reads the liquid density (the 5.483 seam);
    //  - boundary ghost density: rhoGas(p_b) at the boundary pressure;
    //  - relaxation tau > 0 enables the solution-gas point exchange: the
    //    cell's free gas mass relaxes towards the equilibrium free-gas mass
    //    fraction freeGas(p) rhoGasStd / blackOilMassPerOilSm3(p) with the
    //    same implicit-Euler point update and frozen-rhoL mass conservation
    //    as the 5.451 mass transfer, so dissolved gas is liberated and
    //    re-dissolved as the pressure moves.
    // Default off -> every existing case is bit-identical.
    bool blackOilOn = false;
    pvt::BlackOilFluid blackOilFluid;
    double blackOilRelaxation = 0.0; // seconds; <=0 disables the exchange
    double blackOilTol = 1e-12;
    int blackOilMaxIter = 100;
    // 5.520 (BLACKVISC): opt-in viscosity feedback of the black-oil closure.
    // `blackOil { ..., viscosityFeedback true; }` feeds the cell's black-oil
    // volume-weighted live-oil/water liquid viscosity and Lee gas viscosity
    // into the wall friction, stratified layer, interfacial drag and
    // six-equation phase friction closures in place of the declared
    // fluid.muL/muG. Default off -> every existing case stays byte-identical.
    bool blackOilViscosityFeedback = false;
    // 5.458 (C1): resolve a FREE AQUEOUS PHASE inside the per-cell composition
    // flash. `threePhase true` makes compositionStep price the cell with the
    // sequential VLE-then-LLE decomposition (cf/pvt/ThreePhase.h): the PR vapour,
    // the hydrocarbon liquid and an aqueous liquid split by isoactivity on the
    // case's `activityModels{}` block. Without that block the decomposition returns
    // the two-phase answer EXACTLY (its documented degenerate route), so declaring
    // threePhase on its own cannot move a cell - which is what a checker pins.
    // The flow model still carries ONE liquid momentum balance: the aqueous amount
    // is a resolved, reported thermodynamic partition, not a third velocity (the
    // waterPhase{} arm of 5.402 is what gives water its own motion).
    bool compositionThreePhase = false;
    std::string compositionWater;          // the declared aqueous component name
    int compositionWaterIndex = -1;        // its position in compositionNames
    pvt::ActivityModels compositionActivity;
    bool compositionActivityOn = false;
    // 5.519 (DISTFEED): optional distributed feed sources along the line.
    // `feed { <name> { from; to; liquidRate?; gasRate?; waterFraction?;
    // <comp> frac ... } }`: every section whose centre lies in [from, to]
    // receives the source split by length; the loader validates the rates,
    // overlap and (when composition{} is declared) the complete mole-fraction
    // vector, and the constructor rejects a source covering no section.
    // Empty -> byte-identical.
    bool distFeedOn = false;
    std::vector<TwoFluidDistFeed> distFeeds;
    // 5.527 (GLTRANS): transient gas lift on a serial wellbore - one lumped
    // casing volume feeding an IPO valve at `at` that injects gas mass into
    // the containing cell. Serial-row feature; undeclared byte-identical.
    bool gasLiftOn = false;
    TwoFluidGasLift gasLift;
    // J3 (5.451): massTransfer{ relaxation tau; } - the flash -> holdup
    // closure. Each cell's gas inventory relaxes toward the PR flash's
    // equilibrium vapour MASS fraction of its own (T, p, z) state; the
    // condensed/evolved mass moves the holdup by its liquid volume.
    bool massTransferOn = false;
    double massTransferTau = 0;
    // 5.487 (MTFULL): the complete two-fluid interphase mass-transfer closure
    // beyond the 5.451 lagged fractional step. implicit true moves the
    // transfer Gamma = (wV mTotal - mG)/tau into the six-equation implicitPV
    // block-Newton rows (holdup R3 and gas mass R4) with its exact alpha /
    // gas-mass columns, so the transfer is solved implicitly with the phase
    // state (equilibrium wV still rides the last committed flash, one step
    // lagged); latentHeat L (J/kg) books the transferred mass's enthalpy in
    // the section temperature equation (evaporation absorbs, condensation
    // releases); momentum true adds the interphase momentum exchange
    // -dt Gamma u_donor to the gas momentum row and +dt Gamma u_donor to the
    // liquid row (donor = gas for condensation, liquid for evaporation).
    bool massTransferImplicit = false;
    double massTransferLatentHeat = 0;
    bool massTransferMomentum = false;
    bool slugOn = false;         // slug-body statistics solved (slug{} present)
    TwoFluidSlug slug;
    bool slugTrackingOn = false; // Lagrangian slug tracking solved
                                 // (slugTracking{} present)
    TwoFluidSlugTracking slugTracking;
    bool slugCaptureOn = false;  // 5.533 (SLUGCAP): sub-cell slug capture
                                 // solved (slugCapture{} present)
    TwoFluidSlugCapture slugCapture;
    bool terrainOn = false;      // low-point pooling map solved (terrain{} present)
    TwoFluidTerrain terrain;
    bool purgeWaveOn = false;    // distributed purge wave solved
                                 // (purgeWave{} present)
    TwoFluidPurgeWave purgeWave;
    bool piggingOn = false;      // E6 (5.176): reduced pig tracking solved                                 // (pigging{} present); the undeclared path
                                 // is byte-identical
    TwoFluidPigging pigging;
    bool acousticsOn = false;    // E7c (5.183): linear along-the-line
                                 // pressure-wave acoustics solved
                                 // (acoustics{} present and enabled); the
                                 // undeclared path is byte-identical
    TwoFluidAcoustics acoustics;
    // 5.187 (F-class): the transient risk report (erosion / non-blocking
    // hydrate / corrosion). Pure readout: no equation reads it, so a declared
    // report is hydraulically inert (the twin regressions witness that).
    bool riskOn = false;
    TwoFluidRiskConfig risk;
    // 5.227 (F-class): hydrate blockage (deposition layer + particle bridging).
    // Opt-in: undeclared, the 5.186 non-blocking path is byte-identical.
    bool blockageOn = false;
    TwoFluidBlockage blockage;
    // 5.228 (F-class): erosion / corrosion hydraulic feedback on the bore.
    // Opt-in: undeclared, the 5.187 read-only path is byte-identical.
    bool hydraulicFeedbackOn = false;
    TwoFluidHydraulicFeedback hydraulicFeedback;
    // 5.230 (F-class): time-varying ambient temperature for the wall.
    // Opt-in: undeclared, the constant/geothermal wall is byte-identical.
    bool ambientScheduleOn = false;
    TwoFluidAmbientSchedule ambientSchedule;
    // 5.229 (H1b): six-equation distributed phase momentum. Opt-in:
    // undeclared, the lumped mixture-momentum row is byte-identical.
    bool sixEquationOn = false;
    TwoFluidSixEquation sixEquation;
    // 5.272-5.277 (F-class): the flow-assurance capability family. Each one
    // is opt-in: undeclared, the passive twin is byte-identical.
    bool hydrateDepositOn = false;   // hydrateDeposit{} (5.272)
    TwoFluidHydrateDeposit hydrateDeposit;
    bool waxDepositOn = false;       // waxDeposit{} (5.273)
    TwoFluidWaxDeposit waxDeposit;
    bool asphalteneTitrationOn = false; // asphalteneTitration{} (5.274)
    TwoFluidAsphalteneTitration asphalteneTitration;
    bool scaleDepositOn = false;     // scaleDeposit{} (5.275)
    TwoFluidScaleDeposit scaleDeposit;
    bool sandTransportOn = false;    // sandTransport{} (5.276)
    TwoFluidSandTransport sandTransport;
    bool slugStatsOn = false;        // slugStats{} (5.277)
    TwoFluidSlugStats slugStats;
    bool sandProductionOn = false;   // sandProduction{} (5.278)
    TwoFluidSandProduction sandProduction;
    bool networkMode = false;    // branch-network member: the junction end
                                 // boundary is owned by the TwoFluidNetwork
                                 // (mutated every step), so the constructor
                                 // skips the serial boundary-combination
                                 // checks
    // 5.736 (TFVALVE): concentrated pipe valve riding the mixture momentum
    // row. Undeclared (on == false) the row is bit-identical.
    TwoFluidValve valve;
};

/// One junction of a branch network: the named pipe ends it joins, each
/// "pipeName.inlet" or "pipeName.outlet".
struct TwoFluidJunctionSpec
{
    std::string name;
    std::vector<std::string> ends;
};

/// Branch-network case: several TwoFluidPipe objects sharing junction
/// nodes. The per-pipe physics (fluid/closure/initial/thermal/hydrate) is
/// shared; geometry and the non-junction boundary of each pipe are per
/// pipe. Every pipe joins one or two junctions (a two-junction pipe is a
/// span between nodes and carries no boundary of its own); the per-step
/// hydraulics solve as one global Newton over the whole network.
struct TwoFluidNetworkCase
{
    TwoFluidCase perPipe; // networkMode = true; pipes/inlet/outlet unused
    std::vector<TwoFluidGeo> pipes;
    std::vector<TwoFluidJunctionSpec> junctions;
    std::map<std::string, TwoFluidBoundary> boundaries; // "pipe.inlet"
    // 5.736 (TFVALVE): per-pipe valve declarations keyed by pipe name
    // (absent = no valve); applied onto the pipe's cfg at construction
    std::map<std::string, TwoFluidValve> valves;
};

class TwoFluidPipe
{
public:
    explicit TwoFluidPipe(const TwoFluidCase& c);

    /// One time step: implicit-Euler momentum for the mixture velocity
    /// (frozen holdup), the slip update, then explicit Godunov transport of
    /// alpha and the water cut. Fatals when dt violates the CFL condition.
    void step(double dt);
    /// 5.689: opt-in adaptive time step from the explicit Godunov holdup
    /// signal speed: clamp(cfl * dx_min / max|dF/dalpha|, dtMin, dtMax).
    /// Returns dtMax when implicitPV owns the step (the block solver lifts the
    /// explicit kinematic bound) or the flow is at rest.
    double cflTimeStep(double cfl, double dtMin, double dtMax) const;

    double time() const { return t_; }
    int sections() const { return n_; }
    /// Per-cell arc step, m (one entry per section along the chain).
    std::vector<double> cellSizes() const { return dxs_; }

    /// Signed mixture (total volume-flux) velocity, m/s.
    double mixtureVelocity() const { return vM_; }
    /// 5.77 (A5 increment 3): 1 when the static wall held this pipe at
    /// rest on the step just taken (its momentum row was replaced by
    /// u = 0), 0 when the moving wall law was solved. Only pressure-driven
    /// pipes can hold: a rate boundary imposes its velocity, a sealed pipe
    /// is static by construction. At t = 0 no step has been taken, so the
    /// flag reads 0 (the constructor state) even for a held case.
    bool staticHold() const { return held_; }
    /// p(inlet) - p(outlet) from the momentum balance, Pa.
    double pressureDrop() const;
    /// Node pressures at the cell faces, Pa (size sections + 1). Gauge
    /// relative to the outlet for rate-driven and sealed cases.
    std::vector<double> nodePressure() const;

    std::vector<double> cellAlpha() const { return alpha_; }
    /// 5.433 (T35): the transported gas-mass-per-unit-area inventory
    /// rhoG (1 - alpha) dx per section, kg/m2 (zeros before the EOS runs).
    /// Readout only; it is what cellPressure() closes on.
    std::vector<double> cellGasMass() const { return gasMass_; }
    std::vector<double> cellWater() const;  // water cut of the liquid
    std::vector<double> cellVsl() const;    // superficial liquid velocity
    std::vector<double> cellVsg() const;    // superficial gas velocity
    /// Slip velocity vG - vL per section, m/s; zeros unless the dynamic
    /// closure is on (the algebraic closures carry no slip state).
    std::vector<double> cellSlip() const { return slip_; }
    /// 5.402: per-section water volume fraction of the PIPE (alpha * water),
    /// the phase velocities of the split liquid, and the oil-to-water slip sW.
    /// All zero/empty unless waterPhase{} is declared.
    std::vector<double> cellWaterHoldup() const
    {
        return cfg_.waterPhaseOn ? cellWaterLayerHoldup() : std::vector<double>();
    }
    std::vector<double> cellWaterVelocity() const
    {
        return cfg_.waterPhaseOn ? cellWaterPhaseVelocity() : std::vector<double>();
    }
    std::vector<double> cellOilVelocity() const
    {
        return cfg_.waterPhaseOn ? cellOilPhaseVelocity() : std::vector<double>();
    }
    std::vector<double> cellWaterSlip() const
    {
        return cfg_.waterPhaseOn ? waterSlip_ : std::vector<double>();
    }
    /// 5.532 (WATMOMP): the independent water-momentum state and the step's
    /// per-section diagnostics - the water velocity state, the driving
    /// pressure gradient -dp/dx, the signed water wall-friction gradient, the
    /// closure liquid velocity the split is constrained to, and the mixture
    /// velocity level the step started from / landed on. All empty / zero
    /// unless waterPhase{ waterMomentum true; } is declared.
    std::vector<double> cellWaterMomentumVelocity() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum))
            return std::vector<double>();
        return waterVel_;
    }
    std::vector<double> cellWaterMomentumPressureGradient() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum))
            return std::vector<double>();
        return waterMomP_;
    }
    std::vector<double> cellWaterMomentumFriction() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum))
            return std::vector<double>();
        return waterMomF_;
    }
    std::vector<double> cellWaterMomentumLiquidVelocity() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.waterMomentum))
            return std::vector<double>();
        return waterMomL_;
    }
    double waterMomentumVmOld() const { return waterMomVmOld_; }
    double waterMomentumVmNew() const { return waterMomVmNew_; }
    /// 5.530 (THCONS): the independent oil and gas phase holdups of the
    /// three-phase conservation mode (water is cellWaterHoldup). Both empty
    /// unless waterPhase{ threePhaseConservation true; } is declared.
    std::vector<double> cellOilHoldup() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.threePhaseConservation))
            return std::vector<double>();
        std::vector<double> v(static_cast<std::size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i)
            v[static_cast<std::size_t>(i)] = alpha_[i] * (1.0 - water_[i]);
        return v;
    }
    std::vector<double> cellGasHoldup() const
    {
        if (!(cfg_.waterPhaseOn && cfg_.waterPhase.threePhaseConservation))
            return std::vector<double>();
        std::vector<double> v(static_cast<std::size_t>(n_), 0.0);
        for (int i = 0; i < n_; ++i)
            v[static_cast<std::size_t>(i)] = 1.0 - alpha_[i];
        return v;
    }
    /// Thermodynamic section pressure from the gas EOS (p = rhoG gasR T),
    /// Pa; zeros unless the EOS is on. This is the transported density's
    /// pressure, not the hydraulic loss profile (see nodePressure()).
    std::vector<double> cellPressure() const;
    std::vector<double> cellTemperature() const { return T_; }
    /// 5.521 (HTC): the per-section internal wall film coefficient h_mix
    /// (W/(m2 K)) of the last thermal step, one entry per section; empty
    /// unless thermal{} declares the opt-in htc{} block.
    std::vector<double> cellHtc() const
    {
        return (cfg_.thermalOn && cfg_.thermal.htcOn) ? htc_
                                                      : std::vector<double>();
    }
    /// 5.567 (HTCREG): the flow-pattern-map verdicts of the last thermal
    /// step, one per section: the Mukherjee-Brill regime (0 stratified,
    /// 1 annular/mist, 2 slug, 3 bubble) and the film pattern it selected
    /// (0 mixed, 1 stratified, 2 annular). Empty unless htcPattern == 5.
    std::vector<int> cellHtcMapRegime() const
    {
        return (cfg_.thermalOn && cfg_.thermal.htcOn
                && cfg_.thermal.htcPattern == 5)
                   ? htcMapRegime_ : std::vector<int>();
    }
    std::vector<int> cellHtcMapPattern() const
    {
        return (cfg_.thermalOn && cfg_.thermal.htcOn
                && cfg_.thermal.htcPattern == 5)
                   ? htcMapPattern_ : std::vector<int>();
    }
    /// This step's face liquid volume flux F and face gas volume flux G
    /// (the transport step's own face values, n_+1 entries each; the
    /// model's identity F + G = vM closes exactly on every face). Empty
    /// before the first transport step. The report layer emits them so an
    /// independent checker can assert the identity from the report alone.
    std::vector<double> faceLiquidFlux() const { return liquidFaceFlux_; }
    std::vector<double> faceGasVolumeFlux() const { return gasFaceFlux_; }
    /// 5.530 (THCONS): the independent phase face volume fluxes of the last
    /// transport step (oil, water, gas; n_+1 entries each), populated only
    /// in the opt-in three-phase conservation mode and empty otherwise.
    std::vector<double> faceOilFlux() const { return faceOilFlux_; }
    std::vector<double> faceWaterFlux() const { return faceWaterFlux_; }
    std::vector<double> faceGasPhaseFlux() const { return faceGasPhaseFlux_; }
    /// 5.433 (T35 increment A): assembly of the fully-implicit main
    /// pressure-velocity(-holdup-mass) system - the block-tridiagonal shape
    /// solveBlockTridiagonal consumes. Unknowns per cell i are the block
    /// X[4i..4i+3] = [uG, uL, alpha, gasMass]; Xold is the same layout at the
    /// previous time level; Xc carries the FROZEN coefficients (face slip,
    /// Godunov branch, upwind sides, drag and friction secants, all read
    /// through the same laws the explicit rows use). R is the implicit-Euler
    /// residual of the four rows (the exact nonlinear residual when Xc == X)
    /// and J is its derivative at X with Xc held fixed - the quasi-Newton
    /// matrix whose FD image is the increment-A self-check anchor.
    /// The mixture velocity vM (the drift-flux closure's carrier) is a
    /// GLOBAL mass-weighted chain average, so it cannot sit in the
    /// tridiagonal band; it enters exactly as a rank-one update: dvR is the
    /// column dR/dvM (nonzero only in the holdup and gas-mass rows, where
    /// the residual evaluates vM at X, live) and dvX the row dvM/dX at Xc
    /// (the analytic derivative of the mom/mass ratio). The Newton step
    /// (J + dvR dvX^T) dX = -R is then Sherman-Morrison from two block-
    /// Thomas solves - and this coupling is what makes the system a real
    /// pressure-velocity saddle point: without it the continuity rows are
    /// blind to velocity and the acoustic stiffness diverges (measured on
    /// the coarse dt=0.5 arm, 180 acoustic CFL).
    /// Degenerate cells (no liquid / no gas at Xc) carry the exact-limit
    /// replacement rows (uL-uG = 0 / uG-uL = 0, mG = 0).
    /// Public as the FD Jacobian test seam; no solver path calls it yet.
    /// saddle true (J1 / 5.449) prices dpdx from the LIVE iterate
    /// p(alpha, gasMass) and adds the exact momentum-row pressure columns;
    /// saddle false keeps the lagged old-time pressure verbatim.
    /// live true (5.485 / LIVECL) prices both phases' wall friction (Churchill
    /// on the live gas inventory density) and the interfacial drag (constant or
    /// Schiller-Naumann) at the iterate X and carries their exact columns
    /// (duG, duL, dalpha, dmG); the holdup/gas-mass flux branches and the
    /// upwind sides stay frozen at Xc.
    void assembleImplicitPV(double dt,
                            const std::vector<double>& X,
                            const std::vector<double>& Xold,
                            const std::vector<double>& Xc,
                            std::vector<double>& R,
                            BlockTridiagonal& J,
                            std::vector<double>& dvR,
                            std::vector<double>& dvX,
                            bool saddle = false,
                            bool live = false) const;
    /// 5.548 (FULLCPL, P0-1): the five-row fully-coupled assembly the opt-in
    /// `sixEquation{ fullyCoupled true; }` arm solves. Same block-tridiagonal
    /// shape as assembleImplicitPV but with block size 5: per cell
    /// X[5i..5i+4] = [uG, uL, alpha, gasMass, T] and rows R1/R2 (the two
    /// phase-momentum rows with the LIVE ideal-gas pressure gradient
    /// p(alpha, mG, T) and its exact dp/dalpha, dp/dmG, dp/dT columns),
    /// R3 (holdup), R4 (gas mass) and R5 (the section energy row matching
    /// thermalStep's conservative receive-capacity form: capacity storage,
    /// wall exchange kw (T - tw), phase enthalpy advection on the step's
    /// own face volume fluxes with the upwind donor frozen at Xc, and the
    /// interphase transfer's latent heat L Gamma area). The mixture
    /// velocity vM is still the global chain average carried as the exact
    /// rank-one update (dvR/dvX sized 5n). Every closure branch (limiter,
    /// convection, liveClosures, interphase momentum, limiter boundary
    /// reconstruction) mirrors assembleImplicitPV; the only new unknown is T
    /// (its columns in R1/R2 through dpdx and in R5, and its row couplings
    /// to alpha/mG through the capacity and the latent source). Called only
    /// when sixEquation.fullyCoupled is true; no existing path calls it.
    void assembleFullyCoupled(double dt,
                              const std::vector<double>& X,
                              const std::vector<double>& Xold,
                              const std::vector<double>& Xc,
                              std::vector<double>& R,
                              BlockTridiagonal& J,
                              std::vector<double>& dvR,
                              std::vector<double>& dvX,
                              bool live) const;
    /// Hydrate volume fraction of the liquid+hydrate slurry per section;
    /// zeros unless the hydrate{} block is present.
    std::vector<double> cellHydrate() const { return hydrate_; }
    /// 5.187 (F-class): the TRANSIENT flow-assurance risk readout of this pipe,
    /// priced from the state the last step left. Three read-only channels,
    /// exactly the steady P22 report's laws (5.159) applied to a transient
    /// frame:
    ///   * erosion -- API RP 14E Ve = C / sqrt(rho_m) in its published field
    ///     convention, at the section of worst vm/Ve, plus the count of
    ///     sections over the limit;
    ///   * hydrate -- the declared Clausius-Clapeyron dissociation line
    ///     priced at each section's own EOS pressure and temperature, worst
    ///     subcooling Teq - T and its band (this is the NON-BLOCKING hydrate
    ///     reading: it enters no hydraulic term);
    ///   * corrosion -- the declared CO2/H2S mole fractions at the highest
    ///     section pressure, against the declared Pa bands; sour at the
    ///     published 0.5 psia = 3447 Pa H2S partial-pressure line.
    /// Every number is a report: no term of the momentum, holdup, mass or
    /// energy rows reads it, so a declared report is hydraulically inert.
    TwoFluidRiskReadout riskReadout() const;
    /// Deposited (solid) wax volume fraction of the liquid per section;
    /// zeros unless the wax{} block is present. The dissolved wax is a
    /// per-cell store, so the checker reads the equilibrium saturation from
    /// the reported section temperature, not from a transported field.
    std::vector<double> cellWax() const { return wax_; }
    /// 5.474 (F3): deposited (solid) freezeout volume fraction per section;
    /// zeros unless freezeout{} is declared.
    std::vector<double> cellFreezeout() const { return freeze_; }
    /// 5.474 (F3): last equilibrium solubility x_sat(T) per section and the
    /// supersaturation ratio S = z/x_sat; report-only, zeros until the first
    /// step.
    std::vector<double> cellFreezeoutSaturation() const { return freezeSat_; }
    std::vector<double> cellFreezeoutSupersaturation() const
    {
        return freezeSup_;
    }
    /// Equilibrium wax saturation mole fraction x_sat the last waxStep
    /// priced per section (Coutinho activity arm when declared, ideal
    /// van't Hoff otherwise); zeros until the first step. Report-only
    /// column, printed only under wax{ activity yes; }.
    std::vector<double> cellWaxSaturation() const { return waxSat_; }
    /// Effective wall-shear diameter per section (5.98). Equals the declared
    /// bore everywhere unless wax{ feedback yes; } is declared, in which case
    /// d_eff = D sqrt(1 - w).
    std::vector<double> cellEffectiveDiameter() const { return dEff_; }
    /// 5.227: hydrate deposition layer thickness per section, m (blockage on);
    /// zeros unless the blockage{} block is present. The bore reads
    /// d_eff = d_deposit - 2 * delta.
    std::vector<double> cellBlockageThickness() const { return blockage_; }
    /// 5.227: 1 while a bridging plug (h >= packingFraction somewhere) holds
    /// the mixture velocity at zero (blockage on).
    bool blocked() const { return blocked_; }
    /// 5.230: the wall temperature the last thermal step actually saw, per
    /// section, K (ambientSchedule on); zeros unless the block is declared.
    std::vector<double> cellWallTemperature() const { return wallTUsed_; }
    // 5.534 (THPHASE): phase temperatures and phase-thermal diagnostics;
    // vectors are sized only when thermal phaseThermal is enabled.
    std::vector<double> cellLiquidTemperature() const { return Tl_; }
    std::vector<double> cellGasTemperature() const { return Tg_; }
    std::vector<double> cellPhaseGain() const { return phaseGain_; }
    std::vector<double> cellPhaseWallHeat() const { return phaseHeat_; }
    /// 5.568 (PHASEFLASH): per-cell bubble and dew temperatures (K) of the
    /// last phaseThermal step when `saturationFlash true`; empty otherwise.
    std::vector<double> cellBubbleTemperature() const
    {
        return (cfg_.thermalOn && cfg_.thermal.phaseThermalOn
                && cfg_.thermal.phaseThermalSaturationFlash)
                   ? phaseTsatB_ : std::vector<double>();
    }
    std::vector<double> cellDewTemperature() const
    {
        return (cfg_.thermalOn && cfg_.thermal.phaseThermalOn
                && cfg_.thermal.phaseThermalSaturationFlash)
                   ? phaseTsatD_ : std::vector<double>();
    }
    double phaseHeatRate() const { return phaseHeatRate_; }
    /// 5.272: hydrate kinetics deposition layer thickness per section, m
    /// (hydrateDeposit on); zeros unless the block is declared. The bore
    /// reads d_eff = d_deposit - 2 * delta (the 5.227 channel).
    std::vector<double> cellHydrateDeposit() const { return hydDep_; }
    /// 5.272: the subcooling the deposition kinetics see per section, K
    /// (hydrateDeposit on); empty unless the block is declared. It is the
    /// same inhibited equilibrium line the hydrate{} step reads.
    std::vector<double> cellKineticSubcooling() const
    {
        if (!cfg_.hydrateDepositOn) return {};
        const std::vector<double> p = cellPressure();
        std::vector<double> t(n_);
        for (int i = 0; i < n_; ++i)
            t[i] = equilibriumTemperatureInhibited(p[i], i)
                 - sectionTemperature(i);
        return t;
    }
    /// 5.273: wax BP deposition layer thickness per section, m (waxDeposit
    /// on); zeros unless the block is declared.
    std::vector<double> cellWaxDeposit() const { return waxDep_; }
    /// 5.273: the clamped temperature drive the deposition step used per
    /// section (waxDeposit on); empty unless the block is declared.
    std::vector<double> cellWaxDepositDrive() const
    {
        return cfg_.waxDepositOn ? waxDrv_ : std::vector<double>();
    }
    /// 5.273: the section temperature the deposition step priced the drive
    /// at, K (waxDeposit on); empty unless the block is declared.
    std::vector<double> cellWaxDepositTemperature() const
    {
        return cfg_.waxDepositOn ? waxT_ : std::vector<double>();
    }
    /// 5.274: the AFT titration readout - the cumulative titrant volume
    /// fraction and the deposited fraction on the declared curve (empty
    /// pair unless asphalteneTitration{} is declared).
    std::vector<double> titrationReadout() const
    {
        if (!cfg_.asphalteneTitrationOn) return {};
        return {titrV_, titrW_};
    }
    /// 5.275: scale deposition layer thickness per section, m (scaleDeposit
    /// on); zeros unless the block is declared.
    std::vector<double> cellScaleDeposit() const { return scaleDep_; }
    /// 5.275: the saturation ratio Omega_i = IAP / Ksp(p_i) the deposition
    /// profile used per section (scaleDeposit on); empty unless declared.
    std::vector<double> cellScaleOmega() const
    {
        return cfg_.scaleDepositOn ? scaleOm_ : std::vector<double>();
    }
    /// 5.275: the section hydraulic pressure the deposition step priced Ksp
    /// at, Pa (scaleDeposit on); empty unless the block is declared.
    std::vector<double> cellScalePressure() const
    {
        return cfg_.scaleDepositOn ? scaleP_ : std::vector<double>();
    }
    /// 5.276: the incipient-suspension critical velocity per section, m/s
    /// (sandTransport on); empty unless the block is declared.
    std::vector<double> cellSandCriticalVelocity() const
    {
        if (!cfg_.sandTransportOn) return {};
        std::vector<double> v(n_);
        for (int i = 0; i < n_; ++i) v[i] = sandTransportVelocity(i);
        return v;
    }
    /// 5.276: suspended sand fraction of the cell volume per section
    /// (sandTransport on); zeros unless the block is declared.
    std::vector<double> cellSandSuspended() const { return stSand_; }
    /// 5.276: static bed fraction of the cell volume per section
    /// (sandTransport on); zeros unless the block is declared.
    std::vector<double> cellSandBed() const { return stBed_; }
    /// 5.278: the sand production readout of the frame just taken - the
    /// pipe-total release rate (kg/s), the cumulative released mass (kg)
    /// and the section of largest release per unit arc (ties: the lowest
    /// index); zeros while sandProduction{} is undeclared.
    double sandProductionRate() const
    {
        return cfg_.sandProductionOn ? spRate_ : 0.0;
    }
    double sandProductionCum() const
    {
        return cfg_.sandProductionOn ? spCum_ : 0.0;
    }
    int sandProductionMaxSeg() const
    {
        return cfg_.sandProductionOn ? spMaxSeg_ : 0;
    }
    /// 5.278: the cell-centre hydraulic pressure the production step priced
    /// the drawdown at, Pa (sandProduction on); empty unless declared.
    std::vector<double> cellSandProductionPressure() const
    {
        return cfg_.sandProductionOn ? spP_ : std::vector<double>();
    }
    /// 5.277: the synthetic periodic slug train statistics (empty readout
    /// unless slugStats{} is declared).
    TwoFluidSlugStatsReadout slugStatsReadout() const
    {
        TwoFluidSlugStatsReadout r;
        if (!cfg_.slugStatsOn) return r;
        r.count = slugStatCount_;
        r.firstT = slugStatFirst_;
        r.lastT = slugStatLast_;
        if (slugStatCount_ >= 2)
        {
            r.period = (r.lastT - r.firstT) / (slugStatCount_ - 1);
            r.length = cfg_.slugStats.velocity * r.period;
            r.frequency = 1.0 / r.period;
        }
        return r;
    }
    /// Deposited asphaltene volume fraction per section (5.99); zeros unless
    /// the asphaltene{} block is present. Wall-bound local field.
    std::vector<double> cellAsphaltene() const { return asph_; }
    /// Deposited CaCO3 scale volume fraction per section (5.99); zeros unless
    /// the scale{} block is present. Wall-bound local field.
    std::vector<double> cellScale() const { return scale_; }
    /// 5.515: calcite saturation index SI = log10(IAP / Ksp(T)) the last
    /// scale step evaluated per section (scale{} model pwp only); empty when
    /// the kinetic model is not selected.
    std::vector<double> cellScaleSI() const
    {
        return cfg_.scaleOn && cfg_.scale.model == 1 ? scaleSI_
                                                     : std::vector<double>();
    }
    /// 5.515: net PWP surface rate r_f (1 - 10^(2/3 SI)) per section in
    /// mmol cm^-2 s^-1, positive = dissolution, negative = precipitation
    /// (scale{} model pwp only); empty when the kinetic model is not selected.
    std::vector<double> cellScaleRate() const
    {
        return cfg_.scaleOn && cfg_.scale.model == 1 ? scaleRate_
                                                     : std::vector<double>();
    }
    /// Droplet fraction of the liquid per section (entrainment on);
    /// zeros unless the entrainment{} block is present.
    std::vector<double> cellEntrained() const { return entrained_; }
    /// Inhibitor mass fraction of the liquid per section (inhibitor on);
    /// zeros unless the inhibitor{} block is present.
    std::vector<double> cellInhibitor() const { return inhibitor_; }
    /// O4 (5.163): rigorous inhibited equilibrium temperature
    /// T_eq(p_i, w_i) per section; EMPTY unless inhibitorEquilibrium{} is
    /// declared (the undeclared path reports no columns at all).
    std::vector<double> cellEquilibriumTemperature() const
    {
        std::vector<double> t;
        if (!cfg_.inhibitorEquilibriumOn) return t;
        const std::vector<double> p = cellPressure();
        t.resize(n_);
        for (int i = 0; i < n_; ++i)
            t[i] = rigorousEquilibriumTemperature(p[i], i);
        return t;
    }
    /// Subcooling dT_sub = T_eq - T_i the kinetics see per section
    /// (5.163); empty unless inhibitorEquilibrium{} is declared.
    std::vector<double> cellSubcooling() const
    {
        std::vector<double> t = cellEquilibriumTemperature();
        if (t.empty()) return t;
        for (int i = 0; i < n_; ++i) t[i] -= sectionTemperature(i);
        return t;
    }
    /// Suspended sand volume fraction of the liquid per section (sand on);
    /// zeros unless the sand{} block is present.
    std::vector<double> cellSand() const { return sandFrac_; }
    /// Static bed fraction of the cell's total volume per section (sand
    /// on); zeros unless the sand{} block is present.
    std::vector<double> cellBed() const { return bed_; }
    /// Cumulative suspended-sand volume (m3/m3 summed over cells and steps)
    /// that the transport step routed into the bed because alpha*S exceeded
    /// the bath. Zero when the clamp never fires; the report prints it only
    /// when it is non-zero, so a silently parameterised case cannot grow one.
    double sandClampToBed() const { return sandClampToBed_; }
    double endSand(bool atInlet) const
    {
        return cfg_.sandOn ? (atInlet ? sandFrac_[0] : sandFrac_[n_ - 1])
                           : 0.0;
    }
    /// G1: true when a composition{} feed was declared (the liquid carries
    /// a transported mole-fraction vector and every cell is PR-flashed).
    bool compositionOn() const { return cfg_.compositionOn; }
    /// J3 (5.451): the declared interphase mass-transfer relaxation time.
    bool massTransferOn() const { return cfg_.massTransferOn; }
    double massTransferTau() const { return cfg_.massTransferTau; }
    int compositionCount() const
    {
        return static_cast<int>(cfg_.compositionNames.size());
    }
    const std::vector<std::string>& compositionNames() const
    {
        return cfg_.compositionNames;
    }
    /// 5.516 (FLUIDZONE): the declared initial fluid zones along the line;
    /// empty unless composition{ zones { ... } } was declared.
    const std::vector<TwoFluidZone>& compositionZones() const
    {
        return cfg_.compositionZones;
    }
    /// Mole fraction of component k (declared order) per section; empty
    /// unless composition{} is declared. k = N - 1 is the closed fraction
    /// 1 - sum of the transported ones.
    std::vector<double> cellComposition(int k) const;
    /// PR flash vapour fraction (mole basis) per section - the per-cell
    /// flash DIAGNOSTIC of the transported composition at the cell's own
    /// (T, p); empty unless composition{} is declared. By default it feeds the
    /// report only. With composition{ flashFeedback true; } (5.431) the flash's
    /// no-slip homogeneous mixture density is what mixtureRhoCell() returns.
    std::vector<double> cellVaporFraction() const
    {
        return cfg_.compositionOn ? compBeta_ : std::vector<double>();
    }
    /// PR liquid / vapour phase mass densities (kg/m3) of the same flash;
    /// empty unless composition{} is declared.
    std::vector<double> cellFlashLiquidDensity() const
    {
        return cfg_.compositionOn ? compRhoL_ : std::vector<double>();
    }
    std::vector<double> cellFlashGasDensity() const
    {
        return cfg_.compositionOn ? compRhoG_ : std::vector<double>();
    }
    /// 5.431 (T33): the no-slip homogeneous mixture density the flash feeds
    /// into the equations (liveFlash recipe, 1/(wL/rhoL + wV/rhoG)); empty
    /// unless composition{} is declared. Zero cells where feedback is off.
    std::vector<double> cellFlashMixtureDensity() const
    {
        return cfg_.compositionOn ? compRhoMix_ : std::vector<double>();
    }
    /// 5.483 (REALEOS): true when composition{ eos pengRobinson; } was declared
    /// (the transient gas phase is priced by the PR EOS, not p = rhoG gasR T).
    bool compositionRealGas() const
    {
        return cfg_.compositionOn && cfg_.compositionRealGas;
    }
    /// 5.517 (EOSCPL): true when composition{ eos pengRobinson; coupledFlash
    /// true; } was declared (the per-cell flash-pressure loop is solved to its
    /// fixed point instead of lagging y one step).
    bool compositionCoupledFlash() const
    {
        return cfg_.compositionOn && cfg_.compositionRealGas
            && cfg_.compositionCoupledFlash;
    }
    /// 5.550 (GASCOMP): true when composition{ gasComposition true; } declared.
    bool compositionGasPhaseOn() const
    {
        return cfg_.compositionOn && cfg_.compositionGasPhase;
    }
    /// 5.550: the gas-phase component MASS fractions of the cell (all N
    /// components, the last closing by 1 - sum); empty unless gasComposition.
    std::vector<double> cellGasMassComposition(int k) const;
    /// 5.549 (TFLZONE): true when a transient fluidZones{} block was declared.
    bool fluidZonesOn() const { return !cfg_.fluidZones.empty(); }
    /// 5.655 (P1-1): cross-zone mixing, interface front and pipe inventory
    /// diagnostics for the transported composition (requires composition{} or
    /// fluidZones{}; empty state when zoneTracking{} is absent).
    struct ZoneTrackingState
    {
        double mixMean = 0;
        double mixMax = 0;
        double liquidInventory = 0;
        double gasInventory = 0;
        std::vector<double> zoneLiquid;
        std::vector<double> zoneGas;
        std::vector<double> fronts;
    };
    ZoneTrackingState zoneTracking() const;
    bool zoneTrackingOn() const { return cfg_.compositionOn && cfg_.zoneTracking.enabled; }
    /// 5.549: the declared transient fluid zones (empty unless declared).
    const std::vector<TwoFluidFluidZone>& fluidZones() const
    {
        return cfg_.fluidZones;
    }
    /// 5.552 (ZONEPVT): true when at least one transient fluid zone declares
    /// a two-phase tabulated PVT table.
    bool tabulatedFluidZonesOn() const;
    /// 5.552: the tabulated phase state of a section (false unless the section
    /// lies in a tabulated zone); priced from the cell's own inventory.
    struct CellTabulatedPvt
    {
        bool on = false;
        double p = 0.0;     // Pa, inverted from the gas inventory density
        double rhoG = 0.0;  // kg/m3, table rhoG at p (clamped at the ends)
        double rhoL = 0.0;  // kg/m3, table rhoL at p
        double muL = 0.0;   // Pa s, table muL at p
        double muG = 0.0;   // Pa s, table muG at p
    };
    CellTabulatedPvt cellTabulatedPvt(int i) const;
    /// 5.549: the per-section coupled-flash route actually in force (the
    /// zone's override where a zone covers the section, else the case-level
    /// composition.coupledFlash). False outside composition eos pengRobinson.
    bool coupledFlashAtCell(int i) const;
    /// 5.549: true when at least one section runs the coupled flash route.
    bool compositionCoupledActive() const;
    /// 5.518 (BLACKOIL): true when the transient blackOil{} block was declared.
    bool blackOilOn() const { return cfg_.blackOilOn; }
    /// 5.518: the declared black-oil stream (prices per cell at the cell T).
    const pvt::BlackOilFluid& blackOilFluid() const
    {
        return cfg_.blackOilFluid;
    }
    double blackOilRelaxation() const { return cfg_.blackOilRelaxation; }
    /// 5.520 (BLACKVISC): true when the black-oil viscosity feedback into
    /// the wall friction / drag closures was declared.
    bool blackOilViscosityFeedback() const
    {
        return cfg_.blackOilViscosityFeedback;
    }
    /// 5.518: the black-oil PVT state a cell's closure prices at its own
    /// pressure and temperature (inventory gas density, pressure, flash-free
    /// correlation props and the volume-weighted liquid density/viscosity).
    /// All zero/false when the black-oil block is off.
    struct CellBlackOilState
    {
        bool on = false;
        double p = 0.0;       // Pa, inverted from rhoG
        double rhoG = 0.0;    // kg/m3, cell gas inventory density
        double bo = 0.0;      // rm3/sm3 oil
        double rs = 0.0;      // sm3/sm3 dissolved gas
        double bg = 0.0;      // rm3/sm3 free gas
        double pb = 0.0;      // Pa, stream bubble point
        double z = 1.0;       // free-gas deviation factor
        double freeGas = 0.0; // sm3/sm3 free gas
        double rhoOil = 0.0;
        double rhoWater = 0.0;
        double rhoL = 0.0;
        double muOil = 0.0;
        double muGas = 0.0;
        double muL = 0.0;
    };
    CellBlackOilState cellBlackOilState(int i) const;
    /// 5.483: the transient real-gas cell state the closure prices: the actual
    /// gas mass density rhoG = gasMass/((1 - alpha) dx) and the liquid density
    /// the holdup inertia and the interphase exchange read (the last flash's
    /// liquid density where it found one, the declared fluid.rhoL where the
    /// flash is vapour-only). Both zero when the real-gas closure is off.
    struct CellRealGasState
    {
        double rhoG = 0.0;
        double rhoL = 0.0;
    };
    CellRealGasState cellRealGasState(int i) const;
    /// 5.483: the gas-phase mole fractions y of the cell's last flash in the
    /// declared component order (k < N - 1 stored; the last closes by 1 - sum);
    /// empty unless composition{ eos pengRobinson; } is declared.
    std::vector<double> cellGasComposition(int k) const;
    /// 5.458 (C1): true when composition{ threePhase true; } was declared.
    bool compositionThreePhase() const { return cfg_.compositionThreePhase; }
    /// The aqueous component's index in the declared composition order, else -1.
    int compositionWaterIndex() const
    {
        return cfg_.compositionThreePhase ? cfg_.compositionWaterIndex : -1;
    }
    /// 5.458 (C1): one cell's resolved three-phase state from the last flash;
    /// all-zero when threePhase is off (the arrays are never even sized).
    struct CellPhaseWater
    {
        double betaV = 0.0, betaO = 0.0, betaW = 0.0; // phase mole fractions
        double wV = 0.0, wO = 0.0, wW = 0.0;           // water mole fraction per phase
        double balance = 0.0;                          // component-balance residual
    };
    CellPhaseWater cellPhaseWater(int i) const
    {
        CellPhaseWater r;
        if (!cfg_.compositionThreePhase || i < 0
            || i >= static_cast<int>(compBetaW_.size()))
            return r;
        r.betaV = compBeta_[i];
        r.betaO = compBetaO_[i];
        r.betaW = compBetaW_[i];
        r.wV = compWvap_[i];
        r.wO = compWoil_[i];
        r.wW = compWaqua_[i];
        r.balance = compBalance_[i];
        return r;
    }
    /// Component k of the state at an end (junction mixing); k = N - 1 is
    /// the closed fraction.
    double endComposition(int k, bool atInlet) const
    {
        if (!cfg_.compositionOn)
            return 0.0;
        const int i = atInlet ? 0 : n_ - 1;
        if (k < static_cast<int>(compZ_.size()))
            return compZ_[k][i];
        double s = 0.0;
        for (const std::vector<double>& zc : compZ_)
            s += zc[i];
        return 1.0 - s;
    }
    /// Effective Newtonian liquid viscosity per section (emulsion on): the
    /// mixing law on the transported water cut; zeros unless emulsion{} is
    /// declared.
    std::vector<double> cellLiquidViscosity() const
    {
        if (!cfg_.emulsionOn) return std::vector<double>();
        std::vector<double> mu(n_);
        for (int i = 0; i < n_; ++i) mu[i] = liquidViscosityAt(i);
        return mu;
    }
    /// 5.531 (EMULRHEO): gated per-section reports of the emulsion
    /// constitutive closure. Each returns an empty vector unless its
    /// sub-model is declared (`yieldStress > 0`, `elasticOn`, `solidsOn`).
    std::vector<double> cellEmulsionYieldStress() const
    {
        if (!emulsionRheologyOn()
            || !(cfg_.emulsion.rheology.yieldStress > 0))
            return std::vector<double>();
        std::vector<double> t(n_);
        for (int i = 0; i < n_; ++i) t[i] = emulsionYieldStressAt(i);
        return t;
    }
    std::vector<double> cellEmulsionElasticStress() const
    {
        if (!emulsionRheologyOn() || !cfg_.emulsion.rheology.elasticOn)
            return std::vector<double>();
        return elastic_;
    }
    std::vector<double> cellEmulsionSolids() const
    {
        if (!emulsionRheologyOn() || !cfg_.emulsion.rheology.solidsOn)
            return std::vector<double>();
        return solid_;
    }
    /// 5.527 (GLTRANS): the injection cell of the declared gas lift (the cell
    /// whose interval contains `at`; -1 when gasLift{} is not declared) and
    /// the live casing/valve state of the last step: casing pressure Pc
    /// (Pa absolute), injection mass rate through the port (kg/s), the valve
    /// open/choked bits and the total injected mass (kg). Zeroed/false unless
    /// gasLift{} is declared.
    int gasLiftCell() const { return gasLiftCell_; }
    double gasLiftCasingPressure() const { return gasLiftPc_; }
    double gasLiftInjectionRate() const { return gasLiftRate_; }
    double gasLiftCumulativeMass() const { return gasLiftCum_; }
    bool gasLiftValveOpen() const { return gasLiftOpen_; }
    bool gasLiftChoked() const { return gasLiftChoked_; }
    /// Slug bodies in the current holdup field: maximal runs of sections
    /// with alpha >= alphaThreshold and length >= minLength, in flow
    /// order (empty unless the slug{} block is present). See TwoFluidSlug.
    std::vector<TwoFluidSlugBody> slugBodies() const;
    /// O2 (5.161): the live Lagrangian slug objects in flow order (empty
    /// unless the slugTracking{} block is present). See
    /// TwoFluidSlugTracking.
    const std::vector<TwoFluidSlugTrack>& slugTracks() const
    {
        return slugTracks_;
    }
    /// 5.533 (SLUGCAP): the live captured slug objects in flow order (empty
    /// unless the slugCapture{} block is present and enabled). See
    /// TwoFluidSlugCapture.
    const std::vector<TwoFluidSlugCap>& slugCaps() const
    {
        return slugCaps_;
    }
    /// 5.533 (SLUGCAP): the capture event journal (INIT/MERGE/OUT/DISSOLVE)
    /// in occurrence order; empty unless slugCapture{} is enabled.
    const std::vector<TwoFluidSlugCapEvent>& slugCapEvents() const
    {
        return slugCapJournal_;
    }
    /// E7b (5.182): the SLUG/FILM cell partition (1 = the cell centre lies
    /// inside a live tracked slug span, 0 = film), all-zero unless
    /// slugTracking{} is present AND zoning was declared. See
    /// TwoFluidSlugTracking.zoning.
    std::vector<int> cellZones() const;
    /// O3 (5.162): the live purge wave state (phase, front, cap, head,
    /// cycle count, purged volume); zeroed unless purgeWave{} is declared.
    /// See the TwoFluidPurgeWave documentation.
    const TwoFluidPurgeState& purgeState() const { return purgeState_; }
    /// O3 (5.162): the TRIGGER/COMPLETE event journal (empty unless the
    /// purgeWave{} block is declared and enabled).
    const std::vector<TwoFluidPurgeEvent>& purgeEvents() const
    {
        return purgeJournal_;
    }
    /// E6 (5.176): the live pig state (position, velocity, piled front,
    /// released volume); zeroed/unlaunched unless pigging{} is declared.
    /// See TwoFluidPigging for the model boundary and discrete law.
    const TwoFluidPigState& pigState() const { return pigState_; }
    /// E6 (5.176): the ARRIVE event journal (empty unless pigging{} is
    /// declared and the pig reached its end arc).
    const std::vector<TwoFluidPigEvent>& pigEvents() const
    {
        return pigJournal_;
    }
    /// E7c (5.183): the linear acoustic pressure perturbation p'(t, x_i)
    /// per section, Pa (empty unless acoustics{} is declared and enabled).
    /// A REPORT-only linear perturbation field: it never enters the
    /// momentum, holdup or EOS density fields, so the reported EOS `p`
    /// column keeps meaning p = rhoG gasR T exactly. See the class
    /// documentation for the model boundary.
    std::vector<double> cellAcousticPressure() const
    {
        return cfg_.acousticsOn ? pA_ : std::vector<double>();
    }
    /// E7c (5.183): the face-staggered acoustic velocity u'(t, face_j),
    /// m/s, one entry per face (size sections + 1; face 0 = inlet end,
    /// face sections = outlet end; empty unless acoustics{} is declared
    /// and enabled). The velocity the pressure rows were advanced with.
    std::vector<double> faceAcousticVelocity() const
    {
        return cfg_.acousticsOn ? uA_ : std::vector<double>();
    }
    /// 5.454 (J6): the acoustic field's LIVE mixture density per cell, kg/m3
    /// (empty unless acoustics{} declares nonlinear true). This is the
    /// conserved variable of the finite-amplitude arm; on a closed cavity the
    /// arc-integral of it is invariant to round-off.
    std::vector<double> cellAcousticDensity() const
    {
        return (cfg_.acousticsOn && cfg_.acoustics.nonlinear)
                   ? rhoA_ : std::vector<double>();
    }
    /// 5.454 (J6): the ABSOLUTE pressure of the acoustic parcel, Pa (empty
    /// unless nonlinear true). pA keeps its meaning as the perturbation; this
    /// is the total the barotropic law prices the wave speed from.
    std::vector<double> cellAcousticTotalPressure() const
    {
        return (cfg_.acousticsOn && cfg_.acoustics.nonlinear)
                   ? pTA_ : std::vector<double>();
    }
    /// 5.454 (J6): the LIVE small-signal wave speed of the acoustic parcel,
    /// m/s (empty unless nonlinear true) - c^2 = dp/drho of the cell's own
    /// barotropic law, equal to the linear arm's Wood speed at the anchor.
    std::vector<double> cellAcousticSpeed() const
    {
        return (cfg_.acousticsOn && cfg_.acoustics.nonlinear)
                   ? aA_ : std::vector<double>();
    }
    /// 5.229 (H1b): the per-cell gas phase velocity uG (m/s), the six-equation
    /// momentum row's own state (empty unless sixEquation{} is declared and
    /// enabled). The closure slip `s` column keeps its meaning; these are the
    /// DISTRIBUTED phase velocities behind it.
    std::vector<double> cellGasVelocity() const
    {
        return cfg_.sixEquationOn ? uG_ : std::vector<double>();
    }
    /// 5.229 (H1b): the per-cell liquid phase velocity uL (m/s) (empty unless
    /// sixEquation{} is declared and enabled).
    std::vector<double> cellLiquidVelocity() const
    {
        return cfg_.sixEquationOn ? uL_ : std::vector<double>();
    }
    /// Slug tracking events (GEN/MERGE/OUT) in occurrence order, so the
    /// app can report every event even between two sampled frames.
    const std::vector<TwoFluidSlugTrackEvent>& slugTrackEvents() const
    {
        return slugTrackJournal_;
    }
    /// Low-point pooling map of the chain's elevation profile: each dip's
    /// basin inventory, geometric spill capacity and fill fraction, with the
    /// spill-fill initiation verdict (empty unless the terrain{} block is
    /// present). See TwoFluidTerrain.
    std::vector<TwoFluidTerrainDip> terrainDips() const;
    /// D6 increment 2: the captured terrain slug lumps, one per dip in flow
    /// order (empty unless terrain{ slugVelocity > 0 } is declared). See
    /// TwoFluidTerrainSlug.
    std::vector<TwoFluidTerrainSlug> terrainSlugs() const;
    /// Number of slug discharges into the downstream reach so far (the cycle
    /// count witnessed by the checker); zero unless slug dynamics is on.
    int terrainDeposits() const { return terrainDeposits_; }
    /// Wall heat the sections absorb this step, W (positive = into the fluid);
    /// zero unless thermal is on.
    double wallHeatRate() const { return wallHeatRate_; }
    /// Enthalpy the inflow boundaries inject, W (transport + sources only).
    double inletHeatRate() const { return inletHeatRate_; }
    /// Radial formation node temperatures for section i (M+1 nodes, inner =
    /// bore wall, outer = far field); empty unless formation{} is present.
    std::vector<double> formationProfile(int i) const;
    /// Heat the formation rejects to the far field this step, W (positive =
    /// out of the formation); zero unless formation is on.
    double formationHeatRate() const { return formHeatRate_; }
    /// Heat the formation absorbs from the fluid this step, W (positive =
    /// into the formation); zero unless formation is on.
    double formationIntakeRate() const { return formIntakeRate_; }
    /// Rate of heat stored in the formation this step, W (= intake - far
    /// field rejection, exactly); zero unless formation is on.
    double formationStorageRate() const { return formStorageRate_; }
    /// Line-source rise of the far-field temperature this step, K (identically
    /// zero unless formation{ semiInfinite yes; } is declared).
    double formationFarRise() const { return formFarRise_; }

    // ---- junction support (used by TwoFluidNetwork) ----

    /// Bore area, m2.
    double area() const { return M_PI * diameter_ * diameter_ / 4.0; }
    /// Impose the mixture velocity for the next step (the network's
    /// coupled junction Newton owns the momentum equation of junction
    /// branches; the flag is consumed by the next step()).
    void setExternalMomentum(double vM)
    {
        externalMomentum_ = true;
        vM_ = vM;
    }
    /// Overwrite one end's boundary. The network rewrites the junction
    /// end every step: a fixed-pressure ghost at the mixed state for
    /// branches feeding the junction, or the imposed junction split
    /// (phaseRates with the mixed composition) for branches it supplies.
    void setInletBoundary(const TwoFluidBoundary& b) { cfg_.inlet = b; }
    void setOutletBoundary(const TwoFluidBoundary& b) { cfg_.outlet = b; }
    /// Fixed-pressure-style momentum residual at trial velocity u with
    /// the caller's signed driving difference folded in:
    ///   inertia (u - uOld)/dt - slipInertia + fr(u) + grav - dpDrive
    /// on the frozen holdup. The junction Newton assembles one row per
    /// pressure-driven branch from this.
    double momentumResidual(double dt, double u, double dpDrive) const;
    /// Natural magnitude of that residual (Newton tolerance anchor):
    /// inertia (|uOld| + 1)/dt + |grav| + 1.
    double momentumScale(double dt) const;

    // ---- distributed static wall (5.77 / A5 increment 3) ----

    /// The drop the yielded wall can hold without moving, Pa:
    ///   sum_i (4 dx_i / d) alpha_i tau_0.
    /// Only the liquid share of each cell's wall yields, so a gas cell
    /// contributes nothing and a non-uniform holdup field weights each
    /// section by its own arc length. At uniform alpha this is exactly the
    /// single-phase 4 tau_0 L / d of 5.49 scaled by alpha. Geometry and
    /// holdup only -- the threshold knows neither n nor K.
    double yieldThresholdPa() const;
    /// Static gravity head sum_i rho_m,i g sinT_i dx_i, Pa. The drive the
    /// static wall has to resist is dpDrive - this, the same quantity the
    /// momentum residual moves.
    double gravityHeadPa() const;
    /// Latch the held set ONCE at the start of a step (5.49): the decision
    /// reads the old velocity and the drive offered THEN, not the node
    /// pressures the same solve is moving. dpDrive = p(inlet) - p(outlet).
    void latchStaticHold(double dpDrive);
    /// A moving column under a sub-threshold drive has NO root on its own
    /// branch: friction is bounded below by the threshold there, so once
    /// the old velocity is small enough even u -> 0 cannot balance the
    /// drive. It parks at u = 0 for this step; the next step's latch
    /// (old velocity now zero) owns it from there. This is 5.49's
    /// `crossing` stated on the RESIDUAL, because the yielded wall law is
    /// not a function at u = 0 and a Newton differencing through zero
    /// would straddle the threshold jump (5.49's own frictionSlope note).
    bool yieldCrossing(double dt, double u, double dpDrive) const;
    /// Rate-driven and sealed pipes never hold: clear the flag so a pipe
    /// whose boundary is rewritten by a network cannot inherit a stale
    /// latch.
    void clearStaticHold() { held_ = false; }
    /// State at the given end (atInlet = face 0, else face n): the
    /// boundary-cell holdup/water/hydrate/temperature/gas density the
    /// junction mixing draws from, and the pipe's own phase volume
    /// fluxes there (feeding branches deliver these to the junction).
    double endAlpha(bool atInlet) const
    {
        return atInlet ? alpha_[0] : alpha_[n_ - 1];
    }
    double endWater(bool atInlet) const
    {
        return atInlet ? water_[0] : water_[n_ - 1];
    }
    double endHydrate(bool atInlet) const
    {
        return cfg_.hydrateOn ? (atInlet ? hydrate_[0] : hydrate_[n_ - 1])
                              : 0.0;
    }
    double endWax(bool atInlet) const
    {
        return cfg_.waxOn ? (atInlet ? wax_[0] : wax_[n_ - 1]) : 0.0;
    }
    double endEntrained(bool atInlet) const
    {
        return cfg_.entrainmentOn
                   ? (atInlet ? entrained_[0] : entrained_[n_ - 1])
                   : 0.0;
    }
    double endInhibitor(bool atInlet) const
    {
        return cfg_.inhibitorOn
                   ? (atInlet ? inhibitor_[0] : inhibitor_[n_ - 1])
                   : 0.0;
    }
    double endTemperature(bool atInlet) const
    {
        return cfg_.thermalOn ? (atInlet ? T_[0] : T_[n_ - 1])
                              : cfg_.temperature0;
    }
    double endGasDensity(bool atInlet) const
    {
        return atInlet ? cellGasDensity(0) : cellGasDensity(n_ - 1);
    }
    double endLiquidFlux(bool atInlet) const
    {
        return liquidFlux(atInlet ? alpha_[0] : alpha_[n_ - 1], 0.0);
    }
    double endGasVolumeFlux(bool atInlet) const
    {
        return gasVolumeFlux(atInlet ? alpha_[0] : alpha_[n_ - 1], 0.0);
    }
    /// The pipe's phase volume fluxes at an arbitrary holdup with its own
    /// (signed) mixture velocity - the junction split a supplied branch
    /// receives: F(aJ), G(aJ) with F + G = vM for every closure, so the
    /// volume balance survives the split exactly.
    double liquidFluxAt(double alpha) const { return liquidFlux(alpha, 0.0); }
    double gasVolumeFluxAt(double alpha) const
    {
        return gasVolumeFlux(alpha, 0.0);
    }

private:
    void momentumSolve(double dt);
    void slipStep(double dt);
    /// 5.402: one implicit-Euler step of the oil/water slip sW (see
    /// TwoFluidWaterPhase). Runs after the gas/liquid slip so it sees the same
    /// step's vM and holdup.
    void waterSlipStep(double dt);
    /// 5.532 (WATMOMP): one implicit-Euler step of the independent water-phase
    /// momentum row (see TwoFluidWaterPhase). Replaces waterSlipStep when
    /// waterPhase{ waterMomentum true; } is declared; runs after the gas/liquid
    /// slip so it sees the same step's vM, slip and holdup.
    void waterMomentumStep(double dt);
    double liquidRhoCell(int i) const; // 5.402: composition-weighted liquid
                                       // density; fluid.rhoL when off
    /// 5.229 (H1b): the distributed per-cell two-phase momentum rows that
    /// replace the lumped mixture row + slip relaxation when sixEquation{}
    /// is on; vM_ is then the arc-weighted mass-weighted mixture velocity.
    void sixEquationMomentumSolve(double dt);
    /// 5.433 (T35 increment B): the fully-implicit correction of the step.
    /// Damped block-Newton on assembleImplicitPV (Armijo line search on the
    /// scaled residual infinity norm, realizability clipping of alpha and
    /// gasMass, the rank-one mixture-velocity carrier differentiated at the
    /// live iterate), started COLD from Xold: at CFL > 1 the warm-up's
    /// transport overshoots and its spike is the worse basin (measured).
    /// Fatals on a singular pivot block or a non-converged iteration budget.
    /// Commits uG_/uL_/alpha_/gasMass_, the slip state, vM_ and the step's
    /// face fluxes. X*Old carry the previous time level (the implicit Euler
    /// reference the explicit step also started from).
    void sixEquationImplicitCorrect(double dt,
                                    const std::vector<double>& aOld,
                                    const std::vector<double>& mOld,
                                    const std::vector<double>& uGOld,
                                    const std::vector<double>& uLOld);
    /// 5.548 (FULLCPL, P0-1): the fully-coupled damped block-Newton driver on
    /// assembleFullyCoupled (block size 5, unknowns [uG, uL, alpha, gasMass,
    /// T]). Same Armijo/realizability/Sherman-Morrison protocol as
    /// sixEquationImplicitCorrect, with the temperature positivity guard on
    /// trial points; commits uG_/uL_/alpha_/gasMass_/T_, the slip state, vM_,
    /// the step's face fluxes (recomputeImplicitFaceFluxes), the transfer
    /// delta for the latent rider and the wall-heat report, and the
    /// ambient-schedule wall temperature stamp.
    /// 5.734 (PTCPL): with thermal phaseThermal the block widens to SIX
    /// unknowns [uG, uL, alpha, gasMass, Tl, Tg] - the two phase-energy rows
    /// replace the mixture row, the wall phase change rides the holdup /
    /// gas-mass rows through the frozen gam (freezePhaseChangeSources), and
    /// TlOld/TgOld carry the old-time phase temperatures (unused on W = 5).
    void sixEquationFullyCoupledCorrect(double dt,
                                        const std::vector<double>& aOld,
                                        const std::vector<double>& mOld,
                                        const std::vector<double>& uGOld,
                                        const std::vector<double>& uLOld,
                                        const std::vector<double>& TOld,
                                        const std::vector<double>& TlOld,
                                        const std::vector<double>& TgOld);
    /// 5.734 (PTCPL): freeze the wall boiling/condensation linearisation for
    /// the six-row phaseThermal block: the step-start saturation pair per
    /// cell (curve / eos / constant; the flash route is a composition arm
    /// the block rejects), then gam = g0 + g1 * alpha per cell with the dt
    /// capacity-cap branches priced at the frozen state - the comparisons
    /// are holdup-independent, so the branch cannot flip inside the Newton
    /// loop. The assembler reads fcpGam0_/fcpGam1_; the driver's post-commit
    /// phase report replays the same linearisation on the committed alpha.
    void freezePhaseChangeSources(double dt);
    /// 5.433 (T35): recompute liquidFaceFlux_/gasFaceFlux_ as the LF drift-
    /// flux the implicit solve actually transported the state with - the
    /// frozen face slip (slipOld = uGOld - uLOld, the qaF the residual froze)
    /// with the committed holdup and mixture velocity - so the per-frame
    /// holdup/gas-mass conservation budget the Newton closed is exactly the
    /// one the report re-derives, and F + G = vM still holds on the corrected
    /// fields.
    void recomputeImplicitFaceFluxes(const std::vector<double>& slipOld,
                                     const std::vector<double>& aOld);
    /// 5.433 (T35 increment C): the content riders of the step (water cut,
    /// hydrate, deposited wax, entrained droplets, inhibitor, suspended sand,
    /// composition) re-transported on the COMMITTED implicit state. The
    /// warm-up's explicit rider transport rides the warm-up fluxes the Newton
    /// replaced; this pass redoes it as the scalar implicit upwind solve of
    /// the content q = alpha*c on the same face fluxes the holdup and gas
    /// rows transported with (liquidFaceFlux_ / gasFaceFlux_):
    ///   q_i + (dt/dx)(Phi_{i+1} - Phi_i) = q_i^n,
    ///   Phi_j = H_j (q/s)_side, the side chosen by sign(H_j),
    /// with H = F and s = alpha for the liquid riders, and H = G with
    /// s = 1 - alpha for the droplets riding the gas (q vG = G q/(1 - alpha)
    /// is the explicit q*gasVelocity rule in the face-flux form). The upwind
    /// columns make the system an M-matrix (positive diagonal, non-positive
    /// off-diagonals), so the content stays in [0, holdup] with no Courant
    /// bound; the constant-cut steady state is preserved up to the Newton
    /// residual because the committed holdup rode the same face fluxes. The
    /// sand excess over the cell's liquid volume settles into the bed with
    /// the explicit clamp's exact semantics. Called only under implicitPV,
    /// after the Newton committed the state and the face fluxes; the old
    /// content values are the captured pre-warm-up fields (ContentRiders).
    struct ContentRiders
    {
        std::vector<double> water, hydrate, wax, entrained, inhibitor, sand;
        std::vector<std::vector<double>> compZ;
    };
    void implicitContentTransport(double dt,
                                  const std::vector<double>& aOld,
                                  const ContentRiders& cr);
    double mixtureVelocityFromPhases() const;
    void transportStep(double dt);
    void terrainSlugStep(double dt);
    /// O2 (5.161): advance/generate/merge/retire the Lagrangian slug
    /// objects over the transport's final field (see TwoFluidSlugTracking).
    void slugTrackStep(double dt);
    /// 5.533 (SLUGCAP): sub-cell slug capture and life cycle over the
    /// transport's final holdup field (INIT/MERGE/OUT/DISSOLVE, capture/shed
    /// budget, outlet discharge). Read-only over the field. See
    /// TwoFluidSlugCapture.
    void slugCaptureStep(double dt);
    /// O3 (5.162): relax the gas-cap state, trigger / propagate / complete
    /// the distributed purge wave over the riser window (see
    /// TwoFluidPurgeWave). Writes the holdup field behind the front.
    void purgeWaveStep(double dt);
    /// E6 (5.176): advance the Lagrangian pig over the step's final field:
    /// pile the swept liquid ahead, slow on a growing front, release at the
    /// end arc. Reads alpha_ only; the field is untouched.
    void piggingStep(double dt);
    /// E7c (5.183): advance the linear acoustic state one step (u rows
    /// first on the current p, then the p rows on the NEW u - the
    /// symplectic pairing; forward Euler on both rows would be
    /// unstable). Reads the fields only; no write-back to the mean
    /// state. Fatals when a_max dt / dx_min exceeds the declared cfl.
    void acousticsStep(double dt);
    /// 5.454 (J6): the linear perturbation arm (the 5.183 explicit leapfrog /
    /// 5.432 implicit midpoint body, moved verbatim - no arithmetic changed).
    void acousticsStepLinear(double dt);
    /// 5.454 (J6): the finite-amplitude arm - one explicit staggered step of
    /// the barotropic isentropic system (u rows on the live p and rho, with the
    /// advective terms; then the cell MASS rows in conservative flux form,
    /// upwinded, so the cavity's acoustic mass is exactly conserved). Fatals
    /// when the LIVE speeds violate the declared cfl, when a rarefaction reaches
    /// zero absolute pressure, or when a compression passes the gas-free limit.
    void acousticsStepNonlinear(double dt);
    /// 5.524 (J6i): the implicit-midpoint finite-amplitude acoustic step.
    /// Coupled block-Newton on the staggered (u face, rho cell) unknowns with
    /// the barotropic closure and live inertia at the midpoint state; no CFL
    /// bound, closed cavities conserve the acoustic mass to round-off.
    void acousticsStepNonlinearImplicit(double dt);
    /// 5.454 (J6): take the per-cell barotropic anchor from the mean state and
    /// seed rhoA_ from the declared initialGauge. Idempotent: it runs on the
    /// first nonlinear acoustic step only.
    void seedAcousticBaro();
    /// Maximal runs of sections with alpha >= alphaThreshold and length >=
    /// minLength, in flow order: the scan slugBodies() reports and the
    /// slug tracking generates from.
    std::vector<TwoFluidSlugBody> slugRuns(double alphaThreshold,
                                           double minLength) const;
    void entrainmentStep(double dt);
    void freezeFullyCoupledReactions(double dt);
    void applyFrozenReactionStores();
    void hydrateStep(double dt);
    void sandStep(double dt);
    /// G1 composition flash step: per-cell PR tpFlash of the transported
    /// (T_i, p_i, z_i) feed into the diagnostic beta/rhoL/rhoG fields -
    /// reads the fields, never writes them
    void compositionStep(double dt);
    /// J3 (5.451): the flash -> holdup closure step. The gas inventory
    /// relaxes to the flash's equilibrium vapour mass fraction with an
    /// implicit Euler point update (unconditionally stable, exactly
    /// mass-conserving: the holdup moves by the transferred liquid volume).
    void massTransferStep(double dt);
    /// 5.483 (REALEOS): true when the real-gas composition closure is active.
    bool realGasOn() const
    {
        return cfg_.compositionOn && cfg_.compositionRealGas;
    }
    /// Full cell gas-phase mole fraction vector y of the last flash; the
    /// declared feed until a flash has written one. Empty unless realGasOn().
    std::vector<double> realGasCellY(int i) const;
    /// 5.517 (EOSCPL): the cell's current feed mole fraction vector z (the
    /// transported composition the per-cell flash is evaluated on); the
    /// declared feed compositionZ0 until the composition arrays are sized.
    std::vector<double> realGasFeedZ(int i) const;
    /// PR state of a gas of composition y at (T [K], rho [kg/m3]): the
    /// density-driven closure p = RT/(v - b) - a / (v(v+b) + b(v-b)) with
    /// v = M(y)/rho, and its exact isothermal derivative dp/drho. a(T), b come
    /// from cf::pvt::mixtureParameters (the single source the flash shares).
    void realGasState(const std::vector<double>& y, double T, double rho,
                      double& p, double& dpdrho) const;
    /// PR vapour-root mass density at (y, T [K], p [Pa]): the ghost density a
    /// fixed-pressure boundary feeds the upwind gas flux with.
    double realGasDensityAt(const std::vector<double>& y, double T,
                            double p) const;
    /// Cell gas pressure from the per-area gas mass and the gas share ag;
    /// writes the exact derivatives w.r.t. the mass and the holdup (the
    /// pressure columns the implicit saddle point hands the Newton system).
    double realGasPressureAg(int i, double mass, double ag,
                             double& dpdm, double& dpda) const;
    /// 5.517 (EOSCPL): the per-cell coupled flash state at the cell's gas
    /// inventory density: p_PR(rhoG, T, y*) where y* is the fixed point of
    /// y = flash(z_i, T, p_PR(rhoG, T, y)).y, plus the flash state at that
    /// converged pressure. `iterations` is the number of flash evaluations.
    struct CoupledFlashState
    {
        double p = 0.0;    // PR pressure at the converged y (0 if no gas)
        double beta = 0.0; // vapour mole fraction
        double rhoL = 0.0; // flash liquid mass density
        double rhoG = 0.0; // flash vapour mass density
        double liquidMolarMass = 0.0;
        double vapourMolarMass = 0.0;
        int iterations = 0;
        std::vector<double> y; // full component vector, size = component count
    };
    CoupledFlashState coupledFlashAt(int i, const std::vector<double>& z,
                                     double T, double mass, double ag) const;
    /// 5.517: same fixed point at a stated gas mass density rho (the probe
    /// entry the coupled pressure derivative evaluates its finite differences
    /// at), warm-started from yInit.
    CoupledFlashState coupledFlashAtRho(int i, const std::vector<double>& z,
                                        double T, double rho,
                                        std::vector<double> yInit) const;
    /// 5.517: the coupled real-gas pressure and its exact derivatives w.r.t.
    /// the per-area gas mass and the gas share: p(mass, ag) = p_PR(rho, T,
    /// y*(rho)) with rho = mass/(ag dx); the density derivative is the total
    /// derivative of that coupled map (finite-difference in rho with the
    /// flash fixed point resolved at each probe), not the frozen-y PR slope.
    double coupledRealGasPressureAg(int i, double mass, double ag,
                                    double& dpdm, double& dpda) const;
    /// 5.518 (BLACKOIL): the declared stream at the cell's section temperature.
    pvt::BlackOilFluid blackOilAtCellT(int i) const;
    /// 5.518: invert the black-oil gas EOS rhoGas(p) = p M_g/(z(p) R T) for
    /// the pressure at density rho and return dp/drho = 1/(drhoGas/dp).
    double blackOilPressureFromRho(int i, double rho, double& dpdrho) const;
    double blackOilPressureFromRhoAtT(int i, double rho, double T,
                                      double& dpdrho) const;
    /// 5.518: cell black-oil pressure from the per-area gas mass and gas
    /// share plus its derivatives wrt mass and ag (dpdm = dpdrho/(ag dx),
    /// dpda = dpdrho rho/ag).
    double blackOilPressureAg(int i, double mass, double ag,
                              double& dpdm, double& dpda) const;
    double blackOilPressureAgAtT(int i, double mass, double ag, double T,
                                 double& dpdm, double& dpda) const;
    /// 5.518: the volume-weighted live-oil/water liquid density at the cell's
    /// black-oil state (declared fluid.rhoL when the block is off).
    double blackOilLiquidDensity(int i) const;
    /// 5.520 (BLACKVISC): the cell's black-oil viscosities priced into the
    /// wall friction, stratified layer and drag closures when
    /// blackOil{ viscosityFeedback true; } is declared (declared fluid.muL /
    /// muG when the feedback is off).
    double blackOilLiquidViscosity(int i) const;
    double blackOilGasViscosity(int i) const;
    /// 5.520: the gas-phase viscosity every closure prices: the declared
    /// fluid.muG bit for bit unless the black-oil feedback is on.
    double gasViscosityAt(int i) const;
    /// 5.520: lazily recompute the per-cell black-oil viscosity cache when
    /// the cell's (alpha, gasMass) signature moved.
    void updateBlackOilViscosity(int i) const;
    /// 5.518: the solution-gas point exchange step (blackOil{ relaxation }).
    void blackOilStep(double dt);
    /// 5.519 (DISTFEED): inject the declared distributed feed sources into the
    /// post-transport cell inventories (holdup, water cut, liquid-carried
    /// composition and riders, gas inventory).
    void distFeedStep(double dt);
    /// 5.527 (GLTRANS): advance the lumped casing pressure and the IPO valve
    /// (implicit Euler on the casing mass balance, one hysteresis bit), then
    /// inject the port's gas mass into the injection cell's gas inventory.
    void gasLiftStep(double dt);
    /// Liquid density the cell's holdup inertia and interphase exchange are
    /// priced at: the last flash's liquid density when it found a liquid
    /// (beta < 1), the declared fluid.rhoL where the flash is vapour-only or
    /// the real-gas closure is off (then it is fluid.rhoL bit for bit).
    double compositionLiquidDensity(int i) const;
    /// 5.484 (REALAC): isothermal gas wave speed squared aG^2 = (dp/drho)_T
    /// that the linear acoustic compliance reads. Ideal-gas path: the declared
    /// gasR * T bit for bit; real-gas path (composition eos pengRobinson):
    /// the PR isothermal derivative at the cell's gas inventory density and
    /// last-flash gas composition. A gas-free cell (ag <= 1e-12) has no gas
    /// inventory to price and keeps the declared ideal-gas limit.
    double acousticGasSpeed2(int i) const;
    void waxStep(double dt);
    // 5.474 (F3): generic freezeout / ice precipitation: solubility ->
    // supersaturation -> first-order deposition, the waxStep recursion.
    void freezeoutStep(double dt);
    /// 5.474: one owner for the deposit-feedback predicate and roughness
    /// across wax / freezeout / sand, keeping every existing branch exact.
    bool depositFeedbackOn() const
    {
        return (cfg_.waxOn && cfg_.wax.feedback)
            || (cfg_.freezeoutOn && cfg_.freezeout.feedback)
            || (cfg_.sandOn && cfg_.sand.feedback);
    }
    double depositRoughnessM() const
    {
        if (cfg_.waxOn && cfg_.wax.feedback) return cfg_.wax.depositRoughness;
        if (cfg_.freezeoutOn && cfg_.freezeout.feedback)
            return cfg_.freezeout.depositRoughness;
        // matches the pre-5.474 sand-only arm exactly
        return cfg_.wax.depositRoughness;
    }
    void asphalteneStep(double dt);
    void scaleStep(double dt);
    /// 5.98/5.99: refresh dEff_ from the TOTAL deposit (wax + asphaltene +
    /// scale) under the thin-layer identity d_eff = D sqrt(1 - w_total).
    /// With feedback off or nothing deposited this keeps d_eff = D.
    /// 5.227: with blockage{} declared the hydrate layer step runs here (it
    /// needs the step's dt for the implicit balance) and the layer is charged
    /// linearly: d_eff = d_deposit - 2 * delta.
    void refreshDepositDiameter(double dt);
    /// 5.227: advance the hydrate deposition layer (implicit Euler on
    /// d delta/dt = depositionRate*h - erosionRate*delta) and re-read the
    /// bridging plug latch from the final hydrate field; a fresh bridge
    /// zeroes the mixture velocity on the spot.
    void hydrateBlockageStep(double dt);
    /// 5.228: erosion / corrosion bore growth: wear_i += dt * (erosionRate
    /// above the section's own Ve + corrosionRate while the sour line
    /// holds), applied on top of the deposit diameter.
    void erosionCorrosionFeedbackStep(double dt);
    /// 5.272: hydrate kinetics deposition - the exact exponential saturating
    /// growth driven by the subcooling the hydrate kinetics read.
    void hydrateDepositStep(double dt);
    /// 5.273: wax BP deposition profile - implicit-Euler relaxation to the
    /// temperature-driven equilibrium profile.
    void waxDepositStep(double dt);
    /// 5.274: asphaltene AFT titration - cumulative titrant volume on the
    /// clock and the two-knee deposition curve readout.
    void titrationStep(double dt);
    /// 5.275: scale deposition profile - implicit-Euler relaxation to the
    /// pressure-dependent-solubility equilibrium profile.
    void scaleDepositStep(double dt);
    /// 5.276: sand transport criterion - the closed-form incipient-suspension
    /// velocity per section and the below-threshold settling exchange.
    void sandTransportStep(double dt);
    /// 5.278: sand production rate - the drawdown-driven release profile on
    /// the section's own hydraulic pressure (pure readout + accumulation).
    void sandProductionStep(double dt);
    /// 5.277: synthetic periodic slug train statistics at the probe.
    void slugStatsStep();
    /// 5.276: the closed-form critical velocity at a section, m/s.
    double sandTransportVelocity(int i) const;
    /// 5.272-5.275: true when any opt-in layer (5.227 blockage, 5.228 wear,
    /// 5.272 hydrate kinetics, 5.273 wax BP, 5.275 scale profile) owns the
    /// wall diameter through dEff_. Undeclared, exactly the pre-5.272 set.
    bool layerFeedbackOn() const
    {
        return (cfg_.waxOn && cfg_.wax.feedback)
            || (cfg_.sandOn && cfg_.sand.feedback)
            || cfg_.blockageOn || cfg_.hydraulicFeedbackOn
            || cfg_.hydrateDepositOn || cfg_.waxDepositOn
            || cfg_.scaleDepositOn;
    }
    void thermalStep(double dt);
    void phaseThermalStep(double dt); // 5.534 (THPHASE)
    void formationStep(double dt);
    /// 5.521 (HTC): flow-regime internal film coefficient h_mix (W/(m2 K))
    /// of section i from the current holdup/phase velocities/conductivities.
    double cellFilmCoefficient(int i);
    void refreshFilmCoefficients();
    /// 5.521 (HTC): effective wall conductance per unit pipe length
    /// (W/(m K)): wallHeatTransfer verbatim when htc is off, otherwise the
    /// series combination of htc_[i] * pi * D and wallHeatTransfer (> 0).
    double wallConductancePerLength(int i) const;
    /// 5.521 (HTC): single-phase Nusselt number (laminar 3.66 / Gnielinski
    /// turbulent with a linear bridge over 2300 < Re < 3000).
    static double htcNusselt(double re, double pr);
    /// Evaluate the inlet rate schedule at the step midpoint (robust to
    /// t_ accumulation drift) into the boundary's scalar rates (no-op
    /// without a schedule).
    void applySchedule(double dt);
    double wallTemperature(int i) const;
    /// 5.230: the wall temperature at an explicit evaluation time: without
    /// ambientSchedule{} the time is ignored and the constant/geothermal
    /// expression is returned verbatim (bit-identical history); with it the
    /// piecewise-linear ambient is interpolated at t.
    double wallTemperatureAt(int i, double t) const;
    /// 5.230: piecewise-linear ambient temperature of the declared schedule,
    /// clamped (held) outside the declared time window.
    double ambientAtTime(double t) const;
    // hydrate equilibrium temperature T_eq(p) from ln(p) = A + B / T_eq
    double equilibriumTemperature(double p) const
    {
        return cfg_.hydrate.curveB / (std::log(p) - cfg_.hydrate.curveA);
    }
    // the same line seen by the kinetics: with inhibitorEquilibrium{} the
    // rigorous activity root of the declared curve (5.163); with plain
    // inhibitor{} the transported fraction depresses it by kDepression c
    // (Hammerschmidt linear term); without, the declared curve verbatim
    double equilibriumTemperatureInhibited(double p, int i) const
    {
        if (cfg_.inhibitorEquilibriumOn)
            return rigorousEquilibriumTemperature(p, i);
        return equilibriumTemperature(p)
             - (cfg_.inhibitorOn ? cfg_.inhibitor.kDepression * inhibitor_[i]
                                 : 0.0);
    }
    // O4 (5.163): the rigorous root ln(p aW) = curveA + curveB/T_eq with
    // aW = 1/(1 + activityK w). w = 0 gives aW = 1 and log(1) = 0 exactly,
    // so the declared curve is reproduced bit for bit. The basis-water
    // ratio c/water is clamped to 1 (documented simplification: the
    // activity model saturates once the inhibitor matches the water).
    double rigorousEquilibriumTemperature(double p, int i) const
    {
        double w = cfg_.inhibitorEquilibrium.basisWater
                       ? (water_[i] > 0 ? inhibitor_[i] / water_[i] : 0.0)
                       : inhibitor_[i];
        if (w > 1.0) w = 1.0;
        const double aW
            = 1.0 / (1.0 + cfg_.inhibitorEquilibrium.activityK * w);
        return cfg_.hydrate.curveB
             / (std::log(p) + std::log(aW) - cfg_.hydrate.curveA);
    }
    // effective Newtonian liquid viscosity at a section: the emulsion law
    // on the transported water cut when declared, muL otherwise
    double liquidViscosityAt(int i) const;
    // 5.531 (EMULRHEO): the opt-in emulsion constitutive closure. Off
    // (undeclared, or `rheology { enable false; }`) every helper is inert.
    bool emulsionRheologyOn() const
    {
        return cfg_.emulsionOn && cfg_.emulsion.rheology.on;
    }
    // dispersed LIQUID volume fraction of the 5.526 inversion law (water
    // droplets unless inverted, then oil droplets), without solids
    double emulsionDispersedFraction(int i) const;
    // effective dispersed fraction: the above plus the precipitated solids
    // when the rheology closure is on (exactly the dispersed fraction
    // otherwise, so the pre-5.531 path is bit-identical)
    double emulsionEffectiveDispersed(int i) const;
    // per-section emulsion yield stress, Pa (0 when the sub-model is off
    // or phi_eff is below the declared percolation threshold)
    double emulsionYieldStressAt(int i) const;
    // 5.531: a nonzero emulsion yield/elastic state joins the 5.77 static
    // wall latch (held row, one-sided Newton stencil, rest residual)
    bool staticYieldOn() const;
    // 5.531: per-step update of the solid fraction and the Maxwell elastic
    // stress after the thermal solve (implicit Euler, operator split)
    void emulsionRheologyStep(double dt);
    // liquid-flux function coefficients F(a) = qa a^2 + qb a + qc at the
    // current mixture velocity (algebraic closures; the dynamic closure
    // builds face-local coefficients from the slip state)
    void fluxCoeffs(double& qa, double& qb, double& qc) const;
    double holdupWaveSpeed() const;
    void gasFluxCoeffs(double& qa, double& qb, double& qc) const;
    // cell >= 0 lets an algebraic-closure caller ask for the
    // gravity-projected drift (closure gravitySlip) at that section;
    // the default -1 keeps the unprojected drift (bit-identical history)
    double liquidFlux(double alpha, double s, int cell = -1) const;
    double gasVolumeFlux(double alpha, double s, int cell = -1) const;
    double gasVelocity(double alpha, double s, int cell = -1) const;
    // the algebraic drift at a section: wallis us / zuber vD, projected by
    // the local inclination when closure gravitySlip is on
    double driftOf(int cell) const
    {
        // 5.410 (T3): a live layer section drifts by its OWN solved slip,
        // which is a property of the local holdup; the declared wallis us /
        // zuber vD constants (and their gravitySlip projection) stay the
        // fallback everywhere else, so an unflagged case is token-for-token
        // the historical drift.
        if (stratActive_ && cell >= 0 && cell < n_ && stratLive_[cell])
            return stratSlip_[cell];
        const double base = cfg_.closure.model == 0
                                ? cfg_.closure.slipVelocity
                                : cfg_.closure.driftVelocity;
        return cfg_.closure.gravitySlip ? base * sinT_[cell] : base;
    }
    bool stratLiveAt(int cell) const
    {
        return stratActive_ && cell >= 0 && cell < n_ && stratLive_[cell];
    }
    // 5.410 (T3): solve the layer momentum pair for one section; false when no
    // stratified solution exists and the caller must keep the existing closure
    bool stratifiedSolve(int cell, double vM, double& us,
                           double& grad) const;
    // bore / roughness ownership the layer shares with cellFriction
    double stratBore(int cell) const;
    double stratRelRough(int cell) const;
    void refreshStratified();
    void hydratePlugStep(double dt);   // 5.411 (T4)
    void plugPropagateStep(double dt); // 5.456 (J8)
    // 5.736 (TFVALVE)
    double valveKValue(double t) const;
    const char* valvePhaseOf(double t) const;
public:
    // 5.736 (TFVALVE): the valve's frozen K for the current step (0 with no
    // valve), the journal of phase-change records (empty unless the valve
    // journals), and the mean mixture density for the valveOut line.
    double valveKThis() const { return valveKThis_; }
    const std::vector<TwoFluidValveRecord>& valveJournal() const
    {
        return valveJournal_;
    }
    double mixtureDensity() const;
    // 5.736 (TFVALVE): record the step length before the hydraulics (the
    // network Newton evaluates the residual before the pipes march), price
    // the frozen K for the step and journal phase changes
    void noteStep(double dt);
    // 5.410 (T3): how many sections carry a live layer solution this
    // step (0 when the closure is off or nowhere stratified)
    int stratLiveCells() const { return stratLiveCells_; }
    // 5.411 (T4): plug report fields. plugBudget is the section-mean of
    // plug + alpha * hydrate, i.e. the conserved hydrate inventory the plug
    // shuttles between its two forms.
    bool plugOn() const { return cfg_.blockage.plug.on; }
    double plugMax() const;
    double plugVolume() const;   // mean area fraction over the line
    double plugMaxShear() const; // Pa, the largest wall shear the plug saw
    int plugFailingCount() const; // sections in the failure branch right now
    double plugBudget() const;   // mean (plug + alpha * hydrate)
    // 5.456 (J8): the propagation arm. plugPropagates() gates the report
    // columns; cellPlug() is the per-section occlusion the invariant is
    // assembled from; plugTravellers() is the moving inventory.
    bool plugPropagates() const
    {
        return cfg_.blockage.plug.on && cfg_.blockage.plug.propagate;
    }
    std::vector<double> cellPlug() const { return plug_; }
    std::vector<TwoFluidPlugTraveller> plugTravellers() const
    {
        return plugTravellers_;
    }
    // m of solid per m2 of bore currently travelling (sum of active lumps)
    double plugMoved() const;
    // the widest solved slip and the mean layer gradient of the last refresh,
    // reported so a run can prove the closure is actually driving the solve
    // rather than merely being parsed (5.410 / T3 checker group F)
    double stratMaxSlip() const { return stratMaxSlip_; }
    double stratMeanGrad() const { return stratMeanGrad_; }
private:
    // closures with a transported slip state share the face-local flux
    // machinery (models 2 and 3 differ only in the slip ODE)
    bool slipClosure() const
    {
        return cfg_.closure.model == 2 || cfg_.closure.model == 3;
    }
    bool eosOn() const { return cfg_.fluid.gasR > 0; }
    double gasDensityOf(double p, double temperature) const
    {
        return p / (cfg_.fluid.gasR * temperature);
    }
    double sectionTemperature(int i) const
    {
        // 5.694: construction-order seeds (the six-equation initial mixture
        // velocity) price liquid densities before the thermal block sizes
        // T_; the declared initial temperature is the only state then, the
        // same fallback compositionLiquidDensity uses for its flash arrays.
        if (cfg_.thermalOn && static_cast<int>(T_.size()) == n_) return T_[i];
        return cfg_.temperature0;
    }
    double cellFriction(int i, double vM) const; // sgn-agnostic |dp/dx| fric
    std::vector<double> cellPressureLosses(double vM) const; // fr + grav, Pa
    /// E7b (5.182): the Bendiksen front velocity priced at the cell holding
    /// the front face: v_front = C0 v_m + V_d, with V_d the declared
    /// constant or the default drift law 0.35 sin(theta) sqrt(g D
    /// (rhoL-rhoG)/rhoL). See TwoFluidSlugTracking for the source and the
    /// applicability boundary.
    double bendiksenFrontVelocity(int frontCell) const;
    /// Momentum residual in the u -> 0 limit on the branch the column
    /// came FROM: friction tends to the signed distributed threshold, so
    /// this is the exact rest value of the discontinuous wall law (5.77).
    double restResidualPa(double dt, double dpDrive) const;
    std::vector<double> cellWaterPhaseVelocity() const; // vW per section
    std::vector<double> cellOilPhaseVelocity() const;   // vO per section
    std::vector<double> cellWaterLayerHoldup() const;   // alpha * water
    double mixtureRhoCell(int i) const; // with the per-section gas density
    double cellGasDensity(int i) const; // guarded: constant rhoG when sealed
    // 5.552 (ZONEPVT): per-section tabulated two-phase PVT helpers. Every one
    // returns the pre-5.552 declared-fluid value when the section is not in a
    // tabulated zone, so the undeclared path stays bit-identical.
    bool tableZoneAtCell(int i) const;
    /// Pa from the cell gas inventory density through the zone table's
    /// rhoG(p) inversion; 0 when the cell has no gas (ag <= 1e-12 or mG <= 0).
    double zoneTablePressure(int i) const;
    /// dp/drho (J/kg) of the zone table's rhoG(p) at the cell's inventory
    /// density (1 / d rhoG/dp of the segment holding rho).
    double zoneTableDpDrho(int i) const;
    double zoneTableRhoLAt(int i) const;
    double zoneTableMuLAt(int i) const;
    double zoneTableMuGAt(int i) const;
    /// Table rhoG(p) at an arbitrary pressure (clamped at the table ends),
    /// used by the pressure-boundary ghost density.
    double zoneTableRhoGAtPressure(int i, double p) const;
    /// The oil/declared liquid density of the section: the zone table rhoL at
    /// the cell pressure inside a tabulated zone, else cfg_.fluid.rhoL.
    double zoneLiquidRhoAt(int i) const;
    // 5.429 (T31): the per-cell interfacial drag coefficient C (kg/m4) so the
    // momentum exchange is K = C_i |uG-uL| as before. With no drag law it is the
    // constant `interfacialDrag` (bit-exact); with one it is the Schiller-Naumann
    // dispersed-inclusion drag built from the slip Reynolds number and the
    // interfacial area concentration (disperse fraction / droplet size).
    double interfacialDragC(int i, double absSlip, double alphaGas) const;
    /// 5.485 (LIVECL): signed wall friction gradient F [Pa/m] of a phase at
    /// (rho, mu, u) on the cell's own bore/roughness ownership, with the exact
    /// slopes dF/du and dF/drho. Churchill f(Re) is differentiated
    /// analytically; the u -> 0 limit is the laminar slope 32 mu / d^2 and
    /// dF/drho -> 0.
    void phaseFrictionAndSlopes(int i, double rho, double mu, double u,
                                double& force, double& dfdu,
                                double& dfdrho) const;
    /// 5.485 (LIVECL): interfacial drag coefficient C [kg/m4] with its slopes
    /// w.r.t. |slip|, the gas share (direct disperse-fraction term) and the
    /// live gas density (liquid-disperse continuous-phase density); rhoGas is
    /// the live inventory density. Constant interfacialDrag -> zero slopes.
    double interfacialDragSlopes(int i, double absSlip, double alphaGas,
                                 double rhoGas, double& dCdSlip,
                                 double& dCdAlpha,
                                 double& dCdrhoGas) const;
    // 5.483 (REALEOS): `cell` is the adjacent interior section whose gas-phase
    // composition y prices the PR ghost density at (p_b, T_b) when the real-gas
    // composition closure is on (ignored by the ideal-gas law).
    double ghostGasDensity(const TwoFluidBoundary& b, int cell) const;

    TwoFluidCase cfg_;
    int n_ = 0;
    double diameter_ = 0, length_ = 0; // uniform bore and total arc length
    std::vector<double> dxs_;    // per-cell arc step
    std::vector<double> sinT_;   // per-cell slope
    std::vector<double> relrough_;
    std::vector<double> centerDrop_; // vertical drop of each cell centre
                                     // from the chain inlet
    std::vector<double> alpha_, water_, T_;
    std::vector<TwoFluidTerrainSlug> terrainSlugs_; // D6 inc 2: one lump per dip
    int terrainDeposits_ = 0; // D6 inc 2: slug discharges so far (cycle count)
    std::vector<TwoFluidSlugTrack> slugTracks_; // O2: live tracked slugs
    std::vector<TwoFluidSlugTrackEvent> slugTrackJournal_; // O2: events
    int slugTrackNextId_ = 0; // O2: generation counter
    // 5.533 (SLUGCAP): live captured slugs and the capture event journal;
    // allocated only when slugCapture is on.
    std::vector<TwoFluidSlugCap> slugCaps_;
    std::vector<TwoFluidSlugCapEvent> slugCapJournal_;
    int slugCapNextId_ = 0;
    TwoFluidPurgeState purgeState_; // O3: live purge wave state
    std::vector<TwoFluidPurgeEvent> purgeJournal_; // O3: events
    bool purgeInit_ = false;  // O3: cap state seeded from the base EOS
    double purgeHeadAtTrigger_ = 0; // O3: column head at the blowdown instant
    double purgeCycleOutStart_ = 0; // O3: outVol at the cycle's trigger
    double purgeCycleStartT_ = 0;   // O3: trigger time of the live cycle
    double purgeLastCompleteT_ = 0; // O3: previous COMPLETE (period clock)
    TwoFluidPigState pigState_;   // E6: live reduced pig state
    std::vector<TwoFluidPigEvent> pigJournal_; // E6: ARRIVE events
    std::vector<double> pA_;      // E7c: cell acoustic pressure perturbation
                                  // (Pa); allocated only when acoustics on
    std::vector<double> uA_;      // E7c: face acoustic velocity (m/s), one
                                  // entry per face (n_ + 1)
    // 5.454 (J6): the finite-amplitude arm's own state, allocated only when
    // acoustics nonlinear is declared - the linear path never sees it.
    std::vector<double> rhoA_;    // acoustic mixture density per cell, kg/m3
    std::vector<double> pTA_;     // acoustic ABSOLUTE pressure per cell, Pa
    std::vector<double> aA_;      // live wave speed per cell, m/s
    std::vector<TwoFluidAcousticBaro> acBaro_; // the barotropic anchor
    std::vector<double> uG_;      // 5.229: cell gas phase velocity (m/s);
                                  // allocated only when sixEquation on
    std::vector<double> uL_;      // 5.229: cell liquid phase velocity (m/s)
    std::vector<double> slip_;    // dynamic closure: vG - vL per section
    // 5.410 (T3): per-section stratified layer solution, refreshed at the top
    // of every transport step from the current holdup field
    std::vector<double> stratSlip_, stratGrad_;
    std::vector<char> stratLive_;
    bool stratActive_ = false;   // config on and the geometry usable at all
    int stratLiveCells_ = 0;
    double stratMaxSlip_ = 0, stratMeanGrad_ = 0;
    std::vector<double> waterSlip_; // 5.402: vW - vO per section (waterPhase)
    // 5.532 (WATMOMP): independent water-momentum state and the last step's
    // per-section diagnostics; allocated only when waterMomentum is on, so an
    // undeclared pipe keeps the old footprint and every old report verbatim.
    std::vector<double> waterVel_;   // water phase velocity vW (m/s)
    std::vector<double> waterMomP_;  // driving pressure gradient -dp/dx (Pa/m)
    std::vector<double> waterMomF_;  // signed water wall-friction gradient (Pa/m)
    std::vector<double> waterMomL_;  // closure liquid velocity used (m/s)
    double waterMomVmOld_ = 0.0;     // mixture velocity at the step start
    double waterMomVmNew_ = 0.0;     // mixture velocity after momentumSolve
    std::vector<double> sDotOld_; // last step's ds/dt, the lagged slip
                                  // inertia the mixture momentum feels
    std::vector<double> gasMass_; // gas inventory per unit area kg/m2 =
                                  // rhoG (1 - alpha) dx; the transported
                                  // state when the EOS is on
    // 5.519 (DISTFEED): per-cell source strengths injected by distFeedStep
    // (superficial liquid velocity m/s, gas mass flux kg/(m2 s), water cut of
    // the liquid feed and injected liquid-carried mole fractions); all zero
    // when no feed{} is declared, so the step is a no-op.
    std::vector<double> feedLiquid_, feedGas_, feedWater_;
    std::vector<std::vector<double>> feedZ_;
    // 5.551 (FEEDSRC): feed momentum source (Pa, the same pressure-drive sign
    // convention as dpDrive: the residual subtracts it) and per-cell energy
    // source weights (feedHeatK_ W/K, feedHeatW_ W = K*T_inj); the weights
    // stay zero unless a feed declares `temperature`.
    double feedMomentumSource_ = 0.0;
    std::vector<double> feedHeatK_, feedHeatW_;
    // 5.520 (BLACKVISC): per-cell black-oil viscosity cache used by the
    // friction/drag closures, keyed on the cell's (alpha, gasMass) state
    // signature so a stale value is never read; allocated only on the
    // declared feedback path.
    mutable std::vector<double> boMuL_, boMuGas_;
    mutable std::vector<double> boCacheAlpha_, boCacheMass_;
    mutable std::vector<char> boCacheValid_;
    std::vector<double> liquidFaceFlux_; // this step's face liquid volume
                                         // flux (superficial, m/s); the
                                         // enthalpy carrier of the thermal
                                         // step
    std::vector<double> gasFaceFlux_;    // this step's face gas volume flux
    // 5.530 (THCONS): per-face phase volume fluxes of the independent
    // three-phase conservation mode; allocated only when that mode is on
    std::vector<double> faceOilFlux_, faceWaterFlux_, faceGasPhaseFlux_;
    // 5.531 (EMULRHEO): per-section precipitation solid volume fraction of
    // the liquid and Maxwell elastic wall stress, Pa; sized only when the
    // emulsion rheology sub-model is declared.
    std::vector<double> solid_;   // fraction of the liquid volume
    std::vector<double> elastic_; // tau_e, Pa
    std::vector<double> hydrate_; // hydrate volume fraction of the slurry
    std::vector<double> hydrateDelta_; // this step's hydrate volume change
                                       // per bulk m3 (the latent-heat source
                                       // the thermal step consumes)
    std::vector<double> wax_;      // deposited (solid) wax volume fraction
                                   // of the liquid per section
    std::vector<double> waxDelta_; // this step's wax precipitation (positive)
                                   // per bulk m3, the latent-heat source
    std::vector<double> waxSat_;   // last x_sat per section (report column)
    std::vector<double> freeze_;      // 5.474 (F3): deposited freezeout fraction
    std::vector<double> freezeDelta_; // this step's freezeout change (latent)
    // 5.696: lagged reaction increments frozen at the old committed state for
    // the fullyCoupled five-row block (hydrate/wax/freezeout sources).
    std::vector<double> fcpHydrateDh_, fcpWaxDw_, fcpFreezeDw_;
    // 5.734 (PTCPL): the frozen wall phase-change linearisation for the
    // six-row phaseThermal block - gam = fcpGam0_ + fcpGam1_ * alpha per
    // cell (0/0 when the cell sees no phase change), frozen at the step's
    // start state by freezePhaseChangeSources.
    std::vector<double> fcpGam0_, fcpGam1_;
    std::vector<double> freezeSat_;   // last x_sat(T) per section (report)
    std::vector<double> freezeSup_;   // last supersaturation S = z/x_sat
    std::vector<double> asph_;     // 5.99: deposited asphaltene fraction
    std::vector<double> scale_;    // 5.99: deposited CaCO3 scale fraction
    std::vector<double> scaleSI_;   // 5.515: SI the kinetic step evaluated
    std::vector<double> scaleRate_; // 5.515: net PWP surface rate (mmol/cm2/s)
    std::vector<double> dEff_;     // 5.98: effective wall-shear diameter;
                                   // D when feedback is off, D sqrt(1-w) when
                                   // on (area()/transport still use D)
    std::vector<TwoFluidPlugTraveller> plugTravellers_; // 5.456 (J8): detached
    double plugTravel_ = 0.0;  // 5.456 (J8): metres of piston advance the line
                         // has actually paid out (the reported `plug travel`)
                                   // full-bore plugs in flight (front arc,
                                   // length of solid, piston verdict)
    std::vector<double> plug_;   // 5.411 (T4): bore area fraction occluded by
                                 // a consolidated hydrate plug (0..maxFraction)
    std::vector<double> plugShear_; // the wall shear the plug felt last step
    std::vector<char> plugFailing_; // 5.411: per-section failure latch
    std::vector<double> plugFailDepth_; // 5.411: occlusion when it burst
    std::vector<double> blockage_; // 5.227: hydrate deposition layer
                                   // thickness per section, m (blockage on);
                                   // d_eff loses 2 * blockage_
    bool blocked_ = false;         // 5.227: bridging plug latch (blockage on)
    std::vector<double> wear_;     // 5.228: erosion/corrosion bore growth per
                                   // section, m (hydraulicFeedback on)
    std::vector<double> wallTUsed_; // 5.230: the wall temperature the last
                                    // thermal step saw, per section K
                                    // (ambientSchedule on)
    std::vector<double> hydDep_;  // 5.272: hydrate kinetics deposition layer
                                  // thickness per section, m (hydrateDeposit
                                  // on); d_eff loses 2 * hydDep_
    std::vector<double> waxDep_;  // 5.273: wax BP deposition layer thickness
                                  // per section, m (waxDeposit on)
    std::vector<double> waxDrv_;  // 5.273: the clamped drive the waxDeposit
                                  // step actually used this frame (reported
                                  // verbatim so the checker re-derives the
                                  // recursion from the exact stored value)
    std::vector<double> waxT_;    // 5.273: the section temperature the
                                  // waxDeposit step priced the drive at (K)
    double titrV_ = 0;            // 5.274: cumulative titrant volume fraction
    double titrW_ = 0;            // 5.274: deposited fraction on the titration
                                  // curve (asphalteneTitration on)
    std::vector<double> scaleDep_; // 5.275: scale deposition layer thickness
                                   // per section, m (scaleDeposit on)
    std::vector<double> scaleOm_;  // 5.275: the saturation ratio the
                                   // scaleDeposit step used this frame
                                   // (reported verbatim)
    std::vector<double> scaleP_;   // 5.275: the section hydraulic pressure
                                   // the step priced Ksp at (Pa)
    std::vector<double> stSand_;   // 5.276: suspended sand fraction of the
                                   // cell volume (sandTransport on)
    std::vector<double> stBed_;    // 5.276: static bed fraction of the cell
                                   // volume (sandTransport on)
    std::vector<double> spP_;      // 5.278: the section hydraulic pressure
                                   // the sandProduction step priced the
                                   // drawdown at (Pa, reported verbatim so
                                   // the checker re-derives the law exactly)
    double spRate_ = 0;            // 5.278: pipe-total release rate, kg/s
    double spCum_ = 0;             // 5.278: cumulative released mass, kg
    int spMaxSeg_ = 0;             // 5.278: section of largest m'' (tie:
                                   // lowest index)
    int slugStatCount_ = 0;        // 5.277: fronts passed the probe
    double slugStatFirst_ = 0;     // 5.277: first passage time, s
    double slugStatLast_ = 0;      // 5.277: last passage time, s
    double slugStatNext_ = 0;      // 5.277: next arrival time on the clock, s
    std::vector<double> entrained_; // droplet fraction of the liquid
                                    // (entrainment on)
    std::vector<double> inhibitor_; // inhibitor mass fraction of the liquid
                                    // (inhibitor on)
    std::vector<double> sandFrac_;  // G10: suspended sand fraction of the
                                    // liquid (sand on)
    std::vector<double> bed_;       // G10: static bed fraction of the cell
                                    // volume (sand on)
    // G10 fix: cumulative suspended sand volume that the transport step found
    // over-full and routed into the bed instead of dropping. Zero on every
    // case that never over-fills a cell, so the readout is silent unless the
    // clamp actually fires; the inventory alpha*S + B closes either way.
    double sandClampToBed_ = 0.0;
    // G1: transported liquid composition + per-cell PR flash diagnostics.
    // compZ_ holds the N - 1 independent mole fractions (content alpha*z
    // per component, upwind-transported with the water-cut/sand rule);
    // the last component closes by 1 - sum. compBeta_/compRhoL_/compRhoG_
    // are the tpFlash diagnostics of the last compositionStep.
    std::vector<std::vector<double>> compZ_; // (N-1) x n_ mole fractions
    std::vector<std::vector<double>> compZInitial_; // snapshot at t=0 for zone tracking
    std::vector<int> trackZoneOf_;
    std::vector<double> compBeta_;           // PR flash vapour fraction
    std::vector<double> compRhoL_;           // PR flash liquid mass density
    std::vector<double> compRhoG_;           // PR flash vapour mass density
    // 5.431 (T33): the no-slip homogeneous mixture density from the last
    // flash (liveFlash recipe); 0 when feedback is off. mixtureRhoCell()
    // returns this when compositionFlashFeedback is on.
    std::vector<double> compRhoMix_;
    // 5.458 (C1): the three-phase partition of the last compositionStep. Sized and
    // filled only when composition{ threePhase true; } is declared, so an
    // undeclared case never allocates them and every existing column is unchanged.
    std::vector<double> compBetaO_;    // hydrocarbon liquid mole fraction
    std::vector<double> compBetaW_;    // aqueous liquid mole fraction
    std::vector<double> compWvap_;     // water mole fraction in the vapour
    std::vector<double> compWoil_;     // water mole fraction in the oil
    std::vector<double> compWaqua_;    // water mole fraction in the aqueous phase
    std::vector<double> compBalance_;  // per-cell component-balance residual
    // J3 (5.451): the flash's equilibrium vapour MASS fraction per cell
    // (0 when massTransfer is not declared - the array stays empty).
    std::vector<double> compWV_;
    // 5.487 (MTFULL): the per-area gas mass the step's transfer moved
    // (kg/m2, positive = evaporated into the gas), consumed by thermalStep's
    // latent-heat source. Sized with compWV_ when massTransfer is declared.
    std::vector<double> massTransferDelta_;
    // 5.483 (REALEOS): gas-phase mole fractions y of the last flash per cell,
    // (N - 1) x n_ like compZ_ (last component closes by 1 - sum). Sized and
    // filled only when composition{ eos pengRobinson; } is declared.
    std::vector<std::vector<double>> compY_;
    // 5.550 (GASCOMP): gas-phase component MASS fractions carried by the gas
    // mass flux, (N - 1) x n_ (last component closes by 1 - sum); sized only
    // when composition{ gasComposition true; } is declared.
    std::vector<std::vector<double>> gasY_;
    // 5.549 (TFLZONE): index of the transient fluid zone covering each cell
    // (-1 = no zone) from fluidZones{}; sized only when the block is declared.
    std::vector<int> fluidZoneOf_;
    double flashPRef_ = 0; // fixedPressure boundary pressure used as the
                           // flash pressure where the cell EOS pressure is
                           // unavailable (0 = none declared)
    double wallHeatRate_ = 0;
    double inletHeatRate_ = 0;
    // 5.527 (GLTRANS): gas-lift live state (only allocated/updated when
    // gasLift{} is declared; the undeclared path never touches them).
    int gasLiftCell_ = -1;      // cell containing `at`
    double gasLiftPc_ = 0;      // Pa absolute, casing pressure state
    double gasLiftRate_ = 0;    // kg/s, port mass rate of the last step
    double gasLiftCum_ = 0;     // kg, total injected mass
    bool gasLiftOpen_ = false;  // valve hysteresis state
    bool gasLiftChoked_ = false; // port sonic at the last step
    // 5.521 (HTC): per-section internal film coefficient of the last thermal
    // step, W/(m2 K); sized only when thermal{} declares the htc{} block.
    std::vector<double> htc_;
    // 5.567 (HTCREG): per-section flow-pattern-map verdict behind the model
    // that produced htc_[i] when htcPattern == 5: the Mukherjee-Brill
    // regime (0 stratified, 1 annular, 2 slug, 3 bubble) and the film
    // pattern it dispatched to (0 mixed, 1 stratified, 2 annular).
    std::vector<int> htcMapRegime_;
    std::vector<int> htcMapPattern_;
    // 5.534 (THPHASE): separate phase temperatures, last step's signed
    // phase-change mass flux kg/(m2 s), per-cell signed phase-change wall
    // heat W and its sum; allocated only when phaseThermal is enabled.
    std::vector<double> Tl_, Tg_;
    std::vector<double> phaseGain_, phaseHeat_;
    // 5.568 (PHASEFLASH): bubble/dew temperatures of the flash saturation
    // route, one per section; sized only when saturationFlash is enabled.
    std::vector<double> phaseTsatB_, phaseTsatD_;
    double phaseHeatRate_ = 0;
    // radial formation grid (formationOn): node radii shared across sections,
    // per-section face conductances / node capacities / node temperatures
    std::vector<double> formR_;              // M+1 node radii, m
    std::vector<std::vector<double>> formG_; // n_ x M face conductances, W/K
    std::vector<std::vector<double>> formC_; // n_ x M node capacities, J/K
    std::vector<std::vector<double>> formT_; // n_ x (M+1) node temperatures
    // semi-infinite outer field: the recorded per-step average far-field flux
    // (W/m) and its step-end time, used for the Duhamel superposition; empty
    // on the Dirichlet path, which therefore stays bit-for-bit unchanged.
    std::vector<double> formQHist_;  // W/m, q'_m
    std::vector<double> formTHist_;  // s, t_m
    double formFarRise_ = 0; // K, the line-source rise applied this step
    double formHeatRate_ = 0;     // W, rejected to the far field this step
    double formIntakeRate_ = 0;   // W, absorbed from the fluid this step
    double formStorageRate_ = 0;  // W, stored in the rock this step
    double vM_ = 0;   // current mixture velocity
    double vMOld_ = 0;
    double t_ = 0;
    // 5.736 (TFVALVE): the step clock the valve K(t) evaluates on (the
    // interval midpoint, the same rule applySchedule uses) and the K frozen
    // for the current step; the journal cursor latches the last phase id
    double stepDt_ = 0;
    double valveKThis_ = 0;
    int valvePhaseLast_ = -1;
    std::vector<TwoFluidValveRecord> valveJournal_;
    bool held_ = false;       // 5.77: the static wall owns this step's row
    double driveLatch_ = 0;   // 5.77: dpDrive - gravityHead at latch time
    bool externalMomentum_ = false; // one-shot: the next step() skips
                                    // momentumSolve (junction branches)
};

/// Case grammar (see tests/cases/twoFluidFront/case.dict):
///   fluid { rhoL 1000; rhoG 20; muL 0.01; muG 1e-5; cL 4180; cG 2150;
///           gasR 287; }   // gasR > 0: ideal-gas EOS on, rhoG is the
///                         // gas density the injected rates refer to
///   pipe { length 100; diameter 0.1; roughness 0; angleDeg 0; sections 200; }
///         // or a serial chain of segments in flow order (uniform bore):
///         // pipes { riser { length 400; diameter 0.02; roughness 0;
///         //                 angleDeg 90; sections 40; }
///         //         flowline { length 400; diameter 0.02; roughness 0;
///         //                    angleDeg 0; sections 40; } }
///   closure { model wallis; slipVelocity 0.3; }   // or model zuber;
///                                                 //      C0 1.2; driftVelocity 0.15;
///                                                 // or model dynamic;
///                                                 //      interfacialDrag 500;
///                                                 // or model full;
///                                                 //      interfacialDrag 500;
///   initial { alpha 0; water 0; temperature 300; vm 0; fills { ... } }
///         // vm: optional initial mixture velocity for a pressure-driven
///         // pipe (0 = start from rest); useful to observe a moving column
///         // stop under a sub-threshold drive (5.77)
///   boundaries
///   {
///       inlet { type phaseRates; vsl 1; vsg 0; waterFraction 0.25;
///               temperature 330;
///               schedule                    // optional inlet rate
///               {                           // schedule (phaseRates only):
///                   p30 { t 30; vsl 0.4; vsg 0; }   // from t on these
///                   p35 { t 35; vsl 1;   vsg 0; }   // rates hold until
///               }                                   // the next point;
///       }                                           // missing keys hold
///       outlet { type fixedPressure; p 0; temperature 300; }  // the
///   }                                               // previous rate
///   slug         // optional: slug-body statistics over the holdup field
///   {
///       alphaThreshold 0.3;      // liquid fraction a body needs
///       minLength 1;             // m, shortest run that counts
///   }
///   purgeWave    // optional (5.162): distributed riser purge wave
///   {
///       enable true;             // false keeps the run byte-identical
///       triggerFactor 1.0;       // cap below factor*rhoL*g*H = blowdown
///       continuityAlpha 0.5;     // column continuity threshold
///       waveMode closed;         // or constant (declared uWave)
///       uWave 2;                 // m/s, constant mode; > 0 required
///       gasCapTime 20;           // s, cap relaxation; > 0, needs gasR
///       alphaResidual 0.05;      // holdup behind the front, < continuityAlpha
///       maxCycles 0;             // 0 = unlimited
///       riserStart 0;            // m, riser window arc start
///       riserEnd 0;              // m, window end (0 = chain end)
///   }
///   slugTracking // optional (5.161): Lagrangian slug tracking
///   {
///       enable true;             // false keeps the run byte-identical
///       alphaThreshold 0.45;     // liquid fraction a run needs
///       minLength 0.5;           // m, shortest run that is generated
///       velocityMode constant;   // or gasCap (the 5.142 ejection law)
///       slugVelocity 1.5;        // m/s, constant mode; > 0 required
///       gasCapTime 5;            // s, gasCap mode; > 0, needs gasR
///       maxSlugVelocity 0;       // m/s optional clamp (0 = none)
///   }
///   pigging     // optional (5.176): reduced 1D pig (scraper) tracking
///   {
///       enable true;             // false keeps the run byte-identical
///       startX 0;                // m, launch arc
///       endX 20;                 // m, arrival arc (0 = chain end)
///       pigVelocity 1.0;         // m/s, declared base velocity u0 (> 0)
///       blockage 0.5;            // [0,1): v = u0 (1 - beta H/C)
///       pushEfficiency 0.6;      // [0,1] fraction of swept liquid piled ahead
///       frontCapacity 8;         // m, front volume that fully chokes the pig
///   }
///   thermal      // optional: presence switches the temperature state on
///   {
///       wallHeatTransfer 5;      // W/(m K), 0 = insulated
///       wallModel constant;      // or geothermal;
///       wallTemperature 280;     // constant model
///       surfaceTemperature 288;  // geothermal: T(d) = surf + gradient*d
///       gradient 0.03;           // K/m of true vertical depth
///       inletDepth 2000;         // m below surface at s = 0
///   }
///   formation    // optional: finite radial rock grid; needs thermal{}
///   {
///       conductivity 2;          // W/(m K)
///       outerRadius 0.2;         // m, r_e > diameter/2
///       rhoC 10000;              // J/(m3 K)
///       shells 10;               // radial intervals
///       semiInfinite no;         // or yes: E1/Duhamel outer field (5.84)
///   }
///   hydrate      // optional: presence switches the hydrate kinetics on;
///                // requires the gas EOS (gasR > 0) and a thermal{} block
///   {
///       curveA 35.2;             // ln(p[Pa]) = curveA + curveB / T_eq
///       curveB -5684;            // K
///       growthRate 0.01;         // 1/(s K), first order in free water
///       dissociationRate 0.01;   // 1/(s K), first order in h
///       gasContent 122;          // kg gas consumed per m3 hydrate
///       latentHeat 4.2e8;        // J released per m3 hydrate formed
///       initial 0;               // initial hydrate fraction of the slurry
///   }
///   entrainment  // optional: presence switches the film-droplet split on
///   {
///       vCrit 0.2;               // m/s, gas velocity where entrainment
///                                // starts
///       vRef 0.6;                // m/s, ramp width to full entrainment
///       relaxTime 8;             // s, film<->droplet exchange time
///       initial 0;               // initial droplet fraction of the liquid
///   }
///   emulsion     // optional: emulsion mixing viscosity on the water cut
///   {
///       model brinkman;          // or richardson
///       muWater 0.001;           // Pa s, dispersed water viscosity
///   }
///   inhibitor    // optional: thermodynamic hydrate inhibition; needs
///                // hydrate{}
///   {
///       kDepression 1.1;         // K per unit mass fraction
///       initial 0;               // initial inhibitor fraction of the liquid
///   }
///   boundaries { inlet { ... inhibitorFraction 0.3; } }  // inflow fraction
///   composition  // optional (G1): transient composition tracking +
///                // per-cell PR flash diagnostics. 2..8 named components
///                // (cf::pvt::requireComponent), each with its feed mole
///                // fraction; the fractions must be >= 0 and sum to 1
///                // within 1e-8 (auto-normalised to exactly 1, anything
///                // else is refused). The liquid carries the mole
///                // fractions (N - 1 transported, last closed by 1 - sum)
///                // with the water-cut/sand upwind rule; every step every
///                // cell flashes (T_i, p_i, z_i) with the pvt tpFlash and
///                // reports beta + the two phase mass densities as
///                // DIAGNOSTICS only - the momentum/holdup/density fields
///                // are untouched.
///   {
///       methane 0.5;             // component name = its feed mole fraction
///       propane 0.3;
///       nHexane 0.2;
///   }
///   boundaries { inlet { ... zInlet (0.2 0.4 0.4); } }  // inflow mole
///                // fractions in the declared component order (composition
///                // on; empty = the declared feed z0)
///   acoustics    // optional (5.183): linear along-the-line pressure-wave
///                // acoustics for the EOS mode (depressurization waves);
///                // needs the gas EOS (gasR > 0)
///   {
///       enable true;             // false keeps the run byte-identical
///       initialGauge 1e6;        // Pa, uniform initial acoustic
///                                // overpressure (> 0 when enabled)
///       soundSpeed 0;            // m/s, declared wave speed (0 = the
///                                // model path: default twoPhase Wood
///                                // mixture speed, or aModel eos/wood)
///       cfl 0.5;                 // stability bound a_max dt/dx_min,
///                                // in (0, 0.5]; violations are fatal
///       openEnd outlet;          // the venting end (outlet or inlet,
///                                // pressure-release); the other end is
///                                // a hard wall u' = 0
///   }
///   blockage     // optional (5.227): hydrate BLOCKAGE (the opt-in
///                // counterpart of the 5.186 non-blocking reading); needs
///                // hydrate{}
///   {
///       packingFraction 0.6;     // (0,1]: h >= it -> the line plugs (vM = 0)
///       depositionRate 2.0e-5;   // m/s, wall layer growth (>= 0)
///       erosionRate 1.0e-4;      // 1/s, layer stripping (>= 0)
///   }
///   hydraulicFeedback // optional (5.228): erosion/corrosion bore growth (the
///                // opt-in counterpart of the 5.187 read-only risk report)
///   {
///       erosionC 100;            // API RP 14E C factor (> 0)
///       erosionRate 1.0e-5;      // m/s bore growth above Ve (>= 0)
///       h2s 0.002;               // sour mole fraction [0,1]
///       corrosionRate 5.0e-6;    // m/s bore growth while sour (>= 0)
///   }
///   ambientSchedule // optional (5.230): time-varying ambient for the wall
///                // (needs thermal{}); piecewise linear, held outside
///   {
///       times    ( 0 3600 7200 );   // s, strictly ascending
///       ambientT ( 280 290 285 );   // K, one per time
///   }
///   time { dt 0.25; endTime 30; reportEvery 4; }
TwoFluidCase loadTwoFluidCase(const Dictionary& caseDict);

/// Branch network of TwoFluidPipe objects joined at junction nodes. Each
/// pipe joins one or two junctions: a single-junction pipe has a real
/// boundary at its other end, a two-junction pipe is a span between nodes.
/// Every step the hydraulics solve as ONE global Newton: the unknowns are
/// the pressure-driven pipes' mixture velocities (fixed-pressure far end,
/// or span) plus every junction pressure; the rows are the implicit-Euler
/// momentum residual per driven pipe (analytic sensitivity to the junction
/// pressures at its ends) and the volume balance sum(s A vM) = 0 per
/// junction. Rate-driven far ends fix their branch velocity, sealed far
/// ends are dead legs; 5.489 (NETLOOP) lets a junction inherit its pressure
/// reference through the span-pipe graph, so each connected component of
/// that graph (not each individual junction) needs at least one
/// fixed-pressure far end: a general ring/loop anchored at any node is
/// solved by the same global Newton, with non-local junctions warm-started
/// from the steady laminar conductance solution over the component. A
/// supplied branch whose junction sits at its outlet (a span whose declared
/// orientation opposes the flow) receives orientation-signed phase rates.
/// After the solve every junction mixes its
/// inflows (holdup/water/hydrate/droplet volume-flow-weighted, temperature
/// heat-capacity-flow-weighted, gas density mass-flux-weighted) and every
/// junction face is set: feeding branches get a fixed-pressure ghost at
/// the mixed state, supplied branches get the junction split imposed as
/// phaseRates with the pipe's own flux functions at the mixed holdup
/// (F + G = vM keeps the volume balance exact; the phase split is exact
/// for the homogeneous closure and closure-approximate with slip). A span
/// pipe can feed one junction and be supplied by the other. The dynamic
/// closure is not supported yet.
class TwoFluidNetwork
{
public:
    explicit TwoFluidNetwork(const TwoFluidNetworkCase& c);

    /// One network step: solve every junction (branch velocities + node
    /// pressure + face state), then advance every pipe.
    void step(double dt);

    double time() const { return t_; }
    std::vector<std::string> pipeNames() const;
    const TwoFluidPipe& pipe(const std::string& name) const;
    std::vector<std::string> junctionNames() const;
    /// Last solved junction pressure, Pa.
    double junctionPressure(const std::string& name) const;
    /// Signed net mixture volume rate into the junction, m3/s (the
    /// balance the Newton closed; ~0 at machine precision).
    double junctionNetRate(const std::string& name) const;
    /// Signed mixture volume rate of each connected pipe INTO the
    /// junction, m3/s (connection order: positive = the pipe feeds the
    /// junction).
    std::vector<double> junctionPipeRates(const std::string& name) const;

private:
    struct EndRef
    {
        int pipe = 0;            // index into pipes_
        bool atOutlet = false;   // the junction sits at the pipe's outlet
        TwoFluidBoundary far;    // the pipe's non-junction boundary
                                 // (sealed for a span pipe's junction end:
                                 // the other end is another junction)
    };
    struct Junction
    {
        std::string name;
        std::vector<EndRef> ends;
        double p = 0;            // last solved junction pressure
        double net = 0;          // last balance residual (diagnostic)
        std::vector<double> rates; // signed per-pipe rates into the node
        // last mixed junction-face state (kept when nothing flows in)
        double alphaJ = 0, waterJ = 0, hydrateJ = 0, waxJ = 0, entrJ = 0,
               inhibJ = 0, sandJ = 0, tJ = 0, rhoJ = 0;
        std::vector<double> zJ; // G1: mixed mole fractions (composition on)
    };
    void solveNetwork(double dt);

    TwoFluidNetworkCase cfg_;
    std::vector<std::unique_ptr<TwoFluidPipe>> pipes_;
    std::map<std::string, int> pipeIndex_;
    std::vector<Junction> junctions_;
    double t_ = 0;
};

/// Network case grammar: the shared physics blocks are the serial ones
/// (fluid/closure/initial/thermal/hydrate); the topology lives in a
/// network{} block:
///   network
///   {
///       pipes { branchA { length 10; diameter 0.02; angleDeg 0;
///                         sections 10; } ... }
///       junctions { J { ends ( branchA.outlet branchB.outlet
///                             outlet.inlet ); } }
///       boundaries
///       {
///           branchA.inlet { type phaseRates; vsl 0.5; vsg 0;
///                           temperature 300; }
///           outlet.outlet { type fixedPressure; p 0; temperature 300; }
///       }
///   }
/// (boundary keys name the pipe end; ends claimed by a junction must not
/// carry a boundary, every other end must. A pipe may join two junctions -
/// a span between nodes with both ends boundary-free:
///   J1 { ends ( srcA.outlet srcB.outlet mid.inlet ); }
///   J2 { ends ( mid.outlet sink1.inlet sink2.inlet ); } )
TwoFluidNetworkCase loadTwoFluidNetworkCase(const Dictionary& caseDict);

} // namespace cf
