#pragma once

#include <string>
#include <utility>
#include <vector>

#include "cf/1d/Network.h"
#include "cf/common/Checkpoint.h"
#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"

namespace cf
{

/// M2 first increment: transient 1D network hydraulics with
///   * pipe inertance  rho*L/A * dQ/dt,
///   * node compliance V/K (K = mixture bulk modulus; K = 0 -> incompressible
///     port enforcing sum(q) = 0),
///   * Darcy-Weisbach friction (same Churchill law as the steady kernel),
///   * valve local loss dp = K rho |v| v / 2 (same K convention as the
///     steady kernel) with optional linear close/open schedules K(t),
///   * gravity head,
///   * or, for a pipe handed to a partner model (`coupledResistance`), that
///     partner's statement of the region's drop - while the region's inertance
///     stays here, because the partner is asked for a drop at an instant,
///     exactly as the steady coupling layer asks it (see src/coupling),
/// advanced by implicit Euler with a Newton solve on (Q, p), plus drift-flux
/// transport of the mobile liquid volume per node (slug tracking) and an
/// exact integrating-factor first-order hydrate kinetics substep.
/// Phase volumes per node: V = V_L (mobile liquid) + V_h (hydrated,
/// immobile) + V_G (gas fills the rest).

struct TransientNodeConfig
{
    std::string name;
    double volume = 0;           // m3, fixed geometric node volume
    double bulkModulus = 0;      // Pa, mixture bulk modulus (0 = incompressible port)
    bool pressureFixed = false;  // Dirichlet pressure
    double pressure = 0;         // fixed value, or initial value for free nodes
    double liquidFraction = 1.0; // initial mobile-liquid fraction of volume
    double hydrateFraction = 0.0;// initial hydrate fraction of total liquid volume
    double hydrateRate = 0.0;    // 1/s, first-order liquid -> hydrate rate
    // J4 (5.452): initial temperature (K) and heater duty (W), read only
    // when the case declares energy{}.
    double temperature = -1;
    double heatInput = 0;
    // 5.737 (LOOP2P): the holdup the node supplies to every pipe that draws
    // from it, read only when the case declares loopDyn{ twoFluid{} }. A
    // static declared value for this increment (the node does not mix its
    // inflows yet -- recorded boundary); -1 = inherit the twoFluid alpha0.
    double loopAlpha = -1;
};

struct TransientPipeConfig
{
    std::string name;
    std::string fromName;
    std::string toName;
    double length = 0;
    double diameter = 0;
    double roughness = 0;
    double elevation = 0; // z(to) - z(from)
    double initialFlow = 0;
    // 5.538 (LOOPDYN): opt-in distributed-loop pipe declarations, read only
    // when the case declares a top-level loopDyn{} block. 0 = inherit the
    // loopDyn default sections; bulkModulus < 0 = inherit its default.
    int sections = 0;
    double bulkModulus = -1;
    // 5.737 (LOOP2P): the pipe's initial per-cell holdup, read only when the
    // case declares loopDyn{ twoFluid{} }; -1 = inherit the twoFluid alpha0.
    double alpha0 = -1;
    double valveK = 0;           // open-valve loss coefficient dp = K rho v^2/2
    // linear schedule: K ramps valveK -> valveKClosed over
    // [valveCloseStart, valveCloseEnd], holds closed, then ramps back over
    // [valveOpenStart, valveOpenEnd]; negative start times disable the ramps
    double valveCloseStart = -1;
    double valveCloseEnd = -1;
    double valveKClosed = 0;
    double valveOpenStart = -1;
    double valveOpenEnd = -1;
    // Pa/(m3/s): hand this pipe's loss to a partner model, the same hook the
    // steady kernel's NetworkPipe::coupledResistance offers. The momentum row
    // then charges R*Q for the region instead of this pipe's own friction; the
    // region's inertance rho*L/A stays on the 1D side, so the partner only has
    // to state the drop it resists. A coupled pipe carries no valve.
    double coupledResistance = 0;
    // Rheology, the same numbers the steady kernel reads (Network.h): at
    // flowIndex > 0 the friction line is Churchill on the Metzner-Reed number
    // instead of rho u d / mu, through the one shared wall-law function.
    // `yieldStress` is the threshold the row's static branch holds against: at
    // rest with |drive| <= 4 tau_0 L / d the momentum row is `Q = 0` and no wall
    // law is read (5.49); that threshold needs a branch integrated in *time*,
    // which is why it is not the steady kernel's rate-bracket dead branch.
    double flowIndex = 0;      // n; 0 = Newtonian (the fluid's own mu)
    double consistency = 0;    // K, Pa.s^n; required when flowIndex > 0
    double yieldStress = 0;    // Pa; 0 = no threshold, the row always has a law
    // Momentum-flux factors of the pipe's end profiles (5.70 / A3): the
    // area-averaged shape factor beta = <v^2>/<v>^2, >= 1 by Cauchy-Schwarz.
    // betaIn = 1 (flat) and betaOut = 1 are the defaults and leave the row
    // untouched. The row charges rho*(betaOut - betaIn)/A^2 * q|q| -- the same
    // account a coupled interface installs as its convective coefficient
    // (5.43), now declarable on a pipe whose own geometry (a section change at
    // a node, an imposed profile) owns the imbalance. On a held pipe the term
    // dies with the rate, exactly like the valve's (5.50): a static wall
    // carries no momentum flux to report.
    double betaIn = 1.0;       // shape factor of the upstream end profile
    double betaOut = 1.0;      // shape factor of the downstream end profile

    // 5.74 (A2): gelation and sub-threshold creep on a yielded pipe. All
    // three default to inert; without them the row is 5.49's rigid statement.
    double gelStrength = 0.0;  // Pa, tau_g_inf: extra static wall stress built
                               // up while the pipe rests (thixotropy asymmetry:
                               // flow clears the gel clock instantly)
    double gelTime = 0.0;      // s, the exponential rebuild constant t_g
    double creepRate = 0.0;    // 1/s, gamma_dot_c of the bi-viscosity
                               // regularisation: below the threshold the row
                               // creeps with mu_eff = mu + tau0/gamma_dot_c
                               // instead of holding Q = 0 exactly

    // Multi-segment valve schedule (opt-in, `valveSchedule { events {...} }`):
    // K(t) is the piecewise-linear interpolation through the event points
    // (t, K), before the first event the first value holds, after the last
    // the last value holds, and ADJACENT EQUAL-t EVENTS ARE A STEP (the value
    // jumps from the earlier point's to the later point's at that instant).
    // Non-empty = the table prices the valve and the single-cycle
    // valveClose/valveOpen keys (and the open-valve `valve` key, which the
    // table would leave unread) are refused at load time.
    bool valveEventsOn = false;
    std::vector<double> valveEventT; // s, ascending, duplicates = steps
    std::vector<double> valveEventK; // loss coefficients, each >= 0
    // 5.405 (T5, §11): set when the case spelled the valve motion through the
    // named `shutIn` / `startup` primitive. The primitive fills EXACTLY the
    // fields valveClose/valveOpen fill, so an alias run is identical to its
    // handwritten twin; this flag only opts the element into the event
    // journal, so a case that never asked for one prints no new lines.
    bool valveJournal = false;

    // 5.190 (E6b): the pig as a KINEMATIC POINT on this pipe's arc. The
    // network transient row carries no per-cell holdup field, so the reduced
    // model reads the one thing the row does have - the pipe's own
    // volumetric rate - and declares the liquid share of it:
    //   v = u0 (1 - beta clamp(H/C, 0, 1)),  x += v dt
    //   H += eta * lambda * |Q| dt / A        (front inventory, m per m2 bore)
    // At the end arc the piled front is released (outVol = H) and the pig
    // freezes. Nothing is written back: H is an inventory and the position
    // is the pig's own; neither reaches a node, a pipe row or a rate.
    // lambda (liquidFraction) is a declaration because the row carries no
    // holdup to derive it from - the honest boundary of a reduced model on
    // a lumped network.
    bool piggingOn = false;
    double pigStartX = 0;        // m, launch arc
    double pigEndX = 0;          // m, arrival arc (0 = the pipe end)
    double pigVelocity = 0;      // m/s, base migration speed u0 (> 0)
    double pigBlockage = 0;      // fraction [0,1): v = u0 (1 - beta H/C)
    double pigPushEfficiency = 0;// fraction [0,1] of swept liquid piled ahead
    double pigFrontCapacity = 0; // m, front inventory that fully chokes the pig
    double pigLiquidFraction = 1.0; // [0,1], liquid share of the pipe's rate

    // 5.235 (E6c): the DYNAMIC pig, opt-in via mass > 0. The kinematic point
    // above prescribes v = u0(1 - beta H/C); the dynamic pig instead integrates
    // its own momentum over the committed step, driven by the pipe's committed
    // pressure drop and resisted by a declared friction and the liquid slug
    // piled ahead of it:
    //   m dv/dt = driveFraction (p_from - p_to) A - f0 - f1 v - kSlug H A
    // implicit Euler, v clamped >= 0; u0 is the launch speed v_0. The front
    // slug H grows by the liquid the pig sweeps as it advances (eta lambda
    // times the swept distance), and feeds back as the kSlug H A resistance
    // (the slug ahead of the pig); a stalled pig stops piling liquid. The
    // blockage/frontCapacity kinematic choke is inert in this mode. Nothing is
    // written back to a rate, node or field, exactly as the kinematic pig.
    double pigMass = 0;            // kg, > 0 enables the dynamic mode
    double pigFrictionForce = 0;   // N, constant Coulomb friction f0 (>= 0)
    double pigFrictionViscous = 0; // N.s/m, linear viscous coefficient f1 (>= 0)
    double pigSlugResistance = 0;  // Pa/m, kSlug: F_slug = kSlug * H * A (>= 0)
    double pigDriveFraction = 1.0; // [0,1], share of the pipe drop driving it

    // ---- Increment 5: the controller family (PID / ESD / PSV). ----
    // Mirrors NetworkPipe's controller fields; the loader parses them and the
    // constructor copies them onto the dynamic geo. controllerType 0 is inert.
    int controllerType = 0;      // 0 none, 1 PID, 2 ESD, 3 PSV, 4 cascade,
                                 // 5 selector, 6 scaler, 7 switch, 8 algebraic
    double controllerKp = 0, controllerKi = 0, controllerKd = 0;
    double controllerSetpoint = 0;
    int controllerMode = 1;      // OLGA MODE 1..5
    // The OLGA keyinfo extension (see NetworkPipe): modern false keeps the
    // minimal semantics, true runs the full law with bias, clamps, ramp,
    // anti-windup, ESD trip/reset and PSV direction/delay.
    bool controllerModern = false;
    bool controllerActuatorOn = false;
    double controllerBias = 0;
    double controllerMinSignal = 0, controllerMaxSignal = 1;
    double controllerMaxChange = 0.2;
    double controllerOpeningTime = 10, controllerClosingTime = 10;
    double controllerManualOutput = 0;
    int controllerOpenMode = 0;  // 0 above, 1 below
    double controllerDelay = 0, controllerReset = 0;
    // ---- Increment 5b: the remaining five (types 4..8), mirroring the
    // NetworkPipe block above; references name the other controller's pipe. ----
    std::string controllerSecondary;
    bool controllerSetpointClamp = false;
    double controllerMinSetpoint = 0, controllerMaxSetpoint = 0;
    std::string controllerHighFrom, controllerLowFrom;
    int controllerInitial = 0;   // selector: 0 high, 1 low
    bool controllerHasLimits = false;
    double controllerLowLimit = 0, controllerHighLimit = 0;
    std::string controllerFunction, controllerInput;
    int controllerMeasure = 0;   // 0 pressure, 1 flow
    int controllerPmcasWindow = 0; // PMCAS moving-average window (0 = inert)
    // ---- Increment 5c: the last six (types 9..14), mirroring NetworkPipe. ----
    int controllerSelectionMode = 0;   // override: 0 low, 1 high
    double controllerAmp1 = 0, controllerAmp2 = 0; // asc dual-slope gains
    double controllerNormRange = 0;  // asc: normalising range (0 = raw error)
    bool controllerRangeCheck = false; // manual: clamp only when true
    std::vector<double> controllerTableX, controllerTableY; // table columns
    double controllerRhoSurface = 0; // std: standard-condition density
    int controllerOutputUnit = 0;    // std: 0 Sm3/s, 1 Sm3/h, 2 Sm3/d
    std::vector<double> controllerCoefficients; // linearcombination weights

    // ---- Increment 6: the leak orifice. ----
    bool leakOn = false;
    double leakDiameter = 0;
    double leakDischargeCoeff = 0.6;

    // ---- Increment 7: the tracer injection. ----
    // Per-species concentration the pipe injects at its upstream end, sized to
    // the case's tracerCount (empty when none).
    std::vector<double> tracerConc;
};

/// 5.190: the live pig state a report reads (one per declared pig).
struct TransientPigState
{
    std::string pipeName;
    bool arrived = false;
    double x = 0;           // m, arc position
    double v = 0;           // m/s, the velocity the last step used
    double front = 0;       // m, swept liquid piled ahead (per m2 of bore)
    double outVol = 0;      // m, cumulative front released at arrival
};

/// 5.190: an ARRIVE event, journalled once when the pig reaches its end arc.
struct TransientPigEvent
{
    std::string pipeName;
    double t = 0;           // s
    double x = 0;           // m
    double v = 0;           // m/s, the velocity that carried it there
    double front = 0;       // m, released inventory
    double outVol = 0;      // m, cumulative released at the event
};

/// Increment 5c-3 (pigout): the OLGA Pig group's output surface, one entry per
/// declared pig, derived from the live state at report time (nothing latched:
/// every number below is a function of the pig's own state, its pipe's
/// declarations and the committed node pressures). The single-phase network
/// honestly carries ZPIG/ZZPIG/UPIG/UPIG_AVRG/REMDIST/REMTIME_AVRG/
/// TSINCELAUNCH/PIGSTA/PIGM/DPPIG; the multiphase/wax-plug family
/// (ALGL/ALGR/HOL*/ID*/PIGWX*/LIQC*/RPIG/PIG*FORCE/TSINCETRAP) has no
/// counterpart in a lumped single-phase row and is recorded as a boundary,
/// not faked. DPPIG is the committed drop across the pig's pipe only for the
/// DYNAMIC pig (mass > 0), whose momentum row actually reads it; the
/// kinematic pig prescribes v = u0(1 - beta H/C) and never prices a force
/// balance, so its DPPIG is 0 with dynamic false.
struct PigOutReadout
{
    std::string pipeName;   // the pig's pipe (one pig per pipe, 5.190)
    double zpig = 0;        // m, arc position (ZPIG)
    double zzpig = 0;       // m, total distance travelled (ZZPIG)
    double upig = 0;        // m/s, velocity the last step used (UPIG)
    double upigAvrg = 0;    // m/s, travelled / time since launch (UPIG_AVRG)
    double remdist = 0;     // m, distance left to the end arc (REMDIST)
    double remtimeAvrg = 0; // s, remdist / upigAvrg, u0 before first motion
                            // (REMTIME_AVRG)
    double tsinceLaunch = 0;// s, time since launch (TSINCELAUNCH; the pig is
                            // launched at construction, t = 0)
    int pigsta = 0;         // PIGSTA: 1 Launched, 2 Pigging, 3 Ready to
                            // (arrived); 0 never printed (no pig = no line)
    double pigm = 0;        // kg, declared mass (PIGM; 0 = kinematic pig)
    double dppig = 0;       // Pa, committed drop across the pipe (DPPIG,
                            // dynamic pig only; 0 + dynamic false otherwise)
    bool dynamic = false;   // mass > 0: the row that makes DPPIG meaningful
};

/// Increment 5c-4 (tracerout): the OLGA Tracer age group's output surface for
/// the single-phase network, one entry per pipe per species, read from the
/// state the march already carries (no new latches). AGETRACER is the age the
/// `tracerAge` line already reports; CONCTRACER is the advected passive
/// fraction -- OLGA splits the concentration by carrier phase (CONCTRACER
/// OIL/WATER), a single-phase network has exactly one carrier, so the
/// fraction is reported under the unified name and the phase split is a
/// recorded boundary, not a guess. MTRACER = conc * rho * A * L and
/// GTTRACER = conc * rho * |Q| are the constant-density readings of "mass of
/// tracer" and "total mass flow rate of tracer" under that single carrier.
/// The droplet/film/gas-field family (GD*/GL*/MG/ML*/SMD*/SMG*/AGEF/AGED/
/// XTRACER*, and the whole Tracer feed group's per-field residence times)
/// has no counterpart in a lumped single-phase row.
struct TracerOutReadout
{
    std::string pipeName;
    int slot = 0;               // species index into the case's tracer names
    std::string species;        // declared name (T1, T2, ...)
    double conc = 0;            // passive fraction carried by the row (CONCTRACER)
    double age = 0;             // s, AGETRACER
    double mass = 0;            // kg, MTRACER = conc * rho * A * L
    double rate = 0;            // kg/s, GTTRACER = conc * rho * |Q|
};

/// Increment 5c-5 (valveout): the OLGA Valve group's output surface for the
/// single-phase network, one entry per pipe carrying a base valve
/// declaration. The kernel's valve is a local loss priced by a schedule
/// K(t): the row evaluated it at the implicit new time level, which is
/// exactly the clock time at a report, so the readout re-reads the same
/// schedule at t_ and needs no new latch. The honest subset is the row's
/// own hydraulic reading: GVALVE = rho*|Q| is the mass flow through the
/// valve, VALVDP = K*rho*U^2/2 the drop the row actually charged, UVALVE =
/// Q/A the signed velocity through the bore, PVALVE the committed upstream
/// (from-node) pressure and ARCH = pi*D^2/4 the area K is priced against.
/// The critical-flow family (GCRIT/UCRIT/WCRIT/ICRIT/NCRITTR), the acoustic
/// family (NSA*), the temperature family (TVALVE/TVALVEOUT/TTHRC),
/// THROATSLIP, VALSCC and the actuator sizing keys (CV/VALVAR/VALVESIZE/
/// VALVOP) have no counterpart in a single-phase incompressible K-row: a
/// recorded boundary, not a fake. The SSSV and the choke print their own
/// K lines, and a controller's opening rides the `ctrl` line; valveOut
/// reports only the pipe's own base valve schedule.
/// Increment 5.405 (T5, §11): one shut-in / start-up state transition, read
/// at a report clock. `value` is what the committed row actually used: the
/// effective loss coefficient K for a pipe valve, the m3/s rate for a source.
/// The phases are the primitive's own words -- a pipe runs
/// open -> rampClose -> closed -> rampOpen -> open, a source
/// off -> rampUp -> on -> rampDown -> off -- so the log states the shut-in
/// narrative instead of leaving the user to diff the series.
struct ShutInRecord
{
    std::string kind;   // "pipe" | "source"
    std::string name;
    std::string phase;
    double t = 0;       // s, the report clock the transition was read at
    double value = 0;   // K (pipe) or m3/s (source) at that clock
};

struct ValveOutReadout
{
    std::string pipeName;
    double kv = 0;      // the effective K(t) the committed row used
    double gvalve = 0;  // kg/s, GVALVE = rho * |Q|
    double valvdp = 0;  // Pa, VALVDP = K * rho * U^2 / 2 (magnitude)
    double uvalve = 0;  // m/s, UVALVE = Q / A, signed along the pipe
    double pvalve = 0;  // Pa, PVALVE: committed from-node pressure
    double arch = 0;    // m2, ARCH: the bore area the K is priced against
};

/// Increment 5c-6 (leakout): the OLGA Leak group's output surface for the
/// single-phase network, one entry per pipe carrying a `leak{}` declaration.
/// The kernel's leak is the increment-6 orifice -- `q = Cd * A * sqrt(2 rho
/// dp)` with dp the committed to-node pressure minus atmosphere -- so the
/// readout re-reads the same law on the same committed state at report time
/// and needs no new latch; LMLEAK is the running total the march already
/// accumulates. The honest subset is the row's own hydraulic reading:
/// LMLEAK (kg discharged), GTLEAK = rho*q (kg/s), QTLKEX = q (m3/s to the
/// surroundings), PTLEAK (the committed upstream pressure the orifice sees)
/// and WLLEAK = GTLEAK/A (the orifice's mass flux). The per-phase families
/// (CG*/GL*/GW*/X*/AC* splits), the std-condition flow family (Q*STLK), the
/// temperature family (TLEAK/TLEAEX/GLVTEMP), HLEAK's enthalpy and the
/// valve-sizing keys (PTROPEN/DPPROD) have no counterpart in a single-phase
/// incompressible orifice: a recorded boundary, not a fake.
struct LeakOutReadout
{
    std::string pipeName;
    double lmlkg = 0;   // kg, LMLEAK: cumulative discharged mass
    double gtleak = 0;  // kg/s, GTLEAK = rho * q (0 while dp <= 0)
    double qtleak = 0;  // m3/s, QTLKEX: volume rate to the surroundings
    double ptleak = 0;  // Pa, PTLEAK: committed to-node pressure
    double wlleak = 0;  // kg/(s m2), WLLEAK = GTLEAK / A_orifice
};

/// Increment 5c-7 (pumpout): the OLGA Pump group's output surface for the
/// single-phase network, one entry per pipe carrying an ESP declaration. The
/// kernel's pump is the increment E7a ESP -- the affinity-scaled quadratic
/// head N^2 H0 - (H0-Hq) q^2/Qr^2 per stage, with the first-order speed lag
/// -- so the readout re-reads the state the march already latched and needs
/// no new latch. The honest subset is the row's own hydraulic reading:
/// PUMPSPEED (the N/Nref the last solved step used), PUMPHEAD (m), PUMPDP =
/// rho g H (Pa), PUMPQT (the committed pipe rate, m3/s signed along the pipe),
/// PUMPGT = rho * PUMPQT and PUMPHP = PUMPDP * PUMPQT (W). The bypass and
/// recycle families (PUBY*/PURE*), the per-phase splits (PUMPQG/QL/GG/GL),
/// PUMPQB back-flow, the efficiency family (PUMPHEFF/PUMPVOLEFF), PUMPTH
/// torque and the valve-position keys have no counterpart in a single-phase
/// affinity pump with no clearance volume: a recorded boundary, not a fake.
struct PumpOutReadout
{
    std::string pipeName;
    double pumpspeed = 0; // -, N/Nref the last solved step used
    double pumphead = 0;  // m, PUMPHEAD: the curve at the committed rate
    double pumpdp = 0;    // Pa, PUMPDP = rho * g * PUMPHEAD
    double pumpqt = 0;    // m3/s, PUMPQT: committed pipe rate (signed)
    double pumpgt = 0;    // kg/s, PUMPGT = rho * PUMPQT
    double pumphp = 0;    // W, PUMPHP = PUMPDP * PUMPQT (hydraulic power)
};

/// Increment 5c-8 (wellout): the OLGA Well group's output surface for the
/// single-phase network, one entry per declared reservoir (5.185). The
/// kernel's well is the one-sided PI influx -- q = J max(p_res - p_node, 0)
/// with the sandface gas fraction a declared input -- so the readout reuses
/// exactly the numbers the existing `reservoir` line prints and needs no new
/// latch. The honest subset is the row's own inflow reading: GTWELL = rho*q
/// (kg/s total), CGGWELL = rho*q*g (the declared-fraction gas split, the
/// same g the march injected with), GLWELL = rho*q*(1-g) and PTRES (the
/// declared pore pressure). The std-condition volume families (Q*STWELL/
/// ACCQ*STWELL), the steady-state twins (GGSWST/GLTWST/...), the cone fronts
/// (GASFRT/OILFRT/WATFRT), the Forchheimer coefficients (BINJCALC/...), the
/// enthalpy (HWELL), the water phase (CGWWELL/GLTW*) and the composition
/// fractions (X*/Z*) have no counterpart in a single-phase incompressible
/// PI influx with no surface flash: a recorded boundary, not a fake.
struct WellOutReadout
{
    std::string name;
    std::string nodeName;
    double ptres = 0;   // Pa, PTRES: declared pore pressure
    double gtwell = 0;  // kg/s, GTWELL = rho * q
    double cggwell = 0; // kg/s, CGGWELL = rho * q * gasFraction
    double glwell = 0;  // kg/s, GLWELL = rho * q * (1 - gasFraction)
};

/// Increment 5c-9 (nodeout): the OLGA Node group's output surface for the
/// single-phase network, one entry per declared reservoir (the kernel's
/// boundary influx node, 5.185). The four flow readings are the same
/// committed numbers the `reservoir`/`wellOut` lines print; the four
/// derivative readings are the PI law's own closed-form slope at that state:
/// q = J max(p_res - p_node, 0) prices dq/dp_node = -J while underbalanced
/// and 0 while clamped, so dGG/dp = -rho*J*g and dGLTHL/dp = -rho*J*(1-g),
/// with the reciprocal dp/dG entries their exact inverses where the phase
/// share is nonzero (0 where a declared fraction kills the phase -- no
/// inverse of a constant zero). The water phase (GLTWTBOU/DGLTWTDPB/
/// DPBDGLTWT), the fluid temperature (TMBOU) and the per-component families
/// (CGG*/CGLT*BOU) have no counterpart in a single-phase incompressible PI
/// influx with no composition: a recorded boundary, not a fake.
struct NodeOutReadout
{
    std::string name;
    std::string nodeName;
    double ptbou = 0;      // Pa,  PTBOU: the node's committed pressure
    double gtbou = 0;      // kg/s, GTBOU = rho * q
    double ggbou = 0;      // kg/s, GGBOU = rho * q * gasFraction
    double glthlbou = 0;   // kg/s, GLTHLBOU = GTBOU - GGBOU
    double dggdpb = 0;     // kg/(s Pa), DGGDPB = -rho * J * g while active
    double dglthldpb = 0;  // kg/(s Pa), DGLTHLDPB = -rho * J * (1-g)
    double dpbdgg = 0;     // Pa s/kg, DPBDGG = 1 / DGGDPB where defined
    double dpbdglthl = 0;  // Pa s/kg, DPBDGLTHL = 1 / DGLTHLDPB where defined
};

/// Increment 5c-10 (branchout): the OLGA Branch group's output surface for
/// the single-phase network, one entry per pipe (the kernel's flowpath). The
/// four drop readings are the committed momentum row's own terms re-read at
/// the report clock -- dp = p_from - p_to splits into the static head
/// rho*g*elevation (DPGBR), the wall law on the committed rate (DPFBR, the
/// same frictionDp/partner-resistance branch the row used) and the pipe's
/// own additional charges: the base-valve K term plus the 5.70 convective
/// term (DPABR). The row's remaining accounts each have their own line and
/// are recorded boundaries here, not folded in: an SSSV/choke extra K or a
/// controller closing term rides the same valve account but prints on its
/// own row, an ESP rise prints on the pumpOut row, and the inertance
/// rho*L/A*(q - qPrev)/dt is re-derivable from consecutive frames. The
/// inventory pair (TOTRHO = rho, single phase = mixture density; TOTMASS =
/// rho * A * L) and MEANPTBRCT are the same committed numbers. The
/// per-phase content families (GAS*/OIL*/WAT*/LIQ*), the accumulated
/// boundary flows (C*IN/C*OUT/R*IN/R*OUT), the hydrate/wax statistics, the
/// temperature extrema and the restart totals have no counterpart in a
/// single-phase incompressible network: recorded boundaries, not fakes.
struct BranchOutReadout
{
    std::string pipeName;
    double dpbr = 0;       // Pa, DPBR = p_from - p_to (committed nodes)
    double dpfbr = 0;      // Pa, DPFBR: the wall law (or partner R*q) at q_
    double dpgbr = 0;      // Pa, DPGBR = rho * g * elevation
    double dpabr = 0;      // Pa, DPABR: base-valve K term + convective term
    double meanptbrct = 0; // Pa, MEANPTBRCT = (p_from + p_to) / 2
    double totrho = 0;     // kg/m3, TOTRHO: single phase = mixture density
    double totmass = 0;    // kg, TOTMASS = rho * A * L
};

/// Increment 5c-11 (volumeout): the OLGA Volume group's output surface on the
/// transient network, read from the committed per-node inventory the march
/// already carries -- no new latches. The lumped node IS the section, so the
/// section-volume family maps onto the node's declared volume and the two
/// inventory fields vL/vH the transport and hydrate kinetics steps book:
///   VOLUME = the declared node volume (constant, m3)
///   HOL    = vL / V      (liquid holdup, the `node` line's own alpha)
///   BEHYD  = vH / V      (hydrate volume fraction of the section)
///   AL     = 1 - HOL - BEHYD (void fraction: the gas the compliance fills)
/// The fractions sum to exactly one on every frame, and the inventory change
/// between consecutive frames re-derives from the same frames' `pipe` Q,
/// `node` alpha and `reservoir` q lines plus the declared source -- the
/// volume-conservation identity closes from the output alone. The 342
/// remaining Volume entries are per-phase film/droplet/bed splits
/// (HOLHL*/HOLWT*/ALFM*/CHOL*), wax/hydrate deposition thicknesses (DX*),
/// specific masses (CM*/MD*/MG*), particle beds and geometry echoes of
/// multi-branch flowpaths: recorded boundaries, not fakes, in a single-phase
/// incompressible lumped network.
struct VolumeOutReadout
{
    std::string nodeName;
    double volume = 0; // m3, VOLUME: the declared section volume
    double hol   = 0;  // -, HOL = vL / V (liquid holdup fraction)
    double behyd = 0;  // -, BEHYD = vH / V (hydrate volume fraction)
    double al    = 0;  // -, AL = 1 - HOL - BEHYD (void fraction)
};

/// Increment 5c-12 (sourceout): the OLGA Source group's output surface, read
/// from the committed source schedule the march already re-sums -- no new
/// latches. One entry per declared source; the rate is the schedule itself
/// re-read at the report clock (the same value step() priced the transport
/// with), and the mass rates are that rate through the one fluid density:
///   q        = rate(t_): the declared volumetric injection (m3/s, echo)
///   GTSOUR   = rho * q              (source total mass rate, kg/s)
///   GLSOUR   = rho * q * fraction (liquid share: the ENTRY's own declared
///                                    fraction, the same number the vL
///                                    bookkeeping multiplied this entry's
///                                    rate by; entries on a shared node sum
///                                    to the booked share)
///   CGGSOUR  = GTSOUR - GLSOUR      (the remainder, the void the node's
///                                    compliance fills; identity closes)
///   PTSOUR   = p at the target node (the source's own pressure tap)
/// The 34 remaining Source entries are standard-volume splits (Q*STSOUR and
/// their ACCQ* integrals), per-phase mass rates for oil/water (CGHSOUR/
/// GLHLMA/GLTWTSOUR/GLWTMA), tracer, enthalpy and temperature (HSOURC/
/// TMSOUR/TSOUR), flow-pressure derivatives (DG*SDP/DPD*) and composition
/// fractions (X*/Z*): recorded boundaries of a single-phase isothermal
/// lumped source, not fakes.
struct SourceOutReadout
{
    std::string srcName;   // the declared source name (block key; for a
                           // sourceSchedule entry, the target node's name)
    std::string nodeName;  // the node it injects into
    double q        = 0;   // m3/s, rate(t_) re-read from the schedule
    double gtsour   = 0;   // kg/s, GTSOUR = rho * q
    double glsour   = 0;   // kg/s, GLSOUR = rho * q * fraction
    double cggsour  = 0;   // kg/s, CGGSOUR = GTSOUR - GLSOUR
    double ptsour   = 0;   // Pa, PTSOUR = node pressure
};

/// 5.475 (G2): the OLGA Global group's honest single-phase subset. The
/// incompressible lumped network carries one mass account: the booked liquid
/// inventory sum_i (vL_i + vH_i) over the FREE nodes (fixed nodes are
/// infinite-pressure boundaries and hold no tracked mass), through the one
/// constant density. Read from the committed state and the report-only
/// cumulative ledger the march keeps (no law reads any of these, so every
/// existing trace stays byte-identical):
///   RMLGT      = rho * sum_free (vL + vH)            current total mass, kg
///   RMTOT0     = rho * sum_free (vL + vH)|initial    initial total mass, kg
///   RMDEL      = (RMLGT - RMTOT0) / RMTOT0           relative change from start
///   ABSMASSERR = |RMLGT - RMTOT0 - cumulative net boundary mass inflow|, kg
///   RELMASSERR = ABSMASSERR / RMTOT0                 (-)
///   NINTGR     = committed time steps so far
///   VOLGBL     = max |step volume-balance residual| / total free volume (-)
///   HT         = last committed time-step size, s
/// The remaining Global entries (energy family REGT/REERR/RMTOT/RMOUT/RETOT,
/// composition ACCRECOVERIES, drift/speed family DRIFTTIME/LAGFACT/SPEED/...,
/// slug counters NSLUG/SLUPRO, time-step criteria HTCRIT/HTCRITSEC) have no
/// counterpart in a single-phase isothermal incompressible network: recorded
/// boundaries, not fakes.
struct GlobalOutReadout
{
    double rmlgt = 0;        // kg, RMLGT
    double rmtot0 = 0;       // kg, RMTOT0
    double rmdel = 0;        // -, RMDEL
    double absMassErr = 0;   // kg, ABSMASSERR
    double relMassErr = 0;   // -, RELMASSERR
    long long nintgr = 0;    // -, NINTGR
    double volgbl = 0;       // -, VOLGBL
    double ht = 0;           // s, HT
};

/// Multi-segment source schedule (opt-in, top-level
/// `sourceSchedule { node <name>; events {...} }`): rate(t) through the event
/// points, same interpolation and step semantics as the valve table. The
/// targeted node must not also be priced by a `sources {}` entry.
struct TransientSourceSchedule
{
    std::string nodeName;
    std::vector<double> eventT;   // s, ascending, duplicates = steps
    std::vector<double> eventRate; // m3/s at each point
};

struct TransientSource
{
    std::string name;    // the sources{} block key (the declared source's name)
    std::string nodeName;
    double rate = 0;     // m3/s total injected volume (used when no schedule)
    double fraction = 1; // liquid fraction of the injected volume
    double temperature = -1; // J4 (5.452): injection temperature (K), read
                             // only under energy{}; -1 carries the node's own
    // Optional linear ramp schedule, same shape as valveClose / valveOpen on a
    // pipe: rate ramps from 0 to openRate over [start, end], holds at openRate,
    // then ramps back to 0 over [reopenStart, reopenEnd]. start < 0 disables
    // the schedule and `rate` is used for the whole run; reopenStart < 0 keeps
    // the source on at openRate after the ramp. Continuous in t.
    double openRate = 0;
    double start = -1, end = -1;
    double reopenStart = -1, reopenEnd = -1;
    // Increment 5.405 (T5, §11): the named shut-in / start-up primitive.
    // `startup` maps onto the ramp fields above (bit-identical to writing
    // schedule{ openRate; close{...} } by hand). A BARE `shutIn` has to hold
    // the declared rate until its window opens, which the single-cycle ramp
    // cannot say (it is off before `start`), so it compiles onto the same
    // piecewise-linear table the top-level sourceSchedule block reads.
    // `shutInT0/T1` are the declared window, for the journal; `journal` is the
    // opt-in, inert on every case that does not use the primitive.
    bool useTable = false;
    bool journal = false;
    std::vector<double> eventT, eventRate;
    double shutInT0 = -1, shutInT1 = -1;
};

// ---- 5.474 (F2): NETCONTROL network-level control preset -------------------
// The existing controllers{} family (Increment 5/5b/5c, OLGA keyinfo) rides
// ONE pipe and measures that pipe's own gauge (rate or from-node pressure).
// A PIPESIM NETCONTROL preset is a NETWORK-level dispatch: a target quantity
// measured somewhere in the network drives one actuator element. The public
// PIPESIM preset catalogue is proprietary and not reproduced; this block
// implements the publicly stated composition -- target quantity -> actuator
// -- with the SAME PID law, clamp and actuator fold the controller family
// already ships:
//     e_n = action * (setpoint - measured_n)        (state at step entry)
//     I_n = I_{n-1} + e_n dt,  D_n = (e_n - e_{n-1}) / dt
//     u_n = clamp(minSignal, maxSignal, kp e_n + ki I_n + kd D_n)
//     kv[actuator] += (1 - u_n) * 1e4
// Conditional integration (the controllers{} WINDUP anchor) holds the
// integral while the output is clamped, so a saturated loop can leave
// saturation without an unbounded windup tail.
// The measurement is either a node pressure (pPrev) or a pipe volumetric
// flow (qPrev); the actuator is a pipe's valve opening. The same latch /
// commit discipline as the pipe controllers applies (solveStep writes the
// latches; commitStep advances the memories, so a re-solved step cannot
// double-count). Boundary: one dispatch per loop, declared preset catalogue
// of Pipesim not public, no multi-loop optimisation/solver (that is the
// steadyOptimize line) - a recorded boundary, not a fake.
struct TransientNetControlConfig
{
    std::string name;       // the loop's key in netControl{}
    int measureKind = 0;    // 0 node pressure (Pa), 1 pipe flow (m3/s)
    std::string targetName; // node or pipe whose quantity is measured
    double setpoint = 0;    // target value (Pa or m3/s)
    std::string actuatorName; // pipe whose valve opening is driven
    double kp = 0, ki = 0, kd = 0; // gains, >= 0, at least one > 0
    double minSignal = 0, maxSignal = 1; // opening clamp
    int action = 1;         // +1 direct, -1 reverse
    double initial = 1;     // opening before the first step
};

struct NetControlReadout
{
    std::string name;
    double measured = 0;
    double setpoint = 0;
    double error = 0;
    double opening = 1;
};

// ---- E7a (§5.177): opt-in transient wellbore equipment ---------------------
//
// HONEST BOUNDARIES (all three are declarative stand-ins, not actuator models):
//  * SSSV is a CONTROLLED shutoff element. It is a declared K(t) step/ramp that
//    ends in a sealed (Q = 0) momentum row, with a sealing latch after full
//    close. There is no valve actuator, stroke, hydraulic timing or failure
//    mode: the crew issues the close/reopen times, the element obeys them.
//  * Choke is a DECLARATIVE throttle. It is one loss coefficient K in the same
//    quadratic convention the row already uses for a valve, either declared
//    directly or converted from an equivalent orifice diameter and discharge
//    coefficient. No critical-flow branch, no multiphase slip, no erosion.
//  * Artificial lift is a SIMPLIFIED ESP dynamic. A quadratic head curve at
//    unit speed (affinity scaling H ~ N^2) plus a lumped first-order lag of the
//    shaft speed toward a commanded setpoint. It is neither a motor model nor
//    a pump pressure/velocity field: the lag is one state, the curve algebraic.
// All three are opt-in. A case declaring none of them advances the exact
// pre-E7a row, bit for bit. A pipe carries at most one wellbore element and
// none of them may share a pipe with a base `valve` declaration.
//
// Each element is a top-level block keyed by element name, e.g.
//   sssv  { S1 { pipe P1; openK 0; closedK 1e12; close { start 2; end 2; }
//                 reopen { start 8; end 8; } } }
//   choke { C1 { pipe P2; diameter 0.02; dischargeCoeff 0.62; } }
//   esp   { E1 { pipe P3; stages 4; shutoffHead 60; headAtRate 25; rate 0.01;
//                speed0 1; speedCmd 1.4; speedCmdTime 3; speedTau 1.5; } }

struct TransientSssvConfig
{
    std::string name;         // element name (the dictionary key)
    std::string pipeName;     // target pipe, resolved by name at load
    double openK = 0;         // loss coefficient while open, >= 0
    double closedK = 1e12;    // loss coefficient at full close, >= openK
    double closeStart = -1;   // s, close ramp start (== end is an instant step)
    double closeEnd = -1;     // s, close ramp end; from here the row is sealed
    double reopenStart = -1;  // s, reopen ramp start (seal clears); -1 = never
    double reopenEnd = -1;    // s, reopen ramp end
};

struct TransientChokeConfig
{
    std::string name;
    std::string pipeName;
    double k = 0;             // direct loss coefficient (valve K convention)
    double diameter = 0;      // equivalent orifice diameter, m (alt. to k)
    double dischargeCoeff = 0;// Cd in (0,1], required when diameter is declared
};

struct TransientEspConfig
{
    std::string name;
    std::string pipeName;
    double stages = 1;        // number of identical stages
    double shutoffHead = 0;   // H0, m of head at zero rate, unit speed
    double headAtRate = 0;    // Hq, m of head at rate `rate`, unit speed
    double rate = 0;          // Qr, m3/s where headAtRate is quoted
    double speed0 = 1;        // initial speed N/Nref, > 0
    double speedCmd = 1;      // commanded speed after speedCmdTime, > 0
    double speedCmdTime = 0;  // s, when the step command is issued, >= 0
    double speedTau = 0;      // s, first-order lag; <= 0 = instantaneous step
};

// ---- 5.537 (STMACH): opt-in transient station fluid machinery -------------
//
// A pump station or compressor station on one pipe (one element per pipe,
// like sssv/choke/esp). The machine adds its pressure rise along the flow
// direction to the pipe's momentum row, with the affinity law on the shaft
// speed (first-order lag, closed form on the time-only schedule, exactly the
// 5.457 ESP schedule) and the quadratic curve fall-off:
//   pump (head in m, unit speed):
//     parallel: rise = rho g h(q / u, N)      (identical units share head)
//     series:   rise = rho g u h(q, N)
//     h(q, N) = max(0, N^2 H0 - (H0 - Hq) q^2 / Qr^2),  u = running units
//   compressor (rise in Pa, unit speed, parallel units):
//     rise = max(0, N^2 R0 - (R0 - R1) q_c^2 / (u^2 Qr^2)),  q_c = q + q_r
//     antisurge recycle: q_r = clamp(recycleGain (surgeFlow - q), 0,
//                                    recycleMax)      (latched at step entry)
//   effective running units: `running` or the piecewise-linear runTime/runUnits
//   table (fractional during a ramp); u = 0 leaves no head.
//   check valve: a seal latch at step entry -- when the shutoff drive
//     dp - rho g elev + rise(q = 0) <= 0 the row is Q = 0 for that step
//     (re-evaluated from the committed state, so a re-solve is idempotent).
struct TransientStationMachConfig
{
    std::string name;
    std::string pipeName;
    int kind = 0;               // 0 pump, 1 compressor
    double units = 1;           // installed units (> 0)
    bool series = false;        // pump only: series arrangement
    double shutoffHead = 0;     // pump: m at zero rate, unit speed
    double headAtRate = 0;      // pump: m at `rate`, unit speed
    double shutoffRise = 0;     // compressor: Pa at zero throughput, unit speed
    double riseAtRate = 0;      // compressor: Pa at `rate`, unit speed
    double rate = 0;            // m3/s where the curve point is quoted
    double speed0 = 1;          // initial speed N/Nref
    double speedCmd = 1;        // commanded speed after speedCmdTime
    double speedCmdTime = 0;    // s, command instant
    double speedTau = 0;        // s, first-order lag; <= 0 = instant step
    double running = 1;         // effective running units (loader defaults to units)
    bool hasRunTable = false;   // runTime/runUnits declared
    std::vector<double> runT, runU;
    bool checkValve = false;    // seal the pipe when the shutoff drive <= 0
    double surgeFlow = 0;       // compressor: m3/s surge threshold (0 = off)
    double recycleGain = 1;     // compressor: recycle slope (dimensionless)
    double recycleMax = 0;      // compressor: recycle ceiling, m3/s
};

/// The readout of one station machine at the last committed step, 17-digit
/// printed so a checker re-derives the whole march from the output alone.
struct StationMachReadout
{
    std::string name;
    std::string pipeName;
    int kind = 0;               // 0 pump, 1 compressor
    double units = 0;           // effective running units the step used
    double speed = 1;           // N/Nref the step used
    double rise = 0;            // Pa, pressure rise the row charged
    double recycle = 0;         // m3/s, antisurge recycle flow (0 for pumps)
    bool surge = false;         // compressor flow below surgeFlow
    bool sealed = false;        // check valve sealed the pipe (Q = 0)
};

// ---- 5.185 (W-class): opt-in well-control reservoir inflow -----------------
//
// HONEST BOUNDARIES (a lumped node model of the well, not a multiphase
// wellbore solver):
//  * The inflow is one linear productivity-index law at ONE node,
//    q = J * max(p_res - p_node, 0). Radial Darcy inflow is linearised, the
//    skin is not modelled, and an OVERBALANCED node takes no leak-off into the
//    formation (the influx simply stops at zero, it never reverses).
//  * The influx carries a DECLARED gas volume fraction. The node engine books
//    volume (liquid inventory + gas filling the rest through the node's
//    compliance), so it cannot resolve gas expansion/migration up the column,
//    which is what turns a real kick into a blowout. What is modelled is the
//    volume account: pit gain, cumulative gas volume, the underbalance drive
//    and the shut-in pressure build.
//  * Shut-in is whatever element the case already has (a valve K ramp, an
//    SSSV, a choke). The reservoir adds no BOP ram, no annular friction and no
//    surface-pressure control loop.
//  * The kill-mud and SIDPP readouts are the static definitions:
//    rho_kill = p_res / (g * depth) and SIDPP = p_res - rho_mud g depth. They
//    are algebra, not a kill schedule.
//
// Grammar (top-level block keyed by reservoir name):
//   reservoir
//   {
//       RES { node BH; pressure 4.0e7; productivityIndex 5e-9;
//             gasFraction 0.2; depth 3000; }
//   }
// One reservoir per node; the node must be free (not fixedPressure), must
// carry a positive bulkModulus, and must not also be priced by a sources{}
// entry or a sourceSchedule (one rate account per node).
struct TransientReservoirConfig
{
    std::string name;          // reservoir name (the dictionary key)
    std::string nodeName;      // free node the reservoir feeds
    double pressure = 0;       // Pa, pore pressure (> 0)
    double productivityIndex = 0; // J, m3/(s Pa) (> 0)
    double gasFraction = 0;    // gas volume fraction of the influx [0,1)
    double depth = 0;          // m, node TVD (> 0); prices the kill-mud report
    double temperature = -1;   // J4 (5.452): influx temperature (K) under
                               // energy{}; -1 = the node's own (neutral)
    // 5.536 (WELLCOUP): dynamic material-balance depletion. When both keys
    // are declared the reservoir pressure is a state, not a constant:
    //   p_res(t+dt) = p_res(t) - dt * q / storage,  storage = volume * ct
    // with q the step's committed PI influx (m3/s) and storage the pore
    // compressibility-volume product (m3/Pa). The PI law, every readout and
    // the kill-mud numbers read the updated pressure from the next step on.
    // Absent, the reservoir keeps its declared constant pressure bit for bit.
    bool depleting = false;
    double reservoirVolume = 0;   // m3, pore volume
    double compressibility = 0;   // 1/Pa, total compressibility
};

// ---- 5.535 (STATIONVES): opt-in transient station vessels -----------------
//
// A station vessel is a process vessel attached to one free node: the node's
// own geometric volume is the vessel shell and the node's committed mobile
// liquid volume is the holdup, so the drift-flux transport, sources and the
// reservoir share already book into the vessel exactly as they book into the
// node. What the station adds is the process equipment around that shell:
//
//  * liquid outlet, off-taking from the node's liquid inventory at the rate
//    latched at step entry from the committed level L = vL / area:
//      model level: q = clamp(gain * (L - setpoint), 0, max)   (a proportional
//                   level controller; closes at the setpoint)
//      model drain: q = rate while L > deadband, else 0        (a constant
//                   drain on a deadband: the slug catcher's drain valve)
//    The off-take enters the node continuity as an outflow (so the vessel
//    pressure falls as the liquid leaves) and leaves the node's liquid
//    inventory in commitStep; it cannot drain more than the vessel holds.
//  * gas outlet (back-pressure valve), implicit in the pressure Newton row:
//      qG = conductance * max(p - pressure, 0)
//    and cumulative vented gas volume at vessel conditions.
//  * carryover: liquid above `capacity` (default the node volume) cannot be
//    held and leaves with the gas, the slug catcher's carry-over rate; the
//    cumulative carry-over volume is reported.
//  * high-level protection: when `highLevel` is declared and the committed
//    level reaches it, the trip latches (no reset) and seals the gas outlet
//    -- the level trip that keeps liquid out of the gas line.
//
// Every number is a declared case quantity; absent the block nothing is
// allocated, no row changes and every trace is byte-identical.
struct TransientStationConfig
{
    std::string name;
    std::string nodeName;
    double area = 0;            // m2, plan area: level = vL / area
    bool hasLiquid = false;     // a liquidOutlet{} block was declared
    bool levelModel = true;     // true: level controller, false: drain valve
    double setpoint = 0;        // m, level-model setpoint
    double gain = 0;            // m3/(s m), level-model proportional gain
    double maxRate = 0;         // m3/s, level-model outlet ceiling
    double drainRate = 0;       // m3/s, drain-model constant rate
    double deadband = 0;        // m, drain-model level deadband
    bool hasGas = false;        // a gasOutlet{} block was declared
    double gasPressure = 0;     // Pa, back-pressure valve set pressure
    double gasConductance = 0;  // m3/(s Pa), valve conductance
    double capacity = 0;        // m3, liquid capacity before carry-over (0 =
                                // the node volume)
    bool hasTrip = false;       // a highLevel threshold was declared
    double tripLevel = 0;       // m, latched trip threshold
};

/// The station readout of one vessel at the last committed step. Every field
/// is a report of the state the march actually reached.
struct StationReadout
{
    std::string name;
    std::string nodeName;
    double level = 0;            // m, vL / area
    double liquidVolume = 0;     // m3, committed mobile liquid holdup
    double gasVolume = 0;        // m3, volume - vL - vH
    double qLiq = 0;             // m3/s, committed liquid off-take
    double qGas = 0;             // m3/s, committed gas vent
    double qCarry = 0;           // m3/s, carry-over rate
    double cumLiq = 0;           // m3, cumulative liquid off-take
    double cumGas = 0;           // m3, cumulative gas vent (vessel conditions)
    double cumCarry = 0;         // m3, cumulative carry-over
    bool alarm = false;          // level >= highLevel (instantaneous)
    bool tripped = false;        // latched high-level trip
};

/// The well-control readout of one reservoir at the last committed step. Every
/// field is a report of the state the march actually reached -- the influx law
/// reads the node pressure, the cumulative volumes are the step's own trapezoid
/// of that rate (the implicit new-level rate), and the two static numbers are
/// the definitions above.
struct ReservoirReadout
{
    std::string name;
    std::string nodeName;
    double pressure = 0;        // Pa, pore pressure (declared, or the 5.536
                                // depleted state when depleting is true)
    double nodePressure = 0;    // Pa, the node's committed pressure
    double influx = 0;          // m3/s, J max(p_res - p_node, 0)
    double gasInflux = 0;       // m3/s, influx * gasFraction
    double volume = 0;          // m3, cumulative volume injected
    double gasVolume = 0;       // m3, cumulative gas volume injected
    double underbalance = 0;    // Pa, p_res - p_node (> 0 = underbalanced)
    bool underbalanced = false; // p_node < p_res
    double killMudWeight = 0;   // kg/m3, p_res / (g depth)
    double sidpp = 0;           // Pa, p_res - rho_mud g depth (static)
    // 5.536 (WELLCOUP): dynamic material-balance arms. depleting is false on
    // every reservoir that declares no volume/compressibility pair, so the
    // 12-digit `reservoir` line of every existing case is untouched; the
    // depleting case also prints its own 17-digit `reservoirDep` line.
    bool depleting = false;
    double storage = 0;         // m3/Pa, volume * compressibility
};

// ---- 5.226 (W-class): opt-in distributed well control ---------------------
//
// HONEST BOUNDARIES (a marched annulus string, not a coupled two-fluid
// wellbore):
//  * The annulus is a vertical string of segments discretised into cells along
//    depth. Each cell books a gas standard-volume inventory (pV = const, the
//    ideal expansion law) and a mixture velocity. Gas migrates upward by the
//    declared graded drift-flux slip vG = vM + vdrift*(1 - alphaG) and expands
//    as the hydrostatic head drops; the liquid counter-flow that keeps the
//    column full is implicit (the cell volume is fixed, the gas fills pV of
//    it). This is the distributed upgrade of the 5.185 lumped node: the gas
//    now MOVES up the column and EXPANDS, which is what turns a kick into a
//    pressure build at the top.
//  * The march is explicit and reads the network (the bottom cell pressure,
//    or a declared bottom pressure) but never writes back into the node/pipe
//    solve -- exactly the reduced-model idiom the 5.190 pig uses. A case that
//    declares no annulus advances the 5.185 node bit for bit and prints no
//    annulus line.
//  * Annular friction is distributed per cell by Darcy-Weisbach on the
//    hydraulic diameter De = outerD - innerD, with a declared friction factor
//    or the same Churchill blend the steady kernel and the transient row read.
//  * The BOP is a Kv schedule at the annulus top: open before closeTime, a
//    linear Kv ramp over [closeTime, closeTime+strokeTime], sealed after. Its
//    outflow obeys the declared flow-coefficient law q = kv*sqrt(|dp|). It is
//    a control declaration, not an actuator model (the same stand-in the 5.177
//    SSSV is).
//  * The column is anchored at the top: the profile steps down from the face
//    pressure the ram passes (surface reference + seal stand-in + (q/kv)^2),
//    which is the well-control control point. The declared `bottomPressure`
//    (or the linked node's committed pressure) is what the PI influx law is
//    evaluated against, not a second Dirichlet end for the column.
//
// Grammar (top-level blocks):
//   annulus
//   {
//       ANN { bottomPressure 4.0e7; driftVelocity 0.2; gasDensity 30;
//             surfacePressure 1.0e5; temperature 350;
//             influx 0.002; influxGasFraction 0.5; frictionFactor 0.02;
//             segments
//             {
//                 S1 { innerD 0.2; outerD 0.4; length 100; roughness 1e-4;
//                      initialGasFraction 0.3; }
//                 S2 { innerD 0.2; outerD 0.4; length 100; roughness 1e-4; }
//             }
//       }
//   }
//   bop { B1 { annulus ANN; closeTime 20; strokeTime 2; openKv 0.05;
//              closedKv 0; sealPressure 0; } }
// The annulus may instead read a network node's committed pressure for its
// bottom cell with `node <name>` (the 5.185 PI law is then re-used against
// that node); `bottomPressure` and `node` are mutually exclusive.
struct TransientAnnulusSegment
{
    double innerD = 0;
    double outerD = 0;
    double length = 0;
    double roughness = 0;
    double initialGasFraction = 0; // alphaG of this cell at t = 0, [0,1)
};

struct TransientAnnulusConfig
{
    std::string name;
    std::string nodeName;          // optional: bottom cell reads this node p
    double bottomPressure = 0;     // Pa, fixed bottom pressure (alt. to node)
    bool useNode = false;          // true when `node` is declared
    std::string reservoirName;     // optional: PI influx from a reservoir{}
    bool useReservoir = false;     // true when `reservoir` is declared
    double driftVelocity = 0;      // m/s, vdrift of the graded slip law
    double gasDensity = 0;         // kg/m3, gas phase density of the mixture
    double surfacePressure = 0;    // Pa, back pressure at the annulus top
    double temperature = 0;        // K, reported per cell (isothermal column)
    double influx = 0;             // m3/s constant volumetric influx at bottom
    double influxGasFraction = 0;  // gas fraction of the influx, [0,1]
    double frictionFactor = 0;     // declared f; 0 = Churchill from roughness
    std::vector<TransientAnnulusSegment> segments; // bottom -> top
};

struct TransientBopConfig
{
    std::string name;
    std::string annulusName;       // the column this ram seals, by name
    double closeTime = 0;          // s, when the ram starts to close (>= 0)
    double strokeTime = 0;         // s, ramp width; 0 = instant step
    double openKv = 0;             // flow coefficient while open
    double closedKv = 0;           // flow coefficient at full close
    double sealPressure = 0;       // Pa, optional stand-in seal rating (report)
};

/// Per-cell distributed readout at the last committed step.
struct AnnulusSegReadout
{
    std::string name;
    int seg = 0;
    double z = 0;        // m, cell centre TVD (depth below the top)
    double alphaG = 0;   // gas holdup of the cell
    double vM = 0;       // m/s, mixture velocity (positive up)
    double p = 0;        // Pa, cell pressure
    double T = 0;        // K, declared column temperature
    double dpf = 0;      // Pa, distributed friction drop across the cell
};

/// One BOP readout line at the last committed step.
struct BopReadout
{
    std::string name;
    double t = 0;        // s
    double pos = 0;      // 0 = open, 1 = fully closed (ramp fraction)
    double kv = 0;       // flow coefficient actually used
    double q = 0;        // m3/s, kv*sqrt(|dp|)
    double pTop = 0;     // Pa, annulus top cell pressure
};

// ---- 5.538 (LOOPDYN): opt-in general-loop fully-distributed transient ----
//
// A top-level `loopDyn { bulkModulus <Pa>; [sections <n>;] }` block turns the
// case's nodes{} / pipes{} graph into a fully-distributed 1D transient
// network: every pipe is split into `sections` equal control volumes (per-pipe
// `sections` / `bulkModulus` override the block defaults), every face carries
// its own momentum row and every cell / free node its own compressibility
// (V/K). The graph may contain arbitrary loops, parallel branches and reverse
// flow; each connected component needs no fixed-pressure datum when it
// carries storage. One step is a fully implicit Euler Newton solve over all
// face flows, cell pressures and free node pressures; the printed 17-digit
// `loopNode` / `loopPipe` rows let a checker replay every discrete row.
// 5.539 (LOOPDRV): one piecewise-linear event table (times ascending, equal
// adjacent times = a step) attached to one node of the distributed loop: a
// boundary pressure for a fixed-pressure node or a signed volumetric rate
// (m3/s, positive injection) for a free node.
struct TransientLoopSchedule
{
    std::string nodeName;
    std::vector<double> eventT;
    std::vector<double> eventValue;
};

struct TransientLoopDynConfig
{
    bool on = false;
    double bulkModulus = 0; // Pa, default pipe-cell bulk modulus (> 0)
    int sections = 1;       // default sections per pipe (>= 1)
    // 5.539 (LOOPDRV): opt-in steady hydraulic pre-heat on the same discrete
    // grid (replaces the linear cell-pressure interpolation at t = 0).
    bool steadyInit = false;
    // 5.539 (LOOPDRV): opt-in time-varying boundary pressure on fixed nodes
    // and signed node injection on free nodes.
    std::vector<TransientLoopSchedule> pressureSchedules;
    std::vector<TransientLoopSchedule> injectionSchedules;
    // 5.737 (LOOP2P): opt-in declarative two-phase mixture on the distributed
    // loop. The hydraulics keep the same fully-implicit Newton rows but price
    // every face on the linear mixture rho_m = a*rhoL + (1-a)*rhoG and
    // mu_m = a*muL + (1-a)*muG, with a frozen at the face's upwind cell's
    // committed holdup (operator splitting -- the alpha field does not enter
    // the Jacobian). After each hydraulic commit the per-cell holdups march by
    // an implicit upwind transport on the newly committed face flows (closed
    // form per pipe, boundary influx takes the from-node's declared alpha).
    // Absent (default) the loop stays the single-phase 5.538 solver bit for
    // bit.
    bool twoFluidOn = false;
    double rhoL = 0;     // kg/m3, liquid density (> 0 when opted in)
    double rhoG = 0;     // kg/m3, gas density (> 0 when opted in)
    double muL = 0;      // Pa.s, liquid viscosity (> 0 when opted in)
    double muG = 0;      // Pa.s, gas viscosity (> 0 when opted in)
    double alpha0 = 1.0; // default holdup for nodes/pipes that do not override
};

/// One node of the distributed loop at the last committed step.
struct LoopNodeReadout
{
    std::string name;
    double pressure = 0; // Pa
};

/// One pipe of the distributed loop at the last committed step: N+1 face
/// flows (face 0 enters from the `from` node, face N leaves into the `to`
/// node) and N cell-centre pressures. 5.737 (LOOP2P): when the case declares
/// loopDyn{ twoFluid{} }, cellAlpha carries the N committed per-cell holdups
/// (empty on every single-phase case, so the printed rows are unchanged).
struct LoopPipeReadout
{
    std::string name;
    int sections = 0;
    std::vector<double> faceFlow;
    std::vector<double> cellPressure;
    std::vector<double> cellAlpha;
};

struct TransientCase
{
    FluidProperties fluid;
    // J4 (5.452): the transient node network energy equation, opt-in via
    // energy{ heatCapacity; ambientTemperature; wallUA; }. Every free node
    // carries a temperature state marched by an implicit Euler enthalpy
    // balance on its lumped thermal mass rho*cp*volume: upwind pipe and
    // source influxes, the node's heater duty and the wall leak to ambient.
    bool energyOn = false;
    double heatCapacity = 0;       // J/(kg K)
    double ambientTemperature = 0; // K
    double wallUA = 0;             // W/K per node, optional (default 0)
    // 5.476 (OLGA-keys): the SINGLEOPTIONS simulation-level pressure guard.
    // Inert unless `singleOptions{}` is declared; every committed step checks
    // the node pressures against its bounds and refuses loudly.
    PressureGuard pressureGuard;
    // 5.476 (OLGA-keys / OPTIONS STEADYSTATE): when ON the constructor runs
    // the steady hydraulic pre-processor over the declared network and uses
    // its node pressures / pipe rates as the initial state; OFF (and every
    // un-declared case) keeps the declared initial state byte for byte.
    bool steadyStateInit = false;
    // 5.477 (HX2P): the two-pass heat exchanger on the J4 node energy fields.
    // Couples two pipes' downstream nodes through the declared
    // effectiveness-NTU duty read from their upstream node temperatures; inert
    // (and byte-identical) when the block is absent.
    HxTwoPassSpec hxTwoPass;
    std::vector<TransientNodeConfig> nodes;
    std::vector<TransientPipeConfig> pipes;
    std::vector<TransientSource> sources;
    // Opt-in multi-segment source schedules; each targets one node that no
    // `sources {}` entry also prices.
    std::vector<TransientSourceSchedule> sourceSchedules;
    // E7a opt-in wellbore equipment; each targets one pipe.
    std::vector<TransientSssvConfig> sssvs;
    std::vector<TransientChokeConfig> chokes;
    std::vector<TransientEspConfig> esps;
    // 5.537 (STMACH): opt-in transient pump / compressor stations; each
    // targets one pipe.
    std::vector<TransientStationMachConfig> machs;
    // 5.185: opt-in well-control reservoir inflows; each targets one free node.
    std::vector<TransientReservoirConfig> reservoirs;
    // 5.535 (STATIONVES): opt-in transient station vessels; each targets one
    // free node (one vessel per node).
    std::vector<TransientStationConfig> stations;
    // 5.226: opt-in distributed well control; the annulus strings and the BOP
    // rams that seal them.
    std::vector<TransientAnnulusConfig> annulus;
    std::vector<TransientBopConfig> bops;
    // 5.474 (F2): opt-in network-level control loops (netControl{} block).
    std::vector<TransientNetControlConfig> netControls;
    // Increment 7: case-level tracer set. tracerCount 0 = no tracers declared.
    int tracerCount = 0;
    std::vector<std::string> tracerNames;
    // 5.538 (LOOPDYN): opt-in general-loop fully-distributed transient solver.
    TransientLoopDynConfig loopDyn;
};

struct TransientSample
{
    double t = 0;
    std::vector<double> pressure;        // per node
    std::vector<double> liquidFraction;  // mobile V_L / V per node
    std::vector<double> hydrateFraction; // V_h / (V_L + V_h) per node
    std::vector<double> flowRate;        // per pipe
};

struct TransientSeries
{
    std::vector<std::string> nodeNames;
    std::vector<std::string> pipeNames;
    std::vector<TransientSample> samples;
};

/// dh/dt = k (1 - h) integrated exactly: h -> 1 - (1 - h0) exp(-k dt).
/// Hydrate volume grows at the expense of mobile liquid (volume preserving).
void hydrateKineticsStep(double& liquidVolume, double& hydrateVolume,
                         double rate, double dt);

class TransientNetwork
{
public:
    explicit TransientNetwork(const TransientCase& c);

    /// One implicit-Euler step of size dt; returns max scaled Newton residual.
    double step(double dt);

    /// Solve the implicit-Euler step of size dt from the committed state and
    /// leave it pending: nothing advances, so the caller may re-solve the same
    /// step from the same start as many times as it likes. This is what a
    /// partitioned interface needs to refresh a coupled coefficient within one
    /// time step. Returns max scaled Newton residual.
    double solveStep(double dt);

    /// Adopt the pending step: flows, pressures, liquid transport and the clock
    /// all move to the state `solveStep` solved. Fatal if none is pending.
    void commitStep();

    /// The pending step's state; fatal while no step is pending.
    double pendingPipeFlow(label k) const;
    double pendingPressure(label i) const;

    /// Set the partner coefficient of pipe `k` (index in `pipeNames()`). A
    /// pending step is dropped: it was solved with the old coefficient, so it
    /// is no longer a state of the system.
    void setCoupledResistance(label k, double resistance);

    /// Replace pipe `k`'s inertance `rho*L/A` with the one its partner model
    /// measured on its own grid. The momentum row keeps the term either way -
    /// only the number changes - so this is the one way a detailed region can
    /// state its momentum without putting it into the interface coefficient.
    /// Only a coupled pipe can be asked, and a pending step is dropped for the
    /// same reason `setCoupledResistance` drops it.
    void setCoupledInertia(label k, double inertia);

    /// The inertance (Pa.s2/m3, kg/m4) pipe `k`'s momentum row actually carries.
    double pipeInertia(label k) const;

    /// Charge pipe `k`'s momentum row with the momentum flux its partner region's
    /// own changing profile asks for: `coefficient*|Q|*Q` with the coefficient in
    /// Pa.s2/m6, so the term is worth Pa at the row's rate. Zero unbuckles the row
    /// back to `rho*L/A*dQ/dt + R*Q` -- and, unlike the inertance swap, this one
    /// is signed: a region that sheds momentum flux at its outlet pays the row,
    /// one that grows it bills the row.
    ///
    /// Only a coupled pipe can be asked, for the same reason `setCoupledInertia`
    /// can: a pipe with no partner has no measured profile on either of its
    /// stations, and its own `frictionDp` already carries whatever a nominal bore
    /// is worth. A pending step is dropped because the coefficient it was solved
    /// with is gone.
    void setCoupledConvective(label k, double coefficient);

    /// The convective coefficient (Pa.s2/m6) pipe `k`'s momentum row carries.
    double coupledConvectiveOf(label k) const;

    /// The momentum-flux account pipe `k`'s row actually carries, whatever its
    /// source: the case's own betaIn/betaOut declaration (5.70) or the number
    /// a coupled interface installed. Pa when multiplied by q|q|.
    double pipeConvectiveOf(label k) const;

    /// The declared end-profile shape factors of pipe `k` (1.0 when the case
    /// declares nothing). The app reports the convective account only when
    /// these differ, so a case that asks for the momentum-flux term can be
    /// seen asking for it.
    double pipeBetaInOf(label k) const;
    double pipeBetaOutOf(label k) const;

    /// True while `pipe k` is handed to a partner model.
    bool pipeCoupled(label k) const;

    /// Pipe `k`'s partner coefficient (Pa/(m3/s)), or 0 when it is not coupled.
    double coupledResistanceOf(label k) const;

    /// The wall law pipe `k`'s momentum row actually reads: the declared flow
    /// index (0 = Newtonian, nothing declared) and its consistency K (Pa.s^n).
    /// The app reports the pair only when an index is declared, so a case that
    /// asks for a rheology can be seen asking for it -- before 5.48 the row
    /// computed `rho u d / mu` by hand and a declaration changed no number.
    double pipeFlowIndex(label k) const;
    double pipeConsistencyOf(label k) const;

    /// The constitutive law of pipe `k`'s partner region (empty/Newtonian when
    /// the pipe is not coupled or declared none). A coupled pipe's own
    /// wall-law fields are zero by construction: its loss is the partner's
    /// statement, and this is the declaration the coupling app forwards to
    /// the 3D block.
    Rheology partnerRheologyOf(label k) const;

    /// The drop pipe `k`'s static wall can hold: `4 tau_0 L / d` (Pa), 0 when no
    /// yield stress is declared. `pipeHeld` reports the latch the last solved
    /// step started with: true means that step replaced this pipe's momentum row
    /// with `Q = 0` and read no wall law at all. A held pipe is a *state* of the
    /// row, not of the fluid -- the same pipe under a super-threshold drive is
    /// released and steps on the moving-wall law.
    double pipeYieldThreshold(label k) const;
    bool pipeHeld(label k) const;

    // ---- E7a: report the element a pipe carries and the values the last
    // solved step actually used, so a checker can re-derive them independently.
    // kind: 0 = none, 1 = SSSV, 2 = choke, 3 = ESP.
    /// 0 = no wellbore element on pipe k, 1 = SSSV, 2 = choke, 3 = ESP.
    int pipeWellboreKind(label k) const;
    /// The extra local loss coefficient (valve K convention) the element
    /// charged pipe k's last step: SSSV K(t) or the choke's K; 0 for ESP/none.
    double pipeWellboreK(label k) const;
    /// True when the SSSV on pipe k sealed the row (Q forced to 0) on the last
    /// solved step. False for every other kind.
    bool pipeWellboreSealed(label k) const;
    /// The ESP shaft speed N/Nref and head H (m) pipe k's last step used.
    /// Zero when pipe k carries no ESP.
    double pipeEspSpeed(label k) const;
    double pipeEspHead(label k) const;

    // ---- 5.185: the well-control readout of every declared reservoir, priced
    // from the committed node pressures. Empty when the case declares none,
    // so the app prints nothing and the undeclared path is untouched.
    std::vector<ReservoirReadout> reservoirReadouts() const;

    // ---- 5.535 (STATIONVES): the station-vessel readout, one entry per
    // declared station{} vessel. Empty when the case declares none, so the app
    // prints nothing new and the undeclared trace is untouched.
    std::vector<StationReadout> stationReadouts() const;

    // ---- 5.226: the distributed well-control readout. One line per cell of
    // every declared annulus, one line per declared BOP. Both empty when the
    // case declares none, so an undeclared run prints byte-identical output.
    std::vector<AnnulusSegReadout> annulusReadouts() const;
    std::vector<BopReadout> bopReadouts() const;

    /// 5.190: the live pig states and the ARRIVE journal. Empty when the
    /// case declares no pig, so an undeclared run reports nothing new.
    const std::vector<TransientPigState>& pigStates() const { return pigs_; }
    const std::vector<TransientPigEvent>& pigEvents() const { return pigEvents_; }
    /// Increment 5c-3 (pigout): the Pig group's output surface, derived from
    /// the live state (see PigOutReadout). Empty when the case declares no
    /// pig, so an undeclared run reports nothing new.
    std::vector<PigOutReadout> pigOutReadouts() const;

    // ---- Increment 5 (OLGA extension): the controller readout. A modern
    // controller reports the opening its last step actuated and the ESD trip
    // latch, so a checker can pin the law from the output alone. A minimal
    // (undeclared-extension) controller reports nothing new: the app prints
    // its line only when `pipeControllerModern` is true.
    int pipeControllerKind(label k) const;    // 0 none, 1 pid, 2 esd, 3 psv,
                                              // 4 cascade, 5 selector,
                                              // 6 scaler, 7 switch, 8 algebraic
    bool pipeControllerModern(label k) const; // full OLGA semantics active
    double pipeControllerOpening(label k) const;  // committed opening [0,1]
    bool pipeControllerTripped(label k) const;    // ESD trip latch
    // Increment 5b readouts (printed only for the new kinds): the setpoint a
    // cascade sent to its secondary, and the branch a selector holds.
    double pipeControllerSetpointOut(label k) const;
    bool pipeControllerSelectedHigh(label k) const;
    // Increment 5c-2 (ctrlout): the OLGA Controller group's output surface,
    // printed on a separate `ctrl <name> out ...` line so every existing
    // ctrl line stays byte-identical. CONTR/SETPOINT/MODE reuse the
    // accessors above plus the declared mode.
    double pipeControllerMeasvar(label k) const;   // MEASVAR raw gauge
    double pipeControllerPmcas(label k) const;     // PMCAS averaged gauge
    double pipeControllerSetpvar(label k) const;   // SETPVAR held setpoint
    double pipeControllerErrvar(label k) const;    // ERRVAR law error
    double pipeControllerIntgvar(label k) const;   // INTGVAR integral
    bool pipeControllerSaturated(label k) const;   // SATURATED clamp witness
    bool pipeControllerRateLimited(label k) const; // RATELIMITED stroke
    bool pipeControllerActivated(label k) const;   // ACTIVATED condition
    int pipeControllerModeOf(label k) const;       // MODE 1..5 (declared)

    // ---- Increment 7 (age): the per-species tracer age of pipe k (s), the
    // same vector the march advects. Empty when the case declares no tracers.
    const std::vector<double>& pipeTracerAges(label k) const;
    /// Increment 5c-4 (tracerout): the Tracer age group's output surface,
    /// one entry per pipe per species (see TracerOutReadout). Empty when the
    /// case declares no tracers, so an undeclared run reports nothing new.
    std::vector<TracerOutReadout> tracerOutReadouts() const;
    /// Increment 5c-5 (valveout): the OLGA Valve group's output surface,
    /// one entry per pipe carrying a base valve declaration (see
    /// ValveOutReadout). Empty when the case declares no valve, so an
    /// undeclared run reports nothing new.
    std::vector<ValveOutReadout> valveOutReadouts() const;

    /// Increment 5.405 (T5, §11): the shut-in / start-up event journal. Reads
    /// every element the primitive declared at the current clock, appends one
    /// record per state CHANGE and returns the whole journal, so the app prints
    /// with a cursor the way the pig ARRIVE journal does. Cases that declare no
    /// primitive leave the vector empty and print nothing.
    const std::vector<ShutInRecord>& shutInJournal() const;
    /// Increment 5c-6 (leakout): the OLGA Leak group's output surface, one
    /// entry per pipe carrying a leak declaration (see LeakOutReadout).
    /// Empty when the case declares no leak, so an undeclared run reports
    /// nothing new.
    std::vector<LeakOutReadout> leakOutReadouts() const;
    /// Increment 5c-7 (pumpout): the OLGA Pump group's output surface, one
    /// entry per pipe carrying an ESP declaration (see PumpOutReadout).
    /// Empty when the case declares no esp, so an undeclared run reports
    /// nothing new.
    std::vector<PumpOutReadout> pumpOutReadouts() const;
    /// 5.537 (STMACH): the station machinery output surface, one entry per
    /// declared stationMach{} element (see StationMachReadout). Empty when
    /// the case declares no machine, so an undeclared run reports nothing.
    std::vector<StationMachReadout> machReadouts() const;
    /// Increment 5c-8 (wellout): the OLGA Well group's output surface, one
    /// entry per declared reservoir (see WellOutReadout). Empty when the case
    /// declares no reservoir, so an undeclared run reports nothing new.
    std::vector<WellOutReadout> wellOutReadouts() const;
    /// Increment 5c-9 (nodeout): the OLGA Node group's output surface, one
    /// entry per declared reservoir (see NodeOutReadout). Empty when the case
    /// declares no reservoir, so an undeclared run reports nothing new.
    std::vector<NodeOutReadout> nodeOutReadouts() const;
    /// Increment 5c-10 (branchout): the OLGA Branch group's output surface,
    /// one entry per pipe (see BranchOutReadout). Every pipe prints, so an
    /// untouched case grows only by these lines -- all pre-existing lines
    /// stay byte-identical.
    std::vector<BranchOutReadout> branchOutReadouts() const;
    /// Increment 5c-11 (volumeout): the OLGA Volume group's output surface,
    /// one entry per node (see VolumeOutReadout). Every node prints, so an
    /// untouched case grows only by these lines -- all pre-existing lines
    /// stay byte-identical.
    std::vector<VolumeOutReadout> volumeOutReadouts() const;
    /// Increment 5c-12 (sourceout): the OLGA Source group's output surface,
    /// one entry per declared source (see SourceOutReadout). Empty when the
    /// case declares no sources, so an undeclared run reports nothing new.
    std::vector<SourceOutReadout> sourceOutReadouts() const;
    /// 5.474 (F2): the network-level control loops' committed state, one
    /// entry per declared netControl{} loop (empty when none declared).
    std::vector<NetControlReadout> netControlReadouts() const;
    /// 5.475 (G2): the OLGA Global group's honest subset (see GlobalOutReadout).
    GlobalOutReadout globalOutReadout() const;
    const std::vector<std::string>& tracerSpeciesNames() const
    { return tracerNames_; }

    double time() const { return t_; }

    /// 5.307 (STARTTIME): put the march clock at t0 before the first step.
    /// Every schedule the step prices (valve K(t), source rate(t), the 5.306
    /// clamp tables, event timestamps) reads this absolute clock, so a case
    /// whose tables are declared on wall-clock times starts where it says.
    /// Elapsed-time readouts (the pig's TSINCELAUNCH, UPIG_AVRG) keep their
    /// own origin: they measure from t0, not from zero. Call it before the
    /// first step; t0 = 0 (the default) leaves every trace bit for bit.
    void setStartTime(double t0);

    /// 5.496 (RSTCHK): write/read the COMMITTED hydraulic state into the
    /// shared cf::Checkpoint format. The snapshot covers the plain transient
    /// network plus the opt-in node energy and tracer states: p/q, node
    /// pPrev/vL/vH/T, pipe qPrev/tRest/held, the adaptive rates and the
    /// accounting ledgers. A solved-but-uncommitted step cannot be
    /// checkpointed (writeState refuses a pending step). The app refuses the
    /// stateful extensions this v1 does not carry; readState validates the
    /// node/pipe counts, tracer count and energy flag before touching state.
    void writeState(Checkpoint& cp) const;
    void readState(const Checkpoint& cp);
    const std::vector<std::string>& nodeNames() const { return net_.nodeNames; }
    const std::vector<std::string>& pipeNames() const;

    const std::vector<double>& pressure() const { return p_; }
    std::vector<double> pipeFlows() const { return q_; }
    std::vector<double> liquidFractions() const;
    std::vector<double> hydrateFractions() const;
    std::vector<double> liquidVolumes() const;
    std::vector<double> hydrateVolumes() const;
    /// J4 (5.452): the node temperatures (K) after the last committed step;
    /// the vector is empty when the case declares no energy{}.
    std::vector<double> nodeTemperatures() const;
    bool energyOn() const { return energyOn_; }
    double energyAmbient() const { return tAmb_; }
    double energyHeatCapacity() const { return cp_; }

    /// 5.68 / D5: the Courant rule over the whole network, read off the flows
    /// the last committed step left: target * min_k(L_k A_k / |q_k|) over
    /// MOVING pipes, clamped to [lo, hi]. A pipe at rest imposes nothing; a
    /// network at rest has no constraint at all and takes the ceiling hi.
    double cflStep(double target, double lo, double hi) const;

    /// 5.303: the OLGA TUNING/DTCONTROL rate budgets, combined. The next dt is
    /// clamp(min(active budgets), lo, hi), where an inactive criterion
    /// (its limit <= 0) contributes nothing:
    ///   CFL (cfl > 0):        cfl * min_k(L_k A_k / |q_k|)   -- 5.68's rule;
    ///   PRESSURE (dpMax > 0): preFactor * dpMax / max_i|dp_i/dt|
    ///                         (OLGA PRESSURE/GRADPRESSURE + PREFACTOR, the
    ///                          honest first-difference reading of a lumped
    ///                          node: what the last step moved each free
    ///                          node's pressure per second);
    ///   MASS (massFactor > 0): massFactor * min_i(V_L,i / |dV_L,i/dt|) over
    ///                         nodes holding liquid (OLGA MASS + MASSFACTOR:
    ///                         the relative liquid-inventory change).
    /// The rates are the ones commitStep recorded from the step just
    /// committed. With only cfl active the number is 5.68's cflStep bit for
    /// bit; a network at rest (no budget active) takes the ceiling hi.
    double adaptiveStep(double cfl, double dpMax, double preFactor,
                        double massFactor, double lo, double hi) const;

    /// 5.305 (RUNTIMESTEPAGAIN): one step of the adaptive march with OLGA's
    /// two-stage integration. 5.303 PREDICTS the next dt from the rates of the
    /// state the last step committed; OLGA then also CHECKS the first-stage
    /// solution against the same budgets and, if it is unsatisfactory,
    /// RECOMPUTES the step at a smaller dt (TUNING's RUNTIMESTEPAGAIN). Here
    /// the acceptance test is the solved step itself: the pressure change
    /// against `dpMax`, the Courant number of the pending flows against `cfl`,
    /// and the liquid-inventory change against `massFactor` -- every one the
    /// checker can re-derive from the printed rows. An unsatisfactory solve is
    /// dropped (never committed) and re-solved from the same committed state
    /// at `dt * shrink`, floored at `floorDt` (the march's own dtMin), at most
    /// `maxRetries` times; the last attempt commits either way, so a step the
    /// budgets cannot fit at any allowed dt still advances the march, with its
    /// violation visible in the states. A solve that satisfies every active
    /// budget commits unchanged, and a first attempt already at the floor
    /// cannot recompute.
    struct StepRecompute
    {
        double dtUsed; // the step size actually committed
        double maxRel; // the committed solve's exit residual (5.40's rowError)
        int retries;   // recomputes that fired (0 = the first attempt stood)
    };
    StepRecompute stepRecompute(double dt, double cfl, double dpMax,
                                double massFactor, double shrink,
                                double floorDt, int maxRetries);

    /// The acceptance test on its own: true when the pending solve (fatal if
    /// none) fits every active budget -- |dp_i| <= dpMax on free nodes,
    /// dt * |q_k| / (L_k A_k) <= cfl on moving pipes, |dV_L,i| <=
    /// massFactor * V_L,i on nodes holding liquid. The liquid change is the
    /// step's fluxes (upwind transport, sources, the reservoir's liquid
    /// share); kinetics' vL -> vH exchange is not in it: OLGA's MASS prices
    /// the fluxes, and the volume-preserving decay is bounded by its own
    /// declared rate.
    bool stepSatisfies(double dt, double cfl, double dpMax,
                       double massFactor) const;

private:
    struct PipeDyn
    {
        NetworkPipe geo; // reuse the steady pipe geometry + friction law
        double qPrev = 0;
        double inertia = 0; // rho L / A, or the partner model's measurement of it
        // rho*(betaOut - betaIn)/A^2 (Pa.s2/m6), charged by a partner region whose
        // own profile changes shape across it. Multiplied by |Q|*Q in the row, so
        // it is the momentum-flux imbalance of the shape, not a friction. Zero
        // unless the case declares betaIn/betaOut (5.70) or a coupled interface
        // measures it and installs it.
        double convective = 0;
        // The declared end-profile shape factors, kept so the app and the
        // bindings can report what the case asked for (1.0 when it asked for
        // nothing).
        double betaIn = 1.0, betaOut = 1.0;
        // True for this step when a yielded pipe sits at rest under a drive the
        // static wall can hold: the row is then `Q = 0` and reads no wall law.
        // Latched at step entry from the committed state, so re-solving the same
        // step (the partitioned interface does that) cannot flip it mid-solve.
        bool held = false;
        // 5.74 (A2): the gel clock. Advanced by dt on every step the pipe ends
        // on the held/creep branch, cleared on the first moving step -- the
        // thixotropy asymmetry (rebuild slow, breakdown instant). The held
        // threshold is 4 (tau0 + tau_g_inf (1 - exp(-tRest/t_g))) L / d.
        double tRest = 0;
        // True when the case declared a sub-threshold creep rate: the held
        // branch then reads q = pi d^4 drive / (128 mu_eff L) instead of Q = 0.
        bool creeps = false;
        // The gel/creep declarations, copied from the config so the latch and
        // the held branch (both inside the step) can read them without the
        // config round trip.
        double gelStrength = 0, gelTime = 0, creepRate = 0;
        // The drive latched at step entry: the creep row is a forced value
        // like Q = 0, so it reads the latched drive, not the live iterate.
        double driveLatch = 0;
        // valve schedule: K ramps geo.valveK -> kClosed over
        // [closeStart, closeEnd] and back over [openStart, openEnd];
        // negative start times disable the ramps
        double closeStart = -1, closeEnd = -1, kClosed = 0;
        // 5.405 (T5): the shut-in / start-up primitive opted this row into the
        // event journal. Inert otherwise, so untouched cases print nothing new.
        bool journal = false;
        double openStart = -1, openEnd = -1;
        // The opt-in multi-segment table: non-empty means K(t) is read here
        // and the linear-ramp fields above are inert (refused at load time).
        bool valveEventsOn = false;
        std::vector<double> eventT, eventK;
        // 5.190: the pig's declarations, copied from the config so the step
        // reads them off the dynamic state (where the ctor's launch also
        // lives). pigOn false leaves every field inert.
        bool pigOn = false;
        double pigStartX = 0, pigEndX = 0, pigU0 = 0;
        double pigBeta = 0, pigEta = 0, pigCapacity = 0, pigLambda = 1.0;
        // 5.235 (E6c): the dynamic-pig declarations (mass > 0 switches the
        // step from the kinematic law to the momentum ODE).
        double pigMass = 0, pigF0 = 0, pigF1 = 0, pigKslug = 0, pigDriveFrac = 1.0;
        // Increment 5: the controller's running state. The integral and the
        // previous error are the two memories a discrete PID carries; the
        // output is the opening the last step actuated (1 = fully open).
        double ctrlIntegral = 0;
        double ctrlPrevErr = 0;
        double ctrlOutput = 1;
        // The latched pre-step error and provisional integral, set in
        // solveStep and advanced into the persistent memories in commitStep so
        // a re-solve of the same step cannot double-count.
        double ctrlErrLatch = 0;
        double ctrlIntLatch = 0;
        // The OLGA extension's latched state (modern controllers only): the
        // ESD trip latch and its hold timer (also the PSV delay timer), and
        // the ramped opening the last solved step used. All follow the
        // latch-at-step-entry idiom: solveStep writes the latches from the
        // persistent fields, commitStep advances them, so a re-solve of the
        // same step cannot double-count a ramp or a trip timer.
        bool ctrlTripped = false;
        double ctrlTripTimer = 0;
        bool ctrlTrippedLatch = false;
        double ctrlTripTimerLatch = 0;
        double ctrlOpeningLatch = 1;
        // Increment 5b: the signal-routing state (cascade / selector /
        // scaler / switch / algebraic). ctrlRefA/B are the pipe indices the
        // name references resolved to at load (cascade secondary, selector
        // high/low, algebraic second operand). The cascade's setpoint output
        // and the selector's active branch follow the same latch-at-step-
        // entry idiom: solveStep writes the latches, commitStep advances
        // them and pushes the cascade's committed setpoint into the
        // secondary's ctrlExtSetpoint, which the secondary reads as its
        // effective setpoint from the NEXT step (the OLGA terminal, delayed
        // by the march's one-step latch like every other memory here).
        int ctrlRefA = -1;
        int ctrlRefB = -1;
        bool ctrlSelHigh = true;
        bool ctrlSelHighLatch = true;
        double ctrlSetpointOut = 0;
        double ctrlSetpointOutLatch = 0;
        double ctrlExtSetpoint = 0;
        bool ctrlHasExtSetpoint = false;
        // PMCAS (the moving averaged of the primary controller variable): the
        // committed trailing samples of this controller's raw gauge. solveStep
        // reads this buffer (the state the step starts in), averages it with
        // the current raw sample over the declared window, and latches the
        // extended window; commitStep advances the buffer from the latch, so a
        // re-solve of the same step cannot double-count a sample. An empty
        // buffer (window 0 / undeclared) leaves the raw gauge in place.
        std::vector<double> ctrlPmcasBuf;
        std::vector<double> ctrlPmcasBufLatch;
        // Increment 5c-2 (ctrlout): the controller's OUTPUT surface -- the
        // OLGA Controller group's readout variables (output_variables.json,
        // group=Controller). Purely report-only: nothing here feeds a law,
        // so they follow the latch/commit idiom only so a re-solved step
        // reports the accepted solve. MEASVAR is the raw gauge the step
        // sampled, PMCAS its moving average (the identity when no window is
        // declared), SETPVAR the setpoint the loop holds, ERRVAR/INTGVAR the
        // error and integral the law acted on (0 for types without that
        // memory), SATURATED the [minSignal,maxSignal] clamp witness,
        // RATELIMITED the actuator-stroke witness, ACTIVATED the protection
        // condition (ESD trip / PSV lift) or Auto-mode liveness. CONTR,
        // SETPOINT and MODE are the existing opening / setpointOut / declared
        // mode readouts; no new state is needed for them.
        double ctrlMeasRep = 0, ctrlMeasRepLatch = 0;
        double ctrlPmcasRep = 0, ctrlPmcasRepLatch = 0;
        double ctrlSetpRep = 0, ctrlSetpRepLatch = 0;
        double ctrlErrRep = 0, ctrlErrRepLatch = 0;
        double ctrlIntRep = 0, ctrlIntRepLatch = 0;
        bool ctrlSatRep = false, ctrlSatRepLatch = false;
        bool ctrlRateRep = false, ctrlRateRepLatch = false;
        bool ctrlActRep = false, ctrlActRepLatch = false;
        // Increment 6: the leak's discharged-mass running total (kg).
        double leakRate = 0;
        // Increment 7: the pipe's per-species concentration, advected upwind,
        // and its per-species age (s): the AGE/TRACER output variable, the
        // time since injection, advanced by the same upwind law plus dt.
        std::vector<double> tracerConc;
        std::vector<double> tracerAge;
    };
    // E7a: per-pipe wellbore element state. kind 0 leaves every field inert,
    // so an undeclared case carries no extra term and reads no extra state.
    struct WellboreDyn
    {
        int kind = 0; // 0 none, 1 SSSV, 2 choke, 3 ESP
        // choke K (constant), added to the row's quadratic local loss
        double extraK = 0;
        // SSSV declarations (valveKAt / sssvSealed read these)
        double openK = 0, closedK = 0;
        double closeStart = -1, closeEnd = -1;
        double reopenStart = -1, reopenEnd = -1;
        // ESP declarations (quadratic head + first-order speed lag)
        double stages = 1, h0 = 0, hq = 0, qr = 0;
        double speed0 = 1, speedCmd = 1, speedCmdTime = 0, speedTau = 0;
        // Values the last solved step actually used (also the report lines)
        double lastK = 0;
        bool lastSealed = false;
        double lastSpeed = 1;
        double lastHead = 0;
        // 5.537 (STMACH): station machinery (kind 4 pump, kind 5 compressor).
        // The curve rate reuses `qr`, the pump curve reuses h0/hq, and the
        // speed schedule reuses the 5.457 speed fields.
        std::string machName;
        bool machSeries = false;
        double machUnits = 1;       // installed units
        double rise0 = 0, rise1 = 0; // compressor rise curve, Pa at unit speed
        bool checkValve = false;
        bool hasRunTable = false;
        std::vector<double> runT, runU;
        double runningDefault = 1;
        double surgeFlow = 0, recycleGain = 1, recycleMax = 0;
        // values the last solved step actually used (the readout rows)
        double lastUnits = 0, lastRise = 0, lastRecycle = 0;
        bool lastSurge = false;
    };
    struct NodeDyn
    {
        double volume = 0, bulk = 0;
        bool fixed = false;
        double pPrev = 0;
        double unk = -1;
        double vL = 0, vH = 0;
        // source: the summed declared volumetric injection at the current
        // time (the node row's inflow). sourceLiquid: the liquid share of it,
        // summed PER ENTRY (sum q_i * f_i), not the total rate through one
        // node-level fraction -- a node fed by sources with different
        // fractions books each entry's own liquid volume.
        double source = 0, sourceLiquid = 0;
        double rate = 0;
        // J4 (5.452): the node temperature (K) and heater duty (W), marched
        // only when the case declares energy{} (0 = never touched).
        double T = 0, heat = 0;
        // 5.185: index into reservoirs_ (-1 = no reservoir feeds this node).
        int resIdx = -1;
        // 5.535 (STATIONVES): index into stations_ (-1 = no station vessel on
        // this node).
        int stationIdx = -1;
        // Increment 7: the node's flow-weighted per-species concentration and
        // the matching flow-weighted age (s).
        std::vector<double> tracerConc;
        std::vector<double> tracerAge;
    };

    // 5.185: one entry per declared reservoir. `active` is the step-entry
    // latch of the one-sided inflow law (p_node < p_res at the state the step
    // starts in), exactly the idiom the held-wall latch uses: it keeps the
    // Newton row differentiable and stops the law from flipping mid-solve.
    struct ReservoirEntry
    {
        std::string name;
        std::size_t nodeIndex = 0;
        double pressure = 0, J = 0, gasFraction = 0, depth = 0;
        double temperature = -1; // J4 (5.452): influx temperature (K) under
                                 // energy{}; -1 = the node's own (neutral)
        bool active = false;
        double volume = 0, gasVolume = 0; // cumulative m3 injected
        // 5.536 (WELLCOUP): dynamic depletion arm. depleting false leaves
        // pressure constant (every existing reservoir bit for bit).
        bool depleting = false;
        double storage = 0;      // m3/Pa, volume * compressibility
    };

    // 5.535 (STATIONVES): one station vessel's running state. The latches
    // follow the step-entry idiom (solveStep writes them from the committed
    // state, commitStep advances the persistent fields), so re-solving a step
    // cannot double-count a drain, a vent or a trip. The cfg is kept so the
    // readout and the step never round-trip through TransientCase.
    struct StationEntry
    {
        TransientStationConfig cfg;
        std::size_t nodeIndex = 0;
        double capacity = 0;
        // step-entry latches
        double qLiqLatch = 0;
        bool tripLatch = false;
        // committed state (and the last committed step's readout values)
        double qLiq = 0, qGas = 0, qCarry = 0;
        double cumLiq = 0, cumGas = 0, cumCarry = 0;
        double level = 0;
        bool tripped = false;
    };

    // 5.226: one cell of a marched annulus. `vs` is the gas standard-volume
    // inventory (Pa.m3, conserved by the advection); the readout fields are
    // the values the last march step actually priced.
    struct AnnulusCell
    {
        double area = 0, length = 0, de = 0, roughness = 0;
        double z = 0;            // m, cell centre height above the bottom
        double vs = 0;           // Pa.m3, gas standard-volume inventory
        double alphaG = 0;       // last step's holdup
        double vM = 0;           // m/s, last step's mixture velocity
        double p = 0;            // Pa, last step's cell pressure
        double dpf = 0;          // Pa, last step's friction drop
    };
    struct AnnulusDyn
    {
        std::string name;
        std::vector<AnnulusCell> cells; // bottom -> top
        int nodeIndex = -1;             // bottom cell reads this node, or -1
        double bottomPressure = 0;      // fixed when nodeIndex < 0
        double drift = 0, rhoG = 0, pSurface = 0, temperature = 0;
        double influx = 0, influxGasFraction = 0, frictionFactor = 0;
        // 5.226: the optional PI influx account (a declared reservoir's own
        // law numbers, evaluated against the column's bottom pressure).
        bool hasPi = false;
        double piPressure = 0, piJ = 0, piFg = 0;
        double q = 0;                   // m3/s, last step's string rate
        double pTop = 0;                // Pa, last step's top cell pressure
        int bopIndex = -1;              // the ram on this column, or -1
    };
    struct BopDyn
    {
        std::string name;
        std::size_t annulusIndex = 0;
        double closeTime = 0, strokeTime = 0;
        double openKv = 0, closedKv = 0, sealPressure = 0;
        double pos = 0, kv = 0, q = 0;  // last step's values
    };
    // 5.474 (F2): one network-level control loop's running state, resolved
    // target/actuator indices plus the PID memories and the step latches.
    struct NetControlDyn
    {
        TransientNetControlConfig cfg;
        int targetIndex = -1;
        int actuatorIndex = -1;
        double integral = 0, prevErr = 0, opening = 1;
        double errLatch = 0, intLatch = 0, openingLatch = 1;
        double measLatch = 0;
    };

    /// 5.226: one explicit march step of every annulus string and every BOP
    /// ram, after the network state has been committed. Inert when the case
    /// declares none.
    void annulusStep(double dt);
    void bopStep(double tNew);
    /// J4 (5.452): the implicit Euler node energy march on the committed
    /// flows of the step (linear in the new temperatures, one dense solve).
    void energyStep(double dt);

    /// 5.476 (OLGA-keys / OPTIONS STEADYSTATE): initialise the hydraulic
    /// state from the steady-network solve of the same topology. Only the
    /// plain single-phase topology (fixed/free nodes, geometry pipes and
    /// constant sources) is supported; any device, schedule or controller is
    /// refused loudly rather than silently ignored. The temperature state is
    /// NOT pre-processed (a recorded boundary): energy{} keeps its declared
    /// initial temperatures.
    void steadyStatePreprocess(const TransientCase& c);
    // 5.476 (OLGA-keys / SINGLEOPTIONS): the case-level pressure guard.
    PressureGuard pressureGuard_;
    OneDNetwork net_; // node names + resolved pipe endpoints (from/to)
    // Increment 7: the case-level tracer set, copied from the config so the
    // march sizes every concentration vector to it (0 = inert).
    int tracerCount_ = 0;
    std::vector<std::string> tracerNames_;
    // J4 (5.452): the energy equation parameters (inert when !energyOn_).
    bool energyOn_ = false;
    double cp_ = 0, tAmb_ = 0, ua_ = 0;
    // 5.477 (HX2P): the two-pass exchanger resolved against pipes_ (inert
    // unless declared). Indices follow the declared pipe order (pipes_
    // mirrors TransientCase::pipes).
    HxTwoPassSpec hx_;
    std::vector<std::string> pipeNames_;
    std::vector<PipeDyn> pipes_;
    // E7a: one entry per pipe, parallel to pipes_ (kind 0 when undeclared).
    std::vector<WellboreDyn> well_;
    std::vector<NodeDyn> nodes_;
    // 5.474 (F2): one entry per declared netControl{} loop (empty otherwise).
    std::vector<NetControlDyn> netControls_;
    // Per-source schedule record, one entry per TransientSource in the case.
    // The owning node's `source` is re-summed from these every step() so the
    // rate tracks the schedule; `fraction` is constant and applied once here.
    struct SourceEntry {
        std::string name;      // the declared source name (sources{} block
                               // key; a sourceSchedule entry carries the
                               // target node's name -- the block has none)
        std::size_t nodeIndex = 0;
        double rate = 0, openRate = 0, fraction = 1;
        double temperature = -1; // J4 (5.452): injection temperature under
                                 // energy{}; -1 = the node's own (neutral)
        double start = -1, end = -1;
        double reopenStart = -1, reopenEnd = -1;
        // The opt-in multi-segment table: non-empty means rate(t) is read
        // here and the linear-ramp fields above are inert (a node priced by
        // a table and by a sources{} entry is refused at load time).
        bool eventsOn = false;
        std::vector<double> eventT, eventRate;
        // 5.405 (T5): the primitive's declared window and its journal opt-in.
        // Inert (and never read) unless the case spelled `shutIn`/`startup`.
        double shutInT0 = -1, shutInT1 = -1;
        bool journal = false;
    };
    std::vector<SourceEntry> sourceEntries_;
    // 5.185: the declared reservoir inflows, in declaration order.
    std::vector<ReservoirEntry> reservoirs_;
    // 5.535 (STATIONVES): the declared station vessels, in declaration order.
    // Empty on every undeclared case.
    std::vector<StationEntry> stations_;
    // 5.226: the marched annulus strings and the rams on them, in declaration
    // order. Both empty on every undeclared case.
    std::vector<AnnulusDyn> annuli_;
    std::vector<BopDyn> bops_;

    /// 5.190: one live pig per declared block (index into pipes_), plus the
    /// ARRIVE journal. Both empty on every undeclared case.
    void piggingStep(double dt);
    std::vector<TransientPigState> pigs_;
    std::vector<std::size_t> pigPipe_;   // pipe index per pig
    std::vector<TransientPigEvent> pigEvents_;
    // 5.405 (T5): the shut-in journal and the last phase seen per element
    // (key -> phase). Both empty on every case that declares no primitive.
    // mutable because the journal is written as it is READ: the state an
    // element is in is a function of the report clock, and the app emits at the
    // report cadence through a const network reference (5.405).
    mutable std::vector<ShutInRecord> shutInJournal_;
    mutable std::vector<std::pair<std::string, std::string>> shutInStates_;
    std::vector<double> p_;  // current node pressures (all nodes)
    std::vector<double> q_;  // current pipe flows
    // 5.303: the per-node rates the adaptive march budgets against,
    // recorded by commitStep (Pa/s and m3/s), zero on fixed nodes.
    std::vector<double> dpRate_, dvLRate_;
    FluidProperties fluid_;
    double t_ = 0;
    double t0_ = 0; // 5.307: the clock the march started on (pig elapsed origin)
    std::vector<double> xPending_; // solveStep's state, not yet committed
    double pendingDt_ = 0;
    bool pending_ = false;
    // 5.475 (G2): report-only global mass/volume ledger (never read by a law).
    double initialInventory_ = 0; // m3, sum_free (vL + vH) at construction
    double cumNetVol_ = 0;        // m3, cumulative net boundary+sources inflow
    long long stepsCommitted_ = 0;
    double lastDt_ = 0;
    double volErrMax_ = 0;
};

/// 5.538 (LOOPDYN): the opt-in general-loop fully-distributed transient
/// solver. Every declared pipe is split into `sections` equal finite volumes:
///   * N+1 face flows Q_k per pipe (face 0 from the `from` node into cell 0,
///     face k between cell k-1 and cell k, face N from cell N-1 into the `to`
///     node),
///   * N cell-centre pressures per pipe, each with its own storage
///     A*dx/K (K = the pipe bulkModulus),
///   * one pressure per free node with its lumped storage V/B (a fixed node
///     keeps its declared pressure).
/// One implicit Euler step solves the coupled nonlinear system
///   face:   rho*l/A (Q - Qprev)/dt = pUp - pDown - rho g dz*l/L
///                                    - friction(l, Q)
///   cell:   A*dx/K (p - pprev)/dt = Q_j - Q_{j+1}
///   node:   V/B (p - pprev)/dt = sum_in Q_N - sum_out Q_0
/// (l = dx between cells, dx/2 on the boundary faces; friction uses the same
/// Churchill wall law as the lumped row on the control volume's own length)
/// by a dense Newton iteration to gates::transientNewtonGate. The graph may
/// be any multibranch loop network; no fixed-pressure node is required while
/// every connected component carries compressible storage. Construction
/// validates the graph and refuses anything the solver does not price.
class DistributedLoop
{
public:
    explicit DistributedLoop(const TransientCase& c);

    /// One implicit-Euler step of size dt: solve and commit. Returns the last
    /// scaled Newton residual.
    double step(double dt);

    const std::vector<std::string>& nodeNames() const { return nodeNames_; }
    const std::vector<std::string>& pipeNames() const { return pipeNames_; }
    double time() const { return t_; }
    std::size_t faceCount() const { return nFaces_; }
    std::size_t cellCount() const { return nCells_; }
    const std::vector<double>& nodePressures() const { return p_; }

    /// The committed state of every node and pipe (17-digit printed by the
    /// app) so a checker replays the discrete rows from the printed output.
    std::vector<LoopNodeReadout> nodeReadouts() const;
    std::vector<LoopPipeReadout> pipeReadouts() const;

    /// 5.307 (STARTTIME): put the march clock at t0 before the first step.
    void setStartTime(double t0);

    /// 5.539 (LOOPDRV): whether the steady pre-heat ran in the constructor,
    /// its scaled Newton residual and the iterations it used.
    bool steadyInitRan() const { return steadyInitRan_; }
    double steadyResidual() const { return steadyResidual_; }
    int steadyIterations() const { return steadyIterations_; }

    /// 5.737 (LOOP2P): whether the loop carries the declarative two-phase
    /// mixture (the app prints per-cell alpha rows only then).
    bool twoFluidOn() const { return twoFluid_; }

private:
    struct LoopNode
    {
        std::string name;
        double volume = 0;
        double bulk = 0;
        bool fixed = false;
        int unk = -1; // equation/pressure unknown index (free nodes only)
    };
    // 5.539 (LOOPDRV): per-node event table; empty t = no schedule.
    struct LoopSchedule
    {
        std::vector<double> t;
        std::vector<double> v;
        bool on = false;
    };
    void solveSteady();
    struct LoopPipe
    {
        std::string name;
        std::size_t from = 0, to = 0;
        double length = 0, diameter = 0, roughness = 0, elevation = 0;
        double area = 0, dx = 0;
        int sections = 1;
        double bulk = 0;
        double initialFlow = 0;
        std::size_t faceOff = 0, cellOff = 0;
        std::vector<double> q;  // N+1 committed face flows
        std::vector<double> pc; // N committed cell pressures
        // 5.737 (LOOP2P): N committed per-cell holdups (twoFluid cases only).
        std::vector<double> alpha;
    };

    FluidProperties fluid_;
    std::vector<LoopNode> nodes_;
    std::vector<LoopPipe> pipes_;
    std::vector<std::string> nodeNames_, pipeNames_;
    std::vector<double> p_; // committed node pressures
    std::size_t nFaces_ = 0, nCells_ = 0, nFree_ = 0;
    double t_ = 0;
    // 5.539 (LOOPDRV): per-node boundary pressure / injection schedules and
    // the steady pre-heat diagnostics.
    std::vector<LoopSchedule> pressSched_, injSched_;
    bool steadyInitRan_ = false;
    double steadyResidual_ = 0;
    int steadyIterations_ = 0;
    // 5.737 (LOOP2P): the declarative two-phase mixture. The per-face
    // properties freeze the face's upwind cell holdup at the step's committed
    // value (splitting); nodeAlpha_ is the static declared holdup each node
    // supplies to pipes that draw from it.
    bool twoFluid_ = false;
    double rhoL_ = 0, rhoG_ = 0, muL_ = 0, muG_ = 0;
    std::vector<double> nodeAlpha_;

    /// Mixture properties at one face of pipe e (k in [0, N]): the linear
    /// mix on the face's upwind cell holdup (face 0 -> cell 0, face k ->
    /// cell k-1, face N -> cell N-1). Single-phase cases return fluid_.
    FluidProperties loopFaceProps(std::size_t e, int k) const;

    /// 5.737 (LOOP2P): one implicit upwind transport step of the per-cell
    /// holdups on the newly committed face flows (one dense N x N solve per
    /// pipe; boundary influx takes the from-node's declared holdup, reverse
    /// inflow at the far face the to-node's).
    void transportAlpha(double dt);
};

/// 5.538 (LOOPDYN): one distributed-pipe readout row accessor is the same
/// vector the app iterates; declared here so the app only needs the header.

/// Advance the case from startTime (5.307 / STARTTIME, default 0) to endTime
/// in ceil((endTime-startTime)/dt) steps of at most dt -- the last step is
/// clamped to the remainder, so the span need not be a multiple of dt
/// (5.66 / C4). A sample is emitted every reportEvery steps AND at the final
/// step (sample 0 is the initial state); when endTime IS a multiple of dt the
/// step sizes and the sample set are exactly what the old fixed-step loop
/// produced, and startTime = 0 is that loop bit for bit. 5.313: when
/// `endController` names a pipe carrying a controller, the march stops as
/// soon as that controller's committed opening equals 0 -- the final sample
/// is the firing frame. Empty (absent) is the 5.66 march bit for bit.
TransientSeries runTransient(const TransientCase& c, double dt,
                             double endTime, int reportEvery,
                             double startTime = 0.0,
                             const std::string& endController = "");

/// Case grammar (see tests/cases/transientBlowdown/case.dict and
/// tests/cases/transientValve/case.dict):
///   fluid { rho 850; mu 0.1; }
///   nodes { TANK { volume 0.5; bulkModulus 2.0e8; pressure 5.0e5;
///                  liquidFraction 1; hydrateRate 0; }
///            OUT { fixedPressure 0; } }
///   pipes { P1 { from TANK; to OUT; length 100; diameter 0.05;
///                valve 20; valveClose { start 2; end 6; closedK 1.0e12; }
///                valveOpen { start 10; end 14; } } }
///   sources { s1 { node TANK; rate 0.0; fraction 1; } }
///   time { dt 0.01; endTime 10; reportEvery 1; }
/// A pipe may instead carry `valveSchedule { events { { t ..; k ..; } ... } }`
/// -- a multi-segment K(t) table (linear between events, equal adjacent times
/// a step, holds outside) that replaces the single-cycle keys; and the case
/// may carry a top-level `sourceSchedule { node <n>; events { { t ..;
/// rate ..; } } }` for a multi-segment rate(t) on one node. Declaring a table
/// beside the keys it replaces is refused loudly.
/// A pipe may instead carry `coupledResistance <R>` (Pa/(m3/s)), which hands
/// its loss to a partner model - see cf::coupling::solveTransientCoupled1d3d.
/// E7a adds three opt-in top-level blocks, each keyed by element name and each
/// targeting one pipe by `pipe <name>`:
///   sssv  { S1 { pipe P1; openK 0; closedK 1e12;
///                close { start 2; end 2; } reopen { start 8; end 8; } } }
///   choke { C1 { pipe P2; k 500; } }        // or `diameter ..; dischargeCoeff ..;`
///   esp   { E1 { pipe P3; stages 4; shutoffHead 60; headAtRate 25; rate 0.01;
///                speed0 1; speedCmd 1.4; speedCmdTime 3; speedTau 1.5; } }
/// At most one element per pipe, none on a pipe carrying a base `valve` key or
/// a `coupledResistance`; anything else is refused at load time. The three
/// blocks are declarative stand-ins (see the honest-boundary note above), not
/// actuator/motor models; undeclared cases are byte-identical to pre-E7a.
/// 5.226 adds two opt-in top-level blocks: `annulus { NAME { segments
/// { SEG { innerD ..; outerD ..; length ..; roughness ..; initialGasFraction
/// ..; } .. }; bottomPressure ..; driftVelocity ..; .. } }` (a marched
/// vertical column beside the network: drift-flux gas migration, pV=const
/// expansion, distributed Darcy-Weisbach friction) and `bop { NAME { annulus
/// ..; closeTime ..; strokeTime ..; openKv ..; closedKv ..; } }` (a Kv
/// schedule at the column top, q = kv*sqrt(|dp|)). A ram needs its column;
/// every other mistake is refused at load time; undeclared cases are
/// byte-identical to pre-5.226.
TransientCase loadTransientFromDict(const Dictionary& caseDict);
struct TransientTimeControls
{
    double dt = 0.01;
    double endTime = 1.0;
    // 5.307 (STARTTIME): the OLGA INTEGRATION key the march clock starts on.
    // Every schedule (valve/source tables, the 5.306 clamp tables) is read
    // on this absolute clock; elapsed-time readouts (pig TSINCELAUNCH) still
    // measure from the start. 0 (absent) is the 5.66 march bit for bit.
    double startTime = 0.0;
    // 5.313 (ENDCONTROLLER): OLGA INTEGRATION's conditional termination.
    // The named pipe's controller opening is read after every committed step;
    // when it equals 0 the march stops at that clock. Empty (absent) is the
    // untouched march bit for bit. The name must resolve to a pipe that
    // carries a controller; the loader refuses otherwise.
    std::string endController;
    int reportEvery = 1;
    // 5.68 / D5: cfl > 0 switches the transient loop to CFL-adaptive stepping.
    // Zero (the key absent) keeps the fixed-step march of 5.66.
    double cfl = 0.0;
    double dtMin = 0.0; // adaptive floor; loader defaults it to dt
    double dtMax = 0.0; // adaptive ceiling; loader defaults it to endTime
    // 5.303: the OLGA TUNING rate criteria, opt-in like cfl. dpMax (Pa, the
    // OLGA PRESSURE/GRADPRESSURE family's limit read as the node pressure
    // change the step may move) with preFactor (the OLGA PREFACTOR, default
    // 0.8); massFactor (the OLGA MASSFACTOR, default off) budgets the
    // relative liquid-inventory change. Any one > 0 switches the march to
    // adaptive; all absent keeps the fixed-step march bit for bit.
    double dpMax = 0.0;
    double preFactor = 0.8;
    double massFactor = 0.0;
    // 5.305 (RUNTIMESTEPAGAIN): OLGA's TUNING/INTEGRATION two-stage rule --
    // a first-stage solution that violates the declared budgets (checked on
    // the solved step, not predicted from the last one) is re-solved at a
    // smaller dt. `stepAgain` (default off, the fixed and plain adaptive
    // marches bit for bit) arms it on the adaptive march; `stepAgainShrink`
    // is the dt multiplier (in (0,1), floored at dtMin); `stepAgainMax` caps
    // the recomputes per step.
    bool stepAgain = false;
    double stepAgainShrink = 0.5;
    int stepAgainMax = 4;
    // 5.306 (MAXTIME/MINTIME): the adaptive clamps as time tables, OLGA's
    // INTEGRATION pair `MAXDT`+`MAXTIME` and `MINDT`+`MINTIME`. Each table is
    // the house event-table convention (piecewise linear between strictly
    // ascending points, equal-t points are a step, before the first the first
    // value holds, after the last the last value holds). Absent (the default)
    // the clamp is the scalar dtMin/dtMax of 5.303 bit for bit.
    bool dtMaxScheduleOn = false;
    std::vector<double> dtMaxScheduleT;
    std::vector<double> dtMaxScheduleV;
    bool dtMinScheduleOn = false;
    std::vector<double> dtMinScheduleT;
    std::vector<double> dtMinScheduleV;
    /// The clamp pair in effect at clock `t`: the tables when declared, the
    /// scalars otherwise, with the ceiling never sitting below the floor
    /// (crossing tables are the case's own inconsistency; the floor wins,
    /// the same precedence 5.303 gave the dtMin floor against a smaller
    /// budget).
    std::pair<double, double> dtClampsAt(double t) const;
};

/// Same, driven by the whole TransientTimeControls. When any adaptive
/// criterion is on (5.68 / D5 cfl; 5.303 dpMax or massFactor) the loop is
/// adaptive: the next dt is clamp(min(active budgets), dtMin, dtMax) -- the
/// Courant rule dt = clamp(cfl * min_k(L_k A_k / |q_k|), dtMin, dtMax) read
/// off the flows the step just committed, the node pressure-change budget
/// preFactor * dpMax / max_i|dp_i/dt|, and the inventory budget
/// massFactor * min_i(V_L,i / |dV_L,i/dt|) -- a pipe at rest imposes nothing,
/// and a network at rest takes dtMax. t accumulates (with varying dt there is
/// no step index to position one), the last step is clamped to
/// endTime - t -- and t snaps to endTime exactly when that clamp fires.
/// 5.306: with `dtMaxSchedule`/`dtMinSchedule` declared the clamp pair is
/// read off the tables at the step's start clock instead of the scalars;
/// absent, the march is 5.303's bit for bit. 5.307: the clock starts on
/// `startTime` (default 0), so the tables hold on the absolute clock; the
/// span walked is endTime - startTime. No criterion declared delegates
/// to the fixed-step overload unchanged.
TransientSeries runTransient(const TransientCase& c,
                             const TransientTimeControls& controls);

TransientTimeControls loadTransientControls(const Dictionary& caseDict);

} // namespace cf
