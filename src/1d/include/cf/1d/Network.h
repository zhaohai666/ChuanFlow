#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "cf/common/Dictionary.h"
#include "cf/common/Labels.h"
#include "cf/common/Rheology.h"
#include "cf/pvt/BlackOil.h"
#include "cf/1d/UserCorrelation.h"
#include "cf/1d/UserDevice.h"

namespace cf
{

/// Constant-property single-phase fluid for the 1D network kernel.
/// Property-varying fills use PvtFluid below.
struct FluidProperties
{
    double rho = 850.0; // kg/m3
    double mu = 1e-3;   // Pa.s
};

/// One station of a live-flash PVT march (D10/D7, §5.121): the state a true
/// tpFlash + LBC + Weinaug-Katz evaluation produced at the local pressure.
/// Empty on every table/constant/black-oil path, so no existing readout
/// changes. Populated only on the opt-in per-station flash march.
struct PvtFlashStation
{
    double p = 0;      // Pa, station pressure
    double rho = 0;    // kg/m3, homogeneous flash-mixture density
    double mu = 0;     // Pa s, mass-fraction-weighted phase LBC viscosity
    double sigma = 0;  // N/m, per-station Weinaug-Katz surface tension
};

/// Opaque live-flash state (composition, T, parachors, sigma switch). Defined
/// in network.cpp so this header does not need the pvt flash headers; held by
/// shared_ptr so PvtFluid keeps value semantics.
struct LiveFlashState;

/// Tabulated single-phase fluid: rho(p) and mu(p) on a strictly ascending
/// pressure grid, piecewise-linear between nodes and clamped outside the
/// table ends. The steady pipe law marches the local mechanical-energy
/// balance with properties evaluated at the local pressure, so a
/// compressible fill (e.g. an isothermal gas, rho = p/(R T)) contributes
/// its shrinking density to the gravity head exactly where it acts.
struct PvtFluid
{
    std::vector<double> pressure; // Pa, strictly ascending
    std::vector<double> rho;      // kg/m3 at those pressures
    std::vector<double> mu;       // Pa.s at those pressures
    // 5.144 (G6): the stream's inlet temperature (K) for the PASSIVE
    // thermal march. 0 = undeclared: the table path never reads it and
    // every existing number is bit for bit; a pipe with thermal physics
    // on a pvt fluid without this declaration is refused.
    double temperature = 0;

    // 5.314 (TABLETOLERANCE): the OLGA OPTIONS guard on the table's own
    // limits. false (the default, and every existing case) = out-of-range
    // pressures clamp at the table ends, bit for bit the pre-5.314 trace.
    // true (`tableTolerance off`) = a converged state whose pipe-end
    // pressure lies outside [pressure.front(), pressure.back()] is refused:
    // the table's limits are the simulation's limits.
    bool tableToleranceStrict = false;

    double density(double p) const;
    /// 5.462 (L1): d rho/dp on the tabulated single-phase path -- the slope of
    /// the piecewise-linear bracket `p` falls in (0 at the table ends). The
    /// monolithic coupled Newton's energy row uses this together with the row
    /// conductance to close ds/dp; a live-flash state has no table bracket here
    /// and the monolithic gate refuses that case before this is called.
    double densityDerivative(double p) const;
    double viscosity(double p) const;
    /// D10/D7: per-station Weinaug-Katz sigma. Returns 0 on the table path
    /// and whenever the case did not opt into sigmaFromP, so an existing
    /// case cannot observe this method.
    double surfaceTension(double p) const;
    /// Evaluate rho/mu/sigma at p from ONE flash when liveFlash is set (the
    /// march calls this once per station); otherwise table lookup + sigma 0.
    /// 5.194 (G6d): the optional T is the STATE temperature -- the flash, and
    /// the LBC viscosity that rides on the flash's own molar volume, are
    /// evaluated at (T, p) instead of at the feed's single temperature. T <= 0
    /// means "the feed's temperature", which is the pre-feedback path bit for
    /// bit and the only state a single-temperature table has.
    void evaluateAt(double p, double& rhoOut, double& muOut,
                    double& sigmaOut, double T = 0.0) const;

    /// 5.189: the compositional feed, when the case declared one. Held even
    /// on the table path (where liveFlash is null) so an EOS-derived
    /// Joule-Thomson has a composition to evaluate against; null on every
    /// black-oil / plain-table case.
    std::shared_ptr<LiveFlashState> composition;

    /// 5.189: the Joule-Thomson coefficient from the fluid's own EOS at the
    /// local (T, p), in K/Pa. `srk` selects Soave-Redlich-Kwong; otherwise
    /// Peng-Robinson. Returns 0 when no composition was declared, which the
    /// parser refuses up front so a case cannot silently price zero.
    double eosJouleThomson(double T, double p, double cp, bool srk) const;

    /// Null (the default) => original piecewise-linear table path, every
    /// existing number bit-for-bit unchanged. Non-null => each call flashes
    /// the held composition at the local pressure.
    std::shared_ptr<LiveFlashState> liveFlash;
};

/// 5.158 (P18): one named segment of a DECLARED terrain trajectory. The
/// trajectory is the pipe's inclination laid out along its arc: segment k
/// covers the arc interval [sum of the earlier lengths, + its own length)
/// at angleDeg from horizontal (positive uphill). It is a REPORTING
/// geometry only -- the Beggs-Brill march keeps pricing the whole pipe at
/// the single declared `elevation` slope -- so the trajectory can describe
/// the dips the lumped slope hides without moving a hydraulic number.
struct TerrainTrajectorySegment
{
    double length = 0;   // m of arc along the pipe (> 0)
    double angleDeg = 0; // from horizontal, positive = uphill, in [-90, 90]
};

struct NetworkPipe
{
    std::string name;
    std::string fromName;
    std::string toName;
    label from = -1; // resolved by OneDNetwork::addPipe
    label to = -1;
    double length = 0;     // m, along the pipe
    double diameter = 0;   // m; the OUTER bore when annulusInner > 0, the
                           // WIDTH when ductHeight > 0 (5.80)
    double annulusInner = 0; // m; > 0 makes the bore a concentric annulus of
                             // this inner diameter (5.73); 0 = circular pipe,
                             // and every number below is bit-identical to the
                             // circular branch
    // Eccentric annulus (5.87, C3 increment 2): when annulusInner > 0 this is
    // the axis offset (m) of the inner bore from the outer one, 0 <= e <
    // (diameter - annulusInner)/2. The bore is still the gap between two
    // circles, so the area pi(Do^2-Di^2)/4, the wetted perimeter pi(Do+Di) and
    // Dh = Do - Di are all eccentricity-independent -- an offset closes the gap
    // on one side exactly as far as it opens it on the other, and both bores
    // stay fully wetted. What moves is the laminar profile: the wide side
    // carries disproportionately more of the flow, so the conductance RISES
    // above Fredrickson-Bird's and C = f.Re_Dh falls (94.713 concentric -> 71.2
    // at e = 0.5 gap, 43.5 at 0.98). e absent or 0 resolves nothing and every
    // concentric number is bit-identical. Newtonian single-phase steady only
    // this increment: the power-law annulus (5.74) is refused because its
    // zero-shear-radius integrals are concentric by construction, and so are
    // yield, a coupled edge and a duct clash.
    double eccentricity = 0; // m; axis offset of the inner bore, 0 = concentric
    // Rectangular duct (5.80): when ductHeight > 0 the bore is a rectangle of
    // width `diameter` and height `ductHeight` (both m). The laminar anchor is
    // the exact Fourier-series solution of the cross-section Poisson equation
    // grad^2 u = -G/mu: C(aspect) = f.Re_Dh is 96 for parallel plates
    // (aspect -> 0) and 56.91 for a square. 0 = not a duct, and every circular
    // / annulus number is bit-identical when this is absent. Newtonian
    // single-phase steady only this increment (power-law / yield / coupled /
    // two-phase / PVT / transient / two-fluid refused loudly).
    double ductHeight = 0;   // m; > 0 makes the bore a rectangular duct
    double roughness = 0;  // m, absolute roughness
    double elevation = 0;  // m, z(to) - z(from); adds rho*g*dz to the drop

    // inline equipment (single-phase pipes; the black-oil march ignores it)
    double valveK = 0;         // valve loss coefficient: dp = K rho v^2/2,
                               // always opposing the flow
    double pumpHead = 0;       // m of head at pumpRate (> 0 switches the
                               // pump on); constant head when pumpRate = 0
    double pumpShutoffHead = 0;// m at zero rate (defaults to pumpHead)
    double pumpRate = 0;       // m3/s where pumpHead is quoted
    // Multi-stage ESP + affinity laws (5.81, D1 increment 1): pumpStages N is
    // a count of identical stages in series (head adds at the same flow);
    // pumpSpeed s = N/N_rated rescales the curve by the Euler similarity laws
    // Q ~ s, H ~ s^2, i.e. H_s(q) = s^2 H_1(q/s) = s^2 h0 - (h0-h1)(q/q1)^2
    // (the quadratic term is speed-invariant, only shutoff scales). Combined
    // H(q) = stages * (s^2 h0 - (h0-h1)(q/q1)^2). stages 1 / speed 1 (or
    // absent) is the pump law above bit for bit. Single-phase steady only;
    // gas interference is a later increment.
    double pumpStages = 1;     // identical stages in series (>= 1)
    double pumpSpeed = 1;      // relative speed N/N_rated (> 0)
    // ESP gas interference (5.86, D1 increment 2): the catalog head is
    // degraded by the published Turpin (1986) two-phase correlation, read
    // through the shared pumpHeadOf so it multiplies the whole curve above
    // (stages, speed, constant head included). pumpGasFraction g is the free
    // gas volume fraction at pump intake in [0,1) (=> gas/liquid ratio
    // q_G/q_L = g/(1-g)); pumpIntakePressure is the ABSOLUTE intake pressure
    // in Pa (converted to psia for the correlation, p_i). With g > 0 the
    // returned head is H_tp = H_sp * exp(-a1 * (q_G/q_L)),
    // a1 = (346430/p_i^2)(q_G/q_L) - 410/p_i, p_i in psia. g absent or 0
    // short-circuits the multiplier, so the zero-declaration path stays IEEE
    // bit-identical to 5.81. Turpin is a curve-fit to Lea & Bearden air/water
    // and diesel/CO2 ESP data (25-500 psia, intake gas fraction to ~50%), a
    // pump-data match, not a universal predictor.
    double pumpGasFraction = 0;      // free gas volume fraction at intake [0,1)
    double pumpIntakePressure = 0;   // Pa, absolute pump intake pressure (p_i)

    // Beggs-Brill flow-pattern OVERRIDE (5.88, D4 increment 2): 5.85 made the
    // pattern map a queryable single source of truth but left the user unable
    // to say anything back to it. This is that channel: 0 segregated,
    // 2 intermittent, 3 distributed forces WHICH published holdup law prices
    // every segment of this two-phase pipe, while the map keeps being evaluated
    // and keeps reporting its own verdict (regimeFromMap) beside the one used.
    // The override is legitimate because Beggs-Brill is a correlation and a
    // field operator routinely knows the pattern; it is contained because it
    // touches only the two correlations that read a regime -- the horizontal
    // holdup and the inclination coefficient set -- leaving the published
    // friction multiplier, the acceleration term and the march itself alone.
    // 1 is refused: transition is not a holdup law, it is the map's own
    // interpolation between two of them, and forcing it outside the band that
    // defines its blend weight has no published meaning. -1 (absent) asks the
    // map, which is exactly the 5.85 path, bit for bit.
    int flowPattern = -1;

    // PIPESIM orthogonal composition: WHICH flow-pattern MAP supplies the
    // regime a regime-consuming correlation dispatches on. This is a SECOND
    // axis, independent of `correlation` (the holdup law) and of `flowPattern`
    // (the manual regime override):
    //   -1  absent: Beggs-Brill's published (lambda, Nfr) map, exactly the
    //       5.85 / 5.88 path -- every existing case is bit-for-bit unchanged;
    //    0  `beggsBrill`: the same map, stated explicitly;
    //    1  `taitelDukler`: the Taitel-Dukler (1976) horizontal map from
    //       BeggsBrill.h, with its five regimes translated to the Beggs-Brill
    //       regime set before a holdup law dispatches on them.
    // BBOTD inthe vendor model is this combination: Beggs-Brill Original holdup +
    // Taitel-Dukler map. A map declaration prices a marched black-oil pipe
    // only; addPipe refuses it elsewhere. The map is evaluated and reported
    // on every correlation family, but only families that actually read a
    // regime (Beggs-Brill and OLGAS-steady) let it change a holdup.
    int flowPatternMap = -1;

    // 5.143 (G4): WHICH published holdup law prices a two-phase pipe. 0 =
    // beggsBrill (the shipped law, bit for bit), 1 = hagedornBrown (Whitson
    // et al. 2017 restatement), 2 = dunsRos (API Bulletin 34 region
    // skeleton), 3 = olgasSteady (5.155, the OLGAS-steady public mechanistic
    // skeleton - see the provenance caveats in beggsBrill.cpp). The law
    // replaces ONLY the holdup block of the gradient; the flow-pattern map
    // stays evaluated and reported. It is an ORTHOGONAL axis: `flowPatternMap`
    // decides WHICH map produces the regime, `flowPattern` can still force a
    // regime on the families that consume one, and this field decides WHICH
    // holdup law prices the pipe. The three may be declared together.
    int correlation = 0;

    // 5.263..5.270 (batch I3): the correlation family grew twelve published
    // codes (9..20) and the user plug-in range (100+N); see BeggsBrill.h for
    // each law. `variant` is the 5.269 declared variant (0 = every existing
    // number bit for bit; non-zero is legal only on its own family).
    // `correlationLibrary` names the shared object a userN code loads, and
    // `userHoldup` is the resolved symbol the march hands the gradient.
    int variant = 0;
    std::string correlationLibrary;
    CfUserHoldupFn userHoldup = nullptr;

    // 2026-11-25: with correlation hagedornBrown, opt into the Griffith
    // bubble / mist holdup branches of the classic vertical method (the
    // Whitson restatement alone carries only the middle chart). Absent or
    // false keeps every existing Hagedorn-Brown number bit-for-bit.
    bool hbGriffith = false;

    // 5.144 (G6): the PASSIVE steady temperature march. None of these
    // numbers feeds the pressure solution - they price the outlet
    // temperature along the march the hydraulics already ran - so a
    // declaration here cannot move a hydraulic answer. jouleThomson is
    // K/Pa applied to the march's own dp (signed; positive = cooling on
    // expansion, the usual gas behaviour); wallHeatTransfer is the overall
    // coefficient per unit length (W/(m K), film + wall + cement folded
    // into one number, as in the transient thermal block), or one value
    // per march segment through wallHeatTransferSegments (exactly 24
    // entries); the wall is constant (wallTemperature) or geothermal from
    // the inlet datum (surfaceTemperature + geothermalGradient * depth
    // below the inlet); heatCapacity is the stream's c_p (J/(kg K)),
    // needed by the wall term through m c_p dT/ds = U (T_wall - T). All
    // zero is the undeclared isothermal march, bit for bit.
    double jouleThomson = 0;
    // 5.400 (G6f): the two END temperatures the network-level thermal coupling
    // hands this pipe. Zero on every uncoupled case, where the march keeps
    // pricing its inlet state from the single declared stream temperature
    // (`PvtFluid::temperature` / `BlackOilFluid::temperature`), bit for bit.
    // When either end carries a temperature the march reads the temperature of
    // the end the flow actually ENTERS, so a downstream pipe starts from what
    // its upstream neighbours delivered instead of from the feed datum.
    double thermalFromTemperature = 0;
    double thermalToTemperature = 0;
    /// 5.189: `jouleThomson eos` / `jouleThomson eosSrk` - the coefficient is
    /// the fluid's own EOS value at each segment's state instead of the
    /// constant above. Needs a compositional fluid; the parser refuses it
    /// anywhere else.
    bool jouleThomsonFromEos = false;
    bool jouleThomsonEosIsSrk = false;
    double wallHeatTransfer = 0;
    std::vector<double> wallHeatTransferSegments;
    int wallModel = 0;              // 0 constant, 1 geothermal
    double wallTemperature = 0;     // K
    double surfaceTemperature = 0;  // K (geothermal at the inlet datum)
    double geothermalGradient = 0;  // K/m
    double heatCapacity = 0;        // J/(kg K)
    // ---- Increment 5c: the HEAT EXCHANGER (OLGA HEATEXCHANGER). ----
    // A point duty on the PASSIVE steady thermal march: at one arc position the
    // stream's temperature is driven toward a setpoint (TYPE=setpoint, the
    // duty is whatever reaches it, capped by CAPACITY) or held at a fixed duty
    // (TYPE=controlled, duty = CAPACITY). CAPACITY is signed the way the
    // keyinfo states it: positive heats, negative cools. The duty enters the
    // march as the same m c_p dT = Q the wall term integrates, so it needs a
    // declared heatCapacity. Parallel vectors, one entry per declared card;
    // empty = no exchanger, the march is bit-for-bit the 5.144 isothermal /
    // wall-only path. The TIME series of the OLGA TEMPERATURE table is a
    // transient-only key (the steady march has no time axis), so the steady
    // kernel prices the single declared setpoint.
    std::vector<double> hxPosition;  // m along the pipe (arc of the duty)
    std::vector<double> hxCapacity;  // W, signed: +heating / -cooling limit
    std::vector<double> hxSetpoint;  // K, target outlet temperature (C->K at parse)
    std::vector<int>    hxControlled;// 1 = fixed duty (capacity), 0 = setpoint drive
    bool heatExchangerOn() const { return !hxPosition.empty(); }
    // 5.477 (HX2P): this pipe is one side of the case-level hxTwoPass{}
    // element. Its duty is computed at run time from the two streams and
    // booked at the last march segment, so membership alone makes the pipe a
    // marched (thermalOn) row: `heatCapacity` is the c_p the booking divides
    // by, and no per-pipe wall/JT declaration is needed.
    bool hxTwoPassMember = false;

    /// 5.194 (G6d): TEMPERATURE FEEDBACK -- the march's own T reprices the
    /// fluid. Until now the temperature march was PASSIVE: it priced T along
    /// the pressure profile and nothing read the result back, so rho and mu
    /// were always the feed's single-temperature snapshot. With this switch
    /// (the flat pipe key `temperatureFeedback true;`, alongside a wall) every
    /// segment evaluates its
    /// rho/mu/sigma at (p, T) with the T the march has reached, and the mass
    /// rate is booked at the entry state (pUp, T_in). That is a COUPLED
    /// march: T now moves dp, and dp moves T, which is why this needs a
    /// statement in the case rather than being always on. What still cannot
    /// honour it is a tabulated rho(p)/mu(p) table: that really is one
    /// temperature's snapshot, and inverting a temperature out of it would be
    /// inventing a model, so the parser refuses it there instead of pretending.
    ///
    /// The black-oil refusal that used to sit in this comment was retired by
    /// 5.459 (K1). Its premise - "the black-oil layer is isothermal" - conflated
    /// two different things: the correlations never take a T ARGUMENT from the
    /// march, and the correlations cannot see T at all. They can; blackOil.cpp
    /// passes fluid.temperature to Standing's bubble point, to Vazquez-Beggs Rs
    /// and Bo, to Beggs-Robinson viscosity, to Lee and to DAK. What was missing
    /// was a caller that walked to a new temperature and asked, which is now the
    /// march itself. The remaining black-oil refusal is therefore the honest one:
    /// the switch on a row with no wall to march against is still read by nothing.
    bool pvtTemperatureFeedback = false;

    // 5.460 (K2): the composition THIS row is priced with, when the stream-property
    // fixed point has decided one. Negative means "unset": the row is priced with the
    // network's declared pair, exactly as it has always been, and
    // OneDNetwork::effectiveBlackOil() then returns a value-identical copy. The parser
    // does not read these - a row's GOR and water cut are an output of where its fluid
    // came from, which is not knowledge a case can have before the flow is solved.
    double boGorOverride = -1.0;
    double boWaterCutOverride = -1.0;

    // 5.507 (NETCOMP): the per-row compositional PVT fluid when the network
    // composition tracking has decided one. Null (the default, and every case that
    // declares no `compositionTracking{}`) means the row is priced with the network's
    // declared `pvtFluid`, bit for bit. Non-null carries a fluid table (or live-flash
    // state) regenerated from the mixed feed composition the row's upstream node
    // leaves with; OneDNetwork::effectivePvtFluid() picks it. Only the composition
    // fixed point writes this - a pipe's feed is an output of where its stream came
    // from, not an input the parser can read before the flow is solved.
    std::shared_ptr<PvtFluid> pvtZone;

    // 5.191 (G7): a positive-displacement machine (PCP / screw pump) on this
    // pipe. Its law is the machine's own, not the centrifugal curve above:
    //   q = n V - C dp    (displacement minus slip),  n rev/s, V m3/rev,
    //   C m3/(s Pa) the slip conductance,
    // so the head it adds is H = (nV - q) / (C rho g) and the row's slope
    // dH/dq = -1/(C rho g) is analytic. A rate above nV makes it a brake
    // (H < 0) rather than a pump; that is the law's own statement, not a
    // case error. Refused alongside a centrifugal `pumpHead` (one row, one
    // machine curve), a compressor, and on a coupled edge.
    bool pcpOn = false;
    double pcpDisplacement = 0; // m3/rev
    double pcpSpeed = 0;        // rev/s
    double pcpSlip = 0;         // m3/(s Pa)

    // 5.192 (G8): the jet pump as a row -- the slot that carries TWO streams.
    // A constant-area jet pump hands part of the motive stream's momentum to
    // an entrained stream, so a row that carries only one rate has nowhere to
    // put the second. The reduction this row takes is the EDUCATOR reading:
    // both streams are drawn from the row's own upstream node, so the row's
    // rate is the combined q_d = q_n + q_s and the machine splits it
    // internally into the nozzle stream q_n and the entrained q_s = q - q_n.
    // Mass then closes at both nodes with the one rate the network solves,
    // which is what a lumped nodal balance can carry; a surface power-fluid
    // line is a separate mass source, and the steady network has no slot for
    // one (that is a boundary, not an approximation).
    //
    // The rise is the element's own throat balance read as a head
    //   H(q) = rho v_n^2 / m^2 * [ (m-1-r)^2/(m-1) - F (1+r)^2/2 ],
    //   r = (q - q_n)/q_n,  m = A_t/A_n,  v_n = q_n/A_n,  F = f L_t/D_t,
    // which is the same algebra jetPumpSolve prices (mode B: the declared
    // suction rate) and increasing in q, so the rate bracket keeps its
    // monotone branch. Outside the element's envelope the head is clamped to
    // its own two states: r <= 0 is NO-SUCTION (the stall head, the machine
    // passing its motive stream alone) and H <= 0 is FREE-JET (zero rise at
    // the entrainment ceiling).
    bool jetOn = false;
    double jetMotiveRate = 0;    // m3/s through the nozzle q_n
    double jetNozzleArea = 0;    // m2, A_n
    double jetThroatArea = 0;    // m2, A_t > A_n
    double jetThroatLength = 0;  // m, L_t
    double jetFrictionFactor = 0;// Darcy f on the throat wall

    // 5.463 (D1) -- completion inflow devices brought onto the network row.
    // Algebraic series drops on the bore; every switch defaults off, so an
    // undeclared row stays bit-for-bit identical to the pre-D1 statement.
    // ICD (inflow control device): dp = a q + b' q^2, where the AICD gas
    // arm multiplies b by gasQuadraticFactor above the switch GVF.
    bool icdOn = false;
    double icdLinear = 0;        // a, Pa·s/m3
    double icdQuadratic = 0;     // b, Pa·s²/m6
    double icdSwitchGvf = 0;      // gas switch, free-gas volume fraction
    double icdGasFactor = 1.0;   // b' = b * factor above the switch
    double icdGvf = 0;           // declared flowing GVF (constant; the
                                 // d rho_mix/dq == 0 premise for the ESP arm)
    // Perforation set: dp = rho q^2 / (2 (Cd A_p)^2), A_p = n π/4 d².
    bool perfOn = false;
    double perfHoleD = 0;        // m, d
    int perfHoleN = 0;           // n, open holes
    double perfCd = 0;           // discharge coefficient
    // DP meter (orifice/venturi): q = Cd·approach·eps·A_b·sqrt(2 rho1 dp)/rho1,
    // approach = 1/sqrt(1-beta^4), A_b = π/4 beta² D²; the expansibility
    // eps and its pressure derivative are held closed-form on the gas arm.
    bool meterOn = false;
    double meterBeta = 0;         // beta = d/D
    double meterCd = 0;
    double meterKappa = 0;        // kappa (gas); 0 selects the liquid arm

    // 5.463 (D1) -- ESP booster as its own row slot (not folded into the
    // pump/PCP/jet machine merge). The head curve is the declared BEP-anchored
    // quadratic mapped through the affinity laws; the pressure rise is priced
    // on the homogeneous mixture density rho_mix = rho_L(1-GVF) + rho_G GVF.
    // GVF is a declared row constant, so d rho_mix/dq == 0 is provable; the
    // parse-time probe re-evaluates rho_mix under a q perturbation and refuses
    // loud if it moves. The liquid density is the row's own upstream state;
    // the gas density is declared.
    bool espOn = false;
    double espRatedSpeed = 0;     // rpm the curve is declared at
    double espOperatingSpeed = 0; // rpm the duty runs at
    double espBepFlow = 0;        // m3/s at rated speed
    double espBepHead = 0;         // m at rated speed
    double espShutoffHead = 0;    // m at rated speed, >= bepHead
    double espGvf = 0;            // declared GVF, [0,1) -- a row constant
    double espGasDensity = 0;     // kg/m3, required when espGvf > 0

    // 5.645 (G1): a piecewise-linear machine curve read off the MultiphasePumpMap
    // point element (MAP) or the PlungerGasLift schedule (PGL). The row swaps the
    // lift curve for the flat/constant devices: lift(q) is in Pa (already a
    // pressure rise) and must be STRICTLY DECREASING in q on every declared
    // segment, so s = -d(lift)/dq > 0 is a positive conductance contribution.
    // Parse refuses a non-monotone q grid or any segment with s <= 0. The
    // segment slope is used as the analytic device conductance, so table kinks
    // are priced on the segment the Newton point sits in, not smeared.
    bool tableMachineOn = false;
    std::string tableMachineModel; // "map"
    std::vector<double> tableMachineQ;
    std::vector<double> tableMachineLift;

    // 5.231 (H3): the separator AS a network row (the Separator.h point
    // element, now iterated). The row carries THREE nodes -- the inlet (the
    // pipe's `from`), the liquid outlet (the pipe's `to`) and the declared
    // `gasNode` -- so it is the one row in this kernel that is not a two-node
    // edge. The chosen connection is "one inlet node, two outlet edges": the
    // stage sits AT the inlet node (the arriving stream flashes at its own
    // pressure, so no separate stage unknown is needed -- that is why not the
    // "separator as a node" variant, which would add a pressure the Newton
    // system has no slot for), and the two outlets are stiff links from the
    // inlet: each edge books a rigid C*(dp - dP) flow, so the node balance
    // drives p(from) - p(outlet) to dP to machine precision while the lines
    // take their own demand at that clamped pressure and the two demands sum
    // to the feed the flash sees. The two outlets sit at the same pressure
    // (p(from) - dP) by construction, which the two-node pipe model cannot
    // state -- hence the row, not a pipe pair.
    //
    // Volume basis of the two edges (the black-oil node balance is sm3/s of
    // ONE stock-tank rate per row, the 5.192 jet-pump reduction): each edge
    // is a rigid link C*(dp - dP), so the node balance drives both outlet
    // pressures to p(from) - dP and the lines take what they take at that
    // pressure; their sum is the arriving feed q_in that enters the flash.
    // The flash's mass split (liquid mass rate to `to`, gas mass rate to
    // `gasNode`, at the declared efficiency) is the row's reported statement;
    // the liberated gas (gorStd - rs) * q_in at standard volume is reported
    // as sepGasStdRate, since free gas has no volume slot in a lumped nodal
    // balance (it rides each pipe's own GOR). Mass closes exactly by
    // separatorSolve's own construction.
    bool separatorOn = false;
    std::string sepGasNodeName; // the gas outlet node (resolved by addPipe)
    label sepGasNode = -1;
    double sepFeedRate = 0;     // sm3/s, optional expectation (0 = as delivered)
    double sepEfficiency = 1;   // liquid recovery, [0,1]
    double sepDP = 0;           // Pa, declared internal drop, >= 0
    double sepTemperature = 0;  // K, stage temperature (0 -> the fluid's)

    // 5.234 (H3): the two-point QMOM of §5.107 (src/3d/src/dpm/qmom.cpp) as a
    // PIPE declaration. The moments M0..M3 are the droplet population the
    // stream carries; the steady march already walks the line segment by
    // segment, so each segment advances the moments by its own residence
    // time dt = ds/|v| against the constant-kernel Smoluchowski source (the
    // same four closed-form rates qmom.cpp integrates: dM0/dt = -beta M0^2/2,
    // dM1/dt = 0, dM2/dt = beta M1^2, dM3/dt = 3 beta M1 M2). With no flow
    // there is no residence time and the population does not evolve -- the
    // march is Eulerian along the arc, not a clock.
    //
    // The moments feed back through the Sauter diameter d32 = M3/M2: past the
    // declared dThreshold the emulsion is no longer the clean fluid, and the
    // segment pays Brinkman (1952) mu_eff = mu (1 + 2.5 phi). phi is either
    // declared directly or priced from the local number density,
    // phi = phiFromM0 * M0, the declared simplification being that one
    // coefficient turns a count into a volume fraction.
    //
    // The march is the tabulated-PVT one (marchPvtPipe): the constant-
    // property law is algebraic with no segment to carry a population, and
    // the black-oil march is a correlation chain that prices no explicit
    // mu(p) to multiply. Undeclared, every field below is inert and the
    // march is byte-identical to 5.231.
    bool qmomOn = false;
    double qmomBeta = 0;        // Smoluchowski constant kernel, > 0 (the switch)
    double qmomM0 = 0;          // inlet moments (number / volume / area / volume-weighted)
    double qmomM1 = 0;
    double qmomM2 = 0;
    double qmomM3 = 0;
    double qmomDThreshold = 0;  // m, > 0: d32 past it switches on Brinkman
    double qmomPhi = 0;         // declared constant volume fraction [0,1)
    double qmomPhiFromM0 = 0;   // > 0: phi = qmomPhiFromM0 * M0(x) instead

    /// 5.188 (G6b): the layered wall, when `insulation{}` priced U instead of
    /// a declared wallHeatTransfer. The stack is radial from innerRadius
    /// outward, thickness/conductivity one entry per layer, plus an optional
    /// outer film coefficient (W/(m2 K), 0 = no film). The per-unit-length
    /// overall coefficient is the series sum
    ///   U = 1 / ( sum_i ln(r_{i+1}/r_i)/(2 pi k_i) + [1/(2 pi r_out h_o)] ),
    /// which is what the thermal march consumes; outerRadius is kept only so
    /// the report can show the stack it priced.
    bool insulatedLayered = false;
    std::vector<double> layerThickness;   // m, outer radius step per layer
    std::vector<double> layerConductivity; // W/(m K)
    double insulationInnerRadius = 0;     // m
    double insulationOuterRadius = 0;     // m
    double insulationOuterFilm = 0;       // W/(m2 K), 0 = no film

    /// 5.476 (OLGA-keys / WALL group): the pipe-level `wall{}` block, the
    /// OLGA WALL honest subset. Absent (wallDeclared false, every field at its
    /// inert default) every existing number stays bit for bit.
    ///   thickness/material : layered wall stack priced through the same
    ///       cylindrical series sum as `insulation{}`, with each layer's
    ///       conductivity read from the case-level `materials{}` table
    ///       (no built-in material library: a name that is not declared is
    ///       refused, never guessed). r_in is the declared bore radius.
    ///   kappa             : radial flexibility dA/A per Pa (1/Pa). If written
    ///       it overrides the thin-walled estimate; it needs elastic ON to be
    ///       read by anything. The elastic estimate is the public thin-wall
    ///       hoop relation dA/A = D/(E t) dp for ONE homogeneous layer.
    ///   elastic           : ON applies A(p) = A0 (1 + kappa p) to the circular
    ///       bore (p_ref = 0 Pa) in the steady hydraulics; the steady app
    ///       drives the per-pipe scale to a fixed point. OFF (default) leaves
    ///       A the declared bore.
    ///   power             : electric heating per unit length (W/m) added to
    ///       the steady thermal march after the wall relaxation, before any
    ///       heat exchanger. Needs a positive heatCapacity.
    ///   powerControl      : OFF only; a closed power-control loop is a
    ///       recorded boundary.
    bool wallDeclared = false;
    int wallLayerCount = 0;
    double wallOuterRadius = 0;           // m, outer radius of the wall stack
    double radialFlexibility = 0;         // 1/Pa, kappa (explicit or computed)
    bool elasticOn = false;               // ELASTIC ON
    double elasticAreaScale = 1.0;        // A/A0 at the current mean pressure
    double wallPower = 0;                 // W/m, electric wall source
    bool wallPowerControl = false;        // POWERCONTROL (ON is a boundary)

    /// 5.144 (G6): does this pipe carry any PRICED thermal physics? A
    /// Joule-Thomson coefficient or a positive wall coefficient anywhere.
    /// Declared-but-inert keys are refused by the parser; this is what the
    /// marches and addPipe scope checks act on.
    bool thermalOn() const
    {
        if (jouleThomson != 0.0 || jouleThomsonFromEos
            || wallHeatTransfer > 0.0) return true;
        for (double u : wallHeatTransferSegments)
            if (u > 0.0) return true;
        if (!hxPosition.empty()) return true; // a heat exchanger is priced thermal
        if (wallPower > 0.0) return true;     // 5.476: electric wall source
        if (hxTwoPassMember) return true;     // 5.477: two-pass HX stream
        return false;
    }

    /// 5.144 (G6): does the pipe declare wall exchange (as opposed to a
    /// pure Joule-Thomson readout)? The relaxation term needs c_p and a
    /// wall temperature.
    bool wallExchangeOn() const
    {
        if (wallHeatTransfer > 0.0 || !wallHeatTransferSegments.empty())
            return true;
        return false;
    }

    // Gas-lift valve (5.89, D1 increment 3): this pipe IS an injection-pressure-
    // operated valve between the injection (annulus) node and the production
    // (tubing) node. `liftDomePressure` > 0 switches it on; `diameter` is then
    // the PORT bore, not a pipe bore (the gas has no other path), and the pipe
    // carries no length, roughness, elevation, rheology or other equipment.
    // Two published closures price it, both in GasLiftValve.h: the bellows
    // force balance decides WHETHER it flows (Guo et al. 2007 Eq 13.42/13.43),
    // the isentropic nozzle decides HOW MUCH. It is a tabulated-PVT-only
    // element because the nozzle needs the gas density at the upstream pressure
    // the valve actually sees; on a constant-property or black-oil network the
    // declaration is refused rather than quietly priced with the wrong rho.
    // Open/closed is discontinuous, so the closing band is not guessed: an
    // injection pressure between Pvc and Pvo is reported as indeterminate and
    // priced closed, because the steady solve has no memory of where the valve
    // came from.
    double liftDomePressure = 0;   // Pa absolute, nitrogen charge at valve T (Pd)
    double liftAreaRatio = 0;      // R = Ap/Ab, in (0,1)
    double liftSpringPressure = 0; // Pa, spring term St (0 = no spring)
    double liftDischargeCoeff = 0; // Cd, in (0,1]
    double liftKappa = 0;          // cp/cv of the lift gas (> 1)

    // Rod pump (5.90, D1 increment 4): this pipe IS a subsurface sucker-rod
    // pump between the intake node it draws from and the tubing node it
    // discharges into, in the declared direction. `rodPlungerDiameter` > 0
    // switches it on; it is the only pump here that is not a head curve,
    // because a plunger does not add head at a rate the network chooses -- it
    // moves a volume the machine dictates, A_p S_eff N, and the pressure rise
    // it works against is whatever the columns above and below it add up to.
    // The element is therefore read backwards from every other pipe: its rate
    // is the input and its `dpTotal` (negative while it lifts) is the answer.
    // What comes out is the dynamometer card -- the buoyed rod weight, the
    // fluid load the plunger actually holds, the stretch it costs, the stroke
    // left over, the work per stroke and the power -- all of it statics plus
    // Hooke's law, priced at the network's own two port pressures. See
    // RodPump.h for the four statements. It runs on a constant-property fill
    // only this increment: the barrel's mass balance is exact when the fluid's
    // density does not ride with its pressure, and the node model books volume
    // per supplying row, so a compressible fill would double-count the
    // expansion on the way to the surface. The wave equation that turns the
    // polished-rod card into the downhole one (Gibbs 1953), partial fillage,
    // slippage past the plunger and gas in the barrel are later increments.
    double rodPlungerDiameter = 0; // m, barrel bore A_p (the switch)
    double rodStrokeLength = 0;    // m, polished-rod stroke S
    double rodStrokesPerMinute = 0;// spm
    double rodDiameter = 0;        // m, rod string gauge A_r
    double rodLength = 0;          // m, pump setting depth L
    double rodYoungModulus = 0;    // Pa, rod string E
    double rodDensity = 0;         // kg/m3, rod string density

    // Compressor (5.156, P10): this pipe's line carries a steady pressure
    // booster at its `from` end. `compressorRatio` (the key `pressureRatio`)
    // > 0 switches it on; the ratio falls with the square of the rate through
    // the same quadratic family as pumpHeadOf (see compressorRatioOf), and
    // the effective statement to the pipe law is that the from-end pressure
    // the march sees is pFrom * PR(|q|). Direction is decided at the
    // zero-rate (shutoff) boost, so a machine can push a line against a
    // node-to-node gradient the bare pipe would run backwards under. It runs
    // on the tabulated-PVT fill only, like the lift valve: the boost is a
    // pressure-level statement and the readouts (power, discharge
    // temperature) need the stream's declared inlet temperature. The
    // thermodynamics are PASSIVE (§5.144's convention): the machine's kappa,
    // R_spec, Z and efficiency price its power and T2 readouts from the
    // hydraulic state, never into it. A head-mode catalog entry
    // (polytropicHead) is the point element's grammar (Compressor.h), not a
    // pipe key: on a line the curve is what the network needs.
    double compressorRatio = 0;         // PR at ratedRate (> 1); the switch
    double compressorShutoffRatio = 0;  // PR at zero rate (defaults to ratio)
    double compressorRatedRate = 0;     // m3/s where pressureRatio is quoted
    double compressorEfficiency = 1;    // polytropic eta, in (0,1]
    double compressorKappa = 0;         // cp/cv, > 1
    double compressorGasConstant = 0;   // R_spec, J/(kg K)
    double compressorZ = 1;             // declared constant compressibility

    // 5.158 (P18): the slug-START forecast. A declared trajectory lays the
    // pipe's dips out along its arc; at every dip (a strict downhill -> uphill
    // angle change) the liquid the march's own holdup profile says is flowing
    // down the upstream run is pooled on the uphill run downstream of the
    // dip, and the pooled level against the declared fill threshold, together
    // with the upstream segment's flow pattern, is the verdict. Pure report:
    // the march never reads any of this back. Absent, every field below is
    // inert and no line is printed.
    bool slugDeclared = false;
    std::vector<TerrainTrajectorySegment> slugTrajectory;
    double slugFillThreshold = 1.0; // pooled level / uphill length, >= this
                                    // at a segregated upstream -> slug start

    // 5.159 (P22): the erosion / hydrate / corrosion risk report, priced
    // from the march's own per-segment profile. Erosion: the API RP 14E
    // velocity limit Ve = C / sqrt(rho_m) in field units (C in the published
    // 100 ft/s-(lb/ft3)^0.5 convention, rho_m converted kg/m3 -> lb/ft3),
    // read at the segment of worst vm/Ve. Hydrate: the declared methane-
    // hydrate Clausius-Clapeyron line (Tref/pRef/dH, §5.122 family) priced
    // at each segment's march pressure, subcooling Teq - T read at the worst
    // segment (T is the march temperature when the pipe carries thermal
    // physics, else the fluid's isothermal temperature). Corrosion: CO2/H2S
    // partial pressures at the highest march pressure against the declared
    // bands. Every one is a report, not a charge. Absent, inert.
    bool riskDeclared = false;
    double erosionC = 100.0;            // API RP 14E C factor (> 0)
    bool hydrateDeclared = false;       // all three hydrate keys present
    double hydrateTref = 0;             // K, dissociation reference temperature
    double hydratePRef = 0;             // Pa, dissociation pressure at Tref
    double hydrateDH = 0;               // J/mol, molar dissociation enthalpy
    double hydrateLowK = 3;             // K subcooling bands: < low NONE..LOW,
    double hydrateMediumK = 8;          //   < medium LOW..MEDIUM, else HIGH
    double co2Fraction = 0;             // gas-phase CO2 mole fraction [0,1]
    double h2sFraction = 0;             // gas-phase H2S mole fraction [0,1]
    double co2LowPa = 1e4;              // CO2 partial-pressure bands (Pa)
    double co2HighPa = 1e5;

    // 5.330 (P22 gap close-out): the SCALE_DEPOSIT profile readout, the
    // steady-network counterpart of the transient 5.275 scaleDeposit{} layer.
    // The brine chemistry is the declared 5.99 one (calcium/carbonate
    // activities, Ksp), priced at each march segment's own pressure through
    // the same declared Ksp(p) = Ksp * exp(kp (p - pRef)) shift as 5.275. The
    // equilibrium thickness is 5.275's saturation map deltaMax *
    // clamp(Omega - 1, 0, 1) read on the solved profile instead of relaxed to
    // over time, and the deposit is reported as mass per unit bore length in
    // the two published field units: 1 kg/m = 1000 gm/m and
    // 1 kg/m = (0.3048 / 0.45359237) lb/ft, both exact by definition of the
    // pound and the foot. The layer volume per metre is the annulus between
    // the bore D and the plated-down bore D - 2 delta, pi * delta *
    // (D - delta), so a circular bore is a hard precondition. Report only:
    // no number here charges the march. Absent, inert.
    bool scaleReportDeclared = false;
    double scaleCalciumActivity = 0;    // declared a(Ca2+), mol/L (>= 0)
    double scaleCarbonateActivity = 0;  // declared a(CO3 2-), mol/L (>= 0)
    double scaleSolubilityProduct = 0;  // Ksp, (mol/L)^2 (> 0)
    double scalePressureCoefficient = 0;// 1/Pa, Ksp(p) exponent (default 0)
    double scaleReferencePressure = 0;  // Pa, required when the slope is on
    double scaleDeltaMax = 0;           // m, saturable layer thickness (> 0)
    double scaleDepositDensity = 0;     // kg/m3, CaCO3 solid (> 0)

    // Steady flow assurance: the WAX{} deposition profile, the steady-network
    // counterpart of the transient waxDeposit{} layer. The deposition drive is
    // the published linear wax-precipitation ramp between the wax appearance
    // temperature (WAT, the cloud point at which crystals first appear) and a
    // declared floor temperature at which the oil is fully depleted:
    //     f(x) = clamp((WAT - T(x)) / (WAT - floorK), 0, 1)
    //     delta(x) = deltaMax * f(x)
    // read on the solved temperature profile of the pipe (the black-oil
    // march's per-segment temperature when the pipe carries thermal physics;
    // otherwise a linear interpolation between the inlet and outlet stream
    // temperatures, which is constant on an isothermal line). The deposit
    // mass per unit bore length is the same plated annulus as the scale
    // report: waxDensity * pi * delta * (D - delta), so a circular bore is a
    // hard precondition. With waxFeedback the equilibrium layer also charges
    // the hydraulics: the pipe-level effective bore D - 2 * mean(delta)
    // enters the march through `boreOverride`, and the outer fixed point
    // (solveSteadyNetworkFlowAssurance) iterates solve -> layer -> bore until
    // the layer stops moving. Absent, every field below is inert.
    bool waxDeclared = false;
    double waxAppearanceK = 0;   // K, wax appearance temperature (WAT)
    double waxFloorK = 0;        // K, full-deposition temperature (< WAT)
    double waxDeltaMax = 0;      // m, saturable layer thickness (0 < . < D/2)
    double waxDensity = 0;       // kg/m3, solid wax (> 0)
    bool waxFeedback = false;    // the layer charges the hydraulics

    // Steady flow assurance: the SAND{} equilibrium bed. The published
    // suspension criterion says a bed exists only where the flow is slower
    // than the critical velocity vc: at or above it the bed is exactly zero;
    // below it the bed grows until the remaining free channel carries the
    // section's own in-situ flux at exactly vc,
    //     A_free(h) = A - segmentArea(h),  u_free = Q / A_free(h) = vc
    // inverted for the bed height h by bisection on the circular-segment area
    // (a self-limiting equilibrium: the bed that forms is the bed the flow
    // can just still erode away). The bed always charges the hydraulics: the
    // pipe-level equivalent bore sqrt(4 * mean(A_free) / pi) preserves the
    // free-channel area, hence the velocity that dominates the gradient; the
    // wetted-perimeter form of Dh = 4A/P is the second-order correction this
    // pipe-level equivalent leaves to the per-segment march. Absent, inert.
    bool sandDeclared = false;
    double sandCriticalVelocity = 0; // m/s, suspension threshold (> 0)
    double sandDensity = 0;          // kg/m3, sand grain (> 0)
    double sandFraction = 0;         // produced-sand mass fraction [0,1],
                                     // 0 = undeclared (report only)

    // The effective circular bore the hydraulics price, metres. 0 (the
    // default, and every case that does not run the flow-assurance fixed
    // point) means "no override": pipeArea, pipeHydraulicDiameter and the
    // circular relative roughness read the declared diameter and every
    // existing number is bit for bit. Set by the flow-assurance wrapper to
    // the wax- or sand-reduced bore; a circular bore is a hard precondition,
    // so the override never touches the annulus or duct branches.
    double boreOverride = 0;

    // The network-level pigging{} block is mirrored onto the pipe it rides,
    // so the row laws price the pig's series drop without the network in
    // scope. pigOn false (no block, or another pipe's pig) leaves every
    // field inert and every row bit-identical.
    bool pigOn = false;
    double pigChainage = 0;        // m from the `from` node, [0, length)
    double pigFrictionForce = 0;   // N, seal friction against the wall (>= 0)
    double pigGapArea = 0;         // m2, bypass annulus (0 = sealed piston)
    double pigCd = 0.61;           // discharge coefficient of the gap
    bool pigStuck = false;         // the piston holds; flow goes through the gap

    // The user device plug-in: one series machine declared per pipe by a
    // `device{ library "..."; init "..."; }` block. The library is dlopen()ed
    // and its instance created at PARSE time (cf/1d/UserDevice.h); `device`
    // is the resolved, ready-to-price handle. deviceOn false (no block)
    // leaves every row bit-identical: the rate laws never call the plug-in.
    bool deviceOn = false;
    std::string deviceLibrary;
    std::string deviceInit;
    const CfDeviceInstance* device = nullptr;

    // Power-law rheology (Metzner & Reed 1955): when `flowIndex` > 0 the
    // pipe's fluid is tau = K gdot^n instead of Newtonian, and the single
    // change to the Darcy-Weisbach law is the Reynolds number in the
    // friction-factor call -- the generalized one
    //     Re_MR = rho u^(2-n) d^n / (K' 8^(n-1)),  K' = K ((3n+1)/(4n))^n
    // which reduces to rho u d / mu *exactly* at n = 1, K = mu, so a
    // declared-but-Newtonian pipe is bit-identical to an undeclared one.
    // With this substitution Churchill's laminar branch reads 64/Re_MR,
    // which is the exact Hagen-Poiseuille analogue for a power-law fluid,
    // so the laminar drop is not a correlation but a closed form. The
    // exponent on (3n+1)/(4n) is what makes it exact: that factor is
    // Rabinowitsch's wall shear rate over the apparent one, and the stress
    // the profile holds is K times it to the n, not to the 1. The
    // textbook's exponent-1 constant is a turbulent-collapse convention and
    // sits ((3n+1)/(4n))^(1-1/n) off the laminar solution (25% in the rate at
    // n = 0.5); 5.47 measures that and fixes it.
    double flowIndex = 0;      // n; 0 = Newtonian (the fluid's own mu)
    double consistency = 0;    // K, Pa.s^n; required when flowIndex > 0

    // Bingham plastic (tau = tau_0 + mu_p gdot): `yieldStress` is tau_0 in Pa
    // and mu_p is the fluid's mu. This is NOT another substitution into the
    // Reynolds number, because the drop no longer vanishes with the rate: at
    // q = 0 the wall still holds dpStatic = 4 tau_0 L / d, and below that the
    // exact answer is q = 0 (the pipe is stuck, and it takes whatever drop is
    // asked of it up to the threshold). Above it the law is Buckingham's 1921
    // closed form, inverted for the wall stress, and the reported friction
    // factor is the exact f = 8 tau_w / (rho v^2) rather than a Churchill
    // number -- which makes f Re g(xi) = 64 a restatement of the solution.
    // tau_0 -> 0 recovers Hagen-Poiseuille term for term, so the undeclared
    // value is a sentinel, not a branch.
    //
    // Declaring `yieldStress` *together with* a `flowIndex` is
    // Herschel-Bulkley, tau = tau_0 + K gdot^n, and the same two keywords are
    // read as its threshold and its consistency. Its laminar rate is one
    // termwise integrable expression in the wall stress,
    //     Q = pi R^3 tw^-3 K^(-1/n) n D^(1+1/n)
    //         [ tau_0^2/(n+1) + 2 tau_0 D/(2n+1) + D^2/(3n+1) ],  D = tw - tau_0,
    // which is Buckingham's bracket at n = 1, K = mu and the power-law closed
    // form above at tau_0 = 0 -- so both shipped laws are limits of this one,
    // and each is asserted against its own closed form. mu does not enter it,
    // which is why a Herschel-Bulkley pipe reports the *apparent* Reynolds
    // number rho u d / (tw d / 8u) rather than a material one.
    double yieldStress = 0;    // Pa; 0 = no threshold

    // Fredrickson-Bird (1958) power-law annulus, resolved once by addPipe
    // when annulusInner > 0 and a flowIndex is declared: the zero-shear
    // radius (m) and the dimensionless profile integral with
    //     Q = (dp / (2 K L))^(1/n) . 2 pi . annulusDimQ.
    // Both depend only on (kappa = dInner/dOuter, n), never on the rate, so
    // they are solved once instead of inside every rate solve.
    double annulusLambda = 0;
    double annulusDimQ = 0;

    // Rectangular-duct laminar bracket (5.80), resolved once by addPipe when
    // ductHeight > 0: bracket(aspect) = 1 - (192 aspect/pi^5) sum_{n odd}
    // tanh(n pi/(2 aspect))/n^5, aspect = short/long. The rate is
    // Q = (dp/L) . long . short^3 . bracket/(12 mu) and C = 96/((1+aspect)^2
    // bracket); both depend only on the aspect, never on the rate, so the
    // series is summed once instead of inside every rate solve.
    double rectBracket = 0;

    // Eccentric-annulus cross-section integral (5.87), resolved once by addPipe
    // when eccentricity > 0: K_geom = integral_A w dA of the laminar Poisson
    // solution grad^2 w = -1 on the bore, m^4. The whole flow law needs only
    // this one number -- conductance = K_geom/(mu L) and C = 2 Dh^2 A/K_geom --
    // and it depends on (Ro, Ri, e) alone, never on the rate, the fluid or the
    // pressure, so the bipolar-coordinate solve runs at load time instead of
    // inside every rate solve. 0 = concentric, which stays on the closed form.
    double annulusEccK = 0;

    /// Coupled element (the 1D side of a 1D<->3D interface): when > 0 this
    /// pipe carries NO 1D resistance of its own – its whole loss is
    /// `coupledResistance * |Q|`, supplied by the partner model, and the
    /// friction/valve terms are skipped so nothing is counted twice. The
    /// coupling layer re-solves the network with an updated value until the
    /// drop the network sees equals the drop the detailed model reports.
    /// Length and diameter stay meaningful: they are the detailed region's own
    /// geometry, used for the reported velocity and Reynolds number.
    double coupledResistance = 0; // Pa/(m3/s), i.e. Pa.s/m3

    /// §5.719 (P0-2): the mixed density the alpha feedback prices this coupled
    /// row's gravity with. When > 0 the row's static head term
    /// `rho*g*elevation` uses THIS density instead of the network fluid's - the
    /// partner's transported holdup feeding the 1D momentum statement through
    /// `rhoMix = alpha*rhoL + (1-alpha)*rhoG`. The friction coefficient stays
    /// the partner's own; only the gravity density is fed back. 0 (the default
    /// and every case that declared no feedback) keeps the network fluid's
    /// density, bit for bit.
    double coupledHoldupRhoMix = 0; // kg/m3

    // 5.464 (D2): opt-in analytic device leg. When true the constant-row
    // conductance assembles the closed-form device/machine/completion/valve
    // slope analytically and finite-differences only the friction/march leg;
    // when false (the default) the whole row keeps the original FD probe,
    // bit-identical to before this increment.
    bool analyticDeriv = false;

    /// The fluid of a coupled edge's PARTNER region. A case declares it with
    /// the same `flowIndex` / `consistency` / `yieldStress` keys a wall-law
    /// pipe uses, but the 1D row never evaluates it: this pipe's loss is the
    /// partner's own statement (§5.43), so the parser moves the declaration
    /// here and leaves the three wall-law fields above at zero. The coupling
    /// apps read it back and hand it to the 3D detailed block, which turns it
    /// into a per-face apparent viscosity. Absent on an uncoupled pipe.
    Rheology partnerRheology;

    // 5.193 (G9): a WELL-TRAJECTORY SURVEY. Until now a pipe could only state
    // one slope for its whole arc (`elevation`/length, or the terrain
    // `trajectory{}` the slug forecast reads), so a build section and a
    // horizontal lateral were both priced as if the fluid fell down one
    // straight line. A survey states inclination against MEASURED DEPTH, the
    // way a directional well is actually delivered:
    //     survey { md (0 500 1000 ...); inclination (0 42 88 ...); }
    // md is metres along the hole, monotone, from 0 to the pipe's length;
    // inclination is degrees from horizontal, positive uphill. Between
    // stations the inclination is taken LINEAR IN MD (a telescoped survey:
    // azimuth is not carried, because hydraulics never read it -- only the
    // vertical projection sin(theta) does), and the march then prices its own
    // gravity segment by segment instead of one sin for the whole line.
    // `elevation` stops being a declaration and becomes a consequence: absent
    // it, the survey's own integral supplies it, and a declared one that
    // disagrees is refused rather than quietly overridden.
    bool surveyOn = false;
    std::vector<double> surveyMd;       // m, monotone, 0 .. length
    std::vector<double> surveyInclDeg;  // deg from horizontal, + uphill

    // 5.246 (P0): the CONTROL-VALVE family. Until now every edge carried a
    // pressure-drop law and the rate was its consequence, so a valve - the one
    // element whose stated duty is a RATE - had no way in. Three declarations
    // put that duty in the assembly instead of the march:
    //   fcv          : a flow-control valve holding `fcvFlow` m3/s from -> to
    //                  (positive = from -> to). The edge carries that rate
    //                  whatever pressure it needs, so its dP is an OUTPUT, not
    //                  a constraint; the node rows see a constant demand and
    //                  contribute nothing to the Jacobian.
    //   blockValve   : a shut block valve, rate exactly 0, same treatment.
    //   checkValve   : one-way, open while p(from) >= p(to) and shut below it;
    //                  the sign is decided ONCE from the converged open solve
    //                  (a steady state has no hysteresis to carry), and a shut
    //                  check is then the same element as a block valve.
    // Only a plain circular bore may be a valve: annulus / duct / qmom /
    // separator / machine edges are refused with the declaration.
    double fcvFlow = std::numeric_limits<double>::quiet_NaN();
    bool blockValve = false;
    bool checkValve = false;
    bool checkShut = false; // resolved from the open solve, not declared

    // ---- Increment 5: the CONTROLLER family (PID / ESD / PSV). ----
    // These ride a pipe and act on its valve opening, but only the transient
    // march reads them: the steady solver ignores the controllers{} block
    // entirely, so a steady case with a controller declared is bit-identical
    // to the same case without one. controllerType 0 (absent) leaves every
    // field inert. controllerMode follows the OLGA MODE enum:
    //   1 Auto, 2 Manual, 3 External signal, 4 External setpoint, 5 Freeze.
    // controllerOutput is the actuator opening in [0,1] the step last used.
    int controllerType = 0;      // 0 none, 1 PID, 2 ESD, 3 PSV, 4 cascade,
                                 // 5 selector, 6 scaler, 7 switch, 8 algebraic,
                                 // 9 override, 10 asc, 11 manual, 12 table,
                                 // 13 std, 14 linearcombination
    double controllerKp = 0;     // proportional gain
    double controllerKi = 0;     // integral gain
    double controllerKd = 0;     // derivative gain
    double controllerSetpoint = 0; // PID duty / PSV relief threshold (Pa)
    int controllerMode = 1;      // OLGA MODE 1..5
    double controllerOutput = 1; // transient actuator opening [0,1]
    // The OLGA keyinfo extension (PIDController / ESDController /
    // PSVController sections; WINDUP, isTripped/timeOfTrip string anchors).
    // controllerModern is the regression switch: false (no extended key
    // declared) keeps the pre-upgrade minimal semantics bit-identical;
    // true runs the full law below. The defaults are the OLGA keyinfo
    // defaults, and controllerActuatorOn only becomes true when one of
    // maxChange / openingTime / closingTime is declared, so an undeclared
    // case never ramps.
    bool controllerModern = false;
    bool controllerActuatorOn = false; // ramp active
    double controllerBias = 0;         // added to the PID output
    double controllerMinSignal = 0;    // output floor
    double controllerMaxSignal = 1;    // output ceiling
    double controllerMaxChange = 0.2;  // output change per second limit
    double controllerOpeningTime = 10; // s, 0 -> 1 travel time
    double controllerClosingTime = 10; // s, 1 -> 0 travel time
    double controllerManualOutput = 0; // MODE 2 output
    int controllerOpenMode = 0;        // 0 above, 1 below (ESD/PSV action dir)
    double controllerDelay = 0;        // s, trip / open delay
    double controllerReset = 0;        // Pa, ESD untrip threshold
    // ---- Increment 5b: the remaining five (CASCADE / SELECTOR / SCALER /
    // SWITCH / ALGEBRAIC, controllerType 4..8). Their keyinfo sections ride
    // the same `controllers{}` block; a reference to another controller is
    // stated as that controller's pipe name (OLGA draws it as a wire to the
    // SETPOINT / SUBCON / INPSIG terminal, the case grammar has no wires).
    // The steady solver still ignores the whole block; the transient march
    // reads it. Every new type forces controllerModern: there is no pre-
    // upgrade semantics to preserve for a family that did not exist.
    std::string controllerSecondary;   // cascade: pipe whose controller setpoint it drives
    bool controllerSetpointClamp = false; // a minSetpoint / maxSetpoint was declared
    double controllerMinSetpoint = 0;  // cascade: floor of the setpoint it sends
    double controllerMaxSetpoint = 0;  // cascade: ceiling of the setpoint it sends
    std::string controllerHighFrom;    // selector: the SUBCONHIGH pipe
    std::string controllerLowFrom;     // selector: the SUBCONLOW pipe
    int controllerInitial = 0;         // selector: 0 high, 1 low (INITIALCONTROLLER)
    bool controllerHasLimits = false;  // a lowLimit / highLimit was declared
    double controllerLowLimit = 0;     // selector switch-down / scaler input floor
    double controllerHighLimit = 0;    // selector switch-up / scaler input ceiling
    std::string controllerFunction;    // algebraic: the VARIABLEFUNCTION operator
    std::string controllerInput;       // algebraic: second-operand controller pipe
    int controllerMeasure = 0;         // 0 pressure (from-node), 1 flow (rate)
    // PMCAS (the OLGA controller's "moving averaged of primary controller
    // variable" terminal): the trailing window (in committed samples) over
    // which the controller's measured / primary variable is averaged before it
    // enters the control law. 0 = undeclared, the raw gauge is used and the
    // march is bit-for-bit; 1 = the current sample alone (identity); N>1 = the
    // mean of the last N samples ending at this one. A declared window forces
    // controllerModern (it has no pre-upgrade semantics to preserve).
    int controllerPmcasWindow = 0;
    // ---- Increment 5c: the last six (OVERRIDE / ASC / MANUAL / TABLE / STD /
    // LINEARCOMBINATION, controllerType 9..14). Same idiom: the steady march
    // ignores the block, the transient march runs the laws, every new kind
    // forces controllerModern. References name the other controller's pipe.
    // OverrideControllerkeyinfo: SELECTIONMODE LOW (default) / HIGH -- the
    // pure extremum of the sub-controller signals, no hysteresis (that is the
    // selector's LOWLIMIT/HIGHLIMIT, not this family's).
    int controllerSelectionMode = 0;   // 0 low, 1 high
    // ASCControllerkeyinfo: the dual-slope proportional pair. AMP1 acts on a
    // negative deviation from the setpoint, AMP2 on a positive one; BIAS is
    // the initial output; NORMRANGE normalises the error for a normalised
    // controller (0 = the raw error).
    double controllerAmp1 = 0;
    double controllerAmp2 = 0;
    double controllerNormRange = 0;
    // ManualControllerkeyinfo: RANGECHECK OFF (default) leaves the declared
    // output OUTSIDE [MINSIGNAL,MAXSIGNAL] -- the clamp only acts when ON.
    bool controllerRangeCheck = false;
    // TableControllerkeyinfo: the TABLE keyword names an (x,y) library table;
    // the case grammar states the columns inline, strictly ascending in x,
    // piecewise-linear between nodes and clamped outside the ends.
    std::vector<double> controllerTableX;
    std::vector<double> controllerTableY;
    // STDControllerkeyinfo: the controller holds the STANDARD volumetric
    // flow, so the gauge is the pipe's rate converted by mass conservation
    // (qStd = q * rho / rhoSurface) and scaled to the declared OUTPUTUNIT.
    // The single-phase kernel converts with the marched density; PHASE /
    // GOR / WATERCUT multi-phase ratios are out of range.
    double controllerRhoSurface = 0;
    int controllerOutputUnit = 0;      // 0 Sm3/s, 1 Sm3/h, 2 Sm3/d
    // LinearCombination: no published config section survives for it
    // (the type only appears in the ENDCONTROLLER / CONTROLLERLABEL
    // reference lists), so the law is the name's: output = bias +
    // coefficients[0]*measure + coefficients[1]*signal(highFrom) +
    // coefficients[2]*signal(lowFrom), missing terms inert.
    std::vector<double> controllerCoefficients;
    // (The algebraic operator words are validated by the shared
    // isControllerFunctionWord below.)

    // ---- Increment 6: the LEAK orifice. ----
    // A hole of `leakDiameter` metres to atmosphere (101325 Pa). The orifice
    // rate is Q = Cd * A * sqrt(2 rho dp) with dp = p_pipe - 101325; the
    // steady march books it on the node mass balance and the transient
    // accumulates the discharged mass into leakRate. leakOn false (absent)
    // leaves every field inert and the row bit-identical.
    bool leakOn = false;
    double leakDiameter = 0;        // m, orifice bore
    double leakDischargeCoeff = 0.6; // Cd, in (0,1]
    double leakRate = 0;            // discharged mass, kg (transient running total)

    // ---- Increment 7: TRACER transport. ----
    // One concentration per case-declared tracer, advected upwind by the
    // transient march only; the steady solver reads none of it. The vector is
    // sized to the network's tracerCount (empty when the case declares none).
    std::vector<double> tracerConc;
};

/// Increment 5b (ALGEBRAICCONTROLLER): the VARIABLEFUNCTION operator words
/// from the keyinfo section, minus RAND/HSF (a deterministic march carries no
/// stochastic or history operator). Both loaders refuse an unknown word with
/// this list, and the transient march evaluates exactly it.
inline bool isControllerFunctionWord(const std::string& w)
{
    static const char* const kOps[] = {
        "add", "sub", "mul", "div", "pow", "mod", "gt", "lt", "ge", "le",
        "eq", "neq", "sqrt", "abs", "exp", "ln", "log10", "cos", "sin", "tan",
        "acos", "asin", "atan", "sgn", "ceil", "floor" };
    for (const char* o : kOps) if (w == o) return true;
    return false;
}

/// 5.193 (G9): the vertical drop a survey's own integral states,
///     dz = integral_0^L sin(theta(s)) ds,
/// exact per survey interval (theta linear in s, so sin(theta(s)) integrates
/// to (cos(th1) - cos(th2))/(th2 - th1) and the theta = 0 interval to
/// sin(th) ds). Absent a survey this is `p.elevation`, bit for bit.
double surveyElevationOf(const NetworkPipe& p);

/// 5.193 (G9): sin(theta) at the MIDPOINT of each of nSeg equal march
/// segments, i.e. the gravity term the march should charge for segment k.
/// Absent a survey this is nSeg copies of elevation/length -- the constant
/// path the marches had before, bit for bit.
std::vector<double> surveySegSinOf(const NetworkPipe& p, int nSeg);

// ---------------------------------------------------------------------------
// 5.284-5.289 (H4): opt-in node / network analysis capabilities. Each is a
// top-level block the case MAY declare; when it does not, its `on` switch is
// false, no line is parsed, no readout is printed and the passive twin is
// byte-identical to the pre-5.284 network. The declarations are parsed and
// validated (loud cfFatal on any illegal input) in the node row area of
// network.cpp; the physics is computed and reported by nodeAnalysis.cpp.
// ---------------------------------------------------------------------------

/// 5.284: the IPR family on a node. Four closed forms, SI (Pa, sm3/s):
///   vogel     : q = qmax (1 - 0.2 x - 0.8 x^2),  x = p_wf / p_res
///   jones     : q = C (p_res - p_wf)^n           (pressure-difference power law)
///   fetkovich : q = C (p_res^2 - p_wf^2)^n       (deliverability, n in (0,1])
///   composite : linear to the bubble point, Vogel below it, continuous at p_b
/// The curve is sampled at each declared test pressure; PI = dq/dp_wf <= 0
/// (q falls as p_wf rises) is the monotonicity the increment asserts.
struct IprFamilyAnalysis
{
    bool on = false;
    int form = 0;               // 0 vogel, 1 jones, 2 fetkovich, 3 composite
    double reservoirPressure = 0; // Pa
    double maxRate = 0;           // vogel/composite qmax, sm3/s
    double productivityIndex = 0; // composite linear J, sm3/(s Pa)
    double bubblePressure = 0;    // composite p_b, Pa
    double deliverability = 0;    // jones/fetkovich C
    double exponent = 1;          // jones/fetkovich n
    std::vector<double> testPressure; // Pa, ascending sample points
};

/// 5.285: the hard ring. A loop of nodes joined by constant-conductance edges
/// with two fixed-pressure terminals; the node-pressure Newton closes the
/// loop (the edge drops telescope to zero around it) and the source/sink
/// balance at every free node is the mass conservation the increment asserts.
/// Cutting the closing edge degenerates the ring to a series chain.
struct RingNodeSpec
{
    std::string name;
    double pressure = 0; // Pa, fixed terminal
    bool fixed = false;
    double rate = 0;     // m3/s, injected at the node
};
struct RingEdgeSpec
{
    std::string from, to;
    double conductance = 0; // m3/(s Pa)
};
struct RingAnalysis
{
    bool on = false;
    std::vector<RingNodeSpec> nodes;
    std::vector<RingEdgeSpec> edges;
    int maxIter = 100;
    double tol = 1e-12;
};

/// 5.286: meter reconciliation by weighted least squares. Minimise
/// (x - m)^T W (x - m), W = diag(1/var), subject to A x = 0. The closed-form
/// Lagrange projection x = m - S A^T (A S A^T)^-1 A m (S = diag(var)) is what
/// the increment re-derives; A x = 0 to 1e-12 is the conservation assertion.
struct ReconcileAnalysis
{
    bool on = false;
    std::vector<std::string> meters;
    std::vector<double> value;   // measured flow, m3/s
    std::vector<double> variance; // > 0
    std::vector<std::vector<double>> balance; // rows of A
};

/// 5.287: the material-balance tank. A closed slightly-compressible volume
/// whose produced stock-tank volume times Bo equals the underground depletion
/// c_t V_0 (p_0 - p) exactly.
struct MbalStep
{
    double time = 0;   // s, monotone
    double rate = 0;   // m3/s surface rate over the step
};
struct MbalAnalysis
{
    bool on = false;
    double initialVolume = 0;     // m3 underground at p0
    double initialPressure = 0;   // Pa
    double compressibility = 0;   // 1/Pa, total (fluid + rock)
    double formationVolumeFactor = 1; // Bo, rm3/sm3
    std::vector<MbalStep> production;
};

/// 5.288: the water-injection network. Injectors are parallel conductances
/// G_i = open_i * IPR_i from a common header to reservoir nodes; the total
/// rate (or the header pressure) fixes the allocation by the conductance
/// divider p_h = (Q + sum G_i p_res_i) / sum G_i.
struct InjectorSpec
{
    std::string name;
    double injectivity = 0;   // m3/(s Pa)
    double reservoirPressure = 0; // Pa
    double open = 1;          // open factor, [0,1]
};
struct WaterInjectionAnalysis
{
    bool on = false;
    std::vector<InjectorSpec> injectors;
    double headerPressure = 0; // Pa, used when totalRate is not declared
    double totalRate = 0;      // m3/s, solves the header when > 0
};

/// 5.289: the gas-lift optimisation. Each well's liquid response to lift gas
/// is q_L(g) = q0 + a (1 - exp(-g/g0)), monotone increasing and bounded by
/// q0 + a; the marginal (a/g0) exp(-g/g0) is decreasing, so the budget-optimal
/// allocation equalises the marginals (KKT) and the total liquid is monotone
/// bounded in the budget.
struct GasLiftWellSpec
{
    std::string name;
    double baseRate = 0; // q0
    double gain = 0;     // a
    double knee = 0;     // g0, > 0
};
struct GasLiftOptAnalysis
{
    bool on = false;
    std::vector<GasLiftWellSpec> wells;
    double budget = 0; // m3/s total lift gas
};

/// The parsed opt-in analysis container, stored on the network so the app
/// reports it after the main solve without re-reading the dictionary.
struct NodeAnalyses
{
    IprFamilyAnalysis ipr;
    RingAnalysis ring;
    ReconcileAnalysis reconcile;
    MbalAnalysis mbal;
    WaterInjectionAnalysis waterInjection;
    GasLiftOptAnalysis gasLiftOpt;
};

/// The steady-network pigging block: one pig riding one pipe at a declared
/// chainage. Two modes. Moving (stuck false): the pig travels with the flow,
/// so in steady state the only thing it costs is the seal friction against
/// the wall, a series pressure drop dp = frictionForce / A_pipe opposing the
/// flow, and the report reads its velocity off the pipe's own flow velocity.
/// Stuck (stuck true): the piston holds at its chainage and the whole flow
/// bypasses it through the declared annular gap; the incompressible orifice
/// law prices the drop, dp = rho * q^2 / (2 * Cd^2 * A_gap^2) with rho the
/// upstream mixture density the march carries at the pig's station (q = 0
/// gives dp = 0). The block is parsed and validated in loadNetworkFromDict
/// and mirrored onto the pipe it names, so the row laws price it without the
/// network in scope. Absent, every field is inert and no line is printed.
struct SteadyPigging
{
    bool on = false;
    std::string pipeName;       // the pipe the pig rides
    double chainage = 0;        // m from the pipe's `from` node, [0, length)
    double frictionForce = 0;   // N, seal friction (>= 0)
    double gapArea = 0;         // m2, bypass annulus (0 = sealed), < A_pipe
    double cd = 0.61;           // gap discharge coefficient (> 0)
    bool stuck = false;         // the piston holds
};

/// Steady single-phase node-model pipeline network (the M1 "SteadySolver"
/// core): unknowns are node pressures, each pipe carries a flow-rate/pressure
/// drop relation with Darcy-Weisbach friction (Churchill all-regime friction
/// factor) plus the gravity head. Solved by damped Newton.
/// 5.400 (G6f): the steady pressure-temperature COUPLING control. Off by
/// default, and off means the 5.144 passive march exactly as it was: one
/// stream temperature, no node energy balance, every existing number bit for
/// bit.
///
/// With `on`, the steady solve stops being hydraulic-then-thermal and becomes
/// a fixed point of the two fields, which is what a steady network thermal
/// model means (the PIPESIM-style pressure-temperature iteration):
///
///   1. solve the node-pressure Newton, pricing every pipe's fluid state at
///      the temperature of the node its flow ENTERS (so rho/mu move with the
///      temperature field, and dp moves with rho/mu);
///   2. march each pipe's temperature along its own solved profile with the
///      5.144/5.188/5.299 law it already carries (JT + wall relaxation +
///      exchanger duty), from that end temperature;
///   3. close an energy balance at every free node - the stream-weighted
///      mixture of the temperatures arriving there;
///   4. repeat until the biggest node-temperature move of a sweep is under
///      `tolerance`, or `maxSweeps` sweeps have run.
///
/// The Newton itself is untouched, so the hydraulic Jacobian (and 5.231's
/// fabricated-slope rule, and the 5.194 within-pipe feedback) keeps working
/// inside each sweep; the coupling is one loop around it. `underRelaxation`
/// blends the new temperature field into the old one (1 = pure Picard) for
/// strongly-coupled cases where the raw sweep oscillates.
// 5.460 (K2): the stream-property fixed point. Off by default: with `on` false the
// network never copies its fluid, so every existing number is bit for bit.
//
// WHAT IT MAKES MOVABLE. A black-oil network carries ONE declared `gor` and ONE
// declared `waterCut` for every stream in the case, which is the statement that no
// mixing ever happens anywhere: two wellstreams joining at a manifold leave it with
// the average of nothing, because they never had anything of their own. 5.424
// (`steadyTracerTransport`) already propagates a labelled stream through a converged
// flow field and mixes it at junctions, but it deliberately propagates a CONSERVED
// INERT LABEL and writes no equation -- by its own boundary note, repricing the
// hydraulics from the transported quantity was left out of that package. This is that
// package.
//
// THE LAW. What is additive in a junction is not a ratio: a mixing point conserves the
// SURFACE VOLUME RATES of the three phases, so the transport carries (qo, qw, qg) and
// the ratios are DERIVED from the sums --
//
//     gor_node = qg / qo,    waterCut_node = qw / (qw + qo)
//
// not a flow-weighted mean of the arriving ratios. The difference is not cosmetic: a
// water-cut average of two equal-rate streams at 0.1 and 0.9 happens to be right for a
// volume fraction, while a GOR average of two equal-OIL-rate streams at 100 and 1000
// Sm3/Sm3 is wrong whenever the water cuts differ, because the gas rides on the OIL
// rate. The checker pins both readings on an asymmetric junction, so the distinction is
// an anchored fact rather than a comment.
//
// The derived pair reprices the row's fluid (Standing / Vazquez-Beggs / Beggs-Robinson
// all read gorStd and waterCut), and the row is priced the way 5.459 made priceable: per
// segment, inside the rate solve. So this closes the loop the other way round as well -
// composition moves dp, dp moves the flows, the flows move the composition at the next
// junction.
struct SteadyStreamTracking
{
    bool on = false;
    int maxPasses = 40;           // network solves; 1 = nothing fed back
    double tolerance = 1e-10;     // worst relative move of a repriced row
    double underRelaxation = 1.0;
};

// 5.507 (NETCOMP): network-level multicomponent composition tracking with
// per-pipe fluid zones. Off by default; with `on` false the network never
// copies its fluid or attaches a zone, so every existing number is bit for
// bit.
//
// WHAT IT MAKES MOVABLE. A compositional steady network carries ONE declared
// feed composition for every stream in the case (`fluid pvt compositional
// composition{}`). This block lets each node declare its own feed
// (`composition { ... }` in the node dict, the same Dirichlet convention as
// the temperature and stream datums), carries every stream's mole-fraction
// vector along the solved flow field, MIXES the vectors at junctions by
// MOLAR flow rate, and re-prices every pipe with the EOS fluid its own
// upstream node leaves with (Peng-Robinson phase density + LBC viscosity
// regenerated on the declared pressure grid at the mixed composition - the
// generated-table path). 5.556 (NETLIVEFLASH): when the base fluid declares
// `liveFlash true`, each zoned row instead carries its own live-flash state at
// the mixed composition and runs pvt::tpFlash at every march station (the
// per-station path the base fluid already walks). Composition moves rho/mu,
// rho/mu move dp, dp moves the flows, the flows move the molar weights at the
// next junction.
//
// THE LAW. Species conservation is MOLAR: a mixing node conserves each
// component's molar flow Ndot_c = sum_k Ndot_k x_k,c, where a stream's molar
// rate is Ndot_k = |Q_k| rho_k(p_up) / M_k, with rho_k its own fluid's
// density at the upstream node pressure and M_k its mixture molar mass. The
// node composition is Ndot_c / sum_c Ndot_c. A declared node composition is
// Dirichlet and wins over the arrival book; a `sources{}` injection enters
// at the node's declared composition, or at the base fluid composition for an
// undeclared node (evaluated with that composition's fluid at the node
// pressure). Exact identities are honoured without round-off: a node fed by a
// single stream takes that stream's vector exactly, and a node whose every
// stream is the base composition keeps the base composition exactly - which
// is what makes the tracked solve byte-identical to the plain solve on a case
// that declares no distinct feeds.
//
// Refused, loudly (`loadNetworkFromDict` and the solve): a network without a
// compositional `fluid pvt compositional` (a constant, tabulated or black-oil
// fluid has no composition to transport), a pass budget below 1, a non-positive tolerance or a
// relaxation outside (0, 1], a node composition that is not a valid
// mole-fraction vector over the base mixture's components, and nesting with
// thermalCoupling / streamTracking / flow assurance / hxTwoPass (each is
// another outer fixed point over the same rows, and that nesting is not in
// this package).
struct SteadyCompositionTracking
{
    bool on = false;
    int maxPasses = 40;           // network solves; 1 = nothing fed back
    double tolerance = 1e-12;     // max absolute mole-fraction move of a row
    double underRelaxation = 1.0;
};

/// 5.507 (NETCOMP): how a per-pipe zone fluid is regenerated from a mixed
/// composition. Captured from the declared `fluid pvt compositional{}` block
/// at load time; inert unless `compositionTracking{}` is declared.
struct CompositionZoneEngine
{
    bool valid = false;
    double temperature = 0.0;      // K, flash / table temperature
    int phase = 0;                 // 0 stable (lowest Gibbs), 1 liquid, 2 vapour
    bool liveFlash = false;        // 5.556: per-segment true flash instead of a table
    bool sigmaFromP = false;
    std::vector<double> criticalVolumes; // m3/mol, feed order; empty = PR-Zc
    std::vector<double> parachors;       // SI, feed order
};

struct SteadyThermalCoupling
{
    bool on = false;
    int maxSweeps = 50;
    double tolerance = 1e-8;     // K, max node-temperature move per sweep
    double underRelaxation = 1.0;
    // The node energy balance weights each arriving stream by mass rate x
    // c_p. A pipe that declares no `thermal{ heatCapacity }` has no c_p of its
    // own to book with; `referenceHeatCapacity` is the declared network value
    // it then mixes at. Zero (the default) with such a pipe arriving at a node
    // is a refusal, not a silent 1.
    double referenceHeatCapacity = 0;

    // 5.426 (T28): the coupling method. `picard` (the default -- every case that
    // has ever run) is the 5.400 sequential-implicit outer fixed point: solve
    // the hydraulic Newton at frozen end temperatures, re-mix every node by its
    // arriving streams, relax, repeat. It is only LINEARly convergent, and on a
    // live-PVT fluid whose properties (hence dp) depend on the temperature it is
    // feeding back, a strongly coupled network can need many sweeps or stall on
    // the relaxation ceiling.
    //
    // `implicit` closes the SAME coupled fixed point by a reduced-space NEWTON on
    // the node energy residual R_i(T) = sum_arriving m cp T_out - T_i sum_arriving
    // m cp -- the exact zero of the 5.400 mixing rule. The pressure field is
    // solved fully implicitly (Newton to tolerance) inside every residual
    // evaluation, so the Schur complement onto the temperature unknowns carries
    // the whole T -> property -> dp -> stream -> energy coupling; a finite-difference
    // Jacobian of R w.r.t. the free node temperatures drives a damped Newton that
    // converges QUADRATICALLY. Both methods reach the identical (p, T) state;
    // `implicit` gets there in far fewer outer iterations and without a relaxation
    // ceiling. It is refused with a separator row (the energy split is not the
    // mixing rule), exactly as the Picard loop is.
    std::string mode = "picard";
    int newtonMaxIter = 20;      // damped-Newton iterations for mode implicit
    double newtonTol = 1e-9;     // K, max energy-residual-weighted temperature step

    // 5.461 (K3): how the Newton step of `mode implicit` gets its matrix.
    // Empty (never declared, the default) or `fd` = the 5.426 path every existing
    // case runs, bit for bit: the node energy residual is differenced by finite
    // differences, ONE EXTRA FULL NETWORK PRESSURE SOLVE per free temperature
    // unknown per Newton step. `analytic` assembles the same matrix in closed form. It is legal
    // because, on a single-phase network whose rows do not re-price their state at
    // the temperature the march reached, the segment pressure profile the march
    // walked is a function of the pressure field ONLY: it is already in hand once
    // the pressure solve is done, and `steadyThermalAdvance` is AFFINE in the
    // stream temperature (the wall term is `Tw + (T-Tw)*exp(-U ds/(mdot cp))`, the
    // constant-Joule-Thomson term is a pure additive step, a controlled heat
    // exchanger is a constant, an unclamped setpoint card is `T*exp-term + const`).
    // So each row's outlet temperature is `a_k * T_inletNode + b_k` with
    // a_k = product of the per-segment exp factors, and one walk of the profile at
    // three inlet temperatures yields the whole row derivative at ZERO hydraulic
    // cost. The matrix is then read off the 5.400 mixing rule analytically.
    //
    // Refused, loudly, rather than silently degraded to a wrong slope: a
    // black-oil network (the row law this walk prices is the single-phase march),
    // a live-flash fluid or any row declaring `temperatureFeedback` (both make the
    // PROFILE a function of temperature, so the frozen profile is not the one a
    // perturbed inlet temperature would walk), any row asking for an EOS-derived
    // Joule-Thomson (the coefficient reads (T,p) -> the segment map is no longer
    // affine), and a row whose three-point probe shows the march is not affine
    // within tolerance (a setpoint card crossing its capacity clamp does exactly
    // that). The residual is still the untouched `energy()`, so the FIXED POINT is
    // whatever the mixing rule says it is; the analytic matrix only chooses the
    // step, and `jacobianAudit` proves element-for-element how far it is from the
    // finite-difference one it replaces.
    std::string jacobian = "";
    bool jacobianAudit = false;  // build both matrices at every step and report
                                 // the elementwise difference (costs the FD solve it
                                 // is measuring, so it is a checker switch only)
};

/// 5.476 (OLGA-keys / SINGLEOPTIONS): the simulation-level pressure guard.
/// Case-level `singleOptions { minPressure; maxPressure; }` (Pa, at least one
/// bound). The steady and transient kernels refuse loudly when a solved node
/// pressure lies outside the declared interval; the guard is inert (every
/// existing trace byte-identical) when the block is absent. It is NOT the
/// steadyNetworkApp optimization constraint `minPressure`/`maxPressure` that
/// rides a `nodeConstraint` row -- this one is a global solve guard.
struct PressureGuard
{
    bool on = false;
    bool hasMin = false;
    bool hasMax = false;
    double minPressure = 0; // Pa
    double maxPressure = 0; // Pa
};

/// 5.477 (HX2P): a two-pass (tube/shell) heat exchanger across two pipes.
/// Case-level `hxTwoPass { hotPipe; coldPipe; ua|effectiveness; arrangement; }`.
/// The duty is the declared effectiveness-NTU law
///   Q = eps * C_min * (T_hot,in - T_cold,in),   C = mdot * c_p,
/// booked on the two streams' outlets: on the steady pvt thermal march (at the
/// last segment, m c_p dT = +-Q, with the stream inlets supplied by the node
/// field under thermalCoupling{}) and on the transient J4 node energy equation
/// (implicit coupling between the two downstream nodes, reading the upstream
/// node temperatures). Zero UA / zero effectiveness / a dead side carries no
/// duty and leaves both fields bit for bit.
struct HxTwoPassSpec
{
    bool declared = false;
    std::string hotPipeName, coldPipeName;
    int hotPipe = -1, coldPipe = -1;   // resolved pipe indices
    bool hasUa = false, hasEffectiveness = false;
    double ua = 0.0;                   // W/K, >= 0 (0 = decoupled)
    double effectiveness = 0.0;        // 0..1, declared NTU effectiveness
    int arrangement = 0;               // 0 = counterflow, 1 = parallel
};

class OneDNetwork
{
public:
    std::vector<std::string> nodeNames;
    std::vector<double> nodePressureFixed; // NaN for unknown (free) nodes
    std::vector<double> nodeExternalRate;  // m3/s injected at the node
    // 5.400 (G6f): the thermal side of the same two vectors. NaN = the node's
    // temperature is an UNKNOWN the energy balance solves by mixing; a value =
    // a DIRICHLET datum (a heater, a manifold held at temperature, the feed).
    // Empty or all-NaN is the uncoupled case: nothing here is read unless
    // `thermalCoupling.on`, so every existing number is bit for bit.
    std::vector<double> nodeTemperatureFixed;
    // 5.460 (K2): the stream-composition side of the same family. NaN = the node's
    // gor / water cut are UNKNOWNs the arrival book solves by summing the phase surface
    // rates of every stream that reaches it; a value = a DIRICHLET datum (a wellstream
    // test, a separator outlet, the feed). Both are read ONLY under `streamTracking{}`,
    // and a node that declares neither falls back to the fluid's declared pair, which is
    // exactly what the case means today: one stream, one composition.
    std::vector<double> nodeGorFixed;
    std::vector<double> nodeWaterCutFixed;
    // 5.476 (OLGA-keys): the simulation-level pressure guard (SINGLEOPTIONS).
    PressureGuard pressureGuard;
    // 5.477 (HX2P): the two-pass heat exchanger across two pipes (inert unless
    // `hxTwoPass{}` is declared).
    HxTwoPassSpec hxTwoPass;
    // 5.400 (G6f): the pressure-temperature coupling control. Off by default.
    SteadyThermalCoupling thermalCoupling;
    // 5.460 (K2): off by default; see SteadyStreamTracking.
    SteadyStreamTracking streamTracking;
    // 5.507 (NETCOMP): off by default; see SteadyCompositionTracking. The
    // node feed datums live in `nodeCompositionFixed` (empty = undeclared),
    // sized alongside the node in addNode; the generator spec in
    // `compositionZoneEngine` is captured by the composition parser.
    SteadyCompositionTracking compositionTracking;
    CompositionZoneEngine compositionZoneEngine;
    std::vector<std::vector<double>> nodeCompositionFixed;
    // 5.525 (PVTZONE): static multi-fluid PVT zones loaded from separate PVT
    // dictionaries. Each declared zone names a `file` carrying a `fluid pvt`
    // block and the `pipes` priced with that file's own rho(p)/mu(p) table
    // (assigned to NetworkPipe::pvtZone, so effectivePvtFluid() picks it in
    // every hydraulic march and node balance). Absent the block, every field
    // is empty and every existing case is bit for bit unchanged.
    bool fluidZonesOn = false;
    std::vector<std::string> fluidZoneNames;   // declaration order
    // 5.699 (PVTZONECOMP): each zone keeps its own compositional base fluid and
    // generator spec so compositionTracking can mix across zones in one component
    // set and regenerate a row with ITS zone's engine instead of the base one.
    std::vector<PvtFluid> fluidZoneFluids;
    std::vector<CompositionZoneEngine> fluidZoneEngines;
    std::vector<std::string> pipeFluidZone;    // per pipe: zone name or ""
    /// 5.507 (NETCOMP): the compositional fluid THIS row is priced with. Identical to
    /// `pvtFluid` when the row carries no zone (the default on every case that has
    /// ever run), so every `solvePipeFlowPvt(pipe, net.pvtFluid, ...)` call site
    /// becomes a value-identical copy rather than a new code path. Only
    /// `solveSteadyNetworkCompositions` writes `NetworkPipe::pvtZone`.
    const PvtFluid& effectivePvtFluid(const NetworkPipe& pipe) const;
    /// 5.460 (K2): the black-oil fluid THIS row is priced with. Identical to
    /// `blackOil` on every case that has ever run (both overrides negative = unset), so
    /// the four `solvePipeFlowTwoPhase(pipe, net.blackOil, ...)` call sites become a
    /// value-identical copy rather than a new code path. Only
    /// `solveSteadyNetworkStreamProperties` writes the overrides; the parser never does,
    /// because the pair is an output of the flow field, not an input to the case.
    pvt::BlackOilFluid effectiveBlackOil(const NetworkPipe& pipe) const;
    SteadyPigging pigging; // steady flow assurance: one pig, one pipe; off by
                           // default
    NodeAnalyses analyses; // 5.284-5.289 opt-in; all off by default
    FluidProperties fluid;
    std::vector<NetworkPipe> pipes;
    // Increment 7: case-level tracer bookkeeping. `tracerCount` is 0 when the
    // case declares no tracers{} block, and every pipe's tracerConc is sized
    // to it. The names map a pipe's tracerInjection{} onto the vector slots.
    int tracerCount = 0;
    std::vector<std::string> tracerNames;
    // when set, every pipe is solved as an isothermal black-oil two-phase
    // Beggs-Brill pipe and `sources` rates are stock-tank oil rates
    // (sm3/s); `fluid` is then unused
    bool hasBlackOil = false;
    pvt::BlackOilFluid blackOil;
    // tabulated-property single-phase mode (ignored when hasBlackOil is
    // set): `sources` rates are volumetric m3/s at the upstream end of
    // each pipe
    bool hasPvtFluid = false;
    PvtFluid pvtFluid;
    // D10/D7: an optional per-station surface-tension provider published by
    // the loader when a live-flash case declares sigmaFromP. The PVT march
    // consumes its own PvtFluid::surfaceTension directly; this hook is the
    // same WK callback exposed to the (separate) Beggs-Brill two-phase march
    // via solvePipeFlowTwoPhase. Empty on every existing case.
    std::function<double(double)> sigmaOfP;

    label addNode(const std::string& name);
    label nodeIndex(const std::string& name) const; // cfFatal if missing
    label addPipe(const NetworkPipe& pipe);         // cfFatal on bad nodes

    void setNodePressure(const std::string& node, double p)
    {
        nodePressureFixed[nodeIndex(node)] = p;
    }
    /// 5.645 (G1): pressure-dependent nodal source read off the PlungerGasLift
    /// point element (PGL). A table of injection pressure (Pa abs at the node)
    /// to injected rate (m3/s). Both grids strictly ascending; the parser gates
    /// s = dq/dp > 0 on every segment (an artificial batch/flat segment with
    /// s <= 0 is refused loud), and the Newton residual adds q(p) plus its
    /// diagonal Jacobian dq/dp. Empty on every existing case, bit-identical.
    struct PressureSource
    {
        label node = -1;
        std::vector<double> p;
        std::vector<double> q;
    };
    std::vector<PressureSource> pressureSources;
    double pressureSourceRate(const PressureSource& ps, double p, double* dqdp = nullptr) const;
    void setNodeRate(const std::string& node, double q)
    {
        nodeExternalRate[nodeIndex(node)] += q;
    }

    std::size_t nNodes() const { return nodeNames.size(); }
};

struct SteadyControls
{
    int maxIter = 100;
    double tol = 1e-9;   // relative to total injected rate
    double relax = 1.0;  // Newton damping
    // 5.400 (G6f): a starting pressure field for the Newton, indexed by node
    // (a NaN entry, or an empty vector, is the mean of the fixed-pressure
    // nodes -- what every case has always started from). The coupled thermal
    // sweep hands the previous sweep's answer in, because the second sweep of
    // a thermal fixed point starts within a few pascal of where it will land
    // and re-climbing from the datum would price a full Newton per sweep.
    std::vector<double> pressureSeed;
    // 5.674 (K2) / 5.711 (K2 default): row-sparse Newton is now the DEFAULT
    // linear path (same assembly, equilibration and partial pivoting as the
    // dense solver, O(nnz) assembly instead of O(N^2)); `sparseNewton false`
    // opts back into the textbook dense path. The ledger line is printed only
    // when the case explicitly declared `sparseNewton`, so a case that does not
    // mention the key stays byte-identical to every previous release.
    bool sparseNewton = true;
    bool sparseNewtonDeclared = false;
};

/// The published laminar-turbulent transition locus of a yielded pipe. Wilson &
/// Thomas (Can. J. Chem. Eng. 84:520, 2006) show that for a Bingham plastic the
/// condition at transition depends on the Hedstrom number alone,
///     He = tau_0 d^2 rho / mu^2,      Re_B = rho |v| d / mu,
/// with Re_B,t = 2100 at low He, 80 He^0.40 in the mid band (their Trel form is
/// 80 He^-0.10) and 25 He^0.5 above He = 1e5, where
///     Trel = V / (tau_0/rho)^0.5 = Re_B / He^0.5
/// is an identity, not a correlation. `band` is which of the three printed
/// ranges the pipe's He falls in (0: He <= 1700, 1: <= 1e5, 2: above), and stays
/// -1 for any pipe whose law is not Bingham's -- a Herschel-Bulkley pipe
/// declares no plastic viscosity, so neither He nor Re_B is a statement about
/// it. `dpAtTransition` is what makes the locus usable: it is the drop the
/// pipe's OWN laminar wall law (5.46/5.47) asks for at the locus rate, i.e. how
/// far the injection end has to move before the laminar statement stops being
/// the one that applies. The locus numbers themselves are not a charge; past
/// Re_B,t a smooth Bingham pipe is priced by the Wilson-Thomas turbulent
/// closure (5.83), and dpAtTransition stays laminar because it is read AT the
/// locus, not past it.
struct YieldedTransition
{
    int band = -1;
    double hedstrom = 0;            // He
    double rePlastic = 0;           // Re_B at the solved rate
    double reTransition = 0;        // Re_B,t(He)
    double rateAtTransition = 0;    // m3/s corresponding to Re_B,t
    double dpAtTransition = 0;      // Pa the wall law asks at that rate
    double relTransitionSpeed = 0;  // Trel = V_t / (tau_0/rho)^0.5
    bool pastLaminarLimit = false;  // the solved rate is past the locus
};

/// The dynamometer card of one rod pump, as the steady network reads it (see
/// RodPump.h for the four statements behind every number). `state` is -1 on
/// every row that is not a pump; 0 full card, 1 no fluid load across the
/// plunger, 2 the load stretches the string past the whole stroke. Loads are
/// newtons of rod force at the pump's depth, `maxLoad`/`minLoad` at the
/// polished rod and `downholeMaxLoad`/`downholeMinLoad` at the plunger, so the
/// two pairs differ by exactly the buoyed string weight. Travels are metres of
/// polished-rod stroke: `stretch` is what the fluid load costs and
/// `effectiveStroke` is what the plunger actually travels, the parallelogram's
/// width being `stroke - stretch` and its height exactly `fluidLoad`. The rate
/// is barrel volume at the intake conditions and the power is the card's area
/// per second, so `workPerCycle == fluidLoad * effectiveStroke` and
/// `hydraulicPower == dpPump * displacement` are both restatements of the same
/// parallelogram, not a second law.
struct RodPumpReadout
{
    int state = -1;
    double plungerArea = 0;      // A_p, m2
    double rodArea = 0;          // A_r, m2
    double rodWeightInAir = 0;   // N
    double buoyancy = 0;         // N
    double rodWeightInFluid = 0; // N
    double fluidLoad = 0;        // Fo, N
    double fluidLoadMax = 0;     // rho g L A_p, N
    double upthrust = 0;         // fluidLoadMax - fluidLoad, N (signed)
    double maxLoad = 0;          // W_max at the polished rod, N
    double minLoad = 0;          // W_min, N
    double downholeMaxLoad = 0;  // N
    double downholeMinLoad = 0;  // N
    double counterbalance = 0;   // (W_max + W_min)/2, N
    double stretch = 0;          // delta_f, m
    double stroke = 0;           // S, m
    double effectiveStroke = 0;  // S_eff, m
    double efficiency = 0;       // S_eff / S
    double displacement = 0;     // A_p S_eff N, m3/s
    double massRate = 0;         // rho * displacement, kg/s
    double workPerCycle = 0;     // Fo S_eff, J
    double hydraulicPower = 0;   // work per cycle x strokes per second, W
};

/// 5.158 (P18): one terrain dip's slug-start readout (see slugReadoutOf).
struct SlugDipReadout
{
    double s = 0;           // m, arc position of the dip
    double volume = 0;      // m3, liquid pooled on the uphill run
    double criterion = 0;   // volume / (A * uphill length), a level fraction
    int regime = -1;        // march regime at the upstream run's midpoint
    bool regimeOk = false;  // the upstream run is segregated
    bool slugStart = false; // regimeOk and criterion >= the fill threshold
};

struct SlugReadout
{
    std::string pipeName;
    double fillThreshold = 1.0;
    std::vector<SlugDipReadout> dips; // in arc order
};

/// 5.159 (P22): the erosion / hydrate / corrosion readout of one pipe (see
/// riskReadoutOf). Each `*On` says that section has a line to print; the
/// seg/p/T numbers are read at the WORST march segment of that section.
struct RiskReadout
{
    std::string pipeName;
    bool erosionOn = false;
    int erosionSeg = -1;
    double erosionVm = 0;     // m/s at the worst segment
    double erosionVelim = 0;  // API RP 14E Ve, m/s
    double erosionRatio = 0;  // vm / Ve
    int erosionOverCount = 0; // segments with ratio > 1
    bool hydrateOn = false;
    int hydrateSeg = -1;
    double hydrateP = 0;      // Pa at the worst segment
    double hydrateT = 0;      // K at the worst segment
    double hydrateTeq = 0;    // K, dissociation temperature at hydrateP
    double hydrateSubcool = 0; // Teq - T, K (negative = no risk)
    int hydrateGrade = 0;     // 0 NONE, 1 LOW, 2 MEDIUM, 3 HIGH
    bool corrosionOn = false;
    double co2Partial = 0;    // Pa at the highest march pressure
    double h2sPartial = 0;    // Pa
    int co2Band = 0;          // 0 LOW, 1 MEDIUM, 2 HIGH
    bool sour = false;        // H2S partial pressure >= 0.5 psia (3447 Pa)
};

/// 5.330: the SCALE_DEPOSIT profile of one pipe (see scaleProfileReadoutOf).
/// One row per march segment: x is the segment centre arc position, p the
/// march pressure, Omega = IAP / Ksp(p) the declared saturation ratio, delta
/// the equilibrium layer thickness deltaMax * clamp(Omega - 1, 0, 1), and the
/// two deposit columns the same mass per unit length, kg/m * 1000 (gm/m) and
/// kg/m * 0.3048 / 0.45359237 (lb/ft), both factors exact by definition.
/// `worstSeg` is the largest delta (ties to the earliest segment), `totalMass`
/// the integral of kg/m over the bore. Empty result on every undeclared pipe.
struct ScaleProfileReadout
{
    std::string pipeName;
    bool on = false;
    std::vector<double> x;       // m, segment centre along the declared arc
    std::vector<double> p;       // Pa, march segment pressure
    std::vector<double> omega;   // IAP / Ksp(p)
    std::vector<double> delta;   // m, equilibrium deposit thickness
    std::vector<double> gmPerM;  // g/m, deposit mass per unit length
    std::vector<double> lbPerFt; // lb/ft, the same mass
    int worstSeg = -1;
    double totalMass = 0;        // kg, sum(kg/m * ds)
};

/// The steady flow-assurance WAX profile of one pipe (see waxReadoutOf).
/// One row per march segment: x is the segment inlet arc position, T the
/// temperature the readout priced the drive on (the march's own segment
/// temperature on a thermal pipe, else the linear inlet-outlet interpolation),
/// f = clamp((WAT - T)/(WAT - floorK), 0, 1) the deposition fraction, delta
/// the equilibrium layer deltaMax * f, and kgPerM the plated-annulus mass
/// waxDensity * pi * delta * (D - delta). `deltaAvg` is the mean layer the
/// pipe-level equivalent bore D - 2 * deltaAvg is built from (reported
/// always; it charges the hydraulics only when waxFeedback is on).
/// `effectiveBore` is the bore this layer implies. Empty result on every
/// undeclared pipe.
struct WaxProfileReadout
{
    std::string pipeName;
    bool on = false;
    std::vector<double> x;      // m, segment inlet along the bore
    std::vector<double> t;      // K, temperature the drive was priced on
    std::vector<double> f;      // deposition fraction [0, 1]
    std::vector<double> delta;  // m, equilibrium layer thickness
    std::vector<double> kgPerM; // kg/m, deposit mass per unit bore length
    int worstSeg = -1;
    double totalMass = 0;       // kg, sum(kg/m * ds)
    double deltaAvg = 0;        // m, mean layer (the feedback's bore charge)
    double effectiveBore = 0;   // m, the bore this layer implies
};

/// The steady flow-assurance SAND equilibrium bed of one pipe (see
/// sandReadoutOf). One row per march segment: x the segment inlet arc
/// position, u the march's in-situ mixture velocity there, h the bed height
/// solving A_free(h) = Q_segment / vc on the circular segment (0 where u is
/// at or above the critical velocity), and area the bed cross-section. The
/// bed always charges the hydraulics through the pipe-level equivalent bore
/// `effectiveBore` = sqrt(4 * mean(A_free) / pi); `sandMassRate` is the
/// declared sandFraction times the pipe's mass rate (0 when undeclared).
/// Empty result on every undeclared pipe.
struct SandProfileReadout
{
    std::string pipeName;
    bool on = false;
    std::vector<double> x;    // m, segment inlet along the bore
    std::vector<double> u;    // m/s, in-situ mixture velocity
    std::vector<double> h;    // m, equilibrium bed height
    std::vector<double> area; // m2, bed cross-section
    int worstSeg = -1;
    double freeAreaAvg = 0;   // m2, mean free-channel area
    double effectiveBore = 0; // m, the bore this bed implies
    double pricedBore = 0;    // m, the bore the march priced this bed on
    double sandMassRate = 0;  // kg/s, sandFraction * |massRate|
};



struct PipeFlowResult
{
    std::string name;
    double dpTotal = 0;     // p(from) - p(to), Pa
    double dpFriction = 0;  // dpTotal - rho*g*dz (equipment included; the
                            // pipe friction alone is dpFriction - dpValve
                            // - dpPump)
    double dpValve = 0;     // valve loss, K rho |v| v / 2 (opposes the flow)
    double dpPump = 0;      // pump contribution, -rho*g*H(q): negative when
                            // the pump adds head in the from -> to direction
    double dpPig = 0;       // the pig's series drop, Pa (>= 0, opposes the
                            // flow; 0 on every pipe without one, so the
                            // friction + pig + static head account still
                            // closes on dpTotal)
    double pigUpstreamDensity = 0; // kg/m3, the mixture density the stuck
                            // pig's gap was priced on (0 on every other row)
    double dpDevice = 0;    // Pa, the user device's net series resistance
                            // (dpDrop - dpRise, negative when the machine
                            // lifts; 0 on every pipe without one, so the
                            // friction + pig + device account closes on dp)
    double deviceShaftPower = 0;   // W as the plug-in reported it (0 else)
    double deviceTemperatureRise = 0; // K as the plug-in reported it (0 else)
    double velocity = 0;    // m/s, signed from -> to
    double flowRate = 0;    // m3/s
    double reynolds = 0;
    double frictionFactor = 0;
    double conductance = 0; // dQ/d(dpTotal), s
    // True when that conductance is the laminar floor substituted for a
    // degenerate quotient (a dead Bingham branch, a stalled element): it is a
    // place-holder that keeps a row invertible, NOT a derivative. The network
    // Jacobian counts a real slope from a pinned neighbour, and keeps only the
    // first fabricated one per row so a flat row still gets a finite step.
    bool conductanceFabricated = false;
    // 5.464 (D2): audit slots for the two-arm conductance comparison. The FD
    // whole-row probe and the decoupled analytic-device / FD-friction leg are
    // both priced on the solved point; probeMarches counts equipmentFlow
    // evaluations, floorHits counts nonsingular-floor substitutions on this row.
    double conductanceFd = 0;     // whole-row FD probe conductance (audit)
    double conductanceAnalytic = 0; // decoupled leg conductance (audit)
    int probeMarches = 0;
    int floorHits = 0;
    double frSlopeDbg = 0;
    double devResDbg = 0;
    YieldedTransition transition; // the locus, for a Bingham pipe only
    RodPumpReadout card;          // the dynamometer card, for a rod pump only
    double holdup = 0;      // two-phase: outlet liquid volume fraction
    int regime = -1;        // two-phase: Beggs-Brill regime of the last
                            // segment (0 segregated, 1 transition,
                            // 2 intermittent, 3 distributed; -1 single-phase)
    // 5.85 (D4 increment 1): the flow-pattern dispatch surface read out at
    // the outlet segment -- its own regime, no-slip liquid content, Froude
    // number and the four L boundaries that selected its holdup. `regime`
    // above stays the along-pipe envelope (regimeMax); these describe the
    // last segment alone, so the map is readable where the march ended.
    int regimeOutlet = -1;
    // 5.88 (D4 increment 2): what the map said at the outlet segment. Equal to
    // regimeOutlet unless pipe.flowPattern overrode it, in which case the pair
    // is the override's footprint on the report: `regimeOutlet` is what was
    // priced, this is what the correlation would have picked on its own.
    int regimeFromMapOutlet = -1;
    // PIPESIM-style orthogonal map axis, read out only when the pipe declared
    // one: -1 / 0 = Beggs-Brill map, 1 = Taitel-Dukler. `mapRegimeOutlet` is
    // that map's untranslated verdict (TD's wavy / annular-mist survive),
    // while regimeFromMapOutlet stays in the Beggs-Brill regime set every
    // existing report and checker already understands.
    int flowPatternMap = -1;
    int mapRegimeOutlet = -1;
    double lambdaOutlet = 0;
    double nfrOutlet = 0;
    double patternL1 = 0, patternL2 = 0, patternL3 = 0, patternL4 = 0;
    double massRate = 0;    // two-phase: kg/s, invariant along the pipe
    // 5.144 (G6): outlet temperature (K) of a marched pipe (black-oil or
    // pvt-table) whose thermal physics was declared; 0 on every undeclared
    // or constant-property path, where the march is isothermal.
    double temperature = 0;
    // 5.89 (D1 increment 3): the gas-lift valve's own statement, on a valve
    // pipe only (disposition -1 everywhere else). `flowRate` is the volume rate
    // at the UPSTREAM (injection-side) density the nozzle was priced on, and
    // `massRate` is Cd times the isentropic flux, so massRate/flowRate is that
    // density by construction. `valveDisposition` separates the two ways a
    // valve can pass nothing: below its closing pressure it is shut, between
    // the closing and opening pressures it is in the spread and the steady
    // solve has no basis to pick, so it is priced shut and says so.
    int valveDisposition = -1; // 0 closed, 1 open, 2 in the spread band
    double valveOpeningPressure = 0; // Pvo at the solved tubing pressure, Pa abs
    double valveClosingPressure = 0; // Pvc, Pa abs
    double valveSpread = 0;    // Pvo - Pvc, Pa; negative once the tubing alone
                               // holds the port off its seat
    double valveProductionEffect = 0; // R/(1-R) Pt: how far the tubing has
                                      // pulled Pvo down from its test-rack value
    double valveTestRackOpening = 0; // the same valve's Pvo at 1 atm tubing side
    bool valveChoked = false;        // sonic at the port: downstream is unheard
    bool choked = false;    // two-phase: the march hit the pressure floor at
                            // the imposed end pressures
    // D10/D7: station-by-station live-flash state, populated only when the
    // pipe ran with a true-flash PvtFluid. sigmaOutlet is the WK surface
    // tension at the outlet station (0 on every other path).
    std::vector<PvtFlashStation> pvtFlashStations;
    double sigmaOutlet = 0;
    // 5.156 (P10): the compressor readout on a pvt-table pipe carrying a
    // pressureRatio. Ratio 1 and zeros on every other path, so no existing
    // line gains a token. `compressorBoost` is the absolute pressure the
    // machine adds at its `from` end, pFrom (PR - 1); `compressorPower` is
    // the shaft power m H / eta at the curve's ratio and the march's own
    // mass rate; `compressorTemperatureOut` is the passive discharge
    // temperature T1 PR^((k-1)/(k eta)).
    double compressorRatio = 1;
    double compressorBoost = 0;
    double compressorPower = 0;
    double compressorTemperatureOut = 0;
    // 5.158 / 5.159: the final march's per-segment profile, copied from the
    // black-oil march's readout vectors (empty on every single-phase / pvt /
    // constant-property path). The slug and risk reports read these; nothing
    // that prices a hydraulic number does.
    std::vector<double> marchSegPressure;
    std::vector<double> marchSegHoldup;
    std::vector<double> marchSegLambda;
    std::vector<double> marchSegVm;
    std::vector<double> marchSegRhoM;
    std::vector<int> marchSegRegime;
    std::vector<double> marchSegTemperature;
    // 5.459 (K1): on a black-oil row that prices its state at the temperature the march
    // reached, the rho_L / mu_L / Rs / Bo it actually used at each segment inlet. Empty
    // on every other path (a passive thermal march, a live flash, a constant-property
    // line), so no existing report or anchor sees them.
    std::vector<double> marchSegRhoL, marchSegMuL, marchSegRs, marchSegBo;
    // 5.188 (G6b): the per-segment ABSOLUTE position of the march, filled only
    // on a thermal pipe: x in metres from the pipe inlet, one entry per
    // point (the N segment inlets plus the outlet), so a report can print
    // "p and T at this distance" without re-deriving ds.
    std::vector<double> marchSegX;
    double marchThermalU = 0;   // W/(m K) the march actually priced
    double marchOutletPressure = 0; // Pa, the march's own exit pressure
    // 5.189: the Joule-Thomson coefficient the march used at its INLET state
    // and where it came from (0 = the declared constant, 1 = pengRobinson
    // state difference, 2 = SRK's analytic dZ/dT). 0.0 / 0 on every pipe
    // without thermal physics.
    double dpPcp = 0;           // Pa, the PCP's own contribution (5.191)
    double dpJet = 0;           // Pa, the jet pump's own rise (5.192)
    double dpEsp = 0;           // Pa, the ESP rise rho_mix g H(q) (5.463 D1)
    double dpTableMachine = 0;  // Pa, 5.645 G1 MAP/PGL table lift (negative = lift)
    double jetFlowRatio = 0;    // r = q_s/q_n the row settled on (5.192)
    int jetState = -1;          // -1 none, 0 PUMPING, 1 NO-SUCTION, 2 FREE-JET
    // 5.231 (H3): the separator row's own statement -- the same numbers the
    // Separator.h point element reports, priced at the stage pressure the
    // network solved (the inlet node), so the twin case against the
    // chflow-separator app is a comparison of one allocation function called
    // at two pressures rather than of two models. -1 on every other row.
    int separatorState = -1;    // -1 not a separator row, 0 solved
    double sepStagePressure = 0;    // Pa, the inlet node pressure it flashed at
    double sepOutletPressure = 0;   // Pa, both outlets: stage - dP
    double sepRs = 0;               // sm3/sm3, solution GOR of the outlet liquid
    double sepBo = 1;               // rm3/sm3 at stage p,T
    double sepBg = 1;               // rm3/sm3 at stage p,T
    double sepGasLiberated = 0;     // sm3/sm3 free gas at standard conditions
    double sepFeedMassRate = 0;     // kg/s in
    double sepLiquidMassRate = 0;   // kg/s the liquid outlet carries
    double sepGasMassRate = 0;      // kg/s liberated + entrained
    double sepEntrainedMassRate = 0; // kg/s (1-eff) carried by the gas
    double sepClosure = 0;          // kg/s liquid + gas - feed (0 by design)
    double sepLiquidRate = 0;       // sm3/s the liquid edge books
    double sepGasEdgeRate = 0;      // sm3/s the gas edge books (entrainment,
                                    // stock-tank liquid basis)
    double sepGasStdRate = 0;       // sm3/s liberated gas at standard
                                    // conditions (reported, not node-booked)
    // 5.234 (H3): the QMOM march's own statement on a pipe that declared
    // qmom{}. The moments are the population AT THE OUTLET (after all 24
    // segments advanced), d32 = M3/M2 there, and muBase/muEff are the clean
    // table viscosity and the Brinkman viscosity the LAST segment priced its
    // gradient with. -1 / zeros on every undeclared pipe.
    int qmomState = -1;       // -1 undeclared, 0 marched
    double qmomM0 = 0, qmomM1 = 0, qmomM2 = 0, qmomM3 = 0;
    double qmomD32 = 0;       // m, outlet M3/M2
    double qmomMuBase = 0;    // Pa.s, the march's mu before Brinkman
    double qmomMuEff = 0;     // Pa.s, the mu the segment charged
    double marchJouleThomson = 0;
    int marchJtMode = 0;
    /// 5.194 (G6d): did the march price properties at its own T, and at what
    /// entry state did it book the mass rate? Both are zero / false on every
    /// pipe without the switch, so no existing readout moves.
    bool marchTemperatureFeedback = false;
    double marchEntryDensity = 0; // kg/m3 at (pUp, T_in)
    double marchMassRate = 0;     // kg/s, the march's conserved quantity
    // 5.400 (G6f): the temperature the march actually ENTERED at. 0 on every
    // uncoupled case (where it would duplicate the single stream datum); a
    // coupled case sets it from the node field, and it is the number the
    // entry density, the wall relaxation and the EOS coefficient were priced
    // at -- so the node energy balance a checker closes reads the same state
    // the pipe did.
    double marchInletTemperature = 0;
};

struct SteadyNetworkResult
{
    std::vector<double> nodePressure;
    std::vector<PipeFlowResult> pipeFlows;
    int iterations = 0;
    double residual = 0;      // max |node residual| in m3/s
    double relativeResidual = 0;
    bool converged = false;
    // 5.400 (G6f): the coupled thermal state. Empty / zeros on every uncoupled
    // case, so an existing caller cannot observe these fields.
    std::vector<double> nodeTemperature; // K, one per node (fixed nodes echo
                                        // their datum; a free node that
                                        // received no flow keeps the seed)
    int thermalSweeps = 0;    // pressure-temperature sweeps run
    double thermalMove = 0;   // K, biggest node move in the LAST sweep
    bool thermalConverged = false;
    std::vector<double> pipeInletTemperature; // K, the end temperature a
                                             // coupled sweep priced the march
                                             // at, indexed like pipeFlows
    // 5.400 (G6f): the pipe's marched outlet temperature, published on a
    // coupled sweep (the same number `temperature` carries when the pipe
    // carries thermal physics; on a bare pipe it is the inlet, so the node
    // balance a checker closes has both ends of every stream in one place).
    std::vector<double> pipeOutletTemperature;
    // 5.674 (K2): which linear solver the pressure Newton ran and how many
    // nonzeros its Jacobian carried at the final evaluate ("dense" / "sparse").
    std::string newtonSolver = "dense";
    std::size_t jacobianNnz = 0;
};

/// 5.424 (T27): the steady stream-property (tracer) transport pass.
///
/// `tracers{}` + per-pipe `tracerInjection{}` have long been DECLARED on the steady
/// network and even panel-wired (5.403), but the steady solver "reads none of it"
/// (Network.h) -- only the transient march advected tracers. This closes the gap:
/// given the CONVERGED flow field, propagate every labelled stream downstream and
/// mix it flow-weighted at each junction, the exact steady analogue of the transient
/// node-mixing rule (transient.cpp), with a Picard sweep over the upwind map so a
/// network with a recirculation loop still settles to one single-valued field.
///
/// A pipe carries one concentration along its length (well-mixed, no reaction, no
/// accumulation in steady state): its own `tracerInjection` value when it declares
/// one -- that is the labelled slug entering at its from-end -- otherwise the
/// concentration of the node it draws from (upwind in the solved flow direction).
/// A free node's concentration is the inflow-rate-weighted mean of every stream
/// arriving at it; a fixed-pressure node is an outflow boundary and reads NaN. A
/// source node with no arriving pipe is the baseline fluid and reads 0 (nothing has
/// been labelled there). It is a POST-SOLVE readout: it reads pressures and flows
/// and writes none, so a case that declares no tracers runs the identical Newton.
struct SteadyTracerField
{
    std::vector<std::vector<double>> nodeTracer; // [node][slot], NaN at a boundary node
    std::vector<std::vector<double>> pipeTracer; // [pipe][slot], the carried stream
    int sweeps = 0;
    double move = 0;      // worst relative node move in the last sweep
    bool converged = false;
};

/// Propagate the labelled streams over a converged steady solution. Empty field /
/// converged=true with sweeps=0 when the case declares no tracers (the every-case
/// path -- nothing to track). `res.pipeFlows` supplies the signed rate per pipe.
SteadyTracerField steadyTracerTransport(const OneDNetwork& net,
                                        const SteadyNetworkResult& res);

/// The steady flow-assurance fixed point: the hydraulic result of the last
/// outer iteration, the per-pipe wax/sand readouts priced on it, and the
/// bookkeeping of the iteration itself. `iterations` counts the network
/// solves (1 = nothing fed back, the plain solve), `maxMove` is the largest
/// relative move of the last pass (|delta delta| / deltaMax for a wax
/// feedback layer, |delta bore| / D for a sand bed), and `tolerance` is the
/// stop gate. Empty readout vectors on every pipe that declared nothing.
struct SteadyFlowAssuranceReport
{
    SteadyNetworkResult hydraulic;
    std::vector<WaxProfileReadout> wax;   // one per pipe, on = declared
    std::vector<SandProfileReadout> sand; // one per pipe, on = declared
    int iterations = 0;
    double maxMove = 0;
    double tolerance = 1e-6;
    bool converged = false;
};

/// 5.460 (K2): the stream-property fixed point. `iterations` counts the NETWORK solves
/// (1 = the plain solve, nothing fed back), `maxMove` is the worst relative change of a
/// row's repriced gor / water cut in the last pass, `repriced` says whether any row ended
/// up priced at something other than the case's declared pair (it is a fact about the
/// topology: a single-source line has nothing to mix, and claiming it moved would be a
/// lie), and `perPipe*` are the values each row was actually solved with -- the numbers a
/// checker needs in order to re-derive the whole transport from the reported flows alone.
struct SteadyStreamPropertyReport
{
    SteadyNetworkResult hydraulic;
    int iterations = 0;
    double maxMove = 0;
    double tolerance = 0;
    bool converged = false;
    bool repriced = false;
    std::vector<double> perPipeGor;      // [pipe], Sm3/Sm3
    std::vector<double> perPipeWaterCut; // [pipe], fraction
    std::vector<double> perPipeLiquidRate;
    std::vector<double> nodeGor;         // [node], NaN where nothing arrives
    std::vector<double> nodeWaterCut;    // [node], NaN where nothing arrives
};

/// 5.507 (NETCOMP): the multicomponent composition fixed point's report. Arrays
/// are indexed like the network's node / pipe vectors; mole fractions follow the
/// base mixture's component order (`componentNames`).
struct SteadyCompositionReport
{
    SteadyNetworkResult hydraulic;
    int iterations = 0;
    double maxMove = 0;          // mole fraction, biggest row move in the last pass
    double tolerance = 0;
    bool converged = false;
    bool repriced = false;       // any row priced with a composition of its own
    std::vector<std::string> componentNames;
    std::vector<std::vector<double>> pipeMole;      // [pipe][comp], priced with
    std::vector<std::vector<double>> nodeMole;      // [node][comp], left with
    std::vector<std::vector<char>> nodeIsFeed;      // [node] 1 = declared datum
    std::vector<std::string> pipeUpstream;          // [pipe] upstream node name
    std::vector<double> pipeMolarRate;              // [pipe] Ndot, mol/s
    std::vector<double> pipeEntryDensity;           // [pipe] rho(p_up), kg/m3
    std::vector<double> pipeMolarMass;              // [pipe] M, kg/mol
    std::vector<char> pipeZoned;                    // [pipe] 1 = own fluid table
    std::vector<std::vector<double>> pipeZoneP;     // [pipe] zone table grid, Pa
    std::vector<std::vector<double>> pipeZoneRho;   // [pipe] zone table rho, kg/m3
    std::vector<std::vector<double>> pipeZoneMu;    // [pipe] zone table mu, Pa s
};

/// Churchill (1977) explicit all-regime friction factor. Re must be > 0;
/// returns the laminar limit 64/Re for Re -> 0.
double churchillFriction(double reynolds, double relativeRoughness);

/// The friction drop (Pa, positive) the declared wall law resists at a rate
/// magnitude |q|: Newtonian or power-law through Churchill on the
/// Metzner-Reed number, a yielded pipe through its own laminar wall stress, or
/// -- for a smooth Bingham plastic strictly past its locus -- the Wilson-Thomas
/// turbulent closure (5.83). Declared here because the transient momentum row
/// and the steady pipe loss are two callers of one law; a rheology read
/// differently in the two kernels would be a third set of assertions nobody
/// could reconcile.
double pipeFrictionPa(const NetworkPipe& pipe, const FluidProperties& fluid,
                      double q);

/// The transition locus of one yielded pipe at a rate magnitude |q| (see
/// YieldedTransition). The locus numbers are a report, not a charge; but a
/// smooth Bingham pipe strictly past Re_B,t is now priced by the Wilson-Thomas
/// turbulent closure (5.83) inside pipeFrictionPa, while dpAtTransition --
/// evaluated AT the locus -- stays on the laminar wall law.
YieldedTransition yieldedTransitionOf(const NetworkPipe& pipe,
                                      const FluidProperties& fluid, double q);

/// Signed flow through one pipe for a given total pressure difference
/// dp = p(from) - p(to). Q/dpTotal conductance via central differencing.
void solvePipeFlow(const NetworkPipe& pipe, const FluidProperties& fluid,
                   double dpTotal, PipeFlowResult& out);

/// Signed flow through one pipe for given absolute end pressures with
/// tabulated rho(p)/mu(p): the rate is solved by a bracketed secant on a
/// segment-wise march of the local energy balance (mass rate fixed by the
/// upstream density, so the fill expands as the pressure falls), and the
/// conductance comes from a one-sided probe into the live branch — the
/// static-head knee leaves a Q = 0 plateau, as in the two-phase law.
/// Flow always runs from the high-pressure end to the low-pressure end;
/// Q is signed from -> to.
bool solvePipeFlowPvt(const NetworkPipe& pipe, const PvtFluid& fluid,
                      double pFrom, double pTo, PipeFlowResult& out);

SteadyNetworkResult solveSteadyNetwork(const OneDNetwork& net,
                                       const SteadyControls& ctl);

/// 5.400 (G6f): the steady PRESSURE-TEMPERATURE solve. One call runs the
/// sweeps documented on `SteadyThermalCoupling` around `solveSteadyNetwork`,
/// handing each pipe the temperature of the node its flow enters and closing
/// a stream-weighted energy balance at every free node. The returned result is
/// the hydraulic state of the LAST sweep together with the node field that
/// sweep implies, so a checker can close the same balance from the printed
/// numbers without knowing how many sweeps it took.
///
/// A network whose fluid cannot price density or viscosity at temperature (a
/// single-temperature table, the isothermal black-oil layer, constant
/// properties) still gets the full node field -- the temperature PROPAGATES
/// and MIXES, it simply cannot move dp. `dpMoved` says which of the two the
/// case actually delivered, so the report never claims a coupling the fluid
/// model could not express.
struct SteadyThermalCoupledReport
{
    SteadyNetworkResult hydraulic;
    int sweeps = 0;
    double maxMoveK = 0;      // biggest node-temperature move of the last sweep
    bool converged = false;
    bool dpMoved = false;     // the last sweep's answer differs from the
                              // single-datum march's answer
    // 5.400: the twin the coupling was measured against -- the same network
    // solved with one stream temperature and no node field. Printed so a
    // checker can grade the size of the coupling from one run, and can prove
    // this twin is exactly what a case without the block solves to.
    std::vector<double> passiveNodePressure;
    std::vector<double> passivePipeFlow;
    std::vector<double> nodeTemperature;
    std::vector<int> nodeOrigin; // 0 datum, 1 mixed, 2 seed (no flow arrived)
    std::vector<double> pipeInlet;   // K, per pipe
    std::vector<double> pipeOutlet;  // K, per pipe
    std::vector<double> pipeMassRate;
    std::vector<double> pipeHeatCapacity;  // the value the balance used: the
                                           // pipe's own cp, or the block's
                                           // reference when the pipe has none // kg/s, per pipe, signed from -> to
    double referenceHeatCapacity = 0;
    int refusals = 0;
    // 5.426 (T28): which coupling produced this report, and how many outer
    // iterations it took. `picard` (the 5.400 default) counts sweeps; `implicit`
    // counts reduced-space Newton iterations. A checker grades that the implicit
    // path reaches the SAME coupled (p, T) fixed point with FEWER outer steps.
    std::string mode = "picard";
    int outerIterations = 0;

    // 5.461 (K3): the cost ledger of the matrix the Newton step used, plus the
    // numbers that prove the analytic block is the matrix the solution was walked
    // with and not a decoration. All zero / empty unless `thermalCoupling
    // { jacobian analytic }` (or `jacobianAudit`) is declared, so every existing
    // report line is untouched.
    std::string jacobianMode = "fd";
    int hydraulicSolves = 0;        // EVERY network pressure solve the implicit path ran
    int hydraulicSolvesForMatrix = 0; // the subset spent building the matrix
    int marchWalks = 0;             // thermal profile walks spent on the matrix
    int rowsWalked = 0;             // rows whose slope came from a walk
    int rowsExact = 0;              // rows with no thermal march: slope 1 by identity
    int rowsSkipped = 0;            // rows priced nothing this step (dead flow / pinned up)
    double elapsedMs = 0;           // wall clock of the whole implicit Newton phase
    double affineProbeMax = 0;      // worst |T(T0+h)+T(T0-h)-2T(T0)| over walked rows
    double walkReplayMax = 0;       // worst |walk(T0) - the marched outlet| over walked rows
    double auditMaxAbsDiff = 0;     // max |J_analytic - J_fd| elementwise
    double auditMaxAbsFd = 0;       // scale: max |J_fd|
    double auditRelDiff = 0;        // auditMaxAbsDiff / max(auditMaxAbsFd, 1)
    int auditEntries = 0;           // matrix entries compared
    std::vector<double> rowSlope;   // per pipe, a_k = dT_out/dT_inletNode
    std::vector<double> rowOffset;  // per pipe, b_k = T_out - a_k T_inletNode

    // 5.462 (L1): the monolithic steady (p, T) Newton. Pressure and temperature
    // unknowns are solved in ONE augmented dense system per step; the nested
    // whole-network pressure Newton count is 0 by construction.
    int pressureUnknowns = 0;
    int temperatureUnknowns = 0;
    int hydraulicEvaluations = 0;   // single-pass evaluateHydraulic calls
    int denseLinearSolves = 0;      // augmented dense solves per Newton step
    int nestedPressureNewtons = 0; // must stay 0: no inner pressure Newton
    double monoElapsedMs = 0;       // wall clock of the monolithic phase
    double ptProbeMax = 0;         // worst |Δr_h| under a T perturbation (J_pt probe)
    double monoAuditMaxAbsDiff = 0; // max |J_aug - J_fd| elementwise (cross + TT)
    double monoAuditMaxAbsFd = 0;  // scale: max |J_fd| (cross + TT)
    double monoPpSelfDiff = 0;      // max |J_pp - helper jpp| self-consistency
    double monoPpFdProbe = 0;       // pp block central-FD probe magnitude (reported)
    int monoAuditEntries = 0;      // augmented entries compared
    // §5.727 (SEPTH): which augmented block the monolithic step used.
    // "analytic": the certified 5.462/5.685 table domain (unchanged bit for bit).
    // "measured": extended domain (black oil / live flash / separator row /
    // EOS Joule-Thomson row) where J_pp is still the shared single-pass law and
    // the cross blocks are central differences of the same residual.
    std::string monolithicJacobian = "analytic";
    int monoMeasuredColumns = 0;    // columns measured over the last Newton step
};
SteadyThermalCoupledReport
solveSteadyNetworkCoupledThermal(const OneDNetwork& net,
                                 const SteadyControls& ctl);

/// 5.426 (T28): the fully-implicit steady pressure-temperature solve. A
/// reduced-space damped Newton on the node energy residual R_i(T) = sum_arriving
/// m cp T_out - T_i sum_arriving m cp -- the exact zero of the 5.400 mixing rule --
/// with the hydraulic pressure field solved implicitly inside every residual
/// evaluation (a Newton / Schur complement onto the temperature unknowns). It
/// converges quadratically to the SAME coupled state the Picard loop reaches,
/// without an under-relaxation ceiling, and reports fewer outer iterations.
/// `mode = implicit` dispatches here; `mode = picard` (every existing case) keeps
/// `solveSteadyNetworkCoupledThermal` bit for bit.
SteadyThermalCoupledReport
solveSteadyNetworkThermalImplicit(const OneDNetwork& net,
                                  const SteadyControls& ctl);

/// 5.462 (L1): the monolithic steady (p, T) solve. Unlike 5.461 (which keeps
/// the two-layer Schur: outer T-Newton, inner whole pressure Newton), this
/// closes the coupled fixed point on the combined unknown vector [p_free,
/// T_free]: one augmented dense system per Newton step solves the mass rows and
/// the energy rows together, and no inner pressure Newton is run. The energy
/// row's analytic block carries the mass-rate / heat-capacity repricing
/// derivatives the 5.461 matrix froze; the hydraulic rows' temperature
/// derivative is an asserted-and-probed zero in the certified analytic domain
/// (5.462/5.685: single-phase pvt table, no live flash, no separator row, no
/// EOS Joule-Thomson row). §5.727 (SEPTH): the extended domain (a black-oil
/// network, a live-flash fluid, a separator row, an EOS Joule-Thomson row) is
/// accepted on the measured cross-block path -- J_pp stays the shared
/// single-pass law `jpp` verbatim and J_pt / J_tp / J_tt are central
/// differences of the same combined residual, one column per unknown, reported
/// as `monolithicJacobian measured`. `mode = monolithic` dispatches here.
SteadyThermalCoupledReport
solveSteadyNetworkMonolithic(const OneDNetwork& net,
                             const SteadyControls& ctl);

/// Steady flow assurance: the wax/sand fixed point around the network solve,
/// the same outer-loop idiom as the coupled-thermal report above -- the
/// kernel solve is untouched. Each pass solves the network, re-reads every
/// declared pipe's equilibrium layer (wax with waxFeedback, sand always) off
/// the solved profile, and hands the reduced bore back to the next pass
/// through `NetworkPipe::boreOverride`. The loop stops when the largest
/// relative layer move of a pass falls under 1e-6 or 30 passes have run, and
/// reports the count and the final move. A pipe with wax declared but no
/// feedback, and the pig (which the row laws price inside every solve), do
/// not move the bore and cost no extra pass. The returned hydraulic result is
/// the state of the last pass, so the printed pipe lines, the layer profiles
/// and the pig's series drop all belong to one and the same solve.
SteadyFlowAssuranceReport
solveSteadyNetworkFlowAssurance(const OneDNetwork& net,
                                const SteadyControls& ctl);

/// 5.460 (K2): the stream-property fixed point over a black-oil network. Pass 1 IS
/// `solveSteadyNetwork(net, ctl)`, so a case that declares nothing runs the identical
/// Newton; on every later pass the phase surface rates each row carries are booked into
/// the node it flows to, the ratios are derived from the SUMS, and every row is re-priced
/// with the pair its own upstream node leaves with. As with the assurance loop above, the
/// returned hydraulic result is the state of the LAST pass, so the printed pipe lines, the
/// per-row composition and the node field all belong to one and the same solve - the
/// report never prints one state and claims another moved it.
///
/// Refused, loudly: `streamTracking{}` on a network that is not black oil (a single-phase
/// or tabulated row has no gas-oil ratio to carry, so the block would be read by nothing);
/// a pass budget below 1; a non-positive or above-1 tolerance-to-relaxation pair; and a
/// junction that conserves nothing because a row arriving with oil rate zero is asked to
/// contribute a ratio.
SteadyStreamPropertyReport
solveSteadyNetworkStreamProperties(const OneDNetwork& net,
                                   const SteadyControls& ctl);

/// 5.507 (NETCOMP): the multicomponent composition fixed point over a
/// compositional steady network. Pass 1 IS `solveSteadyNetwork(net, ctl)` on the
/// declared base fluid, so a case that declares nothing runs the identical Newton.
/// Every later pass books each row's MOLAR flow Ndot = |Q| rho(p_up)/M carrying its
/// mole-fraction vector into the node it flows to, mixes the component molar flows
/// there (a declared node composition is Dirichlet and wins; a `sources{}`
/// injection enters at the node's declared composition or the base composition),
/// hands every row the composition its own upstream node leaves with, regenerates
/// the row's PVT fluid from that composition (PR phase density + LBC viscosity on
/// the declared pressure grid, or a live-flash state), and re-solves. The returned
/// hydraulic result is the state of the LAST pass, so the printed pipe lines, the
/// per-row composition and the node field all belong to one and the same solve.
SteadyCompositionReport
solveSteadyNetworkCompositions(const OneDNetwork& net,
                               const SteadyControls& ctl);

/// §5.728 (CONSREP): the unified steady conservation ledger.
///
/// One report of the three budgets a converged steady network can state from
/// its own solved stream field, with one common row shape and one common
/// identity `residual = inflow + source - outflow`:
///   * mass    (kg/s): the conserved mass flux each pipe law books -- the
///             march's own mass rate where it publishes one (black oil,
///             machines), the entry-state density times the volumetric rate
///             the node balance carries on a tabulated / live-flash row, and
///             rho * Q on a constant-property line -- taken across the control
///             volume whose boundary is the fixed-pressure nodes and whose
///             interior is every free node with its declared injections
///             (a `sources{}` rate, a pressure-dependent PGL source; a
///             negative rate is booked as an outflow).
///   * species: one row per declared tracer, the flux `|Q| * c` of the 5.424
///             transport (a pipe's own declared `tracerInjection` label is a
///             source at its upstream end unless that end is a boundary), and
///             one row per composition component, the molar flux
///             `Ndot * x` of the 5.507 transport (a positive `sources{}`
///             injection enters at the node's declared feed composition or the
///             base mix, the same rule the composition book uses).
///   * energy  (W): only when the 5.400 thermal coupling ran. Boundary
///             enthalpy `m cp T` plus the sensible wall exchange
///             `m cp (T_out - T_in)` every pipe's march booked, read off the
///             coupled report's own mdot / cp / temperatures so the ledger is
///             the same state the node temperatures were mixed from.
///
/// `relative = |residual| / max(inflow + outflow + |source|, tiny)`. A nonzero
/// residual is a closure gap of the MODEL, measured rather than hidden: the
/// node balance on a compressible row is volumetric, so a PVT junction whose
/// arriving streams enter at different densities does not close in mass; and a
/// junction whose streams carry different c_p weights its mixing by each
/// stream's own c_p while the outgoing line prices one of them, so the
/// enthalpy flux does not close either. The report states both numbers.
///
/// Refused loudly, because each would silently bias the ledger: a fixed-
/// pressure node that also declares an external rate or a pressure source (the
/// node balance does not book either), a separator row (its two flashed
/// outlets are priced on one fluid), and a leak orifice (an unbooked sink).
struct SteadyConservationBalance
{
    double inflow = 0;
    double outflow = 0;
    double source = 0;
    double residual = 0;
    double relative = 0;
};

struct SteadyConservationSpeciesRow
{
    std::string name;   // "tracer:<name>" or "component:<name>"
    SteadyConservationBalance balance;
};

struct SteadyConservationReport
{
    int nodes = 0;
    int pipes = 0;
    int boundaryNodes = 0;   // fixed-pressure nodes
    SteadyConservationBalance mass;   // kg/s
    std::vector<SteadyConservationSpeciesRow> species;
    bool energyAvailable = false;
    SteadyConservationBalance energy; // W
};

/// Build the §5.728 ledger from a converged steady solution. `thermal` is the
/// coupled report when the 5.400 thermal coupling ran (null otherwise) and
/// `composition` the 5.507 report when composition tracking ran (null
/// otherwise); the tracer field is transported internally when the case
/// declares tracers. Pure readout: it reads the solved state and writes none.
SteadyConservationReport
steadyConservationReport(const OneDNetwork& net,
                         const SteadyNetworkResult& res,
                         const SteadyThermalCoupledReport* thermal,
                         const SteadyCompositionReport* composition);

/// The steady flow-assurance WAX profile of one pipe. Reads the pipe's
/// declared wax{} block and the solved march's temperature profile from
/// `flow.marchSegTemperature`; where the march carried no temperature, the
/// drive is priced on the linear interpolation between `inletTK` and
/// `outletTK` (constant on an isothermal line). Empty result on every
/// undeclared pipe.
WaxProfileReadout waxReadoutOf(const NetworkPipe& pipe,
                               const PipeFlowResult& flow,
                               double inletTK, double outletTK);

/// The steady flow-assurance SAND equilibrium bed of one pipe. Reads the
/// pipe's declared sand{} block and the solved march's velocity profile from
/// `flow.marchSegVm`; the bed height inverts the circular-segment area to
/// carry the section's in-situ flux at exactly the critical velocity. Empty
/// result on every undeclared pipe.
SandProfileReadout sandReadoutOf(const NetworkPipe& pipe,
                                 const PipeFlowResult& flow);

/// Beggs-Brill pipe law Q(dpTotal) with absolute end pressures (the black-oil
/// PVT needs the pressure level, not just the difference): flow runs from the
/// high-pressure end to the low-pressure end, the rate is solved by a
/// bracketed secant on the march, and the conductance dQ/d(dpTotal) comes
/// from a central difference. Q is signed from -> to. Returns false when the
/// pipe chokes (the march hits the pressure floor before reaching pLow).
bool solvePipeFlowTwoPhase(const NetworkPipe& pipe,
                           const pvt::BlackOilFluid& fluid, double pFrom,
                           double pTo, PipeFlowResult& out,
                           const std::function<double(double)>* sigmaOfP = nullptr,
                           double forcedRate = std::numeric_limits<double>::quiet_NaN());

/// 5.158 (P18): the slug-start forecast of one pipe. Reads the pipe's
/// declared trajectory and fill threshold, and the final march's per-segment
/// profile from `flow.marchSeg*`. Empty result on every undeclared pipe.
SlugReadout slugReadoutOf(const NetworkPipe& pipe, const PipeFlowResult& flow);

/// 5.159 (P22): the erosion / hydrate / corrosion readout of one pipe.
/// Reads the pipe's declared risk fields and the final march's per-segment
/// profile from `flow.marchSeg*`. Empty result on every undeclared pipe.
RiskReadout riskReadoutOf(const NetworkPipe& pipe,
                          const pvt::BlackOilFluid& fluid,
                          const PipeFlowResult& flow);

/// 5.330: the SCALE_DEPOSIT profile readout of one pipe. Reads the pipe's
/// declared scaleReport{} chemistry and the final march's pressure profile
/// from `flow.marchSegPressure`. Empty result on every undeclared pipe.
ScaleProfileReadout scaleProfileReadoutOf(const NetworkPipe& pipe,
                                          const PipeFlowResult& flow);

/// Case dictionary grammar (see tests/cases/steadyNetwork/case.dict):
///   fluid { rho 850; mu 0.1; }
///   nodes { W1 {}; Outlet { pressure 1.0e6; } }
///   pipes { P1 { from W1; to Outlet; length 1000; diameter 0.05;
///                roughness 0; elevation 5;
///                valve 2.5;                 // loss coefficient K
///                pumpHead 25;               // m of head at pumpRate
///                pumpRate 0.02;             // 0 = constant-head pump
///                pumpShutoffHead 30;        // defaults to pumpHead
///                coupledResistance 3.8e6;   // Pa/(m3/s): the 1D side of a
///                                           // 1D<->3D interface (see above)
///              } }
///   sources { s1 { node W1; rate 0.002; } }
///   solve { maxIter 100; tol 1e-10; relax 1.0; }
/// Tabulated-property variant: fluid { pvt { pressure ( 1e5 1e6 4e6 );
///   rho ( 5 25 100 ); mu ( 1e-5 1.15e-5 1.5e-5 ); } } — piecewise-linear
/// rho(p)/mu(p), clamped at the table ends.
/// Live-flash variant (D10/D7): fluid { pvt { pressure(...);
///   compositional { composition {...}; temperature 320;
///                   liveFlash true; sigmaFromP true;
///                   parachors fromTable; } } } — rho/mu/sigma are re-flashed
/// at every march station. liveFlash / sigmaFromP absent or false keeps the
/// 5.110 precomputed-table path and every existing number bit-identical.
/// Gas-lift valve (5.89, D1 increment 3), on a fluid { pvt } network only:
///   pipes { VLV { from ANN; to T; length 0; diameter 0.0047625;
///                 liftDomePressure 7.0e6;     // Pa abs; the switch, 0 = no valve
///                 liftAreaRatio 0.10;         // R = Ap/Ab, in (0,1)
///                 liftSpringPressure 0;       // Pa, the St term
///                 liftDischargeCoeff 0.665;   // Cd, in (0,1]
///                 liftKappa 1.3; } }          // cp/cv of the lift gas
/// `diameter` is the port bore, `length` is required and must read 0, and
/// `elevation` must be absent or 0: a valve is a point element, and a wall law,
/// bore shape, pump, coupled edge or flow-pattern override co-declared with it
/// is refused rather than unread.
/// Rod pump (5.90, D1 increment 4), on a constant-property `fluid` network only:
///   pipes { PUMP { from ANN; to TUB; length 0;
///                  rodPlungerDiameter 0.04445;  // barrel bore; the switch
///                  rodStrokeLength 1.5;         // polished-rod stroke S
///                  rodStrokesPerMinute 8;       // spm
///                  rodDiameter 0.019050;        // rod string gauge
///                  rodLength 1500;              // pump setting depth L
///                  rodYoungModulus 2.0e11;      // string E
///                  rodDensity 7850; } }         // string rho
/// `from` is the intake the barrel fills from and `to` the tubing it delivers
/// into; the pump is a point element like the valve, so `diameter`, `length`
/// and `elevation` all read 0, and a wall law, bore shape, head curve, lift
/// valve, coupled edge or flow-pattern override co-declared with it is refused.
/// Separator row (5.231, H3), on a black-oil network only:
///   pipes { SEP { from IN; to OUTLIQ; length 0; diameter 0;
///                 separator { gasNode OUTGAS;  // the gas outlet node
///                             feedRate 2e-3;   // optional expectation
///                             efficiency 0.95; // [0,1], default 1
///                             dP 1.0e4;        // Pa, >= 0, default 0
///                             temperature 320; } } } // K, default the fluid's
/// The row clamps both outlet nodes to the inlet node minus dP through stiff
/// link conductances that enter the Jacobian, so the solved pressure
/// difference IS dP; the arriving feed (the two line demands at that
/// pressure, summed) is flashed by the Separator.h allocation function and its
/// mass split reported per outlet. A declared feedRate that is not positive,
/// an efficiency outside [0,1], a negative dP, an unknown gasNode, a
/// non-black-oil network, a non-zero length/diameter/elevation, any
/// co-declared machine and a converged row with no feed are all refused
/// loudly.
/// QMOM pipe block (5.234, H3), on a tabulated-PVT (`fluid { pvt }`) network:
///   pipes { P1 { from A; to B; length 600; diameter 0.1;
///                qmom { beta 1.0e-9;            // kernel, > 0 (the switch)
///                       m0 1.0e14; m1 1.0e-3;   // inlet moments M0..M3
///                       m2 1.0e-14; m3 1.0e-28;
///                       dThreshold 1.0e-6;      // m, > 0
///                       phi 0.1; } } }          // or phiFromM0 <coeff>
/// Each of the march's 24 segments advances M0..M3 by its own residence time
/// ds/|v| against the §5.107 constant-kernel source, then charges Brinkman
/// mu (1 + 2.5 phi) when the segment's d32 = M3/M2 passes dThreshold. Zero
/// rate advances nothing. A non-positive beta, a negative m0, a non-positive
/// dThreshold, a missing phi statement and any co-declared machine, rheology,
/// bore shape, thermal physics or non-PVT fill are refused loudly; an
/// undeclared pipe marches byte-identically to 5.231.
OneDNetwork loadNetworkFromDict(const Dictionary& caseDict);
SteadyControls loadSteadyControls(const Dictionary& caseDict);

/// 5.476 (OLGA-keys): parse the case-level `singleOptions{}` pressure guard.
/// `who` is the kernel name used in refusal messages. Absent block returns an
/// inert guard; an unknown key, a missing pair of bounds, a negative lower
/// bound, a non-positive upper bound or min > max is refused loudly.
PressureGuard loadPressureGuard(const Dictionary& caseDict,
                                const std::string& who);
/// 5.477 (HX2P): parse the case-level `hxTwoPass{}` block (grammar only; the
/// pipe indices are resolved by the caller). `who` is the kernel name used in
/// refusal messages. An absent block returns declared == false.
HxTwoPassSpec loadHxTwoPass(const Dictionary& caseDict,
                            const std::string& who);
/// 5.477 (HX2P): the effectiveness of the declared exchanger for heat
/// capacity rates cMin <= cMax (W/K). A declared `effectiveness` wins;
/// otherwise NTU = ua / cMin and the counterflow / parallel NTU relation. A
/// non-positive cMin (a dead side) returns 0: no duty.
double hxTwoPassEffectiveness(const HxTwoPassSpec& hx, double cMin,
                              double cMax);
/// 5.476 (OLGA-keys): refuse loudly when any node pressure lies outside the
/// declared [minPressure, maxPressure]. Inert when guard.on is false.
/// `timeS < 0` omits the clock (steady solve); otherwise the message names
/// the committed transient step time.
void enforcePressureGuard(const PressureGuard& guard,
                          const std::string& who,
                          const std::vector<std::string>& nodeNames,
                          const std::vector<double>& pressures,
                          double timeS);

/// 5.284-5.289: parse the opt-in analysis blocks from the case (loud cfFatal
/// on any illegal declaration; an absent block leaves its `on` switch false).
/// Defined in the node row area of network.cpp.
NodeAnalyses loadNodeAnalyses(const Dictionary& caseDict);

/// 5.284-5.289: compute and report each declared analysis (defined in
/// nodeAnalysis.cpp). An undeclared case prints nothing, so the base network
/// readout stays byte-identical.
void reportNodeAnalyses(const NodeAnalyses& an);

/// 5.332: the closed-form weighted-least-squares projection of 5.286
/// (x = m - S A^T (A S A^T)^-1 A m, S = diag(variance)) as a callable, so the
/// reconcile -> re-solve loop applies exactly the numbers the report prints.
std::vector<double> reconcileSolve(const ReconcileAnalysis& a);

} // namespace cf
