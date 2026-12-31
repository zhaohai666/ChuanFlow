#include "cf/1d/Transient.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>

#include "cf/1d/SolverGates.h"
#include "cf/1d/ValveSchedule.h" // 5.736: shared valveKAt/eventTableAt
#include "cf/common/Error.h"

#include "DenseSolve.h"

namespace cf
{
namespace
{

constexpr double kGravity = 9.80665;

double pipeArea(double diameter)
{
    return 0.25 * M_PI * diameter * diameter;
}

/// Increment 5b (ALGEBRAICCONTROLLER): one VARIABLEFUNCTION operator on the
/// two INPSIG operands. The word set is the keyinfo's, minus RAND/HSF (no
/// stochastic or history operators in a deterministic march). Comparisons are
/// 1/0. Degenerate arguments are made finite the same way every other signal
/// clamp does: division by zero takes the sign of the dividend and saturates
/// to the output ceiling, ln/log10/sqrt floor their argument at the smallest
/// positive normal, acos/asin clamp their argument to the domain. The parser
/// refuses an unknown word long before this runs.
double evalControllerFunction(const std::string& fn, double a, double b,
                              double lo, double hi)
{
    auto sat = [&](double v)
    {
        if (!std::isfinite(v)) return v > 0 ? hi : lo;
        if (v < lo) return lo;
        if (v > hi) return hi;
        return v;
    };
    if (fn == "add") return sat(a + b);
    if (fn == "sub") return sat(a - b);
    if (fn == "mul") return sat(a * b);
    if (fn == "div") return b == 0.0 ? sat(a > 0 ? hi : (a < 0 ? lo : 1.0))
                                    : sat(a / b);
    if (fn == "pow") return sat(std::pow(a, b));
    if (fn == "mod") return b == 0.0 ? sat(a) : sat(std::fmod(a, b));
    if (fn == "gt") return a > b ? 1.0 : 0.0;
    if (fn == "lt") return a < b ? 1.0 : 0.0;
    if (fn == "ge") return a >= b ? 1.0 : 0.0;
    if (fn == "le") return a <= b ? 1.0 : 0.0;
    if (fn == "eq") return a == b ? 1.0 : 0.0;
    if (fn == "neq") return a != b ? 1.0 : 0.0;
    if (fn == "sqrt") return sat(std::sqrt(std::max(a, 0.0)));
    if (fn == "abs") return sat(std::fabs(a));
    if (fn == "exp") return sat(std::exp(a));
    if (fn == "ln") return sat(std::log(std::max(a, 1e-300)));
    if (fn == "log10") return sat(std::log10(std::max(a, 1e-300)));
    if (fn == "cos") return sat(std::cos(a));
    if (fn == "sin") return sat(std::sin(a));
    if (fn == "tan") return sat(std::tan(a));
    if (fn == "acos") return sat(std::acos(std::min(std::max(a, -1.0), 1.0)));
    if (fn == "asin") return sat(std::asin(std::min(std::max(a, -1.0), 1.0)));
    if (fn == "atan") return sat(std::atan(a));
    if (fn == "sgn") return a > 0 ? 1.0 : (a < 0 ? -1.0 : 0.0);
    if (fn == "ceil") return sat(std::ceil(a));
    if (fn == "floor") return sat(std::floor(a));
    cfFatal("transient: unknown algebraic controller function '" + fn + "'");
    return 0.0;
}

/// Increment 5c (TABLECONTROLLER): the library-table readout -- piecewise
/// linear between the strictly ascending nodes (the loader owns both
/// properties) and clamped to the end values outside the table, the same
/// outside behaviour every PvtFluid table has.
double tableInterp(const std::vector<double>& xs,
                   const std::vector<double>& ys, double v)
{
    if (v <= xs.front()) return ys.front();
    if (v >= xs.back()) return ys.back();
    const std::size_t hi = static_cast<std::size_t>(
        std::upper_bound(xs.begin(), xs.end(), v) - xs.begin());
    const std::size_t lo = hi - 1;
    const double f = (v - xs[lo]) / (xs[hi] - xs[lo]);
    return ys[lo] + f * (ys[hi] - ys[lo]);
}



/// The drop a yielded pipe's static wall can hold without moving: the same
/// `4 tau_0 L / d` the steady kernel puts in front of its rate bracket (5.46),
/// and the q = 0 limit of the moving-wall law. Geometry only -- the threshold
/// does not know the flow index, which is why 5.47 could state it as a limit.
double yieldThresholdPa(const NetworkPipe& geo)
{
    return 4.0 * geo.yieldStress * geo.length / geo.diameter;
}

/// A yielded pipe at rest whose drive does not reach the wall's own threshold
/// is held: the static wall supplies whatever the drive asks for, up to
/// `4 tau_0 L / d`, so the row has no friction law to read and becomes the
/// statement `Q = 0`. Note what is *not* here: the drive is compared with the
/// threshold, not with a rate tolerance, so the held set is decided by the same
/// geometry-only number 5.46 put in front of the steady bracket, and a fluid
/// held at rest under a super-threshold drive is a fluid that starts moving.
///
/// 5.74 (A2): with a gel declaration the threshold is not constant -- a wall
/// at rest for t_rest seconds holds `4 (tau0 + tau_g (1 - exp(-t_rest/t_g)))
/// L / d`, the thixotropy asymmetry being that the clock only runs at rest
/// (the caller clears it on the first moving step). Without a declaration
/// tau_g = 0 and the number is 5.49's own, bit for bit.
bool holdsStatic(const NetworkPipe& geo, double qPrev, double drive,
                 double tRest, double gelStrength, double gelTime,
                 bool wasHeld)
{
    if (!(geo.yieldStress > 0)) return false;
    const double tauG = gelStrength > 0
                          ? gelStrength * (1.0 - std::exp(-tRest / gelTime))
                          : 0.0;
    return (qPrev == 0 || wasHeld)
        && std::abs(drive)
               <= 4.0 * (geo.yieldStress + tauG) * geo.length / geo.diameter;
}

/// The drop a pipe's momentum row is offered: the node pair minus the static
/// head of its own rise, which is what a static wall has to resist. The sign is
/// the row's, not a second convention: `drivePa` is `dp - rho g dz`, the same
/// quantity the residual moves, so the latch and the row cannot disagree about
/// which end is upstream. Valve and convective terms are not in it -- both
/// vanish with the rate, so at the held point they ask nothing.
double drivePa(const NetworkPipe& geo, const FluidProperties& fl,
               double pFrom, double pTo)
{
    return pFrom - pTo - fl.rho * kGravity * geo.elevation;
}

/// Pressure drop consumed by friction for a signed flow: the wall law the pipe
/// declares, through the same pipeFrictionPa the steady kernel calls, made odd
/// in Q. Nothing is computed here -- that is the point. Until 5.48 this line
/// built `rho u d / mu` itself, so a `flowIndex` declared in a transient case
/// was ignored rather than refused: the row quietly kept Newtonian friction.
///
/// A yielded pipe at rest is the one rate where the wall law is not a function:
/// `dp_wall(Q)` tends to its threshold `4 tau_0 L/d` from above as Q -> 0+, and
/// the static wall can hold anything up to that number, so the value the row
/// needs at Q = 0 is the threshold with the sign of the drive it has to resist
/// (`drive`, the pressure side of the row). Zero drive asks for zero, which is
/// the held case -- and a held pipe's row is replaced by `Q = 0` before this
/// function is ever read, so the sign convention only ever matters when the
/// fluid is starting to move.
double frictionDp(const NetworkPipe& geo, const FluidProperties& fl,
                  double q, double drive)
{
    if (q == 0)
        return (geo.yieldStress > 0 && drive != 0)
                 ? std::copysign(yieldThresholdPa(geo), drive)
                 : 0.0;
    const double dp = pipeFrictionPa(geo, fl, std::abs(q));
    return q > 0 ? dp : -dp;
}

/// d(dpFriction)/dQ by central differencing on the monotone odd law;
/// falls back to the laminar slope 128 mu L / (pi D^4) near Q = 0.
double frictionSlope(const NetworkPipe& geo, const FluidProperties& fl,
                     double q, double drive)
{
    const double h = std::max(1e-5 * std::abs(q), 1e-12);
    if (geo.yieldStress > 0)
    {
        // The yielded law's slope at the rest point is infinite: any rate at
        // all lifts the wall stress back to the threshold, so the diagonal must
        // be taken from the rest value outward, not across it. Differencing
        // through Q = 0 would put the threshold jump itself into the quotient
        // (dp_wall(h) - dp_wall(-h) = 2 dp_wall(h), a slope of ~1e15) and Newton
        // would then sit at the rest point forever -- the fluid would never
        // start, which is the opposite error from the one 5.48 refused.
        const double a = std::abs(q);
        const double qa = a > 0 ? a : h;
        const double dp = pipeFrictionPa(geo, fl, qa);
        const double excess = dp - yieldThresholdPa(geo);
        return (std::isfinite(excess) && excess > 0) ? excess / qa : 0.0;
    }
    const double d = (frictionDp(geo, fl, q + h, drive)
                    - frictionDp(geo, fl, q - h, drive)) / (2.0 * h);
    if (geo.flowIndex > 0)
        // The Newtonian floor below is a number made out of mu. At n != 1 the
        // declared law's own low-rate slope is n * dp / q, which diverges for a
        // shear-thinning fluid and vanishes for a thickening one, so clamping it
        // to 128 mu L/(pi d^4) would damp the row with a resistance the fluid
        // does not have. The diagonal still carries inertia/dt, so a vanishing
        // slope cannot make the system singular.
        return (std::isfinite(d) && d > 0) ? d : 0.0;
    const double lam = 128.0 * fl.mu * geo.length
                     / (M_PI * geo.diameter * geo.diameter * geo.diameter * geo.diameter);
    return (std::isfinite(d) && d > 0) ? std::max(d, 0.2 * lam) : lam;
}

// The valve schedule evaluators (valveKAt / eventTableAt) moved to the
// shared header ValveSchedule.h in 5.736 so the two-fluid kernel prices the
// same schedule semantics; transient cases are unaffected (same code, now
// inline in cf::).

/// Source rate at time t, mirror of valveKAt with "open" = 0 (off) and
/// "closed" = openRate (on). The source is off before start, ramps up to
/// openRate over [start, end], holds at openRate, then ramps back to 0 over
/// [reopenStart, reopenEnd]. start < 0 disables the schedule and the caller
/// falls back to the constant `rate`. Continuous in t.
double sourceRateAt(double rate, double openRate,
                    double start, double end,
                    double reopenStart, double reopenEnd, double t)
{
    if (start < 0) return rate;
    return valveKAt(0.0, openRate, start, end, reopenStart, reopenEnd, t);
}

// The event-table evaluator also moved to ValveSchedule.h (5.736).

/// A coupled pipe's loss is its partner's, so no local loss may share it --
/// neither the single-cycle ramps nor the multi-segment event table.
void requireNoValve(const std::string& name, double kOpen, double closeStart,
                    double openStart, bool eventsOn)
{
    if (kOpen > 0 || closeStart >= 0 || openStart >= 0 || eventsOn)
        cfFatal("transient: pipe '" + name
                + "' is a coupled element: its loss is the partner model's, so"
                  " it cannot carry a valve");
}

// ---- E7a (§5.177) wellbore-element physics, all closed-form in t -----------

/// SSSV loss coefficient at time t: the same continuous ramps as a valve, so
/// a sample straddling a close/open boundary never sees a K jump. The seal is
/// what makes it a safety valve rather than a valve: once the close ramp ends,
/// the row is Q = 0 until the reopen ramp starts (the element is a control
/// declaration, not an actuator model).
double sssvKAt(double openK, double closedK,
               double cs, double ce, double os, double oe, double t)
{
    return valveKAt(openK, closedK, cs, ce, os, oe, t);
}

bool sssvSealed(double cs, double ce, double os, double t)
{
    return cs >= 0 && t >= ce && (os < 0 || t < os);
}

/// ESP shaft speed N/Nref at time t: before the command the initial speed
/// holds; at the command instant a step to speedCmd is issued; for a positive
/// lag the speed then relaxes with the exact integrating factor
///   N(t) = Ncmd + (N0 - Ncmd) exp(-(t - tCmd)/tau),
/// so a checker can reproduce it at any dt without marching. tau <= 0 is an
/// instantaneous step (N = Ncmd once t >= tCmd).
double espSpeedAt(double speed0, double speedCmd, double tCmd, double tau,
                  double t)
{
    if (t < tCmd) return speed0;
    if (!(tau > 0)) return speedCmd;
    return speedCmd
         + (speed0 - speedCmd) * std::exp(-(t - tCmd) / tau);
}

/// ESP head H (m) at rate q and speed N: affinity-scaled shutoff head
/// N^2 H0 and the same quadratic fall-off to Hq at rate Qr as the steady
/// pumpHeadOf (5.81), clipped at zero. Qr <= 0 means a flat N^2 H0 curve.
/// dH/dq = -stages * 2 (H0 - Hq) q / Qr^2, folded into the row's diagonal.
double espHeadAt(double stages, double h0, double hq, double qr,
                 double q, double n)
{
    if (!(h0 > 0)) return 0.0;
    const double n2 = n * n;
    const double h = (qr > 0)
        ? stages * (n2 * h0 - (h0 - hq) * q * q / (qr * qr))
        : stages * n2 * h0;
    return std::max(h, 0.0);
}

double espHeadSlope(double stages, double h0, double hq, double qr, double q)
{
    if (!(h0 > 0) || !(qr > 0)) return 0.0;
    return -stages * 2.0 * (h0 - hq) * q / (qr * qr);
}

// ---- 5.537 (STMACH) station fluid-machinery curves, all closed form ------

/// A station machine's rise and its slope d(rise)/dq at rate q. The units
/// are the curve's own (pump: m of head, scaled rho g into Pa by the caller;
/// compressor: Pa):
///   pump parallel: h = max(0, N^2 H0 - (H0 - Hq) (q/u)^2 / Qr^2)
///   pump series:   h = u max(0, N^2 H0 - (H0 - Hq) q^2 / Qr^2)
///   compressor:    r = max(0, N^2 R0 - (R0 - R1) (q + recycle)^2 /
///                                (u^2 Qr^2))
/// u = effective running units; u <= 0 leaves no rise (no unit running). The
/// slope is zero where the max clips at zero (the derivative of the live
/// branch the Newton diagonal charges). Qr <= 0 is a flat N^2 curve.
struct StationMachCurve
{
    double value;
    double slope;
};

StationMachCurve stationMachRise(int kind, bool series, double u, double n,
                                 double r0, double r1, double qr,
                                 double q, double recycle)
{
    if (!(u > 0)) return {0.0, 0.0};
    if (!(qr > 0))
    {
        double v = n * n * r0;
        if (kind == 4 && series) v *= u;
        return v > 0 ? StationMachCurve{v, 0.0} : StationMachCurve{0.0, 0.0};
    }
    const double qr2 = qr * qr;
    double raw = 0.0, slope = 0.0;
    if (kind == 4) // pump: head in m at unit speed
    {
        if (series)
        {
            raw = u * (n * n * r0 - (r0 - r1) * q * q / qr2);
            slope = -u * 2.0 * (r0 - r1) * q / qr2;
        }
        else
        {
            const double q1 = q / u;
            raw = n * n * r0 - (r0 - r1) * q1 * q1 / qr2;
            slope = -2.0 * (r0 - r1) * q / (u * u * qr2);
        }
    }
    else // compressor: rise in Pa at unit speed, parallel units
    {
        const double qc = q + recycle;
        raw = n * n * r0 - (r0 - r1) * qc * qc / (u * u * qr2);
        slope = -2.0 * (r0 - r1) * qc / (u * u * qr2);
    }
    if (!(raw > 0)) return {0.0, 0.0};
    return {raw, slope};
}

// ---- 5.226 (§5.226) distributed well control: the BOP ram schedule ---------

/// The ram's closure position at time t: 0 while open, a linear ramp over
/// [closeTime, closeTime + strokeTime], 1 once shut. strokeTime 0 is the
/// instant step at closeTime. The end points answer exactly (openKv before,
/// closedKv after), so a checker can assert the sealed value, not a
/// near-sealed one.
double bopPosAt(double closeTime, double strokeTime, double t)
{
    if (t < closeTime) return 0.0;
    if (!(strokeTime > 0) || t >= closeTime + strokeTime) return 1.0;
    return (t - closeTime) / strokeTime;
}

/// The ram's flow coefficient at time t, the ramp between the two declared
/// Kv values. Same shape of schedule as valveKAt, in the flow-coefficient
/// convention instead of the loss-coefficient one: q = kv * sqrt(|dp|).
double bopKvAt(double openKv, double closedKv, double closeTime,
               double strokeTime, double t)
{
    if (t < closeTime) return openKv;
    if (!(strokeTime > 0) || t >= closeTime + strokeTime) return closedKv;
    return openKv + (t - closeTime) / strokeTime * (closedKv - openKv);
}

} // namespace

void hydrateKineticsStep(double& liquidVolume, double& hydrateVolume,
                         double rate, double dt)
{
    if (rate <= 0 || dt <= 0) return;
    const double total = liquidVolume + hydrateVolume;
    if (total <= 0) return;
    // dh/dt = k (1 - h) with h = V_h/(V_L+V_h): the mobile liquid volume
    // obeys dV_L/dt = -k V_L, integrated exactly (multiplicative decay), so
    // a kinetic benchmark is reproducible at any dt.
    const double decay = std::exp(-rate * dt);
    const double newLiq = liquidVolume * decay;
    hydrateVolume = total - newLiq;
    liquidVolume = newLiq;
}

TransientNetwork::TransientNetwork(const TransientCase& c)
    : fluid_(c.fluid)
{
    if (!(c.fluid.rho > 0) || !(c.fluid.mu > 0))
        cfFatal("transient: fluid needs positive rho and mu");

    // Increment 7: the case-level tracer set. Sized here so every NodeDyn /
    // PipeDyn concentration vector can be sized to the same count.
    tracerCount_ = c.tracerCount;
    tracerNames_ = c.tracerNames;

    // J4 (5.452): the energy equation parameters.
    energyOn_ = c.energyOn;
    cp_ = c.heatCapacity;
    tAmb_ = c.ambientTemperature;
    ua_ = c.wallUA;
    // 5.476 (OLGA-keys / SINGLEOPTIONS): the simulation-level pressure guard.
    pressureGuard_ = c.pressureGuard;
    // 5.477 (HX2P): the two-pass exchanger parameters (resolved indices into
    // pipes_, which mirrors TransientCase::pipes). Needs energy{}: the
    // exchanger couples the two node energy fields.
    hx_ = c.hxTwoPass;
    if (hx_.declared && (!energyOn_ || hx_.hotPipe < 0 || hx_.coldPipe < 0))
        cfFatal("transient: hxTwoPass needs energy{} and two resolved pipes");

    for (const TransientNodeConfig& n : c.nodes)
    {
        net_.addNode(n.name);
        NodeDyn d;
        d.volume = n.volume;
        d.bulk = n.bulkModulus;
        d.fixed = n.pressureFixed;
        d.pPrev = n.pressure;
        d.rate = n.hydrateRate;
        const double liq = n.liquidFraction * n.volume;
        if (!(liq <= n.volume + 1e-12) || n.liquidFraction < 0 || n.liquidFraction > 1)
            cfFatal("transient: node '" + n.name + "' liquidFraction out of [0,1]");
        d.vL = liq * (1.0 - n.hydrateFraction);
        d.vH = liq * n.hydrateFraction;
        if (!d.fixed && !(d.volume > 0) && d.bulk > 0)
            cfFatal("transient: free node '" + n.name + "' needs a volume");
        // J4 (5.452): the thermal state. A free node needs a volume to hold
        // enthalpy in; a fixed node is a temperature Dirichlet (its outflow
        // carries this value, its own never moves).
        if (energyOn_)
        {
            if (!d.fixed && !(d.volume > 0))
                cfFatal("transient: energy: free node '" + n.name
                        + "' needs a volume to hold the thermal mass");
            if (n.temperature < 0 && !d.fixed)
                d.T = tAmb_;
            else if (n.temperature > 0)
                d.T = n.temperature;
            else
                d.T = tAmb_;
            if (!(d.T > 0))
                cfFatal("transient: energy: node '" + n.name
                        + "' temperature must be positive (K)");
            d.heat = n.heatInput;
        }
        // Increment 7: every node carries a per-species concentration sized
        // to the case's tracerCount (empty when the case declares none), and
        // the matching age vector (fresh fluid: age 0).
        d.tracerConc.assign(static_cast<std::size_t>(tracerCount_), 0.0);
        d.tracerAge.assign(static_cast<std::size_t>(tracerCount_), 0.0);
        nodes_.push_back(d);
    }
    if (c.nodes.empty()) cfFatal("transient: case has no nodes");

    for (const TransientSource& s : c.sources)
    {
        const label i = net_.nodeIndex(s.nodeName);
        SourceEntry e;
        e.name = s.name;
        e.nodeIndex = static_cast<std::size_t>(i);
        e.rate = s.rate;
        e.openRate = s.openRate;
        e.fraction = s.fraction;
        e.temperature = s.temperature; // J4 (5.452)
        e.start = s.start;
        e.end = s.end;
        e.reopenStart = s.reopenStart;
        e.reopenEnd = s.reopenEnd;
        e.shutInT0 = s.shutInT0;
        e.shutInT1 = s.shutInT1;
        e.journal = s.journal;
        // 5.405 (T5): the bare-shutIn alias arrives as a table; the same
        // eventsOn flag the top-level sourceSchedule uses picks the evaluator.
        if (s.useTable)
        {
            e.eventsOn = true;
            e.eventT = s.eventT;
            e.eventRate = s.eventRate;
        }
        sourceEntries_.push_back(e);
        // The fraction is constant; the rate is re-summed every step() so the
        // schedule can move it. Pre-fill with the value the schedule holds at
        // t = 0: the constant rate for an unscheduled source, 0 for a
        // single-cycle schedule (off before its ramp), the table's own value
        // for a multi-segment one. Summed per entry: a node fed by several
        // sources sees their total rate and their per-entry liquid share
        // (sum q_i * f_i), never one entry overwriting another's account.
        const double q0 = e.eventsOn ? eventTableAt(e.eventT, e.eventRate, 0.0)
                                     : ((e.start < 0) ? e.rate : 0.0);
        nodes_[e.nodeIndex].source += q0;
        nodes_[e.nodeIndex].sourceLiquid += q0 * e.fraction;
    }

    // The opt-in multi-segment source schedules: one SourceEntry each, the
    // node resolved by name (the loader refuses a name that resolves to
    // nothing and a node priced twice). fraction is 1: the table injects
    // pure liquid, the same default a sources{} entry carries.
    for (const TransientSourceSchedule& ss : c.sourceSchedules)
    {
        const label i = net_.nodeIndex(ss.nodeName);
        SourceEntry e;
        e.name = ss.nodeName; // the block has no key of its own
        e.nodeIndex = static_cast<std::size_t>(i);
        e.fraction = 1.0;
        e.eventsOn = true;
        e.eventT = ss.eventT;
        e.eventRate = ss.eventRate;
        sourceEntries_.push_back(e);
        nodes_[e.nodeIndex].source += eventTableAt(e.eventT, e.eventRate, 0.0);
        nodes_[e.nodeIndex].sourceLiquid +=
            eventTableAt(e.eventT, e.eventRate, 0.0) * e.fraction;
    }

    // ---- 5.185: the opt-in well-control reservoirs --------------------------
    // One linear PI inflow per node. Every mistake is loud: the node must
    // exist, be free with a positive compliance (an incompressible port has
    // nowhere to put the influx), carry no other rate account, and the law's
    // own numbers must be physical.
    for (const TransientReservoirConfig& rc : c.reservoirs)
    {
        const label i = net_.nodeIndex(rc.nodeName);
        NodeDyn& nd = nodes_[static_cast<std::size_t>(i)];
        if (nd.fixed)
            cfFatal("transient: reservoir '" + rc.name + "' feeds node '"
                    + rc.nodeName + "' which is a fixedPressure port: an"
                    " inflow boundary needs a free node to build pressure in");
        if (!(nd.bulk > 0))
            cfFatal("transient: reservoir '" + rc.name + "' feeds node '"
                    + rc.nodeName + "' with no bulkModulus: the influx has no"
                    " compliance to compress");
        for (const SourceEntry& e : sourceEntries_)
            if (e.nodeIndex == static_cast<std::size_t>(i))
                cfFatal("transient: node '" + rc.nodeName + "' is priced by"
                        " a sources{}/sourceSchedule entry and by reservoir '"
                        + rc.name + "': one rate account per node");
        if (nd.resIdx >= 0)
            cfFatal("transient: node '" + rc.nodeName + "' is fed by two"
                    " reservoirs: one inflow boundary per node");
        if (!(rc.pressure > 0))
            cfFatal("transient: reservoir '" + rc.name + "' needs a positive"
                    " pressure");
        if (!(rc.productivityIndex > 0))
            cfFatal("transient: reservoir '" + rc.name + "' needs a positive"
                    " productivityIndex");
        if (!(rc.gasFraction >= 0) || !(rc.gasFraction < 1))
            cfFatal("transient: reservoir '" + rc.name + "' gasFraction must"
                    " be in [0,1)");
        if (!(rc.depth > 0))
            cfFatal("transient: reservoir '" + rc.name + "' needs a positive"
                    " depth: the kill-mud weight is p_res / (g depth)");
        ReservoirEntry e;
        e.name = rc.name;
        e.nodeIndex = static_cast<std::size_t>(i);
        e.pressure = rc.pressure;
        e.J = rc.productivityIndex;
        e.gasFraction = rc.gasFraction;
        e.depth = rc.depth;
        e.temperature = rc.temperature; // J4 (5.452)
        // 5.536 (WELLCOUP): the dynamic material balance. Both keys are
        // required together in the loader; the storage product must be
        // positive for the pressure ODE to have a step.
        e.depleting = rc.depleting;
        e.storage = rc.reservoirVolume * rc.compressibility;
        if (e.depleting && !(e.storage > 0))
            cfFatal("transient: reservoir '" + rc.name + "' depleting needs"
                    " positive reservoirVolume and compressibility");
        e.active = nd.pPrev < rc.pressure;
        nd.resIdx = static_cast<int>(reservoirs_.size());
        reservoirs_.push_back(e);
    }

    // ---- 5.535 (STATIONVES): the opt-in transient station vessels ----------
    // One vessel per free node. The node is the shell: it must carry a
    // positive volume, a positive bulk modulus (the vessel's gas space is the
    // compliance) and must not be a fixed-pressure port. The wiring is checked
    // here as well as at load, because the library entry points build a
    // TransientCase directly. Every error is loud.
    for (const TransientStationConfig& sc : c.stations)
    {
        const label i = net_.nodeIndex(sc.nodeName);
        NodeDyn& nd = nodes_[static_cast<std::size_t>(i)];
        if (nd.fixed)
            cfFatal("transient: station '" + sc.name + "' node '" + sc.nodeName
                    + "' is a fixedPressure port: a vessel needs a free node"
                      " to hold its pressure");
        if (!(nd.volume > 0))
            cfFatal("transient: station '" + sc.name + "' node '" + sc.nodeName
                    + "' has no volume: the vessel shell is the node volume");
        if (!(nd.bulk > 0))
            cfFatal("transient: station '" + sc.name + "' node '" + sc.nodeName
                    + "' has no bulkModulus: the vessel gas space has no"
                      " compliance to compress");
        if (nd.stationIdx >= 0)
            cfFatal("transient: node '" + sc.nodeName + "' carries two station"
                    " vessels ('"
                    + stations_[static_cast<std::size_t>(nd.stationIdx)]
                          .cfg.name
                    + "' and '" + sc.name + "'): one vessel per node");
        if (!(sc.area > 0))
            cfFatal("transient: station '" + sc.name + "' needs a positive area");
        StationEntry e;
        e.cfg = sc;
        e.nodeIndex = static_cast<std::size_t>(i);
        e.capacity = sc.capacity > 0 ? sc.capacity : nd.volume;
        if (e.capacity > nd.volume)
            cfFatal("transient: station '" + sc.name + "' capacity exceeds its"
                    " node volume");
        e.level = nd.vL / sc.area;
        e.tripped = sc.hasTrip && e.level >= sc.tripLevel;
        e.tripLatch = e.tripped;
        nd.stationIdx = static_cast<int>(stations_.size());
        stations_.push_back(e);
    }

    for (const TransientPipeConfig& pc : c.pipes)
    {
        NetworkPipe geo;        geo.name = pc.name;
        geo.fromName = pc.fromName;
        geo.toName = pc.toName;
        geo.length = pc.length;
        geo.diameter = pc.diameter;
        geo.roughness = pc.roughness;
        geo.elevation = pc.elevation;
        geo.valveK = pc.valveK;
        geo.coupledResistance = pc.coupledResistance;
        geo.flowIndex = pc.flowIndex;
        geo.consistency = pc.consistency;
        geo.yieldStress = pc.yieldStress;
        // Increment 5/6/7: the controller, leak and tracer declarations ride
        // the dynamic geo so the step reads them off the same row.
        geo.controllerType = pc.controllerType;
        geo.controllerKp = pc.controllerKp;
        geo.controllerKi = pc.controllerKi;
        geo.controllerKd = pc.controllerKd;
        geo.controllerSetpoint = pc.controllerSetpoint;
        geo.controllerMode = pc.controllerMode;
        geo.controllerOutput = 1.0;
        geo.controllerModern = pc.controllerModern;
        geo.controllerActuatorOn = pc.controllerActuatorOn;
        geo.controllerBias = pc.controllerBias;
        geo.controllerMinSignal = pc.controllerMinSignal;
        geo.controllerMaxSignal = pc.controllerMaxSignal;
        geo.controllerMaxChange = pc.controllerMaxChange;
        geo.controllerOpeningTime = pc.controllerOpeningTime;
        geo.controllerClosingTime = pc.controllerClosingTime;
        geo.controllerManualOutput = pc.controllerManualOutput;
        geo.controllerOpenMode = pc.controllerOpenMode;
        geo.controllerDelay = pc.controllerDelay;
        geo.controllerReset = pc.controllerReset;
        // Increment 5b: the remaining five. A new kind is modern by definition.
        geo.controllerSecondary = pc.controllerSecondary;
        geo.controllerSetpointClamp = pc.controllerSetpointClamp;
        geo.controllerMinSetpoint = pc.controllerMinSetpoint;
        geo.controllerMaxSetpoint = pc.controllerMaxSetpoint;
        geo.controllerHighFrom = pc.controllerHighFrom;
        geo.controllerLowFrom = pc.controllerLowFrom;
        geo.controllerInitial = pc.controllerInitial;
        geo.controllerHasLimits = pc.controllerHasLimits;
        geo.controllerLowLimit = pc.controllerLowLimit;
        geo.controllerHighLimit = pc.controllerHighLimit;
        geo.controllerFunction = pc.controllerFunction;
        geo.controllerInput = pc.controllerInput;
        geo.controllerMeasure = pc.controllerMeasure;
        geo.controllerPmcasWindow = pc.controllerPmcasWindow;
        // Increment 5c: the last six.
        geo.controllerSelectionMode = pc.controllerSelectionMode;
        geo.controllerAmp1 = pc.controllerAmp1;
        geo.controllerAmp2 = pc.controllerAmp2;
        geo.controllerNormRange = pc.controllerNormRange;
        geo.controllerRangeCheck = pc.controllerRangeCheck;
        geo.controllerTableX = pc.controllerTableX;
        geo.controllerTableY = pc.controllerTableY;
        geo.controllerRhoSurface = pc.controllerRhoSurface;
        geo.controllerOutputUnit = pc.controllerOutputUnit;
        geo.controllerCoefficients = pc.controllerCoefficients;
        geo.leakOn = pc.leakOn;
        geo.leakDiameter = pc.leakDiameter;
        geo.leakDischargeCoeff = pc.leakDischargeCoeff;
        geo.tracerConc = pc.tracerConc;
        if (pc.flowIndex < 0)
            cfFatal("transient: pipe '" + pc.name + "' has a negative"
                    " power-law flow index (0 means Newtonian)");
        if (pc.flowIndex > 0 && !(pc.consistency > 0))
            cfFatal("transient: pipe '" + pc.name + "' declares a flow index"
                    " without a positive consistency: at n != 1 the fluid's mu"
                    " is not the same quantity as K (Pa.s^n)");
        // A coupled edge may declare a rheology: it is the constitutive law of
        // the fluid inside its partner region, not a wall law this row reads.
        // It is forwarded below, after every check, and the wall-law fields are
        // cleared so holdsStatic/frictionDp/the crossing latch cannot see it.
        if (pc.yieldStress < 0)
            cfFatal("transient: pipe '" + pc.name + "' has a negative yield"
                    " stress: the threshold is the stress a static wall holds,"
                    " and a negative one would make the held set empty");
        // 5.74 (A2): gel and creep are rest-branch physics of a yielded wall.
        if (pc.gelStrength < 0)
            cfFatal("transient: pipe '" + pc.name + "' has a negative"
                    " gelStrength: gelation adds to the static wall stress");
        if (pc.gelStrength > 0 && pc.gelTime <= 0)
            cfFatal("transient: pipe '" + pc.name + "' declares gelStrength"
                    " without a positive gelTime: the rebuild law is"
                    " tau_g (1 - exp(-t_rest/t_g))");
        if (pc.gelStrength > 0 && !(pc.yieldStress > 0))
            cfFatal("transient: pipe '" + pc.name + "' declares gelStrength"
                    " without a yieldStress: there is no static wall to"
                    " strengthen");
        if (pc.creepRate < 0)
            cfFatal("transient: pipe '" + pc.name + "' has a negative"
                    " creepRate: the bi-viscosity regularisation needs a"
                    " positive gamma_dot_c");
        if (pc.creepRate > 0 && !(pc.yieldStress > 0))
            cfFatal("transient: pipe '" + pc.name + "' declares creepRate"
                    " without a yieldStress: without a threshold there is"
                    " no held branch to regularise");
        if (pc.coupledResistance < 0)
            cfFatal("transient: pipe '" + pc.name + "' has a negative coupled"
                    " resistance");
        if (pc.coupledResistance > 0)
            requireNoValve(pc.name, pc.valveK, pc.valveCloseStart,
                           pc.valveOpenStart, pc.valveEventsOn);
        // 5.70 / A3: the momentum-flux factors. beta is an area average of
        // v^2 / vbar^2, so it cannot sit below 1 (Cauchy-Schwarz); and on a
        // coupled pipe the account belongs to the interface -- it measures the
        // imbalance across the region's own stations and installs the
        // coefficient (5.43), so a declaration here would be silently
        // overwritten.
        if (pc.betaIn < 1.0 || pc.betaOut < 1.0)
            cfFatal("transient: pipe '" + pc.name + "' declares a momentum"
                    " flux factor below 1: beta = <v^2>/<v>^2 is an area"
                    " average, and no profile is fuller than flat");
        if (pc.coupledResistance > 0
            && (pc.betaIn != 1.0 || pc.betaOut != 1.0))
            cfFatal("transient: pipe '" + pc.name + "' is a coupled pipe"
                    " declaring betaIn/betaOut: the momentum-flux account of"
                    " a partner region belongs to the interface, which"
                    " measures it and installs the coefficient (5.43)");
        // The 1D momentum row of a coupled pipe charges `R*q` and nothing
        // else. Move the declaration onto `partnerRheology` and clear the
        // wall-law fields: otherwise `holdsStatic` would latch a Q = 0 row on
        // a threshold the partner region never claimed, and `frictionDp`
        // would price the rate a second time (§5.43).
        if (geo.coupledResistance > 0)
        {
            geo.partnerRheology = {geo.flowIndex, geo.consistency,
                                   geo.yieldStress};
            geo.flowIndex = 0;
            geo.consistency = 0;
            geo.yieldStress = 0;
        }
        net_.addPipe(geo);
        // 5.190: launch the pig at construction, so the t = 0 report already
        // shows it at startX with an empty front and v = u0.
        if (pc.piggingOn)
        {
            TransientPigState st;
            st.pipeName = pc.name;
            st.x = pc.pigStartX;
            st.v = pc.pigVelocity;
            pigs_.push_back(st);
            pigPipe_.push_back(pipes_.size());
        }
        PipeDyn d;
        d.geo = net_.pipes.back();
        d.qPrev = pc.initialFlow;
        d.inertia = fluid_.rho * d.geo.length / pipeArea(d.geo.diameter);
        // The declared momentum-flux account: rho*(betaOut - betaIn)/A^2, the
        // same shape of term the coupled interface installs. Zero when the
        // case declares nothing, so an untouched case is bit-identical.
        d.convective = fluid_.rho * (pc.betaOut - pc.betaIn)
                     / (pipeArea(d.geo.diameter) * pipeArea(d.geo.diameter));
        d.betaIn = pc.betaIn;
        d.betaOut = pc.betaOut;
        d.closeStart = pc.valveCloseStart;
        d.closeEnd = pc.valveCloseEnd;
        d.kClosed = pc.valveKClosed;
        d.openStart = pc.valveOpenStart;
        d.openEnd = pc.valveOpenEnd;
        d.journal = pc.valveJournal;
        // The opt-in multi-segment table rides on the dynamic state like the
        // ramps do; declared or not, the step reads exactly one of the two.
        d.valveEventsOn = pc.valveEventsOn;
        d.eventT = pc.valveEventT;
        d.eventK = pc.valveEventK;
        // 5.74 (A2): the gel/creep declarations ride on the dynamic state.
        d.gelStrength = pc.gelStrength;
        d.gelTime = pc.gelTime;
        d.creepRate = pc.creepRate;
        d.creeps = pc.creepRate > 0;
        d.pigOn = pc.piggingOn;
        d.pigStartX = pc.pigStartX;
        d.pigEndX = pc.pigEndX;
        d.pigU0 = pc.pigVelocity;
        d.pigBeta = pc.pigBlockage;
        d.pigEta = pc.pigPushEfficiency;
        d.pigCapacity = pc.pigFrontCapacity;
        d.pigLambda = pc.pigLiquidFraction;
        d.pigMass = pc.pigMass;
        d.pigF0 = pc.pigFrictionForce;
        d.pigF1 = pc.pigFrictionViscous;
        d.pigKslug = pc.pigSlugResistance;
        d.pigDriveFrac = pc.pigDriveFraction;
        // Increment 5: the controller starts fully open (no trip), with an
        // empty integral and no error history.
        d.ctrlIntegral = 0;
        d.ctrlPrevErr = 0;
        d.ctrlOutput = 1.0;
        // Increment 5b: the selector starts on its declared branch; the
        // cascade's memories are empty.
        d.ctrlSelHigh = pc.controllerInitial == 0;
        d.ctrlSelHighLatch = d.ctrlSelHigh;
        // Increment 6: the leak's discharged-mass total starts at zero.
        d.leakRate = 0;
        // Increment 7: the pipe carries its injected concentration (sized to
        // the case's tracerCount; empty when the case declares none). The
        // injected tracer is fresh: its age vector starts at zero.
        d.tracerConc.assign(static_cast<std::size_t>(tracerCount_), 0.0);
        d.tracerAge.assign(static_cast<std::size_t>(tracerCount_), 0.0);
        if (!pc.tracerConc.empty()
            && pc.tracerConc.size() == d.tracerConc.size())
            d.tracerConc = pc.tracerConc;
        pipes_.push_back(d);
        pipeNames_.push_back(pc.name);
    }
    if (c.pipes.empty()) cfFatal("transient: case has no pipes");

    // Increment 5b: resolve the signal-routing references. A cascade drives
    // the setpoint terminal of exactly one PID-family controller (the OLGA
    // anchor: "a PIDCONTROLLER can be connected to only one CASCADECONTROLLER
    // SETPOINT"); a selector reads two sub-controllers; an algebraic may read
    // one more controller as its second operand. The names become pipe
    // indices here, once, so the march never searches.
    std::vector<int> cascaded(pipes_.size(), 0);
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        if (geo.controllerType < 4) continue;
        const std::string self = pipeNames_[k];
        auto resolve = [&](const std::string& target, const char* what) -> int
        {
            for (std::size_t j = 0; j < pipeNames_.size(); ++j)
                if (pipeNames_[j] == target)
                {
                    if (j == k)
                        cfFatal("transient: pipe '" + self + "' " + what
                                + " points at itself: a controller cannot "
                                  "route a signal through its own pipe");
                    return static_cast<int>(j);
                }
            cfFatal("transient: pipe '" + self + "' " + what
                    + " targets unknown pipe '" + target + "'");
            return -1;
        };
        if (geo.controllerType == 4)
        {
            const int s = resolve(geo.controllerSecondary, "cascade secondary");
            const int st = pipes_[static_cast<std::size_t>(s)].geo.controllerType;
            if (st != 1 && st != 4)
                cfFatal("transient: pipe '" + self + "' cascade secondary '"
                        + geo.controllerSecondary
                        + "' carries no pid: a cascade drives the setpoint "
                          "terminal of a PID-family controller");
            if (cascaded[static_cast<std::size_t>(s)])
                cfFatal("transient: a PID controller can be connected to only "
                        "one cascade controller SETPOINT: pipe '"
                        + geo.controllerSecondary + "' is claimed twice");
            cascaded[static_cast<std::size_t>(s)] = 1;
            pd.ctrlRefA = s;
        }
        else if (geo.controllerType == 5)
        {
            const int h = resolve(geo.controllerHighFrom, "selector high input");
            const int lo = resolve(geo.controllerLowFrom, "selector low input");
            for (int r : {h, lo})
                if (pipes_[static_cast<std::size_t>(r)].geo.controllerType == 0)
                    cfFatal("transient: pipe '" + self + "' selector "
                            "sub-controller '" + pipeNames_[static_cast<std::size_t>(r)]
                            + "' carries no controller: a SUBCON terminal "
                              "needs one");
            pd.ctrlRefA = h;
            pd.ctrlRefB = lo;
        }
        else if (geo.controllerType == 8 && !geo.controllerInput.empty())
        {
            const int r = resolve(geo.controllerInput, "algebraic input");
            if (pipes_[static_cast<std::size_t>(r)].geo.controllerType == 0)
                cfFatal("transient: pipe '" + geo.controllerInput
                        + "' algebraic input carries no controller: an "
                          "INPSIG terminal needs one");
            pd.ctrlRefA = r;
        }
        // Increment 5c: the override arbitrates the two sub-controllers'
        // committed signals (the same SUBCON wires the selector reads, minus
        // its hysteresis); the linear combination weights its own measure
        // against up to two sub-controller signals.
        else if (geo.controllerType == 9)
        {
            const int h = resolve(geo.controllerHighFrom, "override high input");
            const int lo = resolve(geo.controllerLowFrom, "override low input");
            for (int r : {h, lo})
                if (pipes_[static_cast<std::size_t>(r)].geo.controllerType == 0)
                    cfFatal("transient: pipe '" + self + "' override "
                            "sub-controller '"
                            + pipeNames_[static_cast<std::size_t>(r)]
                            + "' carries no controller: a SUBCON terminal "
                              "needs one");
            pd.ctrlRefA = h;
            pd.ctrlRefB = lo;
        }
        else if (geo.controllerType == 14)
        {
            if (!geo.controllerHighFrom.empty())
            {
                const int h = resolve(geo.controllerHighFrom,
                                      "combination high input");
                if (pipes_[static_cast<std::size_t>(h)].geo.controllerType == 0)
                    cfFatal("transient: pipe '" + self + "' combination input '"
                            + geo.controllerHighFrom
                            + "' carries no controller: an INPSIG terminal "
                              "needs one");
                pd.ctrlRefA = h;
            }
            if (!geo.controllerLowFrom.empty())
            {
                const int lo = resolve(geo.controllerLowFrom,
                                       "combination low input");
                if (pipes_[static_cast<std::size_t>(lo)].geo.controllerType == 0)
                    cfFatal("transient: pipe '" + self + "' combination input '"
                            + geo.controllerLowFrom
                            + "' carries no controller: an INPSIG terminal "
                              "needs one");
                pd.ctrlRefB = lo;
            }
        }
        // The OLGA BIAS is the initial output signal of the signal family.
        if (geo.controllerType >= 5) pd.ctrlOutput = geo.controllerBias;
    }

    // E7a: opt-in wellbore equipment, resolved onto pipes by name. The loader
    // has validated the declarations; a programmatically built case still gets
    // a loud refusal for an unknown or doubly-claimed target.
    well_.assign(pipes_.size(), WellboreDyn{});
    std::vector<int> claimed(pipes_.size(), 0); // 1 = base valve, 2 = element
    for (std::size_t k = 0; k < pipes_.size(); ++k)
        if (pipes_[k].geo.valveK > 0 || pipes_[k].closeStart >= 0
            || pipes_[k].openStart >= 0 || pipes_[k].valveEventsOn)
            claimed[k] = 1;
    auto claim = [&](const std::string& pipe, const std::string& what) -> std::size_t
    {
        std::size_t idx = pipes_.size();
        for (std::size_t k = 0; k < pipeNames_.size(); ++k)
            if (pipeNames_[k] == pipe) { idx = k; break; }
        if (idx == pipes_.size())
            cfFatal("transient: " + what + " targets unknown pipe '" + pipe + "'");
        if (claimed[idx] == 1)
            cfFatal("transient: pipe '" + pipe + "' declares a base valve and a"
                    " wellbore element: one local-loss account per pipe");
        if (claimed[idx] == 2)
            cfFatal("transient: pipe '" + pipe + "' declares two wellbore"
                    " elements: one per pipe");
        claimed[idx] = 2;
        return idx;
    };
    for (const TransientSssvConfig& s : c.sssvs)
    {
        const std::size_t k = claim(s.pipeName, "sssv '" + s.name + "'");
        WellboreDyn& w = well_[k];
        w.kind = 1;
        w.openK = s.openK; w.closedK = s.closedK;
        w.closeStart = s.closeStart; w.closeEnd = s.closeEnd;
        w.reopenStart = s.reopenStart; w.reopenEnd = s.reopenEnd;
        w.lastK = sssvKAt(w.openK, w.closedK, w.closeStart, w.closeEnd,
                          w.reopenStart, w.reopenEnd, 0.0);
        w.lastSealed = sssvSealed(w.closeStart, w.closeEnd, w.reopenStart, 0.0);
    }
    for (const TransientChokeConfig& ch : c.chokes)
    {
        const std::size_t k = claim(ch.pipeName, "choke '" + ch.name + "'");
        WellboreDyn& w = well_[k];
        w.kind = 2;
        if (ch.diameter > 0)
        {
            const double a = pipeArea(pipes_[k].geo.diameter);
            const double ao = pipeArea(ch.diameter);
            const double ratio = a / (ch.dischargeCoeff * ao);
            w.extraK = ratio * ratio; // orifice: K = (A / (Cd Ao))^2
        }
        else
        {
            w.extraK = ch.k;
        }
        w.lastK = w.extraK;
    }
    for (const TransientEspConfig& e : c.esps)
    {
        const std::size_t k = claim(e.pipeName, "esp '" + e.name + "'");
        WellboreDyn& w = well_[k];
        w.kind = 3;
        w.stages = e.stages; w.h0 = e.shutoffHead; w.hq = e.headAtRate;
        w.qr = e.rate;
        w.speed0 = e.speed0; w.speedCmd = e.speedCmd;
        w.speedCmdTime = e.speedCmdTime; w.speedTau = e.speedTau;
        w.lastSpeed = espSpeedAt(w.speed0, w.speedCmd, w.speedCmdTime,
                                 w.speedTau, 0.0);
        w.lastHead = espHeadAt(w.stages, w.h0, w.hq, w.qr,
                               pipes_[k].qPrev, w.lastSpeed);
    }
    // 5.537 (STMACH): station pumps/compressors share the one-local-loss
    // account per pipe (claim() refuses a base valve, a coupled resistance or
    // a second element on the same pipe). kind 4 = pump, kind 5 = compressor;
    // the curve rate reuses qr, the pump curve h0/hq and the speed schedule
    // the 5.457 fields, the compressor curve its own rise0/rise1.
    for (const TransientStationMachConfig& m : c.machs)
    {
        const std::size_t k = claim(m.pipeName, "stationMach '" + m.name + "'");
        WellboreDyn& w = well_[k];
        w.kind = m.kind == 0 ? 4 : 5;
        w.machName = m.name;
        w.machSeries = m.kind == 0 && m.series;
        w.machUnits = m.units;
        w.rise0 = m.kind == 0 ? m.shutoffHead : m.shutoffRise;
        w.rise1 = m.kind == 0 ? m.headAtRate : m.riseAtRate;
        w.qr = m.rate;
        w.speed0 = m.speed0; w.speedCmd = m.speedCmd;
        w.speedCmdTime = m.speedCmdTime; w.speedTau = m.speedTau;
        w.checkValve = m.checkValve;
        w.hasRunTable = m.hasRunTable;
        w.runT = m.runT; w.runU = m.runU;
        w.runningDefault = m.running;
        w.surgeFlow = m.surgeFlow; w.recycleGain = m.recycleGain;
        w.recycleMax = m.recycleMax;
        // the t = 0 readouts: the same closed forms the first step starts from
        w.lastSpeed = espSpeedAt(w.speed0, w.speedCmd, w.speedCmdTime,
                                 w.speedTau, 0.0);
        w.lastUnits = w.hasRunTable ? eventTableAt(w.runT, w.runU, 0.0)
                                    : w.runningDefault;
        if (w.kind == 5 && w.surgeFlow > 0)
        {
            const double hi = w.recycleMax > 0 ? w.recycleMax : 0.0;
            w.lastRecycle = std::min(std::max(w.recycleGain
                                              * (w.surgeFlow - pipes_[k].qPrev),
                                              0.0), hi);
        }
        const NetworkPipe& geo = pipes_[k].geo;
        const double scale = w.kind == 4 ? fluid_.rho * kGravity : 1.0;
        const StationMachCurve mr = stationMachRise(
            w.kind, w.machSeries, w.lastUnits, w.lastSpeed, w.rise0, w.rise1,
            w.qr, pipes_[k].qPrev, w.lastRecycle);
        w.lastSurge = w.kind == 5 && w.surgeFlow > 0
                      && pipes_[k].qPrev < w.surgeFlow;
        if (w.checkValve)
        {
            const StationMachCurve mr0 = stationMachRise(
                w.kind, w.machSeries, w.lastUnits, w.lastSpeed, w.rise0,
                w.rise1, w.qr, 0.0, w.lastRecycle);
            const double dp = nodes_[geo.from].pPrev - nodes_[geo.to].pPrev;
            const double grav = fluid_.rho * kGravity * geo.elevation;
            w.lastSealed = dp - grav + scale * mr0.value <= 0.0;
        }
        w.lastRise = w.lastSealed ? 0.0 : scale * mr.value;
    }

    // unknown map: free nodes get columns after the pipe-flow block
    p_.assign(nodes_.size(), 0.0);
    std::size_t nFree = 0;
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        if (nodes_[i].fixed) p_[i] = nodes_[i].pPrev;
        else { nodes_[i].unk = static_cast<double>(nFree++); p_[i] = nodes_[i].pPrev; }
    }
    q_.assign(pipes_.size(), 0.0);
    for (std::size_t k = 0; k < pipes_.size(); ++k) q_[k] = pipes_[k].qPrev;
    // 5.303: the adaptive march's rate budgets start at rest: the first
    // step is the case's own dt, and the rates it commits are the first ones
    // the next dt is budgeted against.
    dpRate_.assign(nodes_.size(), 0.0);
    dvLRate_.assign(nodes_.size(), 0.0);

    // ---- 5.226: the distributed well-control column -------------------------
    // Built after the network state exists: the column reads node pressures
    // and writes none, so an undeclared case advances the 5.185 march bit for
    // bit. Every mistake is loud: a bore that is not a bore, a column of no
    // cells, a name that shadows a node or a pipe, a ram without a column.
    for (const TransientAnnulusConfig& ac : c.annulus)
    {
        for (const std::string& nn : net_.nodeNames)
            if (nn == ac.name)
                cfFatal("transient: annulus '" + ac.name + "' collides with a"
                        " node name: the readout tokens must be distinct");
        for (const std::string& pn : pipeNames_)
            if (pn == ac.name)
                cfFatal("transient: annulus '" + ac.name + "' collides with a"
                        " pipe name: the readout tokens must be distinct");
        if (ac.segments.empty())
            cfFatal("transient: annulus '" + ac.name + "' declares zero"
                    " segments: a column of no cells marches nothing");
        AnnulusDyn a;
        a.name = ac.name;
        a.nodeIndex = ac.useNode
            ? static_cast<int>(net_.nodeIndex(ac.nodeName)) : -1;
        a.bottomPressure = ac.bottomPressure;
        a.drift = ac.driftVelocity;
        a.rhoG = ac.gasDensity;
        a.pSurface = ac.surfacePressure;
        a.temperature = ac.temperature;
        a.influx = ac.influx;
        a.influxGasFraction = ac.influxGasFraction;
        a.frictionFactor = ac.frictionFactor;
        a.hasPi = ac.useReservoir;
        if (ac.useReservoir)
        {
            bool found = false;
            for (const TransientReservoirConfig& rc : c.reservoirs)
                if (rc.name == ac.reservoirName)
                {
                    a.piPressure = rc.pressure;
                    a.piJ = rc.productivityIndex;
                    a.piFg = rc.gasFraction;
                    found = true;
                    break;
                }
            if (!found)
                cfFatal("transient: annulus '" + ac.name + "' takes its influx"
                        " from unknown reservoir '" + ac.reservoirName + "'");
        }
        double z = 0.0;
        for (const TransientAnnulusSegment& sg : ac.segments)
        {
            if (!(sg.outerD > 0))
                cfFatal("transient: annulus '" + ac.name + "' segment has a"
                        " non-positive outerD");
            if (sg.innerD < 0)
                cfFatal("transient: annulus '" + ac.name + "' segment has a"
                        " negative innerD");
            if (sg.innerD >= sg.outerD)
                cfFatal("transient: annulus '" + ac.name + "' segment declares"
                        " innerD >= outerD: the annulus has no bore");
            if (!(sg.length > 0))
                cfFatal("transient: annulus '" + ac.name + "' segment has a"
                        " non-positive length");
            if (sg.roughness < 0)
                cfFatal("transient: annulus '" + ac.name + "' segment has a"
                        " negative roughness");
            if (!(sg.initialGasFraction >= 0 && sg.initialGasFraction < 1))
                cfFatal("transient: annulus '" + ac.name + "' segment"
                        " initialGasFraction must be in [0,1)");
            AnnulusCell cell;
            cell.area = 0.25 * M_PI * (sg.outerD * sg.outerD
                                      - sg.innerD * sg.innerD);
            cell.de = sg.outerD - sg.innerD;
            cell.length = sg.length;
            cell.roughness = sg.roughness;
            cell.z = z + 0.5 * sg.length;
            z += sg.length;
            // The declared holdup seeds the hydrostatic profile; the march
            // then carries the gas as standard volume (pV = const).
            cell.alphaG = sg.initialGasFraction;
            a.cells.push_back(cell);
        }
        annuli_.push_back(a);
    }
    for (const TransientBopConfig& bc : c.bops)
    {
        if (annuli_.empty())
            cfFatal("transient: bop '" + bc.name + "' without annulus{}: a ram"
                    " needs a column to seal");
        std::size_t idx = annuli_.size();
        for (std::size_t i = 0; i < annuli_.size(); ++i)
            if (annuli_[i].name == bc.annulusName) { idx = i; break; }
        if (idx == annuli_.size())
            cfFatal("transient: bop '" + bc.name + "' targets unknown annulus '"
                    + bc.annulusName + "'");
        if (annuli_[idx].bopIndex >= 0)
            cfFatal("transient: annulus '" + bc.annulusName + "' carries two"
                    " rams: one BOP per column");
        if (bc.closeTime < 0)
            cfFatal("transient: bop '" + bc.name + "' closeTime must be >= 0"
                    " (the march starts at t = 0)");
        if (bc.strokeTime < 0)
            cfFatal("transient: bop '" + bc.name + "' strokeTime must be >= 0"
                    " (0 is the instant step)");
        if (bc.openKv < 0 || bc.closedKv < 0)
            cfFatal("transient: bop '" + bc.name + "' Kv must be >= 0");
        if (bc.sealPressure < 0)
            cfFatal("transient: bop '" + bc.name + "' sealPressure must be"
                    " >= 0");
        BopDyn b;
        b.name = bc.name;
        b.annulusIndex = idx;
        b.closeTime = bc.closeTime;
        b.strokeTime = bc.strokeTime;
        b.openKv = bc.openKv;
        b.closedKv = bc.closedKv;
        b.sealPressure = bc.sealPressure;
        annuli_[idx].bopIndex = static_cast<int>(bops_.size());
        bops_.push_back(b);
    }

    // Seed the inventory: the declared holdups price the initial hydrostatic
    // profile at rest (q = 0), and the gas is booked as standard volume so the
    // march conserves it exactly. Then evaluate the t = 0 readout.
    for (AnnulusDyn& a : annuli_)
    {
        const std::size_t n = a.cells.size();
        double pf = a.pSurface;
        if (a.bopIndex >= 0) pf += bops_[static_cast<std::size_t>(a.bopIndex)]
                                     .sealPressure;
        for (std::size_t k = n; k-- > 0;)
        {
            AnnulusCell& c = a.cells[k];
            const double rhoM = c.alphaG * a.rhoG + (1.0 - c.alphaG) * fluid_.rho;
            const double head = rhoM * kGravity * c.length;
            c.p = pf + 0.5 * head;
            pf += head;
        }
        a.pTop = a.pSurface
               + (a.bopIndex >= 0
                      ? bops_[static_cast<std::size_t>(a.bopIndex)].sealPressure
                      : 0.0);
        for (AnnulusCell& c : a.cells)
            c.vs = c.alphaG * c.p * c.area * c.length;
    }
    if (!annuli_.empty()) annulusStep(0.0);

    // 5.474 (F2): resolve the network-level control loops (netControl{}).
    // A target that names no node / pipe, an actuator with no pipe, an
    // actuator that already carries a pipe-level controller, or two loops
    // driving the same actuator are all loud refusals: the dispatch must be
    // unambiguous, and an undeclared case leaves netControls_ empty so the
    // step is bit-identical.
    for (const TransientNetControlConfig& lc : c.netControls)
    {
        NetControlDyn d;
        d.cfg = lc;
        d.opening = lc.initial;
        if (lc.measureKind == 0)
        {
            for (std::size_t i = 0; i < nodes_.size(); ++i)
                if (net_.nodeNames[i] == lc.targetName)
                {
                    d.targetIndex = static_cast<int>(i);
                    break;
                }
            if (d.targetIndex < 0)
                cfFatal("transient: netControl loop '" + lc.name
                        + "' target '" + lc.targetName
                        + "' names no node of the case");
        }
        else
        {
            for (std::size_t k = 0; k < pipeNames_.size(); ++k)
                if (pipeNames_[k] == lc.targetName)
                {
                    d.targetIndex = static_cast<int>(k);
                    break;
                }
            if (d.targetIndex < 0)
                cfFatal("transient: netControl loop '" + lc.name
                        + "' target '" + lc.targetName
                        + "' names no pipe of the case");
        }
        for (std::size_t k = 0; k < pipeNames_.size(); ++k)
            if (pipeNames_[k] == lc.actuatorName)
            {
                d.actuatorIndex = static_cast<int>(k);
                break;
            }
        if (d.actuatorIndex < 0)
            cfFatal("transient: netControl loop '" + lc.name
                    + "' actuator '" + lc.actuatorName
                    + "' names no pipe of the case");
        if (pipes_[static_cast<std::size_t>(d.actuatorIndex)]
                .geo.controllerType != 0)
            cfFatal("transient: netControl loop '" + lc.name
                    + "' actuator '" + lc.actuatorName
                    + "' already carries a controllers{} loop: one actuator"
                      " cannot be driven by two laws");
        for (const NetControlDyn& other : netControls_)
            if (other.actuatorIndex == d.actuatorIndex)
                cfFatal("transient: netControl loops '" + other.cfg.name
                        + "' and '" + lc.name
                        + "' drive the same actuator '" + lc.actuatorName
                        + "': one actuator, one loop");
        netControls_.push_back(d);
    }
    // 5.475 (G2): capture the initial free-node inventory for the global
    // mass ledger (report-only; fixed nodes are infinite boundaries).
    for (const NodeDyn& nd : nodes_)
        if (!nd.fixed) initialInventory_ += nd.vL + nd.vH;

    // 5.476 (OLGA-keys / OPTIONS STEADYSTATE): the opt-in steady hydraulic
    // pre-processor runs last, once every node, pipe and source is in place,
    // and overwrites only the initial pressures / pipe rates.
    if (c.steadyStateInit) steadyStatePreprocess(c);
}

// 5.476 (OLGA-keys / OPTIONS STEADYSTATE): the steady hydraulic pre-processor
// INITIAL VALUE function described by the OLGA STEADYSTATE key. It solves the
// same topology as a steady network and loads the answer as the transient's
// initial state (node pressures and pipe rates). The supported subset is the
// plain single-phase hydraulic network: fixed/free nodes, geometry pipes
// (length, diameter, roughness, elevation) and constant sources. Devices,
// schedules, controllers, valves, rheology, pigs, leaks, tracers' active
// boundaries and all well-control blocks are refused loudly rather than being
// silently dropped. Temperature is NOT pre-processed: energy{} keeps its
// declared initial node temperatures (documented boundary). Absent the
// `options { steadyState ON; }` declaration this function never runs and every
// trace is byte-identical.
void TransientNetwork::steadyStatePreprocess(const TransientCase& c)
{
    if (!c.chokes.empty() || !c.sssvs.empty() || !c.esps.empty()
        || !c.machs.empty()
        || !c.reservoirs.empty() || !c.stations.empty()
        || !c.annulus.empty() || !c.bops.empty()
        || !c.netControls.empty() || !c.sourceSchedules.empty())
        cfFatal("transient: options steadyState ON: the steady pre-processor"
                " supports only the plain single-phase network (fixed/free"
                " nodes, geometry pipes, constant sources); chokes/valves,"
                " sssv, esp, stationMach, reservoirs, station vessels,"
                " annulus/bop, sourceSchedule and"
                " netControl are a recorded boundary");
    for (const TransientSource& s : c.sources)
        if (s.start >= 0.0 || s.reopenStart >= 0.0 || s.useTable
            || s.shutInT0 >= 0.0)
            cfFatal("transient: options steadyState ON: source '" + s.name
                    + "' carries a schedule; the steady pre-processor accepts"
                    " only constant sources (start >= 0 / sourceSchedule /"
                    " shutIn are a recorded boundary)");
    for (const TransientPipeConfig& pc : c.pipes)
        if (pc.valveK != 0.0 || pc.valveCloseStart >= 0.0
            || pc.valveOpenStart >= 0.0 || pc.valveEventsOn
            || pc.coupledResistance != 0.0 || pc.flowIndex != 0.0
            || pc.consistency != 0.0 || pc.yieldStress != 0.0
            || pc.gelStrength != 0.0 || pc.creepRate != 0.0
            || pc.betaIn != 1.0 || pc.betaOut != 1.0 || pc.piggingOn
            || pc.leakOn || pc.controllerType != 0)
            cfFatal("transient: options steadyState ON: pipe '" + pc.name
                    + "' carries a valve/controller/rheology/pig/leak or"
                      " schedule declaration; the steady pre-processor accepts"
                      " only geometry pipes (length, diameter, roughness,"
                      " elevation)");
    OneDNetwork steadyNet = net_;
    steadyNet.fluid = fluid_;
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        if (nodes_[i].fixed)
            steadyNet.nodePressureFixed[i] = nodes_[i].pPrev;
        else
            steadyNet.nodePressureFixed[i] =
                std::numeric_limits<double>::quiet_NaN();
        steadyNet.nodeExternalRate[i] = nodes_[i].source;
    }
    SteadyControls ctl;
    ctl.maxIter = 200;
    ctl.tol = 1e-10;
    const SteadyNetworkResult res = solveSteadyNetwork(steadyNet, ctl);
    if (!res.converged)
        cfFatal("transient: options steadyState ON: the steady pre-processor"
                " did not converge");
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        nodes_[i].pPrev = res.nodePressure[i];
        p_[i] = res.nodePressure[i];
    }
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        pipes_[k].qPrev = res.pipeFlows[k].flowRate;
        q_[k] = res.pipeFlows[k].flowRate;
    }
}

std::vector<NetControlReadout> TransientNetwork::netControlReadouts() const
{
    std::vector<NetControlReadout> out;
    out.reserve(netControls_.size());
    for (const NetControlDyn& d : netControls_)
    {
        NetControlReadout o;
        o.name = d.cfg.name;
        o.measured = d.cfg.measureKind == 0
                         ? nodes_[static_cast<std::size_t>(d.targetIndex)].pPrev
                         : pipes_[static_cast<std::size_t>(d.targetIndex)].qPrev;
        o.setpoint = d.cfg.setpoint;
        o.error = d.cfg.action * (d.cfg.setpoint - o.measured);
        o.opening = d.opening;
        out.push_back(o);
    }
    return out;
}

std::vector<ReservoirReadout> TransientNetwork::reservoirReadouts() const
{
    std::vector<ReservoirReadout> out;
    out.reserve(reservoirs_.size());
    for (const ReservoirEntry& r : reservoirs_)
    {
        ReservoirReadout o;
        o.name = r.name;
        o.nodeName = net_.nodeNames[r.nodeIndex];
        o.pressure = r.pressure;
        o.nodePressure = p_[r.nodeIndex];
        o.influx = std::max(r.J * (r.pressure - p_[r.nodeIndex]), 0.0);
        o.gasInflux = o.influx * r.gasFraction;
        o.volume = r.volume;
        o.gasVolume = r.gasVolume;
        o.underbalance = r.pressure - p_[r.nodeIndex];
        o.underbalanced = p_[r.nodeIndex] < r.pressure;
        o.killMudWeight = r.pressure / (kGravity * r.depth);
        o.sidpp = r.pressure - fluid_.rho * kGravity * r.depth;
        o.depleting = r.depleting;
        o.storage = r.storage;
        out.push_back(o);
    }
    return out;
}

// 5.535 (STATIONVES): the station-vessel readout, one entry per declared
// vessel, read from the committed state the march already carries (the level,
// holdup and rates the last committed step booked). Empty when the case
// declares no station{} block, so an undeclared run prints nothing new.
std::vector<StationReadout> TransientNetwork::stationReadouts() const
{
    std::vector<StationReadout> out;
    out.reserve(stations_.size());
    for (const StationEntry& st : stations_)
    {
        const NodeDyn& nd = nodes_[st.nodeIndex];
        StationReadout o;
        o.name = st.cfg.name;
        o.nodeName = net_.nodeNames[st.nodeIndex];
        o.level = st.level;
        o.liquidVolume = nd.vL;
        o.gasVolume = nd.volume - nd.vL - nd.vH;
        o.qLiq = st.qLiq;
        o.qGas = st.qGas;
        o.qCarry = st.qCarry;
        o.cumLiq = st.cumLiq;
        o.cumGas = st.cumGas;
        o.cumCarry = st.cumCarry;
        o.alarm = st.cfg.hasTrip && st.level >= st.cfg.tripLevel;
        o.tripped = st.tripped;
        out.push_back(o);
    }
    return out;
}

// 5.226: one explicit Euler march of every annulus column. The scheme is
// closed form in the case's own numbers, so a checker re-derives it without
// reading any kernel state:
//
//   pBot   = node pressure (committed) or the declared bottomPressure
//   q      = influx, or J*max(p_res - pBot, 0) for a reservoir-fed column;
//            a sealed ram (kv == 0) stops the string: q = 0
//   alphaG = clamp(vs / (p * A * L), 0, 1)          [pV = const expansion]
//   rhoM   = alphaG rhoG + (1 - alphaG) rhoL
//   vM     = q / A
//   dpf    = f rhoM |vM| vM L / (2 De),  f = declared or Churchill(rr = e/De)
//   pTopFace = pSurface (+ sealPressure + (q/kv)^2 under a ram)
//   p[cell]  = face pressure stepped down by head + signed friction
//   vG     = vM + vdrift (1 - alphaG)               [graded drift-flux slip]
//   flux   = vG * vs / L                            [upwind, A*alpha*p = vs/L]
//   vs[k] += dt (flux_in - flux_out), the boundary fluxes being the influx's
//   gas share at the bottom and the top holdup's share of the vented rate.
//
// Nothing here writes a node, a pipe row or a rate: the column is the
// distributed companion of the 5.185 lumped readout, not a coupled phase.
void TransientNetwork::annulusStep(double dt)
{
    if (annuli_.empty()) return;
    bopStep(t_ + dt);
    for (AnnulusDyn& a : annuli_)
    {
        const std::size_t n = a.cells.size();
        const double pBot = a.nodeIndex >= 0
            ? p_[static_cast<std::size_t>(a.nodeIndex)] : a.bottomPressure;
        double q = a.hasPi ? a.piJ * std::max(a.piPressure - pBot, 0.0)
                           : a.influx;
        if (a.bopIndex >= 0
            && bops_[static_cast<std::size_t>(a.bopIndex)].kv <= 0.0)
            q = 0.0; // a sealed ram stops the string
        const double fgIn = a.hasPi ? a.piFg : a.influxGasFraction;
        a.q = q;

        std::vector<double> alpha(n), rhoM(n), vM(n), dpf(n), flux(n);
        for (std::size_t k = 0; k < n; ++k)
        {
            const AnnulusCell& c = a.cells[k];
            const double vc = c.area * c.length;
            double al = (c.p > 0 && vc > 0) ? c.vs / (c.p * vc) : 0.0;
            al = std::min(std::max(al, 0.0), 1.0);
            alpha[k] = al;
            rhoM[k] = al * a.rhoG + (1.0 - al) * fluid_.rho;
            vM[k] = q / c.area;
            dpf[k] = 0.0;
            if (q != 0.0)
            {
                const double f = a.frictionFactor > 0
                    ? a.frictionFactor
                    : churchillFriction(
                          rhoM[k] * std::abs(vM[k]) * c.de / fluid_.mu,
                          c.roughness / c.de);
                dpf[k] = f * rhoM[k] * std::abs(vM[k]) * vM[k] * c.length
                       / (2.0 * c.de);
            }
        }

        // The ram sees the top face at the surface reference plus its seal
        // stand-in plus the drop it passes at this rate (q = kv sqrt(dp)
        // inverted); an open column without a ram vents at the reference.
        double pf = a.pSurface;
        if (a.bopIndex >= 0)
        {
            const BopDyn& b = bops_[static_cast<std::size_t>(a.bopIndex)];
            pf += b.sealPressure;
            if (b.kv > 0.0) pf += (q / b.kv) * (q / b.kv);
        }
        a.pTop = pf;
        for (std::size_t k = n; k-- > 0;)
        {
            AnnulusCell& c = a.cells[k];
            const double head = rhoM[k] * kGravity * c.length + dpf[k];
            c.p = pf + 0.5 * head;
            pf += head;
        }

        // Graded slip advection of the standard-volume inventory.
        for (std::size_t k = 0; k < n; ++k)
        {
            const AnnulusCell& c = a.cells[k];
            const double vG = vM[k] + a.drift * (1.0 - alpha[k]);
            flux[k] = vG * c.vs / c.length;
        }
        for (std::size_t k = 0; k < n; ++k)
        {
            AnnulusCell& c = a.cells[k];
            const double in = k == 0 ? q * fgIn * c.p : flux[k - 1];
            const double out = k + 1 == n ? q * alpha[k] * c.p : flux[k];
            c.vs += dt * (in - out);
            if (c.vs < 0.0) c.vs = 0.0; // a cell cannot give more than it holds
            const double vc = c.area * c.length;
            c.alphaG = (c.p > 0 && vc > 0)
                ? std::min(std::max(c.vs / (c.p * vc), 0.0), 1.0) : 0.0;
            c.vM = vM[k];
            c.dpf = dpf[k];
        }
        if (a.bopIndex >= 0)
            bops_[static_cast<std::size_t>(a.bopIndex)].q = q;
    }
}

// 5.226: the ram schedule at the implicit new time: the closure position and
// the flow coefficient the step's outflow law will read.
void TransientNetwork::bopStep(double tNew)
{
    for (BopDyn& b : bops_)
    {
        b.pos = bopPosAt(b.closeTime, b.strokeTime, tNew);
        b.kv = bopKvAt(b.openKv, b.closedKv, b.closeTime, b.strokeTime, tNew);
    }
}

std::vector<AnnulusSegReadout> TransientNetwork::annulusReadouts() const
{
    std::vector<AnnulusSegReadout> out;
    for (const AnnulusDyn& a : annuli_)
        for (std::size_t k = 0; k < a.cells.size(); ++k)
        {
            const AnnulusCell& c = a.cells[k];
            AnnulusSegReadout o;
            o.name = a.name;
            o.seg = static_cast<int>(k);
            o.z = c.z;
            o.alphaG = c.alphaG;
            o.vM = c.vM;
            o.p = c.p;
            o.T = a.temperature;
            o.dpf = c.dpf;
            out.push_back(o);
        }
    return out;
}

std::vector<BopReadout> TransientNetwork::bopReadouts() const
{
    std::vector<BopReadout> out;
    for (const BopDyn& b : bops_)
    {
        BopReadout o;
        o.name = b.name;
        o.t = t_;
        o.pos = b.pos;
        o.kv = b.kv;
        o.q = b.q;
        o.pTop = annuli_[b.annulusIndex].pTop;
        out.push_back(o);
    }
    return out;
}

const std::vector<std::string>& TransientNetwork::pipeNames() const
{
    return pipeNames_;
}

double TransientNetwork::solveStep(double dt)
{
    if (!(dt > 0)) cfFatal("transient: dt must be positive");
    const std::size_t nP = pipes_.size();
    const std::size_t nN = nodes_.size();
    std::size_t nFree = 0;
    for (const NodeDyn& d : nodes_)
        nFree = std::max(nFree, static_cast<std::size_t>(d.unk + 1));
    const std::size_t nEq = nP + nFree;

    std::vector<double> x(nEq);
    for (std::size_t k = 0; k < nP; ++k) x[k] = q_[k];
    for (std::size_t i = 0; i < nN; ++i)
        if (nodes_[i].unk >= 0)
            x[nP + static_cast<std::size_t>(nodes_[i].unk)] = p_[i];

    auto pressureOf = [&](label i) -> double
    {
        const NodeDyn& d = nodes_[static_cast<std::size_t>(i)];
        return d.fixed ? d.pPrev : x[nP + static_cast<std::size_t>(d.unk)];
    };

    std::vector<double> r(nEq);
    std::vector<std::vector<double>> J(nEq, std::vector<double>(nEq, 0.0));

    // valve K is evaluated at the implicit new time level t + dt and held
    // constant during the Newton solve. One of two schedules answers: the
    // opt-in multi-segment table when the case declared one, the
    // single-cycle ramps otherwise (the loader refuses declaring both).
    const double tNew = t_ + dt;
    std::vector<double> kv(nP);
    // E7a: the three elements are evaluated at the same implicit new time as
    // the valve. SSSV and choke are local loss coefficients and fold into kv;
    // the SSSV's seal is a Q = 0 latch; the ESP speed is a time-only state and
    // its head is quadratic in Q, so the head is recomputed from the iterate
    // inside the Newton loop and only its slope enters the diagonal.
    std::vector<char> sealed(nP, 0);
    std::vector<double> espN(nP, 0.0);
    // 5.537 (STMACH): the machine's time-only state (speed, running units)
    // and the step-entry antisurge recycle latch. The check valve's seal
    // reuses `sealed` (one wellbore element per pipe).
    std::vector<double> machN(nP, 0.0);
    std::vector<double> machU(nP, 0.0);
    std::vector<double> machRecycle(nP, 0.0);
    for (std::size_t k = 0; k < nP; ++k)
    {
        WellboreDyn& w = well_[k];
        kv[k] = pipes_[k].valveEventsOn
                    ? eventTableAt(pipes_[k].eventT, pipes_[k].eventK, tNew)
                    : valveKAt(pipes_[k].geo.valveK, pipes_[k].kClosed,
                               pipes_[k].closeStart, pipes_[k].closeEnd,
                               pipes_[k].openStart, pipes_[k].openEnd, tNew);
        if (w.kind == 1)
        {
            kv[k] += sssvKAt(w.openK, w.closedK, w.closeStart, w.closeEnd,
                             w.reopenStart, w.reopenEnd, tNew);
            sealed[k] = sssvSealed(w.closeStart, w.closeEnd, w.reopenStart, tNew)
                            ? 1 : 0;
        }
        else if (w.kind == 2)
        {
            kv[k] += w.extraK;
        }
        else if (w.kind == 3)
        {
            espN[k] = espSpeedAt(w.speed0, w.speedCmd, w.speedCmdTime,
                                 w.speedTau, tNew);
        }
        else if (w.kind == 4 || w.kind == 5)
        {
            // 5.537 (STMACH): speed by the same closed-form lag as the ESP,
            // running units from `running` or the runTime/runUnits table at
            // the implicit new time, antisurge recycle latched from the
            // committed rate, and the check-valve seal latched from the
            // committed pressures (all time/state-only at step entry, so a
            // re-solve of the same step answers identically).
            machN[k] = espSpeedAt(w.speed0, w.speedCmd, w.speedCmdTime,
                                  w.speedTau, tNew);
            machU[k] = w.hasRunTable ? eventTableAt(w.runT, w.runU, tNew)
                                     : w.runningDefault;
            if (w.kind == 5 && w.surgeFlow > 0)
            {
                const double hi = w.recycleMax > 0 ? w.recycleMax : 0.0;
                machRecycle[k] = std::min(std::max(
                    w.recycleGain * (w.surgeFlow - pipes_[k].qPrev), 0.0),
                    hi);
            }
            if (w.checkValve)
            {
                const NetworkPipe& geo = pipes_[k].geo;
                const double scale = w.kind == 4 ? fluid_.rho * kGravity : 1.0;
                const StationMachCurve mr0 = stationMachRise(
                    w.kind, w.machSeries, machU[k], machN[k], w.rise0,
                    w.rise1, w.qr, 0.0, machRecycle[k]);
                const double dp =
                    nodes_[static_cast<std::size_t>(geo.from)].pPrev
                    - nodes_[static_cast<std::size_t>(geo.to)].pPrev;
                const double grav = fluid_.rho * kGravity * geo.elevation;
                sealed[k] = dp - grav + scale * mr0.value <= 0.0 ? 1 : 0;
            }
        }
    }

    // ---- Increment 5: the controller family, latched at step entry. ----
    // Each declared controller is evaluated once from the state the step
    // starts in (the same latch idiom the held-wall and reservoir branches
    // use, so the Newton row stays differentiable), and its output -- a valve
    // opening in [0,1] -- folds into the pipe's local loss: a fully open
    // actuator (output 1) adds nothing, a shut one (output 0) adds a large
    // loss that drives the rate toward zero without a discontinuous Q = 0
    // latch. controllerType 0 (absent) leaves kv untouched, bit-identical.
    // A controller that declares no OLGA extension key (controllerModern
    // false) runs the pre-upgrade minimal law verbatim below; a modern one
    // runs the full keyinfo semantics: bias, [minSignal,maxSignal] clamp,
    // conditional integration against windup (WINDUP anchor), the ESD trip
    // latch with delay and reset (isTripped / timeOfTrip anchors), the PSV
    // direction and delay, and the actuator stroke ramp (maxChange,
    // openingTime / closingTime). Every persistent memory is written only in
    // commitStep from a latch set here, so a re-solve of the same step cannot
    // double-count an integral, a trip timer or a ramp.
    for (std::size_t k = 0; k < nP; ++k)
    {
        PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        if (geo.controllerType == 0) continue;
        if (!geo.controllerModern)
        {
            // ---- the minimal pre-upgrade family, verbatim ----
            double out = pd.ctrlOutput;
            if (geo.controllerType == 2)
            {
                // ESD: a step close. In Auto (mode 1) the trip holds the valve
                // shut; any other mode is a healthy loop, fully open.
                out = (geo.controllerMode == 1) ? 0.0 : 1.0;
            }
            else if (geo.controllerType == 3)
            {
                // PSV: relief opens above the setpoint pressure (read at the
                // pipe's from-node, the state the step starts in).
                const double p =
                    nodes_[static_cast<std::size_t>(geo.from)].pPrev;
                out = (p > geo.controllerSetpoint) ? 1.0 : 0.0;
            }
            else if (geo.controllerType == 1)
            {
                // PID: u = kp e + ki int e + kd de/dt on the pipe's own rate,
                // clamped to an opening in [0,1]. Auto (mode 1) runs the law;
                // every other mode (Manual / External / Freeze) holds the last
                // output, which is the minimal honest reading of a loop this
                // increment does not wire to an external signal.
                if (geo.controllerMode == 1)
                {
                    // Increment 5b: a cascade-connected PID runs on the
                    // committed cascade setpoint even in the minimal law.
                    const double e = (pd.ctrlHasExtSetpoint
                        ? pd.ctrlExtSetpoint : geo.controllerSetpoint) - pd.qPrev;
                    const double newInt = pd.ctrlIntegral + e * dt;
                    const double deriv = (e - pd.ctrlPrevErr) / dt;
                    double u = geo.controllerKp * e + geo.controllerKi * newInt
                             + geo.controllerKd * deriv;
                    if (u < 0.0) u = 0.0;
                    if (u > 1.0) u = 1.0;
                    out = u;
                    pd.ctrlErrLatch = e;
                    pd.ctrlIntLatch = newInt;
                }
            }
            pd.ctrlOutput = out;
            kv[k] += (1.0 - out) * 1.0e4;
            continue;
        }
        // ---- the full OLGA semantics (a keyinfo extension was declared) ----
        const double pFrom =
            nodes_[static_cast<std::size_t>(geo.from)].pPrev;
        // PMCAS: the moving average of the controller's primary / measured
        // variable (the OLGA PMCAS terminal, "moving averaged of primary
        // controller variable"). The gauge the law reads is type-dependent:
        // the pipe's own rate for a PID / cascade, the from-node pressure for
        // an ESD / PSV, and the declared measure for the signal family. The
        // average is taken over the committed trailing samples plus this raw
        // sample (a window of 1 is therefore the identity); the extended
        // buffer is latched and advanced in commitStep, so a re-solve of the
        // same step reads the same trailing window. An undeclared window (0)
        // leaves the raw gauge in place, bit for bit.
        const double rawPv = (geo.controllerType == 1 || geo.controllerType == 4)
            ? pd.qPrev
            : (geo.controllerType >= 5
                ? (geo.controllerMeasure == 1 ? pd.qPrev : pFrom)
                : pFrom);
        double pv = rawPv;
        if (geo.controllerPmcasWindow > 0)
        {
            std::vector<double> win = pd.ctrlPmcasBuf;
            win.push_back(rawPv);
            const std::size_t n =
                static_cast<std::size_t>(geo.controllerPmcasWindow);
            if (win.size() > n)
                win.erase(win.begin(), win.begin() + (win.size() - n));
            double s = 0.0;
            for (double v : win) s += v;
            pv = s / static_cast<double>(win.size());
            pd.ctrlPmcasBufLatch = std::move(win);
        }
        // ctrlout: latch the output surface at step entry. The gauge sample
        // exists whatever the mode (it is what the step started with); the
        // law's witnesses (error / integral / clamp / stroke / activation)
        // are zeroed here and written by the branch that runs them. The
        // setpoint is the loop's held variable: the cascade-connected PID's
        // effective setpoint, the declared one for the setpoint types, 0 for
        // the signal shapes that have no setpoint law (selector, scaler,
        // table, algebraic, override, manual, linear combination).
        pd.ctrlMeasRepLatch = rawPv;
        pd.ctrlPmcasRepLatch = pv;
        pd.ctrlErrRepLatch = 0;
        pd.ctrlIntRepLatch = 0;
        pd.ctrlSatRepLatch = false;
        pd.ctrlRateRepLatch = false;
        pd.ctrlActRepLatch = geo.controllerMode == 1;
        pd.ctrlSetpRepLatch = 0;
        if (geo.controllerType == 1)
            pd.ctrlSetpRepLatch = pd.ctrlHasExtSetpoint
                ? pd.ctrlExtSetpoint : geo.controllerSetpoint;
        else if (geo.controllerType == 2 || geo.controllerType == 3
              || geo.controllerType == 4 || geo.controllerType == 7
              || geo.controllerType == 10 || geo.controllerType == 13)
            pd.ctrlSetpRepLatch = geo.controllerSetpoint;
        if (geo.controllerType == 4)
        {
            // CASCADE: the output is the setpoint sent to the secondary's
            // SETPOINT terminal, never a valve on this pipe (no kv term).
            // Auto runs the PID law on the pipe's own rate; Manual sends the
            // declared manualOutput; External / Freeze hold the last sent
            // setpoint. A declared [minSetpoint,maxSetpoint] clamp acts as
            // the saturation witness for conditional integration in Auto.
            double sp;
            if (geo.controllerMode == 1)
            {
                const double e = geo.controllerSetpoint - pv;
                const double newInt = pd.ctrlIntegral + e * dt;
                const double deriv = (e - pd.ctrlPrevErr) / dt;
                sp = geo.controllerBias + geo.controllerKp * e
                   + geo.controllerKi * newInt + geo.controllerKd * deriv;
                bool saturated = false;
                if (geo.controllerSetpointClamp)
                {
                    saturated = sp < geo.controllerMinSetpoint
                             || sp > geo.controllerMaxSetpoint;
                }
                pd.ctrlErrLatch = e;
                pd.ctrlIntLatch = saturated ? pd.ctrlIntegral : newInt;
                pd.ctrlErrRepLatch = e;
                pd.ctrlIntRepLatch = pd.ctrlIntLatch;
            }
            else if (geo.controllerMode == 2)
                sp = geo.controllerManualOutput;
            else
                sp = pd.ctrlSetpointOut;
            const double spRaw = sp;
            if (geo.controllerSetpointClamp)
            {
                if (sp < geo.controllerMinSetpoint)
                    sp = geo.controllerMinSetpoint;
                if (sp > geo.controllerMaxSetpoint)
                    sp = geo.controllerMaxSetpoint;
            }
            pd.ctrlSatRepLatch = sp != spRaw;
            pd.ctrlSetpointOutLatch = sp;
            pd.ctrlOpeningLatch = sp; // the committed signal (report readout)
            pd.ctrlTrippedLatch = pd.ctrlTripped;
            pd.ctrlTripTimerLatch = pd.ctrlTripTimer;
            continue;
        }
        double target;
        if (geo.controllerMode == 1)
        {
            if (geo.controllerType == 1)
            {
                // PID Auto: raw = bias + kp e + ki int + kd de/dt, measured on
                // the pipe's own rate (the pre-upgrade qPrev gauge). When the
                // raw output leaves [minSignal,maxSignal] the clamp acts and
                // the step accumulates no integral (conditional integration,
                // the WINDUP anchor). Increment 5b: a cascade-connected PID
                // runs on the setpoint the cascade last committed (the
                // EXTERNALSETPOINT terminal), its own declared setpoint only
                // until the first cascade commit lands.
                const double effSp = pd.ctrlHasExtSetpoint
                    ? pd.ctrlExtSetpoint : geo.controllerSetpoint;
                const double e = effSp - pv;
                const double newInt = pd.ctrlIntegral + e * dt;
                const double deriv = (e - pd.ctrlPrevErr) / dt;
                double u = geo.controllerBias + geo.controllerKp * e
                         + geo.controllerKi * newInt + geo.controllerKd * deriv;
                bool saturated = u < geo.controllerMinSignal
                              || u > geo.controllerMaxSignal;
                if (u < geo.controllerMinSignal) u = geo.controllerMinSignal;
                if (u > geo.controllerMaxSignal) u = geo.controllerMaxSignal;
                target = u;
                pd.ctrlErrLatch = e;
                pd.ctrlIntLatch = saturated ? pd.ctrlIntegral : newInt;
                pd.ctrlErrRepLatch = e;
                pd.ctrlIntRepLatch = pd.ctrlIntLatch;
                pd.ctrlSatRepLatch = saturated;
            }
            else if (geo.controllerType == 2)
            {
                // ESD Auto: normally open (target maxSignal). The trip
                // condition (openMode above: p > setpoint; below: the
                // reverse) must hold for `delay` seconds; the latch then holds
                // the valve shut (target minSignal) until the pressure crosses
                // the reset threshold in the reverse direction.
                const bool above = geo.controllerOpenMode == 0;
                const bool over = above ? pv > geo.controllerSetpoint
                                         : pv < geo.controllerSetpoint;
                bool tripped = pd.ctrlTripped;
                double timer = pd.ctrlTripTimer;
                if (!tripped)
                {
                    timer = over ? timer + dt : 0.0;
                    if (over && timer >= geo.controllerDelay) tripped = true;
                }
                else
                {
                    const bool resetHit = above
                        ? pv < geo.controllerReset
                        : pv > geo.controllerReset;
                    if (resetHit) { tripped = false; timer = 0.0; }
                }
                pd.ctrlTrippedLatch = tripped;
                pd.ctrlTripTimerLatch = timer;
                pd.ctrlActRepLatch = tripped;
                pd.ctrlErrRepLatch = geo.controllerSetpoint - pv;
                target = tripped ? geo.controllerMinSignal
                                 : geo.controllerMaxSignal;
            }
            else if (geo.controllerType == 3)
            {
                // PSV Auto: closed (minSignal) until the relief condition
                // (openMode above: p > setpoint) has held for `delay` seconds,
                // then open (maxSignal); below reverses the direction. No trip
                // latch: the valve follows the condition back down.
                const bool above = geo.controllerOpenMode == 0;
                const bool over = above ? pv > geo.controllerSetpoint
                                         : pv < geo.controllerSetpoint;
                double timer = pd.ctrlTripTimer;
                timer = over ? timer + dt : 0.0;
                pd.ctrlTripTimerLatch = timer;
                pd.ctrlTrippedLatch = pd.ctrlTripped;
                pd.ctrlActRepLatch = over && timer >= geo.controllerDelay;
                pd.ctrlErrRepLatch = geo.controllerSetpoint - pv;
                target = (over && timer >= geo.controllerDelay)
                    ? geo.controllerMaxSignal : geo.controllerMinSignal;
            }
            else if (geo.controllerType >= 5)
            {
                // Increment 5b signal family, Auto: the measured input is the
                // from-node pressure or the pipe's own rate (`measure`), the
                // output is a signal in [minSignal,maxSignal] that actuates
                // this pipe's valve through the shared ramp below.
                const double meas = pv;
                pd.ctrlTrippedLatch = pd.ctrlTripped;
                pd.ctrlTripTimerLatch = pd.ctrlTripTimer;
                if (geo.controllerType == 5)
                {
                    // SELECTOR: the active sub-controller's committed signal.
                    // While HIGH is active a measurement below lowLimit
                    // switches to LOW; while LOW is active a measurement above
                    // highLimit switches back to HIGH (the LOWLIMIT /
                    // HIGHLIMIT keys, tested against the SUBCON signals' gauge
                    // this pipe reads).
                    bool high = pd.ctrlSelHigh;
                    if (geo.controllerHasLimits)
                    {
                        if (high && meas < geo.controllerLowLimit)
                            high = false;
                        else if (!high && meas > geo.controllerHighLimit)
                            high = true;
                    }
                    pd.ctrlSelHighLatch = high;
                    const double hi = pipes_[static_cast<std::size_t>(
                        pd.ctrlRefA)].ctrlOutput;
                    const double lo = pipes_[static_cast<std::size_t>(
                        pd.ctrlRefB)].ctrlOutput;
                    target = high ? hi : lo;
                }
                else if (geo.controllerType == 6)
                {
                    // SCALER: the measured signal maps linearly from the
                    // declared input range [lowLimit,highLimit] onto the
                    // output range [minSignal,maxSignal] and clamps at the
                    // ends -- the signal-conditioning block.
                    const double span = geo.controllerHighLimit
                                      - geo.controllerLowLimit;
                    double u = geo.controllerMinSignal
                        + (meas - geo.controllerLowLimit) / span
                        * (geo.controllerMaxSignal - geo.controllerMinSignal);
                    if (u < geo.controllerMinSignal)
                        u = geo.controllerMinSignal;
                    if (u > geo.controllerMaxSignal)
                        u = geo.controllerMaxSignal;
                    target = u;
                }
                else if (geo.controllerType == 7)
                {
                    // SWITCH: a comparator. The measured signal above (or
                    // below, openMode) the setpoint drives the output to
                    // maxSignal, the other side to minSignal -- no delay, no
                    // latch: the SwitchController keyinfo has neither.
                    const bool over = geo.controllerOpenMode == 0
                        ? meas > geo.controllerSetpoint
                        : meas < geo.controllerSetpoint;
                    pd.ctrlErrRepLatch = geo.controllerSetpoint - meas;
                    target = over ? geo.controllerMaxSignal
                                  : geo.controllerMinSignal;
                }
                else if (geo.controllerType == 8)
                {
                    // ALGEBRAIC: one VARIABLEFUNCTION operator on the measured
                    // signal (the first INPSIG) and, when declared, the
                    // committed signal of one more controller (the second).
                    const double b = pd.ctrlRefA >= 0
                        ? pipes_[static_cast<std::size_t>(
                              pd.ctrlRefA)].ctrlOutput : meas;
                    target = evalControllerFunction(geo.controllerFunction,
                                                    meas, b,
                                                    geo.controllerMinSignal,
                                                    geo.controllerMaxSignal);
                }
                else if (geo.controllerType == 9)
                {
                    // OVERRIDE: the extreme of the two sub-controllers'
                    // committed signals, SELECTIONMODE low (default) takes the
                    // minimum, high the maximum. No hysteresis and no branch
                    // latch: the arbitration is re-taken every step from the
                    // signals themselves (the selector's LOWLIMIT/HIGHLIMIT
                    // switching is a different family's law).
                    const double a = pipes_[static_cast<std::size_t>(
                        pd.ctrlRefA)].ctrlOutput;
                    const double b = pipes_[static_cast<std::size_t>(
                        pd.ctrlRefB)].ctrlOutput;
                    target = geo.controllerSelectionMode == 0
                        ? (a < b ? a : b) : (a > b ? a : b);
                }
                else if (geo.controllerType == 10)
                {
                    // ASC: the anti-surge dual-slope proportional. The
                    // deviation is the measurement past the setpoint; AMP1
                    // acts on the negative side, AMP2 on the positive (the
                    // keyinfo's own split), and a declared NORMRANGE divides
                    // the error first (a normalised controller). Purely
                    // proportional: the keyinfo's INTEGRALCONST /
                    // DERIVATIVECONST are not wired (§7.2), so no integral
                    // memory is latched.
                    const double dev = pv - geo.controllerSetpoint;
                    const double gain = dev < 0.0 ? geo.controllerAmp1
                                                  : geo.controllerAmp2;
                    const double norm = geo.controllerNormRange > 0.0
                        ? geo.controllerNormRange : 1.0;
                    pd.ctrlErrRepLatch = -dev;
                    target = geo.controllerBias + gain * (-dev) / norm;
                }
                else if (geo.controllerType == 11)
                {
                    // MANUAL: the declared output is the signal -- the loop
                    // computes nothing. RANGECHECK (default OFF) alone decides
                    // whether [minSignal,maxSignal] clamps it; the shared
                    // clamp below is skipped when the check is off.
                    target = geo.controllerManualOutput;
                }
                else if (geo.controllerType == 12)
                {
                    // TABLE: the measured signal reads the declared (x,y)
                    // table -- piecewise linear between nodes, clamped
                    // outside the ends -- and BIAS is added to the readout
                    // (the keyinfo's initial output signal).
                    target = tableInterp(geo.controllerTableX,
                                         geo.controllerTableY, meas)
                           + geo.controllerBias;
                }
                else if (geo.controllerType == 13)
                {
                    // STD: the setpoint is a STANDARD volumetric flow, so the
                    // gauge is the pipe's rate converted by mass conservation
                    // (q * rho / rhoSurface) and scaled to the declared
                    // OUTPUTUNIT. The law is the PID form (bias + kp e + ki
                    // int + kd de/dt) with the same conditional integration
                    // on saturation as the PID; the integral memory advances
                    // in commitStep like types 1 and 4.
                    const double unit = geo.controllerOutputUnit == 1
                        ? 3600.0 : (geo.controllerOutputUnit == 2
                                    ? 86400.0 : 1.0);
                    const double qStd = meas * fluid_.rho
                                      / geo.controllerRhoSurface * unit;
                    const double e = geo.controllerSetpoint - qStd;
                    const double newInt = pd.ctrlIntegral + e * dt;
                    const double deriv = (e - pd.ctrlPrevErr) / dt;
                    double u = geo.controllerBias + geo.controllerKp * e
                             + geo.controllerKi * newInt
                             + geo.controllerKd * deriv;
                    const bool saturated = u < geo.controllerMinSignal
                                        || u > geo.controllerMaxSignal;
                    pd.ctrlErrLatch = e;
                    pd.ctrlIntLatch = saturated ? pd.ctrlIntegral : newInt;
                    pd.ctrlErrRepLatch = e;
                    pd.ctrlIntRepLatch = pd.ctrlIntLatch;
                    target = u;
                }
                else
                {
                    // LINEARCOMBINATION: bias plus the declared weights on the
                    // own measure and the sub-controllers' committed signals
                    // (coefficients beyond the wired inputs are inert; the
                    // loader caps the list at three).
                    double u = geo.controllerBias;
                    if (!geo.controllerCoefficients.empty())
                        u += geo.controllerCoefficients[0] * meas;
                    if (geo.controllerCoefficients.size() > 1
                        && pd.ctrlRefA >= 0)
                        u += geo.controllerCoefficients[1]
                           * pipes_[static_cast<std::size_t>(
                                 pd.ctrlRefA)].ctrlOutput;
                    if (geo.controllerCoefficients.size() > 2
                        && pd.ctrlRefB >= 0)
                        u += geo.controllerCoefficients[2]
                           * pipes_[static_cast<std::size_t>(
                                 pd.ctrlRefB)].ctrlOutput;
                    target = u;
                }
                const double tRaw = target;
                if (!(geo.controllerType == 11 && !geo.controllerRangeCheck))
                {
                    if (target < geo.controllerMinSignal)
                        target = geo.controllerMinSignal;
                    if (target > geo.controllerMaxSignal)
                        target = geo.controllerMaxSignal;
                }
                pd.ctrlSatRepLatch = target != tRaw;
            }
        }
        else if (geo.controllerMode == 2)
        {
            // Manual: the declared manual output is the target.
            target = geo.controllerManualOutput;
        }
        else
        {
            // External signal / External setpoint / Freeze: hold the last
            // committed opening (the loop's external feed is not wired).
            target = pd.ctrlOutput;
        }
        // Actuator stroke: the opening moves toward the target at no more than
        // maxChange per second and no faster than the travel time allows
        // (dt/openingTime to open, dt/closingTime to close). No actuator key
        // declared means no ramp: the opening jumps to the target.
        double opening = target;
        if (geo.controllerActuatorOn)
        {
            double step = geo.controllerMaxChange * dt;
            const double travel = target > pd.ctrlOutput
                ? dt / geo.controllerOpeningTime
                : dt / geo.controllerClosingTime;
            if (travel < step) step = travel;
            double d = target - pd.ctrlOutput;
            if (d > step) d = step;
            if (d < -step) d = -step;
            opening = pd.ctrlOutput + d;
            // The stroke witness: the ramp cut the demanded move short.
            pd.ctrlRateRepLatch = d != target - pd.ctrlOutput;
        }
        pd.ctrlOpeningLatch = opening;
        kv[k] += (1.0 - opening) * 1.0e4;
    }

    // ---- 5.474 (F2): the network-level control loops. ----------------------
    // Evaluated once from the state the step starts in (the same latch idiom
    // the pipe controllers obey), measuring a node pressure or a pipe flow
    // and folding the clamped PID output into the actuator pipe's valve
    // loss exactly like the controllers{} fold above. Persistent memories
    // advance only in commitStep from the latches set here, so a re-solved
    // step (stepRecompute) cannot double-count an integral.
    for (NetControlDyn& d : netControls_)
    {
        const double measured =
            d.cfg.measureKind == 0
                ? nodes_[static_cast<std::size_t>(d.targetIndex)].pPrev
                : pipes_[static_cast<std::size_t>(d.targetIndex)].qPrev;
        const double e = d.cfg.action * (d.cfg.setpoint - measured);
        const double newInt = d.integral + e * dt;
        const double deriv = (e - d.prevErr) / dt;
        double u = d.cfg.kp * e + d.cfg.ki * newInt + d.cfg.kd * deriv;
        // conditional integration against windup (the WINDUP anchor of the
        // modern controller family): a clamped output accumulates no
        // integral, so the loop can leave saturation without unwinding
        const bool saturated =
            u < d.cfg.minSignal || u > d.cfg.maxSignal;
        if (u < d.cfg.minSignal) u = d.cfg.minSignal;
        if (u > d.cfg.maxSignal) u = d.cfg.maxSignal;
        d.measLatch = measured;
        d.errLatch = e;
        d.intLatch = saturated ? d.integral : newInt;
        d.openingLatch = u;
        kv[static_cast<std::size_t>(d.actuatorIndex)] += (1.0 - u) * 1.0e4;
    }

    // source rate at the same implicit new time level; reset-then-sum so a
    // node with multiple scheduled sources sees their sum (not a carry-over).
    // Each entry reads its own kind of schedule: the multi-segment table or
    // the single-cycle ramp, never both (the loader refuses the overlap).
    // The liquid share is booked per entry (sum q_i * f_i): each source's own
    // declared fraction prices its own contribution, so a node fed by
    // sources with different fractions no longer runs them all through the
    // last declaration's number.
    for (const SourceEntry& e : sourceEntries_)
    {
        nodes_[e.nodeIndex].source = 0.0;
        nodes_[e.nodeIndex].sourceLiquid = 0.0;
    }
    for (const SourceEntry& e : sourceEntries_)
    {
        const double q =
            e.eventsOn ? eventTableAt(e.eventT, e.eventRate, tNew)
                       : sourceRateAt(e.rate, e.openRate, e.start, e.end,
                                      e.reopenStart, e.reopenEnd, tNew);
        nodes_[e.nodeIndex].source += q;
        nodes_[e.nodeIndex].sourceLiquid += q * e.fraction;
    }

    double maxRel = 0;

    // 5.185: the one-sided inflow law is latched at step entry, the same idiom
    // the held-wall branch uses. A shut-in well crossing p_res must not have
    // the law flip under the Newton iterate, and a latched branch keeps the
    // node row linear in the pressure.
    for (ReservoirEntry& e : reservoirs_)
        e.active = nodes_[e.nodeIndex].pPrev < e.pressure;

    // 5.535 (STATIONVES): station-vessel step-entry latches. The liquid
    // off-take reads the committed level L = vL / area, and the high-level
    // trip reads the same committed level, so the whole step is solved with
    // one fixed off-take rate and one fixed trip state; a re-solved step sees
    // the identical law.
    for (StationEntry& st : stations_)
    {
        const NodeDyn& nd = nodes_[st.nodeIndex];
        const double L = nd.vL / st.cfg.area;
        double q = 0.0;
        if (st.cfg.hasLiquid)
        {
            if (st.cfg.levelModel)
            {
                const double u = st.cfg.gain * (L - st.cfg.setpoint);
                q = u > 0 ? (u < st.cfg.maxRate ? u : st.cfg.maxRate) : 0.0;
            }
            else
                q = L > st.cfg.deadband ? st.cfg.drainRate : 0.0;
        }
        st.qLiqLatch = q;
        st.tripLatch = st.tripped
                    || (st.cfg.hasTrip && L >= st.cfg.tripLevel);
    }

    // 5.49: which yielded pipes the static wall is holding, decided once at the
    // start of the step from the state the step starts in. Latching it here
    // rather than asking the Newton loop every pass is what keeps the switch
    // from oscillating: the drive a held pipe sees depends on the node
    // pressures the same solve is moving, so an unratcheted test could flip the
    // row between `Q = 0` and the moving-wall law inside one time step.
    for (std::size_t k = 0; k < nP; ++k)
    {
        PipeDyn& pd = pipes_[k];
        const double drive = drivePa(pd.geo, fluid_, pressureOf(pd.geo.from),
                                      pressureOf(pd.geo.to));
        pd.driveLatch = drive;
        // 5.74: a pipe on the creep branch stays on it (its qPrev is not 0,
        // but it is at rest) -- the rest test takes the latched branch as the
        // rest witness.
        pd.held = holdsStatic(pd.geo, pd.qPrev, drive, pd.tRest,
                              pd.gelStrength, pd.gelTime, pd.held);
    }

    for (int newton = 0; newton < gates::transientNewtonMaxIter; ++newton)
    {
        for (double& v : r) v = 0;
        for (auto& row : J) std::fill(row.begin(), row.end(), 0.0);
        maxRel = 0;

        for (std::size_t k = 0; k < nP; ++k)
        {
            PipeDyn& pd = pipes_[k];
            // E7a: a sealed SSSV overrides every wall branch -- its row is
            // Q = 0 with no loss law read, exactly like a held pipe but with
            // no creep and no release until the declared reopen time.
            if (sealed[k])
            {
                x[k] = 0;
                r[k] = 0;
                J[k][k] = 1.0;
                continue;
            }
            const double pF = pressureOf(pd.geo.from);
            const double pT = pressureOf(pd.geo.to);
            const double dp = pF - pT;
            const double grav = fluid_.rho * kGravity * pd.geo.elevation;
            // A coupled pipe's friction is its partner's statement, not ours:
            // the detailed model already reports the whole drop of that region,
            // so adding this pipe's own Churchill friction on top would charge
            // the network twice for the same wall. It stays linear in Q because
            // the interface refreshes the coefficient every pass. Gravity and
            // the region's inertance stay on the 1D side - the partner is asked
            // for a drop at an instant, not for the fluid's momentum; `inertia`
            // is the pipe's own rho*L/A unless the interface measured the
            // region's and handed the number back (setCoupledInertia).
            const double R = pd.geo.coupledResistance;
            // 5.49: the static branch, in its two shapes. Either the wall was
            // already holding this pipe at the start of the step (`pd.held`,
            // latched above), or the drive on offer now is below the threshold
            // and the iterate has carried the rate through zero -- which the
            // moving-wall law alone answers with a reverse flow the same size,
            // because `dp_wall` is odd and never drops below the threshold.
            // Both are stated the same way: the row becomes `Q = 0`. Its own
            // columns into the node pressures go away with it -- a held pipe
            // does not answer to the drive, it refuses it -- while the node rows
            // keep their entries in this pipe's column, so continuity still sees
            // the forced zero and the volume a held pipe occupies stays sealed.
            const double drive = dp - grav;
            const bool crossing = pd.geo.yieldStress > 0 && pd.qPrev != 0
                               && std::abs(drive) <= yieldThresholdPa(pd.geo)
                               && x[k] * pd.qPrev <= 0.0;
            if (pd.held || crossing)
            {
                // 5.74: the held row is Q = 0 unless the case declared a
                // sub-threshold creep rate -- then the bi-viscosity branch
                // answers with a very stiff Newtonian row,
                //     q = pi d^4 drive / (128 mu_eff L),
                // mu_eff = mu + tau0/gamma_dot_c, built on the LATCHED drive
                // (a forced value like Q = 0, not a live law). The static
                // wall supplies the threshold minus |drive|; continuity sees
                // the creep rate instead of a sealed zero. A crossing pipe
                // parks at Q = 0 even with creep declared: it stops, and
                // joins the creep branch from the next step's latch.
                if (pd.held && pd.creeps && !crossing)
                {
                    const double muEff = fluid_.mu
                                       + pd.geo.yieldStress / pd.creepRate;
                    x[k] = M_PI * std::pow(pd.geo.diameter, 4)
                         * pd.driveLatch / (128.0 * muEff * pd.geo.length);
                }
                else
                {
                    x[k] = 0;
                }
                r[k] = 0;
                J[k][k] = 1.0;
                continue;
            }
            const double fr = R > 0
                                  ? R * x[k]
                                  : frictionDp(pd.geo, fluid_, x[k], drive);
            const double slope = R > 0
                                    ? 1.0 / R
                                    : frictionSlope(pd.geo, fluid_, x[k], drive);
            const double ar = pipeArea(pd.geo.diameter);
            const double vd = kv[k] * fluid_.rho * std::abs(x[k]) * x[k]
                            / (2.0 * ar * ar);
            // The same shape of term as the valve's, and the same kind of
            // statement: a partner region whose profile is fuller at one
            // station than at the other owes its momentum budget
            // `rho*(betaOut - betaIn)*|Q|*Q/A^2`, which is a momentum-flux
            // imbalance rather than a wall force, so it scales with Q^2 where
            // the resistance the interface installs scales with Q. Charging it
            // here is what lets the chord stop carrying it; zero leaves the row
            // exactly the equation it was before.
            const double cc = pd.convective * std::abs(x[k]) * x[k];
            // E7a: a declared ESP adds its head as a pressure rise along the
            // flow direction and the curve's (negative) slope to the diagonal,
            // so the implicit row stays well-posed at any q. Both are zero for
            // an undeclared pipe, bit-for-bit the pre-E7a row.
            const WellboreDyn& w = well_[k];
            double headPa = 0.0;
            double headSlope = 0.0;
            if (w.kind == 3)
            {
                headPa = fluid_.rho * kGravity
                       * espHeadAt(w.stages, w.h0, w.hq, w.qr, x[k], espN[k]);
                headSlope = -fluid_.rho * kGravity
                          * espHeadSlope(w.stages, w.h0, w.hq, w.qr, x[k]);
            }
            else if (w.kind == 4 || w.kind == 5)
            {
                // 5.537 (STMACH): a station pump/compressor charges its rise
                // along the flow direction with the live curve slope on the
                // Newton diagonal, the same shape as the 5.457 ESP row.
                const double scale = w.kind == 4 ? fluid_.rho * kGravity : 1.0;
                const StationMachCurve mr = stationMachRise(
                    w.kind, w.machSeries, machU[k], machN[k], w.rise0, w.rise1,
                    w.qr, x[k], machRecycle[k]);
                headPa = scale * mr.value;
                headSlope = -scale * mr.slope;
            }
            r[k] = pd.inertia / dt * (x[k] - pd.qPrev) - dp + grav + fr + vd + cc
                 - headPa;
            J[k][k] = pd.inertia / dt + slope
                    + kv[k] * fluid_.rho * std::abs(x[k]) / (ar * ar)
                    + 2.0 * pd.convective * std::abs(x[k]) + headSlope;
            const NodeDyn& nf = nodes_[static_cast<std::size_t>(pd.geo.from)];
            const NodeDyn& nb = nodes_[static_cast<std::size_t>(pd.geo.to)];
            if (!nf.fixed) J[k][nP + static_cast<std::size_t>(nf.unk)] -= 1.0;
            if (!nb.fixed) J[k][nP + static_cast<std::size_t>(nb.unk)] += 1.0;
            const double scale = pd.inertia / dt * std::max(std::abs(x[k]), std::abs(pd.qPrev))
                               + std::abs(dp) + std::abs(fr) + std::abs(vd)
                               + std::abs(cc) + std::abs(headPa) + 1.0;
            maxRel = std::max(maxRel, std::abs(r[k]) / scale);
        }

        for (std::size_t i = 0; i < nN; ++i)
        {
            const NodeDyn& nd = nodes_[i];
            if (nd.fixed) continue;
            const std::size_t e = nP + static_cast<std::size_t>(nd.unk);
            double sumIn = nd.source;
            // 5.185: the reservoir's PI inflow, implicit in the node pressure
            // (q = J (p_res - p) on the latched active branch; zero when the
            // node is overbalanced at the state the step started in).
            const int ri = nd.resIdx;
            const bool resOn = ri >= 0 && reservoirs_[static_cast<std::size_t>(ri)].active;
            if (resOn)
            {
                const ReservoirEntry& r = reservoirs_[static_cast<std::size_t>(ri)];
                sumIn += r.J * (r.pressure - x[e]);
            }
            // 5.535 (STATIONVES): the vessel's liquid off-take is the rate the
            // step-entry latch fixed from the committed level; its gas outlet
            // is a back-pressure valve: qG = conductance * max(p - pSet, 0),
            // piecewise linear in the live iterate, so the active branch's
            // slope is the exact Newton coefficient.
            const int si = nd.stationIdx;
            const StationEntry* st = si >= 0
                ? &stations_[static_cast<std::size_t>(si)] : nullptr;
            if (st != nullptr)
            {
                sumIn -= st->qLiqLatch;
                if (st->cfg.hasGas && !st->tripLatch)
                {
                    const double dpG = x[e] - st->cfg.gasPressure;
                    if (dpG > 0) sumIn -= st->cfg.gasConductance * dpG;
                }
            }
            for (std::size_t k = 0; k < nP; ++k)
            {
                if (pipes_[k].geo.to == static_cast<label>(i)) sumIn += x[k];
                if (pipes_[k].geo.from == static_cast<label>(i)) sumIn -= x[k];
            }
            const double stor = nd.bulk > 0 ? nd.volume / (nd.bulk * dt) * (x[e] - nd.pPrev) : 0.0;
            r[e] = stor - sumIn;
            if (nd.bulk > 0) J[e][e] = nd.volume / (nd.bulk * dt);
            if (resOn)
                J[e][e] += reservoirs_[static_cast<std::size_t>(ri)].J;
            // 5.535 (STATIONVES): the gas outlet's active-branch slope.
            if (st != nullptr && st->cfg.hasGas && !st->tripLatch
                && x[e] > st->cfg.gasPressure)
                J[e][e] += st->cfg.gasConductance;
            for (std::size_t k = 0; k < nP; ++k)
            {
                if (pipes_[k].geo.to == static_cast<label>(i)) J[e][k] -= 1.0;
                if (pipes_[k].geo.from == static_cast<label>(i)) J[e][k] += 1.0;
            }
            const double scale = std::abs(stor) + std::abs(sumIn) + 1.0;
            maxRel = std::max(maxRel, std::abs(r[e]) / scale);
        }

        if (maxRel < gates::transientNewtonGate) break;
        std::vector<double> negR(nEq);
        for (std::size_t i = 0; i < nEq; ++i) negR[i] = -r[i];
        detail::solveDenseLinear(J, negR);
        for (std::size_t i = 0; i < nEq; ++i) x[i] += negR[i];
    }

    // E7a: freeze the values the solved step actually used, for the report
    // lines the checker re-derives from the case text independently.
    for (std::size_t k = 0; k < nP; ++k)
    {
        WellboreDyn& w = well_[k];
        if (w.kind == 1)
        {
            w.lastK = sssvKAt(w.openK, w.closedK, w.closeStart, w.closeEnd,
                              w.reopenStart, w.reopenEnd, tNew);
            w.lastSealed = sealed[k] != 0;
        }
        else if (w.kind == 2)
        {
            w.lastK = w.extraK;
        }
        else if (w.kind == 3)
        {
            w.lastSpeed = espN[k];
            w.lastHead = espHeadAt(w.stages, w.h0, w.hq, w.qr, x[k], w.lastSpeed);
        }
        else if (w.kind == 4 || w.kind == 5)
        {
            // 5.537 (STMACH): freeze what the solved step's row charged. A
            // sealed check valve charged Q = 0 and no rise; the surge flag
            // reports the committed throughput below the declared threshold.
            const double scale = w.kind == 4 ? fluid_.rho * kGravity : 1.0;
            const StationMachCurve mr = stationMachRise(
                w.kind, w.machSeries, machU[k], machN[k], w.rise0, w.rise1,
                w.qr, x[k], machRecycle[k]);
            w.lastSpeed = machN[k];
            w.lastUnits = machU[k];
            w.lastRecycle = machRecycle[k];
            w.lastSealed = sealed[k] != 0;
            w.lastRise = w.lastSealed ? 0.0 : scale * mr.value;
            w.lastSurge = w.kind == 5 && w.surgeFlow > 0
                          && x[k] < w.surgeFlow;
        }
    }

    xPending_ = std::move(x);
    pendingDt_ = dt;
    pending_ = true;
    return maxRel;
}

void TransientNetwork::commitStep()
{
    if (!pending_) cfFatal("transient: commitStep with no step solved");
    const double dt = pendingDt_;
    const std::size_t nP = pipes_.size();
    const std::size_t nN = nodes_.size();
    const std::vector<double>& x = xPending_;

    for (std::size_t k = 0; k < nP; ++k)
    {
        PipeDyn& pd = pipes_[k];
        pd.qPrev = x[k];
        q_[k] = x[k];
        // 5.74: the gel clock runs only at rest -- a step spent held (or
        // creeping, which is the held branch) accumulates, a moving step
        // clears it. Crossing pipes were moving: their clock is already 0.
        if (pd.geo.yieldStress > 0)
            pd.tRest = pd.held ? pd.tRest + dt : 0.0;
        // Increment 5: advance the controller's persistent memories from the
        // latched pre-step error and provisional integral. Only a PID (or a
        // cascade, whose law is a PID, or the STD flow loop, which runs the
        // same law on its converted gauge) in Auto has a law to run; the latch
        // is set in solveStep.
        if ((pd.geo.controllerType == 1 || pd.geo.controllerType == 4
             || pd.geo.controllerType == 13)
            && pd.geo.controllerMode == 1)
        {
            pd.ctrlIntegral = pd.ctrlIntLatch;
            pd.ctrlPrevErr = pd.ctrlErrLatch;
        }
        // The OLGA extension: the ramped opening and the ESD trip / PSV delay
        // timers advance only here, from the latches solveStep set, so a
        // re-solve of the same step cannot double-count a stroke or a timer.
        if (pd.geo.controllerModern && pd.geo.controllerType != 0)
        {
            pd.ctrlOutput = pd.ctrlOpeningLatch;
            if (pd.geo.controllerMode == 1 && pd.geo.controllerType != 1)
            {
                pd.ctrlTripped = pd.ctrlTrippedLatch;
                pd.ctrlTripTimer = pd.ctrlTripTimerLatch;
            }
            // Increment 5b: the selector's active branch advances here.
            if (pd.geo.controllerType == 5 && pd.geo.controllerMode == 1)
                pd.ctrlSelHigh = pd.ctrlSelHighLatch;
            // PMCAS: the trailing window advances from the latched extended
            // buffer, but only while the loop is actually running the law
            // (Auto). A Manual / Freeze step does not sample the gauge, so it
            // must not age the average.
            if (pd.geo.controllerPmcasWindow > 0 && pd.geo.controllerMode == 1)
                pd.ctrlPmcasBuf = pd.ctrlPmcasBufLatch;
            // ctrlout: the report surface advances with the rest of the
            // latches, so the printed line is the accepted solve's value.
            pd.ctrlMeasRep = pd.ctrlMeasRepLatch;
            pd.ctrlPmcasRep = pd.ctrlPmcasRepLatch;
            pd.ctrlSetpRep = pd.ctrlSetpRepLatch;
            pd.ctrlErrRep = pd.ctrlErrRepLatch;
            pd.ctrlIntRep = pd.ctrlIntRepLatch;
            pd.ctrlSatRep = pd.ctrlSatRepLatch;
            pd.ctrlRateRep = pd.ctrlRateRepLatch;
            pd.ctrlActRep = pd.ctrlActRepLatch;
        }
        // Increment 6: accumulate the leak's discharged mass. The orifice rate
        // is read at the committed to-node pressure (the state the step ends
        // in), so the running total tracks what actually left the line.
        if (pd.geo.leakOn)
        {
            const NodeDyn& tn = nodes_[static_cast<std::size_t>(pd.geo.to)];
            const double pNode = tn.fixed
                ? tn.pPrev : x[nP + static_cast<std::size_t>(tn.unk)];
            const double dp = pNode - 101325.0;
            if (dp > 0.0)
            {
                const double aLeak = 0.25 * M_PI * pd.geo.leakDiameter
                                   * pd.geo.leakDiameter;
                const double qLeak = pd.geo.leakDischargeCoeff * aLeak
                    * std::sqrt(2.0 * fluid_.rho * dp);
                pd.leakRate += qLeak * fluid_.rho * dt;
                pd.geo.leakRate = pd.leakRate;
            }
        }
    }
    // Increment 5b: the cascade's committed setpoint lands on the secondary's
    // terminal here, after every pipe advanced, so the secondary reads it from
    // the NEXT solveStep -- the same one-step latch every other memory of the
    // march obeys, and what makes a re-solved step idempotent.
    for (std::size_t k = 0; k < nP; ++k)
    {
        PipeDyn& pd = pipes_[k];
        if (pd.geo.controllerType != 4) continue;
        pd.ctrlSetpointOut = pd.ctrlSetpointOutLatch;
        PipeDyn& sec = pipes_[static_cast<std::size_t>(pd.ctrlRefA)];
        sec.ctrlExtSetpoint = pd.ctrlSetpointOut;
        sec.ctrlHasExtSetpoint = true;
    }
    // 5.474 (F2): advance the network-level control memories from the
    // latches solveStep set (the pipe-controller idiom, one step latched).
    for (NetControlDyn& d : netControls_)
    {
        d.integral = d.intLatch;
        d.prevErr = d.errLatch;
        d.opening = d.openingLatch;
    }
    for (std::size_t i = 0; i < nN; ++i)
    {
        NodeDyn& nd = nodes_[i];
        if (nd.fixed) { p_[i] = nd.pPrev; dpRate_[i] = 0.0; continue; }
        // 5.303: the pressure rate the next dt budgets against, taken here
        // where the old level and the committed level are both in hand.
        dpRate_[i] = (x[nP + static_cast<std::size_t>(nd.unk)] - nd.pPrev) / dt;
        nd.pPrev = x[nP + static_cast<std::size_t>(nd.unk)];
        p_[i] = nd.pPrev;
    }
    // 5.535 (STATIONVES): book the step's gas vent at the committed node
    // pressure under the trip latch the solve used (0 while tripped), and
    // carry the trip latch into the persistent state.
    for (StationEntry& st : stations_)
    {
        const double pNow = p_[st.nodeIndex];
        double qG = 0.0;
        if (st.cfg.hasGas && !st.tripLatch && pNow > st.cfg.gasPressure)
            qG = st.cfg.gasConductance * (pNow - st.cfg.gasPressure);
        st.qGas = qG;
        st.cumGas += dt * qG;
        st.tripped = st.tripLatch;
    }
    // 5.476 (OLGA-keys / SINGLEOPTIONS): the simulation-level pressure guard
    // reads the committed node pressures of this step and refuses loudly on
    // any violation; inert when no singleOptions{} block was declared.
    enforcePressureGuard(pressureGuard_, "transient", net_.nodeNames, p_,
                         t_ + dt);

    // ---- drift-flux transport of mobile liquid (explicit, upwind) ----
    std::vector<double> oldL(nN), alpha(nN);
    for (std::size_t i = 0; i < nN; ++i)
    {
        oldL[i] = nodes_[i].vL;
        alpha[i] = nodes_[i].volume > 0 ? nodes_[i].vL / nodes_[i].volume : 0.0;
    }
    // 5.475 (G2): the global ledger's per-step witnesses. The free-node
    // inventory change is checked against the boundary transport it crosses
    // plus its own source/reservoir liquid shares; the residual is the
    // reported mass error (and its max normalised form VOLGBL), never fed
    // back into any law.
    double oldFreeTotal = 0.0, totalFreeVol = 0.0;
    for (std::size_t i = 0; i < nN; ++i)
        if (!nodes_[i].fixed)
        {
            oldFreeTotal += nodes_[i].vL + nodes_[i].vH;
            totalFreeVol += nodes_[i].volume;
        }
    double netBoundaryVol = 0.0;
    for (std::size_t k = 0; k < nP; ++k)
    {
        const NetworkPipe& geo = pipes_[k].geo;
        const std::size_t iF = static_cast<std::size_t>(geo.from);
        const std::size_t iT = static_cast<std::size_t>(geo.to);
        const double q = pipes_[k].qPrev;
        const double aFrom = alpha[iF];
        const double aTo = alpha[iT];
        if (q >= 0)
        {
            oldL[iT] += dt * q * aFrom;
            oldL[iF] -= dt * q * aFrom;
        }
        else
        {
            oldL[iF] += dt * (-q) * aTo;
            oldL[iT] -= dt * (-q) * aTo;
        }
        const bool fromFixed = nodes_[iF].fixed;
        const bool toFixed = nodes_[iT].fixed;
        if (fromFixed != toFixed)
        {
            const double flux = q >= 0 ? dt * q * aFrom : dt * (-q) * aTo;
            // Signed inflow into the free region.
            if (!fromFixed) netBoundaryVol -= flux;
            else netBoundaryVol += flux;
        }
    }
    double boundaryInVol = 0.0;
    for (std::size_t i = 0; i < nN; ++i)
    {
        NodeDyn& nd = nodes_[i];
        if (nd.fixed) { dvLRate_[i] = 0.0; continue; } // Dirichlet reservoir: infinite inventory
        nd.vL = oldL[i] + dt * nd.sourceLiquid;
        boundaryInVol += dt * nd.sourceLiquid;
        // 5.185: the reservoir's liquid share enters the node's mobile
        // inventory; the rest of the influx is gas and fills the remaining
        // node volume through the compliance (the node engine books volume).
        if (nd.resIdx >= 0)
        {
            ReservoirEntry& r = reservoirs_[static_cast<std::size_t>(nd.resIdx)];
            if (r.active)
            {
                const double qIn = std::max(r.J * (r.pressure - nd.pPrev), 0.0);
                nd.vL += dt * qIn * (1.0 - r.gasFraction);
                boundaryInVol += dt * qIn * (1.0 - r.gasFraction);
                r.volume += dt * qIn;
                r.gasVolume += dt * qIn * r.gasFraction;
                // 5.536 (WELLCOUP): the material-balance pressure drop,
                // d p_res / dt = -qIn / storage, integrated with the committed
                // step's own influx (the same qIn the PI row was solved on).
                if (r.depleting) r.pressure -= dt * qIn / r.storage;
            }
        }
        // 5.535 (STATIONVES): the vessel's liquid off-take removes the
        // latched rate from the node inventory (capped at what the vessel
        // actually holds) and leaves as a boundary outflow; liquid above the
        // vessel capacity carries over with the gas. Both are booked in the
        // global volume ledger as external outflows.
        if (nd.stationIdx >= 0)
        {
            StationEntry& st =
                stations_[static_cast<std::size_t>(nd.stationIdx)];
            double q = st.qLiqLatch;
            if (dt * q > nd.vL) q = nd.vL > 0 ? nd.vL / dt : 0.0;
            const double drained = dt * q;
            nd.vL -= drained;
            st.qLiq = q;
            st.cumLiq += drained;
            boundaryInVol -= drained;
            double carry = 0.0;
            if (nd.vL > st.capacity)
            {
                carry = nd.vL - st.capacity;
                nd.vL -= carry;
                st.cumCarry += carry;
                boundaryInVol -= carry;
            }
            st.qCarry = carry / dt;
            st.level = nd.vL / st.cfg.area;
        }
        if (nd.vL < -1e-9 * std::max(1.0, nd.volume))
            cfFatal("transient: node '" + net_.nodeNames[i]
                    + "' runs dry - reduce dt");
        if (nd.vL < 0) nd.vL = 0;
        if (nd.vL + nd.vH > nd.volume + 1e-9 * (nd.volume + 1.0))
            cfFatal("transient: node '" + net_.nodeNames[i]
                    + "' liquid exceeds its volume - reduce dt");
        hydrateKineticsStep(nd.vL, nd.vH, nd.rate, dt);
        // 5.303: the inventory rate the MASS budget reads: the whole change
        // the step committed (transport, source, reservoir and kinetics all
        // move vL before this line), over the step's own dt.
        dvLRate_[i] = (nd.vL - oldL[i]) / dt;
    }
    // 5.475 (G2): close the step's global ledger. The free-node inventory
    // change must equal the boundary transport plus the source/reservoir
    // liquid shares; the residual is accumulated into ABSMASSERR and its
    // normalised magnitude into VOLGBL. Nothing here writes a state.
    {
        double newFreeTotal = 0.0;
        for (std::size_t i = 0; i < nN; ++i)
            if (!nodes_[i].fixed)
                newFreeTotal += nodes_[i].vL + nodes_[i].vH;
        const double expected = oldFreeTotal + netBoundaryVol + boundaryInVol;
        const double stepResid = newFreeTotal - expected;
        cumNetVol_ += netBoundaryVol + boundaryInVol;
        if (totalFreeVol > 0.0)
            volErrMax_ = std::max(volErrMax_,
                                  std::fabs(stepResid) / totalFreeVol);
        stepsCommitted_ += 1;
        lastDt_ = dt;
        (void)newFreeTotal;
    }

    // ---- Increment 7: the tracer march (explicit, upwind). ----
    // One first-order advection dc/dt + u dc/dx = 0 per species. The node
    // concentration is the flow-weighted mix of the streams arriving at it;
    // each pipe then relaxes toward its upstream node's concentration over the
    // Courant number |u| dt / L (clamped to 1, so a concentration never
    // overshoots and the scheme stays positive). The steady solver never runs
    // this, so a steady case is untouched. tracerCount 0 leaves the whole
    // block inert.
    // The AGE (the OLGA AGE/TRACER output variable, TIME dimension) rides the
    // same law: the node age is the flow-weighted mix of the arriving ages,
    // the pipe age relaxes toward its upstream node's age, and every step adds
    // dt -- fluid ages as it sits, freshly injected fluid starts at zero.
    if (tracerCount_ > 0)
    {
        const std::size_t nT = static_cast<std::size_t>(tracerCount_);
        // Node mixing by flow weight.
        std::vector<std::vector<double>> nodeC(nN, std::vector<double>(nT, 0.0));
        std::vector<std::vector<double>> nodeA(nN, std::vector<double>(nT, 0.0));
        std::vector<double> nodeW(nN, 0.0);
        for (std::size_t k = 0; k < nP; ++k)
        {
            const NetworkPipe& geo = pipes_[k].geo;
            const double q = pipes_[k].qPrev;
            const std::vector<double>& c = pipes_[k].tracerConc;
            const std::vector<double>& a = pipes_[k].tracerAge;
            const label sink = q >= 0 ? geo.to : geo.from;
            for (std::size_t t = 0; t < nT; ++t)
            {
                nodeC[static_cast<std::size_t>(sink)][t]
                    += std::abs(q) * c[t];
                nodeA[static_cast<std::size_t>(sink)][t]
                    += std::abs(q) * a[t];
            }
            nodeW[static_cast<std::size_t>(sink)] += std::abs(q);
        }
        for (std::size_t i = 0; i < nN; ++i)
        {
            if (nodeW[i] > 0)
                for (std::size_t t = 0; t < nT; ++t)
                {
                    nodes_[i].tracerConc[t] = nodeC[i][t] / nodeW[i];
                    nodes_[i].tracerAge[t] = nodeA[i][t] / nodeW[i];
                }
        }
        // Pipe advection toward the upstream node, then the age clock.
        for (std::size_t k = 0; k < nP; ++k)
        {
            PipeDyn& pd = pipes_[k];
            const NetworkPipe& geo = pd.geo;
            const double area = pipeArea(geo.diameter);
            const double u = area > 0 ? std::abs(pd.qPrev) / area : 0.0;
            double courant = geo.length > 0 ? u * dt / geo.length : 0.0;
            if (courant > 1.0) courant = 1.0;
            const label up = pd.qPrev >= 0 ? geo.from : geo.to;
            const std::vector<double>& cUp =
                nodes_[static_cast<std::size_t>(up)].tracerConc;
            const std::vector<double>& aUp =
                nodes_[static_cast<std::size_t>(up)].tracerAge;
            for (std::size_t t = 0; t < nT; ++t)
            {
                pd.tracerConc[t] += courant * (cUp[t] - pd.tracerConc[t]);
                pd.tracerAge[t] += courant * (aUp[t] - pd.tracerAge[t]) + dt;
            }
        }
    }

    // 5.226: the distributed well-control column marches on the committed
    // state. It reads node pressures and writes none, so an undeclared case
    // advances exactly as before and a declared one adds only its own lines.
    annulusStep(dt);

    // J4 (5.452): the node energy march on the committed flows.
    if (energyOn_) energyStep(dt);

    t_ += dt;
    pending_ = false;
}

// J4 (5.452): the transient node network energy equation. One implicit
// Euler step of the lumped mixing balance per free node,
//   cp (m/dt + sum_in w) T_i' = m cp/dt T_i + sum_in w T_up'
//                                + sum_s w_s T_s + ua T_amb + Q_i
// with m = rho * volume the node's (constant, fixed-volume) thermal mass,
// w = rho * cp * |q| the liquid enthalpy rate of a stream arriving at the
// committed flow of this step's answer, and w_s the same for a source or
// reservoir influx whose stream carries its declared temperature (an
// undeclared one is neutral: it enters at the node's own T). A fixed node
// is a temperature Dirichlet: it never moves and its outflow carries its
// value. The system is linear in T' - the row model's properties are
// temperature-independent - so one dense solve IS the implicit step,
// unconditionally stable at any dt; the block is triangular against the
// hydraulic Newton rows (energy reads the flows, nothing in the hydraulic
// rows reads T), which is the honest v1 boundary: no buoyancy, no
// viscosity-law feedback, no pipe thermal inventory (the connector advects
// the upstream node's temperature, the way the Increment 7 tracer does).
void TransientNetwork::energyStep(double dt)
{
    const std::size_t nN = nodes_.size();
    std::vector<std::vector<double>> A(nN, std::vector<double>(nN, 0.0));
    std::vector<double> b(nN, 0.0);
    for (std::size_t i = 0; i < nN; ++i)
    {
        const NodeDyn& nd = nodes_[i];
        if (nd.fixed) { A[i][i] = 1.0; b[i] = nd.T; continue; }
        const double mc = fluid_.rho * cp_ * nd.volume;
        A[i][i] = mc / dt + ua_;
        b[i] = mc / dt * nd.T + ua_ * tAmb_ + nd.heat;
    }
    for (const PipeDyn& pd : pipes_)
    {
        const double q = pd.qPrev;
        if (q == 0.0) continue;
        const std::size_t up = static_cast<std::size_t>(
            q > 0 ? pd.geo.from : pd.geo.to);
        const std::size_t dn = static_cast<std::size_t>(
            q > 0 ? pd.geo.to : pd.geo.from);
        const double w = fluid_.rho * cp_ * std::fabs(q);
        A[dn][dn] += w;
        A[dn][up] -= w;
    }
    for (const SourceEntry& e : sourceEntries_)
    {
        if (!(e.rate > 0.0) || e.temperature <= 0.0) continue;
        const std::size_t dn = e.nodeIndex;
        A[dn][dn] += fluid_.rho * cp_ * e.rate;
        b[dn] += fluid_.rho * cp_ * e.rate * e.temperature;
    }
    for (const ReservoirEntry& r : reservoirs_)
    {
        if (!r.active || r.temperature <= 0.0) continue;
        const NodeDyn& nd = nodes_[r.nodeIndex];
        const double q = std::max(r.J * (r.pressure - nd.pPrev), 0.0);
        if (!(q > 0.0)) continue;
        const std::size_t dn = r.nodeIndex;
        A[dn][dn] += fluid_.rho * cp_ * q;
        b[dn] += fluid_.rho * cp_ * q * r.temperature;
    }
    // 5.477 (HX2P): the two-pass exchanger couples the two streams' outlet
    // nodes through the declared effectiveness-NTU duty, implicit in the
    // upstream (stream-inlet) temperatures:
    //   Q = g (T_hot,in' - T_cold,in'),   g = eps * C_min,
    // leaving the hot outlet's balance and entering the cold outlet's (both
    // rows carry the opposite sign of the same g, so the pair conserves
    // energy exactly). A dead side (C = 0) or zero UA / effectiveness leaves
    // g = 0 and the step is the uncoupled J4 twin bit for bit. The stream
    // direction is the committed rate's sign: a reversed line swaps its
    // inlet and outlet ports. A fixed-temperature outlet is a Dirichlet port
    // and takes no row term (its own temperature does not move).
    if (hx_.declared)
    {
        const PipeDyn& ph = pipes_[static_cast<std::size_t>(hx_.hotPipe)];
        const PipeDyn& pc = pipes_[static_cast<std::size_t>(hx_.coldPipe)];
        const double qh = ph.qPrev;
        const double qc = pc.qPrev;
        const double ch = fluid_.rho * cp_ * std::fabs(qh);
        const double cc = fluid_.rho * cp_ * std::fabs(qc);
        if (ch > 0.0 && cc > 0.0)
        {
            const double cMin = std::min(ch, cc);
            const double cMax = std::max(ch, cc);
            const double g = hxTwoPassEffectiveness(hx_, cMin, cMax) * cMin;
            if (g > 0.0)
            {
                const std::size_t inH = static_cast<std::size_t>(
                    qh > 0 ? ph.geo.from : ph.geo.to);
                const std::size_t dnH = static_cast<std::size_t>(
                    qh > 0 ? ph.geo.to : ph.geo.from);
                const std::size_t inC = static_cast<std::size_t>(
                    qc > 0 ? pc.geo.from : pc.geo.to);
                const std::size_t dnC = static_cast<std::size_t>(
                    qc > 0 ? pc.geo.to : pc.geo.from);
                if (!nodes_[dnH].fixed)
                {
                    A[dnH][inH] += g;
                    A[dnH][inC] -= g;
                }
                if (!nodes_[dnC].fixed)
                {
                    A[dnC][inH] -= g;
                    A[dnC][inC] += g;
                }
            }
        }
    }
    // the helper overwrites the right-hand side in place with the solution
    detail::solveDenseLinear(A, b);
    for (std::size_t i = 0; i < nN; ++i) nodes_[i].T = b[i];
}

double TransientNetwork::step(double dt)
{
    const double maxRel = solveStep(dt);
    commitStep();
    // 5.190: the pig rides the step that was just committed, exactly the
    // position §5.178's slug layer takes - a readout over the accepted state,
    // never an input to the next solve.
    piggingStep(dt);
    return maxRel;
}

// 5.190 (E6b): one explicit kinematic step of the reduced pig. The discrete
// law is closed form in the case's own numbers, so a checker re-derives it
// without marching:
//   v      = u0 (1 - beta clamp(H/C, 0, 1))
//   x_{n+1}= min(x_n + v dt, end)
//   H_{n+1}= H_n + eta * lambda * |Q| dt / A
//   at x = end: outVol = H, v = 0, ARRIVE journalled once, the pig freezes.
// Q is the pipe's committed volumetric rate. Nothing here writes a rate,
// a node or a field.
// 5.235 (E6c): mass > 0 switches v to the dynamic momentum ODE driven by the
// committed pipe drop and resisted by friction + the front slug (see header);
// the front growth, arrival and write-nothing boundary are unchanged.
void TransientNetwork::piggingStep(double dt)
{
    if (pigs_.empty() || !(dt > 0)) return;
    for (std::size_t i = 0; i < pigs_.size(); ++i)
    {
        TransientPigState& st = pigs_[i];
        if (st.arrived) { st.v = 0.0; continue; }
        const std::size_t k = pigPipe_[i];
        const PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        const double area = 0.25 * M_PI * geo.diameter * geo.diameter;
        const double end = pd.pigEndX > 0 ? pd.pigEndX : geo.length;
        const double q = std::abs(q_[k]);
        double v;
        if (pd.pigMass > 0)
        {
            // 5.235 (E6c): the dynamic pig. The committed node pressures give
            // the pipe drop that drives it; the front slug H (at the step's
            // start, like the kinematic choke) and the declared friction resist
            // it. Implicit Euler on m dv/dt = Fdrive - f0 - f1 v - Fslug:
            //   v1 = (m v0/dt + Fdrive - f0 - Fslug) / (m/dt + f1),  v1 >= 0.
            const double dp = nodes_[static_cast<std::size_t>(geo.from)].pPrev
                            - nodes_[static_cast<std::size_t>(geo.to)].pPrev;
            const double fDrive = pd.pigDriveFrac * dp * area;
            const double fSlug = pd.pigKslug * st.front * area;
            const double m = pd.pigMass;
            double v1 = (m * st.v / dt + fDrive - pd.pigF0 - fSlug)
                        / (m / dt + pd.pigF1);
            if (v1 < 0) v1 = 0; // the pig is driven forward; it never reverses
            v = v1;
        }
        else
        {
            const double choke = pd.pigCapacity > 0
                ? std::min(1.0, std::max(0.0, st.front / pd.pigCapacity))
                : 0.0;
            v = pd.pigU0 * (1.0 - pd.pigBeta * choke);
        }
        double x1 = st.x + v * dt;
        if (x1 > end) x1 = end;
        if (pd.pigMass > 0)
            // 5.235 (E6c): the front slug grows by the liquid the PIG sweeps as
            // it advances (eta * lambda * swept distance), so a stalled pig
            // stops piling liquid - the slug ahead is the pig's own wake, not
            // the bulk pipe rate that keeps flowing past a stuck pig.
            st.front += pd.pigEta * pd.pigLambda * (x1 - st.x);
        else
            st.front += pd.pigEta * pd.pigLambda * q * dt
                        / (area > 0 ? area : 1.0);
        st.x = x1;
        st.v = v;
        if (x1 >= end)
        {
            st.outVol = st.front;
            st.arrived = true;
            st.v = 0.0;
            TransientPigEvent e;
            e.pipeName = st.pipeName;
            e.t = t_;
            e.x = x1;
            e.v = v;
            e.front = st.front;
            e.outVol = st.outVol;
            pigEvents_.push_back(e);
        }
    }
}

// Increment 5c-3 (pigout): the OLGA Pig group's output surface, derived at
// report time from the live pig state -- no new latches, because every number
// is a function of what piggingStep already carries:
//   ZZPIG  = x - startX, exact because the pig never reverses (v >= 0);
//   UPIG_AVRG = ZZPIG / t, the pig launched at construction (t_launch = 0);
//   REMTIME_AVRG: 0 once arrived; remdist / upigAvrg once the average exists;
//     before the first motion the declared u0 projects it (u0 > 0 is a load
//     requirement, so the number is always finite);
//   PIGSTA: 1 Launched (not yet moved), 2 Pigging, 3 Ready to (arrived). 0 =
//     "Not pigging" has no line to carry it: an undeclared case prints none.
//   DPPIG: the committed drop across the pig's pipe, the very number the
//     dynamic row integrated in piggingStep (pPrev pair, post-commit). The
//     kinematic pig prescribes v and prices no force balance, so DPPIG is
//     reported 0 with dynamic false rather than borrowed from the row.
void TransientNetwork::setStartTime(double t0)
{
    t_ = t0;
    t0_ = t0;
}

// 5.496 (RSTCHK): the committed-state snapshot shared with the 3D apps.
// Only state that the next solveStep reads back is written: the committed
// node/pipe levels, the drift-flux inventories, the gel rest clock and hold
// latch, the adaptive-dt rates, the ledgers and the optional energy/tracer
// fields. Configuration (geometry, schedules, controller declarations) is
// rebuilt from the case file; the app refuses cases whose stateful
// extensions are not part of this v1 snapshot.
void TransientNetwork::writeState(Checkpoint& cp) const
{
    if (pending_)
        cfFatal("transient: cannot write a checkpoint while a solved step"
                " is uncommitted");
    const std::size_t nN = nodes_.size();
    const std::size_t nP = pipes_.size();
    if (p_.size() != nN || q_.size() != nP || dpRate_.size() != nN
        || dvLRate_.size() != nN)
        cfFatal("transient: internal state arrays are not sized to the network");

    cp.setMeta("dimension", "1");
    cp.setInteger("nNodes", static_cast<long long>(nN));
    cp.setInteger("nPipes", static_cast<long long>(nP));
    cp.setInteger("tracerCount", tracerCount_);
    cp.setInteger("energyOn", energyOn_ ? 1 : 0);
    cp.setNumber("time", t_);
    cp.setNumber("startTime", t0_);
    cp.setInteger("stepsCommitted", stepsCommitted_);
    cp.setNumber("lastDt", lastDt_);
    cp.setNumber("volErrMax", volErrMax_);
    cp.setNumber("cumNetVol", cumNetVol_);
    cp.setNumber("initialInventory", initialInventory_);

    cp.addScalar("p", p_);
    cp.addScalar("q", q_);
    cp.addScalar("dpRate", dpRate_);
    cp.addScalar("dvLRate", dvLRate_);

    std::vector<double> pPrev(nN), vL(nN), vH(nN), T(nN);
    std::vector<double> qPrev(nP), tRest(nP), held(nP);
    for (std::size_t i = 0; i < nN; ++i)
    {
        pPrev[i] = nodes_[i].pPrev;
        vL[i] = nodes_[i].vL;
        vH[i] = nodes_[i].vH;
        T[i] = nodes_[i].T;
    }
    for (std::size_t k = 0; k < nP; ++k)
    {
        qPrev[k] = pipes_[k].qPrev;
        tRest[k] = pipes_[k].tRest;
        held[k] = pipes_[k].held ? 1.0 : 0.0;
    }
    cp.addScalar("nodePPrev", pPrev);
    cp.addScalar("nodeVL", vL);
    cp.addScalar("nodeVH", vH);
    cp.addScalar("nodeT", T);
    cp.addScalar("pipeQPrev", qPrev);
    cp.addScalar("pipeTRest", tRest);
    cp.addScalar("pipeHeld", held);

    if (tracerCount_ > 0)
    {
        const std::size_t K = static_cast<std::size_t>(tracerCount_);
        std::vector<double> nodeC(nN * K), nodeA(nN * K), pipeC(nP * K),
            pipeA(nP * K);
        for (std::size_t i = 0; i < nN; ++i)
        {
            if (nodes_[i].tracerConc.size() != K || nodes_[i].tracerAge.size() != K)
                cfFatal("transient: node tracer state is not sized to tracerCount");
            for (std::size_t t = 0; t < K; ++t)
            {
                nodeC[i * K + t] = nodes_[i].tracerConc[t];
                nodeA[i * K + t] = nodes_[i].tracerAge[t];
            }
        }
        for (std::size_t k = 0; k < nP; ++k)
        {
            if (pipes_[k].tracerConc.size() != K || pipes_[k].tracerAge.size() != K)
                cfFatal("transient: pipe tracer state is not sized to tracerCount");
            for (std::size_t t = 0; t < K; ++t)
            {
                pipeC[k * K + t] = pipes_[k].tracerConc[t];
                pipeA[k * K + t] = pipes_[k].tracerAge[t];
            }
        }
        cp.addScalar("nodeTracerConc", nodeC);
        cp.addScalar("nodeTracerAge", nodeA);
        cp.addScalar("pipeTracerConc", pipeC);
        cp.addScalar("pipeTracerAge", pipeA);
    }
}

void TransientNetwork::readState(const Checkpoint& cp)
{
    const std::string dim = cp.metaString("dimension");
    if (dim != "1")
        cfFatal("checkpoint: expected a 1D transient checkpoint, got dimension '"
                + dim + "'");
    const std::size_t nN = nodes_.size();
    const std::size_t nP = pipes_.size();
    const long long fN = cp.integer("nNodes");
    const long long fP = cp.integer("nPipes");
    if (fN != static_cast<long long>(nN) || fP != static_cast<long long>(nP))
        cfFatal("checkpoint: 1D network size mismatch (file has " + std::to_string(fN)
                + " nodes x " + std::to_string(fP) + " pipes, case has "
                + std::to_string(nN) + " x " + std::to_string(nP) + ")");
    if (cp.integer("tracerCount") != tracerCount_)
        cfFatal("checkpoint: tracer count mismatch (file "
                + std::to_string(cp.integer("tracerCount")) + ", case "
                + std::to_string(tracerCount_) + ")");
    if (cp.integer("energyOn") != (energyOn_ ? 1 : 0))
        cfFatal("checkpoint: energy flag mismatch (file "
                + std::to_string(cp.integer("energyOn")) + ", case "
                + std::to_string(energyOn_ ? 1 : 0) + ")");

    const auto scalar = [&](const char* name, std::size_t expect) {
        std::vector<double> v = cp.scalarArray(name);
        if (v.size() != expect)
            cfFatal(std::string("checkpoint: array '") + name + "' has "
                    + std::to_string(v.size()) + " entries, expected "
                    + std::to_string(expect));
        return v;
    };

    p_ = scalar("p", nN);
    q_ = scalar("q", nP);
    dpRate_ = scalar("dpRate", nN);
    dvLRate_ = scalar("dvLRate", nN);
    const std::vector<double> pPrev = scalar("nodePPrev", nN);
    const std::vector<double> vL = scalar("nodeVL", nN);
    const std::vector<double> vH = scalar("nodeVH", nN);
    const std::vector<double> T = scalar("nodeT", nN);
    const std::vector<double> qPrev = scalar("pipeQPrev", nP);
    const std::vector<double> tRest = scalar("pipeTRest", nP);
    const std::vector<double> held = scalar("pipeHeld", nP);
    for (std::size_t i = 0; i < nN; ++i)
    {
        nodes_[i].pPrev = pPrev[i];
        nodes_[i].vL = vL[i];
        nodes_[i].vH = vH[i];
        nodes_[i].T = T[i];
    }
    for (std::size_t k = 0; k < nP; ++k)
    {
        pipes_[k].qPrev = qPrev[k];
        pipes_[k].tRest = tRest[k];
        if (held[k] != 0.0 && held[k] != 1.0)
            cfFatal("checkpoint: pipeHeld entries must be 0 or 1");
        pipes_[k].held = held[k] != 0.0;
    }

    if (tracerCount_ > 0)
    {
        const std::size_t K = static_cast<std::size_t>(tracerCount_);
        const std::vector<double> nodeC = scalar("nodeTracerConc", nN * K);
        const std::vector<double> nodeA = scalar("nodeTracerAge", nN * K);
        const std::vector<double> pipeC = scalar("pipeTracerConc", nP * K);
        const std::vector<double> pipeA = scalar("pipeTracerAge", nP * K);
        for (std::size_t i = 0; i < nN; ++i)
        {
            nodes_[i].tracerConc.assign(K, 0.0);
            nodes_[i].tracerAge.assign(K, 0.0);
            for (std::size_t t = 0; t < K; ++t)
            {
                nodes_[i].tracerConc[t] = nodeC[i * K + t];
                nodes_[i].tracerAge[t] = nodeA[i * K + t];
            }
        }
        for (std::size_t k = 0; k < nP; ++k)
        {
            pipes_[k].tracerConc.assign(K, 0.0);
            pipes_[k].tracerAge.assign(K, 0.0);
            for (std::size_t t = 0; t < K; ++t)
            {
                pipes_[k].tracerConc[t] = pipeC[k * K + t];
                pipes_[k].tracerAge[t] = pipeA[k * K + t];
            }
        }
    }

    t_ = cp.number("time");
    t0_ = cp.number("startTime");
    stepsCommitted_ = cp.integer("stepsCommitted");
    lastDt_ = cp.number("lastDt");
    volErrMax_ = cp.number("volErrMax");
    cumNetVol_ = cp.number("cumNetVol");
    initialInventory_ = cp.number("initialInventory");
    pending_ = false;
    pendingDt_ = 0.0;
    xPending_.clear();
}

std::vector<PigOutReadout> TransientNetwork::pigOutReadouts() const
{
    std::vector<PigOutReadout> out;
    out.reserve(pigs_.size());
    for (std::size_t i = 0; i < pigs_.size(); ++i)
    {
        const TransientPigState& st = pigs_[i];
        const PipeDyn& pd = pipes_[pigPipe_[i]];
        const NetworkPipe& geo = pd.geo;
        PigOutReadout r;
        r.pipeName = st.pipeName;
        const double end = pd.pigEndX > 0 ? pd.pigEndX : geo.length;
        r.zpig = st.x;
        r.zzpig = st.x - pd.pigStartX;
        r.upig = st.v;
        // 5.307: elapsed since launch, not the absolute clock -- with
        // startTime the march begins at t0 and the pig launched there has
        // zero age, exactly as it did when the clock began at 0.
        const double elapsed = t_ - t0_;
        r.upigAvrg = elapsed > 0 ? r.zzpig / elapsed : 0.0;
        r.remdist = end - st.x;
        r.tsinceLaunch = elapsed;
        r.pigm = pd.pigMass;
        r.dynamic = pd.pigMass > 0;
        if (st.arrived)
        {
            r.pigsta = 3;
            r.remtimeAvrg = 0.0;
        }
        else
        {
            r.pigsta = r.zzpig > 0 ? 2 : 1;
            r.remtimeAvrg = r.upigAvrg > 0 ? r.remdist / r.upigAvrg
                                           : r.remdist / pd.pigU0;
        }
        if (r.dynamic)
            r.dppig = nodes_[static_cast<std::size_t>(geo.from)].pPrev
                    - nodes_[static_cast<std::size_t>(geo.to)].pPrev;
        out.push_back(r);
    }
    return out;
}

double TransientNetwork::cflStep(double target, double lo, double hi) const
{
    return adaptiveStep(target, 0.0, 0.8, 0.0, lo, hi);
}

double TransientNetwork::adaptiveStep(double cfl, double dpMax,
                                      double preFactor, double massFactor,
                                      double lo, double hi) const
{
    double raw = std::numeric_limits<double>::infinity();

    // CFL (5.68 / D5): min_k(L A / |q|) over MOVING pipes.
    if (cfl > 0)
    {
        double fastest = 0.0; // the tightest Courant budget
        for (std::size_t k = 0; k < pipes_.size(); ++k)
        {
            const double q = std::abs(q_[k]);
            if (q <= 0) continue; // a pipe at rest imposes nothing
            const NetworkPipe& geo = pipes_[k].geo;
            const double budget = geo.length * (M_PI * geo.diameter * geo.diameter
                                                / 4.0) / q;
            fastest = fastest > 0 ? std::min(fastest, budget) : budget;
        }
        if (fastest > 0) raw = cfl * fastest;
    }

    // PRESSURE (OLGA PRESSURE/GRADPRESSURE + PREFACTOR): the step may move a
    // node by at most preFactor * dpMax; the budget is that change over the
    // fastest node rate the last step committed. A network whose pressures are
    // steady imposes nothing.
    if (dpMax > 0)
    {
        double fastest = 0.0;
        for (std::size_t i = 0; i < nodes_.size(); ++i)
        {
            const double r = std::abs(dpRate_[i]);
            if (r > fastest) fastest = r;
        }
        if (fastest > 0)
            raw = std::min(raw, preFactor * dpMax / fastest);
    }

    // MASS (OLGA MASS + MASSFACTOR): the step may change a node's liquid
    // inventory by at most massFactor of itself; the budget is that share
    // over the fastest relative change. A node with no liquid imposes
    // nothing (its inventory cannot change by a fraction of zero).
    if (massFactor > 0)
    {
        for (std::size_t i = 0; i < nodes_.size(); ++i)
        {
            const double v = nodes_[i].vL;
            const double r = std::abs(dvLRate_[i]);
            if (v <= 0 || r <= 0) continue;
            raw = std::min(raw, massFactor * v / r);
        }
    }

    // No active budget binds (a network at rest, or every criterion off):
    // the ceiling, exactly 5.68's statement.
    if (!std::isfinite(raw)) raw = hi;
    return std::min(std::max(raw, lo), hi);
}

// 5.305 (RUNTIMESTEPAGAIN): the acceptance test on the solved step. Every
// quantity is read off the pending state -- the same numbers commitStep is
// about to book -- so the test is exactly what the checker re-derives from
// the printed rows, and the budgets are 5.303's own three, applied to the
// change the step actually solved instead of the change the last step's
// rates predicted.
bool TransientNetwork::stepSatisfies(double dt, double cfl, double dpMax,
                                     double massFactor) const
{
    if (!pending_) cfFatal("transient: no step is pending to test");

    // COURANT on the solved flows: the step may not march a pipe's own
    // content past cfl of it. A pipe at rest imposes nothing (5.68's rule).
    if (cfl > 0)
    {
        for (std::size_t k = 0; k < pipes_.size(); ++k)
        {
            const double q = std::abs(pendingPipeFlow(label(k)));
            if (q <= 0) continue;
            const NetworkPipe& geo = pipes_[k].geo;
            const double area = 0.25 * M_PI * geo.diameter * geo.diameter;
            if (dt * q > cfl * geo.length * area) return false;
        }
    }

    // PRESSURE on the solved node levels: what the step moves each free
    // node's pressure, against the declared limit. A fixed node's pending
    // pressure is its own level -- it moves nothing.
    if (dpMax > 0)
    {
        for (std::size_t i = 0; i < nodes_.size(); ++i)
        {
            const NodeDyn& nd = nodes_[i];
            if (nd.fixed) continue;
            if (std::abs(pendingPressure(label(i)) - nd.pPrev) > dpMax)
                return false;
        }
    }

    // MASS on the solved fluxes: the liquid the step books into or out of
    // each node, against the share of its own inventory OLGA's MASSFACTOR
    // allows. The bookkeeping mirrors commitStep's -- upwind transport on the
    // pending rates, the node's declared source, the reservoir's liquid
    // share on its latched-active branch -- because that sum is what the
    // commit will move. Kinetics' vL -> vH exchange is not in it: the
    // volume-preserving decay is bounded by its own declared rate, and
    // OLGA's MASS prices the fluxes. A node with no liquid cannot change by
    // a fraction of zero (5.303's statement).
    if (massFactor > 0)
    {
        const std::size_t nN = nodes_.size();
        std::vector<double> dV(nN, 0.0), alpha(nN);
        for (std::size_t i = 0; i < nN; ++i)
            alpha[i] = nodes_[i].volume > 0
                         ? nodes_[i].vL / nodes_[i].volume : 0.0;
        for (std::size_t k = 0; k < pipes_.size(); ++k)
        {
            const NetworkPipe& geo = pipes_[k].geo;
            const double q = pendingPipeFlow(label(k));
            const double aUp = q >= 0
                ? alpha[static_cast<std::size_t>(geo.from)]
                : alpha[static_cast<std::size_t>(geo.to)];
            dV[static_cast<std::size_t>(geo.to)] += dt * q * aUp;
            dV[static_cast<std::size_t>(geo.from)] -= dt * q * aUp;
        }
        for (std::size_t i = 0; i < nN; ++i)
        {
            const NodeDyn& nd = nodes_[i];
            if (nd.fixed) continue; // commitStep never moves a Dirichlet node
            dV[i] += dt * nd.sourceLiquid;
            // 5.535 (STATIONVES): the vessel's liquid off-take leaves the node
            // inventory at the rate the step solved (latched at step entry).
            if (nd.stationIdx >= 0)
                dV[i] -= dt * stations_[static_cast<std::size_t>(nd.stationIdx)]
                             .qLiqLatch;
            const int ri = nd.resIdx;
            if (ri >= 0 && reservoirs_[static_cast<std::size_t>(ri)].active)
            {
                const ReservoirEntry& r =
                    reservoirs_[static_cast<std::size_t>(ri)];
                // commitStep books the reservoir PI on the pressure the step
                // just solved (the node levels advance before the transport
                // block), so the test reads the same level it will book.
                const double qIn = std::max(
                    r.J * (r.pressure - pendingPressure(label(i))), 0.0);
                dV[i] += dt * qIn * (1.0 - r.gasFraction);
            }
            if (nd.vL <= 0) continue;
            if (std::abs(dV[i]) > massFactor * nd.vL) return false;
        }
    }
    return true;
}

// The recompute loop on the step boundary the kernel already keeps open:
// solveStep leaves its answer pending, and an unsatisfactory one is simply
// never adopted -- the next solveStep starts again from the same committed
// state (the latch-at-step-entry idiom is what makes that legal). The floor
// needs no second look: a step at dtMin has no smaller dt to try, and
// re-solving an identical dt is a deterministic no-op, so the loop stops
// there and the cap stops the rest. The last attempt commits either way --
// OLGA's recompute is bounded too, and a step the budgets cannot fit at any
// allowed dt keeps its best answer, the violation visible in the states.
TransientNetwork::StepRecompute
TransientNetwork::stepRecompute(double dt, double cfl, double dpMax,
                                double massFactor, double shrink,
                                double floorDt, int maxRetries)
{
    StepRecompute out{dt, 0.0, 0};
    double hs = dt;
    for (;;)
    {
        out.maxRel = solveStep(hs);
        if (stepSatisfies(hs, cfl, dpMax, massFactor) || hs <= floorDt
            || out.retries >= maxRetries)
            break;
        hs = std::max(hs * shrink, floorDt);
        ++out.retries;
    }
    out.dtUsed = hs;
    commitStep();
    // The pig rides the step that was committed, exactly as in step(): a
    // dropped recompute never moved it.
    piggingStep(hs);
    return out;
}

double TransientNetwork::pendingPipeFlow(label k) const
{
    if (!pending_) cfFatal("transient: no step is pending to read a flow from");
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return xPending_[static_cast<std::size_t>(k)];
}

double TransientNetwork::pendingPressure(label i) const
{
    if (!pending_) cfFatal("transient: no step is pending to read a pressure from");
    if (i < 0 || static_cast<std::size_t>(i) >= nodes_.size())
        cfFatal("transient: no node at index " + std::to_string(i));
    const NodeDyn& d = nodes_[static_cast<std::size_t>(i)];
    return d.fixed
               ? d.pPrev
               : xPending_[pipes_.size() + static_cast<std::size_t>(d.unk)];
}

bool TransientNetwork::pipeCoupled(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.coupledResistance > 0;
}

double TransientNetwork::coupledResistanceOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.coupledResistance;
}

double TransientNetwork::pipeInertia(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].inertia;
}

double TransientNetwork::pipeYieldThreshold(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return yieldThresholdPa(pipes_[static_cast<std::size_t>(k)].geo);
}

bool TransientNetwork::pipeHeld(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].held;
}

int TransientNetwork::pipeWellboreKind(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= well_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return well_[static_cast<std::size_t>(k)].kind;
}

double TransientNetwork::pipeWellboreK(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= well_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return well_[static_cast<std::size_t>(k)].lastK;
}

bool TransientNetwork::pipeWellboreSealed(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= well_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return well_[static_cast<std::size_t>(k)].lastSealed;
}

double TransientNetwork::pipeEspSpeed(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= well_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return well_[static_cast<std::size_t>(k)].lastSpeed;
}

double TransientNetwork::pipeEspHead(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= well_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return well_[static_cast<std::size_t>(k)].lastHead;
}

double TransientNetwork::pipeFlowIndex(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.flowIndex;
}

// Increment 5 (OLGA extension): the controller readout. The opening is the
// value the last committed step actuated (1.0 before the first step).
int TransientNetwork::pipeControllerKind(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.controllerType;
}

bool TransientNetwork::pipeControllerModern(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.controllerModern;
}

double TransientNetwork::pipeControllerOpening(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlOutput;
}

bool TransientNetwork::pipeControllerTripped(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlTripped;
}

// Increment 5b: the cascade's last committed setpoint and the selector's
// active branch, the two readouts the new kinds add to the ctrl line.
double TransientNetwork::pipeControllerSetpointOut(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlSetpointOut;
}

bool TransientNetwork::pipeControllerSelectedHigh(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlSelHigh;
}

// Increment 5c-2 (ctrlout): the OLGA Controller group's output surface,
// committed from the latches solveStep set. Report-only accessors -- the
// app prints them on one extra `ctrl <name> out ...` line per modern
// controller, so every pre-existing ctrl line stays byte-identical.
double TransientNetwork::pipeControllerMeasvar(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlMeasRep;
}

double TransientNetwork::pipeControllerPmcas(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlPmcasRep;
}

double TransientNetwork::pipeControllerSetpvar(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlSetpRep;
}

double TransientNetwork::pipeControllerErrvar(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlErrRep;
}

double TransientNetwork::pipeControllerIntgvar(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlIntRep;
}

bool TransientNetwork::pipeControllerSaturated(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlSatRep;
}

bool TransientNetwork::pipeControllerRateLimited(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlRateRep;
}

bool TransientNetwork::pipeControllerActivated(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].ctrlActRep;
}

int TransientNetwork::pipeControllerModeOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.controllerMode;
}

// Increment 7 (age): the pipe's per-species age vector.
const std::vector<double>& TransientNetwork::pipeTracerAges(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].tracerAge;
}

// Increment 5c-4 (tracerout): the Tracer age group's output surface, read from
// the state the march already carries -- no new latches. The two derived
// numbers are the constant-density readings of the OLGA quantities under the
// case's single carrier phase:
//   MTRACER  = conc * rho * A * L   (mass of tracer held by the pipe)
//   GTTRACER = conc * rho * |Q|     (tracer mass flow through the row)
// with Q the committed rate the same frame's `pipe <name> Q` line reports, so
// a checker re-derives both from the output alone. An undeclared case carries
// no species and returns nothing.
std::vector<TracerOutReadout> TransientNetwork::tracerOutReadouts() const
{
    std::vector<TracerOutReadout> out;
    if (tracerCount_ <= 0) return out;
    const double rho = fluid_.rho;
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        const PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        const double area = pipeArea(geo.diameter);
        const double vol = area * geo.length;
        const double q = std::abs(q_[k]);
        for (std::size_t t = 0; t < pd.tracerConc.size(); ++t)
        {
            TracerOutReadout r;
            r.pipeName = pipeNames_[k];
            r.slot = static_cast<int>(t);
            r.species = t < tracerNames_.size() ? tracerNames_[t]
                                                : ("T" + std::to_string(t + 1));
            r.conc = pd.tracerConc[t];
            r.age = pd.tracerAge[t];
            r.mass = r.conc * rho * vol;
            r.rate = r.conc * rho * q;
            out.push_back(r);
        }
    }
    return out;
}

// Increment 5c-5 (valveout): the Valve group's output surface, read from the
// state the march already carries -- no new latches. The step prices the
// valve at the implicit new time level, and that level is exactly the clock
// time at a report, so re-evaluating the same schedule at t_ returns the K
// the committed row actually used. The derived numbers are the row's own
// hydraulic reading under the case's single phase:
//   GVALVE = rho * |Q|          (mass flow through the valve)
//   VALVDP = K * rho * U^2 / 2  (the drop the row charged, magnitude)
//   UVALVE = Q / A              (signed velocity through the bore)
//   PVALVE = p_from             (committed upstream node pressure)
//   ARCH   = pi * D^2 / 4       (the area K is priced against)
// with Q the committed rate the same frame's `pipe <name> Q` line reports, so
// a checker re-derives every number from the output alone. A pipe declaring
// no base valve returns nothing.
// Increment 5.405 (T5, §11): the shut-in / start-up journal. The primitive is
// naming, not a second code path, so what it adds on the OUTPUT side is the
// narrative: which element changed state, at which report clock, and what the
// committed row actually charged there. Only elements declared through the
// primitive are read, so an untouched case still prints byte-identical output.
const std::vector<ShutInRecord>& TransientNetwork::shutInJournal() const
{
    auto note = [&](const std::string& key, const char* kind,
                    const std::string& name, const std::string& phase,
                    double value)
    {
        std::string* last = nullptr;
        for (std::size_t j = 0; j < shutInStates_.size(); ++j)
            if (shutInStates_[j].first == key)
            {
                last = &shutInStates_[j].second;
                break;
            }
        if (last && *last == phase) return;
        if (last) *last = phase;
        else shutInStates_.emplace_back(key, phase);
        ShutInRecord r;
        r.kind = kind;
        r.name = name;
        r.phase = phase;
        r.t = t_;
        r.value = value;
        shutInJournal_.push_back(r);
    };

    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        const PipeDyn& pd = pipes_[k];
        if (!pd.journal) continue;
        const double kv = valveKAt(pd.geo.valveK, pd.kClosed, pd.closeStart,
                                   pd.closeEnd, pd.openStart, pd.openEnd, t_);
        std::string phase = "open";
        if (t_ >= pd.closeStart && t_ < pd.closeEnd) phase = "rampClose";
        else if (t_ >= pd.closeEnd
                 && (pd.openStart < 0 || t_ < pd.openStart)) phase = "closed";
        else if (pd.openStart >= 0 && t_ >= pd.openStart && t_ < pd.openEnd)
            phase = "rampOpen";
        note("pipe/" + pipeNames_[k], "pipe", pipeNames_[k], phase, kv);
    }

    for (std::size_t k = 0; k < sourceEntries_.size(); ++k)
    {
        const SourceEntry& e = sourceEntries_[k];
        if (!e.journal) continue;
        const double q = e.eventsOn
            ? eventTableAt(e.eventT, e.eventRate, t_)
            : sourceRateAt(e.rate, e.openRate, e.start, e.end,
                           e.reopenStart, e.reopenEnd, t_);
        std::string phase = "on";
        if (e.start >= 0 && t_ < e.start) phase = "off";
        else if (e.start >= 0 && t_ < e.end) phase = "rampUp";
        if (e.reopenStart >= 0 && t_ >= e.reopenStart)
            phase = (t_ < e.reopenEnd) ? "rampDown" : "off";
        else if (e.shutInT0 >= 0 && t_ >= e.shutInT0)
            phase = (t_ < e.shutInT1) ? "rampDown" : "off";
        note("source/" + e.name, "source", e.name, phase, q);
    }
    return shutInJournal_;
}

std::vector<ValveOutReadout> TransientNetwork::valveOutReadouts() const
{
    std::vector<ValveOutReadout> out;
    const double rho = fluid_.rho;
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        const PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        if (!(geo.valveK > 0 || pd.closeStart >= 0 || pd.openStart >= 0
              || pd.valveEventsOn))
            continue;
        ValveOutReadout r;
        r.pipeName = pipeNames_[k];
        r.kv = pd.valveEventsOn
            ? eventTableAt(pd.eventT, pd.eventK, t_)
            : valveKAt(geo.valveK, pd.kClosed, pd.closeStart, pd.closeEnd,
                       pd.openStart, pd.openEnd, t_);
        const double area = pipeArea(geo.diameter);
        const double u = q_[k] / area;
        r.arch = area;
        r.uvalve = u;
        r.gvalve = rho * std::abs(q_[k]);
        r.valvdp = r.kv * rho * u * u / 2.0;
        r.pvalve = p_[static_cast<std::size_t>(geo.from)];
        out.push_back(r);
    }
    return out;
}

// Increment 5c-6 (leakout): the Leak group's output surface, read from the
// state the march already carries -- no new latches. The orifice law is
// re-read on the committed to-node pressure, the same state the accumulation
// in commitStep priced the last increment from, so a checker re-derives
// every number from the output alone:
//   PTLEAK = p_to                 (committed to-node pressure)
//   QTLKEX = Cd * A * sqrt(2 rho (p_to - 101325))  (0 while dp <= 0)
//   GTLEAK = rho * QTLKEX
//   WLLEAK = GTLEAK / A
//   LMLEAK = the running total the march accumulates each step
std::vector<LeakOutReadout> TransientNetwork::leakOutReadouts() const
{
    std::vector<LeakOutReadout> out;
    const double rho = fluid_.rho;
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        const PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        if (!geo.leakOn) continue;
        LeakOutReadout r;
        r.pipeName = pipeNames_[k];
        r.lmlkg = pd.leakRate;
        r.ptleak = p_[static_cast<std::size_t>(geo.to)];
        const double dp = r.ptleak - 101325.0;
        const double area = 0.25 * M_PI * geo.leakDiameter * geo.leakDiameter;
        if (dp > 0.0)
        {
            r.qtleak = geo.leakDischargeCoeff * area * std::sqrt(2.0 * rho * dp);
            r.gtleak = rho * r.qtleak;
        }
        r.wlleak = r.gtleak / area;
        out.push_back(r);
    }
    return out;
}

// Increment 5c-7 (pumpout): the Pump group's output surface, read from the
// state the march already carries -- no new latches. The committed rate q_ and
// the step's own speed/head latch are exactly what the momentum row priced,
// so a checker re-derives every number from the output alone:
//   PUMPSPEED = lastSpeed            (the N/Nref the last step used)
//   PUMPHEAD  = lastHead             (curve at the committed rate)
//   PUMPDP    = rho * g * PUMPHEAD
//   PUMPQT    = q_                   (signed along the pipe)
//   PUMPGT    = rho * PUMPQT
//   PUMPHP    = PUMPDP * PUMPQT
std::vector<PumpOutReadout> TransientNetwork::pumpOutReadouts() const
{
    std::vector<PumpOutReadout> out;
    const double rho = fluid_.rho;
    for (std::size_t k = 0; k < well_.size(); ++k)
    {
        if (well_[k].kind != 3) continue;
        PumpOutReadout r;
        r.pipeName = pipeNames_[k];
        r.pumpspeed = well_[k].lastSpeed;
        r.pumphead = well_[k].lastHead;
        r.pumpdp = rho * kGravity * r.pumphead;
        r.pumpqt = q_[k];
        r.pumpgt = rho * r.pumpqt;
        r.pumphp = r.pumpdp * r.pumpqt;
        out.push_back(r);
    }
    return out;
}

// 5.537 (STMACH): the station machinery output surface, one entry per
// declared stationMach{} element, read from the state the last solved step
// latched -- no new state. A checker re-derives every number from the rows
// alone: the speed schedule (closed-form lag), the running-units table, the
// quadratic curve rise at the committed rate (machRecycle for the
// compressor's latched recycle), the antisurge recycle law, the surge flag
// (rate below surgeFlow) and the check-valve seal latch (shutoff drive
// dp - rho g elevation + rise(q = 0) <= 0 from the committed pressures).
std::vector<StationMachReadout> TransientNetwork::machReadouts() const
{
    std::vector<StationMachReadout> out;
    for (std::size_t k = 0; k < well_.size(); ++k)
    {
        const WellboreDyn& w = well_[k];
        if (w.kind != 4 && w.kind != 5) continue;
        StationMachReadout r;
        r.name = w.machName;
        r.pipeName = pipeNames_[k];
        r.kind = w.kind == 4 ? 0 : 1;
        r.units = w.lastUnits;
        r.speed = w.lastSpeed;
        r.rise = w.lastRise;
        r.recycle = w.lastRecycle;
        r.surge = w.lastSurge;
        r.sealed = w.lastSealed;
        out.push_back(r);
    }
    return out;
}

// Increment 5c-8 (wellout): the Well group's output surface, read from the
// state the march already carries -- no new latches. Every number is the
// same one the existing `reservoir` line prints (reservoirReadouts re-reads
// the one-sided PI law on the committed node pressure), so a checker
// re-derives the row from the output alone:
//   PTRES   = pressure
//   GTWELL  = rho * influx
//   CGGWELL = rho * gasInflux      (gasInflux = influx * declared gasFraction)
//   GLWELL  = GTWELL - CGGWELL
std::vector<WellOutReadout> TransientNetwork::wellOutReadouts() const
{
    std::vector<WellOutReadout> out;
    const double rho = fluid_.rho;
    for (const ReservoirReadout& r : reservoirReadouts())
    {
        WellOutReadout o;
        o.name = r.name;
        o.nodeName = r.nodeName;
        o.ptres = r.pressure;
        o.gtwell = rho * r.influx;
        o.cggwell = rho * r.gasInflux;
        o.glwell = o.gtwell - o.cggwell;
        out.push_back(o);
    }
    return out;
}

// Increment 5c-9 (nodeout): the OLGA Node group's output surface, read from
// the state the march already carries -- no new latches. The four flow
// numbers re-derive the same one-sided PI influx the `reservoir` line prints
// (reservoirReadouts above), so a checker re-derives the row from the output
// alone; the four derivative numbers are that law's own closed-form slope:
//   PTBOU      = p_[node]
//   GTBOU      = rho * q
//   GGBOU      = rho * q * gasFraction
//   GLTHLBOU   = GTBOU - GGBOU
//   DGGDPB     = -rho * J * gasFraction        while p_res > p_node, else 0
//   DGLTHLDPB  = -rho * J * (1 - gasFraction)   while p_res > p_node, else 0
//   DPBDGG     = 1 / DGGDPB     (0 where the law is clamped or g == 0)
//   DPBDGLTHL  = 1 / DGLTHLDPB  (0 where clamped or gasFraction == 1)
std::vector<NodeOutReadout> TransientNetwork::nodeOutReadouts() const
{
    std::vector<NodeOutReadout> out;
    const double rho = fluid_.rho;
    for (const ReservoirEntry& r : reservoirs_)
    {
        NodeOutReadout o;
        o.name = r.name;
        o.nodeName = net_.nodeNames[r.nodeIndex];
        const double influx = std::max(r.J * (r.pressure - p_[r.nodeIndex]), 0.0);
        o.ptbou = p_[r.nodeIndex];
        o.gtbou = rho * influx;
        o.ggbou = rho * influx * r.gasFraction;
        o.glthlbou = o.gtbou - o.ggbou;
        const bool on = r.pressure > p_[r.nodeIndex];
        o.dggdpb = on ? -rho * r.J * r.gasFraction : 0.0;
        o.dglthldpb = on ? -rho * r.J * (1.0 - r.gasFraction) : 0.0;
        o.dpbdgg = (on && r.gasFraction > 0) ? 1.0 / o.dggdpb : 0.0;
        o.dpbdglthl = (on && r.gasFraction < 1.0) ? 1.0 / o.dglthldpb : 0.0;
        out.push_back(o);
    }
    return out;
}

// Increment 5c-10 (branchout): the OLGA Branch group's output surface, read
// from the state the march already carries -- no new latches. The row at the
// committed solution reads (line ~1900)
//   inertia/dt * (q - qPrev) = dp - grav - fr - vd - cc + headPa
// so the four reported drops are the row's own terms re-evaluated on the
// committed (q_, p_): the base-valve + SSSV/choke + controller K ride one
// valve account (the same schedule re-reads valveOut/sssv/ctrl print), the
// convective shape term is the declared beta pair, and the two remaining
// accounts -- inertance (consecutive frames' Q and dt) and the machine rise
// (the ESP pumpOut row or the 5.537 stationMach row) -- are re-derivable
// from the output alone:
//   DPBR      = p_from - p_to
//   DPGBR     = rho * g * elevation
//   DPFBR     = R > 0 ? R * q : frictionDp(geo, fluid, q, drive)
//   DPABR     = kv * rho * |q| q / (2 A^2) + convective * |q| q
//   MEANPTBRCT = (p_from + p_to) / 2
//   TOTRHO    = rho
//   TOTMASS   = rho * A * L
std::vector<BranchOutReadout> TransientNetwork::branchOutReadouts() const
{
    std::vector<BranchOutReadout> out;
    const double rho = fluid_.rho;
    for (std::size_t k = 0; k < pipes_.size(); ++k)
    {
        const PipeDyn& pd = pipes_[k];
        const NetworkPipe& geo = pd.geo;
        BranchOutReadout r;
        r.pipeName = pipeNames_[k];
        const double pF = p_[static_cast<std::size_t>(geo.from)];
        const double pT = p_[static_cast<std::size_t>(geo.to)];
        const double dp = pF - pT;
        const double grav = rho * kGravity * geo.elevation;
        const double drive = dp - grav;
        const double q = q_[k];
        const double area = pipeArea(geo.diameter);
        // The row's valve account, re-read at the report clock: base valve
        // (same schedule valveOut re-reads), the wellbore element's K, and
        // the controller's committed opening -- each latched or closed-form.
        double kv = pd.valveEventsOn
            ? eventTableAt(pd.eventT, pd.eventK, t_)
            : valveKAt(geo.valveK, pd.kClosed, pd.closeStart, pd.closeEnd,
                       pd.openStart, pd.openEnd, t_);
        const WellboreDyn& w = well_[k];
        if (w.kind == 1)
            kv += sssvKAt(w.openK, w.closedK, w.closeStart, w.closeEnd,
                          w.reopenStart, w.reopenEnd, t_);
        else if (w.kind == 2)
            kv += w.extraK;
        if (geo.controllerModern)
            kv += (1.0 - pd.ctrlOpeningLatch) * 1.0e4;
        r.dpbr = dp;
        r.dpgbr = grav;
        r.dpfbr = geo.coupledResistance > 0
                      ? geo.coupledResistance * q
                      : frictionDp(geo, fluid_, q, drive);
        r.dpabr = kv * rho * std::abs(q) * q / (2.0 * area * area)
                + pd.convective * std::abs(q) * q;
        r.meanptbrct = (pF + pT) / 2.0;
        r.totrho = rho;
        r.totmass = rho * area * geo.length;
        out.push_back(r);
    }
    return out;
}

// Increment 5c-11 (volumeout): the OLGA Volume group's output surface, read
// from the committed per-node inventory the march already books -- no new
// latches. The lumped node is the section: VOLUME is the declared volume,
// HOL = vL/V is exactly the `node` line's alpha, BEHYD = vH/V is the hydrate
// share of the section, and AL = 1 - HOL - BEHYD is the void the compliance
// fills with gas. The kinetics step moves volume between vL and vH but
// conserves their sum, so the inventory change between frames closes against
// the same frames' transport fluxes (pipe Q * upwind alpha, per-entry
// source * fraction, PI influx * (1 - gasFraction)) from the output alone.
std::vector<VolumeOutReadout> TransientNetwork::volumeOutReadouts() const
{
    std::vector<VolumeOutReadout> out;
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        const NodeDyn& nd = nodes_[i];
        VolumeOutReadout r;
        r.nodeName = net_.nodeNames[i];
        r.volume = nd.volume;
        if (nd.volume > 0)
        {
            r.hol = nd.vL / nd.volume;
            r.behyd = nd.vH / nd.volume;
            r.al = 1.0 - r.hol - r.behyd;
        }
        out.push_back(r);
    }
    return out;
}

// Increment 5c-12 (sourceout): the OLGA Source group's output surface, read
// from the committed source schedule the march re-sums every step -- no new
// latches. Each entry's rate is its own schedule re-read at the report clock
// (the same t_ step() priced the transport with, so a node's entries sum to
// the nd.source the vL bookkeeping used), and the mass rates are that rate
// through the one fluid density and the ENTRY's own declared fraction:
//   GTSOUR = rho * q, GLSOUR = rho * q * fraction (per entry, not a shared
//   node-level number; entries on a shared node sum to the booked share),
//   CGGSOUR = GTSOUR - GLSOUR, PTSOUR = p at the target node (the same
//   frame's `node` line p)
std::vector<SourceOutReadout> TransientNetwork::sourceOutReadouts() const
{
    std::vector<SourceOutReadout> out;
    const double rho = fluid_.rho;
    for (const SourceEntry& e : sourceEntries_)
    {
        SourceOutReadout r;
        r.srcName = e.name;
        r.nodeName = net_.nodeNames[e.nodeIndex];
        r.q = e.eventsOn ? eventTableAt(e.eventT, e.eventRate, t_)
                         : sourceRateAt(e.rate, e.openRate, e.start, e.end,
                                        e.reopenStart, e.reopenEnd, t_);
        r.gtsour = rho * r.q;
        r.glsour = rho * r.q * e.fraction;
        r.cggsour = r.gtsour - r.glsour;
        r.ptsour = p_[e.nodeIndex];
        out.push_back(r);
    }
    return out;
}

// 5.475 (G2): the OLGA Global group's honest single-phase subset, read from
// the committed inventory and the report-only cumulative ledger the march
// keeps (see GlobalOutReadout in the header):
//   RMLGT      = rho * sum_free (vL + vH)
//   RMTOT0     = rho * initialInventory_
//   RMDEL      = (RMLGT - RMTOT0) / RMTOT0
//   ABSMASSERR = |RMLGT - RMTOT0 - rho * cumNetVol_|
//   RELMASSERR = ABSMASSERR / RMLGT0
//   NINTGR     = stepsCommitted_
//   VOLGBL     = max |step volume residual| / total free volume
//   HT         = lastDt_
GlobalOutReadout TransientNetwork::globalOutReadout() const
{
    GlobalOutReadout r;
    const double rho = fluid_.rho;
    double cur = 0.0;
    for (const NodeDyn& nd : nodes_)
        if (!nd.fixed) cur += nd.vL + nd.vH;
    r.rmlgt = rho * cur;
    r.rmtot0 = rho * initialInventory_;
    r.rmdel = initialInventory_ > 0.0
                  ? (cur - initialInventory_) / initialInventory_
                  : 0.0;
    const double absErr = std::fabs(rho * (cur - initialInventory_ - cumNetVol_));
    r.absMassErr = absErr;
    r.relMassErr = r.rmtot0 > 0.0 ? absErr / r.rmtot0 : 0.0;
    r.nintgr = stepsCommitted_;
    r.volgbl = volErrMax_;
    r.ht = lastDt_;
    return r;
}

double TransientNetwork::pipeConsistencyOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.consistency;
}

Rheology TransientNetwork::partnerRheologyOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].geo.partnerRheology;
}

void TransientNetwork::setCoupledInertia(label k, double inertia)
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    // Checked before anything else, so a caller cannot be told a pipe has no
    // partner when what it handed over was not an inertance.
    if (!(std::isfinite(inertia) && inertia > 0))
        cfFatal("transient: a partner region's inertance must be a positive,"
                " finite rho*Volume/Area^2; got " + std::to_string(inertia)
                + " (kg/m4)");
    PipeDyn& pd = pipes_[static_cast<std::size_t>(k)];
    if (pd.geo.coupledResistance <= 0)
        cfFatal("transient: pipe '" + pipeNames_[static_cast<std::size_t>(k)]
                + "' has no partner model, so it has no measured inertance to"
                  " take");
    pd.inertia = inertia;
    pending_ = false;
}

void TransientNetwork::setCoupledConvective(label k, double coefficient)
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    // Signed on purpose: a region whose outlet section is fuller than its inlet
    // one bills the row, a region that sheds momentum flux pays it. So the only
    // thing that cannot be a coefficient is a number that is not a number.
    if (!std::isfinite(coefficient))
        cfFatal("transient: a partner region's convective coefficient must be a"
                " finite rho*(betaOut-betaIn)/A^2; got "
                + std::to_string(coefficient) + " (kg/m6)");
    PipeDyn& pd = pipes_[static_cast<std::size_t>(k)];
    if (pd.geo.coupledResistance <= 0)
        cfFatal("transient: pipe '" + pipeNames_[static_cast<std::size_t>(k)]
                + "' has no partner model, so it has no measured profile change to"
                  " charge its row with");
    pd.convective = coefficient;
    pending_ = false;
}

double TransientNetwork::coupledConvectiveOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].convective;
}

double TransientNetwork::pipeConvectiveOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].convective;
}

double TransientNetwork::pipeBetaInOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].betaIn;
}

double TransientNetwork::pipeBetaOutOf(label k) const
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    return pipes_[static_cast<std::size_t>(k)].betaOut;
}

void TransientNetwork::setCoupledResistance(label k, double resistance)
{
    if (k < 0 || static_cast<std::size_t>(k) >= pipes_.size())
        cfFatal("transient: no pipe at index " + std::to_string(k));
    if (!(resistance > 0))
        cfFatal("transient: coupled pipe '" + pipeNames_[k] + "' needs a"
                " positive resistance, got " + std::to_string(resistance));
    const PipeDyn& pd = pipes_[static_cast<std::size_t>(k)];
    requireNoValve(pipeNames_[k], pd.geo.valveK, pd.closeStart, pd.openStart,
                   pd.valveEventsOn);
    pipes_[static_cast<std::size_t>(k)].geo.coupledResistance = resistance;
    // whatever was pending was solved with the old coefficient, so it is no
    // longer a state of the system and has to be re-solved
    pending_ = false;
}

std::vector<double> TransientNetwork::liquidVolumes() const
{
    std::vector<double> v(nodes_.size());
    for (std::size_t i = 0; i < nodes_.size(); ++i) v[i] = nodes_[i].vL;
    return v;
}

std::vector<double> TransientNetwork::hydrateVolumes() const
{
    std::vector<double> v(nodes_.size());
    for (std::size_t i = 0; i < nodes_.size(); ++i) v[i] = nodes_[i].vH;
    return v;
}

std::vector<double> TransientNetwork::liquidFractions() const
{
    std::vector<double> a(nodes_.size(), 0.0);
    for (std::size_t i = 0; i < nodes_.size(); ++i)
        a[i] = nodes_[i].volume > 0 ? nodes_[i].vL / nodes_[i].volume : 0.0;
    return a;
}

std::vector<double> TransientNetwork::hydrateFractions() const
{
    std::vector<double> h(nodes_.size(), 0.0);
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        const double tot = nodes_[i].vL + nodes_[i].vH;
        h[i] = tot > 0 ? nodes_[i].vH / tot : 0.0;
    }
    return h;
}

// J4 (5.452): empty unless the case declared energy{} (standing traces print
// exactly what they printed before).
std::vector<double> TransientNetwork::nodeTemperatures() const
{
    if (!energyOn_) return {};
    std::vector<double> t(nodes_.size(), 0.0);
    for (std::size_t i = 0; i < nodes_.size(); ++i) t[i] = nodes_[i].T;
    return t;
}

TransientSeries runTransient(const TransientCase& c, double dt,
                             double endTime, int reportEvery, double startTime,
                             const std::string& endController)
{
    TransientNetwork sim(c);
    sim.setStartTime(startTime);
    // 5.313: resolve the termination controller once; the name must name a
    // pipe carrying a controller, otherwise the march refuses to run.
    label endPipe = -1;
    if (!endController.empty())
    {
        const std::vector<std::string>& names = sim.pipeNames();
        for (std::size_t i = 0; i < names.size(); ++i)
            if (names[i] == endController) { endPipe = static_cast<label>(i); break; }
        if (endPipe < 0)
            cfFatal("transient: endController names no pipe: " + endController);
        if (sim.pipeControllerKind(endPipe) == 0)
            cfFatal("transient: endController pipe carries no controller: "
                    + endController);
    }
    TransientSeries out;
    out.nodeNames.assign(sim.nodeNames().begin(), sim.nodeNames().end());
    out.pipeNames.reserve(c.pipes.size());
    for (const TransientPipeConfig& p : c.pipes) out.pipeNames.push_back(p.name);

    auto sample = [&]()
    {
        TransientSample s;
        s.t = sim.time();
        s.pressure = sim.pressure();
        s.liquidFraction = sim.liquidFractions();
        s.hydrateFraction = sim.hydrateFractions();
        s.flowRate = sim.pipeFlows();
        out.samples.push_back(std::move(s));
    };

    sample();
    const int report = std::max(1, reportEvery);
    // 5.66 / C4: endTime no longer has to be a multiple of dt. The step count
    // is ceil(endTime/dt) with a tolerance so a floating-point near-multiple
    // (0.12/0.03 == 4.000000000000001) still counts as its integer, and the
    // LAST step is clamped to the remainder h = endTime - (n-1) dt, which the
    // implicit row reads through its own dt argument. tPrev is indexed, not
    // accumulated, so the clamp is exact. A case whose endTime IS a multiple
    // of dt gets h == dt on every step and the same sample set as before.
    if (!(dt > 0) || !(endTime > 0))
        cfFatal("transient: dt and endTime must both be positive");
    // 5.307: the span walked is endTime - startTime; startTime = 0 (the
    // default) is 5.66's loop bit for bit.
    if (!(startTime >= 0) || !(startTime < endTime))
        cfFatal("transient: startTime must be in [0, endTime)");
    const double span = endTime - startTime;
    const int nSteps = static_cast<int>(std::ceil(span / dt - 1e-9));
    for (int i = 1; i <= nSteps; ++i)
    {
        const double tPrev = startTime + std::min((i - 1) * dt, span);
        const double h = std::min(dt, endTime - tPrev);
        sim.step(h);
        // 5.313: the termination controller. The opening is read off the
        // committed state (the same state the sample will emit), so the
        // final frame is the firing frame.
        const bool endFired = endPipe >= 0
                           && sim.pipeControllerOpening(endPipe) == 0.0;
        if (i % report == 0 || i == nSteps || endFired) sample();
        if (endFired) break;
    }
    return out;
}

TransientSeries runTransient(const TransientCase& c,
                             const TransientTimeControls& controls)
{
    // no criterion declared (cfl/dpMax/massFactor all 0) keeps the fixed-step
    // march bit for bit.
    const bool adaptive = controls.cfl > 0 || controls.dpMax > 0
                        || controls.massFactor > 0;
    if (!adaptive)
        return runTransient(c, controls.dt, controls.endTime,
                            controls.reportEvery, controls.startTime,
                            controls.endController);

    // 5.68 / D5: CFL-adaptive stepping. The next dt is the Courant rule over
    // the whole network read off the flows the step just committed; the FIRST
    // step is the case's own dt. t accumulates -- with varying dt there is no
    // index to position a step -- and the last step is clamped to
    // endTime - t, with t snapped to endTime exactly when the clamp fires.
    if (!(controls.dt > 0) || !(controls.endTime > 0))
        cfFatal("transient: dt and endTime must both be positive");
    if (!(controls.dtMin > 0))
        cfFatal("transient: adaptive stepping needs dtMin > 0");
    if (controls.dtMax < controls.dtMin)
        cfFatal("transient: dtMax must not be below dtMin");
    if (!(controls.startTime >= 0) || !(controls.startTime < controls.endTime))
        cfFatal("transient: startTime must be in [0, endTime)");

    TransientNetwork sim(c);
    sim.setStartTime(controls.startTime);
    // 5.313: resolve the termination controller once (same refusal as the
    // fixed-step overload).
    label endPipe = -1;
    if (!controls.endController.empty())
    {
        const std::vector<std::string>& names = sim.pipeNames();
        for (std::size_t i = 0; i < names.size(); ++i)
            if (names[i] == controls.endController)
                endPipe = static_cast<label>(i);
        if (endPipe < 0)
            cfFatal("transient: endController names no pipe: "
                    + controls.endController);
        if (sim.pipeControllerKind(endPipe) == 0)
            cfFatal("transient: endController pipe carries no controller: "
                    + controls.endController);
    }
    TransientSeries out;
    out.nodeNames.assign(sim.nodeNames().begin(), sim.nodeNames().end());
    out.pipeNames.reserve(c.pipes.size());
    for (const TransientPipeConfig& p : c.pipes) out.pipeNames.push_back(p.name);

    auto sample = [&]()
    {
        TransientSample s;
        s.t = sim.time();
        s.pressure = sim.pressure();
        s.liquidFraction = sim.liquidFractions();
        s.hydrateFraction = sim.hydrateFractions();
        s.flowRate = sim.pipeFlows();
        out.samples.push_back(std::move(s));
    };

    sample();
    const int report = std::max(1, controls.reportEvery);
    double dtCur = controls.dt;
    double t = controls.startTime; // 5.307: the tables hold on this clock
    long long nSteps = 0;
    while (t < controls.endTime - 1e-12)
    {
        const double rest = controls.endTime - t;
        const bool clampFires = rest <= dtCur;
        const double h = clampFires ? rest : dtCur;
        // 5.306: the clamps in effect at this step's start clock -- the floor
        // the recompute shrinks against, and the pair the next dt is clamped
        // by (read again at the new clock, where that step starts).
        const std::pair<double, double> clamps = controls.dtClampsAt(t);
        double committed = h;
        if (controls.stepAgain)
        {
            // 5.305: the recompute rule. A shrunk step commits less than the
            // clamp's remainder, so the finish test moves from `clampFires`
            // to the clock itself; with the key off, committed == h and the
            // march is 5.303's bit for bit.
            const TransientNetwork::StepRecompute sr = sim.stepRecompute(
                h, controls.cfl, controls.dpMax, controls.massFactor,
                controls.stepAgainShrink, clamps.first,
                controls.stepAgainMax);
            committed = sr.dtUsed;
        }
        else
            sim.step(h);
        ++nSteps;
        t += committed;
        const bool done = t >= controls.endTime - 1e-12;
        if (done) t = controls.endTime;
        // 5.313: the termination controller, read off the committed state.
        const bool endFired = endPipe >= 0
                           && sim.pipeControllerOpening(endPipe) == 0.0;
        if (nSteps % report == 0 || done || endFired) sample();
        if (endFired) break;
        const std::pair<double, double> next = controls.dtClampsAt(t);
        dtCur = sim.adaptiveStep(controls.cfl, controls.dpMax,
                                 controls.preFactor, controls.massFactor,
                                 next.first, next.second);
    }
    return out;
}

// ---- 5.538 (LOOPDYN): general-loop fully-distributed transient solver -----
namespace
{

/// Signed friction drop (Pa) over one distributed control volume of length l
/// on a circular Newtonian pipe: the same Churchill wall law as
/// pipeFrictionPa, priced on the control volume's own length, made odd in Q.
double loopFrictionPa(const FluidProperties& fl, double area, double l,
                      double diameter, double roughness, double q)
{
    if (q == 0.0) return 0.0;
    const double v = q / area;
    const double re = fl.rho * std::abs(v) * diameter / fl.mu;
    const double f = churchillFriction(re, roughness / diameter);
    const double dp = (f * l / diameter) * fl.rho * v * v / 2.0;
    return q > 0.0 ? dp : -dp;
}

/// d(dpFriction)/dQ by central differencing on the monotone odd law; falls
/// back to the laminar slope 128 mu l/(pi d^4) near Q = 0 (the same floor
/// frictionSlope uses, on this control volume's length).
double loopFrictionSlope(const FluidProperties& fl, double area, double l,
                         double diameter, double roughness, double q)
{
    const double h = std::max(1e-5 * std::abs(q), 1e-12);
    const double d = (loopFrictionPa(fl, area, l, diameter, roughness, q + h)
                    - loopFrictionPa(fl, area, l, diameter, roughness, q - h))
                   / (2.0 * h);
    const double lam = 128.0 * fl.mu * l
                     / (M_PI * std::pow(diameter, 4));
    return (std::isfinite(d) && d > 0.0) ? std::max(d, 0.2 * lam) : lam;
}

} // namespace

// 5.737 (LOOP2P): the mixture properties one face is priced on -- the linear
// mix on the face's upwind cell's committed holdup (face 0 -> cell 0, face k
// -> cell k-1, face N -> cell N-1). The holdup enters the hydraulic rows
// frozen at the step's committed value (operator splitting: the alpha field
// never enters the Newton Jacobian); single-phase cases return fluid_ bit
// for bit.
FluidProperties DistributedLoop::loopFaceProps(std::size_t e, int k) const
{
    if (!twoFluid_) return fluid_;
    const LoopPipe& p = pipes_[e];
    // face 0 -> cell 0; face k (0 < k <= N) -> cell k-1, so face N reads the
    // pipe's last cell.
    const int j = (k == 0) ? 0 : k - 1;
    const double a = p.alpha[static_cast<std::size_t>(j)];
    FluidProperties fl;
    fl.rho = a * rhoL_ + (1.0 - a) * rhoG_;
    fl.mu = a * muL_ + (1.0 - a) * muG_;
    return fl;
}

// 5.737 (LOOP2P): the holdup transport half of the split. The hydraulics
// above priced alpha frozen at the old step's committed cells; this half
// marches every cell's holdup by an implicit Euler upwind balance on the
// newly committed face flows:
//   V/dt (a_j - a_j_old) = qIn aUpIn - qOut aUpOut
// with the upwind concentration read off the flow direction: a face flowing
// forward carries its upwind cell's new alpha (face 0 carries the from
// node's declared holdup), a face flowing backward carries the other side's.
// One dense N x N solve per pipe (sections are small; the same dense solver
// the hydraulic Newton uses). Closed form per pipe, so a checker replays the
// transport exactly from the printed face flows.
void DistributedLoop::transportAlpha(double dt)
{
    if (!twoFluid_) return;
    for (std::size_t e = 0; e < pipes_.size(); ++e)
    {
        LoopPipe& p = pipes_[e];
        const int N = p.sections;
        const double V = p.area * p.dx;
        const std::vector<double> prevA = p.alpha;
        std::vector<double> a(N, 0.0);
        std::vector<std::vector<double>> J(N, std::vector<double>(N, 0.0));
        std::vector<double> rhs(N, 0.0);
        for (int j = 0; j < N; ++j)
        {
            const std::size_t ju = static_cast<std::size_t>(j);
            const double qIn = p.q[static_cast<std::size_t>(j)];
            const double qOut = p.q[static_cast<std::size_t>(j) + 1];
            double diag = V / dt;
            double known = V / dt * prevA[ju];
            // inflow through face j
            if (qIn > 0.0)
            {
                if (j == 0)
                    known += qIn * nodeAlpha_[p.from];
                else
                    J[ju][ju - 1] -= qIn; // carries cell j-1's new alpha
            }
            else
                diag -= qIn; // reverse flow: the face carries a_j itself
            // outflow through face j+1
            if (j + 1 < N)
            {
                if (qOut > 0.0)
                    diag += qOut; // carries a_j itself
                else
                    J[ju][ju + 1] += qOut; // reverse inflow from cell j+1
            }
            else // j == N-1, the far face
            {
                if (qOut > 0.0)
                    diag += qOut;
                else
                    known -= qOut * nodeAlpha_[p.to];
            }
            J[ju][ju] = diag;
            rhs[ju] = known;
        }
        detail::solveDenseLinear(J, rhs);
        for (int j = 0; j < N; ++j)
        {
            if (!std::isfinite(rhs[static_cast<std::size_t>(j)]))
                cfFatal("loopDyn: non-finite alpha transport iterate");
            a[static_cast<std::size_t>(j)] = rhs[static_cast<std::size_t>(j)];
        }
        // Clamp round-off so the holdup stays a holdup (the implicit upwind
        // scheme is monotone; the solve only wiggles at the 1e-16 level).
        for (int j = 0; j < N; ++j)
        {
            double& aj = a[static_cast<std::size_t>(j)];
            aj = std::min(1.0, std::max(0.0, aj));
        }
        p.alpha = a;
    }
}

DistributedLoop::DistributedLoop(const TransientCase& c)
{
    if (!c.loopDyn.on)
        cfFatal("loopDyn: DistributedLoop needs the loopDyn{} block");
    fluid_ = c.fluid;
    if (!(fluid_.rho > 0.0) || !(fluid_.mu > 0.0))
        cfFatal("loopDyn: fluid rho and mu must be positive");
    // 5.737 (LOOP2P): the declarative two-phase mixture (values already
    // validated by the loader); absent keeps the single-phase solver.
    twoFluid_ = c.loopDyn.twoFluidOn;
    if (twoFluid_)
    {
        rhoL_ = c.loopDyn.rhoL;
        rhoG_ = c.loopDyn.rhoG;
        muL_ = c.loopDyn.muL;
        muG_ = c.loopDyn.muG;
    }
    if (c.nodes.empty())
        cfFatal("loopDyn: the case declares no nodes");
    if (c.pipes.empty())
        cfFatal("loopDyn: the case declares no pipes");
    std::vector<double> initP;
    for (const TransientNodeConfig& n : c.nodes)
    {
        LoopNode nd;
        nd.name = n.name;
        nd.volume = n.volume;
        nd.bulk = n.bulkModulus;
        nd.fixed = n.pressureFixed;
        if (!std::isfinite(n.pressure))
            cfFatal("loopDyn: node '" + n.name + "' pressure is not finite");
        if (!nd.fixed)
        {
            if (!(nd.volume > 0.0) || !std::isfinite(nd.volume))
                cfFatal("loopDyn: free node '" + n.name + "' needs a positive"
                        " volume");
            if (!(nd.bulk > 0.0) || !std::isfinite(nd.bulk))
                cfFatal("loopDyn: free node '" + n.name + "' needs a positive"
                        " bulkModulus");
        }
        if (!nd.fixed) nd.unk = static_cast<int>(nFree_++);
        nodeNames_.push_back(n.name);
        nodes_.push_back(nd);
        initP.push_back(n.pressure);
        // 5.737 (LOOP2P): the static declared holdup the node supplies to
        // pipes that draw from it (inherit the twoFluid alpha0 when absent).
        nodeAlpha_.push_back(twoFluid_
                                 ? (n.loopAlpha >= 0.0 ? n.loopAlpha
                                                       : c.loopDyn.alpha0)
                                 : 0.0);
    }
    // 5.539 (LOOPDRV): attach the per-node boundary pressure / injection
    // schedules and fold the boundary pressure at t = 0 into the initial
    // node pressures the pipe cells interpolate from.
    pressSched_.assign(nodes_.size(), LoopSchedule{});
    injSched_.assign(nodes_.size(), LoopSchedule{});
    auto attach = [&](const std::vector<TransientLoopSchedule>& src,
                      std::vector<LoopSchedule>& dst, bool pressure)
    {
        for (const TransientLoopSchedule& s : src)
        {
            std::size_t idx = nodes_.size();
            for (std::size_t i = 0; i < nodes_.size(); ++i)
                if (nodes_[i].name == s.nodeName) { idx = i; break; }
            if (idx == nodes_.size())
                cfFatal("loopDyn: schedule names unknown node '" + s.nodeName
                        + "'");
            if (pressure && !nodes_[idx].fixed)
                cfFatal("loopDyn: pressureSchedule node '" + s.nodeName
                        + "' is not a fixed-pressure node");
            if (!pressure && nodes_[idx].fixed)
                cfFatal("loopDyn: injectionSchedule node '" + s.nodeName
                        + "' is a fixed-pressure node");
            dst[idx].t = s.eventT;
            dst[idx].v = s.eventValue;
            dst[idx].on = true;
        }
    };
    attach(c.loopDyn.pressureSchedules, pressSched_, true);
    attach(c.loopDyn.injectionSchedules, injSched_, false);
    for (std::size_t i = 0; i < nodes_.size(); ++i)
        if (nodes_[i].fixed && pressSched_[i].on)
            initP[i] = eventTableAt(pressSched_[i].t, pressSched_[i].v, 0.0);
    for (const TransientPipeConfig& pc : c.pipes)
    {
        LoopPipe p;
        p.name = pc.name;
        p.from = p.to = std::string::npos;
        for (std::size_t i = 0; i < nodes_.size(); ++i)
        {
            if (nodes_[i].name == pc.fromName) p.from = i;
            if (nodes_[i].name == pc.toName) p.to = i;
        }
        if (p.from == std::string::npos)
            cfFatal("loopDyn: pipe '" + pc.name + "' from unknown node '"
                    + pc.fromName + "'");
        if (p.to == std::string::npos)
            cfFatal("loopDyn: pipe '" + pc.name + "' to unknown node '"
                    + pc.toName + "'");
        p.length = pc.length;
        p.diameter = pc.diameter;
        p.roughness = pc.roughness;
        p.elevation = pc.elevation;
        p.initialFlow = pc.initialFlow;
        if (!(p.length > 0.0) || !std::isfinite(p.length))
            cfFatal("loopDyn: pipe '" + pc.name + "' length must be positive");
        if (!(p.diameter > 0.0) || !std::isfinite(p.diameter))
            cfFatal("loopDyn: pipe '" + pc.name + "' diameter must be"
                    " positive");
        if (!(p.roughness >= 0.0) || !std::isfinite(p.roughness))
            cfFatal("loopDyn: pipe '" + pc.name + "' roughness must be"
                    " non-negative");
        if (!std::isfinite(p.elevation) || !std::isfinite(p.initialFlow))
            cfFatal("loopDyn: pipe '" + pc.name + "' elevation/initialFlow"
                    " is not finite");
        p.sections = pc.sections > 0 ? pc.sections : c.loopDyn.sections;
        if (p.sections < 1)
            cfFatal("loopDyn: pipe '" + pc.name + "' needs at least one"
                    " section");
        p.bulk = pc.bulkModulus >= 0.0 ? pc.bulkModulus
                                       : c.loopDyn.bulkModulus;
        if (!(p.bulk > 0.0) || !std::isfinite(p.bulk))
            cfFatal("loopDyn: pipe '" + pc.name + "' bulkModulus must be"
                    " positive");
        p.area = 0.25 * M_PI * p.diameter * p.diameter;
        p.dx = p.length / p.sections;
        p.faceOff = nFaces_;
        p.cellOff = nCells_;
        nFaces_ += static_cast<std::size_t>(p.sections) + 1;
        nCells_ += static_cast<std::size_t>(p.sections);
        p.q.assign(static_cast<std::size_t>(p.sections) + 1, p.initialFlow);
        p.pc.resize(static_cast<std::size_t>(p.sections));
        // 5.737 (LOOP2P): the pipe's initial per-cell holdup (inherit the
        // twoFluid alpha0 when the pipe does not override it).
        const double pipeA0 =
            twoFluid_ ? (pc.alpha0 >= 0.0 ? pc.alpha0 : c.loopDyn.alpha0)
                      : 0.0;
        p.alpha.assign(static_cast<std::size_t>(p.sections), pipeA0);
        const double pa = initP[p.from];
        const double pb = initP[p.to];
        for (int j = 0; j < p.sections; ++j)
            p.pc[static_cast<std::size_t>(j)] =
                pa + (j + 0.5) / p.sections * (pb - pa);
        pipeNames_.push_back(pc.name);
        pipes_.push_back(std::move(p));
    }
    p_ = initP;
    t_ = 0.0;
    if (c.loopDyn.steadyInit)
        solveSteady();
}

// 5.539 (LOOPDRV): steady hydraulic pre-heat on the same discrete grid --
// the transient rows with the inertia and storage terms dropped:
//   faces:  -(pUp - pDown) + grav + fr(l, Q_k) = 0
//   cells:  -(Q_j - Q_{j+1}) = 0
//   free:   -netIn = 0
// One dense Newton solve from the declared state; the result replaces the
// declared pipe flows, cell pressures and free node pressures at t = 0, so
// the first implicit step starts from a state that is already a fixed point
// of the transient rows (and the fixed-pressure datum anchors the pressure
// level). Without a fixed-pressure node the steady system has no pressure
// datum, so the constructor refuses it.
void DistributedLoop::solveSteady()
{
    bool anyFixed = false;
    for (const LoopNode& nd : nodes_) anyFixed = anyFixed || nd.fixed;
    if (!anyFixed)
        cfFatal("loopDyn: steadyInit needs at least one fixed-pressure node"
                " (the steady system has no pressure datum otherwise)");
    const std::size_t nFace = nFaces_;
    const std::size_t nCell = nCells_;
    const std::size_t nNode = nodes_.size();
    const std::size_t nEq = nFace + nCell + nFree_;
    const std::size_t nodeBase = nFace + nCell;

    std::vector<double> x(nEq, 0.0);
    for (const LoopPipe& p : pipes_)
    {
        for (int k = 0; k <= p.sections; ++k)
            x[p.faceOff + static_cast<std::size_t>(k)] =
                p.q[static_cast<std::size_t>(k)];
        for (int j = 0; j < p.sections; ++j)
            x[nFace + p.cellOff + static_cast<std::size_t>(j)] =
                p.pc[static_cast<std::size_t>(j)];
    }
    for (std::size_t i = 0; i < nNode; ++i)
        if (!nodes_[i].fixed)
            x[nodeBase + static_cast<std::size_t>(nodes_[i].unk)] = p_[i];

    auto nodeCol = [&](std::size_t i) -> long long
    {
        const LoopNode& nd = nodes_[i];
        return nd.fixed ? -1
                        : static_cast<long long>(
                              nodeBase + static_cast<std::size_t>(nd.unk));
    };
    auto nodeVal = [&](std::size_t i) -> double
    {
        const LoopNode& nd = nodes_[i];
        return nd.fixed
                   ? p_[i]
                   : x[nodeBase + static_cast<std::size_t>(nd.unk)];
    };

    std::vector<double> r(nEq);
    std::vector<std::vector<double>> J(nEq, std::vector<double>(nEq, 0.0));
    double maxRel = 1.0;
    int iter = 0;
    bool converged = false;
    for (iter = 0; iter < gates::transientNewtonMaxIter; ++iter)
    {
        std::fill(r.begin(), r.end(), 0.0);
        for (std::size_t i = 0; i < nEq; ++i)
            std::fill(J[i].begin(), J[i].end(), 0.0);
        maxRel = 0.0;

        // ---- face momentum rows (no inertia) ----
        for (std::size_t e = 0; e < pipes_.size(); ++e)
        {
            const LoopPipe& p = pipes_[e];
            const int N = p.sections;
            for (int k = 0; k <= N; ++k)
            {
                const std::size_t row =
                    p.faceOff + static_cast<std::size_t>(k);
                const bool boundary = (k == 0 || k == N);
                const double l = boundary ? 0.5 * p.dx : p.dx;
                const double q = x[row];
                double pUp = 0.0, pDown = 0.0;
                long long colUp = -1, colDown = -1;
                if (k == 0)
                {
                    pUp = nodeVal(p.from);
                    colUp = nodeCol(p.from);
                    colDown = static_cast<long long>(nFace + p.cellOff);
                    pDown = x[static_cast<std::size_t>(colDown)];
                }
                else if (k == N)
                {
                    colUp = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(N - 1));
                    pUp = x[static_cast<std::size_t>(colUp)];
                    pDown = nodeVal(p.to);
                    colDown = nodeCol(p.to);
                }
                else
                {
                    colUp = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(k - 1));
                    colDown = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(k));
                    pUp = x[static_cast<std::size_t>(colUp)];
                    pDown = x[static_cast<std::size_t>(colDown)];
                }
                const double grav =
                    loopFaceProps(e, k).rho * kGravity * p.elevation
                    * (l / p.length);
                const FluidProperties ffl = loopFaceProps(e, k);
                const double fr = loopFrictionPa(ffl, p.area, l,
                                                 p.diameter, p.roughness, q);
                const double slope = loopFrictionSlope(
                    ffl, p.area, l, p.diameter, p.roughness, q);
                r[row] = -(pUp - pDown) + grav + fr;
                J[row][row] = slope;
                if (colUp >= 0)
                    J[row][static_cast<std::size_t>(colUp)] -= 1.0;
                if (colDown >= 0)
                    J[row][static_cast<std::size_t>(colDown)] += 1.0;
                const double scale =
                    std::abs(pUp - pDown) + std::abs(grav) + std::abs(fr)
                    + 1.0;
                maxRel = std::max(maxRel, std::abs(r[row]) / scale);
            }
        }

        // ---- cell continuity rows (no storage) ----
        for (std::size_t e = 0; e < pipes_.size(); ++e)
        {
            const LoopPipe& p = pipes_[e];
            const int N = p.sections;
            for (int j = 0; j < N; ++j)
            {
                const std::size_t row =
                    nFace + p.cellOff + static_cast<std::size_t>(j);
                const double qj =
                    x[p.faceOff + static_cast<std::size_t>(j)];
                const double qj1 =
                    x[p.faceOff + static_cast<std::size_t>(j) + 1];
                r[row] = -(qj - qj1);
                J[row][p.faceOff + static_cast<std::size_t>(j)] = -1.0;
                J[row][p.faceOff + static_cast<std::size_t>(j) + 1] = 1.0;
                const double scale = std::abs(qj) + std::abs(qj1) + 1.0;
                maxRel = std::max(maxRel, std::abs(r[row]) / scale);
            }
        }

        // ---- free node continuity rows (no storage, no injection) ----
        for (std::size_t i = 0; i < nNode; ++i)
        {
            const LoopNode& nd = nodes_[i];
            if (nd.fixed) continue;
            const std::size_t row =
                nodeBase + static_cast<std::size_t>(nd.unk);
            double netIn = 0.0;
            for (std::size_t e = 0; e < pipes_.size(); ++e)
            {
                const LoopPipe& p = pipes_[e];
                if (p.to == i)
                {
                    const std::size_t col =
                        p.faceOff + static_cast<std::size_t>(p.sections);
                    netIn += x[col];
                    J[row][col] -= 1.0;
                }
                if (p.from == i)
                {
                    const std::size_t col = p.faceOff;
                    netIn -= x[col];
                    J[row][col] += 1.0;
                }
            }
            const double inj =
                injSched_[i].on
                    ? eventTableAt(injSched_[i].t, injSched_[i].v, 0.0)
                    : 0.0;
            r[row] = -netIn - inj;
            const double scale = std::abs(netIn) + std::abs(inj) + 1.0;
            maxRel = std::max(maxRel, std::abs(r[row]) / scale);
        }

        if (maxRel < gates::transientNewtonGate)
        {
            converged = true;
            break;
        }
        std::vector<double> negR(nEq);
        for (std::size_t i = 0; i < nEq; ++i) negR[i] = -r[i];
        detail::solveDenseLinear(J, negR);
        for (std::size_t i = 0; i < nEq; ++i)
        {
            x[i] += negR[i];
            if (!std::isfinite(x[i]))
                cfFatal("loopDyn: non-finite steady Newton iterate");
        }
    }
    if (!converged)
        cfFatal("loopDyn: steadyInit did not converge in "
                + std::to_string(gates::transientNewtonMaxIter)
                + " Newton iterations (scaled residual "
                + std::to_string(maxRel) + ")");
    for (std::size_t e = 0; e < pipes_.size(); ++e)
    {
        LoopPipe& p = pipes_[e];
        for (int k = 0; k <= p.sections; ++k)
            p.q[static_cast<std::size_t>(k)] =
                x[p.faceOff + static_cast<std::size_t>(k)];
        for (int j = 0; j < p.sections; ++j)
            p.pc[static_cast<std::size_t>(j)] =
                x[nFace + p.cellOff + static_cast<std::size_t>(j)];
    }
    for (std::size_t i = 0; i < nNode; ++i)
        if (!nodes_[i].fixed)
            p_[i] = x[nodeBase + static_cast<std::size_t>(nodes_[i].unk)];
    steadyInitRan_ = true;
    steadyResidual_ = maxRel;
    steadyIterations_ = iter;
}

void DistributedLoop::setStartTime(double t0) { t_ = t0; }

double DistributedLoop::step(double dt)
{
    if (!(dt > 0.0) || !std::isfinite(dt))
        cfFatal("loopDyn: dt must be positive and finite");
    const std::size_t nFace = nFaces_;
    const std::size_t nCell = nCells_;
    const std::size_t nNode = nodes_.size();
    const std::size_t nEq = nFace + nCell + nFree_;
    const std::size_t nodeBase = nFace + nCell;

    const std::vector<double> prevP = p_;
    // 5.539 (LOOPDRV): fixed-pressure nodes with a declared boundary schedule
    // take its value at the implicit new time; the rest keep the declared
    // pressure (prevP).
    const double tNew = t_ + dt;
    std::vector<double> fixedP(prevP);
    for (std::size_t i = 0; i < nodes_.size(); ++i)
        if (nodes_[i].fixed && pressSched_[i].on)
            fixedP[i] = eventTableAt(pressSched_[i].t, pressSched_[i].v,
                                     tNew);
    std::vector<std::vector<double>> prevQ(pipes_.size());
    std::vector<std::vector<double>> prevPC(pipes_.size());
    for (std::size_t e = 0; e < pipes_.size(); ++e)
    {
        prevQ[e] = pipes_[e].q;
        prevPC[e] = pipes_[e].pc;
    }

    std::vector<double> x(nEq, 0.0);
    for (const LoopPipe& p : pipes_)
    {
        for (int k = 0; k <= p.sections; ++k)
            x[p.faceOff + static_cast<std::size_t>(k)] =
                p.q[static_cast<std::size_t>(k)];
        for (int j = 0; j < p.sections; ++j)
            x[nFace + p.cellOff + static_cast<std::size_t>(j)] =
                p.pc[static_cast<std::size_t>(j)];
    }
    for (std::size_t i = 0; i < nNode; ++i)
        if (!nodes_[i].fixed)
            x[nodeBase + static_cast<std::size_t>(nodes_[i].unk)] = prevP[i];

    auto nodeCol = [&](std::size_t i) -> long long
    {
        const LoopNode& nd = nodes_[i];
        return nd.fixed ? -1
                        : static_cast<long long>(
                              nodeBase + static_cast<std::size_t>(nd.unk));
    };
    auto nodeVal = [&](std::size_t i) -> double
    {
        const LoopNode& nd = nodes_[i];
        return nd.fixed
                   ? fixedP[i]
                   : x[nodeBase + static_cast<std::size_t>(nd.unk)];
    };

    std::vector<double> r(nEq);
    std::vector<std::vector<double>> J(nEq, std::vector<double>(nEq, 0.0));
    double maxRel = 0.0;
    for (int iter = 0; iter < gates::transientNewtonMaxIter; ++iter)
    {
        std::fill(r.begin(), r.end(), 0.0);
        for (std::size_t i = 0; i < nEq; ++i)
            std::fill(J[i].begin(), J[i].end(), 0.0);
        maxRel = 0.0;

        // ---- face momentum rows ----
        for (std::size_t e = 0; e < pipes_.size(); ++e)
        {
            const LoopPipe& p = pipes_[e];
            const int N = p.sections;
            for (int k = 0; k <= N; ++k)
            {
                const std::size_t row =
                    p.faceOff + static_cast<std::size_t>(k);
                const bool boundary = (k == 0 || k == N);
                const double l = boundary ? 0.5 * p.dx : p.dx;
                // 5.737 (LOOP2P): the face's inertia, gravity and friction
                // price the frozen upwind-cell mixture (single-phase cases
                // get fluid_ unchanged).
                const FluidProperties ffl = loopFaceProps(e, k);
                const double inertia = ffl.rho * l / p.area;
                const double q = x[row];
                const double qPrev = prevQ[e][static_cast<std::size_t>(k)];
                double pUp = 0.0, pDown = 0.0;
                long long colUp = -1, colDown = -1;
                if (k == 0)
                {
                    pUp = nodeVal(p.from);
                    colUp = nodeCol(p.from);
                    colDown = static_cast<long long>(
                        nFace + p.cellOff);
                    pDown = x[static_cast<std::size_t>(colDown)];
                }
                else if (k == N)
                {
                    colUp = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(N - 1));
                    pUp = x[static_cast<std::size_t>(colUp)];
                    pDown = nodeVal(p.to);
                    colDown = nodeCol(p.to);
                }
                else
                {
                    colUp = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(k - 1));
                    colDown = static_cast<long long>(
                        nFace + p.cellOff + static_cast<std::size_t>(k));
                    pUp = x[static_cast<std::size_t>(colUp)];
                    pDown = x[static_cast<std::size_t>(colDown)];
                }
                const double grav =
                    ffl.rho * kGravity * p.elevation * (l / p.length);
                const double fr = loopFrictionPa(ffl, p.area, l,
                                                 p.diameter, p.roughness, q);
                const double slope = loopFrictionSlope(
                    ffl, p.area, l, p.diameter, p.roughness, q);
                r[row] = inertia / dt * (q - qPrev) - (pUp - pDown)
                       + grav + fr;
                J[row][row] = inertia / dt + slope;
                if (colUp >= 0)
                    J[row][static_cast<std::size_t>(colUp)] -= 1.0;
                if (colDown >= 0)
                    J[row][static_cast<std::size_t>(colDown)] += 1.0;
                const double scale =
                    std::abs(inertia / dt * (q - qPrev))
                    + std::abs(pUp - pDown) + std::abs(grav)
                    + std::abs(fr) + 1.0;
                maxRel = std::max(maxRel, std::abs(r[row]) / scale);
            }
        }

        // ---- cell continuity rows ----
        for (std::size_t e = 0; e < pipes_.size(); ++e)
        {
            const LoopPipe& p = pipes_[e];
            const int N = p.sections;
            const double C = p.area * p.dx / p.bulk;
            for (int j = 0; j < N; ++j)
            {
                const std::size_t row =
                    nFace + p.cellOff + static_cast<std::size_t>(j);
                const double pc = x[row];
                const double pcPrev = prevPC[e][static_cast<std::size_t>(j)];
                const double qj =
                    x[p.faceOff + static_cast<std::size_t>(j)];
                const double qj1 =
                    x[p.faceOff + static_cast<std::size_t>(j) + 1];
                r[row] = C / dt * (pc - pcPrev) - (qj - qj1);
                J[row][row] = C / dt;
                J[row][p.faceOff + static_cast<std::size_t>(j)] -= 1.0;
                J[row][p.faceOff + static_cast<std::size_t>(j) + 1] += 1.0;
                const double scale =
                    std::abs(C / dt * (pc - pcPrev))
                    + std::abs(qj) + std::abs(qj1) + 1.0;
                maxRel = std::max(maxRel, std::abs(r[row]) / scale);
            }
        }

        // ---- free node continuity rows ----
        for (std::size_t i = 0; i < nNode; ++i)
        {
            const LoopNode& nd = nodes_[i];
            if (nd.fixed) continue;
            const std::size_t row =
                nodeBase + static_cast<std::size_t>(nd.unk);
            const double pc = x[row];
            const double storage =
                nd.volume / (nd.bulk * dt) * (pc - prevP[i]);
            double netIn = 0.0;
            for (std::size_t e = 0; e < pipes_.size(); ++e)
            {
                const LoopPipe& p = pipes_[e];
                if (p.to == i)
                {
                    const std::size_t col =
                        p.faceOff + static_cast<std::size_t>(p.sections);
                    netIn += x[col];
                    J[row][col] -= 1.0;
                }
                if (p.from == i)
                {
                    const std::size_t col = p.faceOff;
                    netIn -= x[col];
                    J[row][col] += 1.0;
                }
            }
            const double inj =
                injSched_[i].on
                    ? eventTableAt(injSched_[i].t, injSched_[i].v, tNew)
                    : 0.0;
            r[row] = storage - netIn - inj;
            J[row][row] = nd.volume / (nd.bulk * dt);
            const double scale =
                std::abs(storage) + std::abs(netIn) + std::abs(inj) + 1.0;
            maxRel = std::max(maxRel, std::abs(r[row]) / scale);
        }

        if (maxRel < gates::transientNewtonGate) break;
        std::vector<double> negR(nEq);
        for (std::size_t i = 0; i < nEq; ++i) negR[i] = -r[i];
        detail::solveDenseLinear(J, negR);
        for (std::size_t i = 0; i < nEq; ++i)
        {
            x[i] += negR[i];
            if (!std::isfinite(x[i]))
                cfFatal("loopDyn: non-finite Newton iterate");
        }
    }

    // Commit the solved state.
    for (std::size_t e = 0; e < pipes_.size(); ++e)
    {
        LoopPipe& p = pipes_[e];
        for (int k = 0; k <= p.sections; ++k)
            p.q[static_cast<std::size_t>(k)] =
                x[p.faceOff + static_cast<std::size_t>(k)];
        for (int j = 0; j < p.sections; ++j)
            p.pc[static_cast<std::size_t>(j)] =
                x[nFace + p.cellOff + static_cast<std::size_t>(j)];
    }
    for (std::size_t i = 0; i < nNode; ++i)
    {
        if (nodes_[i].fixed)
            p_[i] = fixedP[i];
        else
            p_[i] = x[nodeBase + static_cast<std::size_t>(nodes_[i].unk)];
    }
    // 5.737 (LOOP2P): the split's second half -- march the per-cell holdups
    // on the face flows this step just committed.
    transportAlpha(dt);
    t_ += dt;
    return maxRel;
}

std::vector<LoopNodeReadout> DistributedLoop::nodeReadouts() const
{
    std::vector<LoopNodeReadout> out;
    out.reserve(nodes_.size());
    for (std::size_t i = 0; i < nodes_.size(); ++i)
    {
        LoopNodeReadout r;
        r.name = nodes_[i].name;
        r.pressure = p_[i];
        out.push_back(r);
    }
    return out;
}

std::vector<LoopPipeReadout> DistributedLoop::pipeReadouts() const
{
    std::vector<LoopPipeReadout> out;
    out.reserve(pipes_.size());
    for (const LoopPipe& p : pipes_)
    {
        LoopPipeReadout r;
        r.name = p.name;
        r.sections = p.sections;
        r.faceFlow = p.q;
        r.cellPressure = p.pc;
        // 5.737 (LOOP2P): twoFluid cases also expose the per-cell holdups;
        // single-phase cases leave it empty (the printed rows are unchanged).
        if (twoFluid_) r.cellAlpha = p.alpha;
        out.push_back(r);
    }
    return out;
}

TransientCase loadTransientFromDict(const Dictionary& caseDict)
{
    TransientCase c;
    if (!caseDict.has("fluid")) cfFatal("transient: case has no fluid{} block");
    const Dictionary& fd = caseDict.getDict("fluid");
    c.fluid.rho = fd.getScalar("rho");
    c.fluid.mu = fd.getScalar("mu");

    // 5.476 (OLGA-keys / SINGLEOPTIONS): the case-level pressure guard.
    c.pressureGuard = loadPressureGuard(caseDict, "transient");

    // 5.476 (OLGA-keys / OPTIONS): STEADYSTATE and MASSEQSCHEME. The mass
    // equation currently marches with the first-order implicit upwind
    // (implicit Euler) scheme; 1STORDER is accepted (and, like the OLGA
    // default, changes no byte), any other scheme is a recorded boundary
    // rather than a silently ignored word. STEADYSTATE OFF keeps the declared
    // initial state; ON runs the steady hydraulic pre-processor in the
    // constructor. The block itself is opt-in: absent, the kernel is byte for
    // byte the pre-5.476 march.
    if (caseDict.has("options"))
    {
        const Dictionary& od = caseDict.getDict("options");
        for (const std::string& k : od.keys())
            if (k != "steadyState" && k != "masseqScheme")
                cfFatal("transient: options declares unknown key '" + k
                        + "': the implemented OPTIONS keys are steadyState"
                          " and masseqScheme (the other OPTIONS keys are a"
                          " recorded boundary)");
        if (od.has("steadyState"))
        {
            const std::string sw = od.getWord("steadyState");
            if (sw == "ON") c.steadyStateInit = true;
            else if (sw == "OFF") c.steadyStateInit = false;
            else
                cfFatal("transient: options steadyState '" + sw
                        + "' must be ON or OFF");
        }
        if (od.has("masseqScheme"))
        {
            const std::string ms = od.getWord("masseqScheme");
            if (ms != "1STORDER")
                cfFatal("transient: options masseqScheme '" + ms
                        + "': only 1STORDER (the first-order implicit upwind"
                          " mass equation) is implemented; higher-order"
                          " schemes are a recorded boundary");
        }
    }
    if (caseDict.has("materials"))
        cfFatal("transient: materials{} is a steadyNetwork wall declaration;"
                " the transient row carries no pipe thermal wall");

    // J4 (5.452): the transient node network energy equation. Every key is
    // read loudly; the block is inert (and every node row byte-identical)
    // when it is absent.
    if (caseDict.has("energy"))
    {
        const Dictionary& ed = caseDict.getDict("energy");
        static const char* kEnergyKeys[] = {"heatCapacity", "ambientTemperature",
                                            "wallUA"};
        for (const std::string& k : ed.keys())
        {
            bool known = false;
            for (const char* w : kEnergyKeys)
                if (k == w) { known = true; break; }
            if (!known)
                cfFatal("transient: energy declares unknown key '" + k
                        + "' (heatCapacity, ambientTemperature, wallUA)");
        }
        c.energyOn = true;
        if (!ed.has("heatCapacity"))
            cfFatal("transient: energy needs heatCapacity (the node fluid's"
                    " specific heat, J/(kg K))");
        if (!ed.has("ambientTemperature"))
            cfFatal("transient: energy needs ambientTemperature (K) for the"
                    " wall leak");
        c.heatCapacity = ed.getScalar("heatCapacity");
        c.ambientTemperature = ed.getScalar("ambientTemperature");
        c.wallUA = ed.getScalarOr("wallUA", 0.0);
        if (!(c.heatCapacity > 0.0))
            cfFatal("transient: energy heatCapacity must be positive");
        if (!(c.wallUA >= 0.0))
            cfFatal("transient: energy wallUA must be non-negative");
    }

    if (!caseDict.has("nodes")) cfFatal("transient: case has no nodes{} block");
    const Dictionary& nodes = caseDict.getDict("nodes");
    for (const std::string& name : nodes.keys())
    {
        const Dictionary& nd = nodes.getDict(name);
        TransientNodeConfig n;
        n.name = name;
        n.volume = nd.getScalarOr("volume", 0.0);
        n.bulkModulus = nd.getScalarOr("bulkModulus", 0.0);
        n.liquidFraction = nd.getScalarOr("liquidFraction", 1.0);
        n.hydrateFraction = nd.getScalarOr("hydrateFraction", 0.0);
        n.hydrateRate = nd.getScalarOr("hydrateRate", 0.0);
        // J4 (5.452): the node's thermal state, read only under energy{}
        n.temperature = nd.getScalarOr("temperature", -1.0);
        n.heatInput = nd.getScalarOr("heatInput", 0.0);
        // 5.737 (LOOP2P): the holdup the node supplies to drawing pipes;
        // only legal under loopDyn{ twoFluid{} } (checked after the loopDyn
        // block is parsed). -1 = inherit the twoFluid alpha0.
        n.loopAlpha = nd.getScalarOr("alpha", -1.0);
        if (n.loopAlpha >= 0.0
            && (!(n.loopAlpha <= 1.0) || !std::isfinite(n.loopAlpha)))
            cfFatal("transient: node '" + name
                    + "' alpha must be a holdup in [0, 1]");
        if (nd.has("fixedPressure"))
        {
            n.pressureFixed = true;
            n.pressure = nd.getScalar("fixedPressure");
        }
        else
        {
            n.pressure = nd.getScalarOr("pressure", 0.0);
        }
        c.nodes.push_back(n);
    }

    // Increment 7: the case-level tracer set, parsed before the pipes so a
    // pipe's tracerInjection{} can resolve its names onto the slots.
    if (caseDict.has("tracers"))
    {
        const Dictionary& td = caseDict.getDict("tracers");
        c.tracerCount = static_cast<int>(td.getScalarOr("count", 0.0));
        if (c.tracerCount < 0)
            cfFatal("transient: tracers count is negative");
        if (td.has("names"))
            c.tracerNames = td.getWordList("names");
        if (c.tracerCount > 0
            && static_cast<int>(c.tracerNames.size()) != c.tracerCount)
            cfFatal("transient: tracers declares count "
                    + std::to_string(c.tracerCount) + " but "
                    + std::to_string(c.tracerNames.size()) + " names");
        if (c.tracerCount == 0 && !c.tracerNames.empty())
            cfFatal("transient: tracers declares names but count 0");
    }

    if (!caseDict.has("pipes")) cfFatal("transient: case has no pipes{} block");
    const Dictionary& pipes = caseDict.getDict("pipes");
    for (const std::string& name : pipes.keys())
    {
        const Dictionary& pd = pipes.getDict(name);
        TransientPipeConfig p;
        p.name = name;
        p.fromName = pd.getWord("from");
        p.toName = pd.getWord("to");
        p.length = pd.getScalar("length");
        p.diameter = pd.getScalar("diameter");
        if (pd.has("dInner"))
            cfFatal("transient: pipe '" + name + "' declares dInner: the "
                    "annulus section (5.73) is a steady-network declaration; "
                    "the transient row does not take one yet");
        if (pd.has("ductHeight"))
            cfFatal("transient: pipe '" + name + "' declares ductHeight: the "
                    "rectangular duct (5.80) is a steady-network declaration; "
                    "the transient row does not take one yet");
        if (pd.has("eccentricity"))
            cfFatal("transient: pipe '" + name + "' declares eccentricity: the "
                    "eccentric annulus (5.87) is a steady-network "
                    "declaration; the transient row does not take one yet");
        if (pd.has("flowPattern"))
            cfFatal("transient: pipe '" + name + "' declares flowPattern: the "
                    "writable flow-pattern dispatch (5.88) is a steady-network "
                    "black-oil declaration; the transient row has no "
                    "Beggs-Brill pattern map to override");
        if (pd.has("flowPatternMap"))
            cfFatal("transient: pipe '" + name + "' declares flowPatternMap: "
                    "the map-selection axis belongs to the steady black-oil "
                    "declaration; the transient row classifies its own "
                    "regimes and has no standalone map to select");
        if (pd.has("correlation"))
            cfFatal("transient: pipe '" + name + "' declares correlation: the "
                    "alternative holdup laws (5.143) are a steady-network "
                    "black-oil declaration; the transient row has no "
                    "Beggs-Brill holdup block to replace");
        if (pd.has("correlationVariant") || pd.has("correlationLibrary"))
            cfFatal("transient: pipe '" + name + "' declares "
                    "correlationVariant / correlationLibrary: the correlation "
                    "family and its user plug-in (5.269, 5.270) are "
                    "steady-network black-oil declarations; the transient row "
                    "has no holdup block to vary or price");
        if (pd.has("device"))
            cfFatal("transient: pipe '" + name + "' declares device: the "
                    "user machine plug-in is a steady-network declaration; "
                    "the transient row advances its own state and prices no "
                    "series machine from a shared object");
        // 5.144 (G6): the steady thermal march is a marched-network pipe
        // declaration. The transient row advances its own energy state (and
        // the two-fluid row's thermal is a nested thermal{} block, not
        // these keys), so a pipe-level thermal key here would be read by
        // nothing - refuse it loudly.
        if (pd.has("jouleThomson") || pd.has("wallHeatTransfer")
            || pd.has("wallHeatTransferSegments") || pd.has("wallModel")
            || pd.has("wallTemperature") || pd.has("surfaceTemperature")
            || pd.has("geothermalGradient") || pd.has("heatCapacity")
            || pd.has("heatExchanger") || pd.has("wall"))
            cfFatal("transient: pipe '" + name + "' declares a thermal "
                    "parameter: the steady temperature march (5.144) is a "
                    "steady-network pipe declaration; the transient row "
                    "advances its own state and reads none of these keys");
        if (pd.has("liftDomePressure") || pd.has("liftAreaRatio")
            || pd.has("liftSpringPressure") || pd.has("liftDischargeCoeff")
            || pd.has("liftKappa"))
            cfFatal("transient: pipe '" + name + "' declares a lift valve: the "
                    "steady gas-lift valve (5.89) data is priced on node "
                    "pressures and is not a transient declaration; declare a "
                    "transient artificial-lift element in the top-level esp{} "
                    "block instead");
        if (pd.has("rodPlungerDiameter") || pd.has("rodStrokeLength")
            || pd.has("rodStrokesPerMinute") || pd.has("rodDiameter")
            || pd.has("rodLength") || pd.has("rodYoungModulus")
            || pd.has("rodDensity"))
            cfFatal("transient: pipe '" + name + "' declares a rod pump: the "
                    "subsurface rod pump (5.90) is a steady-network element "
                    "whose rate is its stroke times its barrel; the transient "
                    "row advances a momentum equation, it has no polished rod "
                    "to pull a card against");
        p.roughness = pd.getScalarOr("roughness", 0.0);
        p.elevation = pd.getScalarOr("elevation", 0.0);
        p.initialFlow = pd.getScalarOr("initialFlow", 0.0);
        // 5.737 (LOOP2P): the pipe's initial per-cell holdup; only legal
        // under loopDyn{ twoFluid{} } (checked after the loopDyn block is
        // parsed). -1 = inherit the twoFluid alpha0.
        p.alpha0 = pd.getScalarOr("alpha0", -1.0);
        if (p.alpha0 >= 0.0
            && (!(p.alpha0 <= 1.0) || !std::isfinite(p.alpha0)))
            cfFatal("transient: pipe '" + name
                    + "' alpha0 must be a holdup in [0, 1]");
        // 5.538 (LOOPDYN): per-pipe distributed discretisation; only read
        // when the case declares a top-level loopDyn{} block (refused
        // without it below, so an undeclared case cannot silently ignore one).
        if (pd.has("sections"))
        {
            const double sv = pd.getScalar("sections");
            if (!(sv >= 1.0) || sv != std::floor(sv))
                cfFatal("transient: pipe '" + name + "' sections must be a"
                        " positive integer");
            p.sections = static_cast<int>(sv);
        }
        if (pd.has("bulkModulus"))
        {
            p.bulkModulus = pd.getScalar("bulkModulus");
            if (!(p.bulkModulus > 0.0))
                cfFatal("transient: pipe '" + name + "' bulkModulus must be"
                        " positive");
        }
        p.valveK = pd.getScalarOr("valve", 0.0);
        p.coupledResistance = pd.getScalarOr("coupledResistance", 0.0);
        p.flowIndex = pd.getScalarOr("flowIndex", 0.0);
        p.consistency = pd.getScalarOr("consistency", 0.0);
        p.betaIn = pd.getScalarOr("betaIn", 1.0);
        p.betaOut = pd.getScalarOr("betaOut", 1.0);
        p.gelStrength = pd.getScalarOr("gelStrength", 0.0);
        p.gelTime = pd.getScalarOr("gelTime", 0.0);
        p.creepRate = pd.getScalarOr("creepRate", 0.0);
        p.yieldStress = pd.getScalarOr("yieldStress", 0.0);
        // 5.190 (E6b): the reduced pig, a kinematic point on this pipe's arc.
        // Every key is checked here, where the pipe length is already known,
        // so a launch/arrival arc that lies off the chain is refused by name
        // rather than by a silent clamp inside the march.
        if (pd.has("pigging"))
        {
            const Dictionary& pgd = pd.getDict("pigging");
            p.piggingOn = true;
            p.pigStartX = pgd.getScalarOr("startX", 0.0);
            p.pigEndX = pgd.getScalarOr("endX", 0.0);
            p.pigVelocity = pgd.getScalar("u0");
            p.pigBlockage = pgd.getScalarOr("blockage", 0.0);
            p.pigPushEfficiency = pgd.getScalarOr("pushEfficiency", 0.0);
            p.pigFrontCapacity = pgd.getScalarOr("frontCapacity", 0.0);
            p.pigLiquidFraction = pgd.getScalarOr("liquidFraction", 1.0);
            // 5.235 (E6c): the dynamic-pig declarations (opt-in via mass > 0).
            p.pigMass = pgd.getScalarOr("mass", 0.0);
            p.pigFrictionForce = pgd.getScalarOr("frictionForce", 0.0);
            p.pigFrictionViscous = pgd.getScalarOr("frictionViscous", 0.0);
            p.pigSlugResistance = pgd.getScalarOr("slugResistance", 0.0);
            p.pigDriveFraction = pgd.getScalarOr("driveFraction", 1.0);
            const double end = p.pigEndX > 0 ? p.pigEndX : p.length;
            if (p.pigStartX < 0)
                cfFatal("transient: pipe '" + name + "' pigs from a negative"
                        " startX: the arc is measured from the from-end");
            if (p.pigEndX < 0)
                cfFatal("transient: pipe '" + name + "' pigs to a negative"
                        " endX: give the arrival arc, or 0 for the pipe end");
            if (!(p.pigStartX < end))
                cfFatal("transient: pipe '" + name + "' launches its pig at"
                        " startX " + std::to_string(p.pigStartX)
                        + " but arrives at " + std::to_string(end)
                        + ": the pig walks upstream");
            if (p.pigStartX > p.length + 1e-9 || end > p.length + 1e-9)
                cfFatal("transient: pipe '" + name + "' pigs past the chain end"
                        " (length " + std::to_string(p.length) + " m)");
            if (!(p.pigVelocity > 0))
                cfFatal("transient: pipe '" + name + "' pig needs a positive"
                        " u0: it is the base migration speed, and a zero one"
                        " never arrives");
            if (!(p.pigBlockage >= 0 && p.pigBlockage < 1))
                cfFatal("transient: pipe '" + name + "' pig blockage is a"
                        " fraction in [0,1): 1 would stop the pig on any front");
            if (!(p.pigPushEfficiency >= 0 && p.pigPushEfficiency <= 1))
                cfFatal("transient: pipe '" + name + "' pig pushEfficiency is"
                        " a fraction in [0,1]: it cannot sweep more liquid than"
                        " passes it");
            if (!(p.pigFrontCapacity > 0))
                cfFatal("transient: pipe '" + name + "' pig needs a positive"
                        " frontCapacity: C is the inventory that fully chokes"
                        " it, so a zero one divides by zero");
            if (!(p.pigLiquidFraction > 0 && p.pigLiquidFraction <= 1))
                cfFatal("transient: pipe '" + name + "' pig liquidFraction is"
                        " a fraction in (0,1]: the transient row carries no"
                        " holdup field, so the liquid share is declared");
            if (p.coupledResistance > 0)
                cfFatal("transient: pipe '" + name + "' is a coupled element"
                        " and declares a pig: the row's rate belongs to the"
                        " partner region, so the pig would ride a number this"
                        " pipe does not price");
            // 5.235 (E6c): the dynamic-pig declarations are validated whether
            // or not mass switches the mode on, so a typo is caught at load.
            if (!(p.pigMass >= 0) || !std::isfinite(p.pigMass))
                cfFatal("transient: pipe '" + name + "' pig mass must be a"
                        " finite non-negative kg (0 keeps the kinematic law)");
            if (!(p.pigFrictionForce >= 0) || !std::isfinite(p.pigFrictionForce))
                cfFatal("transient: pipe '" + name + "' pig frictionForce is a"
                        " non-negative N: the Coulomb drag opposing the motion");
            if (!(p.pigFrictionViscous >= 0) || !std::isfinite(p.pigFrictionViscous))
                cfFatal("transient: pipe '" + name + "' pig frictionViscous is a"
                        " non-negative N.s/m: the linear viscous drag");
            if (!(p.pigSlugResistance >= 0) || !std::isfinite(p.pigSlugResistance))
                cfFatal("transient: pipe '" + name + "' pig slugResistance is a"
                        " non-negative Pa/m: the front slug's resistance kSlug");
            if (!(p.pigDriveFraction >= 0 && p.pigDriveFraction <= 1))
                cfFatal("transient: pipe '" + name + "' pig driveFraction is a"
                        " fraction in [0,1]: the share of the pipe drop that"
                        " drives the pig");
        }
        // ---- Increment 5.405 (T5, §11): the named shut-in / start-up -------
        // primitives. They write the same fields the raw keys write, so an
        // alias case marches to an identical solution -- the reason the keys
        // exist at all is that README claims shut-in / start-up as a scenario,
        // and until now the only way to say it was valveClose/valveOpen (whose
        // `closedK` reads like a knob, not an event) or the multi-segment
        // table. One exception is enforced: a "shut-in" whose closed K is not
        // tighter than the open K is not a shut-in, it is a knob.
        if (pd.has("shutIn") || pd.has("startup"))
        {
            if (pd.has("valveClose") || pd.has("valveOpen")
                || pd.has("valveSchedule"))
                cfFatal("transient: pipe '" + p.name + "' declares both the"
                        " shutIn/startup primitive and the raw valveClose/"
                        "valveOpen/valveSchedule keys: one schedule prices"
                        " the valve");
            if (pd.has("shutIn"))
            {
                const Dictionary& si = pd.getDict("shutIn");
                const double at = si.getScalar("at");
                const double ramp = si.getScalarOr("ramp", 0.0);
                const double kk = si.getScalar("closedK");
                if (!(at >= 0) || !(ramp >= 0) || !std::isfinite(at)
                    || !std::isfinite(ramp))
                    cfFatal("transient: pipe '" + p.name + "' shutIn at/ramp"
                            " are non-negative seconds (ramp 0 is the"
                            " instantaneous close)");
                if (!(kk >= 0) || !std::isfinite(kk))
                    cfFatal("transient: pipe '" + p.name + "' shutIn closedK"
                            " must be a finite non-negative loss coefficient");
                if (!(kk > p.valveK))
                    cfFatal("transient: pipe '" + p.name + "' shutIn closedK"
                            " must exceed the open `valve` K: a shut-in that"
                              " does not tighten the row is a knob, not an"
                              " event");
                p.valveCloseStart = at;
                p.valveCloseEnd = at + ramp;
                p.valveKClosed = kk;
            }
            if (pd.has("startup"))
            {
                const Dictionary& su = pd.getDict("startup");
                const double at = su.getScalar("at");
                const double ramp = su.getScalarOr("ramp", 0.0);
                if (!(at >= 0) || !(ramp >= 0) || !std::isfinite(at)
                    || !std::isfinite(ramp))
                    cfFatal("transient: pipe '" + p.name + "' startup at/ramp"
                            " are non-negative seconds");
                p.valveOpenStart = at;
                p.valveOpenEnd = at + ramp;
            }
            p.valveJournal = true;
        }
        if (pd.has("valveClose"))
        {
            const Dictionary& vc = pd.getDict("valveClose");
            p.valveCloseStart = vc.getScalar("start");
            p.valveCloseEnd = vc.getScalar("end");
            p.valveKClosed = vc.getScalar("closedK");
        }
        if (pd.has("valveOpen"))
        {
            const Dictionary& vo = pd.getDict("valveOpen");
            p.valveOpenStart = vo.getScalar("start");
            p.valveOpenEnd = vo.getScalar("end");
        }
        // The opt-in multi-segment valve schedule: one table prices K(t) for
        // the whole run, so the single-cycle keys (and the open-valve `valve`
        // key the table would leave unread) cannot be declared beside it --
        // two answers for one valve is not a schedule, it is a dispute.
        if (pd.has("valveSchedule"))
        {
            if (pd.has("valveClose") || pd.has("valveOpen"))
                cfFatal("transient: pipe '" + p.name + "' declares both"
                        " valveSchedule and the single-cycle valveClose/"
                        "valveOpen keys: one schedule prices the valve");
            if (pd.has("valve"))
                cfFatal("transient: pipe '" + p.name + "' declares both"
                        " valveSchedule and an open-valve `valve` key: the"
                        " event table prices K(t) itself, so the open value"
                        " would be read by nothing");
            const Dictionary& vs = pd.getDict("valveSchedule");
            const Dictionary& ev = vs.getDict("events");
            if (ev.size() == 0)
                cfFatal("transient: pipe '" + p.name + "' declares an empty"
                        " valveSchedule events table");
            for (const std::string& ek : ev.keys())
            {
                const Dictionary& pt = ev.getDict(ek);
                if (!pt.has("t") || !pt.has("k"))
                    cfFatal("transient: pipe '" + p.name + "' valveSchedule"
                            " event needs a `t` and a `k`");
                const double t = pt.getScalar("t");
                const double kk = pt.getScalar("k");
                if (!std::isfinite(t) || !std::isfinite(kk))
                    cfFatal("transient: pipe '" + p.name + "' valveSchedule"
                            " event values must be finite numbers");
                if (t < 0)
                    cfFatal("transient: pipe '" + p.name + "' valveSchedule"
                            " event time must be >= 0 (the march starts at"
                            " t = 0)");
                if (kk < 0)
                    cfFatal("transient: pipe '" + p.name + "' valveSchedule"
                            " event K must be >= 0");
                if (!p.valveEventT.empty() && t < p.valveEventT.back())
                    cfFatal("transient: pipe '" + p.name + "' valveSchedule"
                            " events must be in ascending time order (equal"
                              " times are a step)");
                p.valveEventT.push_back(t);
                p.valveEventK.push_back(kk);
            }
            p.valveEventsOn = true;
        }
        if (p.valveK < 0 || p.valveKClosed < 0)
            cfFatal("transient: pipe '" + p.name + "' valve K must be >= 0");
        if (p.valveCloseStart > p.valveCloseEnd)
            cfFatal("transient: pipe '" + p.name
                    + "' valveClose start must be <= end");
        if (p.valveOpenStart >= 0)
        {
            if (p.valveCloseStart < 0)
                cfFatal("transient: pipe '" + p.name
                        + "' valveOpen needs a valveClose block");
            if (p.valveOpenStart < p.valveCloseEnd)
                cfFatal("transient: pipe '" + p.name
                        + "' valveOpen must not start before valveClose ends");
            if (p.valveOpenStart > p.valveOpenEnd)
                cfFatal("transient: pipe '" + p.name
                        + "' valveOpen start must be <= end");
        }
        // ---- Increment 5: the controller family. ----
        if (pd.has("controllers"))
        {
            const Dictionary& cd = pd.getDict("controllers");
            for (const std::string& k : cd.keys())
                if (k != "type" && k != "kp" && k != "ki" && k != "kd"
                    && k != "setpoint" && k != "mode" && k != "bias"
                    && k != "minSignal" && k != "maxSignal"
                    && k != "maxChange" && k != "openingTime"
                    && k != "closingTime" && k != "manualOutput"
                    && k != "openMode" && k != "delay" && k != "reset"
                    && k != "secondary" && k != "minSetpoint"
                    && k != "maxSetpoint" && k != "highFrom"
                    && k != "lowFrom" && k != "initialController"
                    && k != "lowLimit" && k != "highLimit"
                    && k != "function" && k != "input" && k != "measure"
                    && k != "pmcas" && k != "selectionMode"
                    && k != "amp1" && k != "amp2" && k != "normRange"
                    && k != "rangeCheck" && k != "tableX" && k != "tableY"
                    && k != "rhoSurface" && k != "outputUnit"
                    && k != "coefficients")
                    cfFatal("transient: pipe '" + name + "' controllers "
                            "declares unknown key '" + k + "': a controller is "
                              "type, kp, ki, kd, setpoint, mode and the OLGA "
                              "extension keys bias, minSignal, maxSignal, "
                              "maxChange, openingTime, closingTime, "
                              "manualOutput, openMode, delay and reset, plus "
                              "the signal-family keys secondary, minSetpoint, "
                              "maxSetpoint, highFrom, lowFrom, "
                              "initialController, lowLimit, highLimit, "
                              "function, input, measure, pmcas and the six "
                              "new-kind keys selectionMode, amp1, amp2, "
                              "normRange, rangeCheck, tableX, tableY, "
                              "rhoSurface, outputUnit, coefficients");
            const std::string ct = cd.getWordOr("type", "");
            if (ct == "pid") p.controllerType = 1;
            else if (ct == "esd") p.controllerType = 2;
            else if (ct == "psv") p.controllerType = 3;
            else if (ct == "cascade") p.controllerType = 4;
            else if (ct == "selector") p.controllerType = 5;
            else if (ct == "scaler") p.controllerType = 6;
            else if (ct == "switch") p.controllerType = 7;
            else if (ct == "algebraic") p.controllerType = 8;
            else if (ct == "override") p.controllerType = 9;
            else if (ct == "asc") p.controllerType = 10;
            else if (ct == "manual") p.controllerType = 11;
            else if (ct == "table") p.controllerType = 12;
            else if (ct == "std") p.controllerType = 13;
            else if (ct == "linearcombination") p.controllerType = 14;
            else p.controllerType = 0;
            p.controllerKp = cd.getScalarOr("kp", 0.0);
            p.controllerKi = cd.getScalarOr("ki", 0.0);
            p.controllerKd = cd.getScalarOr("kd", 0.0);
            p.controllerSetpoint = cd.getScalarOr("setpoint", 0.0);
            p.controllerMode = static_cast<int>(cd.getScalarOr("mode", 1.0));
            // The OLGA keyinfo extension: any declared key switches this
            // pipe's march to the full law; the defaults keep the minimal
            // semantics bit-identical for a case that declares none.
            p.controllerModern = cd.has("bias") || cd.has("minSignal")
                || cd.has("maxSignal") || cd.has("maxChange")
                || cd.has("openingTime") || cd.has("closingTime")
                || cd.has("manualOutput") || cd.has("openMode")
                || cd.has("delay") || cd.has("reset") || cd.has("pmcas")
                || p.controllerType >= 4; // the new kinds have no minimal law
            p.controllerActuatorOn = cd.has("maxChange")
                || cd.has("openingTime") || cd.has("closingTime");
            p.controllerBias = cd.getScalarOr("bias", 0.0);
            p.controllerMinSignal = cd.getScalarOr("minSignal", 0.0);
            p.controllerMaxSignal = cd.getScalarOr("maxSignal", 1.0);
            p.controllerMaxChange = cd.getScalarOr("maxChange", 0.2);
            p.controllerOpeningTime = cd.getScalarOr("openingTime", 10.0);
            p.controllerClosingTime = cd.getScalarOr("closingTime", 10.0);
            p.controllerManualOutput = cd.getScalarOr("manualOutput", 0.0);
            const std::string om = cd.getWordOr("openMode", "above");
            if (om == "above") p.controllerOpenMode = 0;
            else if (om == "below") p.controllerOpenMode = 1;
            else p.controllerOpenMode = -1;
            p.controllerDelay = cd.getScalarOr("delay", 0.0);
            p.controllerReset = cd.getScalarOr("reset", 0.0);
            // Increment 5b: the signal-family keys (CascadeController /
            // SelectorController / ScalerController / SwitchController /
            // AlgebraicController keyinfo sections).
            p.controllerSecondary = cd.getWordOr("secondary", "");
            p.controllerSetpointClamp = cd.has("minSetpoint")
                || cd.has("maxSetpoint");
            p.controllerMinSetpoint = cd.getScalarOr("minSetpoint", 0.0);
            p.controllerMaxSetpoint = cd.getScalarOr("maxSetpoint", 0.0);
            p.controllerHighFrom = cd.getWordOr("highFrom", "");
            p.controllerLowFrom = cd.getWordOr("lowFrom", "");
            const std::string ic = cd.getWordOr("initialController", "high");
            if (ic == "high") p.controllerInitial = 0;
            else if (ic == "low") p.controllerInitial = 1;
            else p.controllerInitial = -1;
            p.controllerHasLimits = cd.has("lowLimit") || cd.has("highLimit");
            // An undeclared limit is the keyinfo's empty default: never hit.
            p.controllerLowLimit = cd.getScalarOr("lowLimit", -1e300);
            p.controllerHighLimit = cd.getScalarOr("highLimit", 1e300);
            p.controllerFunction = cd.getWordOr("function", "");
            p.controllerInput = cd.getWordOr("input", "");
            // The anti-surge loop measures flow (the surge limit is a flow
            // line) and the STD loop's setpoint is a flow by definition, so
            // those two kinds default to the flow gauge; the rest keep the
            // pressure default.
            const std::string ms = cd.getWordOr("measure",
                (ct == "asc" || ct == "std") ? "flow" : "pressure");
            if (ms == "pressure") p.controllerMeasure = 0;
            else if (ms == "flow") p.controllerMeasure = 1;
            else p.controllerMeasure = -1;
            // PMCAS: the trailing window over which the controller's primary /
            // measured variable is averaged. 0 = inert (the raw gauge).
            p.controllerPmcasWindow =
                static_cast<int>(cd.getScalarOr("pmcas", 0.0));
            if (cd.has("pmcas") && p.controllerPmcasWindow < 1)
                cfFatal("transient: pipe '" + name + "' declares a controllers "
                        "pmcas window of "
                        + std::to_string(p.controllerPmcasWindow)
                        + ": the moving average needs at least one sample");
            if (p.controllerType < 1 || p.controllerType > 14)
                cfFatal("transient: pipe '" + name + "' controllers type '"
                        + ct + "': the family is pid, esd, psv, cascade, "
                              "selector, scaler, switch, algebraic, override, "
                              "asc, manual, table, std or linearcombination");
            if (p.controllerKp < 0 || p.controllerKi < 0 || p.controllerKd < 0)
                cfFatal("transient: pipe '" + name + "' has a negative "
                        "controller gain");
            if (p.controllerMode < 1 || p.controllerMode > 5)
                cfFatal("transient: pipe '" + name + "' controller mode "
                        + std::to_string(p.controllerMode) + " is outside 1..5");
            if (p.controllerType == 1 && !(p.controllerKp > 0)
                && !(p.controllerKi > 0) && !(p.controllerKd > 0))
                cfFatal("transient: pipe '" + name + "' declares a pid with no "
                        "gain");
            if (p.controllerType == 3 && !(p.controllerSetpoint > 0))
                cfFatal("transient: pipe '" + name + "' declares a psv without "
                        "a positive setpoint");
            if (p.controllerMaxSignal <= p.controllerMinSignal)
                cfFatal("transient: pipe '" + name + "' controllers maxSignal "
                        "is not above minSignal");
            if (!(p.controllerOpeningTime > 0)
                || !(p.controllerClosingTime > 0))
                cfFatal("transient: pipe '" + name + "' controllers travel "
                        "time is not positive");
            if (!(p.controllerMaxChange > 0))
                cfFatal("transient: pipe '" + name + "' controllers maxChange "
                        "is not positive");
            if (p.controllerOpenMode < 0)
                cfFatal("transient: pipe '" + name + "' controllers openMode "
                        "'" + om + "': the action direction is above or below");
            if (p.controllerDelay < 0)
                cfFatal("transient: pipe '" + name + "' controllers delay is "
                        "negative");
            // Increment 5b: the per-kind requirements the march cannot guess.
            if (p.controllerType == 4)
            {
                if (p.controllerSecondary.empty())
                    cfFatal("transient: pipe '" + name + "' cascade declares no "
                            "secondary: a cascade drives one PID controller's "
                            "setpoint terminal");
                if (!(p.controllerKp > 0) && !(p.controllerKi > 0)
                    && !(p.controllerKd > 0))
                    cfFatal("transient: pipe '" + name + "' declares a cascade "
                            "with no gain: its PID action computes nothing");
                if (p.controllerSetpointClamp
                    && p.controllerMaxSetpoint <= p.controllerMinSetpoint)
                    cfFatal("transient: pipe '" + name + "' cascade maxSetpoint "
                            "is not above minSetpoint: the setpoint clamp needs "
                            "an ordered interval");
            }
            if (p.controllerType == 5)
            {
                if (p.controllerHighFrom.empty() || p.controllerLowFrom.empty())
                    cfFatal("transient: pipe '" + name + "' selector declares "
                            "both SUBCON terminals: highFrom and lowFrom are "
                            "required");
                if (p.controllerInitial < 0)
                    cfFatal("transient: pipe '" + name + "' selector "
                            "initialController '" + ic + "': the branch is "
                            "high or low");
                if (cd.has("lowLimit") && cd.has("highLimit")
                    && p.controllerHighLimit <= p.controllerLowLimit)
                    cfFatal("transient: pipe '" + name + "' selector highLimit "
                            "is not above lowLimit: the switch interval must "
                            "be ordered");
            }
            if (p.controllerType == 6)
            {
                if (!cd.has("lowLimit") || !cd.has("highLimit"))
                    cfFatal("transient: pipe '" + name + "' scaler declares no "
                            "input range: lowLimit and highLimit are the "
                            "measuring span");
                if (p.controllerHighLimit <= p.controllerLowLimit)
                    cfFatal("transient: pipe '" + name + "' scaler highLimit is "
                            "not above lowLimit: the span would divide by "
                            "zero or less");
            }
            if (p.controllerType == 7 && !cd.has("setpoint"))
                cfFatal("transient: pipe '" + name + "' switch declares no "
                        "setpoint: the comparator has nothing to compare "
                        "against");
            if (p.controllerType == 8)
            {
                if (p.controllerFunction.empty())
                    cfFatal("transient: pipe '" + name + "' algebraic declares "
                            "no function: the VARIABLEFUNCTION operator is "
                            "the model");
                if (!isControllerFunctionWord(p.controllerFunction))
                    cfFatal("transient: pipe '" + name + "' algebraic function "
                            "'" + p.controllerFunction + "': the operator list "
                            "is add, sub, mul, div, pow, mod, gt, lt, ge, le, "
                            "eq, neq, sqrt, abs, exp, ln, log10, cos, sin, tan, "
                            "acos, asin, atan, sgn, ceil, floor");
            }
            // Increment 5c: the six new kinds' keys and their requirements.
            const std::string sm = cd.getWordOr("selectionMode", "low");
            if (sm == "low") p.controllerSelectionMode = 0;
            else if (sm == "high") p.controllerSelectionMode = 1;
            else p.controllerSelectionMode = -1;
            p.controllerAmp1 = cd.getScalarOr("amp1", 0.0);
            p.controllerAmp2 = cd.getScalarOr("amp2", 0.0);
            p.controllerNormRange = cd.getScalarOr("normRange", 0.0);
            const std::string rc = cd.getWordOr("rangeCheck", "off");
            if (rc == "off") p.controllerRangeCheck = false;
            else if (rc == "on") p.controllerRangeCheck = true;
            else p.controllerRangeCheck = false; // refused below via rc
            p.controllerTableX = cd.has("tableX")
                ? cd.getScalarList("tableX") : std::vector<double>{};
            p.controllerTableY = cd.has("tableY")
                ? cd.getScalarList("tableY") : std::vector<double>{};
            p.controllerRhoSurface = cd.getScalarOr("rhoSurface", 0.0);
            const std::string ou = cd.getWordOr("outputUnit", "Sm3/s");
            if (ou == "Sm3/s") p.controllerOutputUnit = 0;
            else if (ou == "Sm3/h") p.controllerOutputUnit = 1;
            else if (ou == "Sm3/d") p.controllerOutputUnit = 2;
            else p.controllerOutputUnit = -1;
            p.controllerCoefficients = cd.has("coefficients")
                ? cd.getScalarList("coefficients") : std::vector<double>{};
            if (p.controllerType == 9)
            {
                if (p.controllerSelectionMode < 0)
                    cfFatal("transient: pipe '" + name + "' override "
                            "selectionMode '" + sm + "': the arbitration is "
                            "low or high");
                if (p.controllerHighFrom.empty() || p.controllerLowFrom.empty())
                    cfFatal("transient: pipe '" + name + "' override declares "
                            "both SUBCON terminals: highFrom and lowFrom are "
                            "required");
            }
            if (p.controllerType == 10)
            {
                if (p.controllerAmp1 < 0 || p.controllerAmp2 < 0)
                    cfFatal("transient: pipe '" + name + "' has a negative asc "
                            "amplification: AMP1 / AMP2 are non-negative "
                            "proportional gains");
                if (!(p.controllerAmp1 > 0) && !(p.controllerAmp2 > 0))
                    cfFatal("transient: pipe '" + name + "' declares an asc "
                            "with no amplification: the dual-slope proportional "
                            "multiplies nothing");
                if (p.controllerNormRange < 0)
                    cfFatal("transient: pipe '" + name + "' asc normRange is "
                            "negative: the normalising range is a positive "
                            "measuring span (0 = the raw error)");
            }
            if (p.controllerType == 11)
            {
                if (rc != "off" && rc != "on")
                    cfFatal("transient: pipe '" + name + "' manual rangeCheck '"
                            + rc + "': the output clamp switch is off or on");
                if (!cd.has("manualOutput"))
                    cfFatal("transient: pipe '" + name + "' manual declares no "
                            "manualOutput: the given signal is the whole law");
            }
            if (p.controllerType == 12)
            {
                if (p.controllerTableX.size() < 2
                    || p.controllerTableY.size() < 2)
                    cfFatal("transient: pipe '" + name + "' table needs at "
                            "least two (x,y) nodes per column: a straight line "
                            "is the smallest table");
                if (p.controllerTableX.size() != p.controllerTableY.size())
                    cfFatal("transient: pipe '" + name + "' table columns are "
                            "not equal length: tableX and tableY pair node "
                            "by node");
                for (std::size_t i = 1; i < p.controllerTableX.size(); ++i)
                    if (!(p.controllerTableX[i] > p.controllerTableX[i - 1]))
                        cfFatal("transient: pipe '" + name + "' tableX is not "
                                "strictly ascending: the interpolation walks "
                                "the x column in one direction");
            }
            if (p.controllerType == 13)
            {
                if (!(p.controllerRhoSurface > 0))
                    cfFatal("transient: pipe '" + name + "' std declares no "
                            "positive rhoSurface: the standard-condition flow "
                            "is the rate converted by rho / rhoSurface");
                if (p.controllerOutputUnit < 0)
                    cfFatal("transient: pipe '" + name + "' std outputUnit '"
                            + ou + "': the kernel scales Sm3/s, Sm3/h and "
                            "Sm3/d");
                if (cd.has("measure") && p.controllerMeasure != 1)
                    cfFatal("transient: pipe '" + name + "' std declares "
                            "measure pressure: the standard-condition "
                            "controller's gauge is the flow");
                if (!(p.controllerKp > 0) && !(p.controllerKi > 0)
                    && !(p.controllerKd > 0))
                    cfFatal("transient: pipe '" + name + "' declares a std "
                            "with no gain: the flow loop computes nothing");
            }
            if (p.controllerType == 14)
            {
                if (p.controllerCoefficients.empty())
                    cfFatal("transient: pipe '" + name + "' linearcombination "
                            "declares no coefficients: the weighted sum is the "
                            "model");
                if (p.controllerCoefficients.size() > 3)
                    cfFatal("transient: pipe '" + name + "' linearcombination "
                            "coefficients has "
                            + std::to_string(p.controllerCoefficients.size())
                            + " entries: the kernel wires three inputs (own "
                              "measure, highFrom, lowFrom)");
                if (p.controllerHighFrom.empty()
                    && p.controllerLowFrom.empty()
                    && p.controllerCoefficients.size() < 2)
                    cfFatal("transient: pipe '" + name + "' linearcombination "
                            "weights a sub-controller signal but names no "
                            "input: declare highFrom / lowFrom");
            }
            if (p.controllerType >= 4 && p.controllerMeasure < 0)
                cfFatal("transient: pipe '" + name + "' measure '" + ms
                        + "': the gauge is pressure or flow");
        }
        // ---- Increment 6: the leak orifice. ----
        if (pd.has("leak"))
        {
            const Dictionary& ld = pd.getDict("leak");
            for (const std::string& k : ld.keys())
                if (k != "on" && k != "diameter" && k != "Cd")
                    cfFatal("transient: pipe '" + name + "' leak declares "
                            "unknown key '" + k + "': a leak is on, diameter "
                              "and Cd");
            p.leakOn = ld.getScalarOr("on", 0.0) != 0.0;
            p.leakDiameter = ld.getScalarOr("diameter", 0.0);
            p.leakDischargeCoeff = ld.getScalarOr("Cd", 0.6);
            if (p.leakOn && !(p.leakDiameter > 0))
                cfFatal("transient: pipe '" + name + "' leak is on but diameter "
                        "is not positive");
            if (p.leakOn && !(p.leakDischargeCoeff > 0
                              && p.leakDischargeCoeff <= 1))
                cfFatal("transient: pipe '" + name + "' leak Cd is outside "
                        "(0,1]");
            if (!p.leakOn && (ld.has("diameter") || ld.has("Cd")))
                cfFatal("transient: pipe '" + name + "' declares a leak "
                        "parameter with on 0");
        }
        // ---- Increment 7: the tracer injection. ----
        if (pd.has("tracerInjection"))
        {
            if (c.tracerCount <= 0)
                cfFatal("transient: pipe '" + name + "' declares "
                        "tracerInjection but the case declares no tracers{}");
            p.tracerConc.assign(static_cast<std::size_t>(c.tracerCount), 0.0);
            const Dictionary& tid = pd.getDict("tracerInjection");
            for (const std::string& tn : tid.keys())
            {
                int slot = -1;
                for (int i = 0; i < c.tracerCount; ++i)
                    if (c.tracerNames[static_cast<std::size_t>(i)] == tn)
                        { slot = i; break; }
                if (slot < 0)
                    cfFatal("transient: pipe '" + name + "' tracerInjection "
                            "names '" + tn + "' which is not in the case's "
                            "tracers{} set");
                const double v = tid.getScalar(tn);
                if (v < 0)
                    cfFatal("transient: pipe '" + name + "' tracer " + tn
                            + " injection is negative");
                p.tracerConc[static_cast<std::size_t>(slot)] = v;
            }
        }
        c.pipes.push_back(p);
    }

    // 5.477 (HX2P): the two-pass exchanger, resolved against the declared
    // pipes. Needs energy{}: it couples the two node energy fields.
    if (caseDict.has("hxTwoPass"))
    {
        HxTwoPassSpec hx = loadHxTwoPass(caseDict, "transient");
        for (std::size_t k = 0; k < c.pipes.size(); ++k)
        {
            if (c.pipes[k].name == hx.hotPipeName)
                hx.hotPipe = static_cast<int>(k);
            if (c.pipes[k].name == hx.coldPipeName)
                hx.coldPipe = static_cast<int>(k);
        }
        if (hx.hotPipe < 0)
            cfFatal("transient: hxTwoPass hotPipe '" + hx.hotPipeName
                    + "' is not declared in pipes{}");
        if (hx.coldPipe < 0)
            cfFatal("transient: hxTwoPass coldPipe '" + hx.coldPipeName
                    + "' is not declared in pipes{}");
        if (hx.hotPipe == hx.coldPipe)
            cfFatal("transient: hxTwoPass hotPipe and coldPipe are the same"
                    " pipe '" + hx.hotPipeName + "'");
        if (!c.energyOn)
            cfFatal("transient: hxTwoPass needs energy{}: the exchanger"
                    " couples the two node energy fields (J4), and the"
                    " transient kernel carries no other temperature state");
        c.hxTwoPass = hx;
    }

    if (caseDict.has("sources"))
    {
        const Dictionary& src = caseDict.getDict("sources");
        for (const std::string& name : src.keys())
        {
            const Dictionary& sd = src.getDict(name);
            TransientSource s;
            s.name = name;
            s.nodeName = sd.getWord("node");
            s.fraction = sd.getScalarOr("fraction", 1.0);
            // J4 (5.452): the injection temperature, read only under energy{}
            s.temperature = sd.getScalarOr("temperature", -1.0);
            // ---- Increment 5.405 (T5, §11): the source-side primitive. -----
            // The raw schedule is mirror-imaged BY CONSTRUCTION: sourceRateAt
            // is valveKAt with "open" = 0 (off) and "closed" = openRate (on),
            // so `schedule.close` is the ramp UP and `schedule.open` the ramp
            // DOWN. A crew asking for a start-up and a shut-in should not have
            // to invert the words to get the physics, so the primitives are
            // spelled out and land on the same fields: startup fills the ramp
            // pair, and a startup+shutIn pair fills the reopen window -- both
            // bit-identical to the handwritten schedule. A BARE shutIn has to
            // stay on until its window, which the ramp cannot express, so it
            // compiles onto the piecewise-linear table (rate held, then down
            // to zero), i.e. exactly the sourceSchedule the user could write.
            const bool hasStartup = sd.has("startup");
            const bool hasShutIn = sd.has("shutIn");
            const bool hasAlias = hasStartup || hasShutIn;
            if (hasAlias && sd.has("schedule"))
                cfFatal("transient: source '" + name + "' declares both the"
                        " startup/shutIn primitive and a schedule block: one"
                        " table prices the source");
            if (hasStartup)
            {
                const Dictionary& su = sd.getDict("startup");
                const double at = su.getScalar("at");
                const double ramp = su.getScalarOr("ramp", 0.0);
                if (!su.has("rate"))
                    cfFatal("transient: source '" + name + "' startup needs a"
                            " `rate` to ramp up to");
                const double target = su.getScalar("rate");
                if (!(at >= 0) || !(ramp >= 0) || !(target >= 0)
                    || !std::isfinite(at) || !std::isfinite(ramp)
                    || !std::isfinite(target))
                    cfFatal("transient: source '" + name + "' startup at/ramp"
                            " are non-negative seconds and rate is a"
                              " non-negative m3/s");
                s.openRate = target;
                s.start = at;
                s.end = at + ramp;
                s.journal = true;
            }
            if (hasShutIn)
            {
                const Dictionary& si = sd.getDict("shutIn");
                const double at = si.getScalar("at");
                const double ramp = si.getScalarOr("ramp", 0.0);
                if (!(at > 0) || !(ramp >= 0) || !std::isfinite(at)
                    || !std::isfinite(ramp))
                    cfFatal("transient: source '" + name + "' shutIn at is a"
                            " positive time and ramp a non-negative duration");
                if (hasStartup)
                {
                    if (!(at >= s.end))
                        cfFatal("transient: source '" + name + "' shutIn must"
                                " not start before the startup ramp ends");
                    s.reopenStart = at;
                    s.reopenEnd = at + ramp;
                }
                else
                {
                    if (!sd.has("rate"))
                        cfFatal("transient: source '" + name + "' shutIn holds"
                                " the declared `rate` until its window, so the"
                                " rate must be declared");
                    s.useTable = true;
                    // `s.rate` is filled by the block below, so the held value
                    // is read from the dictionary here -- reading s.rate at
                    // this point would silently build a zero table.
                    const double held = sd.getScalar("rate");
                    s.eventT = {0.0, at, at + ramp};
                    s.eventRate = {held, held, 0.0};
                }
                s.shutInT0 = at;
                s.shutInT1 = at + ramp;
                s.journal = true;
            }
            const bool hasRate = sd.has("rate");
            const bool hasSchedule = sd.has("schedule");
            if (hasRate) s.rate = sd.getScalar("rate");
            if (hasSchedule)
            {
                const Dictionary& sc = sd.getDict("schedule");
                s.openRate = sc.getScalar("openRate");
                if (sc.has("close"))
                {
                    const Dictionary& cl = sc.getDict("close");
                    s.start = cl.getScalar("start");
                    s.end = cl.getScalar("end");
                    if (s.start > s.end)
                        cfFatal("transient: source '" + name
                                + "' schedule.close start must be <= end");
                }
                if (sc.has("open"))
                {
                    if (s.start < 0)
                        cfFatal("transient: source '" + name
                                + "' schedule.open needs a schedule.close block");
                    const Dictionary& op = sc.getDict("open");
                    s.reopenStart = op.getScalar("start");
                    s.reopenEnd = op.getScalar("end");
                    if (s.reopenStart < s.end)
                        cfFatal("transient: source '" + name
                                + "' schedule.open must not start before"
                                  " schedule.close ends");
                    if (s.reopenStart > s.reopenEnd)
                        cfFatal("transient: source '" + name
                                + "' schedule.open start must be <= end");
                }
            }
            if (!hasRate && !hasSchedule && !hasAlias)
                cfFatal("transient: source '" + name
                        + "' needs a `rate`, a `schedule` block or the"
                          " startup/shutIn primitive");
            c.sources.push_back(s);
        }
    }

    // The opt-in multi-segment source schedule (top-level, targets one node
    // by name): rate(t) through the event points, the same interpolation the
    // valve table reads. The node must exist and must not also be priced by
    // a sources{} entry -- two rate accounts on one node would sum into a
    // schedule nobody declared.
    if (caseDict.has("sourceSchedule"))
    {
        const Dictionary& ss = caseDict.getDict("sourceSchedule");
        TransientSourceSchedule s;
        s.nodeName = ss.getWord("node");
        bool nodeKnown = false;
        for (const TransientNodeConfig& n : c.nodes)
            if (n.name == s.nodeName) { nodeKnown = true; break; }
        if (!nodeKnown)
            cfFatal("transient: sourceSchedule names node '" + s.nodeName
                    + "' but no such node is declared");
        for (const TransientSource& src : c.sources)
            if (src.nodeName == s.nodeName)
                cfFatal("transient: node '" + s.nodeName + "' is priced by"
                        " both a sources{} entry and a sourceSchedule: one"
                          " rate account per node");
        const Dictionary& ev = ss.getDict("events");
        if (ev.size() == 0)
            cfFatal("transient: sourceSchedule for node '" + s.nodeName
                    + "' declares an empty events table");
        for (const std::string& ek : ev.keys())
        {
            const Dictionary& pt = ev.getDict(ek);
            if (!pt.has("t") || !pt.has("rate"))
                cfFatal("transient: sourceSchedule event needs a `t` and a"
                        " `rate`");
            const double t = pt.getScalar("t");
            const double r = pt.getScalar("rate");
            if (!std::isfinite(t) || !std::isfinite(r))
                cfFatal("transient: sourceSchedule event values must be"
                        " finite numbers");
            if (t < 0)
                cfFatal("transient: sourceSchedule event time must be >= 0"
                        " (the march starts at t = 0)");
            if (r < 0)
                cfFatal("transient: sourceSchedule event rate must be >= 0:"
                        " the table is an injection schedule");
            if (!s.eventT.empty() && t < s.eventT.back())
                cfFatal("transient: sourceSchedule events must be in"
                        " ascending time order (equal times are a step)");
            s.eventT.push_back(t);
            s.eventRate.push_back(r);
        }
        c.sourceSchedules.push_back(s);
    }

    // ---- E7a (§5.177): opt-in wellbore equipment ---------------------------
    // Three top-level blocks keyed by element name. Each element targets one
    // pipe by `pipe`; at most one element per pipe, none on a pipe with a base
    // `valve` declaration or a `coupledResistance`. Every mistake is loud.
    auto pipeExists = [&](const std::string& n) {
        for (const TransientPipeConfig& p : c.pipes) if (p.name == n) return true;
        return false;
    };
    auto hasBaseLoss = [&](const std::string& n) {
        for (const TransientPipeConfig& p : c.pipes)
            if (p.name == n)
                return p.valveK > 0 || p.valveCloseStart >= 0
                    || p.valveOpenStart >= 0 || p.valveEventsOn
                    || p.coupledResistance > 0;
        return false;
    };
    std::vector<std::string> claimed;
    auto claimTarget = [&](const std::string& pipe, const std::string& what) {
        if (!pipeExists(pipe))
            cfFatal("transient: " + what + " targets unknown pipe '" + pipe + "'");
        if (hasBaseLoss(pipe))
            cfFatal("transient: pipe '" + pipe + "' declares a base valve or a"
                    " coupled resistance and a wellbore element: one local-loss"
                    " account per pipe");
        for (const std::string& s : claimed)
            if (s == pipe)
                cfFatal("transient: pipe '" + pipe + "' is targeted by two"
                        " wellbore elements: one per pipe");
        claimed.push_back(pipe);
    };

    if (caseDict.has("sssv"))
    {
        const Dictionary& blk = caseDict.getDict("sssv");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& sd = blk.getDict(name);
            TransientSssvConfig s;
            s.name = name;
            s.pipeName = sd.getWord("pipe");
            claimTarget(s.pipeName, "sssv '" + name + "'");
            s.openK = sd.getScalarOr("openK", 0.0);
            s.closedK = sd.getScalarOr("closedK", 1.0e12);
            if (sd.has("close"))
            {
                const Dictionary& cl = sd.getDict("close");
                s.closeStart = cl.getScalar("start");
                s.closeEnd = cl.getScalar("end");
            }
            if (sd.has("reopen"))
            {
                const Dictionary& op = sd.getDict("reopen");
                s.reopenStart = op.getScalar("start");
                s.reopenEnd = op.getScalar("end");
            }
            if (s.openK < 0 || s.closedK < 0)
                cfFatal("transient: sssv '" + name + "' K must be >= 0");
            if (s.closedK < s.openK)
                cfFatal("transient: sssv '" + name + "' closedK must be >= openK");
            if (s.closeStart < 0)
                cfFatal("transient: sssv '" + name + "' needs a close block");
            if (s.closeStart > s.closeEnd)
                cfFatal("transient: sssv '" + name + "' close start must be <= end");
            if (s.reopenStart >= 0)
            {
                if (s.reopenStart < s.closeEnd)
                    cfFatal("transient: sssv '" + name + "' reopen must not start"
                            " before close ends");
                if (s.reopenStart > s.reopenEnd)
                    cfFatal("transient: sssv '" + name + "' reopen start must be <= end");
            }
            c.sssvs.push_back(s);
        }
    }

    if (caseDict.has("choke"))
    {
        const Dictionary& blk = caseDict.getDict("choke");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& cd = blk.getDict(name);
            TransientChokeConfig ch;
            ch.name = name;
            ch.pipeName = cd.getWord("pipe");
            claimTarget(ch.pipeName, "choke '" + name + "'");
            const bool hasK = cd.has("k");
            const bool hasD = cd.has("diameter");
            if (hasK == hasD)
                cfFatal("transient: choke '" + name + "' declares both k and"
                        " diameter (or neither): one resistance law per choke");
            if (hasK)
            {
                ch.k = cd.getScalar("k");
                if (!(ch.k > 0))
                    cfFatal("transient: choke '" + name + "' k must be positive");
            }
            else
            {
                ch.diameter = cd.getScalar("diameter");
                ch.dischargeCoeff = cd.getScalarOr("dischargeCoeff", 0.62);
                if (!(ch.diameter > 0))
                    cfFatal("transient: choke '" + name + "' diameter must be positive");
                if (!(ch.dischargeCoeff > 0 && ch.dischargeCoeff <= 1))
                    cfFatal("transient: choke '" + name + "' dischargeCoeff must"
                            " be in (0,1]");
            }
            c.chokes.push_back(ch);
        }
    }

    if (caseDict.has("esp"))
    {
        const Dictionary& blk = caseDict.getDict("esp");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& ed = blk.getDict(name);
            TransientEspConfig e;
            e.name = name;
            e.pipeName = ed.getWord("pipe");
            claimTarget(e.pipeName, "esp '" + name + "'");
            e.stages = ed.getScalarOr("stages", 1.0);
            e.shutoffHead = ed.getScalarOr("shutoffHead", 0.0);
            e.headAtRate = ed.getScalarOr("headAtRate", 0.0);
            e.rate = ed.getScalarOr("rate", 0.0);
            e.speed0 = ed.getScalarOr("speed0", 1.0);
            e.speedCmd = ed.getScalarOr("speedCmd", 1.0);
            e.speedCmdTime = ed.getScalarOr("speedCmdTime", 0.0);
            e.speedTau = ed.getScalarOr("speedTau", 0.0);
            if (!(e.stages > 0))
                cfFatal("transient: esp '" + name + "' stages must be positive");
            if (!(e.shutoffHead > 0))
                cfFatal("transient: esp '" + name + "' needs a positive shutoffHead");
            if (!(e.headAtRate >= 0 && e.headAtRate < e.shutoffHead))
                cfFatal("transient: esp '" + name + "' headAtRate must be in"
                        " [0, shutoffHead)");
            if (e.headAtRate > 0 && !(e.rate > 0))
                cfFatal("transient: esp '" + name + "' declares headAtRate"
                        " without a positive rate");
            if (!(e.speed0 > 0) || !(e.speedCmd > 0))
                cfFatal("transient: esp '" + name + "' speeds must be positive");
            if (e.speedCmdTime < 0)
                cfFatal("transient: esp '" + name + "' speedCmdTime must be >= 0");
            if (e.speedTau < 0)
                cfFatal("transient: esp '" + name + "' speedTau must be >= 0");
            c.esps.push_back(e);
        }
    }

    // ---- 5.537 (STMACH): the opt-in station fluid machinery -----------------
    // Grammar (top-level block, one sub-block per machine):
    //   stationMach
    //   {
    //       P1
    //       {
    //           pipe main;
    //           kind pump;            // pump | compressor
    //           units 2;              // installed units (> 0)
    //           series false;         // pump only (true = series units)
    //           shutoffHead 80; headAtRate 50; rate 0.05;
    //           // compressor instead:
    //           // shutoffRise 2.0e6; riseAtRate 1.0e6;
    //           // surgeFlow 0.01; recycleGain 1; recycleMax 0.02;
    //           speed0 1; speedCmd 1.1; speedCmdTime 2; speedTau 0.5;
    //           running 2;            // or runTime (0 1 3); runUnits (2 0 2);
    //           checkValve true;
    //       }
    //   }
    // Every key is priced here; the pipe wiring (one wellbore element per
    // pipe) is checked by claimTarget, both entry points sharing the loader.
    if (caseDict.has("stationMach"))
    {
        const Dictionary& blk = caseDict.getDict("stationMach");
        if (blk.size() == 0)
            cfFatal("transient: stationMach{} declares no machine");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& md = blk.getDict(name);
            for (const std::string& k : md.keys())
                if (k != "pipe" && k != "kind" && k != "units" && k != "series"
                    && k != "shutoffHead" && k != "headAtRate"
                    && k != "shutoffRise" && k != "riseAtRate" && k != "rate"
                    && k != "speed0" && k != "speedCmd" && k != "speedCmdTime"
                    && k != "speedTau" && k != "running" && k != "runTime"
                    && k != "runUnits" && k != "checkValve"
                    && k != "surgeFlow" && k != "recycleGain"
                    && k != "recycleMax")
                    cfFatal("transient: stationMach '" + name
                            + "' declares unknown key '" + k + "'");
            if (!md.has("pipe") || !md.has("kind") || !md.has("rate"))
                cfFatal("transient: stationMach '" + name
                        + "' needs pipe, kind and rate");
            TransientStationMachConfig m;
            m.name = name;
            m.pipeName = md.getWord("pipe");
            claimTarget(m.pipeName, "stationMach '" + name + "'");
            const std::string kindWord = md.getWord("kind");
            if (kindWord == "pump") m.kind = 0;
            else if (kindWord == "compressor") m.kind = 1;
            else cfFatal("transient: stationMach '" + name + "' kind '"
                         + kindWord + "': pump or compressor");
            m.units = md.getScalarOr("units", 1.0);
            if (!(m.units > 0))
                cfFatal("transient: stationMach '" + name
                        + "' units must be positive");
            const bool hasRunT = md.has("runTime");
            const bool hasRunU = md.has("runUnits");
            if (hasRunT != hasRunU)
                cfFatal("transient: stationMach '" + name
                        + "' declares runTime and runUnits only one of the"
                          " two: the running-units schedule needs both");
            if (hasRunT && md.has("running"))
                cfFatal("transient: stationMach '" + name
                        + "' declares both running and a runTime/runUnits"
                          " table: one running-units schedule");
            if (hasRunT)
            {
                m.hasRunTable = true;
                m.runT = md.getScalarList("runTime");
                m.runU = md.getScalarList("runUnits");
                if (m.runT.size() != m.runU.size())
                    cfFatal("transient: stationMach '" + name
                            + "' runTime and runUnits must be the same"
                              " length");
                for (std::size_t i = 0; i < m.runT.size(); ++i)
                {
                    if (m.runT[i] < 0 || (i && m.runT[i] < m.runT[i - 1]))
                        cfFatal("transient: stationMach '" + name
                                + "' runTime must be non-negative and"
                                  " ascending");
                    if (m.runU[i] < 0 || m.runU[i] > m.units)
                        cfFatal("transient: stationMach '" + name
                                + "' runUnits must be in [0, units]");
                }
                m.running = m.runU.front();
            }
            else
            {
                m.running = md.getScalarOr("running", m.units);
                if (m.running < 0 || m.running > m.units)
                    cfFatal("transient: stationMach '" + name
                            + "' running must be in [0, units]");
            }
            m.rate = md.getScalar("rate");
            if (!(m.rate > 0))
                cfFatal("transient: stationMach '" + name
                        + "' rate must be positive");
            m.speed0 = md.getScalarOr("speed0", 1.0);
            m.speedCmd = md.getScalarOr("speedCmd", 1.0);
            m.speedCmdTime = md.getScalarOr("speedCmdTime", 0.0);
            m.speedTau = md.getScalarOr("speedTau", 0.0);
            if (!(m.speed0 > 0) || !(m.speedCmd > 0))
                cfFatal("transient: stationMach '" + name
                        + "' speeds must be positive");
            if (m.speedCmdTime < 0)
                cfFatal("transient: stationMach '" + name
                        + "' speedCmdTime must be >= 0");
            if (m.speedTau < 0)
                cfFatal("transient: stationMach '" + name
                        + "' speedTau must be >= 0");
            m.checkValve = md.has("checkValve")
                ? md.getBool("checkValve") : false;
            if (m.kind == 0)
            {
                for (const std::string& k : md.keys())
                    if (k == "shutoffRise" || k == "riseAtRate"
                        || k == "surgeFlow" || k == "recycleGain"
                        || k == "recycleMax")
                        cfFatal("transient: stationMach '" + name
                                + "' pump declares compressor key '" + k
                                + "'");
                if (md.has("series")) m.series = md.getBool("series");
                if (!md.has("shutoffHead") || !md.has("headAtRate"))
                    cfFatal("transient: stationMach '" + name
                            + "' pump needs shutoffHead and headAtRate");
                m.shutoffHead = md.getScalar("shutoffHead");
                m.headAtRate = md.getScalar("headAtRate");
                if (!(m.shutoffHead > 0))
                    cfFatal("transient: stationMach '" + name
                            + "' shutoffHead must be positive");
                if (!(m.headAtRate >= 0 && m.headAtRate < m.shutoffHead))
                    cfFatal("transient: stationMach '" + name
                            + "' headAtRate must be in [0, shutoffHead)");
            }
            else
            {
                if (md.has("series"))
                    cfFatal("transient: stationMach '" + name
                            + "' compressor declares series: compressor"
                              " units are parallel only");
                for (const std::string& k : md.keys())
                    if (k == "shutoffHead" || k == "headAtRate")
                        cfFatal("transient: stationMach '" + name
                                + "' compressor declares pump key '" + k
                                + "'");
                if (!md.has("shutoffRise") || !md.has("riseAtRate"))
                    cfFatal("transient: stationMach '" + name
                            + "' compressor needs shutoffRise and riseAtRate");
                m.shutoffRise = md.getScalar("shutoffRise");
                m.riseAtRate = md.getScalar("riseAtRate");
                if (!(m.shutoffRise > 0))
                    cfFatal("transient: stationMach '" + name
                            + "' shutoffRise must be positive");
                if (!(m.riseAtRate >= 0 && m.riseAtRate < m.shutoffRise))
                    cfFatal("transient: stationMach '" + name
                            + "' riseAtRate must be in [0, shutoffRise)");
                m.surgeFlow = md.getScalarOr("surgeFlow", 0.0);
                m.recycleGain = md.getScalarOr("recycleGain", 1.0);
                m.recycleMax = md.getScalarOr("recycleMax", 0.0);
                if (m.surgeFlow < 0)
                    cfFatal("transient: stationMach '" + name
                            + "' surgeFlow must be >= 0");
                if (!(m.recycleGain > 0))
                    cfFatal("transient: stationMach '" + name
                            + "' recycleGain must be positive");
                if (m.recycleMax < 0)
                    cfFatal("transient: stationMach '" + name
                            + "' recycleMax must be >= 0");
            }
            c.machs.push_back(m);
        }
    }

    // ---- 5.185: the opt-in well-control reservoir inflow -------------------
    // The node-level wiring (freedom, compliance, one rate account) is checked
    // by the constructor, which both entry points go through; here the block's
    // own grammar and numbers are priced, with every mistake loud.
    if (caseDict.has("reservoir"))
    {
        const Dictionary& blk = caseDict.getDict("reservoir");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& rd = blk.getDict(name);
            TransientReservoirConfig r;
            r.name = name;
            r.nodeName = rd.getWord("node");
            r.pressure = rd.getScalar("pressure");
            r.productivityIndex = rd.getScalar("productivityIndex");
            r.gasFraction = rd.getScalarOr("gasFraction", 0.0);
            r.depth = rd.getScalar("depth");
            // J4 (5.452): the influx temperature, read only under energy{}
            r.temperature = rd.getScalarOr("temperature", -1.0);
            // 5.536 (WELLCOUP): the dynamic material-balance pair. Both or
            // neither: a pore volume alone or a compressibility alone names
            // no pressure ODE, and either must be positive.
            const bool hasVol = rd.has("reservoirVolume");
            const bool hasCt = rd.has("compressibility");
            if (hasVol != hasCt)
                cfFatal("transient: reservoir '" + name + "' declares"
                        " reservoirVolume and compressibility only one of the"
                        " two: the material balance needs both");
            if (hasVol)
            {
                r.depleting = true;
                r.reservoirVolume = rd.getScalar("reservoirVolume");
                r.compressibility = rd.getScalar("compressibility");
                if (!(r.reservoirVolume > 0))
                    cfFatal("transient: reservoir '" + name
                            + "' reservoirVolume must be positive");
                if (!(r.compressibility > 0))
                    cfFatal("transient: reservoir '" + name
                            + "' compressibility must be positive");
            }
            if (!(r.pressure > 0))
                cfFatal("transient: reservoir '" + name + "' pressure must be"
                        " positive");
            if (!(r.productivityIndex > 0))
                cfFatal("transient: reservoir '" + name
                        + "' productivityIndex must be positive");
            if (!(r.gasFraction >= 0) || !(r.gasFraction < 1))
                cfFatal("transient: reservoir '" + name + "' gasFraction must"
                        " be in [0,1)");
            if (!(r.depth > 0))
                cfFatal("transient: reservoir '" + name + "' depth must be"
                        " positive (the node's TVD): the kill-mud weight is"
                        " p_res / (g depth)");
            c.reservoirs.push_back(r);
        }
    }

    // ---- 5.226: the opt-in distributed well control ------------------------
    // The annulus column: a vertical string of segments (bottom to top), each
    // a cell of the marched column. The grammar's own numbers are priced here;
    // the wiring (name collisions, the ram's column) is checked by the
    // constructor, which both entry points go through.
    if (caseDict.has("annulus"))
    {
        const Dictionary& blk = caseDict.getDict("annulus");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& ad = blk.getDict(name);
            TransientAnnulusConfig a;
            a.name = name;
            if (!ad.has("segments"))
                cfFatal("transient: annulus '" + name + "' has no segments{}"
                        " block: the column is a string of at least one"
                        " segment");
            const Dictionary& segs = ad.getDict("segments");
            if (segs.size() == 0)
                cfFatal("transient: annulus '" + name + "' declares an empty"
                        " segments{} block: zero segments is not a column");
            for (const std::string& sn : segs.keys())
            {
                const Dictionary& sd = segs.getDict(sn);
                TransientAnnulusSegment sg;
                sg.innerD = sd.getScalar("innerD");
                sg.outerD = sd.getScalar("outerD");
                sg.length = sd.getScalar("length");
                sg.roughness = sd.getScalarOr("roughness", 0.0);
                sg.initialGasFraction = sd.getScalarOr("initialGasFraction", 0.0);
                if (!(sg.outerD > 0))
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' needs a positive outerD");
                if (sg.innerD < 0)
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' has a negative innerD");
                if (sg.innerD >= sg.outerD)
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' declares innerD >= outerD: the annulus has no"
                              " bore");
                if (!(sg.length > 0))
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' needs a positive length");
                if (sg.roughness < 0)
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' has a negative roughness");
                if (!(sg.initialGasFraction >= 0 && sg.initialGasFraction < 1))
                    cfFatal("transient: annulus '" + name + "' segment '" + sn
                            + "' initialGasFraction must be in [0,1)");
                a.segments.push_back(sg);
            }
            a.useNode = ad.has("node");
            if (a.useNode) a.nodeName = ad.getWord("node");
            a.bottomPressure = ad.getScalarOr("bottomPressure", 0.0);
            if (!a.useNode && !(a.bottomPressure > 0))
                cfFatal("transient: annulus '" + name + "' needs a node or a"
                        " positive bottomPressure: the column's bottom cell"
                          " must be anchored to a pressure");
            a.driftVelocity = ad.getScalarOr("driftVelocity", 0.0);
            if (a.driftVelocity < 0)
                cfFatal("transient: annulus '" + name + "' driftVelocity must"
                        " be >= 0: the slip is upward by declaration");
            a.gasDensity = ad.getScalarOr("gasDensity", 1.2);
            if (a.gasDensity < 0)
                cfFatal("transient: annulus '" + name + "' gasDensity must be"
                        " >= 0");
            a.surfacePressure = ad.getScalarOr("surfacePressure", 1.0e5);
            if (a.surfacePressure < 0)
                cfFatal("transient: annulus '" + name + "' surfacePressure must"
                        " be >= 0");
            a.temperature = ad.getScalarOr("temperature", 288.15);
            if (!(a.temperature > 0))
                cfFatal("transient: annulus '" + name + "' temperature must be"
                        " positive (K, the column is isothermal)");
            a.influx = ad.getScalarOr("influx", 0.0);
            if (a.influx < 0)
                cfFatal("transient: annulus '" + name + "' influx must be >= 0");
            a.influxGasFraction = ad.getScalarOr("influxGasFraction", 0.0);
            if (!(a.influxGasFraction >= 0 && a.influxGasFraction <= 1))
                cfFatal("transient: annulus '" + name + "' influxGasFraction"
                        " must be in [0,1]");
            a.useReservoir = ad.has("reservoir");
            if (a.useReservoir)
            {
                a.reservoirName = ad.getWord("reservoir");
                if (a.influx > 0)
                    cfFatal("transient: annulus '" + name + "' declares both a"
                            " constant influx and a reservoir PI law: one"
                              " influx account per column");
                bool found = false;
                for (const TransientReservoirConfig& rc : c.reservoirs)
                    if (rc.name == a.reservoirName) { found = true; break; }
                if (!found)
                    cfFatal("transient: annulus '" + name + "' takes its influx"
                            " from unknown reservoir '" + a.reservoirName + "'");
            }
            a.frictionFactor = ad.getScalarOr("frictionFactor", 0.0);
            if (a.frictionFactor < 0)
                cfFatal("transient: annulus '" + name + "' frictionFactor must"
                        " be >= 0 (0 means Churchill from the roughness)");
            c.annulus.push_back(a);
        }
    }

    if (caseDict.has("bop"))
    {
        if (!caseDict.has("annulus"))
            cfFatal("transient: bop{} without annulus{}: a ram needs a column"
                    " to seal");
        const Dictionary& blk = caseDict.getDict("bop");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& bd = blk.getDict(name);
            TransientBopConfig b;
            b.name = name;
            b.annulusName = bd.getWord("annulus");
            b.closeTime = bd.getScalar("closeTime");
            if (b.closeTime < 0)
                cfFatal("transient: bop '" + name + "' closeTime must be >= 0"
                        " (the march starts at t = 0)");
            b.strokeTime = bd.getScalarOr("strokeTime", 0.0);
            if (bd.has("strokeTime") && !(b.strokeTime > 0))
                cfFatal("transient: bop '" + name + "' strokeTime must be"
                        " positive when declared (omit it for the instant"
                        " step)");
            b.openKv = bd.getScalarOr("openKv", 0.0);
            b.closedKv = bd.getScalarOr("closedKv", 0.0);
            if (b.openKv < 0 || b.closedKv < 0)
                cfFatal("transient: bop '" + name + "' Kv must be >= 0");
            b.sealPressure = bd.getScalarOr("sealPressure", 0.0);
            if (b.sealPressure < 0)
                cfFatal("transient: bop '" + name + "' sealPressure must be"
                        " >= 0");
            c.bops.push_back(b);
        }
    }

    // 5.535 (STATIONVES): opt-in transient station vessels. Grammar (top-level
    // block, one sub-block per vessel):
    //   station
    //   {
    //       SEP
    //       {
    //           node M;
    //           area 1.2;
    //           liquidOutlet { model level; setpoint 0.8; gain 0.05; max 0.02; }
    //           gasOutlet    { pressure 1.5e5; conductance 1.0e-6; }
    //           capacity 1.0;
    //           highLevel 1.5;
    //       }
    //   }
    // Every key is priced here; the node wiring (free node, volume,
    // compliance, one vessel per node, capacity <= volume) is checked by the
    // TransientNetwork ctor, which both entry points go through.
    if (caseDict.has("station"))
    {
        const Dictionary& blk = caseDict.getDict("station");
        if (blk.size() == 0)
            cfFatal("transient: station{} declares no vessel");
        for (const std::string& name : blk.keys())
        {
            const Dictionary& sd = blk.getDict(name);
            for (const std::string& k : sd.keys())
                if (k != "node" && k != "area" && k != "liquidOutlet"
                    && k != "gasOutlet" && k != "capacity" && k != "highLevel")
                    cfFatal("transient: station '" + name
                            + "' declares unknown key '" + k
                            + "': a vessel is node, area, liquidOutlet,"
                              " gasOutlet, capacity and highLevel");
            if (!sd.has("node") || !sd.has("area"))
                cfFatal("transient: station '" + name
                        + "' needs node and area");
            TransientStationConfig s;
            s.name = name;
            s.nodeName = sd.getWord("node");
            s.area = sd.getScalar("area");
            if (!(s.area > 0))
                cfFatal("transient: station '" + name
                        + "' area must be positive");
            if (sd.has("liquidOutlet"))
            {
                const Dictionary& lo = sd.getDict("liquidOutlet");
                for (const std::string& k : lo.keys())
                    if (k != "model" && k != "setpoint" && k != "gain"
                        && k != "max" && k != "rate" && k != "deadband")
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet declares unknown key '" + k
                                + "'");
                if (!lo.has("model"))
                    cfFatal("transient: station '" + name
                            + "' liquidOutlet needs a model (level or drain)");
                const std::string model = lo.getWord("model");
                s.hasLiquid = true;
                if (model == "level")
                {
                    s.levelModel = true;
                    if (lo.has("rate") || lo.has("deadband"))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet level model takes no"
                                  " rate or deadband");
                    if (!lo.has("setpoint") || !lo.has("gain")
                        || !lo.has("max"))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet level needs setpoint, gain"
                                  " and max");
                    s.setpoint = lo.getScalar("setpoint");
                    s.gain = lo.getScalar("gain");
                    s.maxRate = lo.getScalar("max");
                    if (s.setpoint < 0)
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet setpoint must be >= 0");
                    if (!(s.gain > 0))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet gain must be positive");
                    if (!(s.maxRate > 0))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet max must be positive");
                }
                else if (model == "drain")
                {
                    s.levelModel = false;
                    if (lo.has("setpoint") || lo.has("gain") || lo.has("max"))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet drain model takes no"
                                  " setpoint, gain or max");
                    if (!lo.has("rate"))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet drain needs rate");
                    s.drainRate = lo.getScalar("rate");
                    s.deadband = lo.getScalarOr("deadband", 0.0);
                    if (!(s.drainRate > 0))
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet rate must be positive");
                    if (s.deadband < 0)
                        cfFatal("transient: station '" + name
                                + "' liquidOutlet deadband must be >= 0");
                }
                else
                    cfFatal("transient: station '" + name
                            + "' liquidOutlet model '" + model
                            + "': level or drain");
            }
            if (sd.has("gasOutlet"))
            {
                const Dictionary& go = sd.getDict("gasOutlet");
                for (const std::string& k : go.keys())
                    if (k != "pressure" && k != "conductance")
                        cfFatal("transient: station '" + name
                                + "' gasOutlet declares unknown key '" + k
                                + "'");
                if (!go.has("pressure") || !go.has("conductance"))
                    cfFatal("transient: station '" + name
                            + "' gasOutlet needs pressure and conductance");
                s.hasGas = true;
                s.gasPressure = go.getScalar("pressure");
                s.gasConductance = go.getScalar("conductance");
                if (!(s.gasPressure > 0))
                    cfFatal("transient: station '" + name
                            + "' gasOutlet pressure must be positive");
                if (!(s.gasConductance > 0))
                    cfFatal("transient: station '" + name
                            + "' gasOutlet conductance must be positive");
            }
            if (sd.has("capacity"))
            {
                s.capacity = sd.getScalar("capacity");
                if (!(s.capacity > 0))
                    cfFatal("transient: station '" + name
                            + "' capacity must be positive");
            }
            if (sd.has("highLevel"))
            {
                s.hasTrip = true;
                s.tripLevel = sd.getScalar("highLevel");
                if (!(s.tripLevel > 0))
                    cfFatal("transient: station '" + name
                            + "' highLevel must be positive");
            }
            c.stations.push_back(s);
        }
    }

    // 5.474 (F2): NETCONTROL - network-level control presets. Each named
    // sub-block is one target-quantity -> actuator dispatch; the name is
    // resolved against the nodes / pipes in the TransientNetwork ctor (the
    // loader only owns the grammar and numeric ranges).
    if (caseDict.has("netControl"))
    {
        const Dictionary& nc = caseDict.getDict("netControl");
        if (nc.size() == 0)
            cfFatal("transient: netControl declares no control loop");
        for (const std::string& lname : nc.keys())
        {
            const Dictionary& ld = nc.getDict(lname);
            for (const std::string& k : ld.keys())
                if (k != "measure" && k != "target" && k != "setpoint"
                    && k != "actuator" && k != "kp" && k != "ki"
                    && k != "kd" && k != "minSignal" && k != "maxSignal"
                    && k != "action" && k != "initial")
                    cfFatal("transient: netControl loop '" + lname
                            + "' declares unknown key '" + k
                            + "': a loop is measure, target, setpoint,"
                              " actuator, kp, ki, kd, minSignal, maxSignal,"
                              " action and initial");
            if (!ld.has("measure") || !ld.has("target")
                || !ld.has("setpoint") || !ld.has("actuator"))
                cfFatal("transient: netControl loop '" + lname + "' needs"
                        " measure, target, setpoint and actuator");
            TransientNetControlConfig lc;
            lc.name = lname;
            const std::string ms = ld.getWord("measure");
            if (ms == "nodePressure") lc.measureKind = 0;
            else if (ms == "pipeFlow") lc.measureKind = 1;
            else cfFatal("transient: netControl loop '" + lname
                         + "' measure '" + ms + "': nodePressure or"
                         " pipeFlow");
            lc.targetName = ld.getWord("target");
            lc.setpoint = ld.getScalar("setpoint");
            if (!std::isfinite(lc.setpoint))
                cfFatal("transient: netControl loop '" + lname
                        + "' setpoint must be finite");
            lc.actuatorName = ld.getWord("actuator");
            lc.kp = ld.getScalarOr("kp", 0.0);
            lc.ki = ld.getScalarOr("ki", 0.0);
            lc.kd = ld.getScalarOr("kd", 0.0);
            if (!(lc.kp >= 0) || !(lc.ki >= 0) || !(lc.kd >= 0))
                cfFatal("transient: netControl loop '" + lname
                        + "' has a negative gain");
            if (!(lc.kp > 0) && !(lc.ki > 0) && !(lc.kd > 0))
                cfFatal("transient: netControl loop '" + lname
                        + "' declares no gain (kp/ki/kd all zero)");
            lc.minSignal = ld.getScalarOr("minSignal", 0.0);
            lc.maxSignal = ld.getScalarOr("maxSignal", 1.0);
            if (!(lc.maxSignal > lc.minSignal))
                cfFatal("transient: netControl loop '" + lname
                        + "' maxSignal is not above minSignal");
            const std::string act = ld.getWordOr("action", "direct");
            if (act == "direct") lc.action = 1;
            else if (act == "reverse") lc.action = -1;
            else cfFatal("transient: netControl loop '" + lname
                         + "' action '" + act + "': direct or reverse");
            lc.initial = ld.getScalarOr("initial", 1.0);
            if (lc.initial < lc.minSignal || lc.initial > lc.maxSignal)
                cfFatal("transient: netControl loop '" + lname
                        + "' initial opening outside [minSignal,maxSignal]");
            c.netControls.push_back(lc);
        }
    }

    // 5.538 (LOOPDYN): opt-in general-loop fully-distributed transient solver.
    // The block only sets the defaults the pipes inherit; every other key is
    // refused loudly so a typo cannot silently fall back to the lumped march.
    if (caseDict.has("loopDyn"))
    {
        const Dictionary& ld = caseDict.getDict("loopDyn");
        for (const std::string& k : ld.keys())
            if (k != "bulkModulus" && k != "sections" && k != "steadyInit"
                && k != "pressureSchedule" && k != "injectionSchedule"
                && k != "twoFluid")
                cfFatal("transient: loopDyn declares unknown key '" + k
                        + "': loopDyn takes bulkModulus, sections, steadyInit,"
                          " pressureSchedule, injectionSchedule and twoFluid");
        if (!ld.has("bulkModulus"))
            cfFatal("transient: loopDyn needs bulkModulus (Pa, the pipe-cell"
                    " fluid bulk modulus)");
        c.loopDyn.on = true;
        c.loopDyn.bulkModulus = ld.getScalar("bulkModulus");
        if (!(c.loopDyn.bulkModulus > 0.0))
            cfFatal("transient: loopDyn bulkModulus must be positive");
        c.loopDyn.sections = 1;
        if (ld.has("sections"))
        {
            const double sv = ld.getScalar("sections");
            if (!(sv >= 1.0) || sv != std::floor(sv))
                cfFatal("transient: loopDyn sections must be a positive"
                        " integer");
            c.loopDyn.sections = static_cast<int>(sv);
        }
        // 5.539 (LOOPDRV): opt-in steady pre-heat and the per-node event
        // tables (boundary pressure on fixed nodes, signed injection rate on
        // free nodes). Every mistake is loud and the default keys stay off.
        if (ld.has("steadyInit"))
            c.loopDyn.steadyInit = ld.getBool("steadyInit");
        auto loadLoopSched = [&](const char* blockKey, bool pressure)
        {
            if (!ld.has(blockKey)) return;
            const Dictionary& outer = ld.getDict(blockKey);
            if (outer.size() == 0)
                cfFatal(std::string("transient: loopDyn ") + blockKey
                        + " declares no nodes");
            for (const std::string& nodeName : outer.keys())
            {
                const Dictionary& nb = outer.getDict(nodeName);
                const TransientNodeConfig* node = nullptr;
                for (const TransientNodeConfig& n : c.nodes)
                    if (n.name == nodeName) { node = &n; break; }
                if (!node)
                    cfFatal(std::string("transient: loopDyn ") + blockKey
                            + " names unknown node '" + nodeName + "'");
                if (pressure && !node->pressureFixed)
                    cfFatal("transient: loopDyn pressureSchedule node '"
                            + nodeName
                            + "' must be a fixed-pressure node (a free node"
                              " has no prescribed boundary pressure)");
                if (!pressure && node->pressureFixed)
                    cfFatal("transient: loopDyn injectionSchedule node '"
                            + nodeName
                            + "' must be a free node (a fixed-pressure node"
                              " has no mass balance equation)");
                for (const std::string& k : nb.keys())
                    if (k != "events")
                        cfFatal(std::string("transient: loopDyn ") + blockKey
                                + " node '" + nodeName
                                + "' declares unknown key '" + k
                                + "': only events is allowed");
                if (!nb.has("events"))
                    cfFatal(std::string("transient: loopDyn ") + blockKey
                            + " node '" + nodeName + "' needs an events"
                              " table");
                const Dictionary& ev = nb.getDict("events");
                if (ev.size() == 0)
                    cfFatal(std::string("transient: loopDyn ") + blockKey
                            + " node '" + nodeName
                            + "' declares an empty events table");
                TransientLoopSchedule s;
                s.nodeName = nodeName;
                const char* valKey = pressure ? "p" : "rate";
                for (const std::string& ek : ev.keys())
                {
                    const Dictionary& pt = ev.getDict(ek);
                    for (const std::string& k : pt.keys())
                        if (k != "t" && k != valKey)
                            cfFatal(std::string("transient: loopDyn ")
                                    + blockKey + " event '" + ek
                                    + "' declares unknown key '" + k
                                    + "': only t and " + valKey
                                    + " are allowed");
                    if (!pt.has("t") || !pt.has(valKey))
                        cfFatal(std::string("transient: loopDyn ") + blockKey
                                + " event '" + ek + "' needs a `t` and a `"
                                + valKey + "`");
                    const double t = pt.getScalar("t");
                    const double v = pt.getScalar(valKey);
                    if (!std::isfinite(t) || !std::isfinite(v))
                        cfFatal(std::string("transient: loopDyn ") + blockKey
                                + " event values must be finite numbers");
                    if (t < 0)
                        cfFatal(std::string("transient: loopDyn ") + blockKey
                                + " event time must be >= 0");
                    if (!s.eventT.empty() && t < s.eventT.back())
                        cfFatal(std::string("transient: loopDyn ") + blockKey
                                + " events must be in ascending time order"
                                  " (equal times are a step)");
                    s.eventT.push_back(t);
                    s.eventValue.push_back(v);
                }
                if (pressure)
                    c.loopDyn.pressureSchedules.push_back(s);
                else
                    c.loopDyn.injectionSchedules.push_back(s);
            }
        };
        loadLoopSched("pressureSchedule", true);
        loadLoopSched("injectionSchedule", false);
        // 5.737 (LOOP2P): the opt-in declarative two-phase mixture. Every
        // key is read loudly; absent keeps the single-phase 5.538 solver bit
        // for bit.
        if (ld.has("twoFluid"))
        {
            const Dictionary& tf = ld.getDict("twoFluid");
            for (const std::string& k : tf.keys())
                if (k != "rhoL" && k != "rhoG" && k != "muL" && k != "muG"
                    && k != "alpha0")
                    cfFatal("transient: loopDyn twoFluid declares unknown"
                            " key '" + k + "': twoFluid takes rhoL, rhoG,"
                              " muL, muG and alpha0");
            if (!tf.has("rhoL") || !tf.has("rhoG") || !tf.has("muL")
                || !tf.has("muG"))
                cfFatal("transient: loopDyn twoFluid needs rhoL, rhoG, muL"
                        " and muG (the liquid/gas densities and viscosities"
                        " the linear mixture mixes)");
            c.loopDyn.twoFluidOn = true;
            c.loopDyn.rhoL = tf.getScalar("rhoL");
            c.loopDyn.rhoG = tf.getScalar("rhoG");
            c.loopDyn.muL = tf.getScalar("muL");
            c.loopDyn.muG = tf.getScalar("muG");
            c.loopDyn.alpha0 = tf.getScalarOr("alpha0", 1.0);
            if (!(c.loopDyn.rhoL > 0.0) || !(c.loopDyn.rhoG > 0.0)
                || !(c.loopDyn.muL > 0.0) || !(c.loopDyn.muG > 0.0))
                cfFatal("transient: loopDyn twoFluid rhoL/rhoG/muL/muG must"
                        " all be positive");
            if (!(c.loopDyn.alpha0 >= 0.0) || !(c.loopDyn.alpha0 <= 1.0))
                cfFatal("transient: loopDyn twoFluid alpha0 must be a holdup"
                        " in [0, 1]");
        }
        if (c.loopDyn.steadyInit)
        {
            bool anyFixed = false;
            for (const TransientNodeConfig& n : c.nodes)
                anyFixed = anyFixed || n.pressureFixed;
            if (!anyFixed)
                cfFatal("transient: loopDyn steadyInit needs at least one"
                        " fixed-pressure node (the steady system has no"
                        " pressure datum otherwise)");
        }
        // The distributed loop solver marches single-phase hydraulics on the
        // plain node/pipe graph; every stateful or scheduled extension is a
        // recorded boundary and is refused rather than silently ignored.
        if (!c.sssvs.empty() || !c.chokes.empty() || !c.esps.empty()
            || !c.machs.empty() || !c.stations.empty() || !c.reservoirs.empty()
            || !c.annulus.empty() || !c.bops.empty() || !c.netControls.empty()
            || !c.sources.empty() || !c.sourceSchedules.empty()
            || c.energyOn || c.hxTwoPass.declared || c.tracerCount > 0
            || c.steadyStateInit || c.pressureGuard.on
            || c.pressureGuard.hasMin || c.pressureGuard.hasMax)
            cfFatal("transient: loopDyn cannot be combined with the stateful,"
                    " scheduled or thermal extensions (sssv/choke/esp/"
                    "stationMach/station/reservoir/annulus/bop/netControl/"
                    "sources/sourceSchedule/energy/hxTwoPass/tracers/"
                    "steadyState/singleOptions): the distributed loop solver"
                    " carries plain nodes and plain pipes only");
        for (const TransientNodeConfig& n : c.nodes)
            if (n.hydrateRate != 0.0 || n.hydrateFraction != 0.0
                || n.liquidFraction != 1.0)
                cfFatal("transient: loopDyn: node '" + n.name + "' declares"
                        " liquidFraction/hydrateFraction/hydrateRate: the"
                        " distributed loop solver marches single-phase"
                        " hydraulics");
        for (const TransientPipeConfig& pc : c.pipes)
            if (pc.valveK != 0.0 || pc.valveCloseStart >= 0.0
                || pc.valveOpenStart >= 0.0 || pc.valveEventsOn
                || pc.coupledResistance != 0.0 || pc.flowIndex != 0.0
                || pc.consistency != 0.0 || pc.yieldStress != 0.0
                || pc.gelStrength != 0.0 || pc.gelTime != 0.0
                || pc.creepRate != 0.0 || pc.betaIn != 1.0
                || pc.betaOut != 1.0 || pc.controllerType != 0
                || pc.leakOn || pc.piggingOn || !pc.tracerConc.empty())
                cfFatal("transient: loopDyn: pipe '" + pc.name + "' declares"
                        " a valve/controller/rheology/coupling/leak/pig/"
                        "tracer/momentum-flux key: the distributed loop solver"
                        " takes plain geometry pipes (from/to/length/diameter/"
                        "roughness/elevation/initialFlow/sections/"
                        "bulkModulus)");
        // 5.737 (LOOP2P): the holdup keys are legal only under twoFluid{}.
        if (!c.loopDyn.twoFluidOn)
        {
            for (const TransientNodeConfig& n : c.nodes)
                if (n.loopAlpha >= 0.0)
                    cfFatal("transient: loopDyn: node '" + n.name + "'"
                            " declares alpha without loopDyn{ twoFluid{} }:"
                            " the node holdup key is a twoFluid opt-in");
            for (const TransientPipeConfig& pc : c.pipes)
                if (pc.alpha0 >= 0.0)
                    cfFatal("transient: loopDyn: pipe '" + pc.name + "'"
                            " declares alpha0 without loopDyn{ twoFluid{} }:"
                            " the pipe holdup key is a twoFluid opt-in");
        }
    }
    else
    {
        for (const TransientPipeConfig& pc : c.pipes)
            if (pc.sections != 0 || pc.bulkModulus >= 0.0)
                cfFatal("transient: pipe '" + pc.name + "' declares "
                        + (pc.sections != 0 ? "sections" : "bulkModulus")
                        + " without a top-level loopDyn{} block: the"
                          " distributed-loop keys are opt-in");
        // 5.737 (LOOP2P): the holdup keys are loopDyn-only declarations.
        for (const TransientNodeConfig& n : c.nodes)
            if (n.loopAlpha >= 0.0)
                cfFatal("transient: node '" + n.name + "' declares alpha"
                        " without a top-level loopDyn{ twoFluid{} } block:"
                        " the node holdup key is a loopDyn twoFluid opt-in");
        for (const TransientPipeConfig& pc : c.pipes)
            if (pc.alpha0 >= 0.0)
                cfFatal("transient: pipe '" + pc.name + "' declares alpha0"
                        " without a top-level loopDyn{ twoFluid{} } block:"
                        " the pipe holdup key is a loopDyn twoFluid opt-in");
    }
    return c;
}

std::pair<double, double> TransientTimeControls::dtClampsAt(double t) const
{
    // 5.306: the tables when declared, the 5.303 scalars otherwise. The
    // ceiling never sits below the floor: a case whose tables cross carries
    // its own contradiction, and the floor is the number that keeps the march
    // finite, so it wins -- the same precedence 5.303 gave it against a
    // budget that fell below it.
    double lo = dtMin;
    double hi = dtMax;
    if (dtMinScheduleOn) lo = eventTableAt(dtMinScheduleT, dtMinScheduleV, t);
    if (dtMaxScheduleOn) hi = eventTableAt(dtMaxScheduleT, dtMaxScheduleV, t);
    if (hi < lo) hi = lo;
    return {lo, hi};
}

TransientTimeControls loadTransientControls(const Dictionary& caseDict)
{
    TransientTimeControls tc;
    if (!caseDict.has("time")) cfFatal("transient: case has no time{} block");
    const Dictionary& td = caseDict.getDict("time");
    tc.dt = td.getScalar("dt");
    tc.endTime = td.getScalar("endTime");
    // 5.307 (STARTTIME): OLGA INTEGRATION's clock origin. The march walks
    // endTime - startTime and every schedule is read on the absolute clock;
    // absent (or 0) is the 5.66 march bit for bit.
    tc.startTime = td.getScalarOr("startTime", 0.0);
    if (td.has("startTime"))
    {
        if (!std::isfinite(tc.startTime) || tc.startTime < 0)
            cfFatal("transient: startTime must be a finite non-negative time");
        if (!(tc.startTime < tc.endTime))
            cfFatal("transient: startTime must be below endTime");
    }
    // 5.313 (ENDCONTROLLER): OLGA INTEGRATION's conditional termination --
    // the named pipe's controller opening is read after every committed step;
    // when it equals 0 the march stops at that clock. The name must resolve
    // to a pipe that carries a controller; the app refuses otherwise (the
    // library overload does the same check on entry).
    tc.endController = td.getWordOr("endController", "");
    tc.reportEvery = static_cast<int>(td.getScalarOr("reportEvery", 1.0));
    // 5.68 / D5: cfl switches the loop to CFL-adaptive stepping. Absent means
    // the fixed-step march; present-but-nonpositive is a broken case.
    tc.cfl = td.getScalarOr("cfl", 0.0);
    if (td.has("cfl") && !(tc.cfl > 0))
        cfFatal("transient: cfl must be positive when declared");
    // 5.303: the OLGA TUNING/DTCONTROL rate criteria, opt-in like cfl.
    // `pressure` is the node pressure change (Pa) a step may move -- the
    // honest first-difference reading of OLGA's PRESSURE/GRADPRESSURE pair;
    // `preFactor` is OLGA's PREFACTOR (default 0.8); `massFactor` is OLGA's
    // MASSFACTOR: the allowed relative liquid-inventory change per step.
    tc.dpMax = td.getScalarOr("pressure", 0.0);
    if (td.has("pressure") && !(tc.dpMax > 0))
        cfFatal("transient: pressure must be positive when declared");
    tc.preFactor = td.getScalarOr("preFactor", 0.8);
    if (td.has("preFactor") && !(tc.preFactor > 0))
        cfFatal("transient: preFactor must be positive when declared");
    tc.massFactor = td.getScalarOr("massFactor", 0.0);
    if (td.has("massFactor") && !(tc.massFactor > 0))
        cfFatal("transient: massFactor must be positive when declared");
    if (tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0)
    {
        tc.dtMin = td.getScalarOr("dtMin", tc.dt);
        tc.dtMax = td.getScalarOr("dtMax", tc.endTime);
    }
    // 5.305 (RUNTIMESTEPAGAIN): OLGA's recompute rule, armed only on an
    // adaptive march -- a fixed schedule has no dt to recompute, and
    // silently ignoring the declaration would be the dishonest reading.
    tc.stepAgain = td.getScalarOr("stepAgain", 0.0) > 0;
    if (tc.stepAgain)
    {
        if (!(tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0))
            cfFatal("transient: stepAgain needs an adaptive criterion");
        tc.stepAgainShrink = td.getScalarOr("stepAgainShrink", 0.5);
        if (!(tc.stepAgainShrink > 0 && tc.stepAgainShrink < 1))
            cfFatal("transient: stepAgainShrink must be in (0,1)");
        tc.stepAgainMax =
            static_cast<int>(td.getScalarOr("stepAgainMax", 4.0));
        if (tc.stepAgainMax < 1)
            cfFatal("transient: stepAgainMax must be at least 1");
    }
    // 5.306 (MAXTIME/MINTIME): the adaptive clamps as time tables, armed only
    // on an adaptive march -- a fixed schedule has no clamp to move, and
    // silently ignoring the declaration would be the dishonest reading. The
    // events table is the house convention (sourceSchedule's shape): non-empty,
    // each point carries a `t` and a `value`, t >= 0 and ascending (equal times
    // are a step), values positive (a non-positive clamp is not a clamp).
    auto parseDtTable = [&](const char* key, bool& on,
                            std::vector<double>& ts, std::vector<double>& vs)
    {
        if (!td.has(key)) return;
        if (!(tc.cfl > 0 || tc.dpMax > 0 || tc.massFactor > 0))
            cfFatal(std::string("transient: ") + key
                    + " needs an adaptive criterion");
        const Dictionary& sch = td.getDict(key);
        if (!sch.has("events"))
            cfFatal(std::string("transient: ") + key
                    + " declares no events table");
        const Dictionary& ev = sch.getDict("events");
        if (ev.size() == 0)
            cfFatal(std::string("transient: ") + key
                    + " declares an empty events table");
        for (const std::string& ek : ev.keys())
        {
            const Dictionary& pt = ev.getDict(ek);
            if (!pt.has("t") || !pt.has("value"))
                cfFatal(std::string("transient: ") + key
                        + " event needs a `t` and a `value`");
            const double t = pt.getScalar("t");
            const double v = pt.getScalar("value");
            if (!std::isfinite(t) || !std::isfinite(v))
                cfFatal(std::string("transient: ") + key
                        + " event values must be finite numbers");
            if (t < 0)
                cfFatal(std::string("transient: ") + key
                        + " event time must be >= 0 (tables hold on the "
                          "absolute clock)");
            if (!(v > 0))
                cfFatal(std::string("transient: ") + key
                        + " event value must be positive");
            if (!ts.empty() && t < ts.back())
                cfFatal(std::string("transient: ") + key
                        + " events must be in ascending time order (equal"
                          " times are a step)");
            ts.push_back(t);
            vs.push_back(v);
        }
        on = true;
    };
    parseDtTable("dtMaxSchedule", tc.dtMaxScheduleOn, tc.dtMaxScheduleT,
                 tc.dtMaxScheduleV);
    parseDtTable("dtMinSchedule", tc.dtMinScheduleOn, tc.dtMinScheduleT,
                 tc.dtMinScheduleV);
    return tc;
}

} // namespace cf
