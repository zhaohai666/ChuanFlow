#pragma once

#include <vector>

#include "cf/1d/MultiphasePumpMap.h"

namespace cf
{

/// 5.457 family, batch-j-closures J9: the TRANSIENT multiphase pump.
///
/// 5.281 put the Framo-style booster pump on the books as a table read: at a
/// declared (GVF, shaft speed) the map returns the triple (flow, pressure rise,
/// shaft power) and that is the whole answer - which is exactly what a pump map
/// is, and exactly what a pump is NOT. A real machine has a rotor. When the gas
/// fraction surges the head collapses, the resisting torque collapses with it, and
/// the shaft SPEED moves; when the driver trips the rotor coasts down on its
/// inertia and the line decides what happens next. None of that can be seen in a
/// table read, and 5.425's own boundary note says these device families are
/// evaluated but do not enter the marching rate law - so the honest increment here
/// is the machine's own transient, not the network's.
///
/// THE ROTOR. One state, the angular speed w (rad/s), integrated with a fixed-step
/// classical RK4 on
///     I dw/dt = tauDrive(t) - tauLoad(w, gvf(t)) - tauIdle(w)
/// with
///     tauIdle(w) = idleTorque * sign(w)      (windage and seals always oppose)
///     tauLoad    = shaftPower(w, gvf) / max(w, wFloor)
/// The divisor is floored at the declared `speedFloor` (which the map arm also has to
/// sit no higher than its lowest tabulated shaft speed) because the load torque is a
/// power conversion, and pricing it at w = 0 is a limit the model refuses to take a
/// position on rather than inventing one.
///
/// THE LOAD. Two laws, declared:
///
///  * `law map` - the 5.281 tables. `multiphasePumpMapSolve` is read at the CURRENT
///    speed (the FN grid is in rad/s here) and the declared suction GVF, so
///    q, dp and shaft power are exactly what the shipped map says at that duty.
///    The FN grid must start above zero; a speed outside the tabulated range is
///    CLAMPED by the map's own edge convention and counted in `clamped`.
///  * `law affinity` - the 5.279 ESP family: the rated quadratic head curve
///        H(q) = H_shutoff - (H_shutoff - H_bep) (q / Q_bep)^2
///    mapped by the affinity triple q' = r q, H' = r^2 H, P' = r^3 P with
///    r = w / w_rated, priced on the homogeneous mixture density
///        rho_mix = rho_L (1 - gvf) + rho_G gvf.
///    The machine does not choose its own flow: it sits on a system curve
///        dp_system(q) = staticDp + resistance * q * |q|
///    and the duty is the intersection, solved by bisection on the (decreasing
///    pump curve minus increasing system curve) residual. `checkValve true` pins q
///    at zero when the pump cannot beat staticDp; `checkValve false` lets the
///    solution go NEGATIVE, which is the backflow a tripped ESP actually sees.
///    Shaft power is the hydraulic power over the declared BEP efficiency, so the
///    resisting torque falls as r^3 - the reason a coasting ESP accelerates its own
///    down-ramp is just this: less flow, less torque, less braking.
///
/// THE GAS LOCK, WITH MEMORY. A pump that has lost its prime does not get it back
/// the instant the gas fraction dips; it has to be cleared first. So the arm is a
/// two-threshold latch, not a function:
///     gvf >= lockGvf     -> locked (and it stays locked)
///     gvf <= unlockGvf   -> released
/// while latched: dp := 0, hydraulic power := 0, and the shaft still burns
/// `lockedTorque` - the header of 5.281 says it plainly: "no head, no hydraulic
/// power, whatever the shaft is still burning". With the resisting head gone the
/// rotor runs UP toward the balance tauDrive = lockedTorque + idleTorque, which is
/// the over-speed a gas-locked booster is protected against. `lockGvf <= 0` means
/// the latch is not armed.
///
/// THE DRIVE. `driveTorque` (N m) is applied through an optional soft-start ramp
/// and is capped at `drivePower` / speed when a drive power is declared - so the
/// machine is torque-limited below the base speed and power-limited above it, and a
/// gas-locked pump (no head, therefore no resisting torque from the fluid) settles at
/// drivePower / (lockedTorque + idleTorque) instead of running away without bound.
/// (`rampTime`: torque grows linearly from 0 to driveTorque) and is cut to zero at
/// `tripTime` (negative = never trips), so one deck can show start-up, the gas
/// surge, the recovery and the coast-down.
///
/// THE STEADY LIMIT IS THE ANCHOR. Held at a constant GVF and drive long enough,
/// w converges to the speed where tauDrive = tauLoad + tauIdle, and at that speed
/// the reported (q, dp, power) must be the map read itself: the transient arm adds
/// dynamics, it does not add a second physics.
///
/// 5.505 ESP transient lifting (law affinity only, all opt-in; defaults leave the
/// 5.457 trajectory bit-identical):
///
///  * gas separator: the schedule hands out the suction GVF; the stages and the
///    gas-lock latch see the separated fraction
///        GVF_p = (1 - eps) GVF / (1 - eps GVF).
///  * viscosity: ANSI/HI 9.6.7-2010 on the ESP affinity curve. With
///        B = 16.5 nu^0.5 H_bep^0.0625 / (Q_bep,m3/h^0.375 N_rpm^0.25),
///        N_rpm = ratedSpeed 60/(2 pi),
///    B > 40 is refused and B <= 1 is the identity. For 1 < B <= 40 the
///    corrections C_Q, C_H(x) = 1 - (1 - C_Q) x^0.75 (x = q_w/(r Q_bep)) and
///    C_eta are applied to the affinity head/flow/efficiency; the duty q_sys
///    on the system curve then solves
///        rho g r^2 H_w(q_sys / C_Q) C_H(q_sys / C_Q) = staticDp + R q_sys|q_sys|
///    by bisection (monotone: pump curve falling, system curve rising). The
///    reverse-flow restriction branch is not derated (the machine is not
///    pumping).
///  * electro-thermal dynamics: two lumped states (conductor Tc, motor Tm)
///        P_in = P_shaft / eta_m,  I = P_in / (sqrt(3) U pf),
///        P_cu(Tc) = 3 I^2 R20 (1 + alpha (Tc - 293.15)),
///        C_c dTc/dt = P_cu(Tc) - (Tc - T_w)/R_th,c,
///        C_m dTm/dt = (P_in - P_shaft) - (Tm - T_w)/R_th,m,
///    alpha = 0.00393 1/K, R20 = r_per_km L/1000, integrated with the rotor
///    as one three-state classical RK4. The steady limit is the 5.504 closed
///    form (Tc reaches the temperature-dependent copper balance). The
///    heat capacities are required positive; thermal resistances are required
///    positive; limits live above the well temperature.
struct MultiphasePumpTransient
{
    // rotor / drive
    double inertia = 0;         // kg m^2, impeller + rotor + entrained fluid
    double speed = 0;           // rad/s, the state (also the initial value)
    double driveTorque = 0;     // N m applied by the driver
    double drivePower = 0;      // W, 0 = a torque source without limit; > 0 caps the
                                // applied torque at drivePower / speed, which is the
                                // base speed / field-weakening pair a real driver has
                                // and the only thing that bounds an overspeed
    double rampTime = 0;        // s, 0 = full torque from the first step
    double tripTime = -1.0;     // s, < 0 = never trips
    double idleTorque = 0;      // N m windage/seal resistance
    double lockedTorque = 0;    // N m shaft burn while gas-locked
    double speedFloor = 0;      // rad/s, required positive: the resisting torque is
                                // a power-over-speed conversion and the model is not
                                // asked to take a position at zero speed

    const char* law = "map";    // "map" | "affinity"

    // law map: the 5.281 tables (fnGrid in rad/s, ascending, first > 0)
    MultiphasePumpMap map;

    // law affinity: the 5.279 ESP curve family on a system curve
    double ratedSpeed = 0;      // rad/s
    double bepFlow = 0;         // m3/s at rated speed
    double bepHead = 0;         // m at rated speed
    double shutoffHead = 0;     // m at rated speed, >= bepHead
    double bepEfficiency = 0;   // (0,1]
    double liquidDensity = 0;   // kg/m3
    double gasDensity = 0;      // kg/m3
    double staticDp = 0;        // Pa the system demands at zero flow
    double resistance = 0;      // Pa / (m3/s)^2
    bool checkValve = true;     // no reverse flow through the machine
    double reverseResistance = 0;  // Pa / (m3/s)^2 of the bare restriction the
                                   // machine is when it is not pumping (only read
                                   // when checkValve false)

    // suction gas, declared as a piecewise-linear schedule in time
    std::vector<double> scheduleTime;   // s, ascending
    std::vector<double> scheduleGvf;    // [0,1], same length

    // gas-lock latch (hysteresis); lockGvf <= 0 leaves it unarmed
    double lockGvf = 0;
    double unlockGvf = 0;

    // 5.505 ESP advanced transient arms (law affinity only).
    double gasSeparatorEfficiency = 0; // [0,1] free-gas fraction removed
    double viscosityCSt = 0;           // cSt, 0 disables HI 9.6.7
    bool hasThermal = false;           // lumped motor-cable thermal dynamics
    double motorEfficiency = 0;        // (0,1]
    double motorVoltage = 0;           // V line-to-line RMS
    double powerFactor = 0;            // (0,1]
    double cableLength = 0;            // m
    double cableResistancePerKm = 0;   // ohm/km per conductor at 20 C
    double cableThermalResistance = 0; // K/W, must be positive
    double cableTemperatureLimit = 0;  // K
    double motorThermalResistance = 0; // K/W, must be positive
    double motorTemperatureLimit = 0;  // K
    double wellTemperature = 0;        // K
    double cableHeatCapacity = 0;      // J/K, positive
    double motorHeatCapacity = 0;      // J/K, positive
    double cableTemperature = 0;       // K state (also the initial value)
    double motorTemperature = 0;       // K state (also the initial value)

    // state carried between steps
    bool gasLocked = false;
    long clampedSpeed = 0;      // steps read outside the tabulated speed range
    long trips = 0;             // latch transitions armed -> locked
    long releases = 0;          // latch transitions locked -> armed
};

struct MultiphasePumpTransientReading
{
    double time = 0;             // s at the END of the step
    double speed = 0;            // rad/s
    double flow = 0;             // m3/s at suction conditions (may be < 0)
    double gvf = 0;              // suction schedule gas volume fraction
    double pressureRise = 0;     // Pa, 0 while locked
    double shaftPower = 0;       // W
    double hydraulicPower = 0;   // W: dp * q
    double efficiency = 0;       // hydraulic / shaft
    double torqueDrive = 0;      // N m actually applied this step
    double torqueLoad = 0;       // N m the fluid holds back
    double torqueNet = 0;        // N m left for the rotor
    double head = 0;             // m of mixture (dp / (rho_mix g))
    double mixtureDensity = 0;   // kg/m3 the head was priced on
    double curveResidual = 0;    // Pa, pump dp minus system dp at the reported q
    bool gasLocked = false;
    bool driveCut = false;       // past tripTime

    // 5.505 advanced arms (identity/zero when inactive).
    double pumpGvf = 0;          // GVF after the gas separator
    double viscosityParameter = 0;    // B
    double flowCorrection = 1;        // C_Q
    double headCorrection = 1;        // C_H
    double efficiencyCorrection = 1;  // C_eta
    double motorInputPower = 0;  // W
    double lineCurrent = 0;      // A
    double cableLoss = 0;        // W
    double cableTemperature = 0; // K
    double motorLoss = 0;        // W
    double motorTemperature = 0; // K
};

/// Advance the machine by dt (classical RK4 on the rotor; the latch and the duty
/// are evaluated at the END of the step, which is what the reading reports).
MultiphasePumpTransientReading multiphasePumpTransientStep(
    MultiphasePumpTransient& dev, double t, double dt);

/// The suction GVF the schedule hands out at time t (piecewise linear, held flat
/// outside the declared span).
double multiphasePumpTransientGvf(const MultiphasePumpTransient& dev, double t);

/// The quadratic head curve makes the affinity duty analytic: with
///     A = rho_mix g r^2 H_shutoff,  B = rho_mix g (H_shutoff - H_bep) / Q_bep^2
/// the pump curve is A - B q^2 and the system curve staticDp + R q|q|, so the
/// intersection is q^2 = (A - staticDp) / (R + B). B is deliberately independent of
/// speed - that is what the affinity triple does to a quadratic curve, and it is why
/// a pump on a steep system curve loses flow faster than it loses head.
///
/// The duty at a given speed and GVF, without moving the rotor state - the same
/// arithmetic one step uses, exposed so a checker (and the steady-limit test) can
/// read the machine at an arbitrary point.
MultiphasePumpTransientReading multiphasePumpTransientDuty(
    const MultiphasePumpTransient& dev, double w, double gvf, double tauDrive);

} // namespace cf
