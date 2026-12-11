#include "cf/1d/MultiphasePumpTransient.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "cf/common/Error.h"

namespace cf
{

namespace
{

const double kGravity = 9.80665;

bool isMap(const char* law) { return std::strcmp(law, "map") == 0; }

/// The driver's torque at a time: linear soft-start up to rampTime, cut to zero
/// from tripTime onward. A ramp of 0 means the full torque is on from the first
/// step; a negative trip time means the driver never trips.
double driveTorqueAt(const MultiphasePumpTransient& dev, double t, double w)
{
    if (dev.tripTime >= 0.0 && t >= dev.tripTime) return 0.0;
    double tau = dev.driveTorque;
    if (dev.rampTime > 0.0)
        tau = t >= dev.rampTime ? dev.driveTorque
                                : (t <= 0.0 ? 0.0 : dev.driveTorque * (t / dev.rampTime));
    if (dev.drivePower > 0.0)
        tau = std::min(tau, dev.drivePower / std::max(w, dev.speedFloor));
    return tau;
}

struct Duty
{
    double q = 0;
    double dp = 0;
    double shaft = 0;
    double hydraulic = 0;
    double tau = 0;        // resisting torque at the conversion speed
    double head = 0;
    double rho = 0;
    double resid = 0;
    bool locked = false;
};

/// Whether the latch says the machine is gas-locked at this instant, given the
/// state it was in. Trips at lockGvf, releases only at unlockGvf: the machine has
/// to be cleared, not merely relieved.
bool latchAt(const MultiphasePumpTransient& dev, double gvf, bool wasLocked)
{
    if (dev.lockGvf <= 0.0) return false;      // latch unarmed
    if (wasLocked) return !(gvf <= dev.unlockGvf);
    return gvf >= dev.lockGvf;
}

Duty dutyAt(const MultiphasePumpTransient& dev, double w, double gvf,
            bool locked)
{
    Duty d;
    const double we = std::max(w, dev.speedFloor);
    d.rho = dev.liquidDensity * (1.0 - gvf) + dev.gasDensity * gvf;
    if (d.rho <= 0.0)
        cfFatal("multiphasePumpTransient: the mixture density priced from the "
                "declared liquid/gas densities and suction GVF must be positive");
    if (locked)
    {
        // No head, no net transport, no hydraulic power - and the shaft keeps
        // burning the declared locked torque (5.281's own header words).
        d.locked = true;
        d.shaft = dev.lockedTorque * we;
        d.tau = dev.lockedTorque;
        return d;
    }
    if (isMap(dev.law))
    {
        MultiphasePumpMap m = dev.map;
        m.operatingGvf = gvf;
        m.operatingFn = we;
        const MultiphasePumpMapSolution s = multiphasePumpMapSolve(m);
        d.q = s.flow;
        d.dp = s.pressureRise;
        d.shaft = s.shaftPower;
        d.hydraulic = s.hydraulicPower;
        d.head = d.dp / (d.rho * kGravity);
        d.tau = d.shaft / we;
        // the map's own boundary (interpolated head collapsed to zero) latches the
        // machine exactly as the declared threshold does
        if (s.gasLocked) { d.locked = true; d.q = 0.0; }
        return d;
    }

    // affinity arm: quadratic rated curve mapped by the affinity triple, sitting on
    // a static + resistance system curve, solved analytically
    const double r = we / dev.ratedSpeed;
    const double a = d.rho * kGravity * r * r * dev.shutoffHead;
    const double b = d.rho * kGravity
                   * (dev.shutoffHead - dev.bepHead) / (dev.bepFlow * dev.bepFlow);
    if (a > dev.staticDp)
    {
        d.q = std::sqrt((a - dev.staticDp) / (dev.resistance + b));
        d.dp = a - b * d.q * d.q;
        d.hydraulic = d.dp * d.q;
        d.shaft = d.hydraulic / dev.bepEfficiency;
        d.head = d.dp / (d.rho * kGravity);
        d.resid = d.dp - (dev.staticDp + dev.resistance * d.q * std::fabs(d.q));
    }
    else if (!dev.checkValve)
    {
        // the machine is not pumping: it is a bare restriction and the static head
        // of the system drives fluid back through it
        const double rr = dev.resistance + dev.reverseResistance;
        d.q = -(rr > 0.0 ? std::sqrt(dev.staticDp / rr) : 0.0);
        d.dp = dev.staticDp + dev.resistance * d.q * std::fabs(d.q);
        d.hydraulic = d.dp * d.q;              // negative: the line drives the wheel
        d.shaft = std::fabs(d.hydraulic) / dev.bepEfficiency;
        d.head = d.dp / (d.rho * kGravity);
        d.resid = d.dp - (dev.staticDp + dev.resistance * d.q * std::fabs(d.q));
    }
    d.tau = d.shaft / we;
    return d;
}

} // namespace

double multiphasePumpTransientGvf(const MultiphasePumpTransient& dev, double t)
{
    const std::size_t n = dev.scheduleTime.size();
    if (n == 0) return 0.0;
    if (t <= dev.scheduleTime.front()) return dev.scheduleGvf.front();
    if (t >= dev.scheduleTime.back()) return dev.scheduleGvf.back();
    std::size_t lo = 0;
    while (lo + 2 < n && dev.scheduleTime[lo + 1] <= t) ++lo;
    const double span = dev.scheduleTime[lo + 1] - dev.scheduleTime[lo];
    const double f = span > 0.0 ? (t - dev.scheduleTime[lo]) / span : 0.0;
    return dev.scheduleGvf[lo] + f * (dev.scheduleGvf[lo + 1] - dev.scheduleGvf[lo]);
}

MultiphasePumpTransientReading
multiphasePumpTransientDuty(const MultiphasePumpTransient& dev, double w,
                            double gvf, double tauDrive)
{
    MultiphasePumpTransientReading r;
    const bool locked = latchAt(dev, gvf, dev.gasLocked);
    const Duty d = dutyAt(dev, w, gvf, locked);
    r.speed = w;
    r.gvf = gvf;
    r.flow = d.q;
    r.pressureRise = d.dp;
    r.shaftPower = d.shaft;
    r.hydraulicPower = d.hydraulic;
    r.efficiency = d.shaft > 0.0 ? d.hydraulic / d.shaft : 0.0;
    r.head = d.head;
    r.mixtureDensity = d.rho;
    r.curveResidual = d.resid;
    r.torqueDrive = tauDrive;
    r.torqueLoad = d.tau;
    const double idle = dev.idleTorque * (w > 0.0 ? 1.0 : (w < 0.0 ? -1.0 : 0.0));
    r.torqueNet = tauDrive - d.tau - idle;
    r.gasLocked = d.locked;
    return r;
}

MultiphasePumpTransientReading
multiphasePumpTransientStep(MultiphasePumpTransient& dev, double t, double dt)
{
    if (!(dt > 0.0))
        cfFatal("multiphasePumpTransient: the step is positive");
    if (!(dev.inertia > 0.0))
        cfFatal("multiphasePumpTransient: the rotor inertia must be positive - "
                "without a rotor there is nothing transient to integrate");
    if (dev.speedFloor <= 0.0)
        cfFatal("multiphasePumpTransient: speedFloor must be positive: the resisting "
                "torque is a power conversion and is not priced at zero speed");

    if (isMap(dev.law))
    {
        if (dev.map.fnGrid.size() < 2 || dev.map.gvfGrid.size() < 2)
            cfFatal("multiphasePumpTransient: law map needs the 5.281 tables with at "
                    "least two points per axis");
        if (!(dev.map.fnGrid.front() > 0.0))
            cfFatal("multiphasePumpTransient: law map tabulates torque as power over "
                    "speed, so its FN grid must start above zero (rad/s here)");
        for (double f : dev.map.fnGrid)
            if (f < dev.speedFloor)
                cfFatal("multiphasePumpTransient: speedFloor must not exceed the "
                        "lowest tabulated shaft speed - the torque below it could not "
                        "be priced from the tables");
    }
    else if (std::strcmp(dev.law, "affinity") == 0)
    {
        if (!(dev.ratedSpeed > 0.0) || !(dev.bepFlow > 0.0))
            cfFatal("multiphasePumpTransient: law affinity needs a positive rated "
                    "speed and BEP flow");
        if (!(dev.bepHead > 0.0) || !(dev.shutoffHead >= dev.bepHead))
            cfFatal("multiphasePumpTransient: law affinity needs 0 < bepHead <= "
                    "shutoffHead");
        if (!(dev.bepEfficiency > 0.0) || !(dev.bepEfficiency <= 1.0))
            cfFatal("multiphasePumpTransient: law affinity prices shaft power off the "
                    "BEP efficiency, which must be in (0,1]");
        if (!(dev.liquidDensity > 0.0) || !(dev.gasDensity > 0.0))
            cfFatal("multiphasePumpTransient: law affinity prices the head on the "
                    "mixture density, so both phase densities are required");
    }
    else
    {
        cfFatal(std::string("multiphasePumpTransient: unknown law '") + dev.law
                + "' (map or affinity)");
    }
    if (dev.resistance < 0.0 || dev.reverseResistance < 0.0 || dev.staticDp < 0.0)
        cfFatal("multiphasePumpTransient: staticDp, resistance and reverseResistance "
                "are non-negative");
    if (dev.idleTorque < 0.0 || dev.lockedTorque < 0.0 || dev.driveTorque < 0.0
        || dev.rampTime < 0.0 || dev.drivePower < 0.0 || dev.speed < 0.0)
        cfFatal("multiphasePumpTransient: drive torque, ramp, idle torque and locked "
                "torque are non-negative");
    if (dev.scheduleTime.size() != dev.scheduleGvf.size())
        cfFatal("multiphasePumpTransient: the suction schedule needs one gas fraction "
                "per declared time");
    for (std::size_t i = 0; i < dev.scheduleTime.size(); ++i)
    {
        if (!(dev.scheduleGvf[i] >= 0.0) || !(dev.scheduleGvf[i] <= 1.0))
            cfFatal("multiphasePumpTransient: the schedule's gas volume fraction is a "
                    "volume fraction in [0,1]");
        if (i && !(dev.scheduleTime[i] > dev.scheduleTime[i - 1]))
            cfFatal("multiphasePumpTransient: the schedule times must be strictly "
                    "ascending");
    }
    if (dev.lockGvf > 0.0)
    {
        if (!(dev.unlockGvf >= 0.0) || !(dev.unlockGvf < dev.lockGvf))
            cfFatal("multiphasePumpTransient: the gas-lock latch releases BELOW where "
                    "it trips - unlockGvf must be in [0, lockGvf), because a pump that "
                    "lost its prime has to be cleared, not merely relieved");
        if (!(dev.lockGvf <= 1.0))
            cfFatal("multiphasePumpTransient: lockGvf is a volume fraction in (0,1]");
    }
    else if (dev.unlockGvf != 0.0)
    {
        cfFatal("multiphasePumpTransient: unlockGvf needs a lockGvf to hang on - with "
                "lockGvf 0 the latch is unarmed");
    }

    // ---- rotor: classical RK4 on I dw/dt = tauDrive - tauLoad(w,gvf) - tauIdle
    const double w0 = dev.speed;
    auto accel = [&](double w, double tt)
    {
        const double tau = driveTorqueAt(dev, tt, w);
        const double gvf = multiphasePumpTransientGvf(dev, tt);
        const Duty d = dutyAt(dev, w, gvf, latchAt(dev, gvf, dev.gasLocked));
        const double idle = dev.idleTorque
                          * (w > 0.0 ? 1.0 : (w < 0.0 ? -1.0 : 0.0));
        return (tau - d.tau - idle) / dev.inertia;
    };
    const double k1 = accel(w0, t);
    const double k2 = accel(w0 + 0.5 * dt * k1, t + 0.5 * dt);
    const double k3 = accel(w0 + 0.5 * dt * k2, t + 0.5 * dt);
    const double k4 = accel(w0 + dt * k3, t + dt);
    double w = w0 + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    if (w < 0.0) w = 0.0;        // a stopped rotor does not run backwards on its own
    const double t1 = t + dt;

    // ---- the latch commits once per step, on the end-of-step gas fraction
    const double gvf = multiphasePumpTransientGvf(dev, t1);
    const bool was = dev.gasLocked;
    const bool now = latchAt(dev, gvf, was);
    if (now && !was) ++dev.trips;
    if (!now && was) ++dev.releases;
    dev.gasLocked = now;
    if (isMap(dev.law)
        && (w < dev.map.fnGrid.front() || w > dev.map.fnGrid.back()))
        ++dev.clampedSpeed;
    dev.speed = w;

    MultiphasePumpTransientReading r =
        multiphasePumpTransientDuty(dev, w, gvf, driveTorqueAt(dev, t1, w));
    r.time = t1;
    r.driveCut = dev.tripTime >= 0.0 && t1 >= dev.tripTime;
    return r;
}

} // namespace cf
