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
    // 5.505 advanced arms
    double gvfp = 0;
    double b = 0;
    double cq = 1;
    double ch = 1;
    double ce = 1;
};

/// The GVF the stages and the gas-lock latch see after the separator.
double pumpGvfOf(const MultiphasePumpTransient& dev, double gvf)
{
    if (dev.gasSeparatorEfficiency > 0.0)
    {
        const double denom = 1.0 - dev.gasSeparatorEfficiency * gvf;
        if (!(denom > 0.0))
            cfFatal("multiphasePumpTransient: the gas separator leaves no "
                    "liquid at GVF=1");
        return (1.0 - dev.gasSeparatorEfficiency) * gvf / denom;
    }
    return gvf;
}

struct Viscosity
{
    double b = 0;
    double cq = 1;
    double ce = 1;
    bool active = false;
};

/// ANSI/HI 9.6.7-2010 on the declared affinity curve; B > 40 is refused.
Viscosity viscosityOf(const MultiphasePumpTransient& dev)
{
    Viscosity v;
    if (!(dev.viscosityCSt > 0.0)) return v;
    constexpr double kPi = 3.14159265358979323846;
    const double qM3h = dev.bepFlow * 3600.0;
    const double nRpm = dev.ratedSpeed * 60.0 / (2.0 * kPi);
    const double b = 16.5 * std::sqrt(dev.viscosityCSt)
                   * std::pow(dev.bepHead, 0.0625)
                   / (std::pow(qM3h, 0.375) * std::pow(nRpm, 0.25));
    if (!(b <= 40.0))
        cfFatal("multiphasePumpTransient: the ANSI/HI 9.6.7 viscosity "
                "parameter B exceeds 40: the empirical correction does not "
                "apply");
    v.b = b;
    if (b > 1.0)
    {
        v.active = true;
        v.cq = std::pow(2.71, -0.165 * std::pow(std::log10(b), 3.15));
        v.ce = std::pow(b, -0.0547 * std::pow(b, 0.69));
    }
    return v;
}

struct ThermalSnapshot
{
    double pin = 0;
    double current = 0;
    double cableLoss = 0;
    double motorLoss = 0;
};

/// Instantaneous electrical/thermal quantities at the current conductor and
/// motor temperatures.
ThermalSnapshot thermalSnapshot(const MultiphasePumpTransient& dev,
                                double pShaft, double tc, double tm)
{
    ThermalSnapshot s;
    s.pin = pShaft / dev.motorEfficiency;
    s.current = s.pin
        / (std::sqrt(3.0) * dev.motorVoltage * dev.powerFactor);
    const double r20 = dev.cableResistancePerKm * dev.cableLength / 1000.0;
    s.cableLoss = 3.0 * s.current * s.current * r20
                * (1.0 + 0.00393 * (tc - 293.15));
    s.motorLoss = s.pin - pShaft;
    (void)tm;
    return s;
}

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
    d.gvfp = gvf;
    d.rho = dev.liquidDensity * (1.0 - gvf) + dev.gasDensity * gvf;
    if (d.rho <= 0.0)
        cfFatal("multiphasePumpTransient: the mixture density priced from the "
                "declared liquid/gas densities and suction GVF must be positive");
    const Viscosity vv = viscosityOf(dev);
    d.b = vv.b;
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
    if (vv.active)
    {
        // 5.505 viscosity correction: the pump curve is
        //   dp(q_sys) = rho g r^2 H_w(q_sys/C_Q) C_H(q_sys/C_Q)
        // (monotone falling) against staticDp + R q_sys|q_sys| (rising), so
        // one bisection gives the duty.
        const double cq = vv.cq;
        const double rq = r * dev.bepFlow;
        auto pumpDp = [&](double y)
        {
            const double x = y / (cq * rq);
            const double hw = r * r
                * (dev.shutoffHead
                   - (dev.shutoffHead - dev.bepHead) * x * x);
            const double ch = 1.0 - (1.0 - cq) * std::pow(x, 0.75);
            return d.rho * kGravity * hw * ch;
        };
        auto sysDp = [&](double y)
        {
            return dev.staticDp + dev.resistance * y * std::fabs(y);
        };
        if (a > dev.staticDp)
        {
            double lo = 0.0;
            double hi = std::max(cq * rq, 1e-12);
            int guard = 0;
            while (pumpDp(hi) > sysDp(hi) && guard++ < 200) hi *= 2.0;
            if (pumpDp(hi) > sysDp(hi))
                cfFatal("multiphasePumpTransient: could not bracket the viscous "
                        "affinity duty on the declared system curve");
            for (int it = 0; it < 100; ++it)
            {
                const double mid = 0.5 * (lo + hi);
                if (pumpDp(mid) > sysDp(mid)) lo = mid;
                else hi = mid;
            }
            const double y = 0.5 * (lo + hi);
            const double x = y / (cq * rq);
            d.q = y;
            d.dp = pumpDp(y);
            d.hydraulic = d.dp * d.q;
            d.shaft = d.hydraulic / (vv.ce * dev.bepEfficiency);
            d.head = d.dp / (d.rho * kGravity);
            d.resid = d.dp - sysDp(y);
            d.cq = cq;
            d.ch = 1.0 - (1.0 - cq) * std::pow(x, 0.75);
            d.ce = vv.ce;
        }
        else if (!dev.checkValve)
        {
            // reverse-flow restriction branch is not derated
            const double rr = dev.resistance + dev.reverseResistance;
            d.q = -(rr > 0.0 ? std::sqrt(dev.staticDp / rr) : 0.0);
            d.dp = dev.staticDp + dev.resistance * d.q * std::fabs(d.q);
            d.hydraulic = d.dp * d.q;
            d.shaft = std::fabs(d.hydraulic) / dev.bepEfficiency;
            d.head = d.dp / (d.rho * kGravity);
            d.resid = d.dp - (dev.staticDp + dev.resistance * d.q * std::fabs(d.q));
        }
        d.tau = d.shaft / we;
        return d;
    }
    d.cq = 1.0;
    d.ch = 1.0;
    d.ce = 1.0;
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
    const double gvfp = pumpGvfOf(dev, gvf);
    const bool locked = latchAt(dev, gvfp, dev.gasLocked);
    const Duty d = dutyAt(dev, w, gvfp, locked);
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
    r.pumpGvf = gvfp;
    r.viscosityParameter = d.b;
    r.flowCorrection = d.cq;
    r.headCorrection = d.ch;
    r.efficiencyCorrection = d.ce;
    if (dev.hasThermal)
    {
        const ThermalSnapshot ts = thermalSnapshot(
            dev, d.shaft, dev.cableTemperature, dev.motorTemperature);
        r.motorInputPower = ts.pin;
        r.lineCurrent = ts.current;
        r.cableLoss = ts.cableLoss;
        r.cableTemperature = dev.cableTemperature;
        r.motorLoss = ts.motorLoss;
        r.motorTemperature = dev.motorTemperature;
    }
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

    // ---- 5.505 advanced ESP arms (law affinity only, opt-in)
    if (!(dev.gasSeparatorEfficiency >= 0.0)
        || !(dev.gasSeparatorEfficiency <= 1.0))
        cfFatal("multiphasePumpTransient: the gas separator efficiency is in "
                "[0,1]");
    if (!(dev.viscosityCSt >= 0.0))
        cfFatal("multiphasePumpTransient: the viscosity is non-negative (cSt)");
    const bool isAffinity = std::strcmp(dev.law, "affinity") == 0;
    const bool advanced = dev.gasSeparatorEfficiency > 0.0
                       || dev.viscosityCSt > 0.0 || dev.hasThermal;
    if (advanced && !isAffinity)
        cfFatal("multiphasePumpTransient: the 5.505 advanced ESP arms require "
                "law affinity");
    if (dev.viscosityCSt > 0.0)
        (void)viscosityOf(dev); // refuses B > 40
    if (dev.hasThermal)
    {
        if (!(dev.motorEfficiency > 0.0) || !(dev.motorEfficiency <= 1.0))
            cfFatal("multiphasePumpTransient: the motor efficiency is in (0,1]");
        if (!(dev.motorVoltage > 0.0))
            cfFatal("multiphasePumpTransient: the motor voltage is positive (V)");
        if (!(dev.powerFactor > 0.0) || !(dev.powerFactor <= 1.0))
            cfFatal("multiphasePumpTransient: the power factor is in (0,1]");
        if (!(dev.cableLength >= 0.0))
            cfFatal("multiphasePumpTransient: the cable length is non-negative (m)");
        if (!(dev.cableResistancePerKm >= 0.0))
            cfFatal("multiphasePumpTransient: the cable resistance is "
                    "non-negative (ohm/km)");
        if (!(dev.cableThermalResistance > 0.0))
            cfFatal("multiphasePumpTransient: the cable thermal resistance is "
                    "positive (K/W)");
        if (!(dev.motorThermalResistance > 0.0))
            cfFatal("multiphasePumpTransient: the motor thermal resistance is "
                    "positive (K/W)");
        if (!(dev.cableHeatCapacity > 0.0))
            cfFatal("multiphasePumpTransient: the cable heat capacity is "
                    "positive (J/K)");
        if (!(dev.motorHeatCapacity > 0.0))
            cfFatal("multiphasePumpTransient: the motor heat capacity is "
                    "positive (J/K)");
        if (!(dev.wellTemperature > 0.0))
            cfFatal("multiphasePumpTransient: the well temperature is positive (K)");
        if (!(dev.cableTemperature > 0.0) || !(dev.motorTemperature > 0.0))
            cfFatal("multiphasePumpTransient: the initial cable and motor "
                    "temperatures are positive (K)");
        if (!(dev.cableTemperatureLimit > dev.wellTemperature))
            cfFatal("multiphasePumpTransient: the cable temperature limit sits "
                    "above the well temperature (K)");
        if (!(dev.motorTemperatureLimit > dev.wellTemperature))
            cfFatal("multiphasePumpTransient: the motor temperature limit sits "
                    "above the well temperature (K)");
    }

    // ---- rotor: classical RK4 on I dw/dt = tauDrive - tauLoad(w,gvf) - tauIdle
    const double w0 = dev.speed;
    double w = w0;
    if (!dev.hasThermal)
    {
        auto accel = [&](double ww, double tt)
        {
            const double tau = driveTorqueAt(dev, tt, ww);
            const double gvfP = pumpGvfOf(dev, multiphasePumpTransientGvf(dev, tt));
            const Duty d = dutyAt(dev, ww, gvfP,
                                  latchAt(dev, gvfP, dev.gasLocked));
            const double idle = dev.idleTorque
                              * (ww > 0.0 ? 1.0 : (ww < 0.0 ? -1.0 : 0.0));
            return (tau - d.tau - idle) / dev.inertia;
        };
        const double k1 = accel(w0, t);
        const double k2 = accel(w0 + 0.5 * dt * k1, t + 0.5 * dt);
        const double k3 = accel(w0 + 0.5 * dt * k2, t + 0.5 * dt);
        const double k4 = accel(w0 + dt * k3, t + dt);
        w = w0 + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        if (w < 0.0) w = 0.0;        // a stopped rotor does not run backwards on its own
    }
    else
    {
        // three-state classical RK4: rotor speed + conductor temperature +
        // motor temperature.
        const double tc0 = dev.cableTemperature;
        const double tm0 = dev.motorTemperature;
        auto deriv = [&](double ww, double tc, double tm, double tt,
                         double out[3])
        {
            const double tau = driveTorqueAt(dev, tt, ww);
            const double gvfP = pumpGvfOf(dev, multiphasePumpTransientGvf(dev, tt));
            const Duty d = dutyAt(dev, ww, gvfP,
                                  latchAt(dev, gvfP, dev.gasLocked));
            const double idle = dev.idleTorque
                              * (ww > 0.0 ? 1.0 : (ww < 0.0 ? -1.0 : 0.0));
            const ThermalSnapshot ts = thermalSnapshot(dev, d.shaft, tc, tm);
            out[0] = (tau - d.tau - idle) / dev.inertia;
            out[1] = (ts.cableLoss
                      - (tc - dev.wellTemperature) / dev.cableThermalResistance)
                     / dev.cableHeatCapacity;
            out[2] = (ts.motorLoss
                      - (tm - dev.wellTemperature) / dev.motorThermalResistance)
                     / dev.motorHeatCapacity;
        };
        double k1[3], k2[3], k3[3], k4[3];
        deriv(w0, tc0, tm0, t, k1);
        deriv(w0 + 0.5 * dt * k1[0], tc0 + 0.5 * dt * k1[1],
              tm0 + 0.5 * dt * k1[2], t + 0.5 * dt, k2);
        deriv(w0 + 0.5 * dt * k2[0], tc0 + 0.5 * dt * k2[1],
              tm0 + 0.5 * dt * k2[2], t + 0.5 * dt, k3);
        deriv(w0 + dt * k3[0], tc0 + dt * k3[1], tm0 + dt * k3[2], t + dt, k4);
        w = w0 + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
        const double tc = tc0
            + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
        const double tm = tm0
            + (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]);
        if (w < 0.0) w = 0.0;
        dev.cableTemperature = tc;
        dev.motorTemperature = tm;
    }
    const double t1 = t + dt;

    // ---- the latch commits once per step, on the end-of-step gas fraction
    const double gvf = multiphasePumpTransientGvf(dev, t1);
    const double gvfp = pumpGvfOf(dev, gvf);
    const bool was = dev.gasLocked;
    const bool now = latchAt(dev, gvfp, was);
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
