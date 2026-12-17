#!/usr/bin/env python3
"""5.505: independent verification of the advanced ESP transient arms.

Rides on the 5.457 transient multiphase pump (law affinity) with three opt-in
layers:

  gas separator  GVF_p = (1 - eps) GVF / (1 - eps GVF); the stages and the
                 gas-lock latch see GVF_p
  viscosity      ANSI/HI 9.6.7-2010: B = 16.5 nu^0.5 H_bep^0.0625 /
                 (Q_bep_m3h^0.375 N_rpm^0.25), C_Q = 2.71^(-0.165 (log10 B)^3.15),
                 C_eta = B^(-0.0547 B^0.69), C_H(x) = 1 - (1 - C_Q) x^0.75,
                 x = q_w / (r Q_bep). The duty q_sys solves
                   rho g r^2 H_w(q_sys/C_Q) C_H(q_sys/C_Q)
                     = staticDp + R q_sys |q_sys|
                 by the same 100-step bisection; the reverse restriction branch
                 is not derated.
  thermal        P_in = P_shaft/eta_m, I = P_in/(sqrt(3) U pf),
                 R20 = r_per_km L/1000,
                 P_cu(Tc) = 3 I^2 R20 (1 + alpha (Tc - 293.15)),
                 C_c dTc/dt = P_cu - (Tc - T_w)/R_th,c,
                 C_m dTm/dt = (P_in - P_shaft) - (Tm - T_w)/R_th,m,
                 integrated in the same three-state classical RK4 as the rotor.

The checker re-integrates every arm in Python from the deck declarations and
compares every reported frame against the executable's output, pins the
separator preventing the gas-lock trip, the viscosity derating direction, the
thermal energy identities and the OVER flag, and refuses each malformed
declaration loudly.

usage: check_esp_transient.py <pointElementsExe> <case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
G = 9.80665
ALPHA = 0.00393
TREF = 293.15

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def close(a, b, rel=1e-9, atol=1e-12):
    return abs(a - b) <= rel * max(abs(a), abs(b)) + atol


def lists(block, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", block, re.S)
    if not m:
        return []
    return [float(x) for x in m.group(1).replace("\n", " ").split()]


def num(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+(-?[\d.eE+-]+)\s*;", block)
    if not m:
        if default is None:
            raise KeyError(key)
        return default
    return float(m.group(1))


def word(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+([A-Za-z_]+)\s*;", block)
    if not m:
        if default is None:
            raise KeyError(key)
        return default
    return m.group(1)


RAW = re.sub(r"//[^\n]*", "", open(CASE).read())


def block(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", text)
    if not m:
        return None
    start = text.index("{", m.start())
    depth = 0
    for j in range(start, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:j]
    raise SystemExit("case: unbalanced block")


def top_names(text):
    names = []
    depth = 0
    for m in re.finditer(r"[{}]|([A-Za-z_][A-Za-z0-9_]*)\s*\{", text):
        tok = m.group(0)
        if tok == "{":
            depth += 1
        elif tok == "}":
            depth -= 1
        else:
            if depth == 0:
                names.append(m.group(1))
            depth += 1
    return names


TB = block(RAW, "time")
DT = num(TB, "dt")
END = num(TB, "endTime")
REPORT = int(num(TB, "reportEvery", 1.0))
STEPS = int(round(END / DT))

PB = block(RAW, "transientPumps")
ARMS = {}
for name in top_names(PB):
    b = block(PB, name)
    a = dict(
        name=name, law=word(b, "law", "map"), speed=num(b, "speed"),
        inertia=num(b, "inertia"), driveTorque=num(b, "driveTorque"),
        drivePower=num(b, "drivePower", 0.0),
        rampTime=num(b, "rampTime", 0.0),
        tripTime=num(b, "tripTime", -1.0),
        idle=num(b, "idleTorque", 0.0),
        lockedTorque=num(b, "lockedTorque", 0.0),
        speedFloor=num(b, "speedFloor"),
        lockGvf=num(b, "lockGvf", 0.0),
        unlockGvf=num(b, "unlockGvf", 0.0),
        st=lists(b, "scheduleTime"), sv=lists(b, "scheduleGvf"),
        rhoL=num(b, "liquidDensity"), rhoG=num(b, "gasDensity"),
        ratedSpeed=num(b, "ratedSpeed", 0.0),
        bepFlow=num(b, "bepFlow", 0.0),
        bepHead=num(b, "bepHead", 0.0),
        shutoff=num(b, "shutoffHead", 0.0),
        eta=num(b, "bepEfficiency", 0.0),
        staticDp=num(b, "staticDp", 0.0),
        resistance=num(b, "resistance", 0.0),
        revRes=num(b, "reverseResistance", 0.0),
        checkValve=word(b, "checkValve", "true") != "false",
        eps=num(b, "gasSeparatorEfficiency", 0.0),
        nu=num(b, "viscosityCSt", 0.0),
    )
    tkeys = ["motorEfficiency", "motorVoltage", "powerFactor",
             "cableLength", "cableResistancePerKm",
             "cableThermalResistance", "cableTemperatureLimit",
             "motorThermalResistance", "motorTemperatureLimit",
             "wellTemperature", "cableHeatCapacity", "motorHeatCapacity",
             "initialCableTemperature", "initialMotorTemperature"]
    a["thermal"] = any(re.search(r"\b" + k + r"\b", b) for k in tkeys)
    if a["thermal"]:
        for k in ["motorEfficiency", "motorVoltage", "powerFactor",
                  "cableLength", "cableResistancePerKm",
                  "cableThermalResistance", "cableTemperatureLimit",
                  "motorThermalResistance", "motorTemperatureLimit",
                  "wellTemperature", "cableHeatCapacity",
                  "motorHeatCapacity"]:
            a[k] = num(b, k)
        a["tc0"] = num(b, "initialCableTemperature", a["wellTemperature"])
        a["tm0"] = num(b, "initialMotorTemperature", a["wellTemperature"])
    ARMS[name] = a

rc = subprocess.run([EXE, CASE], capture_output=True, text=True)
check("case ran", rc.returncode == 0, rc.stderr[-200:] if rc.returncode else "")
if rc.returncode != 0:
    raise SystemExit(1)


def parse_line(line, prefix):
    m = re.match(r"^\[chflow\] " + prefix + r" (\S+) (.*)$", line)
    if not m:
        return None, None
    tok = m.group(2).split()
    d = {}
    i = 0
    while i < len(tok):
        if tok[i] in ("OK", "OVER"):
            d["flag"] = tok[i]
            i += 1
            continue
        if i + 1 < len(tok):
            try:
                d[tok[i]] = float(tok[i + 1])
            except ValueError:
                d[tok[i]] = tok[i + 1]
            i += 2
        else:
            d[tok[i]] = tok[i]
            i += 1
    return m.group(1), d


FRAMES = {}
ESP = {}
TH = {}
SUM = {}
for line in rc.stdout.splitlines():
    m = re.match(r"^\[chflow\] tpump (\S+) summary trips (\d+) releases (\d+) "
                 r"clamped (\d+) w (\S+)$", line)
    if m:
        SUM[m.group(1)] = (int(m.group(2)), int(m.group(3)),
                           int(m.group(4)), float(m.group(5)))
        continue
    for prefix, bucket in (("tpump", FRAMES), ("tpumpESP", ESP),
                           ("tpumpThermal", TH)):
        name, d = parse_line(line, prefix)
        if name:
            bucket.setdefault(name, []).append(d)

for name, a in ARMS.items():
    check(f"{name} tpump frames printed", name in FRAMES)
    check(f"{name} summary printed", name in SUM)
    check(f"{name} tpumpESP only when eps/nu declared",
          (name in ESP) == (a["eps"] > 0.0 or a["nu"] > 0.0))
    check(f"{name} tpumpThermal only when thermal declared",
          (name in TH) == a["thermal"])


def gvf_at(a, t):
    st, sv = a["st"], a["sv"]
    if not st:
        return 0.0
    if t <= st[0]:
        return sv[0]
    if t >= st[-1]:
        return sv[-1]
    for i in range(len(st) - 1):
        if st[i] <= t < st[i + 1]:
            f = (t - st[i]) / (st[i + 1] - st[i])
            return sv[i] + f * (sv[i + 1] - sv[i])
    return sv[-1]


def pump_gvf(a, gv):
    if a["eps"] > 0.0:
        return (1.0 - a["eps"]) * gv / (1.0 - a["eps"] * gv)
    return gv


def visc_of(a):
    if a["nu"] <= 0.0:
        return 0.0, 1.0, 1.0, False
    qM3h = a["bepFlow"] * 3600.0
    nRpm = a["ratedSpeed"] * 60.0 / (2.0 * math.pi)
    b = (16.5 * math.sqrt(a["nu"]) * a["bepHead"] ** 0.0625
         / (qM3h ** 0.375 * nRpm ** 0.25))
    if b > 1.0:
        cq = 2.71 ** (-0.165 * math.log10(b) ** 3.15)
        ce = b ** (-0.0547 * b ** 0.69)
        return b, cq, ce, True
    return b, 1.0, 1.0, False


def duty(a, w, gv, locked):
    we = max(w, a["speedFloor"])
    rho = a["rhoL"] * (1.0 - gv) + a["rhoG"] * gv
    bB, cq, ce, active = visc_of(a)
    if locked:
        return dict(q=0.0, dp=0.0, shaft=a["lockedTorque"] * we,
                    tau=a["lockedTorque"], head=0.0, rho=rho, resid=0.0,
                    cq=1.0, ch=1.0, ce=1.0, hyd=0.0)
    r = we / a["ratedSpeed"]
    A = rho * G * r * r * a["shutoff"]
    out = dict(q=0.0, dp=0.0, shaft=0.0, tau=0.0, head=0.0, rho=rho,
               resid=0.0, cq=1.0, ch=1.0, ce=1.0, hyd=0.0, b=bB)
    if active:
        rq = r * a["bepFlow"]

        def pump_dp(y):
            x = y / (cq * rq)
            hw = r * r * (a["shutoff"]
                          - (a["shutoff"] - a["bepHead"]) * x * x)
            ch = 1.0 - (1.0 - cq) * x ** 0.75
            return rho * G * hw * ch

        def sys_dp(y):
            return a["staticDp"] + a["resistance"] * y * abs(y)

        if A > a["staticDp"]:
            lo, hi = 0.0, max(cq * rq, 1e-12)
            guard = 0
            while pump_dp(hi) > sys_dp(hi) and guard < 200:
                hi *= 2.0
                guard += 1
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                if pump_dp(mid) > sys_dp(mid):
                    lo = mid
                else:
                    hi = mid
            y = 0.5 * (lo + hi)
            x = y / (cq * rq)
            out.update(q=y, dp=pump_dp(y), head=pump_dp(y) / (rho * G),
                       resid=pump_dp(y) - sys_dp(y), cq=cq,
                       ch=1.0 - (1.0 - cq) * x ** 0.75, ce=ce)
            out["hyd"] = out["dp"] * out["q"]
            out["shaft"] = out["hyd"] / (ce * a["eta"])
            out["tau"] = out["shaft"] / we
            return out
        if not a["checkValve"]:
            rr = a["resistance"] + a["revRes"]
            q = -math.sqrt(a["staticDp"] / rr) if rr > 0.0 else 0.0
            dp = a["staticDp"] + a["resistance"] * q * abs(q)
            hyd = dp * q
            out.update(q=q, dp=dp, head=dp / (rho * G),
                       resid=dp - (a["staticDp"]
                                   + a["resistance"] * q * abs(q)))
            out["hyd"] = hyd
            out["shaft"] = abs(hyd) / a["eta"]
            out["tau"] = out["shaft"] / we
            return out
        return out
    bcoef = rho * G * (a["shutoff"] - a["bepHead"]) / (a["bepFlow"] ** 2)
    if A > a["staticDp"]:
        q = math.sqrt((A - a["staticDp"]) / (a["resistance"] + bcoef))
        dp = A - bcoef * q * q
        out.update(q=q, dp=dp, head=dp / (rho * G),
                   resid=dp - (a["staticDp"] + a["resistance"] * q * abs(q)))
        out["hyd"] = dp * q
        out["shaft"] = out["hyd"] / a["eta"]
        out["tau"] = out["shaft"] / we
    elif not a["checkValve"]:
        rr = a["resistance"] + a["revRes"]
        q = -math.sqrt(a["staticDp"] / rr) if rr > 0.0 else 0.0
        dp = a["staticDp"] + a["resistance"] * q * abs(q)
        out.update(q=q, dp=dp, head=dp / (rho * G),
                   resid=dp - (a["staticDp"] + a["resistance"] * q * abs(q)))
        out["hyd"] = dp * q
        out["shaft"] = abs(out["hyd"]) / a["eta"]
        out["tau"] = out["shaft"] / we
    return out


def drive_at(a, tt, w):
    if a["tripTime"] >= 0.0 and tt >= a["tripTime"]:
        return 0.0
    tau = a["driveTorque"]
    if a["rampTime"] > 0.0:
        if tt <= 0.0:
            tau = 0.0
        elif tt < a["rampTime"]:
            tau = tau * tt / a["rampTime"]
    if a["drivePower"] > 0.0:
        tau = min(tau, a["drivePower"] / max(w, a["speedFloor"]))
    return tau


def latch(a, gv, was):
    if a["lockGvf"] <= 0.0:
        return False
    if was:
        return not (gv <= a["unlockGvf"])
    return gv >= a["lockGvf"]


def thermal_state(a, pshaft, tc, tm):
    pin = pshaft / a["motorEfficiency"]
    cur = pin / (math.sqrt(3.0) * a["motorVoltage"] * a["powerFactor"])
    r20 = a["cableResistancePerKm"] * a["cableLength"] / 1000.0
    pcu = 3.0 * cur * cur * r20 * (1.0 + ALPHA * (tc - TREF))
    pml = pin - pshaft
    return pin, cur, pcu, pml


def simulate(a):
    w = a["speed"]
    locked = False
    trips = releases = 0
    tc = a.get("tc0", 0.0)
    tm = a.get("tm0", 0.0)
    frames = []
    for k in range(1, STEPS + 1):
        t = 0.0 if k == 1 else (k - 1) * DT
        if not a["thermal"]:
            def accel(ww, tt):
                gv = pump_gvf(a, gvf_at(a, tt))
                d = duty(a, ww, gv, latch(a, gv, locked))
                idle = a["idle"] * (1.0 if ww > 0 else (-1.0 if ww < 0 else 0.0))
                return (drive_at(a, tt, ww) - d["tau"] - idle) / a["inertia"]

            k1 = accel(w, t)
            k2 = accel(w + 0.5 * DT * k1, t + 0.5 * DT)
            k3 = accel(w + 0.5 * DT * k2, t + 0.5 * DT)
            k4 = accel(w + DT * k3, t + DT)
            w = w + (DT / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if w < 0.0:
                w = 0.0
        else:
            def deriv(ww, tcc, tmm, tt):
                gv = pump_gvf(a, gvf_at(a, tt))
                d = duty(a, ww, gv, latch(a, gv, locked))
                idle = a["idle"] * (1.0 if ww > 0 else (-1.0 if ww < 0 else 0.0))
                pin, cur, pcu, pml = thermal_state(a, d["shaft"], tcc, tmm)
                return ((drive_at(a, tt, ww) - d["tau"] - idle) / a["inertia"],
                        (pcu - (tcc - a["wellTemperature"])
                         / a["cableThermalResistance"]) / a["cableHeatCapacity"],
                        (pml - (tmm - a["wellTemperature"])
                         / a["motorThermalResistance"]) / a["motorHeatCapacity"])

            k1 = deriv(w, tc, tm, t)
            k2 = deriv(w + 0.5 * DT * k1[0], tc + 0.5 * DT * k1[1],
                       tm + 0.5 * DT * k1[2], t + 0.5 * DT)
            k3 = deriv(w + 0.5 * DT * k2[0], tc + 0.5 * DT * k2[1],
                       tm + 0.5 * DT * k2[2], t + 0.5 * DT)
            k4 = deriv(w + DT * k3[0], tc + DT * k3[1], tm + DT * k3[2], t + DT)
            w = w + (DT / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            tc = tc + (DT / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            tm = tm + (DT / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            if w < 0.0:
                w = 0.0
        t1 = t + DT
        gv = gvf_at(a, t1)
        gvp = pump_gvf(a, gv)
        was = locked
        locked = latch(a, gvp, was)
        if locked and not was:
            trips += 1
        if not locked and was:
            releases += 1
        if k % REPORT == 0 or k == STEPS:
            tau_d = drive_at(a, t1, w)
            d = duty(a, w, gvp, locked)
            idle = a["idle"] * (1.0 if w > 0 else (-1.0 if w < 0 else 0.0))
            f = dict(t=k * DT, w=w, q=d["q"], dp=d["dp"], pow=d["shaft"],
                     hyd=d["hyd"], eff=(d["hyd"] / d["shaft"]
                                        if d["shaft"] > 0 else 0.0),
                     gvf=gv, lock=1.0 if locked else 0.0,
                     taud=tau_d, taul=d["tau"],
                     taun=tau_d - d["tau"] - idle,
                     head=d["head"], rho=d["rho"], resid=d["resid"],
                     cut=1.0 if a["tripTime"] >= 0.0
                     and t1 >= a["tripTime"] else 0.0,
                     gvfp=gvp, b=d["b"] if "b" in d else visc_of(a)[0],
                     cq=d["cq"], ch=d["ch"], ce=d["ce"],
                     tc=tc, tm=tm)
            if a["thermal"]:
                pin, cur, pcu, pml = thermal_state(a, d["shaft"], tc, tm)
                f.update(pin=pin, il=cur, pcu=pcu, pml=pml)
            frames.append(f)
    return frames, trips, releases


for name, a in ARMS.items():
    frames, trips, releases = simulate(a)
    rep = FRAMES[name]
    check(f"{name} frame count", len(rep) == len(frames),
          f"{len(rep)} vs {len(frames)}")
    if len(rep) != len(frames):
        continue
    bad = 0
    for mine, got in zip(frames, rep):
        keys = [("t", 1e-12, 1e-12), ("w", 1e-8, 1e-9), ("q", 1e-9, 1e-12),
                ("dp", 1e-9, 1e-6), ("pow", 1e-8, 1e-6),
                ("hyd", 1e-8, 1e-6), ("eff", 1e-9, 1e-12),
                ("gvf", 1e-12, 1e-12), ("lock", 1e-12, 1e-12),
                ("taud", 1e-8, 1e-6), ("taul", 1e-8, 1e-6),
                ("taun", 1e-8, 1e-6), ("head", 1e-8, 1e-9),
                ("rho", 1e-9, 1e-9), ("resid", 1e-8, 1e-6),
                ("cut", 1e-12, 1e-12)]
        for k, tol, atol in keys:
            if k not in got or not close(got[k], mine[k], tol, atol):
                msg = (f"{name} frame t={mine['t']} {k}: got "
                       f"{got.get(k)} want {mine[k]}")
                fails.append(msg)
                print("DBG " + msg)
                bad += 1
                break
        if bad:
            break
    check(f"{name} trajectory re-integrated", bad == 0)
    s = SUM[name]
    check(f"{name} latch trips/releases", s[0] == trips and s[1] == releases,
          f"kernel {s[0]}/{s[1]} python {trips}/{releases}")
    check(f"{name} summary speed", close(s[3], rep[-1]["w"] if rep else 0.0, 1e-9))
    if name in ESP:
        er = ESP[name]
        check(f"{name} tpumpESP frame count", len(er) == len(rep))
        bad = 0
        for mine, got in zip(frames, er):
            for k, tol, atol in (("t", 1e-12, 1e-12), ("gvf", 1e-12, 1e-12),
                                 ("gvfp", 1e-12, 1e-12), ("b", 1e-8, 1e-8),
                                 ("cq", 1e-8, 1e-10), ("ch", 1e-8, 1e-10),
                                 ("ce", 1e-8, 1e-10)):
                if not close(got.get(k, -1), mine[k], tol, atol):
                    msg = (f"{name} ESP t={mine['t']} {k}: "
                           f"got {got.get(k)} want {mine[k]}")
                    fails.append(msg)
                    print("DBG " + msg)
                    bad += 1
                    break
            if bad:
                break
        check(f"{name} tpumpESP re-derived", bad == 0)
    if name in TH:
        tr = TH[name]
        check(f"{name} tpumpThermal frame count", len(tr) == len(rep))
        bad = 0
        for mine, got in zip(frames, tr):
            for k, tol, atol in (("t", 1e-12, 1e-12), ("w", 1e-8, 1e-9),
                                 ("pin", 1e-8, 1e-6), ("il", 1e-8, 1e-6),
                                 ("pcu", 1e-9, 1e-6), ("tc", 1e-8, 1e-9),
                                 ("pml", 1e-8, 1e-6), ("tm", 1e-8, 1e-9)):
                if not close(got.get(k, -1), mine[k], tol, atol):
                    msg = (f"{name} TH t={mine['t']} {k}: "
                           f"got {got.get(k)} want {mine[k]}")
                    fails.append(msg)
                    print("DBG " + msg)
                    bad += 1
                    break
            if bad:
                break
        check(f"{name} tpumpThermal re-integrated", bad == 0)

# ---- targeted invariants ----
check("ET_BASE emits no advanced lines",
      "ET_BASE" not in ESP and "ET_BASE" not in TH)
check("ET_BASE gas-lock trips once", SUM["ET_BASE"][0] == 1 and SUM["ET_BASE"][1] == 1)
check("ET_SEP never gas-locks (separator keeps GVF_p below 0.85)",
      SUM["ET_SEP"][0] == 0)
check("ET_SEP pump GVF below raw GVF during surge",
      all(e["gvfp"] < e["gvf"] for e in ESP["ET_SEP"] if e["gvf"] > 0.05 + 1e-12))
b0, cq0, ce0, act0 = visc_of(ARMS["ET_VISC"])
check("ET_VISC B in (1,40)", act0 and 1 < b0 < 40, str(b0))
check("ET_VISC derates C_Q, C_H, C_eta below 1 while pumping forward",
      all(e["cq"] < 1 and e["ce"] < 1 and e["ch"] < 1
          for e, f in zip(ESP["ET_VISC"], FRAMES["ET_VISC"])
          if f["lock"] == 0.0 and f["q"] > 0)
      and any(f["q"] > 0 and f["lock"] == 0.0 for f in FRAMES["ET_VISC"]))
check("ET_VISC duty flow below base duty flow (t=1 s)",
      FRAMES["ET_VISC"][1]["q"] < FRAMES["ET_BASE"][1]["q"])
check("ET_THERM temperatures rise from the well temperature",
      TH["ET_THERM"][-1]["tc"] > 350.0 and TH["ET_THERM"][-1]["tm"] > 350.0)
check("ET_ALL starts from the warm initial states",
      abs(TH["ET_ALL"][0]["tc"] - 365.0) < 5.0
      and abs(TH["ET_ALL"][0]["tm"] - 360.0) < 5.0)
check("ET_ALL reports OVER by the end",
      TH["ET_ALL"][-1]["flag"] == "OVER")
check("ET_THERM reports OK throughout",
      all(t["flag"] == "OK" for t in TH["ET_THERM"]))
flag_bad = 0
id_bad = 0
for name in TH:
    for g, f in zip(TH[name], FRAMES[name]):
        expected = ("OK" if (g["tc"] <= g["tcl"] and g["tm"] <= g["tml"])
                    else "OVER")
        if g.get("flag") != expected:
            flag_bad += 1
        e = abs(g["pin"] - f["pow"] / ARMS[name]["motorEfficiency"])
        e2 = abs(g["pcu"] - 3.0 * g["il"] ** 2
                 * (ARMS[name]["cableResistancePerKm"]
                    * ARMS[name]["cableLength"] / 1000.0)
                 * (1.0 + ALPHA * (g["tc"] - TREF)))
        if (e > 1e-6 * max(1.0, g["pin"])
                or e2 > 1e-6 * max(1.0, g["pcu"])):
            id_bad += 1
check("thermal flags consistent with limits at every frame", flag_bad == 0,
      f"{flag_bad} bad")
check("thermal electrical identities hold at every frame", id_bad == 0,
      f"{id_bad} bad")

# ---- refusals ----
BASE_BODY = """law affinity;
inertia 25; speed 300; driveTorque 1200; drivePower 360000;
rampTime 0; tripTime 18; idleTorque 25; lockedTorque 200; speedFloor 1;
ratedSpeed 300; bepFlow 0.03; bepHead 900; shutoffHead 1300;
bepEfficiency 0.65; staticDp 6e6; resistance 4e9;
checkValve false; reverseResistance 2e9;
liquidDensity 900; gasDensity 60;
lockGvf 0.85; unlockGvf 0.3;
scheduleTime ( 0 4 20 );
scheduleGvf ( 0.05 0.05 0.05 );
"""
THERM = """motorEfficiency 0.9; motorVoltage 3000; powerFactor 0.85;
cableLength 2000; cableResistancePerKm 0.05;
cableThermalResistance 0.02; cableTemperatureLimit 420;
motorThermalResistance 0.0005; motorTemperatureLimit 420;
wellTemperature 350;
cableHeatCapacity 2000; motorHeatCapacity 5000;
"""
MAP_BODY = """law map;
inertia 12; speed 40; driveTorque 3600; drivePower 432000;
rampTime 2; tripTime 30; idleTorque 30; lockedTorque 1500; speedFloor 40;
liquidDensity 900; gasDensity 60;
gvfGrid ( 0.0 0.35 ); fnGrid ( 40 80 );
flow ( 0.04 0.09 0.036 0.08 );
dp ( 600000 1100000 480000 850000 );
power ( 40000 160000 38000 150000 );
scheduleTime ( 0 10 ); scheduleGvf ( 0.05 0.05 );
"""


def refuse(name, needle, extra, body=BASE_BODY):
    text = ("time { dt 0.02; endTime 0.04; reportEvery 1; }\n"
            "transientPumps { R { " + body + extra + " } }\n")
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "case.dict")
        with open(p, "w") as fh:
            fh.write(text)
        r = subprocess.run([EXE, p], capture_output=True, text=True)
        out = r.stdout + r.stderr
        check(name, r.returncode != 0 and needle in out,
              out.strip().splitlines()[-1] if r.returncode else "RAN OK")


refuse("reject map law with separator", "require law affinity",
       "gasSeparatorEfficiency 0.5;", MAP_BODY)
refuse("reject map law with viscosity", "require law affinity",
       "viscosityCSt 120;", MAP_BODY)
refuse("reject map law with thermal", "require law affinity",
       THERM, MAP_BODY)
refuse("reject separator efficiency > 1", "in [0,1]",
       "gasSeparatorEfficiency 1.2;")
refuse("reject negative separator efficiency", "in [0,1]",
       "gasSeparatorEfficiency -0.1;")
refuse("reject negative viscosity", "non-negative", "viscosityCSt -1;")
refuse("reject B above 40", "exceeds 40", "viscosityCSt 1e7;")
refuse("reject partial thermal block", "missing required key",
       "motorVoltage 3000;")
refuse("reject motor efficiency > 1", "in (0,1]",
       THERM + "motorEfficiency 1.2;")
refuse("reject zero power factor", "in (0,1]", THERM + "powerFactor 0;")
refuse("reject negative cable length", "non-negative",
       THERM + "cableLength -1;")
refuse("reject zero cable thermal resistance", "positive",
       THERM + "cableThermalResistance 0;")
refuse("reject zero motor thermal resistance", "positive",
       THERM + "motorThermalResistance 0;")
refuse("reject zero cable heat capacity", "positive",
       THERM + "cableHeatCapacity 0;")
refuse("reject zero motor heat capacity", "positive",
       THERM + "motorHeatCapacity 0;")
refuse("reject non-positive well temperature", "positive",
       THERM + "wellTemperature 0;")
refuse("reject non-positive initial temperature", "positive",
       THERM + "initialCableTemperature 0;")
refuse("reject cable limit at well temperature", "above the well temperature",
       THERM + "cableTemperatureLimit 350;")
refuse("reject motor limit below well temperature",
       "above the well temperature", THERM + "motorTemperatureLimit 300;")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:")
    for f in fails[:20]:
        print("  " + f)
    raise SystemExit(1)
print("all checks passed")
