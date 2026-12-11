#!/usr/bin/env python3
"""5.457 (J9): the transient multiphase pump.

5.281 gave the pump map as a table read at a declared (GVF, shaft speed) and 5.425
noted these device families are evaluated but do not enter the marching rate law. This
increment gives the machine its own transient: a rotor integrated on

    I dw/dt = tauDrive(t, w) - tauLoad(w, gvf(t)) - idleTorque sign(w)

with tauLoad = shaftPower / speed read off the SAME 5.281 tables (law map) or off the
5.279 affinity-mapped quadratic curve intersected with a static + resistance system
curve (law affinity), a power-limited driver, a soft start, a trip, and a gas-lock
latch that trips at lockGvf and releases only at unlockGvf.

Every judgment here is a re-derivation, not an echo:

  * the WHOLE trajectory is integrated a second time in Python from the tables parsed
    out of the deck (same bilinear read, same RK4) and compared frame by frame;
  * the plateau duty is checked against the steady map read alone, and the plateau
    reached again after the surge is cleared has to be the same duty;
  * the latch is checked as a state machine (it must stay locked in the band between
    the two thresholds, which no function of GVF can do);
  * the locked branch is checked against drivePower / (lockedTorque + idleTorque);
  * the affinity branch is checked against its closed form (q^2 = (A - staticDp) /
    (R + B), reverse q^2 = staticDp / (R + Rrev)) and against its own curve residual.

usage: check_multiphase_pump_transient.py <chflow-1d-point-elements> <case.dict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = sys.argv[2]
G = 9.80665
DT = 0.02
END = 40.0
REPORT_EVERY = 2

fails = []
judgments = [0]


def check_true(cond, msg):
    judgments[0] += 1
    if not cond:
        fails.append(msg)
        print("FAIL " + msg)


def check_close(got, want, tol, what):
    judgments[0] += 1
    if not (got == got and abs(got - want) <= tol):
        fails.append("%s: got %.12g want %.12g (tol %.1g)" % (what, got, want, tol))
        print("FAIL " + fails[-1])


TEXT = open(CASE).read()


# ------------------------------------------------------------------ deck reader
def lists(block, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", block)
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


PUMPS = {}
mb = re.search(r"transientPumps\s*\{(.*)\}\s*$", TEXT, re.S)
assert mb, "no transientPumps block in the deck"
for pm in re.finditer(r"(TP_[A-Z]+)\s*\{(.*?)\n    \}", mb.group(1), re.S):
    PUMPS[pm.group(1)] = pm.group(2)
check_true(set(PUMPS) == {"TP_MAP", "TP_ESP"},
           "deck pumps read as " + ",".join(sorted(PUMPS)))

MAPS = {
    "TP_MAP": dict(
        gvf=lists(PUMPS["TP_MAP"], "gvfGrid"), fn=lists(PUMPS["TP_MAP"], "fnGrid"),
        flow=lists(PUMPS["TP_MAP"], "flow"), dp=lists(PUMPS["TP_MAP"], "dp"),
        power=lists(PUMPS["TP_MAP"], "power")),
}


def locate(grid, v):
    if v <= grid[0]:
        return 0, 1, 0.0
    if v >= grid[-1]:
        return len(grid) - 2, len(grid) - 1, 1.0
    for i in range(len(grid) - 1):
        if grid[i] <= v < grid[i + 1]:
            return i, i + 1, (v - grid[i]) / (grid[i + 1] - grid[i])
    return len(grid) - 2, len(grid) - 1, 1.0


def sample(vals, g, f, gv, fn, ng, nf):
    i0, i1, fx = locate(g, gv)
    j0, j1, fy = locate(f, fn)
    v00 = vals[i0 * nf + j0]
    v01 = vals[i0 * nf + j1]
    v10 = vals[i1 * nf + j0]
    v11 = vals[i1 * nf + j1]
    a = v00 + fx * (v10 - v00)
    b = v01 + fx * (v11 - v01)
    return a + fy * (b - a)


def map_read(name, gv, fn):
    t = MAPS[name]
    ng, nf = len(t["gvf"]), len(t["fn"])
    q = sample(t["flow"], t["gvf"], t["fn"], gv, fn, ng, nf)
    dp = sample(t["dp"], t["gvf"], t["fn"], gv, fn, ng, nf)
    pw = sample(t["power"], t["gvf"], t["fn"], gv, fn, ng, nf)
    return q, dp, pw


def gvf_at(times, vals, t):
    if not times:
        return 0.0
    if t <= times[0]:
        return vals[0]
    if t >= times[-1]:
        return vals[-1]
    for i in range(len(times) - 1):
        if times[i] <= t < times[i + 1]:
            f = (t - times[i]) / (times[i + 1] - times[i])
            return vals[i] + f * (vals[i + 1] - vals[i])
    return vals[-1]


# ------------------------------------------------------------- re-integrated arm
def duty(cfg, w, gv, locked):
    """(q, dp, shaft, torque, head, rho, resid) exactly as the kernel books it."""
    we = max(w, cfg["speedFloor"])
    rho = cfg["rhoL"] * (1.0 - gv) + cfg["rhoG"] * gv
    if locked:
        return 0.0, 0.0, cfg["lockedTorque"] * we, cfg["lockedTorque"], 0.0, rho, 0.0
    if cfg["law"] == "map":
        q, dp, pw = map_read(cfg["name"], gv, we)
        return q, dp, pw, pw / we, dp / (rho * G), rho, 0.0
    r = we / cfg["ratedSpeed"]
    a = rho * G * r * r * cfg["shutoff"]
    b = rho * G * (cfg["shutoff"] - cfg["bepHead"]) / (cfg["bepFlow"] ** 2)
    if a > cfg["staticDp"]:
        q = math.sqrt((a - cfg["staticDp"]) / (cfg["resistance"] + b))
        dp = a - b * q * q
        hyd = dp * q
        shaft = hyd / cfg["eta"]
        resid = dp - (cfg["staticDp"] + cfg["resistance"] * q * abs(q))
        return q, dp, shaft, shaft / we, dp / (rho * G), rho, resid
    if not cfg["checkValve"]:
        rr = cfg["resistance"] + cfg["revRes"]
        q = -math.sqrt(cfg["staticDp"] / rr) if rr > 0.0 else 0.0
        dp = cfg["staticDp"] + cfg["resistance"] * q * abs(q)
        hyd = dp * q
        shaft = abs(hyd) / cfg["eta"]
        resid = dp - (cfg["staticDp"] + cfg["resistance"] * q * abs(q))
        return q, dp, shaft, shaft / we, dp / (rho * G), rho, resid
    return 0.0, 0.0, 0.0, 0.0, 0.0, rho, 0.0


def integrate(cfg):
    """The rotor again, in Python, from the deck."""
    out = []
    w = cfg["speed"]
    locked = False
    trips = releases = clamped = 0
    t = 0.0
    steps = int(round(END / DT))

    def tau_drive(tt, ww):
        if cfg["tripTime"] >= 0.0 and tt >= cfg["tripTime"]:
            return 0.0
        tau = cfg["driveTorque"]
        if cfg["rampTime"] > 0.0:
            tau = tau if tt >= cfg["rampTime"] else (0.0 if tt <= 0.0
                                                     else tau * tt / cfg["rampTime"])
        if cfg["drivePower"] > 0.0:
            tau = min(tau, cfg["drivePower"] / max(ww, cfg["speedFloor"]))
        return tau

    def latch(gv, was):
        if cfg["lockGvf"] <= 0.0:
            return False
        return not (gv <= cfg["unlockGvf"]) if was else gv >= cfg["lockGvf"]

    def accel(ww, tt):
        gv = gvf_at(cfg["st"], cfg["sv"], tt)
        d = duty(cfg, ww, gv, latch(gv, locked))
        idle = cfg["idle"] * (1.0 if ww > 0 else (-1.0 if ww < 0 else 0.0))
        return (tau_drive(tt, ww) - d[3] - idle) / cfg["inertia"]

    for k in range(1, steps + 1):
        k1 = accel(w, t)
        k2 = accel(w + 0.5 * DT * k1, t + 0.5 * DT)
        k3 = accel(w + 0.5 * DT * k2, t + 0.5 * DT)
        k4 = accel(w + DT * k3, t + DT)
        w = w + (DT / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if w < 0.0:
            w = 0.0
        t = k * DT
        gv = gvf_at(cfg["st"], cfg["sv"], t)
        was = locked
        locked = latch(gv, was)
        if locked and not was:
            trips += 1
        if not locked and was:
            releases += 1
        if cfg["law"] == "map" and (w < cfg["fnLo"] or w > cfg["fnHi"]):
            clamped += 1
        if k % REPORT_EVERY == 0 or k == steps:
            tau = tau_drive(t, w)
            q, dp, shaft, tl, head, rho, resid = duty(cfg, w, gv, locked)
            idle = cfg["idle"] * (1.0 if w > 0 else (-1.0 if w < 0 else 0.0))
            out.append(dict(t=t, w=w, q=q, dp=dp, pow=shaft,
                            hyd=dp * q, eff=(dp * q / shaft if shaft > 0 else 0.0),
                            gvf=gv, lock=1.0 if locked else 0.0, taud=tau, taul=tl,
                            taun=tau - tl - idle, head=head, rho=rho, resid=resid,
                            cut=1.0 if (cfg["tripTime"] >= 0.0 and t >= cfg["tripTime"])
                            else 0.0))
    return out, trips, releases, clamped


def cfg_from(name):
    b = PUMPS[name]
    cfg = dict(
        name=name, law=word(b, "law"), speed=num(b, "speed"),
        inertia=num(b, "inertia"), driveTorque=num(b, "driveTorque"),
        drivePower=num(b, "drivePower", 0.0), rampTime=num(b, "rampTime", 0.0),
        tripTime=num(b, "tripTime", -1.0), idleTorque=num(b, "idleTorque", 0.0),
        lockedTorque=num(b, "lockedTorque", 0.0), speedFloor=num(b, "speedFloor"),
        lockGvf=num(b, "lockGvf", 0.0), unlockGvf=num(b, "unlockGvf", 0.0),
        st=lists(b, "scheduleTime"), sv=lists(b, "scheduleGvf"),
        rhoL=num(b, "liquidDensity"), rhoG=num(b, "gasDensity"),
        ratedSpeed=num(b, "ratedSpeed", 0.0), bepFlow=num(b, "bepFlow", 0.0),
        bepHead=num(b, "bepHead", 0.0), shutoff=num(b, "shutoffHead", 0.0),
        eta=num(b, "bepEfficiency", 0.0), staticDp=num(b, "staticDp", 0.0),
        resistance=num(b, "resistance", 0.0), revRes=num(b, "reverseResistance", 0.0),
        checkValve=word(b, "checkValve", "true") != "false")
    cfg["idle"] = cfg["idleTorque"]
    if cfg["law"] == "map":
        cfg["fnLo"] = min(MAPS[name]["fn"])
        cfg["fnHi"] = max(MAPS[name]["fn"])
    else:
        cfg["fnLo"] = cfg["fnHi"] = 0.0
    return cfg


# ----------------------------------------------------------------------- run it
def run(text, tag):
    path = os.path.join(os.environ.get("TEST_TMPDIR", "/tmp"),
                        "pump_transient_%s.dict" % tag)
    with open(path, "w") as fh:
        fh.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr


def expect_fatal(tag, text, needle):
    rc, blob = run(text, "rej")
    check_true(rc != 0, "rejection " + tag + ": expected a refusal, rc=0")
    check_true(needle in blob, "rejection " + tag + ": text " + repr(needle) +
               " not in " + (blob.splitlines()[-1][:200] if blob.strip() else "nothing"))


rc, blob = run(TEXT, "base")
check_true(rc == 0, "deck rc=%d\n%s" % (rc, blob[-800:]))

FR = {}
SUM = {}
for line in blob.splitlines():
    m = re.match(r"^\[chflow\] tpump (\S+) t (\S+) (.*)$", line)
    if m:
        name = m.group(1)
        d = {"t": float(m.group(2))}
        it = m.group(3).split()
        for i in range(0, len(it), 2):
            d[it[i]] = float(it[i + 1])
        FR.setdefault(name, []).append(d)
    m = re.match(r"^\[chflow\] tpump (\S+) summary trips (\d+) releases (\d+) "
                 r"clamped (\d+) w (\S+)", line)
    if m:
        SUM[m.group(1)] = (int(m.group(2)), int(m.group(3)), int(m.group(4)),
                           float(m.group(5)))

for name in ("TP_MAP", "TP_ESP"):
    check_true(name in FR, "no report lines for " + name)
    check_true(name in SUM, "no summary line for " + name)
if fails:
    print("\n%d FAILURES (deck)" % len(fails))
    sys.exit(1)

nframes = int(round(END / DT)) // REPORT_EVERY + (1 if int(round(END / DT))
                                                  % REPORT_EVERY else 0)
for name in ("TP_MAP", "TP_ESP"):
    check_true(len(FR[name]) == nframes,
               "%s printed %d frames, expected %d" % (name, len(FR[name]), nframes))

# ============================ 1. the trajectory, integrated a second time =======
for name in ("TP_MAP", "TP_ESP"):
    cfg = cfg_from(name)
    mine, trips, releases, clamped = integrate(cfg)
    rep = FR[name]
    check_true(len(mine) == len(rep), "%s frame count mismatch" % name)
    worst = {"w": 0.0, "q": 0.0, "dp": 0.0, "pow": 0.0, "gvf": 0.0, "taud": 0.0}
    lock_mismatch = 0
    for a, b in zip(mine, rep):
        check_true(abs(a["t"] - b["t"]) < 1e-12, "%s frame time mismatch" % name)
        for key, tol in (("w", 1e-9), ("q", 1e-12), ("dp", 1e-6), ("pow", 1e-6),
                         ("gvf", 1e-14), ("taud", 1e-8)):
            scale = max(1.0, abs(a[key]))
            err = abs(a[key] - b[key]) / scale
            if err > worst.get(key, 0.0):
                worst[key] = err
            if err > tol:
                fails.append("%s %s: got %.12g want %.12g (rel tol %.1g)"
                             % (name, key, b[key], a[key], tol))
                print("FAIL " + fails[-1])
                break
        judgments[0] += 6
        if a["lock"] != b["lock"]:
            lock_mismatch += 1
    check_true(lock_mismatch == 0, "%s disagrees with the re-integration on %d lock "
               "verdicts" % (name, lock_mismatch))
    check_true(worst["w"] <= 1e-9 and worst["q"] <= 1e-12 and worst["dp"] <= 1e-6,
               "%s trajectory drift beyond the print ceiling: %r" % (name, worst))
    s = SUM[name]
    check_true(s[0] == trips and s[1] == releases,
               "%s latch counted %d/%d in the kernel, %d/%d re-derived"
               % (name, s[0], s[1], trips, releases))
    check_true(s[2] == clamped, "%s clamped-step count %d != %d re-derived"
               % (name, s[2], clamped))
    check_close(s[3], FR[name][-1]["w"], 1e-12, "%s summary speed vs the last frame"
                % name)

# ==================== 2. the steady limit is the 5.281 map read, twice ==========
m = FR["TP_MAP"]
cfg = cfg_from("TP_MAP")
tab = MAPS["TP_MAP"]


def plateau(lo, hi):
    rows = [r for r in m if lo <= r["t"] <= hi and r["lock"] == 0.0]
    return rows


p1 = plateau(6.0, 8.0)
p2 = plateau(27.0, 29.0)
check_true(len(p1) > 20 and len(p2) > 20, "no plateau windows to read")
for rows, tag in ((p1, "before the surge"), (p2, "after the surge cleared")):
    r = rows[-1]
    q, dp, pw = map_read("TP_MAP", r["gvf"], r["w"])
    check_close(r["q"], q, 1e-12, "TP_MAP plateau %s flow vs the bilinear read" % tag)
    check_close(r["dp"], dp, 1e-6, "TP_MAP plateau %s head vs the bilinear read" % tag)
    check_close(r["pow"], pw, 1e-6, "TP_MAP plateau %s power vs the bilinear read" % tag)
    # the torque balance the plateau has to satisfy: drive (power-capped) = load+idle
    tau = min(cfg["driveTorque"], cfg["drivePower"] / max(r["w"], cfg["speedFloor"]))
    check_close(tau, pw / r["w"] + cfg["idle"], 3.6e-3,
                "TP_MAP plateau %s is not a torque balance" % tag)
check_close(p1[-1]["w"], p2[-1]["w"], 1e-4,
            "the machine did not come back to the duty it held before the surge")
check_close(p1[-1]["dp"], p2[-1]["dp"], 20.0,
            "the recovered head differs from the pre-surge head")
# and that duty is the node the deck was built on: (GVF 0, 120 rad/s)
# the deck puts the torque/power/idle balance on the (GVF 0, 120 rad/s) node, so the
# plateau has to sit there to within the integration error, and the duty the rotor
# reports has to be the bilinear read AT ITS OWN SPEED to the last printed digit.
check_close(p1[-1]["w"], 120.0, 1e-3, "the plateau speed is not the tabulated node")
q1, dp1, pw1 = map_read("TP_MAP", 0.0, p1[-1]["w"])
check_close(p1[-1]["q"], q1, 1e-12, "the plateau flow is not the map read")
check_close(p1[-1]["dp"], dp1, 1e-9, "the plateau head is not the map read")
check_close(p1[-1]["pow"], pw1, 1e-9, "the plateau power is not the map read")
check_close(tab["flow"][2], q1, 1e-3, "the (GVF 0, 120) cell is not what the node reads")

# ================= 3. the gas-lock latch has memory, not a threshold value ======
trips = [r for r in m if r["lock"] == 1.0]
check_true(len(trips) > 100, "the map arm was locked for only %d frames" % len(trips))
first_lock = min(r["t"] for r in trips)
first_free = min((r["t"] for r in m if r["t"] > first_lock and r["lock"] == 0.0),
                 default=None)
check_true(first_free is not None, "the latch never released")
# the trip happens where the schedule crosses lockGvf, not where the head dies
gvf_of = lambda t: gvf_at(cfg["st"], cfg["sv"], t)
check_true(gvf_of(first_lock) >= 0.9 - 1e-12,
           "the trip at t=%.3f happened at GVF %.6f, below lockGvf"
           % (first_lock, gvf_of(first_lock)))
check_true(gvf_of(first_lock - REPORT_EVERY * DT) < 0.9,
           "the trip was late - the schedule passed lockGvf a frame earlier")
# and it releases at unlockGvf, NOT at lockGvf: the band in between must be locked
band = [r for r in m if first_lock < r["t"] < first_free
        and cfg["unlockGvf"] < r["gvf"] < cfg["lockGvf"]]
check_true(len(band) > 5, "no frames sit in the hysteresis band - the latch is not "
           "being witnessed, only a threshold is")
check_true(all(r["lock"] == 1.0 for r in band),
           "%d frames inside the band released early" % sum(1 for r in band
                                                             if r["lock"] == 0.0))
check_true(gvf_of(first_free) <= 0.4 + 1e-12,
           "the latch released at GVF %.6f, above unlockGvf" % gvf_of(first_free))
check_true(gvf_of(first_free - REPORT_EVERY * DT) > 0.4,
           "the release was late - the schedule crossed unlockGvf a frame earlier")
# while locked: no head, no transport, the shaft still burns the declared torque
check_true(all(r["dp"] == 0.0 and r["q"] == 0.0 for r in trips),
           "a locked frame still reports head or flow")
check_close(trips[0]["pow"], cfg["lockedTorque"] * trips[0]["w"], 1e-6,
            "the locked shaft power is not lockedTorque * speed")
check_close(trips[-1]["pow"], cfg["lockedTorque"] * trips[-1]["w"], 1e-6,
            "the locked shaft power drifted off the declared burn")
# the power-limited driver bounds the overspeed: w -> drivePower / (locked + idle)
run_up = [r for r in trips if r["t"] > first_lock + 8.0]
check_true(len(run_up) > 50, "the locked window is too short to witness a run-up")
check_true(all(b["w"] > a["w"] for a, b in zip(run_up, run_up[1:])),
           "the locked rotor is not accelerating monotonically - a power-limited driver "
           "should creep toward its ceiling, not overshoot it")
_ceil = cfg["drivePower"] / (cfg["lockedTorque"] + cfg["idle"])
_d0 = _ceil - run_up[0]["w"]
_d1 = _ceil - run_up[-1]["w"]
check_true(_d1 > 0.0 and _d1 < _d0,
           "the overspeed does not approach drivePower / (locked + idle) from below")
check_true(_d1 / _ceil < 5e-3,
           "the run-up stalled at w=%.6f, not near the closed-form ceiling %.6f"
           % (run_up[-1]["w"], _ceil))
check_true(SUM["TP_MAP"][2] > 0, "the runaway never left the tabulated speed range, so "
           "the clamp counter has nothing to say")
# the drive torque cap itself, on a frame that is power-limited
pl = [r for r in m if r["lock"] == 1.0 and r["taud"] < cfg["driveTorque"] - 1e-9]
check_true(len(pl) > 50, "the drive was never power-limited")
check_close(pl[0]["taud"], cfg["drivePower"] / max(pl[0]["w"], cfg["speedFloor"]), 1e-8,
            "the capped torque is not drivePower / speed")

# ==================== 4. the affinity arm: curves, closed forms, backflow =======
e = FR["TP_ESP"]
c2 = cfg_from("TP_ESP")
bad_curve = bad_resid = 0
rev = [r for r in e if r["q"] < 0.0]
for r in e:
    rho = r["rho"]
    a = rho * G * (r["w"] / c2["ratedSpeed"]) ** 2 * c2["shutoff"]
    b = rho * G * (c2["shutoff"] - c2["bepHead"]) / c2["bepFlow"] ** 2
    if r["lock"] == 0.0:
        want = (a - c2["staticDp"]) / (c2["resistance"] + b)
        if r["q"] > 0.0 and abs(r["q"] ** 2 - want) > 1e-9 * max(want, 1e-6):
            bad_curve += 1
        if abs(r["dp"] - (a - b * r["q"] ** 2)) > 1e-6 and r["q"] > 0.0:
            bad_curve += 1
        if abs(r["resid"]) > 1e-6:
            bad_resid += 1
check_true(bad_curve == 0, "%d frames miss the analytic pump/system intersection"
           % bad_curve)
check_true(bad_resid == 0, "%d frames report a non-zero curve residual" % bad_resid)
check_close(rev[0]["q"], -math.sqrt(c2["staticDp"] / (c2["resistance"] + c2["revRes"])),
            1e-12, "the reverse flow is not staticDp / (R + R_rev)")
check_true(all(r["hyd"] < 0.0 for r in rev),
           "backflow reported as positive hydraulic power - the line is driving the "
           "wheel, and the book should say so")
coast = [r for r in e if r["t"] > 31.0]
check_true(len(coast) > 100, "no coast-down window")
check_true(all(b["w"] < a["w"] for a, b in zip(coast, coast[1:])),
           "the rotor did not slow down after the drive tripped")
check_true(all(r["taud"] == 0.0 and r["cut"] == 1.0 for r in coast),
           "the drive is still on after tripTime")
check_true(all(a["eff"] <= 1.0 + 1e-12 for a in e), "efficiency above unity")

# soft start: the ramp is linear in time and reaches the full torque at rampTime
rm = [r for r in m if r["t"] <= cfg["rampTime"] + 1e-12 and r["lock"] == 0.0]
check_true(abs(rm[0]["taud"] - cfg["driveTorque"] * min(1.0, rm[0]["t"]
           / cfg["rampTime"])) < 1e-8, "the soft-start ramp is not linear in time")
check_true(all(r["taud"] <= cfg["driveTorque"] + 1e-12 for r in m),
           "the applied torque exceeds the declared drive torque")

# ------------------------------- opt-in: no block, no report -------------------
stripped = TEXT[:TEXT.index("transientPumps")]
rc, blob_u = run(stripped + "multiphasePumpMaps { }", "twin")
check_true(rc == 0, "twin without transientPumps rc=%d" % rc)
check_true("tpump" not in blob_u, "the undeclared twin still reports a transient pump")

# ------------------------------------------------------------- refusals (12)
bad = [
    ("zero inertia", "inertia 12;", "inertia 0;",
     "rotor inertia must be positive"),
    ("unknown law", "law map;", "law vendor;",
     "transientPumps law must be map or affinity"),
    ("speed grid from zero", "fnGrid  ( 40 80 120 180 );", "fnGrid  ( 0 80 120 180 );",
     "FN grid must start above zero"),
    ("floor above the grid", "speedFloor 40;", "speedFloor 60;",
     "speedFloor must not exceed the lowest tabulated shaft speed"),
    ("inverted latch", "lockGvf 0.9; unlockGvf 0.4;", "lockGvf 0.4; unlockGvf 0.9;",
     "unlockGvf must be in [0, lockGvf)"),
    ("release without a trip", "lockGvf 0.9; unlockGvf 0.4;", "lockGvf 0.0; "
     "unlockGvf 0.4;", "unlockGvf needs a lockGvf"),
    ("schedule length mismatch", "scheduleGvf  ( 0.0 0.0 0.0 0.95 0.95 0.0 0.0 );",
     "scheduleGvf  ( 0.0 0.0 0.95 );", "one gas fraction per declared time"),
    ("schedule not ascending", "scheduleTime ( 0 2 8 10 24 26 40 );",
     "scheduleTime ( 0 2 8 7 24 26 40 );", "schedule times must be strictly ascending"),
    ("gas fraction above one", "scheduleGvf  ( 0.0 0.0 0.0 0.95 0.95 0.0 0.0 );",
     "scheduleGvf  ( 0.0 0.0 0.0 1.4 0.95 0.0 0.0 );", "volume fraction in [0,1]"),
    ("negative resistance", "resistance 4e9;", "resistance -4e9;",
     "staticDp, resistance and reverseResistance are non-negative"),
    ("efficiency out of range", "bepEfficiency 0.65;", "bepEfficiency 0;",
     "BEP efficiency, which must be in (0,1]"),
    ("shutoff below bep", "shutoffHead 1300;", "shutoffHead 500;",
     "0 < bepHead <= shutoffHead"),
    ("endTime not a multiple", "time { dt 0.02; endTime 40; reportEvery 2; }",
     "time { dt 0.02; endTime 40.01; reportEvery 2; }", "whole multiple of dt"),
]
for tag, old, new, needle in bad:
    check_true(old in TEXT, "deck patch anchor missing: " + tag)
    expect_fatal(tag, TEXT.replace(old, new, 1), needle)

print()
if fails:
    print("FAILED %d/%d" % (len(fails), judgments[0]))
    for x in fails[:12]:
        print("  " + x)
    raise SystemExit(1)
print(f"ALL {judgments[0]} JUDGMENTS GREEN")
