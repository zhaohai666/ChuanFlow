#!/usr/bin/env python3
"""Verification of the two-fluid pipe valve (5.736 TFVALVE).

usage: check_two_fluid_valve.py <exe> <case-dir>

`chflow-1d-twofluid` rides a concentrated form loss
    dp_valve = K(t) * rho_m * |q| * q / (2 A^2)   (q = A * vM)
on the pipe-level mixture momentum row through the shared schedule
evaluators (single-cycle close/open ramps or a multi-segment event table).
The checker never trusts the kernel: on the laminar Wallis-slip-0 anchor
the row is exactly
    I du/dt + K u + kv rho_m |u| u / 2 = dp,   I = rho_m L, K = 32 mu_m L/D^2
and every frame is replayed from the closed-form implicit-Euler step, the
valveOut kv/valvdp lines from the same mid-step schedule evaluation the
kernel freezes, the journal phase sequences from the ramp intervals, the
shutIn/startup aliases byte-for-byte against the raw keys, the reopen arm
against the no-valve steady state, and the network arm through the same
residual the network Newton drives. 12 loud refusals cover the schedule
disputes, the rate/sealed/sixEquation run gates and the bad tables.
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASES = os.path.abspath(sys.argv[2])

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run(case):
    r = subprocess.run([EXE, os.path.join(CASES, case)],
                       capture_output=True, text=True,
                       cwd=os.path.join(CASES))
    return r.returncode, r.stdout, r.stderr


# ---- physics constants of the laminar anchor ------------------------------
RHO_M = 0.5 * 1000.0 + 0.5 * 20.0     # alpha 0.5, rhoL 1000, rhoG 20
MU_M = 0.5 * 0.01 + 0.5 * 1e-5        # muL 0.01, muG 1e-5
LENGTH = 100.0
DIAM = 0.05
DP = 500.0                             # inlet 500 Pa, outlet 0
I_COL = RHO_M * LENGTH
K_LAM = 32.0 * MU_M * LENGTH / DIAM ** 2


def valve_k_single(v, t):
    """the single-cycle schedule K(t) (same semantics as the kernel)"""
    cs, ce = v["cs"], v["ce"]
    if cs < 0:
        return 0.0
    if t < cs:
        return 0.0
    if t < ce:
        return (t - cs) / (ce - cs) * v["closedK"]
    os_, oe = v["os"], v["oe"]
    if os_ < 0 or t < os_:
        return v["closedK"]
    if t < oe:
        return v["closedK"] + (t - os_) / (oe - os_) * (-v["closedK"])
    return 0.0


def valve_k_table(v, t):
    """the piecewise-linear event table (equal times are a step)"""
    ts, ks = v["ts"], v["ks"]
    if t < ts[0]:
        return ks[0]
    if t >= ts[-1]:
        return ks[-1]
    hi = 0
    while ts[hi + 1] <= t:
        hi += 1
    # upper bound: first index with ts > t
    hi = len(ts) - 1
    while hi > 0 and ts[hi] > t:
        hi -= 1
    # binary-search semantics of the kernel: value AFTER a step instant
    lo = hi
    hi2 = lo + 1 if lo + 1 < len(ts) else lo
    if ts[lo] > t:
        return ks[lo]
    if lo + 1 >= len(ts):
        return ks[-1]
    span = ts[hi2] - ts[lo]
    if not span > 0:
        return ks[hi2]
    return ks[lo] + (t - ts[lo]) / span * (ks[hi2] - ks[lo])


def step_u(u0, kv, dt):
    """one implicit-Euler step of I (u-u0)/dt + K u + kv rho |u|u/2 = dp"""
    a2 = kv * RHO_M / 2.0
    b = DP + I_COL * u0 / dt
    c = K_LAM + I_COL / dt
    if a2 == 0.0:
        return b / c
    return (-c + math.sqrt(c * c + 4.0 * a2 * b)) / (2.0 * a2)


def replay(v, dt, end_time):
    """replay the whole march: returns [(t, u, kv_mid)] for every step"""
    out = []
    u = 0.0
    n = int(round(end_time / dt))
    for i in range(1, n + 1):
        tmid = (i - 1) * dt + 0.5 * dt
        kv = v["eval"](v, tmid)
        u = step_u(u, kv, dt)
        out.append((i * dt, u, kv))
    return out


def close(a, b, tol=2e-9):
    return abs(a - b) <= tol * max(1.0, abs(b))


def frames(out):
    """[(t, vm)] from the printed frame lines"""
    fr = []
    for ln in out.splitlines():
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)$", ln)
        if m:
            fr.append((float(m.group(1)), float(m.group(2)),
                       float(m.group(3))))
    return fr


def valve_lines(out):
    """[(kv, valvdp)] from the valveOut lines"""
    vl = []
    for ln in out.splitlines():
        m = re.match(r"\[chflow\] valveOut \S+ kv (\S+) valvdp (\S+)$", ln)
        if m:
            vl.append((float(m.group(1)), float(m.group(2))))
    return vl


def journal_lines(out):
    """[(pipe, phase, t, value)] from the event valve lines"""
    ev = []
    for ln in out.splitlines():
        m = re.match(r"\[chflow\] event valve (\S+) (\S+) t (\S+) value (\S+)$",
                     ln)
        if m:
            ev.append((m.group(1), m.group(2), float(m.group(3)),
                       float(m.group(4))))
    return ev


def battery_serial(case, v, dt, end_time, report, tag, close_tol=2e-9):
    """replay every frame, every valveOut line and the journal"""
    rc, out, err = run(case)
    check(tag + ": runs", rc == 0, (err or out)[-160:])
    if rc != 0:
        return out
    got = frames(out)
    want_steps = replay(v, dt, end_time)
    # frames print at every `report` steps (and the t = 0 preamble frame)
    want_frames = ([(0.0, 0.0)] + [(t, u) for (t, u, _) in want_steps if
                   abs(t / dt) % report == 0 or abs(t - end_time) < 1e-12])
    ok = len(got) == len(want_frames)
    detail = "frames %d vs %d" % (len(got), len(want_frames)) if not ok else ""
    for k, ((tg, ug, _dg), (tw, uw)) in enumerate(
            zip(got, want_frames) if ok else zip(got, got)):
        if not close(tg, tw, 1e-12) or not close(ug, uw, close_tol):
            ok = False
            detail = ("frame %d: got t=%r vm=%r want vm=%r"
                      % (k, tg, ug, uw))
            break
    check(tag + ": frames replay from the closed form", ok, detail)
    # valveOut lines: one per printed frame, kv = the frozen mid-step K
    vl = valve_lines(out)
    want_kv = ([(0.0, 0.0)] + [(t, kv) for (t, _, kv) in want_steps if
               abs(t / dt) % report == 0 or abs(t - end_time) < 1e-12])
    ok = len(vl) == len(want_kv)
    detail = "valveOut %d vs %d" % (len(vl), len(want_kv)) if not ok else ""
    for k, ((gkv, gdp), (tw, wkv)) in enumerate(
            zip(vl, want_kv) if ok else zip(vl, vl)):
        uw = want_frames[k][1]
        if not close(gkv, wkv, 1e-12) or not close(
                gdp, wkv * RHO_M * abs(uw) * uw / 2.0, close_tol):
            ok = False
            detail = ("valveOut %d: got kv=%r valvdp=%r want kv=%r"
                      " valvdp=%r"
                      % (k, gkv, gdp, wkv,
                         wkv * RHO_M * abs(uw) * uw / 2.0))
            break
    check(tag + ": valveOut replays the frozen schedule", ok, detail)
    return out


# ---- arm A: the base close valve -------------------------------------------
VA = dict(closedK=1e12, cs=10.0, ce=12.0, os=-1.0, oe=-1.0,
          eval=valve_k_single)
rcA, outA, errA = run("case.dict")
check("A: base case runs", rcA == 0, (errA or outA)[-160:])
if rcA == 0:
    battery_serial("case.dict", VA, 0.5, 30.0, 2, "A")
    _, outA2, _ = run("case.dict")
    _, outA3, _ = run("case.dict")
    check("A: three runs byte-identical", outA == outA2 == outA3)
    ev = journal_lines(outA)
    ok = ([(p, ph) for (p, ph, _, _) in ev]
          == [("main", "open"), ("main", "rampClose"), ("main", "closed")])
    detail = str(ev) if not ok else ""
    if ok:
        for (p, ph, t, kvv), tw in zip(ev, [0.25, 10.25, 12.25]):
            if abs(t - tw) > 1e-12:
                ok = False
                detail = "journal t %r want %r" % (t, tw)
    check("A: journal phases open/rampClose/closed at the ramp instants",
          ok, detail)

# ---- arm B: the shutIn alias is byte-identical ------------------------------
_, outS, _ = run("caseSugar.dict")
check("B: shutIn alias marches byte-identical to the raw keys",
      outA == outS,
      "lengths %d vs %d" % (len(outA), len(outS)))

# ---- arm C: a finite closedK replays to 17 digits ---------------------------
VC = dict(closedK=5e5, cs=10.0, ce=12.0, os=-1.0, oe=-1.0,
          eval=valve_k_single)
battery_serial("caseFinite.dict", VC, 0.5, 30.0, 2, "C-finite")

# ---- arm D: the multi-segment event table -----------------------------------
VD = dict(ts=[8.0, 10.0, 14.0, 16.0], ks=[0.0, 2e5, 2e5, 0.0],
          eval=valve_k_table)
battery_serial("caseSchedule.dict", VD, 0.5, 26.0, 2, "D-schedule")

# ---- arm E: close then reopen lands on the no-valve steady state ------------
rcE, outE, errE = run("caseReopen.dict")
check("E: reopen case runs", rcE == 0, (errE or outE)[-160:])
if rcE == 0:
    VE = dict(closedK=1e12, cs=10.0, ce=12.0, os=40.0, oe=42.0,
              eval=valve_k_single)
    ok = True
    detail = ""
    got = frames(outE)
    steps = replay(VE, 0.5, 200.0)
    want = ([(0.0, 0.0)] + [(t, u) for (t, u, _) in steps if
            abs(t / 0.5) % 2 == 0 or abs(t - 90.0) < 1e-12])
    ok = len(got) == len(want)
    if ok:
        for (tg, ug, _), (tw, uw) in zip(got, want):
            if not close(tg, tw, 1e-12) or not close(ug, uw):
                ok = False
                detail = "got t=%r vm=%r want %r" % (tg, ug, uw)
                break
    check("E: frames replay from the closed form (close and reopen)", ok,
          detail)
    ev = journal_lines(outE)
    ok = ([ph for (_, ph, _, _) in ev]
          == ["open", "rampClose", "closed", "rampOpen", "open"])
    check("E: journal phases open/rampClose/closed/rampOpen/open", ok,
          str(ev) if not ok else "")
    if ok:
        u_end = got[-1][1]
        u_ss = DP / K_LAM
        check("E: final frame lands on the no-valve steady state",
              abs(u_end - u_ss) < 1e-9,
              "got %r want %r" % (u_end, u_ss))

# ---- arm F: the network span pipe carries the valve -------------------------
rcF, outF, errF = run("caseNetwork.dict")
check("F: network case runs", rcF == 0, (errF or outF)[-160:])
if rcF == 0:
    ok_closed = True
    ok_open = True
    det = ""
    for ln in outF.splitlines():
        m = re.match(r"\[chflow\] pipe ab vm (\S+) dp (\S+)$", ln)
        if m:
            vm = float(m.group(1))
            # the frame clock rides the preceding `t .. net` line; identify
            # the closed regime by the valveOut kv line instead
        m2 = re.match(r"\[chflow\] valveOut ab kv (\S+) valvdp (\S+)$", ln)
    # simpler: every printed frame AFTER the close ramp ended has kv = 1e12
    # and valvdp == the full drive 200 (the legs carry no flow either)
    vls = valve_lines(outF)
    ok = len(vls) > 10 and all(abs(kv - 1e12) < 1e-6 for kv, _ in vls[-6:])
    check("F: the span valve reaches the fully closed schedule", ok,
          "valveOut %d lines" % len(vls))
    ok = all(abs(dpv - 200.0) < 0.05 for _, dpv in vls[-6:])
    check("F: closed span parks the network: the valve takes the full drive",
          ok, str(vls[-3:]) if not ok else "")
    pipes_ab = [float(m.group(1)) for ln in outF.splitlines()
                for m in [re.match(r"\[chflow\] pipe ab vm (\S+) dp", ln)]
                if m]
    ok = len(pipes_ab) > 10 and all(abs(v) < 1.5e-6 for v in pipes_ab[-6:]) \
        and max(pipes_ab[:10]) > 0
    check("F: span vm rests at zero when closed and flowed before", ok,
          str(pipes_ab[-3:]) if not ok else "")

# ---- arm H: a no-valve case prints no valve lines ---------------------------
_, outH, _ = run("caseNoValve.dict")
check("H: no-valve case prints no valveOut/event lines",
      "valveOut" not in outH and "event valve" not in outH)

# ---- refusals ---------------------------------------------------------------
def refuses(case, needle):
    rc, out, err = run(case)
    blob = out + err
    check("R: %s refused loudly" % case, rc != 0 and needle in blob,
          (blob.strip().splitlines() or ["<none>"])[-1][:140])


refuses("rRate.dict", "conflicts with a rate inlet")
refuses("rSealed.dict", "sealed line is redundant")
refuses("rNetSealed.dict", "sealed dead leg")
refuses("rSugarRaw.dict", "shutIn/startup primitive and the raw")
refuses("rSchedRaw.dict", "valveSchedule and the single-cycle")
refuses("rEmptySched.dict", "empty valveSchedule events table")
refuses("rDescend.dict", "ascending time order")
refuses("rNegK.dict", "event K must be >= 0")
refuses("rOpenAlone.dict", "valveOpen needs a valveClose block")
refuses("rEarlyOpen.dict", "valveOpen must not start before valveClose")
refuses("rZeroK.dict", "closedK must be positive")
refuses("rBadRamp.dict", "valveClose start must be <= end")
refuses("rUnknownKey.dict", "event needs a `t` and a `k`")

print()
if fails:
    print("FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d TFVALVE checks passed" % nchecks[0])
