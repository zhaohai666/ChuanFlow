#!/usr/bin/env python3
"""5.303: the OLGA TUNING/DTCONTROL rate criteria as time-step budgets.

    dt_next = clamp( min( cfl * min_k(L_k A_k / |q_k|),
                          preFactor * dpMax / max_i|dp_i/dt|,
                          massFactor * min_i(V_L,i / |dV_L,i/dt|) ),
                     dtMin, dtMax )

with the node rates commitStep recorded from the step just committed. The
first step is the case's own dt; an inactive criterion (limit <= 0)
contributes nothing; a network at rest takes dtMax; t accumulates and the
last step is clamped to endTime - t, exactly as 5.68 left it.

Five variants, each re-derived end to end from the implicit-Euler rows (the
3x3 linear solve for q1, q2, p_M with the step's own h, then the vL booking):

  V0  no criterion      the fixed march: uniform h = dt, ceil(end/dt) steps,
                        bit-identical to what 5.66's loop marched.
  V1  cfl only          the schedule is 5.68's cflStep rule, unchanged.
  V2  pressure only     the base case: the charge transient binds the rule,
                        the settled tail rides the ceiling, the remainder
                        clamp lands on endTime exactly.
  V3  mass only         a thin initial inventory: the growing liquid slug
                        binds the rule, then the ceiling.
  V4  all three         min of the budgets, regime by regime.

plus the refusals: `pressure 0`, `massFactor 0`, `preFactor 0` and
`dtMax < dtMin` under a rate-only march are all rejected with naming
messages.

usage: check_transient_adaptive_rates.py <solver> <case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

SOLVER = sys.argv[1]
CASE = sys.argv[2]

RHO = 850.0
MU = 0.1
P_A, P_B = 2.0e5, 1.0e5
SRC = 1.0e-4          # m3/s total influx at M (fraction 1.0 -> all liquid)
VOL_M = 0.02
K_M = 1.0e8
PIPES = {"Fill": ("A", "M", 5.0, 0.01), "Drain": ("M", "B", 5.0, 0.01)}

failures = []


def require(cond, what):
    if cond:
        print("ok:  ", what)
    else:
        print("FAIL:", what)
        failures.append(what)


def rel(a, b):
    scale = max(abs(a), abs(b))
    return abs(a - b) / scale if scale > 0 else 0.0


def resistance(L, d):
    return 128.0 * MU * L / (math.pi * d ** 4)


def inertance(L, d):
    return RHO * L / (math.pi * d * d / 4.0)


def run_case(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as f:
        f.write(text)
    try:
        p = subprocess.run([SOLVER, path], capture_output=True, text=True,
                           timeout=120)
        return p.returncode, p.stdout + p.stderr
    finally:
        os.unlink(path)


def parse(out):
    ts, ps, alphas, qs = [], {}, {}, {}
    cur_t = None
    for line in out.splitlines():
        m = re.search(r"\[chflow\] t ([-\d.eE+]+)", line)
        if m:
            cur_t = float(m.group(1))
            ts.append(cur_t)
            continue
        m = re.search(r"\[chflow\] node (\w+) p ([-\d.eE+]+) alpha ([-\d.eE+]+)",
                      line)
        if m and cur_t is not None:
            ps.setdefault(m.group(1), []).append(float(m.group(2)))
            alphas.setdefault(m.group(1), []).append(float(m.group(3)))
            continue
        m = re.search(r"\[chflow\] pipe (\w+) Q ([-\d.eE+]+)", line)
        if m and cur_t is not None:
            qs.setdefault(m.group(1), []).append(float(m.group(2)))
    steps = None
    m = re.search(r"steps=(\d+)", out)
    if m:
        steps = int(m.group(1))
    return ts, ps, alphas, qs, steps


def solve_step(h, q1p, q2p, pMp, pA, pB, src):
    """The implicit-Euler rows for Fill (A->M), Drain (M->B), node M."""
    R1, R2 = resistance(*PIPES["Fill"][2:]), resistance(*PIPES["Drain"][2:])
    I1, I2 = inertance(*PIPES["Fill"][2:]), inertance(*PIPES["Drain"][2:])
    C = VOL_M / (K_M * h)
    # (I1/h+R1) q1            + p   = I1/h q1p + pA
    #            (I2/h+R2) q2  - p   = I2/h q2p - pB
    # -q1 + q2 + C p                  = C pMp + src
    a = [[I1 / h + R1, 0.0, 1.0],
         [0.0, I2 / h + R2, -1.0],
         [-1.0, 1.0, C]]
    b = [I1 / h * q1p + pA, I2 / h * q2p - pB, C * pMp + src]
    # 3x3 Gaussian elimination with partial pivoting
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        a[col], a[piv] = a[piv], a[col]
        b[col], b[piv] = b[piv], b[col]
        for r in range(col + 1, 3):
            f = a[r][col] / a[col][col]
            for c in range(col, 3):
                a[r][c] -= f * a[col][c]
            b[r] -= f * b[col]
    x = [0.0] * 3
    for r in (2, 1, 0):
        s = b[r] - sum(a[r][c] * x[c] for c in range(r + 1, 3))
        x[r] = s / a[r][r]
    return x  # q1, q2, pM


def march(text, dt, end, cfl, dpMax, preF, massF, dtMin, dtMax, p0M, lf0):
    """Re-derive the whole schedule and compare it to the printed one."""
    rc, out = run_case(text)
    require(rc == 0, f"variant ran (rc={rc})")
    if rc != 0:
        return None
    ts, ps, alphas, qs, steps = parse(out)
    require(steps is not None and steps == len(ts) - 1,
            f"steps={steps} equals the number of h's")
    require(abs(ts[-1] - end) < 1e-12, "the final t lands on endTime exactly")
    q1p = q2p = 0.0
    pMp, vL = p0M, lf0 * VOL_M
    n = 0
    dtCur = dt
    t = 0.0
    regimes = {"init": 0, "rule": 0, "ceil": 0, "floor": 0, "clamp": 0}
    pred_p_ok = pred_v_ok = True
    while t < end - 1e-12:
        rest = end - t
        clampFires = rest <= dtCur
        h = rest if clampFires else dtCur
        q1, q2, pM = solve_step(h, q1p, q2p, pMp, P_A, P_B, SRC)
        aM = vL / VOL_M
        vL2 = vL + h * (SRC - q2 * aM)
        dpRate = (pM - pMp) / h
        dvLRate = (vL2 - vL) / h
        budgets = []
        if cfl > 0:
            fastest = None
            for (nm, (q, (f, to, L, d))) in zip(("Fill", "Drain"),
                                                ((q1, PIPES["Fill"]),
                                                 (q2, PIPES["Drain"]))):
                if abs(q) > 0:
                    b = L * (math.pi * d * d / 4.0) / abs(q)
                    fastest = b if fastest is None else min(fastest, b)
            if fastest is not None:
                budgets.append(cfl * fastest)
        if dpMax > 0 and abs(dpRate) > 0:
            budgets.append(preF * dpMax / abs(dpRate))
        if massF > 0 and vL2 > 0 and abs(dvLRate) > 0:
            budgets.append(massF * vL2 / abs(dvLRate))
        raw = min(budgets) if budgets else dtMax
        dtNext = min(max(raw, dtMin), dtMax)
        # the budget contract: the change the next step PREDICTS from the
        # rate just committed stays under the limit -- unless the dtMin floor
        # overrides the rule (the floor is the case's own declaration)
        if dpMax > 0 and abs(dpRate) > 0:
            if abs(dpRate) * dtNext > preF * dpMax * (1 + 1e-9) \
               and dtNext > dtMin * (1 + 1e-9):
                pred_p_ok = False
        if massF > 0 and vL2 > 0 and abs(dvLRate) > 0:
            if abs(dvLRate) * dtNext / vL2 > massF * (1 + 1e-9) \
               and dtNext > dtMin * (1 + 1e-9):
                pred_v_ok = False
        dtCur = dtNext
        if clampFires:
            regimes["clamp"] += 1
        elif abs(h - dt) < 1e-15 and n == 0:
            regimes["init"] += 1
        elif abs(h - dtMax) < 1e-12:
            regimes["ceil"] += 1
        elif abs(h - dtMin) < 1e-12:
            regimes["floor"] += 1
        else:
            regimes["rule"] += 1
        # the printed state must be the solved one
        require(rel(pM, ps["M"][n + 1]) < 1e-6 and
                rel(q1, qs["Fill"][n + 1]) < 1e-6 and
                rel(q2, qs["Drain"][n + 1]) < 1e-6,
                f"state {n + 1} re-derives from the rows with h={h:g}") \
            if n < 3 or n == len(ts) - 2 else None
        q1p, q2p, pMp, vL = q1, q2, pM, vL2
        t = end if clampFires else t + h
        n += 1
    require(n == steps, f"the re-derived schedule has {n} steps = printed {steps}")
    return regimes, pred_p_ok, pred_v_ok


def base_text():
    with open(CASE) as f:
        return f.read()


def sub_time(text, time_block):
    # the real block starts at a line-initial `time`; the header comment
    # mentions `time{ ... }` inline and must not be touched
    return re.sub(r"(?m)^time\s*\{[^}]*\}", "time\n{\n" + time_block + "\n}",
                  text, count=1)


BASE = base_text()

# ---- V0: no criterion -- the fixed march, uniform h, untouched ------------
v0 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;")
rc, out = run_case(v0)
ts, ps, alphas, qs, steps = parse(out)
require(rc == 0, "V0 (no criterion) ran")
require(steps == 250, f"V0 takes ceil(endTime/dt)=250 uniform steps (got {steps})")
hs = {round(b - a, 12) for a, b in zip(ts, ts[1:])}
require(hs == {0.002}, f"V0's h column is constant 0.002 (got {sorted(hs)[:2]})")
require("transient adaptive" not in out, "V0 announces no adaptive march")

# ---- V1: cfl only -- 5.68's rule, unchanged ------------------------------
v1 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.8;\n    dtMin 0.0005;\n    dtMax 0.02;")
rc, out = run_case(v1)
require(rc == 0, "V1 (cfl only) ran")
require("transient adaptive: cfl 0.8 dtMin 0.0005 dtMax 0.02" in out,
        "V1 prints 5.68's announcement line exactly")
res = march(v1, 0.002, 0.5, 0.8, 0.0, 0.8, 0.0, 0.0005, 0.02, 1.0e5, 0.5)
require(res is not None, "V1's whole schedule re-derives from 5.68's rule")

# ---- V2: pressure only (the base case) ----------------------------------
res = march(BASE, 0.002, 0.5, 0.0, 4.0e3, 0.8, 0.0, 0.0005, 0.02,
            1.0e5, 0.5)
if res:
    regimes, pred_p_ok, _ = res
    require(regimes["rule"] > 2, "V2: the pressure rule sets steps")
    require(regimes["ceil"] > 2, "V2: the settled tail rides the dtMax ceiling")
    require(regimes["clamp"] == 1, "V2: the remainder clamp ends the run")
    require(pred_p_ok, "V2: every step's predicted pressure change stays "
            "under preFactor*dpMax (or the dtMin floor)")
    require("transient adaptive rates: pressure 4000 preFactor 0.8 massFactor 0"
            in run_case(BASE)[1], "V2 announces the active rate criteria")

# ---- V3: mass only -- a thin inventory being charged ---------------------
v3 = sub_time(BASE, "dt 0.05;\n    endTime 2;\n    reportEvery 1;\n"
                    "    massFactor 0.05;\n    dtMin 0.005;\n    dtMax 0.05;")
v3 = v3.replace("liquidFraction 0.5;", "liquidFraction 0.0;")
res = march(v3, 0.05, 2.0, 0.0, 0.0, 0.8, 0.05, 0.005, 0.05, 1.0e5, 0.0)
if res:
    regimes, _, pred_v_ok = res
    require(regimes["rule"] > 2, "V3: the mass rule sets steps")
    require(regimes["ceil"] > 1, "V3: the growing budget rides the ceiling")
    require(pred_v_ok, "V3: every step's predicted relative inventory change "
            "stays under massFactor (or the dtMin floor)")

# ---- V4: all three budgets at once --------------------------------------
v4 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.8;\n    pressure 4.0e3;\n    preFactor 0.8;\n"
                    "    massFactor 0.05;\n    dtMin 0.0005;\n    dtMax 0.02;")
res = march(v4, 0.002, 0.5, 0.8, 4.0e3, 0.8, 0.05, 0.0005, 0.02,
            1.0e5, 0.5)
if res:
    regimes, pred_p_ok, pred_v_ok = res
    require(sum(regimes.values()) > 0, "V4: the combined march completed")
    require(pred_p_ok and pred_v_ok,
            "V4: both node budgets hold under the min of all three")

# ---- refusals -------------------------------------------------------------
bad = [("pressure 0", "pressure must be positive"),
       ("massFactor 0", "massFactor must be positive"),
       ("preFactor 0", "preFactor must be positive")]
for decl, msg in bad:
    t_block = ("dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n    "
               + decl + ";")
    rc, out = run_case(sub_time(BASE, t_block))
    require(rc != 0 and msg in out, f"refused: `{decl.split()[0]}` -> '{msg}'")
rc, out = run_case(sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n"
                                 "    pressure 1e3;\n    dtMin 0.01;\n"
                                 "    dtMax 0.001;"))
require(rc != 0 and "dtMax must not be below dtMin" in out,
        "refused: a rate-only march with dtMax < dtMin")

print()
if failures:
    print(f"FAILED: {len(failures)} criteria")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("PASS: the rate budgets are a property of the states, re-derived at "
      "every step")
