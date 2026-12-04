#!/usr/bin/env python3
"""5.305: OLGA TUNING's RUNTIMESTEPAGAIN as the second stage of the adaptive
march. 5.303 predicts the next dt from the last step's rates; this batch
CHECKS the first-stage solution against the same budgets and RECOMPUTES the
step at a smaller dt when it is unsatisfactory:

    accept(h)  <=>  |dp_i| <= pressure            (free nodes)
                    h*|q_k|/(L_k A_k) <= cfl      (moving pipes)
                    |dV_L,i| <= massFactor * V_L,i (nodes holding liquid)
    else h = max(h * stepAgainShrink, dtMin), at most stepAgainMax times;
    the last attempt commits either way.

Variants, each re-derived end to end from the implicit-Euler rows (the 3x3
linear solve for q1, q2, p_M with the attempt's own h, then the vL booking):

  V1  pressure, dt above the budget (the case)  the first step's solve moves
      p_M by ~2.8e4 against the 4e3 limit -> recompute chain
      0.05 -> 0.025 -> 0.0125 -> 0.00625 (3 retries), then 5.303's rule,
      which the decaying charge rate keeps inside the limit.
  V0  the same time block WITHOUT stepAgain     the violation is visible in
      the states (first step's dp > pressure), the march is 5.303's.
  V2  stepAgain armed on a dt that already fits  the states are bit for bit
      the ones the unarmed case prints (no recompute fires).
  V3  cfl only, dtMax above the Courant rule     every step overshoots the
      rule at dtMax, recomputes once to the Courant fit, repeats.
  V4  mass only, a thin inventory                the first step's flux is a
      quarter of the slug -> two shrinks to fit.

plus the refusals: `stepAgain` with no adaptive criterion, `stepAgainShrink`
outside (0,1) and `stepAgainMax` below 1 are all rejected with naming
messages.

usage: check_transient_step_again.py <solver> <case>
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
L, D = 5.0, 0.01
AREA = math.pi * D * D / 4.0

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


def resistance():
    return 128.0 * MU * L / (math.pi * D ** 4)


def inertance():
    return RHO * L / AREA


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
    recomputes = None
    m = re.search(r"recomputes=(\d+)", out)
    if m:
        recomputes = int(m.group(1))
    return ts, ps, alphas, qs, steps, recomputes


def solve_step(h, q1p, q2p, pMp):
    """The implicit-Euler rows for Fill (A->M), Drain (M->B), node M."""
    R, I = resistance(), inertance()
    C = VOL_M / (K_M * h)
    a = [[I / h + R, 0.0, 1.0],
         [0.0, I / h + R, -1.0],
         [-1.0, 1.0, C]]
    b = [I / h * q1p + P_A, I / h * q2p - P_B, C * pMp + SRC]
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


def accepts(h, q1, q2, pM, vL, pMp, cfl, dpMax, massF):
    """The kernel's acceptance test on the solved step."""
    if cfl > 0:
        for q in (q1, q2):
            if abs(q) > 0 and h * abs(q) > cfl * L * AREA:
                return False
    if dpMax > 0 and abs(pM - pMp) > dpMax:
        return False
    if massF > 0 and vL > 0:
        aM = vL / VOL_M
        dV = h * (SRC - q2 * aM)
        if abs(dV) > massF * vL:
            return False
    return True


def march(text, dt, end, cfl, dpMax, preF, massF, dtMin, dtMax, p0M, lf0,
          shrink, maxRetries):
    """Re-derive the whole schedule (with the recompute loop) and compare."""
    rc, out = run_case(text)
    require(rc == 0, f"variant ran (rc={rc})")
    if rc != 0:
        return None
    ts, ps, alphas, qs, steps, recomputes = parse(out)
    require(steps is not None and steps == len(ts) - 1,
            f"steps={steps} equals the number of t rows")
    require(abs(ts[-1] - end) < 1e-12, "the final t lands on endTime exactly")
    q1p = q2p = 0.0
    pMp, vL = p0M, lf0 * VOL_M
    n = 0
    dtCur = dt
    t = 0.0
    totalRetries = 0
    hs = []
    while t < end - 1e-12:
        rest = end - t
        h = rest if rest <= dtCur else dtCur
        tries = 0
        while True:
            q1, q2, pM = solve_step(h, q1p, q2p, pMp)
            if accepts(h, q1, q2, pM, vL, pMp, cfl, dpMax, massF) \
               or h <= dtMin or tries >= maxRetries:
                break
            h = max(h * shrink, dtMin)
            tries += 1
        totalRetries += tries
        aM = vL / VOL_M
        vL2 = vL + h * (SRC - q2 * aM)
        dpRate = (pM - pMp) / h
        dvLRate = (vL2 - vL) / h
        budgets = []
        if cfl > 0:
            fastest = None
            for q in (q1, q2):
                if abs(q) > 0:
                    b = L * AREA / abs(q)
                    fastest = b if fastest is None else min(fastest, b)
            if fastest is not None:
                budgets.append(cfl * fastest)
        if dpMax > 0 and abs(dpRate) > 0:
            budgets.append(preF * dpMax / abs(dpRate))
        if massF > 0 and vL2 > 0 and abs(dvLRate) > 0:
            budgets.append(massF * vL2 / abs(dvLRate))
        raw = min(budgets) if budgets else dtMax
        dtCur = min(max(raw, dtMin), dtMax)
        hs.append(h)
        require(rel(pM, ps["M"][n + 1]) < 1e-6 and
                rel(q1, qs["Fill"][n + 1]) < 1e-6 and
                rel(q2, qs["Drain"][n + 1]) < 1e-6,
                f"state {n + 1} re-derives from the rows with h={h:g}") \
            if n < 3 or n == len(ts) - 2 else None
        q1p, q2p, pMp, vL = q1, q2, pM, vL2
        t = end if h == rest else t + h
        n += 1
    require(n == steps, f"the re-derived schedule has {n} steps = printed {steps}")
    if maxRetries > 0:
        require(recomputes == totalRetries,
                f"the journal counts {recomputes} recomputes = re-derived "
                f"{totalRetries}")
    else:
        require(recomputes is None, "the unarmed march prints no journal line")
    return hs, totalRetries, ps, ts


def base_text():
    with open(CASE) as f:
        return f.read()


def sub_time(text, time_block):
    return re.sub(r"(?m)^time\s*\{[^}]*\}", "time\n{\n" + time_block + "\n}",
                  text, count=1)


BASE = base_text()

# ---- V1: the case itself -- pressure budget, dt above it -----------------
res = march(BASE, 0.05, 0.5, 0.0, 4.0e3, 0.8, 0.0, 0.0005, 0.02,
            1.0e5, 0.5, 0.5, 4)
if res:
    hs, totalRetries, ps, ts = res
    require(abs(hs[0] - 0.00625) < 1e-12,
            f"V1: the first step recomputed 0.05 -> 0.00625 (got {hs[0]:g})")
    require(totalRetries == 3,
            f"V1: exactly the first step's chain fired (got {totalRetries})")
    rc, out = run_case(BASE)
    require("transient recompute: step 1 dt 0.05 -> 0.00625 retries 3" in out,
            "V1: the journal prints the shrink chain")
    require("transient recompute: shrink 0.5 max 4" in out,
            "V1: the rule is announced")
    # every committed step fits the budget: no |dp| above pressure anywhere
    dp = [abs(b - a) for a, b in zip(ps["M"], ps["M"][1:])]
    hdp = [d for d, h in zip(dp, hs)]
    require(all(d <= 4.0e3 * (1 + 1e-9) for d in hdp),
            "V1: every committed step's pressure change is inside the budget")

# ---- V0: the same block without the key -- 5.303, violation visible ------
v0 = sub_time(BASE, "dt 0.05;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    pressure 4.0e3;\n    preFactor 0.8;\n"
                    "    dtMin 0.0005;\n    dtMax 0.02;")
rc, out = run_case(v0)
require(rc == 0, "V0 (no stepAgain) ran")
require("transient recompute" not in out,
        "V0 prints no recompute lines at all")
ts0, ps0, _, _, steps0, _ = parse(out)
require(ps0["M"][1] - 1.0e5 > 4.0e3,
        "V0: the first step's dp (2.8e4) rides past the budget the key "
        "would have caught")
res0 = march(v0, 0.05, 0.5, 0.0, 4.0e3, 0.8, 0.0, 0.0005, 0.02,
             1.0e5, 0.5, 0.5, 0)
require(res0 is not None, "V0: the unarmed schedule re-derives (maxRetries=0)")

# ---- V2: armed on a dt that already fits -- bit-identical states ----------
fit = "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n    pressure 4.0e3;\n" \
      "    preFactor 0.8;\n    dtMin 0.0005;\n    dtMax 0.02;"
v2 = sub_time(BASE, fit + "\n    stepAgain 1;")
v2plain = sub_time(BASE, fit)
rc2, out2 = run_case(v2)
rcp, outp = run_case(v2plain)
require(rc2 == 0 and rcp == 0, "V2: both runs succeeded")


def state_lines(out):
    return [l for l in out.splitlines()
            if re.search(r"\[chflow\] (t |node |pipe )", l)]


require(state_lines(out2) == state_lines(outp),
        "V2: an armed march whose dt fits prints the very states the unarmed "
        "one printed")
require("recomputes=0" in out2, "V2: no recompute fired")

# ---- V3: cfl only, the ceiling overshoots every step ----------------------
v3 = sub_time(BASE, "dt 0.2;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.02;\n    dtMin 0.0001;\n    dtMax 0.2;\n"
                    "    stepAgain 1;\n    stepAgainShrink 0.5;\n"
                    "    stepAgainMax 4;")
res3 = march(v3, 0.2, 0.5, 0.02, 0.0, 0.8, 0.0, 0.0001, 0.2,
             1.0e5, 0.5, 0.5, 4)
if res3:
    hs3, total3, _, _ = res3
    require(total3 >= 2, f"V3: the ceiling-bound march recomputes "
            f"(got {total3})")
    require(all(h <= 0.2 for h in hs3),
            "V3: no committed step exceeds the offered ceiling")

# ---- V4: mass only, a thin inventory -------------------------------------
v4 = sub_time(BASE, "dt 0.05;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    massFactor 0.05;\n    dtMin 0.0005;\n"
                    "    dtMax 0.02;\n    stepAgain 1;\n"
                    "    stepAgainShrink 0.5;\n    stepAgainMax 4;")
v4 = v4.replace("liquidFraction 0.5;", "liquidFraction 0.002;")
res4 = march(v4, 0.05, 0.5, 0.0, 0.0, 0.8, 0.05, 0.0005, 0.02,
             1.0e5, 0.002, 0.5, 4)
if res4:
    hs4, total4, _, _ = res4
    require(abs(hs4[0] - 0.0125) < 1e-12,
            f"V4: the thin slug halved twice (0.05 -> 0.0125, got {hs4[0]:g})")
    require(total4 >= 2, f"V4: the mass criterion fired (recomputes "
            f"{total4})")

# ---- refusals -------------------------------------------------------------
bad = [
    ("dt 0.002;\n    endTime 0.5;\n    stepAgain 1;",
     "stepAgain needs an adaptive criterion"),
    ("dt 0.002;\n    endTime 0.5;\n    pressure 4.0e3;\n    stepAgain 1;\n"
     "    stepAgainShrink 1.0;",
     "stepAgainShrink must be in (0,1)"),
    ("dt 0.002;\n    endTime 0.5;\n    pressure 4.0e3;\n    stepAgain 1;\n"
     "    stepAgainShrink 0;",
     "stepAgainShrink must be in (0,1)"),
    ("dt 0.002;\n    endTime 0.5;\n    pressure 4.0e3;\n    stepAgain 1;\n"
     "    stepAgainMax 0;",
     "stepAgainMax must be at least 1"),
]
for block, msg in bad:
    rc, out = run_case(sub_time(BASE, block))
    require(rc != 0 and msg in out, f"refused: {msg!r}")

print()
if failures:
    print(f"FAIL: {len(failures)} criteria failed")
    sys.exit(1)
print("PASS: RUNTIMESTEPAGAIN recomputes an unsatisfactory first-stage step "
      "and leaves every satisfied march bit for bit")
