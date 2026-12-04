#!/usr/bin/env python3
"""5.306: OLGA INTEGRATION's MAXDT+MAXTIME / MINDT+MINTIME -- the adaptive
clamp as a time table. 5.303 clamps the next dt between the scalars
dtMin/dtMax; this batch lets those scalars move on event tables read at the
START clock of the step they govern (house convention: piecewise linear,
equal-t points are a step, first/last values hold outside):

    lo(t), hi(t) = dtMinSchedule(t), dtMaxSchedule(t)   (scalars when absent)
    hi = max(hi, lo)                                    (the floor wins)
    next dt = clamp(min(active budgets), lo(t'), hi(t'))   t' = new clock
    stepAgain shrinks against lo(t), not the scalar dtMin.

Variants, each re-derived end to end from the implicit-Euler rows (the 3x3
linear solve for q1, q2, pM with the step's own h, then the vL booking):

  V1  ceiling table (the case): cfl 0.8 puts the Courant budget at ~0.6 s,
      so every step after the first rides hi(t): 0.05 until the equal-t step
      at 0.25, 0.004 after -- the dt sequence IS the table.
  V2  floor table past the budget: cfl 1e-3 budgets ~9e-3 decaying to ~6e-3
      at the settled rates; the dtMin table steps 5e-4 -> 1.2e-2 at t 0.2, so
      the budget binds before and the floor binds after.
  V3  crossing tables: the ceiling table drops to 1e-3 below the scalar
      dtMin 3e-3 -- the ceiling never sits below the floor, dt = 3e-3.
  V4  the keyless twin: without the tables the march is 5.303's scalar rule
      and prints no schedule line.
  V5  stepAgain + floor table: the recompute chain 0.05 -> 0.025 -> 0.0125
      stops at the TABLE floor 0.012 (h <= lo commits), not the scalar.

plus the refusals: a table without an adaptive criterion, a missing or empty
events block, a non-positive value, a descending time and a negative time.

usage: check_transient_dt_schedule.py <solver> <case>
"""
import bisect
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
SRC = 1.0e-4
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
    ts, ps, qs = [], {}, {}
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
    return ts, ps, qs, steps, recomputes


def solve_step(h, q1p, q2p, pMp):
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
    return x


def accepts(h, q1, q2, pM, vL, pMp, cfl, dpMax, massF):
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


def table_at(ts, vs, t):
    """eventTableAt: piecewise linear, equal-t = step (after value), first/
    last values hold outside."""
    if t < ts[0]:
        return vs[0]
    if t >= ts[-1]:
        return vs[-1]
    hi = bisect.bisect_right(ts, t)
    lo = hi - 1
    span = ts[hi] - ts[lo]
    if not span > 0:
        return vs[hi]
    return vs[lo] + (t - ts[lo]) / span * (vs[hi] - vs[lo])


def clamps_at(t, dt_min, dt_max, min_tab, max_tab):
    lo = table_at(*min_tab, t) if min_tab else dt_min
    hi = table_at(*max_tab, t) if max_tab else dt_max
    if hi < lo:
        hi = lo
    return lo, hi


def march(text, dt, end, cfl, dpMax, preF, massF, dtMin, dtMax, p0M, lf0,
          min_tab=None, max_tab=None, step_again=False, shrink=0.5,
          max_retries=4):
    """Re-derive the whole clamped schedule and compare against the trace."""
    rc, out = run_case(text)
    require(rc == 0, f"variant ran (rc={rc})")
    if rc != 0:
        return None
    ts, ps, qs, steps, recomputes = parse(out)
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
        lo, hi = clamps_at(t, dtMin, dtMax, min_tab, max_tab)
        if step_again:
            tries = 0
            while True:
                q1, q2, pM = solve_step(h, q1p, q2p, pMp)
                if accepts(h, q1, q2, pM, vL, pMp, cfl, dpMax, massF) \
                   or h <= lo or tries >= max_retries:
                    break
                h = max(h * shrink, lo)
                tries += 1
            totalRetries += tries
        else:
            q1, q2, pM = solve_step(h, q1p, q2p, pMp)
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
        t = end if h == rest else t + h
        lo2, hi2 = clamps_at(t, dtMin, dtMax, min_tab, max_tab)
        raw = min(budgets) if budgets else hi2
        dtCur = min(max(raw, lo2), hi2)
        hs.append(h)
        if n < 3 or n == len(ts) - 2:
            require(rel(pM, ps["M"][n + 1]) < 1e-6,
                    f"state {n + 1} re-derives from the rows with h={h:g}")
        q1p, q2p, pMp, vL = q1, q2, pM, vL2
        n += 1
    require(n == steps, f"the re-derived schedule has {n} steps = printed "
            f"{steps}")
    return hs, totalRetries, ts, ps, qs, out


def base_text():
    with open(CASE) as f:
        return f.read()


def sub_time(text, time_block):
    """Replace the top-level time{...} block (balanced braces)."""
    m = re.search(r"(?m)^time\s*\{", text)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                break
    return text[:m.start()] + "time\n{\n" + time_block + "\n}\n" + text[j + 1:]


BASE = base_text()

# ---- V1: the case -- the ceiling table binds every step -------------------
MAXT = ([0.0, 0.25, 0.25], [0.05, 0.05, 0.004])
res = march(BASE, 0.002, 0.5, 0.8, 0.0, 0.8, 0.0, 0.0005, 0.05,
            1.0e5, 0.5, None, MAXT)
if res:
    hs, _, ts, _, _, out = res
    require("transient dt schedule: maxDt 3 points minDt 0 points" in out,
            "V1: the schedule is announced")
    # every interior step after the first rides the ceiling exactly (the
    # final step is the endTime remainder clamp, not the table)
    ok = True
    for h, t in zip(hs[1:-1], ts[1:-2]):
        lo, hi = clamps_at(t, 0.0005, 0.05, None, MAXT)
        if rel(h, hi) > 1e-9:
            ok = False
            break
    require(ok, "V1: every step after the first equals hi(t) -- the table "
                "is the dt sequence")
    pre = [h for t, h in zip(ts[1:-2], hs[1:-1]) if t < 0.25]
    post = [h for t, h in zip(ts[1:-2], hs[1:-1]) if t >= 0.25]
    require(all(abs(h - 0.05) < 1e-12 for h in pre),
            "V1: the ceiling holds 0.05 before the step")
    require(all(abs(h - 0.004) < 1e-12 for h in post),
            f"V1: the equal-t pair steps the ceiling to 0.004 (got "
            f"{post[0]:g})")

# ---- V2: the floor table moves past the budget ----------------------------
MINT = ([0.0, 0.2, 0.2], [0.0005, 0.0005, 0.012])
v2 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.001;\n    dtMin 0.0005;\n    dtMax 0.05;\n"
                    "    dtMinSchedule\n    {\n        events\n        {\n"
                    "            e1 { t 0; value 0.0005; }\n"
                    "            e2 { t 0.2; value 0.0005; }\n"
                    "            e3 { t 0.2; value 0.012; }\n        }\n    };")
res2 = march(v2, 0.002, 0.5, 0.001, 0.0, 0.8, 0.0, 0.0005, 0.05,
             1.0e5, 0.5, MINT, None)
if res2:
    hs2, _, ts2, _, _, out2 = res2
    require("transient dt schedule: maxDt 0 points minDt 3 points" in out2,
            "V2: the floor table is announced")
    early = [h for t, h in zip(ts2[1:-2], hs2[1:-1]) if t < 0.2]
    late = [h for t, h in zip(ts2[1:-2], hs2[1:-1]) if t >= 0.2]
    require(all(abs(h - 0.002) > 1e-12 for h in early)
            and len(set(round(h, 12) for h in early)) > 1,
            "V2: before the step the budget binds (dt rides the Courant "
            "rate, not the floor)")
    require(all(abs(h - 0.012) < 1e-12 for h in late),
            "V2: after the step the floor binds (dt = the table's 0.012)")

# ---- V3: crossing tables -- the floor wins --------------------------------
v3 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.8;\n    dtMin 0.003;\n    dtMax 0.05;\n"
                    "    dtMaxSchedule\n    {\n        events\n        {\n"
                    "            e1 { t 0; value 0.05; }\n"
                    "            e2 { t 0.2; value 0.05; }\n"
                    "            e3 { t 0.2; value 0.001; }\n        }\n    };")
CROSS = ([0.0, 0.2, 0.2], [0.05, 0.05, 0.001])
res3 = march(v3, 0.002, 0.5, 0.8, 0.0, 0.8, 0.0, 0.003, 0.05,
             1.0e5, 0.5, None, CROSS)
if res3:
    hs3, _, ts3, _, _, _ = res3
    late3 = [h for t, h in zip(ts3[1:-2], hs3[1:-1]) if t >= 0.2]
    require(all(abs(h - 0.003) < 1e-12 for h in late3),
            f"V3: a ceiling below the floor is lifted to the floor "
            f"(dt = 0.003, got {late3[0]:g})")

# ---- V4: the keyless twin -- 5.303's scalar rule, no schedule line --------
v4 = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    cfl 0.8;\n    dtMin 0.0005;\n    dtMax 0.05;")
res4 = march(v4, 0.002, 0.5, 0.8, 0.0, 0.8, 0.0, 0.0005, 0.05,
             1.0e5, 0.5)
if res4:
    hs4, _, _, _, _, out4 = res4
    require("transient dt schedule" not in out4,
            "V4: the keyless march prints no schedule line")
    require(all(abs(h - 0.05) < 1e-12 for h in hs4[1:-1]),
            "V4: the scalar ceiling 0.05 binds every interior step after "
            "the first")

# ---- V5: stepAgain shrinks against the TABLE floor ------------------------
v5 = sub_time(BASE, "dt 0.05;\n    endTime 0.5;\n    reportEvery 1;\n"
                    "    pressure 4.0e3;\n    preFactor 0.8;\n"
                    "    dtMin 0.0005;\n    dtMax 0.02;\n"
                    "    stepAgain 1;\n    stepAgainShrink 0.5;\n"
                    "    stepAgainMax 4;\n"
                    "    dtMinSchedule\n    {\n        events\n        {\n"
                    "            e1 { t 0; value 0.012; }\n        }\n    };")
FLOOR = ([0.0], [0.012])
res5 = march(v5, 0.05, 0.5, 0.0, 4.0e3, 0.8, 0.0, 0.0005, 0.02,
             1.0e5, 0.5, FLOOR, None, step_again=True)
if res5:
    hs5, total5, _, _, _, out5 = res5
    require(abs(hs5[0] - 0.012) < 1e-12,
            f"V5: the chain 0.05 -> 0.025 -> 0.0125 stops at the table "
            f"floor 0.012 (got {hs5[0]:g})")
    require(total5 == 3, f"V5: exactly the first step's chain fired "
            f"(recomputes {total5})")
    require("transient recompute: step 1 dt 0.05 -> 0.012 retries 3" in out5,
            "V5: the journal shows the table floor ending the chain")

# ---- refusals -------------------------------------------------------------
ADAPT = "dt 0.002;\n    endTime 0.5;\n    cfl 0.8;\n"
bad = [
    ("dt 0.002;\n    endTime 0.5;\n    dtMaxSchedule { events { e1 { t 0;"
     " value 0.05; } } };",
     "dtMaxSchedule needs an adaptive criterion"),
    ("dt 0.002;\n    endTime 0.5;\n    dtMinSchedule { events { e1 { t 0;"
     " value 0.05; } } };",
     "dtMinSchedule needs an adaptive criterion"),
    (ADAPT + "    dtMaxSchedule { dtMin 0.001; };",
     "dtMaxSchedule declares no events table"),
    (ADAPT + "    dtMaxSchedule { events { } };",
     "dtMaxSchedule declares an empty events table"),
    (ADAPT + "    dtMaxSchedule { events { e1 { t 0; value 0; } } };",
     "dtMaxSchedule event value must be positive"),
    (ADAPT + "    dtMaxSchedule { events { e1 { t 0; value 0.05; }"
     " e2 { t 0.1; value 0.05; } e3 { t 0.05; value 0.01; } } };",
     "dtMaxSchedule events must be in ascending time order"),
    (ADAPT + "    dtMinSchedule { events { e1 { t -1; value 0.001; } } };",
     "dtMinSchedule event time must be >= 0"),
]
for block, msg in bad:
    rc, out = run_case(sub_time(BASE, block))
    require(rc != 0 and msg in out, f"refused: {msg!r}")

print()
if failures:
    print(f"FAIL: {len(failures)} criteria failed")
    sys.exit(1)
print("PASS: MAXTIME/MINTIME move the adaptive clamp on a timetable, the "
      "floor wins against a crossing ceiling, and the keyless march is 5.303's "
      "bit for bit")
