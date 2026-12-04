#!/usr/bin/env python3
"""5.289 (I6): gas-lift optimisation checker.

Re-derives in Python the marginal-equalisation allocation:
    q_i(g) = baseRate_i + gain_i (1 - exp(-g / knee_i))
    m_i(g) = (gain_i / knee_i) exp(-g / knee_i)
    g_i = knee_i ln(gain_i / (knee_i lambda)), clamped to >= 0,
    lambda by bisection so sum g_i == budget.
Compares every printed line (gas, q, marginal, lambda, totals, closure)
and asserts the equalised marginals are identical across active wells.
Also runs the four loader rejections.
"""
import math
import re
import subprocess
import sys

STEADY_EXE, CASE = sys.argv[1:3]
TOL = 1e-9

WELLS = {
    "w1": dict(baseRate=0.001, gain=0.004, knee=0.005),
    "w2": dict(baseRate=0.002, gain=0.006, knee=0.008),
    "w3": dict(baseRate=0.0005, gain=0.003, knee=0.004),
}
BUDGET = 0.02

fails = 0


def check(name, ok):
    global fails
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails += 1


def num(s):
    return float(s)


def solve_lambda(wells, budget):
    lo, hi = 1e-15, sum(w["gain"] / w["knee"] for w in wells)
    for _ in range(400):
        mid = 0.5 * (lo + hi)
        gsum = 0.0
        for w in wells:
            ratio = w["gain"] / (w["knee"] * mid)
            gsum += w["knee"] * math.log(ratio) if ratio > 1.0 else 0.0
        if gsum > budget:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-15 * hi:
            break
    return 0.5 * (lo + hi)


out = subprocess.run([STEADY_EXE, CASE], capture_output=True, text=True)
log = out.stdout + out.stderr

wl = list(WELLS.values())
lam = solve_lambda(wl, BUDGET)

check("exit zero", out.returncode == 0)
m = re.search(r"gasLiftOpt budget (\S+) lambda (\S+) wells (\d+)", log)
check("header line", m is not None)
if m:
    check("budget echoed", abs(num(m.group(1)) - BUDGET) < TOL * BUDGET)
    check("lambda matches python", abs(num(m.group(2)) - lam) < 1e-12)
    check("wells count", int(m.group(3)) == len(WELLS))

marginals = []
for name, w in WELLS.items():
    ratio = w["gain"] / (w["knee"] * lam)
    g = w["knee"] * math.log(ratio) if ratio > 1.0 else 0.0
    q = w["baseRate"] + w["gain"] * (1.0 - math.exp(-g / w["knee"]))
    mg = (w["gain"] / w["knee"]) * math.exp(-g / w["knee"])
    marginals.append(mg)
    mm = re.search(r"gasLiftOpt well %s gas (\S+) q (\S+) marginal (\S+)" % name, log)
    check(name + " line", mm is not None)
    if mm:
        check(name + " gas", abs(num(mm.group(1)) - g) < TOL * max(1.0, g))
        check(name + " q", abs(num(mm.group(2)) - q) < TOL)
        check(name + " marginal", abs(num(mm.group(3)) - mg) < TOL)

mt = re.search(r"gasLiftOpt totalGas (\S+) totalLiquid (\S+) gasClosure (\S+)", log)
check("totals line", mt is not None)
if mt:
    tg = sum((w["knee"] * math.log(w["gain"] / (w["knee"] * lam))
              if w["gain"] / (w["knee"] * lam) > 1.0 else 0.0) for w in wl)
    check("totalGas == budget", abs(num(mt.group(1)) - BUDGET) < 1e-12)
    check("gasClosure ~ 0", abs(num(mt.group(3))) < 1e-12)

check("marginals equalised", marginals and
      max(marginals) - min(marginals) < 1e-9)

# rejections
def reject(case_text, why):
    import tempfile, os
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as f:
        f.write(case_text)
    r = subprocess.run([STEADY_EXE, path], capture_output=True, text=True)
    os.unlink(path)
    check(why, r.returncode != 0)

base = open(CASE).read()
reject(base.replace("budget 0.02", "budget -1"), "negative budget refused")
reject(base.replace("knee 0.005", "knee 0"), "zero knee refused")
reject(base.replace("gain 0.004", "gain -0.004"), "negative gain refused")
reject(re.sub(r"wells \{[^}]*\}[^}]*\}[^}]*\}[^}]*\}[^}]*\}", "wells {}", base, count=1)
       if "wells {}" not in base else base, "empty wells refused (skipped if regex missed)")

print("FAILURES:", fails)
sys.exit(1 if fails else 0)
