#!/usr/bin/env python3
"""5.667 (P2): Crank-Nicolson theta-method time-order witness.

Before this increment the scalar transport app took a single backward-Euler
step (ddt Euler) or a steady solve; the ddt whitelist knew only steady/Euler/
backward and `grep -c crank src/3d` was zero. A case could not ask for a
second-order, A-stable time integrator on the scalar equation.

This checker proves, on a half-cosine mode cos(pi x) in a closed 1D box with
zero-gradient ends (pure diffusion D=1, analytic decay cos(pi x) exp(-pi^2 t)):

  A. CRANK-NICOLSON IS SECOND ORDER IN TIME. A dt/2 ladder at fixed total time
     T_end=0.05 (offCentering 0.5): successive refinement differences quarter,
     observed order log2(d1/d2) ~ 2.0, and the two Richardson extrapolations
     (p=2) agree to round-off.
  B. BACKWARD EULER IS FIRST ORDER. The same ladder at offCentering 0 halves
     the differences, observed order ~ 1.0 -- the contrast that makes A a
     measurement, not a tautology.
  C. CN IS MORE ACCURATE AT THE SAME dt. At the base dt the CN answer is closer
     to the analytic decay than Euler, and the fine-dt CN answer matches the
     analytic cos(pi x0) exp(-pi^2 T_end) to the spatial truncation floor.
  D. LOUD REFUSALS. offCentering>0.5 (anti-diffusive), missing transient block,
     unknown transient key, bad initialMode type, non-positive steps.

Usage: check_crank_nicolson.py <exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="chflow-cn-")
T_END = 0.05
PI = math.pi
FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL:", msg)


def set_transient(text, dt, oc):
    steps = int(round(T_END / dt))
    text = re.sub(r"(steps\s+)[\d.]+;", r"\g<1>%d;" % steps, text)
    text = re.sub(r"(deltaT\s+)[\d.eE+-]+;", r"\g<1>%g;" % dt, text)
    text = re.sub(r"(offCentering\s+)[\d.eE+-]+;", r"\g<1>%g;" % oc, text)
    return text


def run(text, tag, expect_zero=True):
    p = os.path.join(TMP, tag + ".dict")
    open(p, "w").write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, timeout=120)
    if expect_zero and r.returncode != 0:
        fail("%s: exit %d\n%s" % (tag, r.returncode, r.stdout[-800:] + r.stderr[-800:]))
    return r


def cell0(r):
    m = re.search(r"T\[cell 0\] = ([\-\d.eE+]+)", r.stdout)
    if not m:
        fail("no T[cell 0] in output:\n" + r.stdout[-500:])
        return float("nan")
    return float(m.group(1))


def order(d1, d2):
    return math.log2(d1 / d2)


# analytic continuum decay at cell 0 centre x0 = 0.5/40 = 0.0125
x0 = 0.5 / 40.0
analytic = math.cos(PI * x0) * math.exp(-PI * PI * T_END)

# ---- A. Crank-Nicolson second order ----
print("A. CrankNicolson (offCentering 0.5) dt/2 ladder, observed order ~2")
cn = []
for dt in (0.01, 0.005, 0.0025, 0.00125):
    r = run(set_transient(BASE, dt, 0.5), "cn_%g" % dt)
    cn.append(cell0(r))
d1, d2, d3 = abs(cn[0] - cn[1]), abs(cn[1] - cn[2]), abs(cn[2] - cn[3])
p1, p2 = order(d1, d2), order(d2, d3)
print("   CN values:", ["%.8f" % v for v in cn])
print("   diffs %.3e %.3e %.3e  orders %.3f %.3f" % (d1, d2, d3, p1, p2))
if not (1.85 < p1 < 2.15 and 1.85 < p2 < 2.15):
    fail("A: CN observed orders %.3f/%.3f not ~2" % (p1, p2))
# Richardson p=2 extrapolations agree
ext1 = cn[1] + (cn[1] - cn[0]) / 3.0
ext2 = cn[2] + (cn[2] - cn[1]) / 3.0
print("   Richardson limits %.10f %.10f (diff %.2e)" % (ext1, ext2, abs(ext1 - ext2)))
if abs(ext1 - ext2) > 1e-6:
    fail("A: CN Richardson limits disagree %.2e" % abs(ext1 - ext2))

# ---- B. Backward Euler first order ----
print("B. backward Euler (offCentering 0) dt/2 ladder, observed order ~1")
eu = []
for dt in (0.01, 0.005, 0.0025, 0.00125):
    r = run(set_transient(BASE, dt, 0.0), "eu_%g" % dt)
    eu.append(cell0(r))
e1, e2, e3 = abs(eu[0] - eu[1]), abs(eu[1] - eu[2]), abs(eu[2] - eu[3])
q1, q2 = order(e1, e2), order(e2, e3)
print("   Euler values:", ["%.8f" % v for v in eu])
print("   diffs %.3e %.3e %.3e  orders %.3f %.3f" % (e1, e2, e3, q1, q2))
if not (0.85 < q1 < 1.15 and 0.85 < q2 < 1.15):
    fail("B: Euler observed orders %.3f/%.3f not ~1" % (q1, q2))

# ---- C. CN more accurate at same dt; fine CN matches analytic ----
print("C. accuracy: analytic %.8f" % analytic)
err_cn_base = abs(cn[0] - analytic)
err_eu_base = abs(eu[0] - analytic)
err_cn_fine = abs(cn[3] - analytic)
print("   |CN(dt)-analytic|=%.3e  |Euler(dt)-analytic|=%.3e  |CN(fine)-analytic|=%.3e"
      % (err_cn_base, err_eu_base, err_cn_fine))
if err_cn_base >= err_eu_base:
    fail("C: CN base error %.3e not smaller than Euler %.3e" % (err_cn_base, err_eu_base))
if err_cn_fine > 5e-4:
    fail("C: fine CN error %.3e exceeds spatial floor" % err_cn_fine)

# ---- D. loud refusals ----
print("D. loud refusals")
bad = []
bad.append(("offCentering>0.5", re.sub(r"(offCentering\s+)[\d.]+;", r"\g<1>0.7;", BASE)))
bad.append(("no transient", re.sub(r"transient\s*\{[^}]*\}", "", BASE)))
bad.append(("unknown transient key", BASE.replace("offCentering 0.5;",
                                                  "offCentering 0.5; bogus 1;")))
bad.append(("bad initialMode type", BASE.replace("type cosine;", "type sine;")))
bad.append(("non-positive steps", BASE.replace("steps 5;", "steps 0;")))
for name, text in bad:
    r = run(text, "refuse_" + re.sub(r"\W", "_", name), expect_zero=False)
    if r.returncode == 0:
        fail("D: '%s' was accepted (should refuse)" % name)
    else:
        print("   refused '%s' (exit %d)" % (name, r.returncode))

if FAILS:
    print("\n%d CHECK(S) FAILED" % len(FAILS))
    sys.exit(1)
print("\nALL CRANK-NICOLSON CHECKS PASSED")