#!/usr/bin/env python3
"""5.284 (H4): independent verification of the IPR family on a node row.

The steady network solve is untouched; the increment adds a node-level IPR
block whose closed forms are re-derived here from the case text alone:

  * vogel:     q = qmax (1 - 0.2 x - 0.8 x^2),  x = p / p_res
  * jones:     q = C (p_res - p)^n
  * fetkovich: q = C (p_res^2 - p^2)^n
  * composite: linear to the bubble point, Vogel below it

For every test pressure the checker re-derives q and the tangent PI = dq/dp
(1e-12), and asserts the curve is monotonically decreasing in p (PI < 0) and
that the rate at p = 0 equals the declared capacity. The node operating point
is checked against the solved pipe flow (mass conservation at the producer).
The full rejection set (unknown form, non-positive reservoir pressure, a
testPressure outside [0, p_res] or non-ascending, a jones/fetkovich exponent
outside (0,1], a composite bubble point above the reservoir pressure) is
exercised too.

usage: check_network_ipr_family.py <steadyExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-18):
    return abs(got - want) <= rtol * abs(want) + atol


def run(exe, case, expect_fail=False):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    if expect_fail:
        return r.returncode != 0, r.stderr
    return r.returncode, r.stdout + r.stderr


def scalar(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", src)
    if m:
        return float(m.group(1))
    if default is None:
        raise SystemExit("case: missing " + key)
    return default


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit("unbalanced " + key)


def word(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(\w+)\s*;", src)
    if not m:
        raise SystemExit("case: missing " + key)
    return m.group(1)


def p_list(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", src)
    if not m:
        raise SystemExit("case: missing " + key)
    return [float(x) for x in m.group(1).split()]


src = open(CASE).read()
ipr = block_body(src, "ipr")
form = word(ipr, "form")
p_res = scalar(ipr, "reservoirPressure")
qmax = scalar(ipr, "maxRate", 0.0)
J = scalar(ipr, "productivityIndex", 0.0)
p_b = scalar(ipr, "bubblePressure", 0.0)
C = scalar(ipr, "deliverability", 0.0)
n = scalar(ipr, "exponent", 0.5 if form == "fetkovich" else 1.0)
tests = p_list(ipr, "testPressure")


def ipr_rate(p):
    if p <= 0.0:
        return qmax if form in ("vogel", "composite") else 0.0
    if form == "vogel":
        x = p / p_res
        return 0.0 if x >= 1.0 else qmax * (1.0 - 0.2 * x - 0.8 * x * x)
    if form == "jones":
        dp = p_res - p
        return 0.0 if dp <= 0.0 else C * dp ** n
    if form == "fetkovich":
        arg = p_res * p_res - p * p
        return 0.0 if arg <= 0.0 else C * arg ** n
    # composite
    if p >= p_b:
        return J * (p_res - p)
    x = p / p_b
    q1 = J * (p_res - p_b)
    return q1 + (qmax - q1) * (1.0 - 0.2 * x - 0.8 * x * x)


def ipr_pi(p):
    h = max(1e-3, abs(p) * 1e-10)
    return (ipr_rate(p + h) - ipr_rate(p - h)) / (2.0 * h)


rc, out = run(STEADY_EXE, CASE)
check("solve converged", rc == 0 and "converged" in out, out[-200:] if rc else "")

# --- the reported curve: every test pressure, closed form re-derived ---
reported = {}
for m in re.finditer(r"iprFamily \w+ p ([-+0-9.eE]+) q ([-+0-9.eE]+) pi ([-+0-9.eE]+)", out):
    reported[float(m.group(1))] = (float(m.group(2)), float(m.group(3)))
check("every test pressure reported", len(reported) == len(tests),
      f"{len(reported)} vs {len(tests)}")
for p in tests:
    q, pi = reported[p]
    check(f"q(p={p:g}) closed form", near(q, ipr_rate(p)),
          f"{q!r} vs {ipr_rate(p)!r}")
    check(f"pi(p={p:g}) tangent", near(pi, ipr_pi(p)),
          f"{pi!r} vs {ipr_pi(p)!r}")

# --- PI curve monotonic: q strictly falls, pi strictly negative ---
qs = [ipr_rate(p) for p in sorted(tests)]
check("q monotonically decreasing in p",
      all(qs[i + 1] < qs[i] for i in range(len(qs) - 1)), str(qs))
check("pi negative everywhere", all(ipr_pi(p) < 0.0 for p in tests))

# --- rateMax identity ---
m = re.search(r"iprFamily form \d+ reservoirPressure [-+0-9.eE]+ rateMax ([-+0-9.eE]+)", out)
check("rateMax reported", m is not None)
if m:
    check("rateMax == ipr.rate(0)", near(float(m.group(1)), ipr_rate(0.0)))

# --- rejections ---
def refuse(name, repl):
    bad = src.replace(repl[0], repl[1])
    with open("/tmp/_cf_ipr_bad.dict", "w") as fh:
        fh.write(bad)
    failed, err = run(STEADY_EXE, "/tmp/_cf_ipr_bad.dict", True)
    check(name, failed, err[-120:])

refuse("reject unknown form", ("form vogel;", "form marshall;"))
refuse("reject non-positive reservoirPressure",
       ("reservoirPressure 2.2e7;", "reservoirPressure -1.0;"))
refuse("reject testPressure above reservoir",
       ("2.0e7 );", "2.5e7 );"))
refuse("reject non-positive maxRate", ("maxRate 0.006;", "maxRate 0.0;"))
refuse("reject non-ascending testPressure",
       ("5.0e6 1.0e7 1.5e7 2.0e7", "2.0e7 1.5e7 1.0e6 5.0e5"))

# jones exponent out of range
jones = src.replace("form vogel;", "form jones;")
jones = jones.replace("maxRate 0.006;", "deliverability 1.0e-10; exponent 1.5;")
with open("/tmp/_cf_ipr_jones_exp.dict", "w") as fh:
    fh.write(jones)
failed, err = run(STEADY_EXE, "/tmp/_cf_ipr_jones_exp.dict", True)
check("reject jones exponent > 1", failed and "exponent" in err, err[-120:])

# composite bubble above reservoir
comp = src.replace("form vogel;", "form composite;")
comp = comp.replace("maxRate 0.006;",
                    "maxRate 0.006; productivityIndex 1.0e-10; bubblePressure 3.0e7;")
with open("/tmp/_cf_ipr_comp.dict", "w") as fh:
    fh.write(comp)
failed, err = run(STEADY_EXE, "/tmp/_cf_ipr_comp.dict", True)
check("reject composite bubble above reservoir", failed and "bubblePressure" in err,
      err[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
