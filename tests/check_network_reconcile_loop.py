#!/usr/bin/env python3
"""5.332: independent verification of the reconcile -> re-solve loop.

The 5.286 weighted-least-squares projection x = m - S A^T (A S A^T)^-1 A m
is re-derived here in pure Python from the case's declared meters, variances
and balances, and tied to the app at 1e-12 (the loop prints num17). The
re-solved network must then carry exactly the corrected rates: pipe A == x1,
pipe B == x2, pipe C == x1 + x2 == x3 (the balance closes by construction).
The raw balance violation A m and the corrected A x == 0 are re-derived too.

Assertions:
  * meter lines == Python WLS (1e-12);
  * the 5.286 report lines carry the SAME x (one implementation, no drift);
  * rawResidual == A m, reconciledResidual ~ 0;
  * re-solved pipe Q ties to x (1e-11, the 12-digit print);
  * summary converged, residual small;
  * the undeclared twin is byte-identical minus the loop lines;
  * refusals: no reconcile{}, unknown meter, unknown node, two meters on one
    node, unknown key.

usage: check_network_reconcile_loop.py <steadyExe> <caseDir>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE_DIR = sys.argv[1:3]
CASE = os.path.join(CASE_DIR, "case.dict")
TWIN = os.path.join(CASE_DIR, "caseNoLoop.dict")

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(case_path, body=None):
    if body is None:
        rc = subprocess.run([STEADY_EXE, case_path], capture_output=True,
                            text=True)
        return rc.returncode, rc.stdout + rc.stderr
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "case.dict")
        with open(p, "w") as fh:
            fh.write(body)
        rc = subprocess.run([STEADY_EXE, p], capture_output=True, text=True)
        return rc.returncode, rc.stdout + rc.stderr


def close(a, b, rel=1e-12, atol=1e-18):
    if a == b:
        return True
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), atol)


# ---- the case's declared data, parsed from the text (no hardcode drift) ----
with open(CASE) as fh:
    BODY = fh.read()

meters = {}
for m in re.finditer(r"(\w+) \{ value ([-+0-9.eE]+);\s+variance ([-+0-9.eE]+);",
                     BODY):
    meters[m.group(1)] = (float(m.group(2)), float(m.group(3)))
check("three meters parsed", len(meters) == 3, sorted(meters))
brow = re.search(r"b1 \{ m1 ([+-]?\d+); m2 ([+-]?\d+); m3 ([+-]?\d+);", BODY)
check("balance parsed", brow is not None)
A = [float(brow.group(1)), float(brow.group(2)), float(brow.group(3))]

names = list(meters)
mvec = [meters[n][0] for n in names]
svar = [meters[n][1] for n in names]
# one balance row: closed form x_k = m_k - var_k * a_k * (A m)/(A S A^T)
ASAt = sum(A[i] * svar[i] * A[i] for i in range(len(names)))
ASm = sum(A[i] * mvec[i] for i in range(len(names)))
lam = ASm / ASAt
x = [mvec[i] - svar[i] * A[i] * lam for i in range(len(names))]
X = dict(zip(names, x))

rc, out = run(CASE)
check("declared case ran", rc == 0, out[-200:] if rc else "")

# ---- 1. the loop's meter lines tie to the Python projection ----
got = {}
for m in re.finditer(r"reconcileNetwork meter (\w+) node (\w+) measured "
                     r"([-+0-9.eE]+) reconciled ([-+0-9.eE]+)", out):
    got[m.group(1)] = (m.group(2), float(m.group(3)), float(m.group(4)))
check("both mapped meters printed", set(got) == {"m1", "m2"})
for k in ("m1", "m2"):
    if k in got:
        node, meas, rec = got[k]
        check(f"{k} measured echoes the declaration", close(meas, meters[k][0]))
        check(f"{k} reconciled == Python WLS (1e-12)", close(rec, X[k]),
              f"{rec} vs {X[k]}")
check("m1 maps to S1", got.get("m1", ("",))[0] == "S1")
check("m2 maps to S2", got.get("m2", ("",))[0] == "S2")

# ---- 2. the 5.286 report carries the SAME x ----
for m in re.finditer(r"reconcile meter (\w+) measured ([-+0-9.eE]+) "
                     r"reconciled ([-+0-9.eE]+)", out):
    nm = m.group(1)
    check(f"report {nm} == loop projection bitwise",
          float(m.group(3)) == X[nm], m.group(3))

# ---- 3. balance lines ----
mb = re.search(r"reconcileNetwork balance 0 rawResidual ([-+0-9.eE]+) "
               r"reconciledResidual ([-+0-9.eE]+)", out)
check("balance line present", mb is not None)
if mb:
    check("rawResidual == A m (1e-12)", close(float(mb.group(1)), ASm))
    check("reconciledResidual ~ 0", abs(float(mb.group(2))) <= 1e-15)

# ---- 4. the re-solved network carries the corrected rates ----
q = {}
for m in re.finditer(r"reconcileNetwork pipe (\w+) Q ([-+0-9.eE]+) "
                     r"v ([-+0-9.eE]+)", out):
    q[m.group(1)] = float(m.group(2))
check("three pipe rows printed", set(q) == {"A", "B", "C"})
check("pipe A == x1 (1e-11)", close(q.get("A", 0), X["m1"], 1e-11))
check("pipe B == x2 (1e-11)", close(q.get("B", 0), X["m2"], 1e-11))
check("pipe C == x1 + x2 == x3 (1e-11)",
      close(q.get("C", 0), X["m1"] + X["m2"], 1e-11)
      and close(X["m1"] + X["m2"], X["m3"], 1e-12))

# ---- 5. summary ----
ms = re.search(r"reconcileNetwork summary baseResidual ([-+0-9.eE]+) "
               r"reconciledResidual ([-+0-9.eE]+) iterations (\d+) "
               r"\((converged|NOT converged)\)", out)
check("summary printed", ms is not None)
if ms:
    check("loop re-solve converged", ms.group(4) == "converged")
    check("reconciled residual small", float(ms.group(2)) < 1e-9)

# ---- 6. byte identity of the undeclared twin ----
rc2, out2 = run(TWIN)
check("undeclared twin ran", rc2 == 0)
check("twin has no reconcileNetwork line", "reconcileNetwork" not in out2)
check("twin is byte-identical minus the loop lines",
      [ln for ln in out.splitlines() if "reconcileNetwork" not in ln]
      == out2.splitlines())

# ---- 7. refusals ----
def refuse(name, needle, body):
    rcx, outx = run(None, body=body)
    check(name, rcx != 0 and needle in outx, outx[-160:] if rcx else "RAN OK")

refuse("reject loop without reconcile{}", "needs the reconcile{} block",
       re.sub(r"reconcile \{.*?\n\}\n", "", BODY, count=1, flags=re.S)
       .replace("reconcileNetwork {", "reconcileNetwork {"))
refuse("reject unknown meter", "not in reconcile{}",
       BODY.replace("m1 S1;", "mX S1;"))
refuse("reject unknown node", "is not in the network",
       BODY.replace("m1 S1;", "m1 NOPE;"))
refuse("reject two meters on one node", "mapped by two meters",
       BODY.replace("m2 S2;", "m2 S1;"))
refuse("reject unknown key", "unknown key 'bogus'",
       BODY.replace("reconcileNetwork {", "reconcileNetwork {\n    bogus 1;"))

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print("all checks passed")
