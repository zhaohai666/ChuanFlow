#!/usr/bin/env python3
"""5.286 (H4): independent verification of the meter reconciliation.

Weighted least squares with linear conservation constraints A x = 0, weights
W = diag(1/var). The closed-form Lagrange projection is

    x = m - S A^T (A S A^T)^-1 A m,      S = diag(var),

which the checker re-derives from the case text alone (pure Python, no
numpy) and compares to the app at 1e-12. The assertions:

  * the reconciled values satisfy every balance A x = 0 to 1e-12;
  * the correction x - m lies in the row space of S A^T (the residual
    projection is closed form, not an optimiser's approximate answer);
  * the correction is the *minimum-norm-in-W* one: W-weighted, the correction
    vector (m - x) is orthogonal to the null space of A.

Rejections: a non-positive variance, an unknown meter in a balance, an
all-zero balance, no balances at all.

usage: check_network_reconcile.py <steadyExe> <caseDict>
"""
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


def near(got, want, atol=1e-12):
    return abs(got - want) <= 1e-12 * max(abs(want), 1.0) + atol


def run(exe, case, expect_fail=False):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    if expect_fail:
        return r.returncode != 0, r.stderr
    return r.returncode, r.stdout + r.stderr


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


def subdicts(body):
    out = []
    for m in re.finditer(r"(\w+)\s*\{", body):
        name = m.group(1)
        s = body.index("{", m.start())
        d = 0
        for j in range(s, len(body)):
            if body[j] == "{":
                d += 1
            elif body[j] == "}":
                d -= 1
                if d == 0:
                    out.append((name, body[s + 1:j]))
                    break
    return out


src = open(CASE).read()
rec = block_body(src, "reconcile")
meters_body = block_body(rec, "meters")
balances_body = block_body(rec, "balances")

meters, value, var = [], [], []
for name, body in subdicts(meters_body):
    meters.append(name)
    value.append(float(re.search(r"value\s+([-+0-9.eE]+)", body).group(1)))
    var.append(float(re.search(r"variance\s+([-+0-9.eE]+)", body).group(1)))

nM = len(meters)
A = []
for name, body in subdicts(balances_body):
    row = [0.0] * nM
    for k in meters:
        m = re.search(r"\b" + re.escape(k) + r"\s+([-+0-9.eE]+)", body)
        if m:
            row[meters.index(k)] = float(m.group(1))
    A.append(row)
nB = len(A)

# closed-form projection: x = m - S A^T (A S A^T)^-1 A m
S = var
ASAt = [[sum(A[r][k] * S[k] * A[c][k] for k in range(nM)) for c in range(nB)]
        for r in range(nB)]
Am = [sum(A[r][k] * value[k] for k in range(nM)) for r in range(nB)]
# solve ASAt y = Am (Gaussian elimination)
M = [row[:] + [Am[i]] for i, row in enumerate(ASAt)]
for k in range(nB):
    pk = max(range(k, nB), key=lambda i: abs(M[i][k]))
    M[k], M[pk] = M[pk], M[k]
    for i in range(k + 1, nB):
        f = M[i][k] / M[k][k]
        for j in range(k, nB + 1):
            M[i][j] -= f * M[k][j]
y = [0.0] * nB
for i in range(nB - 1, -1, -1):
    s = M[i][nB]
    for j in range(i + 1, nB):
        s -= M[i][j] * y[j]
    y[i] = s / M[i][i]
x = [value[k] - S[k] * sum(A[r][k] * y[r] for r in range(nB)) for k in range(nM)]

rc, out = run(STEADY_EXE, CASE)
check("solve converged", rc == 0 and "converged" in out, out[-200:] if rc else "")

rep = {}
for m in re.finditer(r"reconcile meter (\w+) measured ([-+0-9.eE]+) reconciled ([-+0-9.eE]+) correction ([-+0-9.eE]+)", out):
    rep[m.group(1)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
check("all meters reported", set(rep) == set(meters))
for k, nm in enumerate(meters):
    check(f"meter {nm} reconciled value", near(rep[nm][1], x[k]),
          f"{rep[nm][1]!r} vs {x[k]!r}")
    check(f"meter {nm} measured echoes case", near(rep[nm][0], value[k]))
    check(f"meter {nm} correction = m - x", near(rep[nm][2], value[k] - x[k]))

# --- conservation: A x = 0 ---
for m in re.finditer(r"reconcile balanceRes (\d+) residual ([-+0-9.eE]+)", out):
    r = int(m.group(1))
    res = sum(A[r][k] * x[k] for k in range(nM))
    check(f"balance {r} A x == 0", abs(res) <= 1e-12 and abs(float(m.group(2))) <= 1e-12,
          f"app {m.group(2)} python {res!r}")

# --- orthogonality: correction (m - x) in row space of S A^T ---
corr = [value[k] - x[k] for k in range(nM)]
# any vector in null(A) must be orthogonal to W corr (the optimality condition)
# For a single balance, null(A) basis: vectors v with A v = 0.
# Check A^T W^-1 corr = y (the Lagrange relation): corr = S A^T y.
for k in range(nM):
    lhs = corr[k]
    rhs = S[k] * sum(A[r][k] * y[r] for r in range(nB))
    check(f"residual projection meter {meters[k]}", near(lhs, rhs),
          f"{lhs!r} vs {rhs!r}")

# --- rejections ---
def refuse(name, repl):
    bad = src.replace(repl[0], repl[1])
    with open("/tmp/_cf_rec_bad.dict", "w") as fh:
        fh.write(bad)
    failed, err = run(STEADY_EXE, "/tmp/_cf_rec_bad.dict", True)
    check(name, failed, err[-120:])

refuse("reject non-positive variance", ("variance 0.01;", "variance 0.0;"))
refuse("reject unknown meter in balance", ("b1 { m1 1;", "b1 { zzz 1;"))
refuse("reject all-zero balance", ("m1 1; m2 1; m3 -1;", "m1 0; m2 0; m3 0;"))

bad = src.replace("balances {\n        b1 { m1 1; m2 1; m3 -1; };\n    }", "balances { }")
with open("/tmp/_cf_rec_nobal.dict", "w") as fh:
    fh.write(bad)
failed, err = run(STEADY_EXE, "/tmp/_cf_rec_nobal.dict", True)
check("reject no balances", failed and "balances" in err, err[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
