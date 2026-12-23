#!/usr/bin/env python3
"""5.593 (GEOMG): V-cycle geometric multigrid on the 2D 5-point Poisson.

Independent dense reference solve for m=7/15, manufactured-solution errors and
second-order convergence across m=7/15/31/63, grid-independent iteration count,
tolerance tightening, and loud refusals.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
PI = math.pi
fails = []
ncheck = 0


def check(cond, msg):
    global ncheck
    ncheck += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel=1e-5, abs_=1e-10):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


P1 = re.compile(
    r"geometricMultigrid: m (\d+) h (" + NUM + r") levels (\d+) iterations (\d+)"
    r" initialResidual (" + NUM + r") finalResidual (" + NUM + r")"
    r" lastReduction (" + NUM + r") converged (\d)")
P2 = re.compile(
    r"geometricMultigrid: maxError (" + NUM + r") l2Error (" + NUM + r")")


def parse(out):
    m1 = P1.search(out)
    m2 = P2.search(out)
    assert m1 and m2, out
    return dict(m=int(m1.group(1)), h=float(m1.group(2)), levels=int(m1.group(3)),
                iterations=int(m1.group(4)), initialResidual=float(m1.group(5)),
                finalResidual=float(m1.group(6)), lastReduction=float(m1.group(7)),
                converged=m1.group(8) == "1", maxError=float(m2.group(1)),
                l2Error=float(m2.group(2)))


def dense_reference(m):
    h = 1.0 / (m + 1)
    n = m * m
    A = [[0.0] * n for _ in range(n)]
    b = [0.0] * n
    exact = [0.0] * n

    def idx(i, j):
        return j * m + i

    for j in range(m):
        for i in range(m):
            r = idx(i, j)
            x, y = (i + 1) * h, (j + 1) * h
            ue = math.sin(PI * x) * math.sin(PI * y)
            exact[r] = ue
            b[r] = h * h * 2.0 * PI * PI * ue
            A[r][r] = 4.0
            if i > 0:
                A[r][idx(i - 1, j)] = -1.0
            if i + 1 < m:
                A[r][idx(i + 1, j)] = -1.0
            if j > 0:
                A[r][idx(i, j - 1)] = -1.0
            if j + 1 < m:
                A[r][idx(i, j + 1)] = -1.0
    # dense Gaussian elimination with partial pivoting
    M = [A[r][:] + [b[r]] for r in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda r: abs(M[r][k]))
        M[k], M[p] = M[p], M[k]
        piv = M[k][k]
        rowk = M[k]
        for i in range(k + 1, n):
            f = M[i][k] / piv
            if f == 0.0:
                continue
            rowi = M[i]
            for j in range(k, n + 1):
                rowi[j] -= f * rowk[j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    err = [x[r] - exact[r] for r in range(n)]
    emax = max(abs(e) for e in err)
    el2 = math.sqrt(sum(e * e for e in err) * h * h)
    bmax = max(abs(v) for v in b)
    return dict(emax=emax, el2=el2, bmax=bmax)


def run(exe, text, cwd):
    path = os.path.join(cwd, "case.dict")
    with open(path, "w") as f:
        f.write(text + "\n")
    return subprocess.run([exe, path], cwd=cwd, capture_output=True, text=True)


def main():
    exe = os.path.abspath(sys.argv[1])
    case = os.path.abspath(sys.argv[2])
    r = subprocess.run([exe, case], cwd=os.path.dirname(case), capture_output=True, text=True)
    check(r.returncode == 0, f"base failed: {r.stderr}")
    g = parse(r.stdout + r.stderr)
    check(g["m"] == 31 and g["levels"] == 4, "base m=31 levels=4")
    check(close(g["h"], 1.0 / 32), "base h=1/32")
    check(g["converged"], "base converged")
    check(g["iterations"] <= 12, f"base grid-independent iterations {g['iterations']}")
    check(g["finalResidual"] <= 1e-8 * max(1.0, 0.0192765710959) * 1.01, "base residual tol")
    check(g["lastReduction"] < 0.4, f"base lastReduction {g['lastReduction']}")
    check(close(g["maxError"], 0.000803575467419, 1e-4), f"base maxError {g['maxError']}")
    check(close(g["l2Error"], 0.000401786702893, 1e-4), f"base l2Error {g['l2Error']}")

    tmp = tempfile.mkdtemp(prefix="geomg_")
    try:
        errs = {}
        for m in (7, 15, 31, 63):
            rr = run(exe, f"geometricMultigrid {{ m {m}; }}", tmp)
            check(rr.returncode == 0, f"m={m} failed")
            gg = parse(rr.stdout + rr.stderr)
            check(gg["m"] == m and gg["converged"], f"m={m} converged")
            check(gg["levels"] == int(math.log2(m + 1)) - 1, f"m={m} levels {gg['levels']}")
            check(gg["iterations"] <= 12, f"m={m} iterations {gg['iterations']}")
            check(gg["lastReduction"] < 0.4, f"m={m} reduction {gg['lastReduction']}")
            check(gg["finalResidual"] < 1e-8 * 1.01, f"m={m} residual {gg['finalResidual']}")
            errs[m] = gg["maxError"]
        for a, b in ((7, 15), (15, 31), (31, 63)):
            ratio = errs[a] / errs[b]
            check(3.7 < ratio < 4.4, f"order {a}->{b} ratio {ratio}")
        # dense reference for m=7 and m=15
        for m in (7, 15):
            ref = dense_reference(m)
            rr = run(exe, f"geometricMultigrid {{ m {m}; }}", tmp)
            gg = parse(rr.stdout + rr.stderr)
            check(close(gg["maxError"], ref["emax"], 1e-4), f"m={m} dense emax {gg['maxError']} vs {ref['emax']}")
            check(close(gg["l2Error"], ref["el2"], 1e-4), f"m={m} dense el2")
            check(close(gg["initialResidual"], ref["bmax"], 1e-9), "m=15 initial residual = max|b|")
        # tolerance tightening -> more cycles and lower residual
        r1 = run(exe, "geometricMultigrid { m 31; tolerance 1e-6; }", tmp)
        r2 = run(exe, "geometricMultigrid { m 31; tolerance 1e-11; }", tmp)
        g1, g2 = parse(r1.stdout + r1.stderr), parse(r2.stdout + r2.stderr)
        check(r1.returncode == 0 and r2.returncode == 0, "tolerance arms ran")
        check(g2["iterations"] > g1["iterations"], f"tight tol iterations {g2['iterations']} > {g1['iterations']}")
        check(g2["finalResidual"] < g1["finalResidual"], "tight tol lower residual")
        check(g2["finalResidual"] <= 1e-11 * 1.01, "tight tol meets 1e-11")
        # explicit maxIter cap respected
        r3 = run(exe, "geometricMultigrid { m 31; maxIter 200; tolerance 1e-9; }", tmp)
        g3 = parse(r3.stdout + r3.stderr)
        check(g3["iterations"] <= 200 and g3["converged"], "maxIter 200 arm")

        cases = [
            ("missing_block", "other { a 1; }", "needs a geometricMultigrid"),
            ("missing_m", "geometricMultigrid { tolerance 1e-8; }", "needs m"),
            ("even_m", "geometricMultigrid { m 6; }", "m must be"),
            ("bad_m", "geometricMultigrid { m 12; }", "m must be"),
            ("too_small", "geometricMultigrid { m 3; }", "m must be"),
            ("too_large", "geometricMultigrid { m 1000; }", "m must be"),
            ("unknown_key", "geometricMultigrid { m 7; foo 1; }", "unknown key"),
            ("zero_tol", "geometricMultigrid { m 7; tolerance 0; }", "tolerance"),
            ("zero_iter", "geometricMultigrid { m 7; maxIter 0; }", "maxIter"),
            ("not_converged", "geometricMultigrid { m 15; maxIter 1; tolerance 1e-12; }", "did not converge"),
        ]
        for name, text, needle in cases:
            rr = run(exe, text, tmp)
            check(rr.returncode != 0, f"refusal {name}: expected nonzero")
            check(needle in (rr.stdout + rr.stderr), f"refusal {name}: missing '{needle}'")
        n_reject = len(cases)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    if fails:
        print(f"FAILED {len(fails)}/{ncheck} checks")
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print(f"geometricMultigrid: {ncheck} checks passed, {n_reject} loud refusals")


if __name__ == "__main__":
    main()
