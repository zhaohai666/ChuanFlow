#!/usr/bin/env python3
"""5.592 (SPARSEDIRECT): native sparse LU with partial pivoting on 2D Poisson.

Independent pure-stdlib assembly and dense Gaussian elimination of the same
5-point Poisson system, comparison of residual/error metrics, pivot-required
3x3 system, second-order convergence across grids, and loud refusals.
"""
import math
import os
import re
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


def close(a, b, rel=1e-6, abs_=1e-9):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


P1 = re.compile(
    r"sparseDirect: n (\d+) nx (\d+) ny (\d+) nnzA (\d+) nnzLU (\d+)"
    r" lower (\d+) upper (\d+) fillRatio (" + NUM + r") pivotSwaps (\d+)"
    r" minPivot (" + NUM + r") singular (\d)")
P2 = re.compile(
    r"sparseDirect: residual (" + NUM + r") residualRel (" + NUM + r")"
    r" maxError (" + NUM + r") l2Error (" + NUM + r")")
P3 = re.compile(
    r"sparseDirect: pivotTest swaps (\d+) residual (" + NUM + r")"
    r" x \((" + NUM + r") (" + NUM + r") (" + NUM + r")\)")


def parse(out, need_pivot=False):
    m1 = P1.search(out)
    m2 = P2.search(out)
    assert m1 and m2, out
    g = {}
    g["n"], g["nx"], g["ny"], g["nnzA"], g["nnzLU"], g["lower"], g["upper"] = map(
        int, m1.groups()[:7])
    g["fillRatio"] = float(m1.group(8))
    g["pivotSwaps"] = int(m1.group(9))
    g["minPivot"] = float(m1.group(10))
    g["singular"] = m1.group(11) == "1"
    g["residual"] = float(m2.group(1))
    g["residualRel"] = float(m2.group(2))
    g["maxError"] = float(m2.group(3))
    g["l2Error"] = float(m2.group(4))
    if need_pivot:
        m3 = P3.search(out)
        assert m3, out
        g["ptSwaps"] = int(m3.group(1))
        g["ptResidual"] = float(m3.group(2))
        g["ptX"] = tuple(float(m3.group(i)) for i in (3, 4, 5))
    return g


def build_poisson(nx, ny):
    n = nx * ny
    dx, dy = 1.0 / (nx - 1), 1.0 / (ny - 1)

    def idx(i, j):
        return j * nx + i

    def exact(i, j):
        return math.sin(PI * i * dx) * math.sin(PI * j * dy)

    A = [[0.0] * n for _ in range(n)]
    b = [0.0] * n
    for j in range(ny):
        for i in range(nx):
            r = idx(i, j)
            if i == 0 or i == nx - 1 or j == 0 or j == ny - 1:
                A[r][r] = 1.0
                b[r] = exact(i, j)
            else:
                A[r][r] = 4.0
                A[r][idx(i - 1, j)] = -1.0
                A[r][idx(i + 1, j)] = -1.0
                A[r][idx(i, j - 1)] = -1.0
                A[r][idx(i, j + 1)] = -1.0
                b[r] = dx * dy * 2.0 * PI * PI * exact(i, j)
    return A, b, dx, dy, idx, exact


def dense_solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        assert abs(M[p][k]) > 1e-14
        M[k], M[p] = M[p], M[k]
        piv = M[k][k]
        for i in range(k + 1, n):
            f = M[i][k] / piv
            if f == 0.0:
                continue
            rowi, rowk = M[i], M[k]
            for j in range(k, n + 1):
                rowi[j] -= f * rowk[j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def expected_dense(nx, ny):
    A, b, dx, dy, idx, exact = build_poisson(nx, ny)
    x = dense_solve(A, b)
    res = max(abs(sum(A[i][j] * x[j] for j in range(len(b))) - b[i])
              for i in range(len(b)))
    err = [x[idx(i, j)] - exact(i, j) for j in range(ny) for i in range(nx)]
    emax = max(abs(e) for e in err)
    el2 = math.sqrt(sum(e * e for e in err) * dx * dy)
    return dict(n=nx * ny, res=res, emax=emax, el2=el2, x=x)


def run(exe, deck_text, cwd):
    path = os.path.join(cwd, "case.dict")
    with open(path, "w") as f:
        f.write(deck_text + "\n")
    return subprocess.run([exe, path], cwd=cwd, capture_output=True, text=True)


def main():
    exe = os.path.abspath(sys.argv[1])
    case = os.path.abspath(sys.argv[2])
    r = subprocess.run([exe, case], capture_output=True, text=True)
    check(r.returncode == 0, f"base failed: {r.stderr}")
    txt = r.stdout + r.stderr
    g = parse(txt, need_pivot=True)
    check(g["nx"] == 8 and g["ny"] == 8 and g["n"] == 64, "base n 64")
    exp = expected_dense(8, 8)
    check(close(g["residual"], exp["res"], 1e-5, 1e-12), f"base residual {g['residual']} vs {exp['res']}")
    check(g["residual"] < 1e-12, "base residual small")
    check(close(g["maxError"], exp["emax"], 1e-6), f"base maxError {g['maxError']} vs {exp['emax']}")
    check(close(g["l2Error"], exp["el2"], 1e-6), f"base l2Error {g['l2Error']} vs {exp['el2']}")
    check(close(g["maxError"], 0.016115886347, 1e-6), "base maxError pinned")
    check(close(g["l2Error"], 0.00847772239679, 1e-6), "base l2Error pinned")
    # CSR structural counts for the 8x8 grid: boundary 4*7=28 rows diag,
    # interior 6*6=36 rows with 5 entries.
    nnzA = 28 * 1 + 36 * 5
    check(g["nnzA"] == nnzA, f"nnzA {g['nnzA']} vs {nnzA}")
    check(g["nnzLU"] == g["lower"] + g["upper"], "nnzLU = lower+upper")
    check(close(g["fillRatio"], g["nnzLU"] / g["nnzA"], 1e-9), "fillRatio")
    check(g["pivotSwaps"] == 0 and not g["singular"], "base no swaps/no singular")
    check(g["minPivot"] == 1.0, "base minPivot 1")
    # pivot-required 3x3 system
    A3 = [[0.0, 1.0, 2.0], [1.0, 0.0, 3.0], [4.0, 5.0, 6.0]]
    x3 = dense_solve(A3, [1.0, 2.0, 3.0])
    check(g["ptSwaps"] >= 1, f"pivot test swaps {g['ptSwaps']}")
    check(g["ptResidual"] < 1e-12, "pivot test residual")
    for k in range(3):
        check(close(g["ptX"][k], x3[k], 1e-9), f"pivot test x{k} {g['ptX'][k]} vs {x3[k]}")

    tmp = tempfile.mkdtemp(prefix="sparsedirect_")
    try:
        # convergence across grids
        errs = {}
        for n in (4, 8, 16, 32):
            rr = run(exe, f"sparseDirect {{ nx {n}; ny {n}; }}", tmp)
            check(rr.returncode == 0, f"grid {n} failed")
            gg = parse(rr.stdout + rr.stderr)
            ee = expected_dense(n, n)
            check(gg["n"] == n * n, f"grid {n} n")
            check(gg["residual"] < 1e-11, f"grid {n} residual {gg['residual']}")
            check(close(gg["maxError"], ee["emax"], 1e-5), f"grid {n} err {gg['maxError']} vs {ee['emax']}")
            check(close(gg["l2Error"], ee["el2"], 1e-5), f"grid {n} l2")
            errs[n] = gg["maxError"]
        for a, b in ((4, 8), (8, 16), (16, 32)):
            ratio = errs[a] / errs[b]
            check(3.5 < ratio < 4.6, f"order {a}->{b} ratio {ratio}")
        # rectangular grid
        rr = run(exe, "sparseDirect { nx 10; ny 6; }", tmp)
        check(rr.returncode == 0, "rect run")
        gg = parse(rr.stdout + rr.stderr)
        ee = expected_dense(10, 6)
        check(gg["n"] == 60 and close(gg["maxError"], ee["emax"], 1e-5), "rect n/error")
        check(gg["residual"] < 1e-11, "rect residual")

        # refusals
        cases = [
            ("missing_block", "other { a 1; }", "needs a sparseDirect"),
            ("missing_ny", "sparseDirect { nx 6; }", "needs nx and ny"),
            ("nx_too_small", "sparseDirect { nx 1; ny 6; }", "nx must be"),
            ("nx_fractional", "sparseDirect { nx 6.5; ny 6; }", "nx must be"),
            ("ny_zero", "sparseDirect { nx 6; ny 0; }", "ny must be"),
            ("unknown_key", "sparseDirect { nx 6; ny 6; foo 1; }", "unknown key"),
            ("row_out_of_range", "sparseDirect { nx 6; ny 6; singularRow 100; }", "out of range"),
            ("singular_matrix", "sparseDirect { nx 6; ny 6; singularRow 0; }", "singular"),
        ]
        for name, text, needle in cases:
            rr = run(exe, text, tmp)
            check(rr.returncode != 0, f"refusal {name}: expected nonzero")
            check(needle in (rr.stdout + rr.stderr), f"refusal {name}: missing '{needle}'")
        n_reject = len(cases)
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)

    if fails:
        print(f"FAILED {len(fails)}/{ncheck} checks")
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print(f"sparseDirect: {ncheck} checks passed, {n_reject} loud refusals")


if __name__ == "__main__":
    main()
