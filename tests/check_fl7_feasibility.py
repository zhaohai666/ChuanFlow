#!/usr/bin/env python3
"""FL7 feasibility evidence: augmented [u,p,alpha] block-saddle size, sparse
structure, dense reference and CFL thresholds.  Pure stdlib, deterministic.

No production solver is changed by this witness: it is the approved
"feasibility dossier" deliverable for FL7 (XL, allowed not to ship).  The
numbers asserted here are printed for README 5.644.
"""
import cmath
import math
import sys

FAILS = []
CHECKS = 0


def check(cond, label):
    global CHECKS
    CHECKS += 1
    print(("ok:   " if cond else "FAIL: ") + label)
    if not cond:
        FAILS.append(label)


def dense_solve(A, b, tiny=1e-14):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda r: abs(M[r][k]))
        if abs(M[piv][k]) < tiny:
            return None
        M[k], M[piv] = M[piv], M[k]
        for r in range(k + 1, n):
            f = M[r][k] / M[k][k]
            if f:
                for c in range(k, n + 1):
                    M[r][c] -= f * M[k][c]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


def solve3(A, b):
    M = [A[i][:] + [b[i]] for i in range(3)]
    for k in range(3):
        piv = max(range(k, 3), key=lambda r: abs(M[r][k]))
        M[k], M[piv] = M[piv], M[k]
        for r in range(k + 1, 3):
            f = M[r][k] / M[k][k]
            if f:
                for c in range(k, 4):
                    M[r][c] -= f * M[k][c]
    x = [0.0] * 3
    for i in range(2, -1, -1):
        x[i] = (M[i][3] - sum(M[i][j] * x[j] for j in range(i + 1, 3))) / M[i][i]
    return x


def mat3_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)]
            for i in range(3)]


def mat3_vec(A, v):
    return [sum(A[i][k] * v[k] for k in range(3)) for i in range(3)]


def mat3_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(3)] for i in range(3)]


def saddle_system(N, cfl, D=0.05, gp=1.0, ga=0.2):
    """Cell-wise augmented [u,p,alpha] block-tridiagonal system.

    momentum: (1+cfl+2D)u_i - (cfl+D)u_{i-1} - D u_{i+1}
              + gp*cfl*(p_i - p_{i-1}) = delta_i0
    continuity: u_i - u_{i-1} = 0 for i < N-1; last row pins p_{N-1}=0
    holdup: (1+cfl)a_i - cfl a_{i-1} + ga(u_i-u_{i-1}) = delta_{i,N-1}
    Dirichlet u_{-1}=a_{-1}=0 and p_{-1}=p_0 (no wrap) keep the matrix
    3x3 block-tridiagonal.
    """
    n = 3 * N
    A = [[0.0] * n for _ in range(n)]
    b = [0.0] * n

    def I(i, k):
        return 3 * i + k

    for i in range(N):
        r = I(i, 0)
        A[r][I(i, 0)] += 1.0 + cfl + 2.0 * D
        if i > 0:
            A[r][I(i - 1, 0)] -= cfl + D
        if i + 1 < N:
            A[r][I(i + 1, 0)] -= D
        A[r][I(i, 1)] += gp * cfl
        if i > 0:
            A[r][I(i - 1, 1)] -= gp * cfl
        b[r] = 1.0 if i == 0 else 0.0
    for i in range(N - 1):
        r = I(i, 1)
        A[r][I(i, 0)] += 1.0
        if i > 0:
            A[r][I(i - 1, 0)] -= 1.0
    r = I(N - 1, 1)
    A[r][I(N - 1, 1)] = 1.0
    for i in range(N):
        r = I(i, 2)
        A[r][I(i, 2)] += 1.0 + cfl
        if i > 0:
            A[r][I(i - 1, 2)] -= cfl
        A[r][I(i, 0)] += ga
        if i > 0:
            A[r][I(i - 1, 0)] -= ga
        b[r] = 1.0 if i == N - 1 else 0.0
    return A, b


def extract_blocks(A, N):
    D, L, U = [], [], []
    for i in range(N):
        D.append([[A[3 * i + r][3 * i + c] for c in range(3)] for r in range(3)])
        L.append([[A[3 * i + r][3 * (i - 1) + c] for c in range(3)] for r in range(3)]
                 if i > 0 else None)
        U.append([[A[3 * i + r][3 * (i + 1) + c] for c in range(3)] for r in range(3)]
                 if i + 1 < N else None)
    return L, D, U


def block_thomas(A, b, N):
    L, D, U = extract_blocks(A, N)
    Dp = [blk[:] for blk in D]
    bp = [[b[3 * i], b[3 * i + 1], b[3 * i + 2]] for i in range(N)]
    for i in range(1, N):
        # D_i' = D_i - L_i D_{i-1}^{-1} U_{i-1}; solve columns of U_{i-1}
        X = [[0.0] * 3 for _ in range(3)]
        for col in range(3):
            e = [U[i - 1][r][col] for r in range(3)]
            got = solve3(Dp[i - 1], e)
            for r in range(3):
                X[r][col] = got[r]
        Dp[i] = mat3_sub(Dp[i], mat3_mul(L[i], X))
        y = mat3_vec(L[i], solve3(Dp[i - 1], bp[i - 1]))
        bp[i] = [bp[i][k] - y[k] for k in range(3)]
    x = [[0.0] * 3 for _ in range(N)]
    x[N - 1] = solve3(Dp[N - 1], bp[N - 1])
    for i in range(N - 2, -1, -1):
        rhs = [bp[i][k] - (mat3_vec(U[i], x[i + 1])[k] if U[i] else 0.0)
               for k in range(3)]
        x[i] = solve3(Dp[i], rhs)
    return [x[i][k] for i in range(N) for k in range(3)]


def residual(A, x, b):
    return max(abs(sum(A[i][j] * x[j] for j in range(len(b))) - b[i])
               for i in range(len(b)))


def sparse_stats(A):
    n = len(A)
    nz = [(i, j) for i in range(n) for j in range(n) if abs(A[i][j]) > 1e-15]
    bw = max((abs(i - j) for i, j in nz), default=0)
    return len(nz), bw


# ---- 1. block-saddle sizes, sparsity, dense reference ----------------------
print("== FL7 saddle block ==")
for N in (4, 8, 16, 32, 64):
    A, b = saddle_system(N, 2.0)
    nnz, bw = sparse_stats(A)
    print(f"N={N:2d} size={3*N:3d} nnz={nnz:4d} dense={9*N*N:5d} "
          f"fill={nnz/(9.0*N*N):.4f} bandwidth={bw}")
    check(nnz == 11 * N - 7, f"N={N} nnz follows the 3x3 block-tridiagonal growth (11N-7)")
    check(bw <= 5, f"N={N} bandwidth stays O(m), measured {bw}")

for cfl in (0.5, 2.0, 10.0, 50.0):
    N = 8
    A, b = saddle_system(N, cfl)
    xd = dense_solve(A, b)
    xt = block_thomas(A, b, N)
    rd, rt = residual(A, xd, b), residual(A, xt, b)
    diff = max(abs(xd[i] - xt[i]) for i in range(len(b)))
    print(f"cfl={cfl:5.1f} dense_res={rd:.3e} thomas_res={rt:.3e} diff={diff:.3e}")
    check(rd < 1e-11 and rt < 1e-11, f"cfl={cfl}: dense and block-Thomas residuals < 1e-11")
    check(diff < 1e-10, f"cfl={cfl}: block-Thomas matches dense solution to 1e-10")

# N=16 direct solve across the CFL window, no dt ceiling for the monolithic block
for cfl in (0.5, 1.0, 5.0, 50.0):
    A, b = saddle_system(16, cfl)
    xt = block_thomas(A, b, 16)
    check(residual(A, xt, b) < 1e-11, f"N=16 cfl={cfl}: monolithic block solve residual < 1e-11")

# ---- 2. explicit upwind CFL threshold --------------------------------------
print("== FL7 explicit CFL boundary ==")
for cfl in (0.9, 1.0, 1.01, 1.1):
    amp = max(abs(1.0 - cfl * (1.0 - cmath.exp(-2j * math.pi * k / 1024)))
              for k in range(1024))
    print(f"cfl={cfl:4.2f} max|G|={amp:.6f}")
    if cfl <= 1.0:
        check(amp <= 1.0 + 1e-12, f"cfl={cfl}: explicit upwind amplitude <= 1")
    else:
        check(amp > 1.0 + 1e-6, f"cfl={cfl}: explicit upwind amplitude > 1 (unstable)")

N = 64
for cfl in (0.5, 0.9, 1.0, 1.01, 1.1):
    a = [1.0 if i == 0 else 0.0 for i in range(N)]
    for _ in range(50):
        a = [a[i] - cfl * (a[i] - a[(i - 1) % N]) for i in range(N)]
    mx = max(abs(v) for v in a)
    print(f"explicit N=64 cfl={cfl:4.2f} steps=50 max|a|={mx:.6g}")
    if cfl <= 1.0:
        check(mx < 2.0, f"cfl={cfl}: explicit pulse stays bounded")
    elif cfl >= 1.01:
        check(mx > 1.0, f"cfl={cfl}: explicit pulse grows")

# ---- 3. Godunov quadratic holdup Newton threshold -------------------------
print("== FL7 Godunov holdup Newton ==")
qa, qb = -0.5, 1.0
us = -qb / (2.0 * qa)


def flux(u):
    return qa * u * u + qb * u


def godunov(uL, uR):
    if uL <= uR:
        if uL <= us <= uR:
            return flux(us)
        return flux(uL) if uR < us else flux(uR)
    s = (flux(uR) - flux(uL)) / (uR - uL)
    return flux(uL) if s > 0 else flux(uR)


def god_res(x, xold, cfl, N):
    return [x[i] - xold[i] + cfl * (godunov(x[(i - 1) % N], x[i])
                                    - godunov(x[(i - 2) % N], x[(i - 1) % N]))
            for i in range(N)]


def god_newton(xold, cfl, N, maxit=80, tol=1e-8, eps=1e-6):
    x = xold[:]
    nrm = float("inf")
    for it in range(maxit):
        R = god_res(x, xold, cfl, N)
        nrm = max(abs(v) for v in R)
        if nrm < tol:
            return True, it, nrm, x
        J = [[0.0] * N for _ in range(N)]
        for j in range(N):
            xp = x[:]
            xp[j] += eps
            Rp = god_res(xp, xold, cfl, N)
            for i in range(N):
                J[i][j] = (Rp[i] - R[i]) / eps
        dx = dense_solve(J, [-v for v in R])
        if dx is None:
            return False, it, nrm, x
        x = [x[i] + dx[i] for i in range(N)]
        if not all(abs(v) < 100.0 for v in x):
            return False, it, max(abs(v) for v in god_res(x, xold, cfl, N)), x
    return False, maxit, max(abs(v) for v in god_res(x, xold, cfl, N)), x


N = 16
x0 = [0.8 if i < 4 else 0.3 for i in range(N)]
for cfl in (0.2, 0.4, 0.8, 1.2, 2.0, 4.0):
    ok, it, nrm, x = god_newton(x0, cfl, N)
    print(f"godunov cfl={cfl:4.2f} ok={int(ok)} it={it:2d} nrm={nrm:.3e} max={max(x):.4g}")
    if cfl in (0.2, 0.4, 0.8, 2.0, 4.0):
        check(ok, f"godunov cfl={cfl}: Newton converges")
    else:
        check((not ok) and nrm > 1.0 and max(x) > 100.0,
              "godunov cfl=1.2: unguarded Newton diverges (branch-crossing failure)")
    if cfl in (0.2, 0.4, 0.8):
        check(it <= 6, f"godunov cfl={cfl}: converges in <=6 Newton iterations")

print(f"\n{CHECKS} checks, {len(FAILS)} failed")
if FAILS:
    for f in FAILS:
        print("FAIL:", f)
    sys.exit(1)
