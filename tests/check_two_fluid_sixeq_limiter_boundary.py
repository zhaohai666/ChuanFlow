#!/usr/bin/env python3
"""5.547 (P0-1): MUSCL/TVD limiter coverage of the boundary faces and of the
implicitPV frozen gas-mass upwind side selector fFaceC
(chflow-1d-twofluid).

usage: check_two_fluid_sixeq_limiter_boundary.py <exe> <caseBoundary> <caseSide>

Under `sixEquation { limiter MC; }` (explicit arm) and
`sixEquation { implicitPV true; convection true; limiter MC; }` the limiter
now also reaches the boundary faces: the boundary cells use the
linear-extrapolation ghost (2 q_0 - q_1 / 2 q_{n-1} - q_{n-2}) so their
limited slope is the one-sided cell difference, and the boundary faces take
the limited face state (inlet: exterior stays the Dirichlet state and the
interior side is a[0] - 0.5 s_0; outlet: aL = aR = a[n-1] + 0.5 s_{n-1}).
In the implicitPV arm the frozen gas-mass side selector fFaceC uses the same
reconstructed face states at Xc = Xold, and the explicit outlet keeps the
pointwise gas-volume identity G = vM - F on the reconstructed holdup face.
`limiter none` / deleted key stays byte-identical.

Part A: explicit arm boundary coverage (caseBoundary without implicitPV):
        independent replay with boundary reconstruction closes in uG/uL/alpha;
        the old first-order-boundary replay fails and the boundary terms
        change the trajectory by a resolved amount; holdup-boundary and
        momentum-boundary contributions are both non-zero.
Part B: implicitPV holdup boundary coverage (caseBoundary): the four-row
        residual with boundary reconstruction closes; switching the holdup
        boundary reconstruction off (or the momentum convolution boundary
        off) fails and changes the residual; holdup stays in its initial
        bounds and the total variation does not grow.
Part C: fFaceC side branch (caseSide, counter-current with an outlet ghost
        density contrast): the full residual closes; the first-order fFaceC
        selector fails on the same frames and changes only gas-mass rows; at
        least one face flips its upwind side between the limited and the
        first-order selector.
Part D: byte-identical `limiter none` / deleted-key twins on both arms and
        measured limiter effect.
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE_B = Path(sys.argv[2])
CASE_S = Path(sys.argv[3])
TMP = Path(tempfile.mkdtemp(prefix="chflow-sixeqlimiterbnd-"))

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        failures.append(name)
        print("FAIL:", name, "|", detail)


def run(path):
    r = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_text(text, tag):
    TMP.mkdir(parents=True, exist_ok=True)
    p = TMP / (tag + ".dict")
    p.write_text(text)
    return run(p)


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            cur = {"t": float(m.group(1)), "vm": float(m.group(2)),
                   "dp": float(m.group(3)), "cells": {}, "faces": {}}
            frames.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] face (\d+) F (\S+) G (\S+)", line)
        if m:
            cur["faces"][int(m.group(1))] = (float(m.group(2)),
                                             float(m.group(3)))
            continue
        m = re.match(r"\[chflow\] cell (\d+) (.*)", line)
        if m:
            toks = m.group(2).split()
            d = {}
            j = 0
            while j + 1 < len(toks):
                try:
                    d[toks[j]] = float(toks[j + 1])
                except ValueError:
                    pass
                j += 2
            cur["cells"][int(m.group(1))] = d
    return frames


def scal(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block)
    if m:
        return float(m.group(1))
    return default


def params(path):
    s = "\n".join(l.split("//")[0] for l in Path(path).read_text().splitlines())
    pipe = re.search(r"pipe\s*\{(.*?)\}", s, re.S).group(1)
    fl = re.search(r"fluid\s*\{(.*?)\}", s, re.S).group(1)
    ini = re.search(r"initial\s*\{(.*?)\}", s, re.S).group(1)
    tm = re.search(r"time\s*\{(.*?)\}", s, re.S).group(1)
    clo = re.search(r"closure\s*\{(.*?)\}", s, re.S).group(1)
    inlet = re.search(r"inlet\s*\{(.*?)\}", s, re.S).group(1)
    outlet = re.search(r"outlet\s*\{(.*?)\}", s, re.S).group(1)
    n = int(scal(pipe, "sections"))
    lim = re.search(r"sixEquation\s*\{(.*?)\}", s, re.S).group(1)
    m = re.search(r"\blimiter\s+(\w+)", lim)
    return {
        "dt": scal(tm, "dt"),
        "dx": scal(pipe, "length") / n,
        "n": n,
        "D": scal(pipe, "diameter"),
        "rough": scal(pipe, "roughness"),
        "gasR": scal(fl, "gasR"),
        "rhoG": scal(fl, "rhoG"),
        "rhoL": scal(fl, "rhoL"),
        "muL": scal(fl, "muL"),
        "muG": scal(fl, "muG"),
        "T0": scal(ini, "temperature"),
        "pIn": scal(inlet, "p"),
        "pOut": scal(outlet, "p"),
        "aIn": scal(inlet, "alpha", 0.0),
        "drag": scal(clo, "interfacialDrag"),
        "conv": "convection true" in s,
        "limiter": None if (m is None or m.group(1) == "none")
        else m.group(1),
    }


def params_text(text):
    TMP.mkdir(parents=True, exist_ok=True)
    p = TMP / "_params.dict"
    p.write_text(text)
    return params(p)


# ---- independent closure laws / limiter ------------------------------------
def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


def tvd_phi(lim, r):
    if r <= 0.0:
        return 0.0
    if lim == "minmod":
        return min(r, 1.0)
    if lim == "vanLeer":
        return 2.0 * r / (1.0 + r)
    if lim == "MC":
        return min(min(2.0 * r, 0.5 * (1.0 + r)), 2.0)
    if lim == "superbee":
        return max(min(2.0 * r, 1.0), min(r, 2.0))
    raise ValueError(lim)


def limited_slopes(lim, a, boundary=True):
    if lim is None:
        return [0.0] * len(a)
    n = len(a)
    s = []
    for i in range(n):
        if boundary and n > 1:
            aL = 2.0 * a[0] - a[1] if i == 0 else a[i - 1]
            aR = 2.0 * a[-1] - a[-2] if i == n - 1 else a[i + 1]
        else:
            aL = a[0] if i == 0 else a[i - 1]
            aR = a[-1] if i == n - 1 else a[i + 1]
        s1 = a[i] - aL
        if s1 == 0.0:
            s.append(0.0)
        else:
            s.append(tvd_phi(lim, (aR - a[i]) / s1) * s1)
    return s


def clamp01(v):
    return min(max(v, 0.0), 1.0)


# ---- explicit arm replay ---------------------------------------------------
def wall(rho, mu, u, P):
    v = abs(u)
    if v == 0.0:
        return 0.0
    re = rho * v * P["D"] / mu
    return (churchill(re, P["rough"] / P["D"]) * 0.5 * rho * v * u
            / P["D"])


def conv_gradient(u, P, lim=None, bndU=True):
    n = len(u)
    dx = P["dx"]
    if lim is None:
        def flux(ul, ur):
            return 0.5 * ul * ul if 0.5 * (ul + ur) >= 0.0 else 0.5 * ur * ur
        g = []
        for i in range(n):
            fl = 0.5 * u[0] * u[0] if i == 0 else flux(u[i - 1], u[i])
            fr = 0.5 * u[-1] * u[-1] if i == n - 1 else flux(u[i], u[i + 1])
            g.append((fr - fl) / dx)
        return g
    slope = limited_slopes(lim, u, bndU)

    def face_flux(j):
        if j == 0:
            v0 = u[0] - 0.5 * slope[0] if bndU else u[0]
            return 0.5 * v0 * v0
        if j == n:
            vn = u[-1] + 0.5 * slope[-1] if bndU else u[-1]
            return 0.5 * vn * vn
        uL = u[j - 1] + 0.5 * slope[j - 1]
        uR = u[j] - 0.5 * slope[j]
        donor = uL if 0.5 * (uL + uR) >= 0.0 else uR
        return 0.5 * donor * donor
    return [(face_flux(i + 1) - face_flux(i)) / dx for i in range(n)]


def phase_step(prev_cells, P, lim=None, conv=True, bndU=True):
    n, dx, dt = P["n"], P["dx"], P["dt"]
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0 = P["gasR"], P["T0"]
    a = [c["alpha"] for c in prev_cells]
    p = [c["p"] for c in prev_cells]
    oldG = [c["uG"] for c in prev_cells]
    oldL = [c["uL"] for c in prev_cells]
    rhoG = [p[i] / (gasR * T0) for i in range(n)]
    cg = conv_gradient(oldG, P, lim, bndU) if conv else [0.0] * n
    cl = conv_gradient(oldL, P, lim, bndU) if conv else [0.0] * n
    uG = [0.0] * n
    uL = [0.0] * n
    for i in range(n):
        pL = p[0] if i == 0 else 0.5 * (p[i - 1] + p[i])
        pR = p[n - 1] if i == n - 1 else 0.5 * (p[i] + p[i + 1])
        dpdx = (pR - pL) / dx
        rG = wall(rhoG[i], muG, oldG[i], P)
        rL = wall(rhoL, muL, oldL[i], P)
        ai = a[i]
        ag = 1.0 - ai
        if ai <= 1e-12:
            uG[i] = oldG[i] + dt * (-dpdx - rG - rhoG[i] * cg[i]) / rhoG[i]
            uL[i] = uG[i]
        elif ag <= 1e-12:
            uL[i] = oldL[i] + dt * (-dpdx - rL - rhoL * cl[i]) / rhoL
            uG[i] = uL[i]
        else:
            mG = ag * rhoG[i] / dt
            mL = ai * rhoL / dt
            K = P["drag"] * abs(oldG[i] - oldL[i])
            bG = mG * oldG[i] - ag * (dpdx + rG) - ag * rhoG[i] * cg[i]
            bL = mL * oldL[i] - ai * (dpdx + rL) - ai * rhoL * cl[i]
            det = mG * mL + K * (mG + mL)
            uG[i] = ((mL + K) * bG + K * bL) / det
            uL[i] = (K * bG + (mG + K) * bL) / det
    num = den = 0.0
    for i in range(n):
        ag = 1.0 - a[i]
        num += dx * (ag * rhoG[i] * uG[i] + a[i] * rhoL * uL[i])
        den += dx * (ag * rhoG[i] + a[i] * rhoL)
    vm = num / den
    slip = [uG[i] - uL[i] for i in range(n)]
    return uG, uL, vm, slip


def godunov_quadratic(qa, qb, qc, aL, aR):
    fL = qc + aL * (qb + qa * aL)
    if aL == aR:
        return fL
    fR = qc + aR * (qb + qa * aR)
    shock = aL > aR if qa > 0.0 else aL < aR
    if shock:
        s = (fL - fR) / (aL - aR)
        return fL if s >= 0.0 else fR
    if qa == 0.0:
        return fL if qb >= 0.0 else fR
    sonic = -qb / (2.0 * qa)
    lo, hi = min(aL, aR), max(aL, aR)
    a = min(max(sonic, lo), hi)
    return qc + a * (qb + qa * a)


def holdup_step(prev_cells, P, lim=None, conv=True, bndA=True, bndU=True):
    n, dx, dt = P["n"], P["dx"], P["dt"]
    a = [c["alpha"] for c in prev_cells]
    uG, uL, vm, slip = phase_step(prev_cells, P, lim, conv, bndU)
    slope = limited_slopes(lim, a, bndA)
    flux = [0.0] * (n + 1)
    aR0 = clamp01(a[0] - 0.5 * slope[0]) if (lim is not None and bndA) \
        else a[0]
    flux[0] = godunov_quadratic(slip[0], vm - slip[0], 0.0, P["aIn"], aR0)
    for j in range(1, n):
        if lim is None:
            aL, aR = a[j - 1], a[j]
        else:
            aL = clamp01(a[j - 1] + 0.5 * slope[j - 1])
            aR = clamp01(a[j] - 0.5 * slope[j])
        s = 0.5 * (slip[j - 1] + slip[j])
        flux[j] = godunov_quadratic(s, vm - s, 0.0, aL, aR)
    aN = clamp01(a[n - 1] + 0.5 * slope[n - 1]) \
        if (lim is not None and bndA) else a[n - 1]
    sN = slip[n - 1]
    flux[n] = sN * aN * aN + (vm - sN) * aN
    anew = []
    for i in range(n):
        v = a[i] + dt / dx * (flux[i] - flux[i + 1])
        anew.append(min(max(v, 0.0), 1.0))
    return uG, uL, anew


def replay_explicit(frames, P, lim, conv=True, bndA=True, bndU=True):
    eu = el = ea = 0.0
    n = P["n"]
    for k in range(1, len(frames)):
        prev = [frames[k - 1]["cells"][i] for i in range(n)]
        uG, uL, anew = holdup_step(prev, P, lim, conv, bndA, bndU)
        for i in range(n):
            c = frames[k]["cells"][i]
            eu = max(eu, abs(uG[i] - c["uG"]) / max(abs(c["uG"]), 1e-12))
            el = max(el, abs(uL[i] - c["uL"]) / max(abs(c["uL"]), 1e-12))
            ea = max(ea, abs(anew[i] - c["alpha"])
                     / max(abs(c["alpha"]), 1e-12))
    return eu, el, ea


# ---- implicitPV four-row residual ------------------------------------------
def gasMass(fr, P):
    out = {}
    for i, d in fr["cells"].items():
        out[i] = d["p"] * (1.0 - d["alpha"]) * P["dx"] / \
            (P["gasR"] * P["T0"])
    return out


def state_of(fr, P):
    n, dx = P["n"], P["dx"]
    uG, uL, a, m = [], [], [], []
    for i in range(n):
        d = fr["cells"][i]
        uG.append(d["uG"])
        uL.append(d["uL"])
        a.append(d["alpha"])
        m.append(d["p"] * (1.0 - d["alpha"]) * dx / (P["gasR"] * P["T0"]))
    return uG, uL, a, m


def lf_flux(qa, qb, aL, aR):
    fpL, fpR = qb + 2.0 * qa * aL, qb + 2.0 * qa * aR
    lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
    return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR)) \
        - 0.5 * lam * (aR - aL)


def conv_implicit_flux(xv, xc, n, dx):
    """First-order implicit conv vector (5.523): frozen donor branch at xc,
    flux value 0.5*xv[donor]^2 at the new iterate, zero-gradient ends."""
    g = [0.0] * n
    for i in range(n):
        xi = xv[i]
        if i == 0:
            g[i] -= 0.5 * xi * xi / dx
        elif 0.5 * (xc[i - 1] + xc[i]) >= 0.0:
            g[i] -= 0.5 * xv[i - 1] * xv[i - 1] / dx
        else:
            g[i] -= 0.5 * xi * xi / dx
        if i == n - 1:
            g[i] += 0.5 * xi * xi / dx
        elif 0.5 * (xc[i] + xc[i + 1]) >= 0.0:
            g[i] += 0.5 * xi * xi / dx
        else:
            g[i] += 0.5 * xv[i + 1] * xv[i + 1] / dx
    return g


def conv_implicit_flux_limited(xv, xr, sl, n, dx, bndU=True):
    g = [0.0] * n
    for i in range(n):
        xi = xv[i]
        if i == 0:
            val = xi - 0.5 * sl[0] if bndU else xi
            g[i] -= 0.5 * val * val / dx
        else:
            meanC = 0.5 * ((xr[i - 1] + 0.5 * sl[i - 1])
                           + (xr[i] - 0.5 * sl[i]))
            if meanC >= 0.0:
                val = xv[i - 1] + 0.5 * sl[i - 1]
                g[i] -= 0.5 * val * val / dx
            else:
                val = xi - 0.5 * sl[i]
                g[i] -= 0.5 * val * val / dx
        if i == n - 1:
            val = xi + 0.5 * sl[n - 1] if bndU else xi
            g[i] += 0.5 * val * val / dx
        else:
            meanC = 0.5 * ((xr[i] + 0.5 * sl[i])
                           + (xr[i + 1] - 0.5 * sl[i + 1]))
            if meanC >= 0.0:
                val = xi + 0.5 * sl[i]
                g[i] += 0.5 * val * val / dx
            else:
                val = xv[i + 1] - 0.5 * sl[i + 1]
                g[i] += 0.5 * val * val / dx
    return g


def residual(X, Xold, P, limiter=None, limited=True, bndA=True, bndU=True,
             limSide=True):
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D = P["D"]
    rr = P["rough"] / D
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0, rhoGd = P["gasR"], P["T0"], P["rhoG"]
    uG, uL, a, m = X
    uG0, uL0, a0, m0 = Xold
    uGC, uLC, aC, mC = Xold
    useLim = limited and limiter is not None
    slG = limited_slopes(limiter, uGC, bndU) if useLim else [0.0] * n
    slL = limited_slopes(limiter, uLC, bndU) if useLim else [0.0] * n
    slA = limited_slopes(limiter, aC, bndA) if useLim else [0.0] * n
    kAg, kDeg = 1e-8, 1e-12
    mFloor = 1e-12 * rhoGd
    R = [0.0] * (4 * n)
    noLiq = [aC[i] <= kDeg for i in range(n)]
    noGas = [1.0 - aC[i] <= kDeg for i in range(n)]

    pS = [m0[i] * gasR * T0 / (max(1.0 - a0[i], kAg) * dx)
          for i in range(n)]
    Pf = [pS[0] if j == 0 else (pS[n - 1] if j == n else
                                0.5 * (pS[j - 1] + pS[j]))
          for j in range(n + 1)]
    dpdx = [(Pf[i + 1] - Pf[i]) / dx for i in range(n)]

    slipC = [uGC[i] - uLC[i] for i in range(n)]
    mom = mass = 0.0
    for i in range(n):
        ag = 1.0 - aC[i]
        rg = mC[i] / (ag * dx) if ag > kDeg else rhoGd
        mom += (ag * rg * uGC[i] + aC[i] * rhoL * uLC[i]) * dx
        mass += (ag * rg + aC[i] * rhoL) * dx
    vMc = mom / mass
    momX = massX = 0.0
    for i in range(n):
        ag = 1.0 - a[i]
        rg = m[i] / (ag * dx) if ag > kDeg else rhoGd
        momX += (ag * rg * uG[i] + a[i] * rhoL * uL[i]) * dx
        massX += (ag * rg + a[i] * rhoL) * dx
    vMt = momX / massX

    Kc, cG, cL = [], [], []
    for i in range(n):
        ag = 1.0 - aC[i]
        Kc.append(P["drag"] * abs(slipC[i]))
        rg = mC[i] / (ag * dx) if ag > kDeg else rhoGd
        vg, vl = abs(uGC[i]), abs(uLC[i])
        cG.append(0.0 if vg == 0.0 else
                  churchill(rg * vg * D / muG, rr) * 0.5 * rg * vg / D)
        cL.append(0.0 if vl == 0.0 else
                  churchill(rhoL * vl * D / muL, rr) * 0.5 * rhoL * vl / D)

    def face_slip(j):
        if j == 0:
            return slipC[0]
        if j == n:
            return slipC[n - 1]
        return 0.5 * (slipC[j - 1] + slipC[j])

    qaF = [face_slip(j) for j in range(n + 1)]
    qbF = [vMc - qaF[j] for j in range(n + 1)]

    def face_states(j):
        if j == 0:
            aR = clamp01(a[0] - 0.5 * slA[0]) if (useLim and bndA) else a[0]
            return P["aIn"], aR
        if j == n:
            if useLim and bndA:
                aF = clamp01(a[n - 1] + 0.5 * slA[n - 1])
                return aF, aF
            return a[n - 1], a[n - 1]
        if useLim:
            return (clamp01(a[j - 1] + 0.5 * slA[j - 1]),
                    clamp01(a[j] - 0.5 * slA[j]))
        return a[j - 1], a[j]

    Ff = []
    for j in range(n + 1):
        aL, aR = face_states(j)
        Ff.append(lf_flux(qaF[j], vMt - qaF[j], aL, aR))
    gvol = [vMt - Ff[j] for j in range(n + 1)]

    rhoIn = P["pIn"] / (gasR * T0)
    rhoOut = P["pOut"] / (gasR * T0)
    agX = [max(1.0 - a[i], kAg) for i in range(n)]
    rhoX = [m[i] / (agX[i] * dx) for i in range(n)]
    rhoUp = []
    for j in range(n + 1):
        if useLim and limSide:
            if j == 0:
                aLc = P["aIn"]
                aRc = clamp01(aC[0] - 0.5 * slA[0]) if bndA else aC[0]
            elif j == n:
                if bndA:
                    aFc = clamp01(aC[n - 1] + 0.5 * slA[n - 1])
                    aLc, aRc = aFc, aFc
                else:
                    aLc, aRc = aC[n - 1], aC[n - 1]
            else:
                aLc = clamp01(aC[j - 1] + 0.5 * slA[j - 1])
                aRc = clamp01(aC[j] - 0.5 * slA[j])
            gvC = vMc - lf_flux(qaF[j], qbF[j], aLc, aRc)
        else:
            gvC = vMc - lf_flux(
                qaF[j], qbF[j],
                P["aIn"] if j == 0 else aC[j - 1],
                aC[n - 1] if j == n else aC[j])
        if gvC >= 0.0:
            if j == 0:
                rhoUp.append(rhoIn)
            else:
                rhoUp.append(rhoX[j - 1])
        else:
            if j == n:
                rhoUp.append(rhoOut)
            else:
                rhoUp.append(rhoX[j])
    gmFace = [rhoUp[j] * gvol[j] for j in range(n + 1)]

    convOn = P["conv"]
    if convOn:
        if useLim:
            cvG = conv_implicit_flux_limited(uG, uGC, slG, n, dx, bndU)
            cvL = conv_implicit_flux_limited(uL, uLC, slL, n, dx, bndU)
        else:
            cvG = conv_implicit_flux(uG, uGC, n, dx)
            cvL = conv_implicit_flux(uL, uLC, n, dx)
    else:
        cvG = [0.0] * n
        cvL = [0.0] * n

    for i in range(n):
        ai, ag = a[i], max(1.0 - a[i], kAg)
        mi = m[i]
        mEff = max(mi, mFloor * dx)
        if noGas[i]:
            R[4 * i + 0] = uG[i] - uL[i]
        else:
            R[4 * i + 0] = mEff / dx * (uG[i] - uG0[i]) + dt * (
                ag * dpdx[i] + ag * cG[i] * uG[i]
                + Kc[i] * (uG[i] - uL[i]))
            if convOn:
                R[4 * i + 0] += dt * (mEff / dx) * cvG[i]
        if noLiq[i]:
            R[4 * i + 1] = uL[i] - uG[i]
        else:
            R[4 * i + 1] = ai * rhoL * (uL[i] - uL0[i]) + dt * (
                ai * dpdx[i] + ai * cL[i] * uL[i]
                + Kc[i] * (uL[i] - uG[i]))
            if convOn:
                R[4 * i + 1] += dt * ai * rhoL * cvL[i]
        R[4 * i + 2] = ai - a0[i] + dt / dx * (Ff[i + 1] - Ff[i])
        R[4 * i + 3] = mi if noGas[i] else \
            mi - m0[i] + dt * (gmFace[i + 1] - gmFace[i])
    return R


def replay_residual(text, P, limiter, bndA=True, bndU=True, limSide=True):
    """Worst |residual| over all frames for the selected coverage flags; also
    the worst |R - R_full| against the full coverage residual."""
    fr = parse(text)
    worst = worstDiff = 0.0
    for k in range(1, len(fr)):
        X = state_of(fr[k], P)
        Xo = state_of(fr[k - 1], P)
        R = residual(X, Xo, P, limiter=limiter, limited=True, bndA=bndA,
                     bndU=bndU, limSide=limSide)
        Rfull = residual(X, Xo, P, limiter=limiter, limited=True, bndA=True,
                         bndU=True, limSide=True)
        worst = max(worst, max(abs(v) for v in R))
        worstDiff = max(worstDiff,
                        max(abs(u - v) for u, v in zip(R, Rfull)))
    return worst, worstDiff, fr


def maxdiff_last(outa, outb):
    fa, fb = parse(outa)[-1], parse(outb)[-1]
    n = len(fa["cells"])
    return tuple(max(abs(fa["cells"][i][k] - fb["cells"][i][k])
                     for i in range(n))
                 for k in ("uG", "uL", "alpha"))


def bounds_tv(name, text, P):
    fr = parse(text)
    a0 = [fr[0]["cells"][i]["alpha"] for i in range(P["n"])]
    lo, hi = min(a0), max(a0)
    amin = min(min(d["alpha"] for d in f["cells"].values()) for f in fr)
    amax = max(max(d["alpha"] for d in f["cells"].values()) for f in fr)
    tv0 = sum(abs(a0[i + 1] - a0[i]) for i in range(P["n"] - 1))
    tvw = 0.0
    for k in range(1, len(fr)):
        tv = sum(abs(fr[k]["cells"][i + 1]["alpha"]
                     - fr[k]["cells"][i]["alpha"])
                 for i in range(P["n"] - 1))
        tvw = max(tvw, tv - tv0)
    good = True
    for f in fr:
        for d in f["cells"].values():
            if not (0.0 - 1e-12 <= d["alpha"] <= 1.0 + 1e-12):
                good = False
            if not (d["p"] == d["p"] and abs(d["p"]) < 1e18):
                good = False
            if abs(d["s"] - (d["uG"] - d["uL"])) > 1e-9:
                good = False
        if any(v < -1e-9 for v in gasMass(f, P).values()):
            good = False
    ok(name + ": realisable (alpha in [0,1], finite p, gas mass >= 0, "
       "slip = uG-uL)", good)
    ok(name + ": holdup stays in the initial bounds (%.6f..%.6f)"
       % (amin, amax), amin >= lo - 1e-9 and amax <= hi + 1e-9)
    ok(name + ": holdup total variation does not grow (excess %.2e)" % tvw,
       tvw <= 1e-9, f"excess {tvw:.3e}")
    return fr


def main():
    baseB = CASE_B.read_text()
    baseS = CASE_S.read_text()
    PB = params(CASE_B)
    PS = params(CASE_S)

    # ---- A. explicit arm boundary coverage ---------------------------------
    print("Part A: explicit arm boundary coverage (caseBoundary)")
    expDeck = baseB.replace("implicitPV true; ", "")
    rcE, outE = run_text(expDeck, "A_explicit")
    ok("A: explicit limiter deck exits 0", rcE == 0,
       outE.splitlines()[-1] if outE else "no output")
    PE = params_text(expDeck)
    lim0 = PE["limiter"]
    fr = parse(outE)
    eu, el, ea = replay_explicit(fr, PE, lim0, True, True, True)
    ok("A: boundary-inclusive explicit replay closes (%.2e / %.2e / %.2e)"
       % (eu, el, ea), eu < 1e-8 and el < 1e-8 and ea < 1e-8,
       f"uG={eu:.3e} uL={el:.3e} alpha={ea:.3e}")
    eu0, el0, ea0 = replay_explicit(fr, PE, lim0, True, False, False)
    ok("A: first-order-boundary replay fails on the same frames "
       "(%.2e / %.2e / %.2e)" % (eu0, el0, ea0),
       max(eu0, el0, ea0) > 1e-4, f"uG={eu0:.3e} uL={el0:.3e} alpha={ea0:.3e}")
    ok("A: boundary reconstruction changes the replay by a resolved amount",
       max(abs(eu - eu0), abs(el - el0), abs(ea - ea0)) > 1e-4,
       "delta %.3e" % max(abs(eu - eu0), abs(el - el0), abs(ea - ea0)))
    euh, elh, eah = replay_explicit(fr, PE, lim0, True, False, True)
    ok("A: holdup-boundary reconstruction is resolved (%.2e / %.2e / %.2e)"
       % (euh, elh, eah), max(euh, elh, eah) > 1e-6,
       f"uG={euh:.3e} uL={elh:.3e} alpha={eah:.3e}")
    eum, elm, eam = replay_explicit(fr, PE, lim0, True, True, False)
    ok("A: momentum-boundary reconstruction is resolved (%.2e / %.2e / %.2e)"
       % (eum, elm, eam), max(eum, elm, eam) > 1e-6,
       f"uG={eum:.3e} uL={elm:.3e} alpha={eam:.3e}")

    # ---- B. implicitPV holdup boundary coverage ----------------------------
    print("Part B: implicitPV boundary coverage (caseBoundary)")
    rc, out = run(CASE_B)
    ok("B: caseBoundary exits 0", rc == 0,
       out.splitlines()[-1] if out else "no output")
    lim = PB["limiter"]
    ok("B: deck declares limiter MC", lim == "MC", f"got {lim}")
    wFull, _, frB = replay_residual(out, PB, lim, True, True, True)
    ok("B: boundary-inclusive four-row residual closes (max %.3e)" % wFull,
       wFull < 1e-7, f"max {wFull:.3e}")
    wA, dA, _ = replay_residual(out, PB, lim, False, True, True)
    ok("B: holdup-boundary-off residual fails (max %.3e)" % wA, wA > 1e-4,
       f"max {wA:.3e}")
    ok("B: holdup-boundary reconstruction changes the residual (max %.3e)"
       % dA, dA > 1e-4, f"diff {dA:.3e}")
    wU, dU, _ = replay_residual(out, PB, lim, True, False, True)
    ok("B: momentum-boundary-off residual fails (max %.3e)" % wU, wU > 1e-5,
       f"max {wU:.3e}")
    ok("B: momentum-boundary reconstruction changes the residual (max %.3e)"
       % dU, dU > 1e-5, f"diff {dU:.3e}")
    wOld, dOld, _ = replay_residual(out, PB, lim, False, False, False)
    ok("B: pre-5.547 (interior-only) residual fails (max %.3e)" % wOld,
       wOld > 1e-4 and dOld > 1e-4, f"max {wOld:.3e} diff {dOld:.3e}")
    bounds_tv("B: caseBoundary", out, PB)

    # ---- C. fFaceC side branch ---------------------------------------------
    print("Part C: fFaceC side branch (caseSide)")
    rcS, outS = run(CASE_S)
    ok("C: caseSide exits 0", rcS == 0,
       outS.splitlines()[-1] if outS else "no output")
    limS = PS["limiter"]
    ok("C: side deck declares limiter MC", limS == "MC", f"got {limS}")
    wS, _, frS = replay_residual(outS, PS, limS, True, True, True)
    ok("C: side-limited residual closes (max %.3e)" % wS, wS < 1e-7,
       f"max {wS:.3e}")
    wSS, dSS, _ = replay_residual(outS, PS, limS, True, True, False)
    ok("C: first-order fFaceC residual fails (max %.3e)" % wSS, wSS > 1e-5,
       f"max {wSS:.3e}")
    ok("C: limited fFaceC changes the residual (max %.3e)" % dSS,
       dSS > 1e-5, f"diff {dSS:.3e}")
    # structural: only gas-mass rows may differ
    onlyGas = True
    for k in range(1, len(frS)):
        X = state_of(frS[k], PS)
        Xo = state_of(frS[k - 1], PS)
        Rf = residual(X, Xo, PS, limiter=limS, limited=True, bndA=True,
                      bndU=True, limSide=True)
        Rs = residual(X, Xo, PS, limiter=limS, limited=True, bndA=True,
                      bndU=True, limSide=False)
        for i in range(len(Rf)):
            if Rf[i] != Rs[i] and i % 4 != 3:
                onlyGas = False
    ok("C: limited fFaceC changes only the gas-mass rows", onlyGas)
    # independent side-flip count at the frozen coefficient states
    flipFrames = 0
    n = PS["n"]
    dx = PS["dx"]
    rhoL, rhoGd, gasR, T0 = PS["rhoL"], PS["rhoG"], PS["gasR"], PS["T0"]
    for k in range(1, len(frS)):
        uGC, uLC, aC, mC = state_of(frS[k - 1], PS)
        slA = limited_slopes(limS, aC, True)
        mom = mass = 0.0
        for i in range(n):
            ag = 1.0 - aC[i]
            rg = mC[i] / (ag * dx) if ag > 1e-12 else rhoGd
            mom += (ag * rg * uGC[i] + aC[i] * rhoL * uLC[i]) * dx
            mass += (ag * rg + aC[i] * rhoL) * dx
        vMc = mom / mass
        slip = [uGC[i] - uLC[i] for i in range(n)]
        hasFlip = False
        for j in range(n + 1):
            qa = slip[0] if j == 0 else (slip[n - 1] if j == n
                                         else 0.5 * (slip[j - 1] + slip[j]))
            qb = vMc - qa
            if j == 0:
                aL, aR = PS["aIn"], clamp01(aC[0] - 0.5 * slA[0])
                aL0, aR0 = PS["aIn"], aC[0]
            elif j == n:
                aF = clamp01(aC[n - 1] + 0.5 * slA[n - 1])
                aL = aR = aF
                aL0 = aR0 = aC[n - 1]
            else:
                aL = clamp01(aC[j - 1] + 0.5 * slA[j - 1])
                aR = clamp01(aC[j] - 0.5 * slA[j])
                aL0, aR0 = aC[j - 1], aC[j]
            gL = vMc - lf_flux(qa, qb, aL, aR)
            gF = vMc - lf_flux(qa, qb, aL0, aR0)
            if (gL >= 0.0) != (gF >= 0.0):
                hasFlip = True
        if hasFlip:
            flipFrames += 1
    ok("C: limited and first-order fFaceC pick opposite sides on %d frames"
       % flipFrames, flipFrames > 0)
    bounds_tv("C: caseSide", outS, PS)

    # ---- D. byte-identical default twin and measured limiter effect --------
    print("Part D: limiter none / deleted-key twins")
    noneB = baseB.replace("limiter MC;", "limiter none;")
    bareB = baseB.replace("    limiter MC;\n", "")
    if bareB == baseB:
        bareB = baseB.replace("limiter MC; ", "")
    rcN, outN = run_text(noneB, "D_none")
    rcB, outB = run_text(bareB, "D_bare")
    ok("D: limiter none exits 0", rcN == 0 and rcB == 0, f"rc={rcN}/{rcB}")
    ok("D: limiter none is byte-identical to the deleted key (implicit)",
       outN == outB)
    ok("D: limiter MC differs from the deleted-key implicit deck",
       outB != out)
    noneE = noneB.replace("implicitPV true; ", "")
    bareE = bareB.replace("implicitPV true; ", "")
    rcNE, outNE = run_text(noneE, "D_none_exp")
    rcBE, outBE = run_text(bareE, "D_bare_exp")
    ok("D: limiter none is byte-identical to the deleted key (explicit)",
       rcNE == 0 and rcBE == 0 and outNE == outBE)
    ok("D: limiter MC differs from the deleted-key explicit deck",
       outNE != outE)
    # first-order residual closes on the limiter-none implicit output
    PN = params_text(noneB)
    wN = 0.0
    frN = parse(outN)
    for k in range(1, len(frN)):
        X = state_of(frN[k], PN)
        Xo = state_of(frN[k - 1], PN)
        R = residual(X, Xo, PN, limiter=None, limited=False)
        wN = max(wN, max(abs(v) for v in R))
    ok("D: limiter-none residual closes first order (max %.3e)" % wN,
       wN < 1e-7, f"max {wN:.3e}")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
