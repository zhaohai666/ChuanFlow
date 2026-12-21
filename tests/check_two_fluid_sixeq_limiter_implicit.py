#!/usr/bin/env python3
"""5.544 (P0-1): opt-in MUSCL/TVD limiter on the implicitPV block-Newton arm
(chflow-1d-twofluid).

usage: check_two_fluid_sixeq_limiter_implicit.py <exe> <caseLimiterImplicit>

The 5.543 limited slopes now also drive the implicitPV four-row residual:
with `sixEquation { limiter minmod|vanLeer|MC|superbee; implicitPV true; }`
the holdup faces are rebuilt as
  a_L = clamp(a[j-1] + 0.5 s_a[j-1], 0, 1),  a_R = clamp(a[j] - 0.5 s_a[j], 0, 1)
with the limited slopes s_a taken from the lagged coefficient state
Xc = Xold (the same old-time lag every upwind/LF branch of the block-Newton
scheme already carries) and fed into the Lax-Friedrichs holdup flux; with
`convection true` the phase-velocity u^2/2 flux uses the reconstructed donor
states u_L/u_R built from the lagged slopes of uG/uL. 5.547 extends the same
limited reconstruction to the boundary faces (linear-extrapolation ghost at
the boundary cells; inlet keeps the Dirichlet state, outlet uses the
extrapolated boundary cell) and to the frozen gas-mass upwind side selector
fFaceC. The slopes enter the residual as constant offsets on the new-time
cell values, so the analytic Jacobian stays the exact derivative w.r.t. the
[uG, uL, alpha, gasMass] iterate, and the reported face flux
(recomputeImplicitFaceFluxes / the explicit outlet's G = vM - F identity)
carries the same limited reconstruction so the conservation budget the
Newton closed is the one the report re-derives. `limiter none` / deleted
key keeps every frame byte-identical to the pre-5.544 implicitPV output.

Part A: fine-dt replay: the four-row implicit residual is re-derived frame by
        frame from the reported columns with the limited faces (closes at the
        output roundoff), fails without the limited terms, every limiter
        replays under its own branch and they are pairwise distinct, the
        implicit arm agrees with the explicit limiter arm at the same dt,
        holdup stays in its initial bounds and the total variation does not
        grow.
Part B: byte-identical `limiter none` twin and the measured limiter effect.
Part C: saddlePoint arm with the limiter (live pressure columns plus the
        limited holdup and convection faces) replays and stays realisable.
Part D: coarse CFL-free arm: the explicit limiter twin is refused by the CFL
        guard, the implicit limiter arm runs to the end with the holdup and
        gas-mass budgets closed per frame and the limited residual replayed.
Part E: loud refusals (unknown limiter, limiter with rows disabled,
        non-convergence, unknown key).
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = Path(sys.argv[2])
TMP = Path(tempfile.mkdtemp(prefix="chflow-sixeqlimiterimp-"))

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
    bd = re.search(r"boundaries\s*\{(.*?)\}", s, re.S).group(1)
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
        "saddle": "saddlePoint true" in s,
        "conv": "convection true" in s,
        "limiter": None if (m is None or m.group(1) == "none")
        else m.group(1),
    }


# ---- independent closure laws / limited four-row implicit residual ----------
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
    s = []
    n = len(a)
    for i in range(n):
        if boundary and n > 1:
            # 5.547: linear-extrapolation ghost at the boundary cells.
            aL = 2.0 * a[0] - a[1] if i == 0 else a[i - 1]
            aR = 2.0 * a[-1] - a[-2] if i == n - 1 else a[i + 1]
        else:
            aL = a[0] if i == 0 else a[i - 1]
            aR = a[-1] if i == n - 1 else a[i + 1]
        s1 = a[i] - aL
        if s1 == 0.0:
            s.append(0.0)
        else:
            s2 = aR - a[i]
            s.append(tvd_phi(lim, s2 / s1) * s1)
    return s


def clamp01(v):
    return min(max(v, 0.0), 1.0)


def conv_implicit_flux(xv, xc, n, dx):
    """The 5.523 implicit conv vector: frozen donor branch at xc, flux value
    0.5*xv[donor]^2 at the new iterate, zero-gradient end ghosts."""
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


def conv_implicit_flux_limited(xv, xr, sl, n, dx, boundary=True):
    """5.544 limited version: interior faces reconstruct donor states
    x_L = xv[j-1] + 0.5 sl[j-1], x_R = xv[j] - 0.5 sl[j] with the slope
    offsets from the lagged state xr; the donor sign is the face mean of the
    reconstructed lagged state. 5.547: with boundary=True the boundary faces
    use the limited extrapolation of the boundary cell (val = x[0] - 0.5
    sl[0] / x[n-1] + 0.5 sl[n-1]); boundary=False keeps the pre-5.547 cell
    value (negative control)."""
    g = [0.0] * n
    for i in range(n):
        xi = xv[i]
        if i == 0:
            val = xi - 0.5 * sl[0] if boundary else xi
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
            val = xi + 0.5 * sl[n - 1] if boundary else xi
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


def gasMass(fr, P):
    out = {}
    for i, d in fr["cells"].items():
        out[i] = d["p"] * (1.0 - d["alpha"]) * P["dx"] / \
            (P["gasR"] * P["T0"])
    return out


def gmFace(fr, j, P):
    F, G = fr["faces"][j]
    if G >= 0:
        rho = (P["pIn"] / (P["gasR"] * P["T0"])) if j == 0 else \
              fr["cells"][j - 1]["p"] / (P["gasR"] * P["T0"])
    else:
        rho = (P["pOut"] / (P["gasR"] * P["T0"])) if j == P["n"] else \
              fr["cells"][j]["p"] / (P["gasR"] * P["T0"])
    return rho * G


def conservation(name, text, P):
    fr = parse(text)
    worstM = worstA = worstId = 0.0
    for k in range(1, len(fr)):
        prev, cur = fr[k - 1], fr[k]
        if not cur["faces"]:
            continue
        m0, m1 = gasMass(prev, P), gasMass(cur, P)
        dM = sum(m1[i] - m0[i] for i in m0)
        budget = P["dt"] * (gmFace(cur, P["n"], P) - gmFace(cur, 0, P))
        worstM = max(worstM, abs(dM + budget))
        dA = sum(cur["cells"][i]["alpha"] - prev["cells"][i]["alpha"]
                 for i in cur["cells"]) * P["dx"]
        F0 = cur["faces"][0][0]
        Fn = cur["faces"][P["n"]][0]
        worstA = max(worstA, abs(dA + P["dt"] * (Fn - F0)))
        for j, (F, G) in cur["faces"].items():
            worstId = max(worstId, abs(F + G - cur["vm"]))
    scale = P["dt"] * max(P["pIn"], P["pOut"]) / (P["gasR"] * P["T0"]) + 1e-12
    ok(name + ": gas-mass conservation closes per frame",
       worstM <= 1e-5 * scale, f"worst {worstM:.3e}")
    ok(name + ": holdup conservation closes per frame",
       worstA <= 1e-5 * P["dt"] * 3.0 * P["dx"] + 1e-12,
       f"worst {worstA:.3e}")
    ok(name + ": F + G = vM on every face", worstId < 1e-9,
       f"worst {worstId:.3e}")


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


def residual(X, Xold, P, limiter=None, conv_flags=True, conv_terms=True,
             limited=True, boundary=True, limSide=True):
    """The converged implicitPV residual R(X; Xold, Xc=Xold), re-derived from
    the published relations. X = (uG, uL, alpha, mG). With limiter set (and
    limited) the holdup and convection faces are the 5.544 reconstructed ones
    with slopes taken from the lagged state Xold; 5.547 extends the same
    limited reconstruction to the boundary faces (`boundary`) and the frozen
    gas-mass upwind side selector fFaceC (`limSide`). boundary=False / limSide=False
    are the pre-5.547 negative controls."""
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D = P["D"]
    rr = P["rough"] / D
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0, rhoGd = P["gasR"], P["T0"], P["rhoG"]
    uG, uL, a, m = X
    uG0, uL0, a0, m0 = Xold
    uGC, uLC, aC, mC = Xold  # Xc = old iterate (frozen coefficients/donors)
    useLim = limited and limiter is not None
    slG = limited_slopes(limiter, uGC, boundary) if useLim else [0.0] * n
    slL = limited_slopes(limiter, uLC, boundary) if useLim else [0.0] * n
    slA = limited_slopes(limiter, aC, boundary) if useLim else [0.0] * n
    kAg, kDeg = 1e-8, 1e-12
    mFloor = 1e-12 * rhoGd
    R = [0.0] * (4 * n)
    noLiq = [aC[i] <= kDeg for i in range(n)]
    noGas = [1.0 - aC[i] <= kDeg for i in range(n)]

    # pressure gradient: lagged old-time EOS, or live at X (saddlePoint)
    if P["saddle"]:
        pS = [m[i] * gasR * T0 / (max(1.0 - a[i], kAg) * dx)
              for i in range(n)]
    else:
        pS = [m0[i] * gasR * T0 / (max(1.0 - a0[i], kAg) * dx)
              for i in range(n)]
    Pf = [pS[0] if j == 0 else (pS[n - 1] if j == n else
                                0.5 * (pS[j - 1] + pS[j]))
          for j in range(n + 1)]
    dpdx = [(Pf[i + 1] - Pf[i]) / dx for i in range(n)]

    # frozen coefficients at Xc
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

    def lf_flux(qa, qb, aL, aR):
        fpL, fpR = qb + 2.0 * qa * aL, qb + 2.0 * qa * aR
        lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
        return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR)) \
            - 0.5 * lam * (aR - aL)

    def face_states(j):
        if j == 0:
            aR = clamp01(a[0] - 0.5 * slA[0]) if (useLim and boundary) \
                else a[0]
            return P["aIn"], aR
        if j == n:
            if useLim and boundary:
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
    rhoUp, side = [], []
    for j in range(n + 1):
        # 5.547: with the limiter the frozen side selector fFaceC uses the
        # same limited reconstruction (at Xc = aC); limSide=False is the
        # pre-5.547 first-order selector (negative control).
        if useLim and limSide:
            if j == 0:
                aLc = P["aIn"]
                aRc = clamp01(aC[0] - 0.5 * slA[0]) if boundary else aC[0]
            elif j == n:
                if boundary:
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
                side.append(-1)
                rhoUp.append(rhoIn)
            else:
                side.append(j - 1)
                rhoUp.append(rhoX[j - 1])
        else:
            if j == n:
                side.append(-2)
                rhoUp.append(rhoOut)
            else:
                side.append(j)
                rhoUp.append(rhoX[j])
    gmFace = [rhoUp[j] * gvol[j] for j in range(n + 1)]

    convOn = conv_flags and P["conv"]
    if convOn:
        if useLim:
            cvG = conv_implicit_flux_limited(uG, uGC, slG, n, dx, boundary)
            cvL = conv_implicit_flux_limited(uL, uLC, slL, n, dx, boundary)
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
            if convOn and conv_terms:
                R[4 * i + 0] += dt * (mEff / dx) * cvG[i]
        if noLiq[i]:
            R[4 * i + 1] = uL[i] - uG[i]
        else:
            R[4 * i + 1] = ai * rhoL * (uL[i] - uL0[i]) + dt * (
                ai * dpdx[i] + ai * cL[i] * uL[i]
                + Kc[i] * (uL[i] - uG[i]))
            if convOn and conv_terms:
                R[4 * i + 1] += dt * ai * rhoL * cvL[i]
        R[4 * i + 2] = ai - a0[i] + dt / dx * (Ff[i + 1] - Ff[i])
        R[4 * i + 3] = mi if noGas[i] else \
            mi - m0[i] + dt * (gmFace[i + 1] - gmFace[i])
    return R


def replay_residual(text, P, limiter, limited=True):
    """Max |residual| over all frames for the given limiter branch; also the
    max difference against the first-order residual and the first-order
    residual norm itself (the negative control)."""
    fr = parse(text)
    worstL = worstDiff = worstFirst = 0.0
    for k in range(1, len(fr)):
        X = state_of(fr[k], P)
        Xo = state_of(fr[k - 1], P)
        Rl = residual(X, Xo, P, limiter=limiter, limited=limited)
        Rf = residual(X, Xo, P, limiter=limiter, limited=False)
        worstL = max(worstL, max(abs(v) for v in Rl))
        worstFirst = max(worstFirst, max(abs(v) for v in Rf))
        worstDiff = max(worstDiff,
                        max(abs(a - b) for a, b in zip(Rl, Rf)))
    return worstL, worstDiff, worstFirst, fr


def maxdiff_last(outa, outb):
    fa, fb = parse(outa)[-1], parse(outb)[-1]
    n = len(fa["cells"])
    return tuple(max(abs(fa["cells"][i][k] - fb["cells"][i][k])
                     for i in range(n))
                 for k in ("uG", "uL", "alpha"))


def realisable(name, text, P):
    fr = parse(text)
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


def main():
    base = CASE.read_text()
    P = params(CASE)
    LIMS = ["minmod", "vanLeer", "MC", "superbee"]

    # ---- A. fine-dt replay -------------------------------------------------
    print("Part A: fine implicit limiter replay (caseLimiterImplicit.dict)")
    rc, out = run(CASE)
    ok("A: fine implicit limiter arm exits 0", rc == 0,
       out.splitlines()[-1] if out else "no output")
    lim0 = P["limiter"]
    ok("A: deck declares limiter MC", lim0 == "MC", f"got {lim0}")
    worstL, worstDiff, worstFirst, fr = replay_residual(out, P, lim0)
    ok("A: limited four-row residual closes on the MC arm (max %.3e)"
       % worstL, worstL < 1e-7, f"max {worstL:.3e}")
    ok("A: first-order residual fails on the same frames (max %.3e)"
       % worstFirst, worstFirst > 1e-4, f"max {worstFirst:.3e}")
    ok("A: the limited faces change the residual by a resolved amount "
       "(max %.3e)" % worstDiff, worstDiff > 1e-4, f"max {worstDiff:.3e}")

    outs = {}
    for lim in LIMS:
        txt = base.replace("limiter MC;", "limiter %s;" % lim)
        rcL, outL = run_text(txt, "A_" + lim)
        ok("A: limiter %s exits 0" % lim, rcL == 0,
           outL.splitlines()[-1] if outL else "no output")
        outs[lim] = outL
        PL = params_text(txt)
        wL, wD, wF, _ = replay_residual(outL, PL, lim)
        ok("A: %s replays under its own limited branch (max %.3e)"
           % (lim, wL), wL < 1e-7, f"max {wL:.3e}")
        ok("A: %s residual fails under the first-order branch (max %.3e)"
           % (lim, wF), wF > 1e-4, f"max {wF:.3e}")
    for i in range(len(LIMS)):
        for j in range(i + 1, len(LIMS)):
            ok("A: %s and %s produce distinct last frames"
               % (LIMS[i], LIMS[j]), outs[LIMS[i]] != outs[LIMS[j]])

    # explicit reference at the same dt: the key removed (no implicitPV)
    expFine = base.replace("implicitPV true; ", "")
    rcE, outE = run_text(expFine, "A_explicit")
    ok("A: fine explicit limiter twin exits 0", rcE == 0,
       outE.splitlines()[-1] if outE else "no output")
    duG, duL, da = maxdiff_last(out, outE)
    ok("A: fine implicit limiter agrees with explicit limiter arm "
       "(duG %.2e duL %.2e da %.2e)" % (duG, duL, da),
       duG < 1e-3 and duL < 1e-4 and da < 5e-3,
       f"duG={duG:.3e} duL={duL:.3e} da={da:.3e}")

    # bounds and TV
    a0 = [fr[0]["cells"][i]["alpha"] for i in range(P["n"])]
    lo, hi = min(a0), max(a0)
    for lim in LIMS:
        f = parse(outs[lim])
        amin = min(min(d["alpha"] for d in x["cells"].values()) for x in f)
        amax = max(max(d["alpha"] for d in x["cells"].values()) for x in f)
        tv0 = sum(abs(f[0]["cells"][i + 1]["alpha"]
                      - f[0]["cells"][i]["alpha"]) for i in range(P["n"] - 1))
        tvw = 0.0
        for k in range(1, len(f)):
            tv = sum(abs(f[k]["cells"][i + 1]["alpha"]
                         - f[k]["cells"][i]["alpha"])
                     for i in range(P["n"] - 1))
            tvw = max(tvw, tv - tv0)
        ok("A: %s keeps holdup inside the initial bounds "
           "(alpha in [%.6f, %.6f])" % (lim, amin, amax),
           amin >= lo - 1e-9 and amax <= hi + 1e-9)
        ok("A: %s does not grow the holdup total variation (excess %.2e)"
           % (lim, tvw), tvw <= 1e-9, f"excess {tvw:.3e}")

    # ---- B. byte-identical default and limiter effect ----------------------
    print("Part B: byte-identical default and measured limiter effect")
    noneDeck = base.replace("limiter MC;", "limiter none;")
    bareDeck = base.replace("    limiter MC;\n", "")
    if bareDeck == base:
        bareDeck = base.replace("limiter MC; ", "")
    rcN, outN = run_text(noneDeck, "B_none")
    rcB, outB = run_text(bareDeck, "B_bare")
    ok("B: limiter none exits 0", rcN == 0, f"rc={rcN}")
    ok("B: limiter none is byte-identical to the deleted key on the implicit "
       "deck", rcN == 0 and rcB == 0 and outN == outB)
    ok("B: the deleted-key implicit deck differs from limiter MC",
       outB != out)
    # first-order replay closes on the limiter-none output
    PN = params_text(noneDeck)
    wN, _, _, _ = replay_residual(outN, PN, None)
    ok("B: limiter-none four-row residual closes first order (max %.3e)"
       % wN, wN < 1e-7, f"max {wN:.3e}")
    # ---- C. saddle-point arm ----------------------------------------------
    print("Part C: saddlePoint arm with the limiter")
    sd = base.replace("limiter MC;", "saddlePoint true; limiter MC;")
    rcS, outS = run_text(sd, "C_saddle")
    ok("C: saddle + limiter MC exits 0", rcS == 0,
       outS.splitlines()[-1] if outS else "no output")
    PS = params_text(sd)
    wS, wSD, wSF, _ = replay_residual(outS, PS, "MC")
    ok("C: saddle limited residual closes (max %.3e)" % wS, wS < 3e-3,
       f"max {wS:.3e}")
    ok("C: saddle limited residual differs from first-order (max %.3e)"
       % wSD, wSD > 1e-4, f"max {wSD:.3e}")
    realisable("C: saddle + limiter MC", outS, PS)
    sdOff = base.replace("limiter MC;", "saddlePoint true;")
    rcSO, outSO = run_text(sdOff, "C_saddleoff")
    ok("C: saddle first-order twin exits 0", rcSO == 0, f"rc={rcSO}")
    dg, dl, da = maxdiff_last(outS, outSO)
    ok("C: saddle limiter moves the last frame (duG %.2e duL %.2e da %.2e)"
       % (dg, dl, da), dg > 1e-4 and dl > 1e-6 and da > 1e-4,
       f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    # ---- D. coarse CFL-free arm -------------------------------------------
    print("Part D: coarse CFL-free arm")
    coarse = base.replace("dt 0.004;", "dt 0.8;").replace(
        "endTime 0.1;", "endTime 1.6;")
    PC = params_text(coarse)
    rcC, outC = run_text(coarse, "D_coarse")
    ok("D: coarse implicit limiter arm exits 0", rcC == 0,
       outC.splitlines()[-1] if outC else "no output")
    realisable("D: coarse implicit limiter arm", outC, PC)
    conservation("D: coarse implicit limiter arm", outC, PC)
    wC, wCD, wCF, _ = replay_residual(outC, PC, "MC")
    ok("D: coarse limited residual closes (max %.3e)" % wC,
       wC < 1e-3 and wC < 1e-4 * wCF, f"max {wC:.3e} first {wCF:.3e}")
    ok("D: coarse first-order residual fails (max %.3e)" % wCF, wCF > 0.1,
       f"max {wCF:.3e}")
    expCoarse = coarse.replace("implicitPV true; ", "")
    rcX, outX = run_text(expCoarse, "D_explicit")
    ok("D: explicit limiter twin without implicitPV is refused by the CFL "
       "guard", rcX != 0 and "CFL violated" in outX,
       outX.splitlines()[-1] if outX else "no output")
    coarseOff = coarse.replace("limiter MC;", "limiter none;")
    rcCO, outCO = run_text(coarseOff, "D_coarseoff")
    ok("D: coarse limiter-none twin exits 0", rcCO == 0, f"rc={rcCO}")
    dg, dl, da = maxdiff_last(outC, outCO)
    ok("D: coarse limiter moves the last frame strongly "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-4 and da > 1e-3, f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    # ---- E. loud refusals --------------------------------------------------
    print("Part E: loud refusals")

    def refuses(tag, text, needle):
        rcR, outR = run_text(text, "E_" + tag)
        ok("E: %s refused loudly with %r" % (tag, needle),
           rcR != 0 and needle in outR,
           outR.splitlines()[-1] if outR else "no output")

    refuses("unknownLimiter",
            base.replace("limiter MC;", "limiter bogus;"),
            "sixEquation limiter 'bogus' is not one of")
    refuses("rowsDisabled",
            base.replace("implicitPV true; convection true; limiter MC;",
                         "enable false; convection false; limiter MC;"),
            "sixEquation limiter needs the six-equation rows")
    refuses("nonConvergence",
            base.replace("limiter MC;",
                         "limiter MC; newtonTol 1e-30; newtonMaxIter 2;"),
            "implicitPV Newton not converged")
    refuses("unknownKey",
            base.replace("limiter MC;", "limiter MC; bogus 1;"),
            "sixEquation declares unknown key 'bogus'")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


def params_text(text):
    TMP.mkdir(parents=True, exist_ok=True)
    p = TMP / "_params.dict"
    p.write_text(text)
    return params(p)


if __name__ == "__main__":
    sys.exit(main())
