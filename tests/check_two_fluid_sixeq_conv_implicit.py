#!/usr/bin/env python3
"""5.523 (SIXEQCONVC): phase self-advection inside the six-equation
implicit block-Newton rows (chflow-1d-twofluid).

usage: check_two_fluid_sixeq_conv_implicit.py <exe> <case> <caseCoarse>
                                              <caseSaddle>

The explicit-arm convection law of 5.522 (upwind conservative flux gradient of
u^2/2 with zero-gradient end ghosts) is assembled into the implicitPV
[uG, uL, alpha, gasMass] residual and Jacobian:

  R_gas_i   += dt * (mEff/dx) * convG_i,   mEff = max(mG, 1e-12 rhoG dx)
  R_liq_i   += dt * a * rhoL  * convL_i,

with the donor branch frozen at the old iterate Xc (the same freeze the
holdup/gas-mass flux branches use), the neighbour velocity columns
u_{i-1}/u_{i+1} in the tridiagonal blocks and the gas-mass / alpha columns of
the coefficients. The flux value is 0.5 u_donor(X)^2 so the residual is smooth
in X and the derivative columns are exact; the combination convection true +
implicitPV true is now accepted (the 5.522 explicit-arm refusal is removed).

Anchors:
  A. fine-dt replay: every frame's four-row implicit residual (momentum gas /
     liquid, holdup LF flux, gas mass upwind flux) is re-derived from the
     reported columns alone with the convective term present; it closes at the
     output roundoff, fails without the convective term, and the implicit arm
     agrees with the explicit convection arm at the same dt (O(dt) gap).
  B. byte-identical default: `convection false` equals the deleted key byte for
     byte on both implicit decks; the convection-on implicit arm differs from
     its off twin measurably (holdup fronts drive the u^2/2 gradient).
  C. reverse flow: negative uG0/uL0 exercises the other donor branch; the
     replay closes and the twin difference persists.
  D. coarse CFL-free arm: the deck without implicitPV is refused by the holdup
     CFL guard, the implicit+convection arm runs to the end realisable with
     the conservation budgets closed per frame; the saddle-point arm (live
     pressure columns next to the convective columns) also closes its residual
     and budgets.
  E. loud refusals: non-convergence, non-boolean convection, convection with
     the rows disabled, saddlePoint without implicitPV, unknown key.
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = Path(sys.argv[2])
CASE_COARSE = Path(sys.argv[3])
CASE_SADDLE = Path(sys.argv[4])
TMP = Path(tempfile.mkdtemp(prefix="chflow-sixeqconvc-"))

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
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(m.group(1)), "vm": float(m.group(2)),
                   "dp": float(m.group(3)), "cells": {}, "faces": {}}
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
    if cur is not None:
        frames.append(cur)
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
    }


def gasMass(fr, P):
    out = {}
    for i, d in fr["cells"].items():
        out[i] = d["p"] * (1.0 - d["alpha"]) * P["dx"] / (P["gasR"] * P["T0"])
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
       worstA <= 1e-5 * P["dt"] * 3.0 * P["dx"] + 1e-12, f"worst {worstA:.3e}")
    ok(name + ": F + G = vM on every face", worstId < 1e-9,
       f"worst {worstId:.3e}")


# ---- independent closure laws / four-row implicit residual ------------------
def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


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


def residual(X, Xold, P, conv_flags=True, conv_terms=True):
    """The converged implicitPV residual R(X; Xold, Xc=Xold), re-derived from
    the published relations. X = (uG, uL, alpha, mG)."""
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D = P["D"]
    rr = P["rough"] / D
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0, rhoGd = P["gasR"], P["T0"], P["rhoG"]
    uG, uL, a, m = X
    uG0, uL0, a0, m0 = Xold
    uGC, uLC, aC, mC = Xold  # Xc = old iterate (frozen coefficients/donors)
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

    Ff = []
    for j in range(n + 1):
        aL = P["aIn"] if j == 0 else a[j - 1]
        aR = a[n - 1] if j == n else a[j]
        Ff.append(lf_flux(qaF[j], vMt - qaF[j], aL, aR))
    gvol = [vMt - Ff[j] for j in range(n + 1)]
    rhoIn = P["pIn"] / (gasR * T0)
    rhoOut = P["pOut"] / (gasR * T0)
    agX = [max(1.0 - a[i], kAg) for i in range(n)]
    rhoX = [m[i] / (agX[i] * dx) for i in range(n)]
    rhoUp, side = [], []
    for j in range(n + 1):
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
    cvG = conv_implicit_flux(uG, uGC, n, dx) if convOn else [0.0] * n
    cvL = conv_implicit_flux(uL, uLC, n, dx) if convOn else [0.0] * n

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


def replay_residual(text, P):
    fr = parse(text)
    worstR = worstNo = worstTerm = 0.0
    for k in range(1, len(fr)):
        X = state_of(fr[k], P)
        Xo = state_of(fr[k - 1], P)
        R = residual(X, Xo, P)
        Rno = residual(X, Xo, P, conv_terms=False)
        worstR = max(worstR, max(abs(v) for v in R))
        worstNo = max(worstNo, max(abs(v) for v in Rno))
        worstTerm = max(worstTerm,
                        max(abs(r - rn) for r, rn in zip(R, Rno)))
    return worstR, worstNo, worstTerm, fr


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

    # ---- A. fine-dt replay ------------------------------------------------
    print("Part A: fine implicit convection replay (case.dict)")
    rc, out = run(CASE)
    ok("A: fine implicit arm exits 0", rc == 0,
       out.splitlines()[-1] if out else "no output")
    worstR, worstNo, worstTerm, fr = replay_residual(out, P)
    ok("A: four-row implicit residual closes with convection (max %.3e)"
       % worstR, worstR < 1e-7, f"max {worstR:.3e}")
    ok("A: the same residual fails without the convective term (max %.3e)"
       % worstNo, worstNo > 1e-4, f"max {worstNo:.3e}")
    ok("A: the convective term is non-negligible (max %.3e)" % worstTerm,
       worstTerm > 1e-4, f"max {worstTerm:.3e}")
    # explicit reference at the same dt: the key removed (no implicitPV)
    expFine = base.replace("    implicitPV true;\n", "")
    rcE, outE = run_text(expFine, "A_explicit")
    ok("A: fine explicit twin exits 0", rcE == 0,
       outE.splitlines()[-1] if outE else "no output")
    duG, duL, da = maxdiff_last(out, outE)
    ok("A: fine implicit agrees with explicit convection arm "
       "(duG %.2e duL %.2e da %.2e)" % (duG, duL, da),
       duG < 1e-3 and duL < 1e-4 and da < 5e-3,
       f"duG={duG:.3e} duL={duL:.3e} da={da:.3e}")

    # ---- B. twins / byte identity ---------------------------------------
    print("Part B: byte-identical default and twin difference")
    off = base.replace("convection true;", "convection false;")
    bare = base.replace("    convection true;\n", "")
    rcO, outO = run_text(off, "B_off")
    rcB, outB = run_text(bare, "B_bare")
    ok("B: convection false exits 0", rcO == 0, f"rc={rcO}")
    ok("B: convection false is byte-identical to the deleted key on the "
       "implicit deck", rcO == 0 and rcB == 0 and outO == outB)
    dg, dl, da = maxdiff_last(out, outO)
    ok("B: convection moves the fine implicit last frame "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-4 and dl > 1e-7 and da > 1e-8,
       f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    # ---- C. reverse flow -------------------------------------------------
    print("Part C: reverse-flow donor branch")
    rev = base.replace("uG0 2.0;", "uG0 -2.0;").replace("uL0 1.0;",
                                                        "uL0 -1.0;")
    rcR, outR = run_text(rev, "C_rev")
    ok("C: reverse implicit arm exits 0", rcR == 0,
       outR.splitlines()[-1] if outR else "no output")
    worstR, worstNo, worstTerm, frR = replay_residual(outR, P)
    ok("C: reverse four-row residual closes with convection (max %.3e)"
       % worstR, worstR < 1e-7, f"max {worstR:.3e}")
    ok("C: reverse residual fails without convection (max %.3e)" % worstNo,
       worstNo > 1e-4, f"max {worstNo:.3e}")
    revOff = rev.replace("convection true;", "convection false;")
    rcRO, outRO = run_text(revOff, "C_revoff")
    ok("C: reverse off twin exits 0", rcRO == 0, f"rc={rcRO}")
    dg, dl, da = maxdiff_last(outR, outRO)
    ok("C: reverse convection moves the last frame "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-4 and dl > 1e-7 and da > 1e-8,
       f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")
    lastR = parse(outR)[-1]["cells"]
    ok("C: reverse velocities stay negative",
       all(d["uG"] < 0 and d["uL"] < 0 for d in lastR.values()))

    # ---- D. coarse CFL-free + saddle ------------------------------------
    print("Part D: coarse CFL-free and saddle-point arms")
    coarseBase = CASE_COARSE.read_text()
    PC = params(CASE_COARSE)
    rcC, outC = run(CASE_COARSE)
    ok("D: coarse implicit convection arm exits 0", rcC == 0,
       outC.splitlines()[-1] if outC else "no output")
    realisable("D: coarse implicit convection arm", outC, PC)
    conservation("D: coarse implicit convection arm", outC, PC)
    worstR, worstNo, worstTerm, frC = replay_residual(outC, PC)
    ok("D: coarse four-row residual closes with convection (max %.3e)"
       % worstR, worstR < 1e-3 and worstR < 1e-4 * worstTerm,
       f"max {worstR:.3e} term {worstTerm:.3e}")
    ok("D: coarse residual fails without convection (max %.3e)" % worstNo,
       worstNo > 1.0, f"max {worstNo:.3e}")
    expCoarse = coarseBase.replace("    implicitPV true;\n", "")
    rcX, outX = run_text(expCoarse, "D_explicit")
    ok("D: explicit twin without implicitPV is refused by the CFL guard",
       rcX != 0 and "CFL violated" in outX,
       outX.splitlines()[-1] if outX else "no output")
    cOff = coarseBase.replace("convection true;", "convection false;")
    cBare = coarseBase.replace("    convection true;\n", "")
    rcCF, outCF = run_text(cOff, "D_coff")
    rcCB, outCB = run_text(cBare, "D_cbare")
    ok("D: coarse convection false is byte-identical to the deleted key",
       rcCF == 0 and rcCB == 0 and outCF == outCB)
    dg, dl, da = maxdiff_last(outC, outCF)
    ok("D: coarse convection moves the last frame strongly "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-1 and dl > 1e-2 and da > 1e-2,
       f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    saddleBase = CASE_SADDLE.read_text()
    PS = params(CASE_SADDLE)
    rcS, outS = run(CASE_SADDLE)
    ok("D: saddle implicit convection arm exits 0", rcS == 0,
       outS.splitlines()[-1] if outS else "no output")
    realisable("D: saddle implicit convection arm", outS, PS)
    conservation("D: saddle implicit convection arm", outS, PS)
    worstR, worstNo, worstTerm, frS = replay_residual(outS, PS)
    ok("D: saddle four-row residual closes with convection (max %.3e)"
       % worstR, worstR < 3e-3 and worstR < 1e-4 * worstTerm,
       f"max {worstR:.3e} term {worstTerm:.3e}")
    ok("D: saddle residual fails without convection (max %.3e)" % worstNo,
       worstNo > 1.0, f"max {worstNo:.3e}")

    # ---- E. loud refusals ------------------------------------------------
    print("Part E: loud refusals")
    def refuses(tag, text, needle):
        TMP.mkdir(parents=True, exist_ok=True)
        rc, out = run_text(text, "E_" + tag)
        ok("E: %s refused loudly with %r" % (tag, needle),
           rc != 0 and needle in out,
           out.splitlines()[-1] if out else "no output")

    refuses("nonConvergence",
            base.replace("    implicitPV true;\n",
                         "    implicitPV true;\n    newtonTol 1e-30;\n"
                         "    newtonMaxIter 2;\n"),
            "implicitPV Newton not converged")
    refuses("nonBoolean",
            base.replace("convection true;", "convection maybe;"),
            "sixEquation convection must be true or false")
    refuses("rowsDisabled",
            base.replace("    implicitPV true;\n    convection true;",
                         "    enable false;\n    convection true;"),
            "sixEquation convection needs the six-equation rows")
    refuses("saddleNoImplicit",
            base.replace("    implicitPV true;\n",
                         "    implicitPV false;\n    saddlePoint true;\n"),
            "sixEquation saddlePoint needs implicitPV true")
    refuses("unknownKey",
            base.replace("convection true;", "convection true;\n    bogus 1;"),
            "sixEquation declares unknown key 'bogus'")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
