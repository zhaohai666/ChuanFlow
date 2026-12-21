#!/usr/bin/env python3
"""5.545 (INTERMOM, P0-1): cross-phase momentum flux of the interphase mass
transfer (donor-velocity exchange) on both six-equation momentum arms.

usage: check_two_fluid_interphase_momentum.py <exe> <caseExplicit>
                                               <caseImplicit>

With `sixEquation { interphaseMomentum true; }` and a massTransfer{} block
the mass crossing the interface carries the donor phase's momentum:
  evaporation (Gamma > 0) moves liquid momentum into the gas at uL,
  condensation (Gamma < 0) moves gas momentum into the liquid at uG,
gas row -dt Gamma u_donor, liquid row +dt Gamma u_donor (equal and opposite,
mixture momentum untouched, only the phase split responds).
- Explicit arm (sixEquationMomentumSolve): Gamma and the donor velocity are
  taken at the old-time state and enter the 2x2 phase solve as
  bG += Gamma u_donor, bL -= Gamma u_donor.
- ImplicitPV arm (assembleImplicitPV): Gamma at the Newton iterate with its
  exact alpha/gas-mass columns and the frozen donor branch - the same
  exchange as the 5.487 massTransfer momentum key (declaring both refused).

Part A: explicit condensation deck (heavy nPentane/nHexane feed, wV = 0,
        Gamma = -m_old/tau, donor = gas): every frame's (uG, uL) is replayed
        from the previous frame's reported state with the source; the replay
        fails without the source and with the wrong donor (uL); the key-off
        and `false` twins are byte-identical and differ from the key-on arm.
Part B: implicitPV saddle deck: the full four-row residual (momentum,
        holdup, gas mass) with the source re-derived from the reported
        frames closes, fails with the source dropped or the wrong donor; the
        new key reproduces the 5.487 `massTransfer momentum true` trajectory
        frame for frame (headers aside) and differs from the exchange-off
        twin.
Part C: loud refusals: no massTransfer{}, both keys true, implicitPV with
        fractional transfer, non-boolean word, enable false, unknown key.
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
CASE_EXP = Path(sys.argv[2])
CASE_IMP = Path(sys.argv[3])
TMP = Path(tempfile.mkdtemp(prefix="chflow-intermom-"))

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


def payload(text):
    """The data lines (frames, cells, faces) without the echo headers."""
    keep = ("[chflow] t ", "[chflow] cell ", "[chflow] face ")
    return [l for l in text.splitlines() if l.startswith(keep)]


def scal(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block)
    return float(m.group(1)) if m else default


def params(path):
    s = "\n".join(l.split("//")[0] for l in Path(path).read_text().splitlines())
    pipe = re.search(r"pipe\s*\{(.*?)\}", s, re.S).group(1)
    fl = re.search(r"fluid\s*\{(.*?)\}", s, re.S).group(1)
    ini = re.search(r"initial\s*\{(.*?)\}", s, re.S).group(1)
    tm = re.search(r"time\s*\{(.*?)\}", s, re.S).group(1)
    clo = re.search(r"closure\s*\{(.*?)\}", s, re.S).group(1)
    inlet = re.search(r"inlet\s*\{(.*?)\}", s, re.S).group(1)
    outlet = re.search(r"outlet\s*\{(.*?)\}", s, re.S).group(1)
    mt = re.search(r"massTransfer\s*\{(.*?)\}", s, re.S).group(1)
    n = int(scal(pipe, "sections"))
    return {
        "dt": scal(tm, "dt"),
        "dx": scal(pipe, "length") / n,
        "n": n,
        "D": scal(pipe, "diameter"),
        "rough": scal(pipe, "roughness"),
        "gasR": scal(fl, "gasR"),
        "rhoL": scal(fl, "rhoL"),
        "muL": scal(fl, "muL"),
        "muG": scal(fl, "muG"),
        "T0": scal(ini, "temperature"),
        "pIn": scal(inlet, "p"),
        "pOut": scal(outlet, "p"),
        "aIn": scal(inlet, "alpha", 0.0),
        "drag": scal(clo, "interfacialDrag"),
        "tau": scal(mt, "relaxation"),
        "saddle": "saddlePoint true" in s,
    }


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


# ---- Part A: explicit momentum row with the transfer source -----------------
def explicit_step(prev, P, source=True, donor="auto"):
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D, rr = P["D"], P["rough"] / P["D"]
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0, drag, tau = P["gasR"], P["T0"], P["drag"], P["tau"]
    a = [prev[i]["alpha"] for i in range(n)]
    p = [prev[i]["p"] for i in range(n)]
    oldG = [prev[i]["uG"] for i in range(n)]
    oldL = [prev[i]["uL"] for i in range(n)]
    rhoG = [p[i] / (gasR * T0) for i in range(n)]
    m = [p[i] * (1.0 - a[i]) * dx / (gasR * T0) for i in range(n)]

    def wall(rho, mu, u):
        v = abs(u)
        if v == 0.0:
            return 0.0
        return churchill(rho * v * D / mu, rr) * 0.5 * rho * v * u / D

    uG, uL = [0.0] * n, [0.0] * n
    for i in range(n):
        pL = p[0] if i == 0 else 0.5 * (p[i - 1] + p[i])
        pR = p[n - 1] if i == n - 1 else 0.5 * (p[i] + p[i + 1])
        dpdx = (pR - pL) / dx
        rG = wall(rhoG[i], muG, oldG[i])
        rL = wall(rhoL, muL, oldL[i])
        ai, ag = a[i], 1.0 - a[i]
        mG = ag * rhoG[i] / dt
        mL = ai * rhoL / dt
        K = drag * abs(oldG[i] - oldL[i])
        bG = mG * oldG[i] - ag * (dpdx + rG)
        bL = mL * oldL[i] - ai * (dpdx + rL)
        if ai <= 1e-12 or ag <= 1e-12:
            if ai <= 1e-12:
                uG[i] = oldG[i] + dt * (-dpdx - rG) / rhoG[i]
                uL[i] = uG[i]
            else:
                uL[i] = oldL[i] + dt * (-dpdx - rL) / rhoL
                uG[i] = uL[i]
            continue
        if source:
            # wV = 0 for the heavy all-liquid feed: Gamma = -m_old / tau
            gamma = -m[i] / tau
            if donor == "auto":
                uD = oldL[i] if gamma > 0.0 else oldG[i]
            elif donor == "gas":
                uD = oldG[i]
            else:
                uD = oldL[i]
            bG += gamma * uD
            bL -= gamma * uD
        det = mG * mL + K * (mG + mL)
        uG[i] = ((mL + K) * bG + K * bL) / det
        uL[i] = (K * bG + (mG + K) * bL) / det
    return uG, uL


def replay_explicit(frames, P, source=True, donor="auto"):
    eu = el = 0.0
    for k in range(1, len(frames)):
        uG, uL = explicit_step(frames[k - 1]["cells"], P, source, donor)
        for i in range(P["n"]):
            c = frames[k]["cells"][i]
            eu = max(eu, abs(uG[i] - c["uG"]) / max(abs(c["uG"]), 1e-12))
            el = max(el, abs(uL[i] - c["uL"]) / max(abs(c["uL"]), 1e-12))
    return eu, el


# ---- Part B: implicitPV four-row residual with the transfer source ---------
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


def residual(X, Xold, P, source=True, continuity=True, donor="auto"):
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D, rr = P["D"], P["rough"] / P["D"]
    rhoL, muL, muG = P["rhoL"], P["muL"], P["muG"]
    gasR, T0, drag, tau = P["gasR"], P["T0"], P["drag"], P["tau"]
    uG, uL, a, m = X
    uG0, uL0, a0, m0 = Xold
    uGC, uLC, aC, mC = Xold  # Xc = Xold (frozen coefficients/donors)
    kAg, kDeg = 1e-8, 1e-12
    rhoGd = 36.666666666666664
    mFloor = 1e-12 * rhoGd
    R = [0.0] * (4 * n)
    # live pressure (saddlePoint) at the new iterate
    pS = [m[i] * gasR * T0 / (max(1.0 - a[i], kAg) * dx)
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
        Kc.append(drag * abs(slipC[i]))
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

    # transfer: wV = 0 on the heavy feed -> Gamma = -m / tau at the iterate
    for i in range(n):
        ai, ag = a[i], max(1.0 - a[i], kAg)
        mi = m[i]
        mEff = max(mi, mFloor * dx)
        gamma = -mi / tau
        if donor == "auto":
            uD = uL[i] if gamma > 0.0 else uG[i]
        elif donor == "gas":
            uD = uG[i]
        else:
            uD = uL[i]
        R[4 * i + 0] = mEff / dx * (uG[i] - uG0[i]) + dt * (
            ag * dpdx[i] + ag * cG[i] * uG[i]
            + Kc[i] * (uG[i] - uL[i]))
        R[4 * i + 1] = ai * rhoL * (uL[i] - uL0[i]) + dt * (
            ai * dpdx[i] + ai * cL[i] * uL[i]
            + Kc[i] * (uL[i] - uG[i]))
        if source:
            R[4 * i + 0] -= dt * gamma * uD
            R[4 * i + 1] += dt * gamma * uD
        R[4 * i + 2] = ai - a0[i] + dt / dx * (Ff[i + 1] - Ff[i])
        R[4 * i + 3] = mi - m0[i] + dt * (gmFace[i + 1] - gmFace[i])
        if continuity:
            R[4 * i + 2] += dt * gamma / (rhoL * dx)
            R[4 * i + 3] -= dt * gamma
    return R


def replay_implicit(frames, P, source=True, continuity=True, donor="auto"):
    worst = 0.0
    for k in range(1, len(frames)):
        X = state_of(frames[k], P)
        Xo = state_of(frames[k - 1], P)
        R = residual(X, Xo, P, source, continuity, donor)
        worst = max(worst, max(abs(v) for v in R))
    return worst


def maxdiff_last(outa, outb):
    fa, fb = parse(outa)[-1], parse(outb)[-1]
    n = len(fa["cells"])
    return tuple(max(abs(fa["cells"][i][k] - fb["cells"][i][k])
                     for i in range(n))
                 for k in ("uG", "uL", "alpha"))


def main():
    # ---- Part A: explicit arm ---------------------------------------------
    print("Part A: explicit six-equation momentum arm")
    exp = CASE_EXP.read_text()
    P = params(CASE_EXP)
    rc, out = run(CASE_EXP)
    ok("A: explicit interphaseMomentum deck exits 0", rc == 0,
       out.splitlines()[-1] if out else "no output")
    ok("A: header echoes interphaseMomentum true",
       "twoFluid sixEquation interphaseMomentum: true" in out)
    fr = parse(out)
    ok("A: the deck reports the heavy all-liquid flash (comp 0)",
       all(d.get("comp") == 0.0 for f in fr
           for d in f["cells"].values()))
    eu, el = replay_explicit(fr, P, source=True, donor="auto")
    ok("A: explicit (uG, uL) replay closes with the exchange "
       "(uG %.2e uL %.2e)" % (eu, el),
       eu < 1e-6 and el < 1e-6, f"uG={eu:.3e} uL={el:.3e}")
    nu, nl = replay_explicit(fr, P, source=False)
    ok("A: the same replay fails without the source (uG %.2e uL %.2e)"
       % (nu, nl), max(nu, nl) > 1e-5, f"uG={nu:.3e} uL={nl:.3e}")
    wu, wl = replay_explicit(fr, P, source=True, donor="liquid")
    ok("A: forcing the wrong donor (evaporation branch uL) fails "
       "(uG %.2e uL %.2e)" % (wu, wl), max(wu, wl) > 1e-5,
       f"uG={wu:.3e} uL={wl:.3e}")
    # key off / false byte identity
    off = exp.replace("interphaseMomentum true; ", "")
    falseDeck = exp.replace("interphaseMomentum true;",
                            "interphaseMomentum false;")
    rcO, outO = run_text(off, "A_off")
    rcF, outF = run_text(falseDeck, "A_false")
    ok("A: key-off twin exits 0", rcO == 0, f"rc={rcO}")
    ok("A: interphaseMomentum false is byte-identical to the deleted key",
       rcO == 0 and rcF == 0 and outO == outF)
    ok("A: the exchange changes the explicit trajectory", outO != out)
    dg, dl, da = maxdiff_last(out, outO)
    ok("A: the exchange moves the last explicit frame "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-7 and dl > 1e-7, f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    # ---- Part B: implicitPV arm ------------------------------------------
    print("Part B: implicitPV block-Newton arm")
    imp = CASE_IMP.read_text()
    PI = params(CASE_IMP)
    rcI, outI = run(CASE_IMP)
    ok("B: implicit interphaseMomentum deck exits 0", rcI == 0,
       outI.splitlines()[-1] if outI else "no output")
    ok("B: header echoes interphaseMomentum true",
       "twoFluid sixEquation interphaseMomentum: true" in outI)
    frI = parse(outI)
    ok("B: the deck reports the heavy all-liquid flash (comp 0)",
       all(d.get("comp") == 0.0 for f in frI
           for d in f["cells"].values()))
    worst = replay_implicit(frI, PI, source=True, continuity=True)
    # the reported pressure carries ~1e-4 Pa of print roundoff; through the
    # dpdx stencil dt*ag*dp/dx that is the ~1e-6 floor of the replay
    ok("B: implicit four-row residual closes with the source at the report "
       "roundoff (max %.3e)" % worst, worst < 1e-5, f"max {worst:.3e}")
    worst_ns = replay_implicit(frI, PI, source=False, continuity=True)
    ok("B: dropping the momentum source breaks R1/R2 (max %.3e)" % worst_ns,
       worst_ns > 1e-4, f"max {worst_ns:.3e}")
    worst_nc = replay_implicit(frI, PI, source=True, continuity=False)
    ok("B: dropping the continuity source breaks R3/R4 (max %.3e)"
       % worst_nc, worst_nc > 1e-4, f"max {worst_nc:.3e}")
    worst_wd = replay_implicit(frI, PI, source=True, continuity=True,
                               donor="liquid")
    ok("B: forcing the wrong donor (uL) breaks R1/R2 (max %.3e)" % worst_wd,
       worst_wd > 1e-4, f"max {worst_wd:.3e}")
    # trajectory identity with the 5.487 massTransfer momentum key
    oldKey = imp.replace(
        "massTransfer { relaxation 200.0; implicit true; }",
        "massTransfer { relaxation 200.0; implicit true; momentum true; }"
    ).replace("    interphaseMomentum true;\n", "")
    rcK, outK = run_text(oldKey, "B_oldkey")
    ok("B: 5.487 massTransfer momentum twin exits 0", rcK == 0, f"rc={rcK}")
    ok("B: new key reproduces the 5.487 momentum-true trajectory frame for "
       "frame (headers aside)", rcK == 0 and payload(outK) == payload(outI))
    # exchange-off twin
    offI = imp.replace("    interphaseMomentum true;\n", "")
    rcN, outN = run_text(offI, "B_off")
    ok("B: implicit exchange-off twin exits 0", rcN == 0, f"rc={rcN}")
    ok("B: the exchange changes the implicit trajectory", outN != outI)
    dg, dl, da = maxdiff_last(outI, outN)
    ok("B: the exchange moves the last implicit frame "
       "(duG %.2e duL %.2e da %.2e)" % (dg, dl, da),
       dg > 1e-7 and dl > 1e-7 and da > 1e-8,
       f"duG={dg:.3e} duL={dl:.3e} da={da:.3e}")

    # ---- Part C: loud refusals -------------------------------------------
    print("Part C: loud refusals")

    def refuses(tag, text, needle):
        rcR, outR = run_text(text, tag)
        ok("C: %s refused loudly with %r" % (tag, needle),
           rcR != 0 and needle in outR,
           outR.splitlines()[-1] if outR else "no output")

    refuses("noMassTransfer", exp.replace(
            "massTransfer { relaxation 200.0; }\n", ""),
            "sixEquation interphaseMomentum needs a massTransfer{} block")
    both = imp.replace(
        "massTransfer { relaxation 200.0; implicit true; }",
        "massTransfer { relaxation 200.0; implicit true; momentum true; }")
    refuses("bothKeys", both,
            "both true select the same donor-momentum exchange")
    refuses("implicitNeedsImplicitTransfer", imp.replace(
            "massTransfer { relaxation 200.0; implicit true; }",
            "massTransfer { relaxation 200.0; }"),
            "interphaseMomentum with implicitPV needs massTransfer"
            " implicit true")
    refuses("nonBoolean", exp.replace(
            "interphaseMomentum true;", "interphaseMomentum maybe;"),
            "sixEquation interphaseMomentum must be true or false")
    refuses("rowsDisabled", exp.replace(
            "sixEquation { enable true;",
            "sixEquation { enable false;"),
            "sixEquation interphaseMomentum needs the six-equation rows")
    refuses("unknownKey", exp.replace(
            "interphaseMomentum true;", "interphaseMomentum true; bogus 1;"),
            "sixEquation declares unknown key 'bogus' (enable, writeBack,"
            " uG0, uL0, implicitPV, newtonTol, newtonMaxIter, saddlePoint,"
            " liveClosures, convection, limiter, interphaseMomentum,"
            " fullyCoupled)")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
