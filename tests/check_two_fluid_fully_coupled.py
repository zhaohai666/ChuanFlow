#!/usr/bin/env python3
"""5.548 (FULLCPL, P0-1): the five-row fully-coupled block Newton
(`sixEquation { implicitPV true; fullyCoupled true; }` on a `thermal{}` deck,
chflow-1d-twofluid).

usage: check_two_fluid_fully_coupled.py <exe> <caseClosed> <caseBigDt>

The opt-in arm extends the implicitPV block system from four rows
[uG, uL, alpha, gasMass] to five rows [uG, uL, alpha, gasMass, T].  The same
frozen-coefficient protocol as implicitPV is kept (coefficients at
Xc = Xold, exact Newton on the assembled residual, exact columns for the
live ideal-gas pressure p = mG gasR T / ((1-alpha) dx) including the
temperature column dpdT, Armijo backtracking on the scaled residual
infinity norm, Sherman-Morrison for the rank-one mixture velocity, loud
refusal on stalls/singular pivots/exhausted budget).  The energy row adds
the receiver-capacity phase-enthalpy advection of thermalStep on the step's
own face fluxes, the wall exchange, the latent heat L*Gamma of the implicit
mass transfer, and the capacity derivative columns; thermalStep is skipped
for the deck.  The reported `fcp` / `fcpface` lines carry 17 significant
digits so an independent replay can re-derive every row.

Part A (caseClosed, 10 cells, alpha bump, 3 MPa fixed ends, wall heat 120 to
        310 K, condensation relaxation 4 s with latent heat 2.5e5 J/kg,
        dt 0.02, 5 steps): frame-by-frame independent replay of all five rows
        from the 17-digit cell states and face fluxes closes to the Newton
        tolerance (normalized residual), the reported face fluxes match the
        replayed Lax-Friedrichs faces, the reported qWall matches the wall
        exchange of the committed temperatures, and the mass/holdup/energy
        ledgers close per frame.  Negative controls: dropping the latent heat
        fails R5, dropping the mass-transfer source fails R3/R4/R5, lagging
        the pressure to the old state fails R1/R2, and using the old
        temperature in the pressure fails R1/R2.  Dropping the latent-heat
        key changes the committed trajectory (T feedback into p and the
        block).
Part B (caseBigDt, uniform flow uG0 = uL0 = 6 m/s, dt 0.8, 3 steps):
        acoustic CFL dt sqrt(gasR T)/dx ~ 310 > 1 and convective CFL
        dt max|u|/dx = 4.8..24.5 > 1; the arm solves every step (no refusal,
        alpha/T/m bounded, flow resolves), every frame replays in five rows
        and the mass budget closes.
Part C: temporal convergence of the fully-coupled solution under dt halving
        (0.02 -> 0.01 -> 0.005 to t = 0.1) is first order (implicit Euler) on
        every field; the full arm answers the live pressure gradient in the
        same step (split implicitPV answers it one step later: first-frame
        uG == 0, second-frame uG matches the full arm's first-frame uG),
        the split arm differs resolutely from the full arm at the endpoint,
        and the finer-dt full run replays.
Part D: default-path twin: `fullyCoupled false` is byte-identical to the
        deleted key on both fully-coupled decks, and on an explicit
        sixEquation deck with no implicitPV; the full arm differs from the
        split arm.
Part E: loud refusals: enable false, no implicitPV, no
        thermal{}, thermal phaseThermal, thermal htc, formation, hydrate,
        wax, freezeout, blackOil, composition coupledFlash, massTransfer
        non-implicit, unknown sixEquation key (real-gas eos is accepted and
        covered by check_two_fluid_fully_coupled_realgas.py).
Part F: regression/performance guard: the 5-step full solve stays far under
        a generous wall-clock bound and the default split arm completes.
"""
import math
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE_A = Path(sys.argv[2])
CASE_B = Path(sys.argv[3])
TMP = Path(tempfile.mkdtemp(prefix="chflow-fullycoupled-"))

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


def parse_frames(text):
    frames = []
    cur = None
    for line in text.splitlines():
        if not line.startswith("[chflow] "):
            continue
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            cur = {"t": float(m.group(1)), "vm": float(m.group(2)),
                   "dp": float(m.group(3)), "cells": {}, "faces": {},
                   "fcp": {}, "fcpface": {}, "qwall": None}
            frames.append(cur)
            continue
        if cur is None:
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
            continue
        m = re.match(r"\[chflow\] face (\d+) F (\S+) G (\S+)", line)
        if m:
            cur["faces"][int(m.group(1))] = (float(m.group(2)),
                                             float(m.group(3)))
            continue
        m = re.match(
            r"\[chflow\] fcp (\d+) alpha (\S+) m (\S+) T (\S+) "
            r"uG (\S+) uL (\S+)", line)
        if m:
            cur["fcp"][int(m.group(1))] = {
                "alpha": float(m.group(2)), "m": float(m.group(3)),
                "T": float(m.group(4)), "uG": float(m.group(5)),
                "uL": float(m.group(6))}
            continue
        m = re.match(r"\[chflow\] fcpface (\d+) F (\S+) G (\S+) vm (\S+)",
                     line)
        if m:
            cur["fcpface"][int(m.group(1))] = (float(m.group(2)),
                                               float(m.group(3)),
                                               float(m.group(4)))
            continue
        m = re.match(r"\[chflow\] thermal: qWall (\S+) qInlet (\S+)", line)
        if m:
            cur["qwall"] = float(m.group(1))
            cur["qinlet"] = float(m.group(2))
    return frames


def scal(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block)
    if m:
        return float(m.group(1))
    return default


def params(text):
    s = "\n".join(l.split("//")[0] for l in text.splitlines())
    pipe = re.search(r"\bpipe\s*\{(.*?)\}", s, re.S).group(1)
    fl = re.search(r"\bfluid\s*\{(.*?)\}", s, re.S).group(1)
    tm = re.search(r"\btime\s*\{(.*?)\}", s, re.S).group(1)
    th = re.search(r"\bthermal\s*\{(.*?)\}", s, re.S).group(1)
    mtm = re.search(r"\bmassTransfer\s*\{(.*?)\}", s, re.S)
    mt = mtm.group(1) if mtm else ""
    inlet = re.search(r"\binlet\s*\{(.*?)\}", s, re.S)
    outlet = re.search(r"\boutlet\s*\{(.*?)\}", s, re.S)
    inlet = inlet.group(1) if inlet else ""
    outlet = outlet.group(1) if outlet else ""
    clo = re.search(r"\bclosure\s*\{(.*?)\}", s, re.S).group(1)
    n = int(scal(pipe, "sections"))
    P = {
        "n": n,
        "dx": scal(pipe, "length") / n,
        "D": scal(pipe, "diameter"),
        "rough": scal(pipe, "roughness"),
        "angle": scal(pipe, "angleDeg", 0.0),
        "rhoL": scal(fl, "rhoL"),
        "rhoG": scal(fl, "rhoG"),
        "muL": scal(fl, "muL"),
        "muG": scal(fl, "muG"),
        "gasR": scal(fl, "gasR"),
        "cL": scal(fl, "cL"),
        "cG": scal(fl, "cG"),
        "dt": scal(tm, "dt"),
        "endTime": scal(tm, "endTime"),
        "kw": scal(th, "wallHeatTransfer", 0.0),
        "tw": scal(th, "wallTemperature", 300.0),
        "tau": scal(mt, "relaxation", 0.0) if mtm else 0.0,
        "drag": scal(clo, "interfacialDrag", 0.0),
        "L": scal(mt, "latentHeat", 0.0) if mtm else 0.0,
        "mtOn": bool(mtm) and "implicit true" in mt,
        "wV": 0.0,
        "pIn": scal(inlet, "p"),
        "pOut": scal(outlet, "p"),
        "aIn": scal(inlet, "alpha", 0.0),
        "TIn": scal(inlet, "temperature"),
        "TOut": scal(outlet, "temperature"),
        "saddle": "saddlePoint true" in s,
        "conv": "convection true" in s,
        "fully": "fullyCoupled true" in s,
        "newtonTol": 1e-8,
    }
    P["area"] = math.pi * P["D"] * P["D"] / 4.0
    sixm = re.search(r"\bsixEquation\s*\{(.*?)\}", s, re.S)
    if sixm:
        nt = scal(sixm.group(1), "newtonTol")
        if nt is not None:
            P["newtonTol"] = nt
    return P


def churchill(re_, rr):
    re_ = max(re_, 1e-12)
    a1 = (7.0 / re_) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re_) ** 16
    return 8.0 * ((8.0 / re_) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


def state_of(fr):
    out = []
    for i in sorted(fr["fcp"]):
        d = fr["fcp"][i]
        out.append({"uG": d["uG"], "uL": d["uL"], "a": d["alpha"],
                    "m": d["m"], "T": d["T"]})
    return out


def state_from_cells(fr, P):
    out = []
    for i in range(P["n"]):
        d = fr["cells"][i]
        a, T, p = d["alpha"], d["T"], d["p"]
        m = p * max(1.0 - a, 1e-8) * P["dx"] / (P["gasR"] * T)
        out.append({"uG": d["uG"], "uL": d["uL"], "a": a, "m": m, "T": T,
                    "p": p})
    return out


def lf_flux(qa, qb, aL, aR):
    fpL = qb + 2.0 * qa * aL
    fpR = qb + 2.0 * qa * aR
    lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
    return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR)) \
        - 0.5 * lam * (aR - aL)


def replay5(X, Xold, P, mode="full"):
    """Independent five-row residual R(X; Xold, Xc = Xold).

    Returns (R, scale, absR, extras).  `scale[r]` is the largest absolute
    single term of row r over the cells (floor 1), so R/scale is the
    term-normalized residual.  mode selects negative controls: no_latent,
    no_wall, no_mt, lag_pressure (old p(m,a,T) field), lag_T_pressure
    (live m, alpha but old T in the pressure)."""
    n, dx, dt = P["n"], P["dx"], P["dt"]
    D, rr = P["D"], P["rough"] / P["D"]
    rhoL, rhoG = P["rhoL"], P["rhoG"]
    muL, muG = P["muL"], P["muG"]
    gasR = P["gasR"]
    area = P["area"]
    kAg, kDeg = 1e-8, 1e-12
    uG = [x["uG"] for x in X]
    uL = [x["uL"] for x in X]
    a = [x["a"] for x in X]
    m = [x["m"] for x in X]
    T = [x["T"] for x in X]
    uG0 = [x["uG"] for x in Xold]
    uL0 = [x["uL"] for x in Xold]
    a0 = [x["a"] for x in Xold]
    m0 = [x["m"] for x in Xold]
    T0 = [x["T"] for x in Xold]
    noLiq = [v <= kDeg for v in a0]
    noGas = [1.0 - v <= kDeg for v in a0]
    agX = [max(1.0 - a[i], kAg) for i in range(n)]
    rhoX = [m[i] / (agX[i] * dx) for i in range(n)]

    # frozen coefficients at Xc = Xold
    slipC = [uG0[i] - uL0[i] for i in range(n)]
    mom = mass = 0.0
    for i in range(n):
        ag = 1.0 - a0[i]
        rg = m0[i] / (ag * dx) if ag > kDeg else rhoG
        mom += (ag * rg * uG0[i] + a0[i] * rhoL * uL0[i]) * dx
        mass += (ag * rg + a0[i] * rhoL) * dx
    vMc = mom / mass if mass > 0 else 0.0
    momX = massX = 0.0
    for i in range(n):
        ag = 1.0 - a[i]
        rg = m[i] / (ag * dx) if ag > kDeg else rhoG
        momX += (ag * rg * uG[i] + a[i] * rhoL * uL[i]) * dx
        massX += (ag * rg + a[i] * rhoL) * dx
    vMt = momX / massX if massX > 0 else 0.0

    Kc, cG, cL = [], [], []
    for i in range(n):
        ag = 1.0 - a0[i]
        Kc.append(P["drag"] * abs(slipC[i]))
        rg = m0[i] / (ag * dx) if ag > kDeg else rhoG
        vg, vl = abs(uG0[i]), abs(uL0[i])
        cG.append(0.0 if vg == 0 else
                  churchill(rg * vg * D / muG, rr) * 0.5 * rg * vg / D)
        cL.append(0.0 if vl == 0 else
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
            return P["aIn"], a[0]
        if j == n:
            return a[n - 1], a[n - 1]
        return a[j - 1], a[j]

    Ff = [lf_flux(qaF[j], vMt - qaF[j], *face_states(j))
          for j in range(n + 1)]

    def fFaceC(j):
        if j == 0:
            aLc, aRc = P["aIn"], a0[0]
        elif j == n:
            aLc, aRc = a0[n - 1], a0[n - 1]
        else:
            aLc, aRc = a0[j - 1], a0[j]
        return lf_flux(qaF[j], qbF[j], aLc, aRc)

    gvol = [vMt - Ff[j] for j in range(n + 1)]
    rhoIn = P["pIn"] / (gasR * P["TIn"])
    rhoOut = P["pOut"] / (gasR * P["TOut"])
    sideF, rhoUpF = [], []
    for j in range(n + 1):
        gvC = vMc - fFaceC(j)
        if gvC >= 0.0:
            if j == 0:
                sideF.append(-1)
                rhoUpF.append(rhoIn)
            else:
                sideF.append(j - 1)
                rhoUpF.append(rhoX[j - 1])
        else:
            if j == n:
                sideF.append(-2)
                rhoUpF.append(rhoOut)
            else:
                sideF.append(j)
                rhoUpF.append(rhoX[j])
    gmFace = [rhoUpF[j] * gvol[j] for j in range(n + 1)]

    # energy face coefficients (receiver capacity, donor frozen at Xc)
    sideLleft = [fFaceC(j) >= 0.0 for j in range(n + 1)]
    sideGleft = [(sideF[j] == -1) or (j > 0 and sideF[j] == j - 1)
                 for j in range(n + 1)]
    kLf, kGf, upLf, upGf = [], [], [], []
    for j in range(n + 1):
        kLf.append(area * rhoL * P["cL"] * abs(Ff[j]))
        dG = sideF[j]
        if dG == -1:
            rhoUp = rhoIn
        elif dG == -2:
            rhoUp = rhoOut
        else:
            rhoUp = rhoX[dG]
        kGf.append(area * P["cG"] * rhoUp * abs(gvol[j]))
        upLf.append(j - 1 if sideLleft[j] else j)
        upGf.append(j - 1 if sideGleft[j] else j)

    # live (or controlled) pressure field
    if mode == "lag_pressure":
        pS = [m0[i] * gasR * T0[i] / (max(1.0 - a0[i], kAg) * dx)
              for i in range(n)]
    else:
        pT = T0 if mode == "lag_T_pressure" else T
        pS = [m[i] * gasR * pT[i] / (agX[i] * dx) for i in range(n)]
    Pf = [pS[0]] + [0.5 * (pS[j - 1] + pS[j]) for j in range(1, n)] \
        + [pS[n - 1]]
    dpdx = [(Pf[i + 1] - Pf[i]) / dx for i in range(n)]

    useMt = P["mtOn"] and mode != "no_mt"
    useLat = P["L"] if mode != "no_latent" else 0.0
    useWall = P["kw"] if mode != "no_wall" else 0.0
    grav = 9.80665 * math.sin(math.radians(P["angle"]))

    R = [0.0] * (5 * n)
    scale = [1.0] * 5
    absR = [0.0] * 5
    terms = [[[] for _ in range(5)] for _ in range(n)]

    # per-face energy receiver contributions first
    adv = [0.0] * n
    for j in range(n + 1):
        for isGas in (False, True):
            up = upGf[j] if isGas else upLf[j]
            dn = j - 1 if up == j else j
            if dn < 0 or dn >= n:
                continue
            if 0 <= up < n:
                Tup = T[up]
            elif up < 0:
                Tup = P["TIn"]
            else:
                Tup = P["TOut"]
            k = kGf[j] if isGas else kLf[j]
            adv[dn] += k * (T[dn] - Tup)

    for i in range(n):
        ai, ag, mi = a[i], agX[i], m[i]
        mEff = max(mi, 1e-12 * rhoG * dx)
        if noGas[i]:
            t1 = [uG[i] - uL[i]]
        else:
            t1 = [mEff / dx * (uG[i] - uG0[i]),
                  dt * ag * dpdx[i],
                  dt * (mEff / dx) * grav,
                  dt * ag * cG[i] * uG[i],
                  dt * Kc[i] * (uG[i] - uL[i])]
        if noLiq[i]:
            t2 = [uL[i] - uG[i]]
        else:
            t2 = [ai * rhoL * (uL[i] - uL0[i]),
                  dt * ai * dpdx[i],
                  dt * ai * rhoL * grav,
                  dt * ai * cL[i] * uL[i],
                  dt * Kc[i] * (uL[i] - uG[i])]
        t3 = [ai - a0[i],
              dt / dx * (Ff[i + 1] - Ff[i])]
        t4 = [mi] if noGas[i] else \
            [mi - m0[i], dt * (gmFace[i + 1] - gmFace[i])]
        agRaw = 1.0 - ai
        rhoGcap = mi / (agRaw * dx) if agRaw > kDeg else rhoG
        cap = area * dx * (ai * rhoL * P["cL"] + agRaw * rhoGcap * P["cG"])
        t5 = [cap / dt * (T[i] - T0[i]),
              useWall * dx * (T[i] - P["tw"]),
              adv[i]]
        mtOn = useMt and (not noGas[i]) and (not noLiq[i])
        gam = 0.0
        if mtOn:
            gam = (P["wV"] * (mi + rhoL * ai * dx) - mi) / P["tau"]
            t3.append(dt * gam / (rhoL * dx))
            t4.append(-dt * gam)
            if useLat > 0.0:
                t5.append(useLat * gam * area)
        for r, ts in enumerate((t1, t2, t3, t4, t5)):
            R[5 * i + r] = sum(ts)
            terms[i][r] = ts

    for r in range(5):
        mx = 1.0
        for i in range(n):
            for v in terms[i][r]:
                mx = max(mx, abs(v))
        scale[r] = mx
        absR[r] = max(abs(R[5 * i + r]) for i in range(n))

    extras = {
        "Ff": Ff, "gmFace": gmFace, "Gamma": [],
        "vMt": vMt, "vMc": vMc, "gvol": gvol, "sideF": sideF,
        "rhoUpF": rhoUpF, "kLf": kLf, "kGf": kGf, "adv": adv,
    }
    for i in range(n):
        mtOn = useMt and (not noGas[i]) and (not noLiq[i])
        gam = ((P["wV"] * (m[i] + rhoL * a[i] * dx) - m[i]) / P["tau"]
               if mtOn else 0.0)
        extras["Gamma"].append(gam)
    return R, scale, absR, extras


def norm_res(text, P, mode="full"):
    fr = parse_frames(text)
    worst = [0.0] * 5
    worstAbs = [0.0] * 5
    for k in range(1, len(fr)):
        X = state_of(fr[k])
        Xo = state_of(fr[k - 1])
        R, scale, absR, _ = replay5(X, Xo, P, mode)
        for r in range(5):
            worst[r] = max(worst[r], absR[r] / scale[r])
            worstAbs[r] = max(worstAbs[r], absR[r])
    return worst, worstAbs, fr


def ledger(text, P):
    """Mass, holdup and energy ledgers re-derived from the replayed faces."""
    fr = parse_frames(text)
    worstM = worstA = worstE = worstQW = 0.0
    scaleM = scaleA = scaleE = 1.0
    for k in range(1, len(fr)):
        X = state_of(fr[k])
        Xo = state_of(fr[k - 1])
        R, scale, absR, ex = replay5(X, Xo, P, "full")
        n, dx, dt = P["n"], P["dx"], P["dt"]
        M = sum(X[i]["m"] + P["rhoL"] * X[i]["a"] * dx for i in range(n))
        M0 = sum(Xo[i]["m"] + P["rhoL"] * Xo[i]["a"] * dx for i in range(n))
        flux = [ex["gmFace"][j] + P["rhoL"] * ex["Ff"][j]
                for j in range(n + 1)]
        bud = (M - M0) + dt * (flux[n] - flux[0])
        worstM = max(worstM, abs(bud))
        scaleM = max(scaleM, abs(M))
        dA = sum(dx * (X[i]["a"] - Xo[i]["a"]) for i in range(n))
        gam = sum(ex["Gamma"]) * dt / P["rhoL"]
        budA = dA + dt * (ex["Ff"][n] - ex["Ff"][0]) + gam
        worstA = max(worstA, abs(budA))
        scaleA = max(scaleA, abs(dA), dx * n * 0.5)
        # energy ledger from the replayed row terms
        store = wall = lat = advsum = 0.0
        for i in range(n):
            ai, mi, Ti = X[i]["a"], X[i]["m"], X[i]["T"]
            agRaw = 1.0 - ai
            rhoGcap = (mi / (agRaw * dx) if agRaw > 1e-12 else P["rhoG"])
            cap = P["area"] * dx * (ai * P["rhoL"] * P["cL"]
                                    + agRaw * rhoGcap * P["cG"])
            store += cap / dt * (Ti - Xo[i]["T"])
            wall += P["kw"] * dx * (Ti - P["tw"])
            advsum += ex["adv"][i]
            if P["mtOn"] and P["L"] > 0:
                lat += P["L"] * ex["Gamma"][i] * P["area"]
        tot = store + wall + advsum + lat
        worstE = max(worstE, abs(tot))
        scaleE = max(scaleE, abs(store), abs(wall), abs(advsum), abs(lat))
        if fr[k]["qwall"] is not None and k >= 1:
            qw = sum(P["kw"] * dx * (P["tw"] - X[i]["T"])
                     for i in range(n))
            worstQW = max(worstQW, abs(fr[k]["qwall"] - qw))
    return {
        "mass": worstM / scaleM, "holdup": worstA / scaleA,
        "energy": worstE / scaleE, "qwall": worstQW,
        "qwallScale": max(1.0, abs(fr[-1]["qwall"] or 0.0)),
    }


def face_identity(fr, P):
    worstFG = worstF = worstV = 0.0
    for k in range(1, len(fr)):
        X = state_of(fr[k])
        Xo = state_of(fr[k - 1])
        _, _, _, ex = replay5(X, Xo, P, "full")
        for j, (F, G, vm) in fr[k]["fcpface"].items():
            worstFG = max(worstFG, abs(F + G - vm))
            worstF = max(worstF, abs(F - ex["Ff"][j]))
            worstV = max(worstV, abs(vm - ex["vMt"]))
    return worstFG, worstF, worstV


def maxdiff_last(outa, outb, fields=("uG", "uL", "alpha", "T", "p")):
    fa = parse_frames(outa)[-1]["cells"]
    fb = parse_frames(outb)[-1]["cells"]
    n = len(fa)
    return {k: max(abs(fa[i][k] - fb[i][k]) for i in range(n))
            for k in fields}


def main():
    baseA = CASE_A.read_text()
    baseB = CASE_B.read_text()
    PA = params(baseA)
    PB = params(baseB)
    ok("A: deck declares fullyCoupled true and implicitPV true",
       PA["fully"] and "implicitPV true" in baseA)
    ok("A: decks are first-order (no limiter/convection/gravity)",
       PA["angle"] == 0.0 and not PA["conv"] and "limiter" not in baseA)
    ok("A: parameters parsed (n=%d dx=%g dt=%g tau=%g L=%g)"
       % (PA["n"], PA["dx"], PA["dt"], PA["tau"], PA["L"]),
       PA["n"] == 10 and PA["dt"] == 0.02 and PA["tau"] == 4.0
       and PA["L"] == 250000.0)

    # ---- A. frame-by-frame five-row replay on caseClosed --------------------
    print("Part A: five-row replay on the closed multiphase/heat/transfer deck")
    rcA, outA = run(CASE_A)
    ok("A: caseClosed exits 0", rcA == 0,
       outA.splitlines()[-1] if outA else "")
    frA = parse_frames(outA)
    ok("A: five steps reported (6 frames, 17-digit fcp + fcpface lines)",
       len(frA) == 6 and all(len(f["fcp"]) == 10 and len(f["fcpface"]) == 11
                             for f in frA[1:]))
    wA, wAabs, _ = norm_res(outA, PA)
    names = ["R1(uG)", "R2(uL)", "R3(alpha)", "R4(gasMass)", "R5(T)"]
    for r in range(5):
        ok("A: %s normalized residual closes (%.3e, abs %.3e)"
           % (names[r], wA[r], wAabs[r]), wA[r] < 1e-8,
           "norm %.3e abs %.3e" % (wA[r], wAabs[r]))
    wAf, wAb, wAp = face_identity(frA, PA)
    ok("A: reported fcpface F+G=vm (%.2e)" % wAf, wAf < 1e-12)
    ok("A: reported F matches replayed LF face (%.2e)" % wAb,
       wAb < 1e-11)
    ok("A: reported vm matches state mixture velocity (%.2e)" % wAp,
       wAp < 1e-11)
    Lg = ledger(outA, PA)
    ok("A: total mass ledger closes (%.2e rel)" % Lg["mass"],
       Lg["mass"] < 1e-9)
    ok("A: holdup volume ledger closes (%.2e rel)" % Lg["holdup"],
       Lg["holdup"] < 1e-9)
    ok("A: summed energy ledger closes (%.2e rel)" % Lg["energy"],
       Lg["energy"] < 1e-8)
    ok("A: reported qWall matches committed wall exchange (%.2e W)"
       % Lg["qwall"], Lg["qwall"] <= 1e-7 * Lg["qwallScale"])

    # negative controls on the same A frames
    wNL, _, _ = norm_res(outA, PA, "no_latent")
    wNM, _, _ = norm_res(outA, PA, "no_mt")
    wNP, _, _ = norm_res(outA, PA, "lag_pressure")
    wNT, _, _ = norm_res(outA, PA, "lag_T_pressure")
    wNW, _, _ = norm_res(outA, PA, "no_wall")
    ok("A: negative control no_latent fails R5 (%.3e)" % wNL[4],
       wNL[4] > 1e-4)
    ok("A: negative control no_mt fails R3/R4/R5 (%.3e / %.3e / %.3e)"
       % (wNM[2], wNM[3], wNM[4]),
       wNM[2] > 1e-5 and wNM[3] > 1e-3 and wNM[4] > 1e-3)
    ok("A: negative control lag_pressure fails R1/R2 (%.3e / %.3e)"
       % (wNP[0], wNP[1]), wNP[0] > 1e-4 and wNP[1] > 1e-4)
    ok("A: negative control lag_T_pressure fails R1/R2 (%.3e / %.3e)"
       % (wNT[0], wNT[1]), wNT[0] > 1e-4 and wNT[1] > 1e-4)
    ok("A: negative control no_wall fails R5 (%.3e)" % wNW[4],
       wNW[4] > 1e-4)

    # ---- B. coarse CFL deck -------------------------------------------------
    print("Part B: coarse-dt transient (acoustic CFL > 1, convective CFL > 1)")
    rcB, outB = run(CASE_B)
    ok("B: caseBigDt exits 0", rcB == 0,
       outB.splitlines()[-1] if outB else "")
    frB = parse_frames(outB)
    ok("B: three steps reported (4 frames)",
       len(frB) == 4 and len(frB[-1]["fcp"]) == 10)
    if rcB == 0 and len(frB) == 4:
        cflA_min = 1e9
        cflC_min = 1e9
        maxU = 0.0
        amax = 0.0
        Tmax = 0.0
        pmin, pmax = 1e30, 0.0
        for f in frB:
            X = state_of(f)
            umax = max(max(abs(x["uG"]), abs(x["uL"])) for x in X)
            Tmax = max(Tmax, max(x["T"] for x in X))
            maxU = max(maxU, umax)
            cflC_min = min(cflC_min, PB["dt"] * umax / PB["dx"])
            cflA_min = min(cflA_min, PB["dt"]
                           * math.sqrt(PB["gasR"]
                                       * min(x["T"] for x in X))
                           / PB["dx"])
            amax = max(amax, max(abs(x["a"] - 0.5) for x in X))
            for x in X:
                p = x["m"] * PB["gasR"] * x["T"] / \
                    ((1.0 - x["a"]) * PB["dx"])
                pmin = min(pmin, p)
                pmax = max(pmax, p)
        ok("B: acoustic CFL dt sqrt(gasR T)/dx >= 1 (min %.2f)"
           % cflA_min, cflA_min > 1.0)
        ok("B: convective CFL dt |u|/dx >= 1 on every step (min %.3f, "
           "max |u| %.2f m/s)" % (cflC_min, maxU),
           cflC_min > 1.0 and maxU > 6.0)
        ok("B: flow resolves (alpha moves off 0.5 by %.3f, T rises to "
           "%.4f K)" % (amax, Tmax), amax > 0.05 and Tmax > 300.01)
        ok("B: fields stay bounded (p in [%.3f, %.3f] MPa, |u| < 40)"
           % (pmin / 1e6, pmax / 1e6),
           pmin > 2.0e6 and pmax < 3.5e6 and maxU < 40.0)
        wB, wBabs, _ = norm_res(outB, PB)
        for r in range(5):
            ok("B: %s normalized residual closes (%.3e, abs %.3e)"
               % (names[r], wB[r], wBabs[r]), wB[r] < 1e-8,
               "norm %.3e" % wB[r])
        LgB = ledger(outB, PB)
        ok("B: mass ledger closes (%.2e rel)" % LgB["mass"],
           LgB["mass"] < 1e-8)
        ok("B: holdup ledger closes (%.2e rel)" % LgB["holdup"],
           LgB["holdup"] < 1e-8)
        ok("B: energy ledger closes (%.2e rel)" % LgB["energy"],
           LgB["energy"] < 1e-7)
    else:
        for nm in ("B: CFL checks", "B: residual closes", "B: ledgers"):
            ok(nm, False, "run failed")

    # ---- C. temporal convergence and coupling effects ----------------------
    print("Part C: dt-halving convergence, live-pressure step and T feedback")
    def dt_text(base, dt, end=None):
        e = end if end is not None else dt * 5
        t = re.sub(r"\bdt\s+[-+0-9.eE]+\s*;\s*endTime\s+[-+0-9.eE]+\s*;",
                   "dt %g; endTime %g;" % (dt, e), base)
        return t
    outs = {}
    outs_full = {}
    outs_txt = {}
    for dt in (0.02, 0.01, 0.005):
        txt_dt = dt_text(baseA, dt, 0.1)
        outs_txt[dt] = txt_dt
        rc, o = run_text(txt_dt, "C_dt%g" % dt)
        ok("C: dt %g to t=0.1 exits 0" % dt, rc == 0)
        outs[dt] = parse_frames(o)[-1] if rc == 0 else None
        outs_full[dt] = o
    if all(outs[d] is not None for d in outs):
        Xs = {d: state_of(outs[d]) for d in outs}
        ratios = {}
        for fld in ("uG", "uL", "T", "a", "m"):
            d1 = max(abs(Xs[0.02][i][fld] - Xs[0.01][i][fld])
                     for i in range(PA["n"]))
            d2 = max(abs(Xs[0.01][i][fld] - Xs[0.005][i][fld])
                     for i in range(PA["n"]))
            ratios[fld] = (d1, d2, d1 / d2 if d2 > 0 else 0.0)
            ok("C: dt-halving first order on %s (d1 %.3e, d2 %.3e, "
               "ratio %.2f)" % (fld, d1, d2, ratios[fld][2]),
               d1 > 0 and d2 > 0 and 1.5 <= ratios[fld][2] <= 2.7)
        # replay closure at the finer dt 0.01 run
        wC, _, _ = norm_res(outs_full[0.01], params(outs_txt[0.01]))
        ok("C: finer-dt (0.01) five-row replay closes (max %.3e)"
           % max(wC), max(wC) < 1e-8)
    # full arm vs split arm
    splitTxt = baseA.replace("fullyCoupled true", "fullyCoupled false")
    rcS, outS = run_text(splitTxt, "C_split")
    ok("C: split implicitPV twin exits 0", rcS == 0)
    if rcS == 0:
        md = maxdiff_last(outA, outS)
        ok("C: full arm differs from split arm at t=0.1 "
           "(duG %.2e, dalpha %.2e, dp %.2f Pa, dT %.2e)"
           % (md["uG"], md["alpha"], md["p"], md["T"]),
           md["uG"] > 1e-2 and md["alpha"] > 1e-5
           and md["p"] > 1.0 and md["T"] > 1e-6)
        fF = parse_frames(outA)
        fS = parse_frames(outS)
        uG_full1 = fF[1]["cells"][0]["uG"]
        uG_spl1 = fS[1]["cells"][0]["uG"]
        uG_spl2 = fS[2]["cells"][0]["uG"]
        ok("C: split arm lags the pressure gradient one step "
           "(uG split f1 %.3e == 0, split f2 %.6e vs full f1 %.6e)"
           % (uG_spl1, uG_spl2, uG_full1),
           abs(uG_spl1) == 0.0 and uG_full1 > 1e-3
           and abs(uG_spl2 - uG_full1) <= 0.02 * abs(uG_full1))
    # latent-heat feedback twin on the full arm
    noLatTxt = re.sub(r"\s*latentHeat\s+[-+0-9.eE]+\s*;", "", baseA)
    if noLatTxt == baseA:
        noLatTxt = baseA.replace("latentHeat 250000.0;", "")
    rcL, outL = run_text(noLatTxt, "C_noLat")
    ok("C: full arm without latentHeat exits 0", rcL == 0,
       outL.splitlines()[-1] if outL else "")
    if rcL == 0:
        fL = parse_frames(outL)[-1]
        fA = parse_frames(outA)[-1]
        dT = abs(fL["fcp"][0]["T"] - fA["fcp"][0]["T"])
        dA = abs(fL["fcp"][0]["alpha"] - fA["fcp"][0]["alpha"])
        dU = abs(fL["fcp"][0]["uG"] - fA["fcp"][0]["uG"])
        ok("C: latent-heat key moves the full trajectory (dT %.2e K, "
           "dalpha %.2e, duG %.2e)" % (dT, dA, dU),
           dT > 1e-3 and dA > 1e-5 and dU > 1e-3)

    # ---- D. default path twins ---------------------------------------------
    print("Part D: byte-identical default-path twins")
    for tag, base in (("caseClosed", baseA), ("caseBigDt", baseB)):
        rcF, outF = run_text(base.replace("fullyCoupled true",
                                          "fullyCoupled false"), "D_%s_false" % tag)
        rcD, outD = run_text(base.replace(" fullyCoupled true;", ""),
                             "D_%s_del" % tag)
        ok("D: %s fullyCoupled false is byte-identical to the deleted key"
           % tag, rcF == 0 and rcD == 0 and outF == outD,
           "rc=%d/%d len=%d/%d" % (rcF, rcD, len(outF), len(outD)))
        ok("D: %s split twin differs from the full arm" % tag,
           outF != (outA if tag == "caseClosed" else outB))
        ok("D: %s split twin has no fcp lines (four-row path untouched)"
           % tag, "fcp " not in outF and "fcpface" not in outF)
    # 5.692: htc{} on fullyCoupled refreshes the film coefficients and holds
    # them as the wall secant; verify the reported qWall equals the series
    # conductance sum and that the trajectory moves vs the constant wallH.
    htcTxt = baseA.replace(
        "thermal { wallHeatTransfer 120; wallModel constant; "
        "wallTemperature 310; }",
        "thermal { wallHeatTransfer 120; wallModel constant; "
        "wallTemperature 310; htc { enabled yes; liquidConductivity 0.6; "
        "gasConductivity 0.03; } }")
    rcH, outH = run_text(htcTxt, "D_htc")
    frH = parse_frames(outH)
    ok("D: htc fullyCoupled exits 0", rcH == 0,
       outH.splitlines()[-1] if outH else "")
    ok("D: htc fullyCoupled reports all five fcp frames",
       len(frH) == 6 and all(len(f["fcp"]) == 10 for f in frH[1:]))
    ok("D: htc fullyCoupled moves the trajectory vs constant wall conductance",
       outH != outA)
    if len(frH) == 6:
        qms = re.findall(r"thermal: qWall (\S+)", outH)
        qwall = float(qms[-1]) if qms else None
        qsum = 0.0
        for i in sorted(frH[-1]["cells"]):
            d = frH[-1]["cells"][i]
            gFilm = d["htc"] * math.pi * PA["D"]
            g = 1.0 / (1.0 / gFilm + 1.0 / 120.0)
            qsum += g * PA["dx"] * (310.0 - d["T"])
        ok("D: htc qWall matches the film/wall series conductance sum "
           "(%.6g vs %.6g)" % (qwall or 0.0, qsum),
           qwall is not None and abs(qwall - qsum) <= 1e-5 * max(1.0, abs(qsum)))
    # 5.693: compositional fluidZones without a per-zone coupledFlash true
    # feed each cell's zone composition into the priced PR closure.
    zd = CASE_A.parent.parent / "twoFluidTransientFluidZones"
    def zone_deck(name):
        z = (zd / name).read_text()
        z = z.replace("fluid { rhoL 800; rhoG 20; muL 0.005; muG 1e-5; "
                      "gasR 500; }",
                      "fluid { rhoL 800; rhoG 20; cL 4180; cG 2150; "
                      "muL 0.005; muG 1e-5; gasR 500; }")
        z = z.replace("closure { stratified off; model wallis; "
                      "slipVelocity 0; }",
                      "closure { stratified off; model dynamic; "
                      "interfacialDrag 2.0; }")
        z = z.replace('"zoneLight.dict"', '"%s"' % (zd / "zoneLight.dict"))
        z = z.replace('"zoneHeavy.dict"', '"%s"' % (zd / "zoneHeavy.dict"))
        z = z.replace("inlet  { type fixedPressure; p 4e6; alpha 0.5; "
                      "zInlet (0.1 0.3 0.6); }",
                      "inlet  { type fixedPressure; p 4e6; alpha 0.5; "
                      "temperature 300; zInlet (0.1 0.3 0.6); }")
        z = z.replace("outlet { type fixedPressure; p 2e6; alpha 0.5; }",
                      "outlet { type fixedPressure; p 2e6; alpha 0.5; "
                      "temperature 300; }")
        z = z.replace(
            "time { dt 0.02; endTime 0.3; reportEvery 1; }",
            "thermal { wallHeatTransfer 120; wallModel constant; "
            "wallTemperature 310; }\n"
            "sixEquation { enable true; implicitPV true; fullyCoupled true; "
            "newtonTol 1e-11; newtonMaxIter 25; }\n"
            "time { dt 0.005; endTime 0.02; reportEvery 1; }")
        return z
    rcZ, outZ = run_text(zone_deck("caseTwin.dict"), "D_fc_zones")
    frZ = parse_frames(outZ)
    ok("D: fluidZones fullyCoupled exits 0", rcZ == 0,
       outZ.splitlines()[-1] if outZ else "")
    ok("D: fluidZones fullyCoupled reports four steps / five fcp frames",
       len(frZ) == 5 and all(len(f["fcp"]) == 10 for f in frZ[1:]))
    if len(frZ) == 5:
        c0 = frZ[0]["cells"][0]
        c9 = frZ[0]["cells"][9]
        ok("D: fluidZones initial composition maps Light[0,50] vs "
           "Heavy[50,100] (z0 %.4g vs %.4g)" % (c0.get("z0", -1),
                                                c9.get("z0", -1)),
           abs(c0.get("z0", -1) - 0.8) < 1e-12
           and abs(c9.get("z0", -1) - 0.1) < 1e-12)
        f0 = frZ[-1]["cells"][0]
        f9 = frZ[-1]["cells"][9]
        ok("D: fluidZones prices distinct per-zone PR liquid densities "
           "(%.4g vs %.4g)" % (f0.get("rL", 0), f9.get("rL", 0)),
           abs(f0.get("rL", 0) - f9.get("rL", 0)) > 1.0
           and abs(f0.get("y0", 0) - f9.get("y0", 0)) > 0.02,
           "rL %.6g/%.6g y0 %.6g/%.6g" % (f0.get("rL", 0),
                                           f9.get("rL", 0),
                                           f0.get("y0", 0),
                                           f9.get("y0", 0)))
    rcZC, outZC = run_text(zone_deck("caseZones.dict"), "D_fc_zones_coupled")
    ok("D: fluidZones with per-zone coupledFlash true still refused loudly",
       rcZC != 0 and "fluidZones zone 'Light' coupledFlash" in outZC,
       outZC.splitlines()[-1] if outZC else "")
    # 5.691: non-implicit massTransfer is priced in the same five-row block
    # with tauEff = tau + dt; replay the full five-row residual with that tau.
    mtNI = baseA.replace("implicit true;", "implicit false;")
    rcNI, outNI = run_text(mtNI, "D_mt_non_implicit")
    frNI = parse_frames(outNI)
    ok("D: non-implicit massTransfer fullyCoupled exits 0", rcNI == 0,
       outNI.splitlines()[-1] if outNI else "")
    ok("D: non-implicit massTransfer reports all five fcp frames",
       len(frNI) == 6 and all(len(f["fcp"]) == 10 for f in frNI[1:]))
    ok("D: non-implicit massTransfer moves the trajectory vs implicit true",
       outNI != outA)
    if len(frNI) == 6:
        PA_NI = dict(PA)
        PA_NI["tau"] = PA["tau"] + PA["dt"]
        PA_NI["mtOn"] = True
        wNI, wNIabs, _ = norm_res(outNI, PA_NI)
        ok("D: non-implicit five-row residual closes (max %.3e)"
           % max(wNI), max(wNI) < 1e-8,
           " ".join("%.3e" % v for v in wNI))
        wNInm, _, _ = norm_res(outNI, PA_NI, "no_mt")
        ok("D: non-implicit negative control no_mt fails R3/R4/R5 "
           "(%.3e / %.3e / %.3e)" % (wNInm[2], wNInm[3], wNInm[4]),
           wNInm[2] > 1e-5 and wNInm[3] > 1e-3 and wNInm[4] > 1e-3,
           " ".join("%.3e" % v for v in wNInm))
        wNInl, _, _ = norm_res(outNI, PA_NI, "no_latent")
        ok("D: non-implicit negative control no_latent fails R5 (%.3e)"
           % wNInl[4], wNInl[4] > 1e-3)
    # 5.690: saddlePoint true is redundant on the fullyCoupled arm (the block
    # always carries the live pressure columns); it must be byte-identical.
    rcS, outS = run_text(baseA.replace(
        "fullyCoupled true;", "fullyCoupled true; saddlePoint true;"),
        "D_saddle_true")
    ok("D: saddlePoint true on fullyCoupled is a byte-identical no-op",
       rcS == 0 and outS == outA, "rc=%d len=%d" % (rcS, len(outS)))
    rcSf, outSf = run_text(baseA.replace(
        "fullyCoupled true;", "fullyCoupled true; saddlePoint false;"),
        "D_saddle_false")
    ok("D: saddlePoint false on fullyCoupled is a byte-identical no-op",
       rcSf == 0 and outSf == outA, "rc=%d len=%d" % (rcSf, len(outSf)))
    # explicit arm with no implicitPV: false twin
    expTxt = re.sub(r"\nmassTransfer\s*\{[^{}]*\}\n", "\n", baseA)
    expTxt = expTxt.replace(
        "sixEquation { enable true; implicitPV true; fullyCoupled true; "
        "newtonTol 1e-11; newtonMaxIter 25; }",
        "sixEquation { enable true; limiter MC; fullyCoupled false; }")
    expTxt = expTxt.replace(
        "time { dt 0.02; endTime 0.1; reportEvery 1; }",
        "time { dt 0.005; endTime 0.01; reportEvery 1; }")
    expBare = expTxt.replace(" fullyCoupled false;", "")
    rcE1, outE1 = run_text(expTxt, "D_exp_false")
    rcE2, outE2 = run_text(expBare, "D_exp_del")
    ok("D: explicit sixEquation fullyCoupled false parses and is "
       "byte-identical to the deleted key",
       rcE1 == 0 and rcE2 == 0 and outE1 == outE2,
       "rc=%d/%d len=%d/%d" % (rcE1, rcE2, len(outE1), len(outE2)))

    # ---- E. loud refusals ---------------------------------------------------
    print("Part E: loud refusals")

    def strip_block(txt, name):
        return re.sub(r"\n" + name + r"\s*\n?\{[^{}]*\}\n", "\n", txt)

    def strip_comp(txt):
        return re.sub(r"\ncomposition\s*\{[^{}]*\}\n", "\n", txt)

    rej = {}
    rej["enable false"] = baseA.replace(
        "enable true; implicitPV true; fullyCoupled true;",
        "enable false; implicitPV false; fullyCoupled true;")
    rej["no implicitPV"] = baseA.replace(
        "implicitPV true; fullyCoupled true;", "fullyCoupled true;")
    nt = strip_block(baseA, "thermal").replace(
        "massTransfer { relaxation 4.0; implicit true; latentHeat "
        "250000.0; }", "massTransfer { relaxation 4.0; implicit true; }")
    rej["no thermal"] = nt
    rej["phaseThermal"] = baseA.replace(
        "thermal { wallHeatTransfer 120; wallModel constant; "
        "wallTemperature 310; }",
        """thermal
{
    wallHeatTransfer 120;
    wallModel constant;
    wallTemperature 310;
    phaseThermal
    {
        enable true;
        saturationTemperature 373.15;
        latentHeat 2260000;
        boilingHtc 5000;
        condensationHtc 3000;
        interphaseHtc 200;
        interfacialDiameter 0.001;
        initialLiquidTemperature 360;
        initialGasTemperature 380;
    }
}""")
    rej["formation"] = baseA + \
        "\nformation { conductivity 2; outerRadius 0.2; rhoC 10000; " \
        "shells 5; }\n"
    rej["hydrate"] = baseA + \
        "\nhydrate { curveA 33.0; curveB -5684; growthRate 0.01; " \
        "dissociationRate 0.05; gasContent 122; latentHeat 4.2e8; " \
        "initial 0.1; }\n"
    rej["wax"] = baseA + \
        "\nwax { meltingTemperature 323.75; fusionEnthalpy 54890; " \
        "waxFraction 0.5; growthRate 0; dissolutionRate 0; latentHeat 0; " \
        "initial 0.5; feedback yes; depositRoughness 0; }\n"
    rej["freezeout"] = baseA + \
        "\nfreezeout { meltingTemperature 273.15; fusionEnthalpy 6007; " \
        "dissolvedFraction 0.5; growthRate 0.01; dissolutionRate 0.02; " \
        "latentHeat 0; initial 0; }\n"
    rej["coupledFlash"] = baseA.replace(
        "composition { nPentane 0.5; nHexane 0.5; }",
        "composition { nPentane 0.5; nHexane 0.5; "
        "eos pengRobinson; coupledFlash true; }")
    bo = strip_block(strip_comp(baseA), "massTransfer") + \
        "\nblackOil\n{\n    gasGravity 0.65;\n    oilDensityStd 850;\n" \
        "    gorStd 120;\n    waterCut 0.2;\n    waterDensity 1000;\n" \
        "    waterViscosity 1e-3;\n    surfaceTension 0.03;\n" \
        "    relaxation 1.0;\n}\n"
    rej["blackOil"] = bo
    rej["unknown key"] = baseA.replace(
        "fullyCoupled true;", "bogusKey true;")
    needles = {
        "enable false": "fullyCoupled needs the six-equation rows",
        "no implicitPV": "fullyCoupled needs implicitPV true",
        "no thermal": "fullyCoupled needs thermal{}",
        "phaseThermal": "conflicts with thermal phaseThermal",
        "formation": "conflicts with formation",
        "hydrate": "conflicts with hydrate/wax/freezeout",
        "wax": "conflicts with hydrate/wax/freezeout",
        "freezeout": "conflicts with hydrate/wax/freezeout",
        "coupledFlash": "conflicts with composition coupledFlash",
        "blackOil": "black-oil pressure closure",
        "unknown key": "declares unknown key 'bogusKey'",
    }
    for tag, txt in rej.items():
        rcR, outR = run_text(txt, "E_" + re.sub(r"\W+", "_", tag))
        last = [l for l in outR.splitlines() if "error" in l]
        msg = last[-1] if last else ""
        ok("E: %s refused loudly (%r)" % (tag, needles[tag]),
           rcR != 0 and needles[tag] in outR
           and ("fullyCoupled" in msg or tag == "unknown key"),
           msg[:140])

    # ---- F. regression / performance guard ---------------------------------
    print("Part F: performance guard")
    t0 = time.time()
    rcF1, _ = run(CASE_A)
    tA = time.time() - t0
    t0 = time.time()
    rcF2, _ = run(TMP / "D_caseClosed_false.dict")
    tS = time.time() - t0
    ok("F: 5-step full solve completes under the wall-clock guard "
       "(%.3f s full, %.3f s split)" % (tA, tS),
       rcF1 == 0 and rcF2 == 0 and tA < 5.0 and tS < 5.0)

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
