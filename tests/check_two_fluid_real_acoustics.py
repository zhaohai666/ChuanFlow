#!/usr/bin/env python3
"""5.484 (REALAC): Peng-Robinson real-gas wave speed in the two-fluid linear
acoustic layer (chflow-1d-twofluid).

usage: check_two_fluid_real_acoustics.py <exe> <caseGas> <caseBubble>

The kernel change: with composition{ eos pengRobinson; } the linear acoustic
layer (explicit leapfrog 5.183 and implicit midpoint 5.432) replaces the gas
compliance term aG^2 = gasR T of Wood's mixture rule with the PR isothermal
derivative aG^2 = (dp/drho)_T at the cell's gas inventory density and the
last-flash gas composition, and the liquid compliance reads the flash liquid
density (compositionLiquidDensity) instead of the declared fluid.rhoL; the
nonlinear finite-amplitude arm (acoustics nonlinear true) is refused loudly
under the real-gas closure because its barotropic closure is calibrated on the
ideal-gas p-V law. With the real-gas closure off both prices are the declared
gasR T / rhoL bit for bit, so every existing acoustic deck is unchanged.

The checker never calls cf_pvt: it re-derives the PR derivative from the
published PR relations and replays the acoustic scheme from the reported
medium of each frame (alpha, rG, rL, y of the destination frame, the state
acousticsStep reads because compositionStep runs before it).

Part A (caseGas.dict): sealed gas line (alpha 0), implicit acoustics. The
implicit midpoint tridiagonal step is replayed against every reported cell pA
and face aunode; the PR derivative is shown to differ from the declared ideal
gasR T; an eos ideal twin is byte-identical to the eos key being deleted,
replays at the ideal wave speed and prices p = rhoG gasR T.

Part B (caseBubble.dict): sealed two-phase line (alpha 0.5), implicit
acoustics; both PR prices enter Wood's mixture compliance (gas derivative and
flash liquid density rL != declared 800). Same replay; the ideal twin replays
with the DECLARED rhoL (the real-gas-off fallback) and a different wave speed.

Part C: explicit leapfrog arm at small dt (PR medium replay); aModel wood
(bubble + liquidSoundSpeed 1200), aModel eos (pure-gas PR derivative) and a
declared soundSpeed override on the bubble case (wholesale speed, PR ignored);
the nonlinear arm under eos pengRobinson is refused loudly.

Part D: the nonlinear + eos pengRobinson refusal is the one named refusal the
real-gas acoustic coupling adds; the acoustics key must be enabled for it.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE_GAS, CASE_BUBBLE = [os.path.abspath(a) for a in sys.argv[1:4]]
TMP = tempfile.mkdtemp(prefix="chflow-realac-")

# ---------------------------------------------------------------- PR kernel --
# Component data (MW [kg/mol], Tc [K], Pc [Pa], acentric) from
# src/pvt/src/components.cpp; no call into chflow-pvt or cf_pvt.
R = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
SQRT2 = 1.4142135623730951
COMP = {
    "methane": (16.043e-3, 190.564, 45.992e5, 0.0115),
    "propane": (44.097e-3, 369.834, 42.477e5, 0.1523),
    "nHexane": (86.178e-3, 507.600, 30.250e5, 0.3013),
}

FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def wilsonK(c, T, p):
    mw, tc, pc, w = c
    return pc / p * math.exp(5.373 * (1.0 + w) * (1.0 - tc / T))


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [math.cbrt(-q / 2.0 + s) + math.cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def normalize(v):
    s = sum(v)
    if s <= 0.0:
        raise RuntimeError("zero composition")
    return [q / s for q in v]


def pr_params(names, x, T):
    n = len(names)
    aI, bI = [], []
    aij = [[0.0] * n for _ in range(n)]
    RT = R * T
    for nm in names:
        mw, tc, pc, w = COMP[nm]
        k = pr76_kappa(w)
        alpha = (1.0 + k * (1.0 - math.sqrt(T / tc))) ** 2
        rtc = R * tc
        aI.append(OMEGA_A * rtc * rtc / pc * alpha)
        bI.append(OMEGA_B * rtc / pc)
    a_mix = b_mix = 0.0
    for i in range(n):
        b_mix += x[i] * bI[i]
        for j in range(n):
            aij[i][j] = math.sqrt(aI[i] * aI[j])
            a_mix += x[i] * x[j] * aij[i][j]
    return dict(a=a_mix, b=b_mix, aI=aI, bI=bI, aij=aij, RT=RT)


def pr_state(names, x, T, p, pref):
    prm = pr_params(names, x, T)
    n = len(names)
    RT, a_mix, b_mix = prm["RT"], prm["a"], prm["b"]
    A = a_mix * p / (RT * RT)
    B = b_mix * p / RT
    roots = [z for z in cubic_real_roots(
        -(1.0 - B), A - 3.0 * B * B - 2.0 * B, -(A * B - B * B - B ** 3))
        if z > B * (1.0 + 1e-12)]
    if not roots:
        raise RuntimeError("PR cubic has no physical root")
    distinct = []
    for z in roots:
        if z not in distinct:
            distinct.append(z)
    log_base = 2.0 * SQRT2 * B

    def build(Z):
        vm = Z * RT / p
        log_term = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        ln_phi, gibbs = [], 0.0
        for i in range(n):
            sum_a = sum(x[j] * prm["aij"][i][j] for j in range(n))
            bi_b = prm["bI"][i] / b_mix
            lp = (bi_b * (Z - 1.0) - math.log(Z - B)
                  - A / log_base * (2.0 * sum_a / a_mix - bi_b) * log_term)
            ln_phi.append(lp)
            gibbs += x[i] * lp
        mw = sum(x[k] * COMP[names[k]][0] for k in range(n))
        return dict(Z=Z, Vm=vm, M=mw, rho=mw / vm, lnPhi=ln_phi,
                    gibbs=gibbs, vOverB=vm / b_mix)

    if pref == "Liquid":
        pick = min(distinct)
    elif pref == "Vapor":
        pick = max(distinct)
    else:
        pick = distinct[0]
        for z in distinct:
            if build(z)["gibbs"] < build(pick)["gibbs"]:
                pick = z
    return build(pick)


def rr_residue(z, K, beta):
    return sum(zi * (ki - 1.0) / (1.0 + beta * (ki - 1.0))
               for zi, ki in zip(z, K))


def solve_rr(z, K):
    lo, hi, beta = 0.0, 1.0, 0.5
    for _ in range(100):
        f = rr_residue(z, K, beta)
        if f > 0.0:
            lo = beta
        else:
            hi = beta
        df = 0.0
        for zi, ki in zip(z, K):
            d = ki - 1.0
            w = 1.0 + beta * d
            df -= zi * d * d / (w * w)
        nxt = beta - f / df if df != 0.0 else 0.5 * (lo + hi)
        if not (lo < nxt < hi):
            nxt = 0.5 * (lo + hi)
        if abs(nxt - beta) < 1e-15:
            beta = nxt
            break
        beta = nxt
    return beta


def flash(names, feed, T, p):
    """Isothermal TP flash mirroring src/pvt/src/flash.cpp: Wilson K,
    Rachford-Rice, successive substitution on ln(phi_l/phi_v); single-phase
    feeds collapse to x = y = z with the PR root label (v/b < Zc/Bc = liquid)."""
    n = len(names)
    comps = [COMP[nm] for nm in names]
    z = normalize(list(feed))
    K = [wilsonK(c, T, p) for c in comps]
    for _ in range(1000):
        f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
        if f0 <= 0.0:
            x = list(z)
            ys = [K[i] * z[i] for i in range(n)]
            y = normalize(ys)
        elif f1 >= 0.0:
            y = list(z)
            xs = [z[i] / K[i] for i in range(n)]
            x = normalize(xs)
        else:
            beta = solve_rr(z, K)
            x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            y = [K[i] * x[i] for i in range(n)]
            x, y = normalize(x), normalize(y)
        sl = pr_state(names, x, T, p, "Liquid")
        sv = pr_state(names, y, T, p, "Vapor")
        change = 0.0
        for i in range(n):
            nk = math.exp(sl["lnPhi"][i] - sv["lnPhi"][i])
            change = max(change, abs(math.log(nk / K[i])))
            K[i] = nk
        if change < 1.0e-12:
            break
    f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
    spread = max(abs(k - 1.0) for k in K)
    two = False
    beta = 0.0
    if f0 > 0.0 and f1 < 0.0 and spread > 1e-6:
        beta = solve_rr(z, K)
        if 0.0 < beta < 1.0:
            xt = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            yt = [K[i] * xt[i] for i in range(n)]
            xt, yt = normalize(xt), normalize(yt)
            if max(abs(yt[i] - xt[i]) for i in range(n)) > 1e-8:
                two = True
    if not two:
        x = list(z)
        y = list(z)
        one = pr_state(names, z, T, p, "LowestGibbs")
        beta = 0.0 if one["vOverB"] < 0.30740 / OMEGA_B else 1.0
        rhoL = rhoG = one["rho"]
        ML = MV = one["M"]
        single = True
    else:
        x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
        y = [K[i] * x[i] for i in range(n)]
        x, y = normalize(x), normalize(y)
        sl = pr_state(names, x, T, p, "Liquid")
        sv = pr_state(names, y, T, p, "Vapor")
        rhoL, rhoG = sl["rho"], sv["rho"]
        ML, MV = sl["M"], sv["M"]
        single = False
    mtot = (1.0 - beta) * ML + beta * MV
    wV = beta * MV / mtot if mtot > 0.0 else 0.0
    return dict(beta=beta, x=x, y=y, rhoL=rhoL, rhoG=rhoG, ML=ML, MV=MV,
                wV=wV, single=single)


def pr_pressure(names, y, T, rho):
    """Density-driven PR state: the same EOS function the kernel prices."""
    prm = pr_params(names, y, T)
    mw = sum(y[k] * COMP[names[k]][0] for k in range(len(names)))
    v = mw / rho
    b, a, RT = prm["b"], prm["a"], prm["RT"]
    if not v > b:
        raise RuntimeError("molar volume below b")
    D = v * (v + b) + b * (v - b)
    p = RT / (v - b) - a / D
    dpdv = -RT / (v - b) ** 2 + a * (2.0 * v + 2.0 * b) / (D * D)
    dpdrho = -(v / rho) * dpdv
    return p, dpdrho


def pr_vapour_density(names, y, T, p):
    return pr_state(names, y, T, p, "Vapor")["rho"]



# ---------------------------------------------------------------- runner ----
def run(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    blob = r.stdout or ""
    err = r.stderr or ""
    if expect_zero and r.returncode != 0:
        fail("%s: run failed rc=%d\n%s\n%s" % (tag, r.returncode,
                                               blob[-800:], err[-800:]))
    return blob, err, r.returncode


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def expect_fatal(name, text, needle):
    blob, err, rc = run(text, "refuse_" + name, expect_zero=False)
    msg = blob + "\n" + err
    if rc == 0:
        fail("refusal %s: succeeded instead of refusing" % name)
    elif needle.lower() not in msg.lower():
        fail("refusal %s: expected %r in %s" % (name, needle, msg[-500:]))
    else:
        ok("refused %s (%s)" % (name, needle))


def parse(stdout):
    frames = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "cells": [], "faces": [],
                           "au": {}})
        elif not frames:
            continue
        elif tok[0] == "aunode":
            frames[-1]["au"][int(tok[1])] = float(tok[3])
        elif tok[0] == "cell":
            c, key = {}, None
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    try:
                        c[key] = float(w)
                    except ValueError:
                        c[key] = w
                    key = None
            c["_i"] = int(tok[1])
            frames[-1]["cells"].append(c)
        elif tok[0] == "face":
            key = None
            d = {"_j": int(tok[1])}
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    d[key] = float(w)
                    key = None
            frames[-1]["faces"].append(d)
    return frames


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


def max_rel(got, exp, floor=0.0):
    den = max(abs(exp), floor)
    return abs(got - exp) / den if den > 0 else abs(got - exp)


# ------------------------------------------------------------ ac medium -----
def medium(cells, names, T, model, aL, realgas, rhoL_decl, rhoG_decl,
           a_override=0.0):
    """Per-cell acoustic inertia and a^2 from the frame's reported medium,
    mirroring acousticsStepLinear with the 5.484 real-gas prices."""
    rho, a2 = [], []
    for c in cells:
        alpha = c["alpha"]
        rG = c["rG"] if realgas else rhoG_decl
        rL = c["rL"] if realgas else rhoL_decl
        if realgas:
            y = [c["y%d" % i] for i in range(len(names))]
            _, dpdrho = pr_pressure(names, y, T, rG)
        else:
            dpdrho = 500.0 * T
        rho_m = alpha * rL + (1.0 - alpha) * rG
        gasShare = 1.0 - alpha
        if a_override > 0.0:
            a2_i = a_override * a_override
        elif model == "twoPhase":
            if not (gasShare > 0.0):
                a2_i = aL * aL
            else:
                liqC = alpha / (rL * aL * aL) if aL > 0.0 else 0.0
                comp_c = liqC + gasShare / (rG * dpdrho)
                a2_i = 1.0 / (comp_c * rho_m)
        elif model == "wood":
            comp_c = alpha / (rL * aL * aL) + (
                gasShare / (rG * dpdrho) if gasShare > 0.0 else 0.0)
            a2_i = 1.0 / (comp_c * rho_m)
        else:  # eos legacy: pure PR gas derivative on every cell
            a2_i = dpdrho
        rho.append(rho_m)
        a2.append(a2_i)
    return rho, a2


def implicit_step(pA, uA, rho, a2, dt, dx, sealed, open_inlet):
    n = len(pA)
    H = [0.0] * (n + 1)
    for j in range(1, n):
        rf = 0.5 * (rho[j - 1] + rho[j])
        df = 0.5 * (dx[j - 1] + dx[j])
        H[j] = 0.5 * dt / (rf * df)
    if sealed:
        pass
    elif open_inlet:
        H[0] = 0.5 * dt / (rho[0] * 0.5 * dx[0])
    else:
        H[n] = 0.5 * dt / (rho[n - 1] * 0.5 * dx[n - 1])
    lo = [0.0] * n
    di = [0.0] * n
    up = [0.0] * n
    rhs = [0.0] * n
    for i in range(n):
        ccoef = rho[i] * a2[i] * 0.5 * dt / dx[i]
        aL = ccoef * H[i]
        aR = ccoef * H[i + 1]
        pL = pA[i - 1] if i > 0 else 0.0
        pR = pA[i + 1] if i < n - 1 else 0.0
        di[i] = 1.0 + aL + aR
        lo[i] = -aL
        up[i] = -aR
        rhs[i] = (pA[i] - (aL * (pA[i] - pL) + aR * (pA[i] - pR))
                  - 2.0 * ccoef * (uA[i + 1] - uA[i]))
    cp = [0.0] * n
    dp = [0.0] * n
    cp[0] = up[0] / di[0]
    dp[0] = rhs[0] / di[0]
    for i in range(1, n):
        denom = di[i] - lo[i] * cp[i - 1]
        cp[i] = up[i] / denom
        dp[i] = (rhs[i] - lo[i] * dp[i - 1]) / denom
    pNew = [0.0] * n
    pNew[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        pNew[i] = dp[i] - cp[i] * pNew[i + 1]
    uNew = [0.0] * (n + 1)
    for j in range(1, n):
        pbar = (pNew[j] + pA[j]) - (pNew[j - 1] + pA[j - 1])
        uNew[j] = uA[j] - H[j] * pbar
    pbar0 = (pNew[0] + pA[0]) - 0.0
    pbarN = 0.0 - (pNew[n - 1] + pA[n - 1])
    if sealed:
        uNew[0] = 0.0
        uNew[n] = 0.0
    elif open_inlet:
        uNew[0] = uA[0] - H[0] * pbar0
        uNew[n] = 0.0
    else:
        uNew[0] = 0.0
        uNew[n] = uA[n] - H[n] * pbarN
    return pNew, uNew


def explicit_step(pA, uA, rho, a2, dt, dx, sealed, open_inlet):
    n = len(pA)
    uNew = [0.0] * (n + 1)
    for j in range(1, n):
        rf = 0.5 * (rho[j - 1] + rho[j])
        df = 0.5 * (dx[j - 1] + dx[j])
        uNew[j] = uA[j] - dt * (pA[j] - pA[j - 1]) / (rf * df)
    if sealed:
        uNew[0] = 0.0
        uNew[n] = 0.0
    elif open_inlet:
        uNew[0] = uA[0] - dt * (0.0 - pA[0]) / (rho[0] * 0.5 * dx[0])
        uNew[n] = 0.0
    else:
        uNew[n] = (uA[n] - dt * (0.0 - pA[n - 1])
                   / (rho[n - 1] * 0.5 * dx[n - 1]))
        uNew[0] = 0.0
    pNew = [0.0] * n
    for i in range(n):
        pNew[i] = (pA[i] - rho[i] * a2[i] * dt / dx[i]
                   * (uNew[i + 1] - uNew[i]))
    return pNew, uNew


def replay(frames, names, T, dt, dxs, model, aL, realgas, rhoL_decl,
           rhoG_decl, a_override=0.0, imode="implicit", sealed=False,
           open_inlet=False):
    # pA / aunode are printed at 12 significant digits, so the replayed
    # trajectory inherits ~1e-12 relative input rounding that the sweep
    # amplifies over the frames to ~1e-9 (pA) / ~1e-7 (aunode): the replay
    # tolerances are 1e-8 relative on pA (floor 1 Pa) and 1e-6 on aunode
    # (floor 1e-3 m/s).
    n = len(frames[0]["cells"])
    worst_p = worst_u = 0.0
    for k in range(1, len(frames)):
        prev, cur = frames[k - 1], frames[k]
        rho, a2 = medium(cur["cells"], names, T, model, aL, realgas,
                         rhoL_decl, rhoG_decl, a_override)
        pPrev = [c["pA"] for c in prev["cells"]]
        uPrev = [prev["au"][j] for j in range(n + 1)]
        if imode == "implicit":
            pNew, uNew = implicit_step(pPrev, uPrev, rho, a2, dt, dxs,
                                       sealed, open_inlet)
        else:
            pNew, uNew = explicit_step(pPrev, uPrev, rho, a2, dt, dxs,
                                       sealed, open_inlet)
        for i in range(n):
            worst_p = max(worst_p,
                          max_rel(cur["cells"][i]["pA"], pNew[i], 1.0))
        for j in range(n + 1):
            worst_u = max(worst_u,
                          max_rel(cur["au"][j], uNew[j], 1e-3))
    return worst_p, worst_u


def pa_trace(frames):
    return [[c["pA"] for c in fr["cells"]] for fr in frames]


def max_trace_diff(a, b):
    m = 0.0
    for fa, fb in zip(a, b):
        for va, vb in zip(fa, fb):
            m = max(m, abs(va - vb))
    return m


# ============================================================== constants ---
T = 300.0
RHO_L = 800.0
GASR = 500.0
NAMES_G = ["methane", "propane"]
NAMES_B = ["methane", "propane", "nHexane"]
Z_G = [0.95, 0.05]
N_G, LEN_G = 60, 60.0
DX_G = LEN_G / N_G
DT_G = 0.02
RHO_G_GAS = 2.0
N_B, LEN_B = 40, 40.0
DX_B = LEN_B / N_B
DT_B = 0.05
RHO_G_BUB = 20.0

# ============================================================== Part A ======
print("Part A: gas line, implicit acoustics at the PR isothermal wave speed")
textG = open(CASE_GAS, encoding="utf-8").read()
outG = run_file(CASE_GAS)
framesG = parse(outG)
namesG, zG = NAMES_G, Z_G
p0G, dpdrho0G = pr_pressure(namesG, zG, T, RHO_G_GAS)
a_pr = math.sqrt(dpdrho0G)
a_ideal = math.sqrt(GASR * T)
print("  PR p %.6g Pa (ideal %.6g), a_PR %.3f m/s vs ideal a %.3f m/s"
      % (p0G, RHO_G_GAS * GASR * T, a_pr, a_ideal))
if len(framesG) != 11:
    fail("A: expected 11 frames, got %d" % len(framesG))
elif ("eos pengRobinson" not in outG.splitlines()[1]
      or "pA" not in outG):
    fail("A: report misses the eos declaration or the pA column")
elif max(abs(c["pA"] - 1e5) for c in framesG[0]["cells"]) > 1e-6:
    fail("A: t=0 pA is not the declared initialGauge")
elif rel(p0G, RHO_G_GAS * GASR * T) < 0.02:
    fail("A: PR pressure not distinct from the ideal gas law")
elif abs(a_pr - a_ideal) / a_ideal < 0.01:
    fail("A: PR wave speed not distinct from sqrt(gasR T)")
else:
    ok("PR state p %.6g Pa and a_PR %.2f m/s differ from ideal %.6g Pa / %.2f m/s"
       % (p0G, a_pr, RHO_G_GAS * GASR * T, a_ideal))
wpG, wuG = replay(framesG, namesG, T, DT_G, [DX_G] * N_G, "twoPhase",
                  0.0, True, RHO_L, RHO_G_GAS)
umaxG = max(abs(u) for fr in framesG for u in fr["au"].values())
print("  replay vs report over %d frames: pA %.3e, aunode %.3e, max |u| %.4g m/s"
      % (len(framesG), wpG, wuG, umaxG))
if wpG > 1e-8 or wuG > 1e-6:
    fail("A: implicit midpoint replay with the PR wave speed mismatches above 1e-8/1e-6")
elif umaxG < 1e-2:
    fail("A: acoustic velocity field is trivial (max %.3e m/s)" % umaxG)
else:
    ok("implicit midpoint step replays with the PR isothermal wave speed")

twin_g_ideal = must_replace(textG, "    eos pengRobinson;\n",
                            "    eos ideal;\n", "gideal")
twin_g_gone = must_replace(textG, "    eos pengRobinson;\n", "", "ggone")
out_g_ideal, _, rc_gi = run(twin_g_ideal, "gas_ideal")
out_g_gone, _, rc_gg = run(twin_g_gone, "gas_gone")
if rc_gi != 0 or rc_gg != 0:
    fail("A: eos ideal / eos-deleted twins failed to run")
elif out_g_ideal != out_g_gone:
    fail("A: eos ideal is not byte-identical to the eos key being deleted")
elif out_g_ideal == outG:
    fail("A: real-gas run is identical to the ideal twin")
else:
    ok("eos ideal is byte-identical to the deleted key and differs from PR")
framesGi = parse(out_g_ideal)
p_g_ideal = RHO_G_GAS * GASR * T
if rel(framesGi[0]["cells"][0]["p"], p_g_ideal) > 1e-9:
    fail("A: ideal twin p is not rhoG gasR T")
elif "rG" in out_g_ideal or "pA" not in out_g_ideal:
    fail("A: ideal twin should keep pA and drop the real-gas columns")
else:
    ok("ideal twin prices p = rhoG gasR T = %.6g Pa without real-gas columns"
       % p_g_ideal)
wpGi, wuGi = replay(framesGi, namesG, T, DT_G, [DX_G] * N_G, "twoPhase",
                    0.0, False, RHO_L, RHO_G_GAS)
diffGi = max_trace_diff(pa_trace(framesGi), pa_trace(framesG))
print("  ideal twin replay: pA %.3e, aunode %.3e; pA trace vs PR %.4g Pa"
      % (wpGi, wuGi, diffGi))
if wpGi > 1e-8 or wuGi > 1e-6:
    fail("A: ideal twin implicit replay with sqrt(gasR T) mismatches above 1e-8/1e-6")
elif diffGi < 1.0:
    fail("A: PR and ideal acoustic traces are not distinct (max diff %.3g Pa)"
         % diffGi)
else:
    ok("ideal twin replays at sqrt(gasR T) and its trace differs from PR")

# ============================================================== Part B ======
print("Part B: two-phase line, Wood compliance with both PR prices")
textB = open(CASE_BUBBLE, encoding="utf-8").read()
outB = run_file(CASE_BUBBLE)
framesB = parse(outB)
namesB = NAMES_B
c1B = framesB[1]["cells"][0]
if len(framesB) != 5:
    fail("B: expected 5 frames, got %d" % len(framesB))
elif not (0.0 < c1B["comp"] < 1.0):
    fail("B: bubble case flash is not two-phase (beta %.6g)" % c1B["comp"])
elif rel(c1B["rL"], RHO_L) < 0.05:
    fail("B: flash liquid density did not replace the declared rhoL")
else:
    ok("two-phase flash beta %.4f, rL %.4f kg/m3 (declared %.0f)"
       % (c1B["comp"], c1B["rL"], RHO_L))
# the mean state must stay static: acoustics is report-only and no transfer
if any(abs(fr["vm"]) > 1e-12 or abs(fr["dp"]) > 1e-9 for fr in framesB):
    fail("B: sealed bubble mean state drifted (vm/dp non-zero)")
wpB, wuB = replay(framesB, namesB, T, DT_B, [DX_B] * N_B, "twoPhase",
                  0.0, True, RHO_L, RHO_G_BUB)
umaxB = max(abs(u) for fr in framesB for u in fr["au"].values())
print("  replay vs report over %d frames: pA %.3e, aunode %.3e, max |u| %.4g m/s"
      % (len(framesB), wpB, wuB, umaxB))
if wpB > 1e-8 or wuB > 1e-6:
    fail("B: Wood implicit replay with PR gas + flash liquid prices mismatches above 1e-8/1e-6")
elif umaxB < 1e-2:
    fail("B: acoustic velocity field is trivial (max %.3e m/s)" % umaxB)
else:
    ok("Wood compliance replays with the PR gas derivative and flash rL")

twin_b_ideal = must_replace(textB, "    eos pengRobinson;\n",
                            "    eos ideal;\n", "bideal")
twin_b_gone = must_replace(textB, "    eos pengRobinson;\n", "", "bgone")
out_b_ideal, _, rc_bi = run(twin_b_ideal, "bub_ideal")
out_b_gone, _, rc_bg = run(twin_b_gone, "bub_gone")
if rc_bi != 0 or rc_bg != 0:
    fail("B: eos ideal / eos-deleted twins failed to run")
elif out_b_ideal != out_b_gone:
    fail("B: bubble eos ideal is not byte-identical to the deleted key")
elif out_b_ideal == outB:
    fail("B: bubble real-gas run is identical to the ideal twin")
else:
    ok("bubble eos ideal is byte-identical to the deleted key and differs from PR")
framesBi = parse(out_b_ideal)
wpBi, wuBi = replay(framesBi, namesB, T, DT_B, [DX_B] * N_B, "twoPhase",
                    0.0, False, RHO_L, RHO_G_BUB)
diffBi = max_trace_diff(pa_trace(framesBi), pa_trace(framesB))
print("  ideal twin replay (declared rhoL %.0f): pA %.3e, aunode %.3e; pA trace vs PR %.4g Pa"
      % (RHO_L, wpBi, wuBi, diffBi))
if wpBi > 1e-8 or wuBi > 1e-6:
    fail("B: ideal twin Wood replay with the declared rhoL mismatches above 1e-8/1e-6")
elif diffBi < 1.0:
    fail("B: PR bubble acoustic trace is not distinct from its ideal twin")
else:
    ok("ideal twin Wood replays with the declared fluid.rhoL and differs from PR")

# ============================================================== Part C ======
print("Part C: explicit arm, aModel wood / eos, soundSpeed override")
# C1 explicit leapfrog at small dt (PR medium)
textG_exp = must_replace(textG, "implicit true;", "implicit false;", "exp")
textG_exp = must_replace(
    textG_exp, "time { dt 0.02; endTime 0.2; reportEvery 1; }",
    "time { dt 0.001; endTime 0.02; reportEvery 1; }", "expdt")
outG_exp, _, rc_ge = run(textG_exp, "gas_exp")
if rc_ge != 0:
    fail("C: explicit PR gas case failed to run")
else:
    framesGe = parse(outG_exp)
    rho_e, a2_e = medium(framesGe[1]["cells"], namesG, T, "twoPhase", 0.0,
                         True, RHO_L, RHO_G_GAS)
    cfl_e = max(math.sqrt(v) for v in a2_e) * 0.001 / DX_G
    wpGe, wuGe = replay(framesGe, namesG, T, 0.001, [DX_G] * N_G,
                        "twoPhase", 0.0, True, RHO_L, RHO_G_GAS,
                        imode="explicit")
    print("  explicit: %d frames, CFL %.3f (bound 0.5), replay pA %.3e, aunode %.3e"
          % (len(framesGe), cfl_e, wpGe, wuGe))
    if len(framesGe) != 21:
        fail("C: explicit expected 21 frames, got %d" % len(framesGe))
    elif cfl_e > 0.5:
        fail("C: explicit design CFL %.3f exceeds 0.5" % cfl_e)
    elif wpGe > 1e-8 or wuGe > 1e-6:
        fail("C: explicit leapfrog replay with the PR wave speed mismatches above 1e-8/1e-6")
    else:
        ok("explicit leapfrog replays with the PR wave speed at CFL %.3f" % cfl_e)
# C2 aModel wood (bubble + liquidSoundSpeed 1200)
textB_wood = must_replace(
    textB, "    cfl 0.5;",
    "    aModel wood;\n    liquidSoundSpeed 1200;\n    cfl 0.5;", "wood")
outB_wood, _, rc_bw = run(textB_wood, "bub_wood")
if rc_bw != 0:
    fail("C: aModel wood under PR failed to run")
else:
    framesBw = parse(outB_wood)
    wpBw, wuBw = replay(framesBw, namesB, T, DT_B, [DX_B] * N_B, "wood",
                        1200.0, True, RHO_L, RHO_G_BUB)
    diffBw = max_trace_diff(pa_trace(framesBw), pa_trace(framesB))
    print("  aModel wood: replay pA %.3e, aunode %.3e; pA vs twoPhase %.4g Pa"
          % (wpBw, wuBw, diffBw))
    if wpBw > 1e-8 or wuBw > 1e-6:
        fail("C: aModel wood replay with PR + flash rL + aL mismatches above 1e-8/1e-6")
    elif diffBw < 1.0:
        fail("C: aModel wood trace not distinct from the incompressible-liquid twin")
    else:
        ok("aModel wood replays with PR gas, flash rL and declared aL")
# C3 aModel eos (pure PR gas derivative on every cell)
textB_eos = must_replace(textB, "    cfl 0.5;", "    aModel eos;\n    cfl 0.5;",
                         "eosmodel")
outB_eos, _, rc_be = run(textB_eos, "bub_eos")
if rc_be != 0:
    fail("C: aModel eos under PR failed to run")
else:
    framesBe = parse(outB_eos)
    wpBe, wuBe = replay(framesBe, namesB, T, DT_B, [DX_B] * N_B, "eos",
                        0.0, True, RHO_L, RHO_G_BUB)
    diffBe = max_trace_diff(pa_trace(framesBe), pa_trace(framesB))
    print("  aModel eos: replay pA %.3e, aunode %.3e; pA vs twoPhase %.4g Pa"
          % (wpBe, wuBe, diffBe))
    if wpBe > 1e-8 or wuBe > 1e-6:
        fail("C: aModel eos replay with the pure PR derivative mismatches above 1e-8/1e-6")
    elif diffBe < 1.0:
        fail("C: aModel eos trace not distinct from the twoPhase twin")
    else:
        ok("aModel eos replays with the pure PR gas derivative")
# C4 soundSpeed override replaces the model wholesale even under PR
textB_ss = must_replace(textB, "    soundSpeed 0;", "    soundSpeed 300;", "ss")
outB_ss, _, rc_bs = run(textB_ss, "bub_ss")
if rc_bs != 0:
    fail("C: soundSpeed override under PR failed to run")
else:
    framesBs = parse(outB_ss)
    wpBs, wuBs = replay(framesBs, namesB, T, DT_B, [DX_B] * N_B, "twoPhase",
                        0.0, True, RHO_L, RHO_G_BUB, a_override=300.0)
    print("  soundSpeed 300 override: replay pA %.3e, aunode %.3e"
          % (wpBs, wuBs))
    if wpBs > 1e-8 or wuBs > 1e-6:
        fail("C: soundSpeed override replay mismatches above 1e-8/1e-6")
    else:
        ok("declared soundSpeed replaces the PR wave speed wholesale")

# ============================================================== Part D ======
print("Part D: refusal of the nonlinear finite-amplitude arm under PR")
textG_nl = must_replace(textG_exp, "    enable true;\n",
                        "    enable true;\n    nonlinear true;\n", "nl")
expect_fatal("eos_acoustics_nonlinear", textG_nl, "barotropic")

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED")
