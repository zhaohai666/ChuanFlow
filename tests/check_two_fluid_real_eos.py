#!/usr/bin/env python3
"""5.483 (REALEOS): transient Peng-Robinson EOS closure for the 1D two-fluid
composition path (chflow-1d-twofluid).

usage: check_two_fluid_real_eos.py <exe> <caseSealed> <caseLine> <caseSingle> <caseImplicit>

The kernel change: composition{ eos pengRobinson; } prices the transient gas
phase with the Peng-Robinson EOS instead of the ideal-gas p = rhoG gasR T.
Per cell, with the gas inventory share rhoG = mG/((alphaG) dx) and the
gas-phase mole fractions y of the last flash, the pressure is the density-
driven PR state
    p = RT/(v - b) - a(T)/(v(v+b) + b(v-b)),   v = M(y)/rhoG,
the flash liquid density prices the liquid holdup and the interphase
exchange, the boundary ghost density is the PR vapour root at (p_b, T_b, y),
and the six-equation saddle point carries the PR isothermal derivative
dp/drho in place of gasR T.  The checker never calls cf_pvt: it re-derives
every PR state, flash and derivative from the published relations.

Part A (caseSealed.dict): a sealed resting line with a uniform holdup and gas
inventory. No flux, no momentum: the whole trajectory is the per-cell closed
loop
    p_step = PR(rG, T, y_prev);  flash(z, T, p_step) -> (beta, y, rhoL, wV)
    mGEq = wV (mG + rhoL alpha dx);  dM = (mGEq - mG) w
    mG += dM;  alpha -= dM/(rhoL dx);  p_report = PR(rG, T, y)
with w = (dt/tau)/(1 + dt/tau). Every reported column of every frame and
section (p, alpha, comp, z, rG, rL, y) is compared against the independent
replay; the frozen-density exchange conservation is checked per step; the
t=0 pressure is shown to be the PR state of the inventory density, far from
the ideal-gas rhoG gasR T; the eos ideal twin and the undeclared twin are
byte-identical to each other, and differ from the real-gas run.

Part B (caseLine.dict): a fixed-pressure line with transport. For every frame
and cell: the reported p is the PR state of the reported (rG, y); the reported
flash outputs (comp, y, rL) are the flash of (z, T, PR(rG, T, y_prev)) with
y_prev the cell's last frame y (one EOS lag per step); and the gas mass
continuity mG_k = mG_{k-1} - dt (GM_{i+1} - GM_i) closes with the reported
face volume fluxes and the upwind densities (cell rG inside, the PR vapour root
at the boundary (p_b, T_b, y_adjacent) at the fixed-pressure ghost faces).

Part C (caseSingle.dict): a vapour-only feed: the flash returns beta == 1 with
no liquid root, so the closure keeps the declared fluid.rhoL as rL (not the
single-phase root density, which is the gas density itself) - the documented
fallback.

Part D (caseImplicit.dict): the six-equation implicit pressure-velocity saddle
point on the real-gas closure at acoustic CFL > 1: the Newton system uses the
PR pressure and its exact derivative columns; the run completes with the PR
state law holding on every reported cell and the ideal-gas twin (same deck,
eos ideal) reports the different p = rhoG gasR T. The loud refusals: unknown
eos word, non-word eos, eos without gasR, eos + threePhase, eos + acoustics
nonlinear (the linear acoustic arms are covered by the 5.484 REALAC checker).
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_SEALED, CASE_LINE, CASE_SINGLE, CASE_IMPLICIT = [
    os.path.abspath(a) for a in sys.argv[1:6]]
TMP = tempfile.mkdtemp(prefix="chflow-realeos-")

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


# ------------------------------------------------------------- case parsing --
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
    msg = (blob + "\n" + err)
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
                           "dp": float(tok[5]), "cells": [], "faces": []})
        elif not frames:
            continue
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
            key, val = None, None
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


# ============================================================== Part A ======
textA = open(CASE_SEALED, encoding="utf-8").read()
outA = run_file(CASE_SEALED)
framesA = parse(outA)
print("Part A: sealed real-gas closed loop")
if "eos pengRobinson" not in outA:
    fail("A: declaration line does not name eos pengRobinson")
else:
    ok("composition declaration names eos pengRobinson")

# case constants mirrored from caseSealed.dict
namesA = ["methane", "propane", "nHexane"]
zA = [0.5, 0.3, 0.2]
T_A = 300.0
RHO_LA = 800.0
RHO_G_A = 20.0
ALPHA_A = 0.5
DX_A = 10.0 / 4.0
DT_A = 0.1
TAU_A = 1.0
wA = (DT_A / TAU_A) / (1.0 + DT_A / TAU_A)

mG0 = RHO_G_A * (1.0 - ALPHA_A) * DX_A
state = {"a": ALPHA_A, "mG": mG0}
y_prev = list(zA)
p_max, rG_max, rL_max, y_max, a_max, b_max = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
p0_report = None
p_ideal = RHO_G_A * 500.0 * T_A
for k, fr in enumerate(framesA):
    # frame k's flash ran on the state entering its compositionStep with the
    # previous gas composition y_prior (feed z0 at k = 0, the constructor's
    # t=0 frame); frames k >= 1 then carry the mass-transfer exchange applied
    # with that flash, at the frozen flash liquid density rL
    rG_pre = state["mG"] / ((1.0 - state["a"]) * DX_A)
    p_step, _ = pr_pressure(namesA, y_prev, T_A, rG_pre)
    fl = flash(namesA, zA, T_A, p_step)
    rL = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else RHO_LA
    if k > 0:
        mTotal = state["mG"] + rL * state["a"] * DX_A
        mGEq = fl["wV"] * mTotal
        dM = (mGEq - state["mG"]) * wA
        mG_new = state["mG"] + dM
        a_new = state["a"] - dM / (rL * DX_A)
        if abs((mG_new + rL * a_new * DX_A)
               - (state["mG"] + rL * state["a"] * DX_A)) > 1e-12 * mTotal:
            fail("A: frame %d exchange not conservative at frozen rL" % k)
        state = {"a": a_new, "mG": mG_new}
    a_new, mG_new = state["a"], state["mG"]
    rG_new = mG_new / ((1.0 - a_new) * DX_A)
    p_rep, _ = pr_pressure(namesA, fl["y"], T_A, rG_new)
    if k == 0:
        p0_report = p_rep
    # compare every cell of the frame (uniform state: all identical)
    for c in fr["cells"]:
        p_max = max(p_max, max_rel(c["p"], p_rep))
        rG_max = max(rG_max, max_rel(c["rG"], rG_new))
        rL_max = max(rL_max, max_rel(c["rL"], rL))
        a_max = max(a_max, max_rel(c["alpha"], a_new))
        b_max = max(b_max, max_rel(c["comp"], fl["beta"]))
        for kk in range(3):
            y_max = max(y_max, max_rel(c["y%d" % kk], fl["y"][kk]))
            if abs(c["z%d" % kk] - zA[kk]) > 1e-12:
                fail("A: frame %d cell %d z%d moved" % (k, c["_i"], kk))
    y_prev = fl["y"]

print("  frames %d, max rel dev: p %.3e rG %.3e rL %.3e y %.3e alpha %.3e beta %.3e"
      % (len(framesA), p_max, rG_max, rL_max, y_max, a_max, b_max))
if len(framesA) != 11:
    fail("A: expected 11 frames, got %d" % len(framesA))
elif max(p_max, rG_max, rL_max, y_max, a_max, b_max) > 1e-8:
    fail("A: replay mismatch above 1e-8")
else:
    ok("closed-loop replay matches every column of every frame (<=1e-8)")
if p0_report is None or rel(p0_report, p_ideal) < 0.2:
    fail("A: t=0 pressure is not the non-ideal PR state (p0 %s vs ideal %s)"
         % (p0_report, p_ideal))
else:
    ok("t=0 p %.6g Pa is the PR state, far from rhoG gasR T = %.6g Pa"
       % (p0_report, p_ideal))
# rL is the flash liquid density, distinct from the declared 800
if not (RHO_LA - max(c["rL"] for c in framesA[0]["cells"]) > 50.0):
    fail("A: flash liquid density did not replace the declared rhoL")
else:
    ok("flash liquid density rL %.3f kg/m3 replaces declared 800"
       % framesA[0]["cells"][0]["rL"])
# trajectory witnesses: beta falls and p rises as the closed loop condenses
betas = [fr["cells"][0]["comp"] for fr in framesA]
ps = [fr["cells"][0]["p"] for fr in framesA]
if not (betas[-1] < betas[0] - 0.2 and ps[-1] > ps[0] * 2.0):
    fail("A: expected p to rise and beta to fall across the seal")
else:
    ok("loop dynamics: beta %.3f -> %.3f, p %.4g -> %.4g Pa"
       % (betas[0], betas[-1], ps[0], ps[-1]))

# ---- twins: eos ideal and no eos are byte-identical; real gas differs ----
twin_ideal = must_replace(textA, "    eos pengRobinson;\n", "    eos ideal;\n", "ideal")
out_ideal, err_ideal, rc_ideal = run(twin_ideal, "sealed_ideal")
twin_none = must_replace(textA, "    eos pengRobinson;\n", "", "none")
out_none, err_none, rc_none = run(twin_none, "sealed_none")
if rc_ideal != 0 or rc_none != 0:
    fail("A: ideal twins failed to run")
elif out_ideal != out_none:
    fail("A: eos ideal is not byte-identical to the undeclared composition block")
else:
    ok("eos ideal twin is byte-identical to the undeclared default")
if " rG " in out_ideal or "eos pengRobinson" in out_ideal:
    fail("A: ideal twin leaks the real-gas columns or declaration")
elif out_ideal == outA:
    fail("A: real-gas run equals the ideal twin")
else:
    ok("real-gas run differs from the ideal twin (PR pressure and rG/rL/y columns)")
p_ideal0 = framesA[0]["cells"][0]["rG"] * 500.0 * T_A
ideal_frames = parse(out_ideal)
if not (rel(ideal_frames[0]["cells"][0]["p"], p_ideal0) < 1e-12):
    fail("A: ideal twin t=0 p is not rhoG gasR T")
else:
    ok("ideal twin keeps p = rhoG gasR T = %.6g Pa" % p_ideal0)

# ============================================================== Part B ======
textB = open(CASE_LINE, encoding="utf-8").read()
outB = run_file(CASE_LINE)
framesB = parse(outB)
print("Part B: flowing line state law, flash lag and gas transport")
namesB = ["methane", "propane", "nHexane"]
zB = [0.5, 0.3, 0.2]
T_B = 300.0
N_B = 10
DX_B = 100.0 / N_B
DT_B = 0.02
RHO_LB = 800.0
P_IN, P_OUT = 4.0e6, 2.0e6
pB_max, flashB_max, yB_max, rLB_max, bB_max = 0.0, 0.0, 0.0, 0.0, 0.0
consB_max = 0.0
consB_worst = None
for k, fr in enumerate(framesB):
    if len(fr["cells"]) != N_B:
        fail("B: frame %d has %d cells" % (k, len(fr["cells"])))
        break
    for c in fr["cells"]:
        y = [c["y%d" % i] for i in range(3)]
        z = [c["z%d" % i] for i in range(3)]
        rG, alpha = c["rG"], c["alpha"]
        # state law: reported p is the PR state of the reported (rG, T, y)
        p_law, _ = pr_pressure(namesB, y, T_B, rG)
        pB_max = max(pB_max, max_rel(c["p"], p_law))
        # flash lag: this frame's flash ran at PR(rG_k, T, y_{k-1})
        if k == 0:
            y_prior = list(zB)
        else:
            pc = framesB[k - 1]["cells"][c["_i"]]
            y_prior = [pc["y%d" % i] for i in range(3)]
        p_step, _ = pr_pressure(namesB, y_prior, T_B, rG)
        fl = flash(namesB, z, T_B, p_step)
        bB_max = max(bB_max, max_rel(c["comp"], fl["beta"]))
        rL_exp = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else RHO_LB
        rLB_max = max(rLB_max, max_rel(c["rL"], rL_exp))
        for i in range(3):
            yB_max = max(yB_max, max_rel(y[i], fl["y"][i]))
# gas mass transport: compare consecutive frames with the reported face fluxes
for k in range(1, len(framesB)):
    prev, cur = framesB[k - 1], framesB[k]
    if len(cur["faces"]) != N_B + 1:
        fail("B: frame %d has %d faces" % (k, len(cur["faces"])))
        break
    G = [f["G"] for f in sorted(cur["faces"], key=lambda d: d["_j"])]
    mG_prev = [prev["cells"][i]["rG"] * (1.0 - prev["cells"][i]["alpha"]) * DX_B
               for i in range(N_B)]
    mG_cur = [cur["cells"][i]["rG"] * (1.0 - cur["cells"][i]["alpha"]) * DX_B
              for i in range(N_B)]
    gm = []
    for j in range(N_B + 1):
        if j == 0:
            if G[j] >= 0.0:
                y0p = [prev["cells"][0]["y%d" % i] for i in range(3)]
                rho_up = pr_vapour_density(namesB, y0p, T_B, P_IN)
            else:
                rho_up = prev["cells"][0]["rG"]
        elif j == N_B:
            if G[j] >= 0.0:
                rho_up = prev["cells"][N_B - 1]["rG"]
            else:
                ynp = [prev["cells"][N_B - 1]["y%d" % i] for i in range(3)]
                rho_up = pr_vapour_density(namesB, ynp, T_B, P_OUT)
        else:
            rho_up = prev["cells"][j - 1]["rG"] if G[j] >= 0.0 \
                else prev["cells"][j]["rG"]
        gm.append(rho_up * G[j])
    for i in range(N_B):
        exp = mG_prev[i] - DT_B * (gm[i + 1] - gm[i])
        e = abs(mG_cur[i] - exp) / max(abs(mG_prev[i]), 1e-12)
        if e > consB_max:
            consB_max = e
            consB_worst = (k, i)
print("  frames %d, max rel dev: state law %.3e, flash beta %.3e, y %.3e, rL %.3e, gas-mass residual %.3e (frame %s)"
      % (len(framesB), pB_max, bB_max, yB_max, rLB_max, consB_max, consB_worst))
if len(framesB) != 16:
    fail("B: expected 16 frames, got %d" % len(framesB))
elif max(pB_max, bB_max, yB_max, rLB_max) > 1e-8:
    fail("B: state law / flash lag mismatch above 1e-8")
else:
    ok("state law p = PR(rG, T, y) and flash lag closed to <=1e-8 on every cell/frame")
if consB_max > 1e-8:
    fail("B: gas-mass transport continuity residual %.3e above 1e-8" % consB_max)
else:
    ok("gas-mass transport closes with PR upwind and ghost densities (residual <=1e-8)")
flows = [abs(f["G"]) for fr in framesB for f in fr["faces"]]
if max(flows) <= 0.0:
    fail("B: the line never carried a gas flux")
else:
    ok("transport active: peak face gas volume flux %.4g m/s" % max(flows))
# the cells' gas density departs from the equilibrium flash vapour density
c_last = framesB[-1]["cells"][0]
y_last = [c_last["y%d" % i] for i in range(3)]
fl_last = flash(namesB, zB, T_B, c_last["p"])
departs = abs(c_last["rG"] - fl_last["rhoG"])
if departs < 1e-6:
    fail("B: state never departs from equilibrium?")
else:
    ok("two-fluid inventory rG %.4f departs from equilibrium flash rhoG %.4f"
       % (c_last["rG"], fl_last["rhoG"]))

# ============================================================== Part C ======
textC = open(CASE_SINGLE, encoding="utf-8").read()
outC = run_file(CASE_SINGLE)
framesC = parse(outC)
print("Part C: vapour-only flash fallback")
namesC = ["methane", "propane"]
zC = [0.95, 0.05]
T_C = 300.0
RHO_GC, RHO_LC, ALPHA_C, DX_C = 2.0, 800.0, 0.5, 5.0
pC, _ = pr_pressure(namesC, zC, T_C, RHO_GC)
fc_max = 0.0
for fr in framesC:
    for c in fr["cells"]:
        y = [c["y0"], c["y1"]]
        fc_max = max(fc_max, max_rel(c["p"], pC))
        fc_max = max(fc_max, max_rel(c["rG"], RHO_GC))
        fc_max = max(fc_max, max_rel(c["rL"], RHO_LC))
        fc_max = max(fc_max, max_rel(c["comp"], 1.0))
        for i in range(2):
            fc_max = max(fc_max, max_rel(y[i], zC[i]))
print("  %d frames, max rel dev %.3e; p=%.6g Pa, rL=%.4g (single-phase root %.4g)"
      % (len(framesC), fc_max, pC, RHO_LC, RHO_GC))
if fc_max > 1e-9:
    fail("C: vapour-only state mismatch above 1e-9")
elif framesC[0]["cells"][0]["rL"] == RHO_GC:
    fail("C: rL took the single-phase root density instead of the declared rhoL")
else:
    ok("beta == 1 keeps the declared rhoL fallback while p is the PR state")

# ============================================================== Part D ======
print("Part D: six-equation implicit PR saddle point, refusals")
outD = run_file(CASE_IMPLICIT)
framesD = parse(outD)
namesD = ["methane", "propane", "nHexane"]
pD_max, yD_max, rLD_max, bD_max = 0.0, 0.0, 0.0, 0.0
for k, fr in enumerate(framesD):
    for c in fr["cells"]:
        y = [c["y%d" % i] for i in range(3)]
        z = [c["z%d" % i] for i in range(3)]
        p_law, _ = pr_pressure(namesD, y, T_B, c["rG"])
        pD_max = max(pD_max, max_rel(c["p"], p_law))
        if k == 0:
            y_prior = list(zB)
        else:
            pc = framesD[k - 1]["cells"][c["_i"]]
            y_prior = [pc["y%d" % i] for i in range(3)]
        p_step, _ = pr_pressure(namesD, y_prior, T_B, c["rG"])
        fl = flash(namesD, z, T_B, p_step)
        bD_max = max(bD_max, max_rel(c["comp"], fl["beta"]))
        rL_exp = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else RHO_LB
        rLD_max = max(rLD_max, max_rel(c["rL"], rL_exp))
        for i in range(3):
            yD_max = max(yD_max, max_rel(y[i], fl["y"][i]))
# acoustic CFL: a = sqrt(dp/drho) at the initial state, dt = 0.2, dx = 100/6
rG0D = framesD[0]["cells"][0]["rG"]
y0D = [framesD[0]["cells"][0]["y%d" % i] for i in range(3)]
_, dpdrho0 = pr_pressure(namesD, y0D, T_B, rG0D)
a0 = math.sqrt(dpdrho0)
cfl0 = a0 * 0.2 / (100.0 / 6.0)
print("  frames %d, max rel dev: p %.3e, flash beta %.3e, y %.3e, rL %.3e; a0 %.2f m/s, CFL %.2f"
      % (len(framesD), pD_max, bD_max, yD_max, rLD_max, a0, cfl0))
if len(framesD) != 3:
    fail("D: expected 3 frames, got %d" % len(framesD))
elif max(pD_max, bD_max, yD_max, rLD_max) > 1e-8:
    fail("D: implicit saddle arm state law / flash lag mismatch above 1e-8")
else:
    ok("implicit saddle arm closes the PR state law and flash lag at CFL %.2f" % cfl0)
textD = open(CASE_IMPLICIT, encoding="utf-8").read()
twinD = must_replace(textD, "    eos pengRobinson;\n", "    eos ideal;\n", "Dideal")
outD_ideal, _, rcD_ideal = run(twinD, "implicit_ideal")
if rcD_ideal != 0:
    fail("D: ideal twin of the implicit case failed to run")
else:
    framesDi = parse(outD_ideal)
    p_idealD = 20.0 * 500.0 * T_B  # initial rhoG 20, gasR 500, T 300
    if rel(framesDi[0]["cells"][0]["p"], p_idealD) > 1e-9:
        fail("D: ideal twin p is not rhoG gasR T")
    elif abs(framesDi[0]["cells"][0]["p"] - framesD[0]["cells"][0]["p"]) < 1e5:
        fail("D: real-gas implicit run did not move the pressure law")
    else:
        ok("ideal twin implicit arm prices p = rhoG gasR T, real-gas prices PR")

# ---- refusals ----
expect_fatal("unknown_eos",
             must_replace(textA, "    eos pengRobinson;", "    eos Soave;", "u"),
             "not recognised")
expect_fatal("eos_scalar",
             must_replace(textA, "    eos pengRobinson;", "    eos 1;", "s"),
             "wants a word")
expect_fatal("eos_no_gasR",
             must_replace(textC, "gasR 500;", "gasR 0;", "g"),
             "needs the gas EOS")
expect_fatal("eos_threePhase",
             must_replace(textA, "    eos pengRobinson;",
                          "    eos pengRobinson;\n    threePhase true;\n"
                          "    waterComponent nHexane;", "t"),
             "threePhase")
expect_fatal("eos_acoustics_nonlinear",
             must_replace(textB, "time { dt 0.02; endTime 0.3; reportEvery 1; }",
                          "acoustics { enable true; initialGauge 1e5;"
                          " nonlinear true; }\n"
                          "time { dt 0.02; endTime 0.3; reportEvery 1; }", "a"),
             "nonlinear")

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED")
