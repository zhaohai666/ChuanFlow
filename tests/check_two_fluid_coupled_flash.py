#!/usr/bin/env python3
"""5.517 (EOSCPL): coupled flash-pressure fixed point for the transient 1D
two-fluid composition path (chflow-1d-twofluid).

usage: check_two_fluid_coupled_flash.py <exe> <caseSealed> <caseLine>
       <caseSingle> <caseImplicit>

With composition{ eos pengRobinson; coupledFlash true; } the per-cell closure
stops lagging the flash gas composition one step behind the PR pressure: it
solves the pair (p, y) at the cell's gas inventory density rhoG to the fixed
point
    p = p_PR(rhoG, T, y),   (beta, x, y, rhoL, rhoG_fl, wV) = flash(z, T, p)
so the reported pressure, the flash split, the liquid density and the gas
composition belong to one EOS state, and the six-equation saddle point prices
the same coupled pressure with its total density derivative
dp/drho = d p_PR(rho, T, y*(rho)) / d rho (instead of the frozen-y PR slope).
The checker never calls cf_pvt: it re-derives the PR state, the flash and the
fixed point from the published relations and compares every reported column.

Part A (caseSealed.dict): sealed resting line. Each frame is the coupled fixed
point at the post-transfer inventory; the mass-transfer point update conserves
total mass at the frozen flash liquid density; the t=0 pressure differs from
the lagged frozen-z PR pressure and from the ideal rhoG gasR T; the twin
`coupledFlash false` is byte-identical to the 5.483 lagged closure.

Part B (caseLine.dict): fixed-pressure flowing line. Every cell of every frame
is its own fixed point at the reported (rG, z); the gas-mass transport
continuity still closes with the PR upwind and boundary ghost densities; the
lagged twin shows a clearly larger fixed-point residual.

Part C (caseSingle.dict): vapour-only feed (beta == 1, y = z) makes the fixed
point trivial: the coupled cells are bit-identical to the lagged closure.

Part D (caseImplicit.dict): the coupled closure inside the six-equation
implicit pressure-velocity saddle point at acoustic CFL > 1; the loud refusals
of coupledFlash without eos pengRobinson and of a non-word / unknown switch.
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
TMP = tempfile.mkdtemp(prefix="chflow-eoscpl-")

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



# ============================================================== helpers =====
def coupled_fixed(names, z, T, rho, y0, tol=1e-13, maxit=300):
    """Independent fixed point of p = PR(rho, T, y), y = flash(z, T, p).y."""
    y = list(y0)
    p = 0.0
    for _ in range(maxit):
        p, _ = pr_pressure(names, y, T, rho)
        fl = flash(names, z, T, p)
        diff = max(abs(fl["y"][k] - y[k]) for k in range(len(y)))
        y = fl["y"]
        if diff <= tol:
            break
    p, _ = pr_pressure(names, y, T, rho)
    fl = flash(names, z, T, p)
    return p, fl, y


def report_checks(names, c, T, z, tag, stats):
    """Independent checks on one reported cell: p == PR(rG, T, y) and the
    report is the flash fixed point of (z, T, p) at that gas density."""
    y = [c["y%d" % k] for k in range(len(names))]
    rG = c["rG"]
    p_law, _ = pr_pressure(names, y, T, rG)
    stats["law"] = max(stats["law"], max_rel(c["p"], p_law))
    fl = flash(names, z, T, c["p"])
    res = max(abs(fl["y"][k] - y[k]) for k in range(len(names)))
    stats["res"] = max(stats["res"], res)
    stats["b"] = max(stats["b"], max_rel(c["comp"], fl["beta"]))
    rL = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else stats.get("rhoL_decl", 0.0)
    stats["rL"] = max(stats["rL"], max_rel(c["rL"], rL))
    stats["y"] = max(stats["y"],
                     max(abs(c["y%d" % k] - fl["y"][k])
                         for k in range(len(names))))
    return y


# ============================================================== Part A ======
textA = open(CASE_SEALED, encoding="utf-8").read()
outA = run_file(CASE_SEALED)
framesA = parse(outA)
print("Part A: sealed coupled-flash closed loop")
if "coupledFlash" not in outA:
    fail("A: declaration line does not name coupledFlash")
else:
    ok("composition declaration names coupledFlash")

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

state = {"a": ALPHA_A, "mG": RHO_G_A * (1.0 - ALPHA_A) * DX_A}
y_seed = list(zA)
statsA = dict(p=0.0, rG=0.0, rL=0.0, y=0.0, a=0.0, b=0.0, law=0.0, res=0.0,
              cons=0.0, rhoL_decl=RHO_LA)
p0_report = None
p_ideal = RHO_G_A * 500.0 * T_A
for k, fr in enumerate(framesA):
    if k > 0:
        # the step's coupled flash priced the pre-transfer inventory
        rG_pre = state["mG"] / ((1.0 - state["a"]) * DX_A)
        _, fl_pre, _ = coupled_fixed(namesA, zA, T_A, rG_pre, y_seed)
        rL = fl_pre["rhoL"] if fl_pre["beta"] < 1.0 - 1e-12 else RHO_LA
        mTotal = state["mG"] + rL * state["a"] * DX_A
        mGEq = fl_pre["wV"] * mTotal
        dM = (mGEq - state["mG"]) * wA
        mG_new = state["mG"] + dM
        a_new = state["a"] - dM / (rL * DX_A)
        statsA["cons"] = max(statsA["cons"],
                             abs((mG_new + rL * a_new * DX_A)
                                 - (state["mG"] + rL * state["a"] * DX_A))
                             / mTotal)
        state = {"a": a_new, "mG": mG_new}
    a_new, mG_new = state["a"], state["mG"]
    rG_new = mG_new / ((1.0 - a_new) * DX_A)
    # the reported frame is the coupled state refreshed at the post-transfer
    # inventory
    p_rep, fl_rep, y_rep = coupled_fixed(namesA, zA, T_A, rG_new, y_seed)
    rL_rep = fl_rep["rhoL"] if fl_rep["beta"] < 1.0 - 1e-12 else RHO_LA
    if k == 0:
        p0_report = p_rep
    for c in fr["cells"]:
        if abs(c["z0"] - zA[0]) > 1e-12 or abs(c["z1"] - zA[1]) > 1e-12 \
                or abs(c["z2"] - zA[2]) > 1e-12:
            fail("A: frame %d cell %d feed z moved" % (k, c["_i"]))
        report_checks(namesA, c, T_A, zA, "A", statsA)
        statsA["p"] = max(statsA["p"], max_rel(c["p"], p_rep))
        statsA["rG"] = max(statsA["rG"], max_rel(c["rG"], rG_new))
        statsA["rL"] = max(statsA["rL"], max_rel(c["rL"], rL_rep))
        statsA["a"] = max(statsA["a"], max_rel(c["alpha"], a_new))
        statsA["b"] = max(statsA["b"], max_rel(c["comp"], fl_rep["beta"]))
        for kk in range(3):
            statsA["y"] = max(statsA["y"],
                              max_rel(c["y%d" % kk], y_rep[kk]))
    y_seed = y_rep

print("  frames %d, max rel dev: p %.3e rG %.3e rL %.3e y %.3e alpha %.3e"
      " beta %.3e | state law %.3e, fixed-point residual %.3e, exchange"
      " conservation %.3e"
      % (len(framesA), statsA["p"], statsA["rG"], statsA["rL"], statsA["y"],
         statsA["a"], statsA["b"], statsA["law"], statsA["res"],
         statsA["cons"]))
if len(framesA) != 11:
    fail("A: expected 11 frames, got %d" % len(framesA))
elif max(statsA["p"], statsA["rG"], statsA["rL"], statsA["y"],
         statsA["a"], statsA["b"]) > 1e-7:
    fail("A: coupled replay mismatch above 1e-7")
else:
    ok("coupled fixed-point replay matches every column of every frame (<=1e-7)")
if max(statsA["law"], statsA["res"]) > 1e-7:
    fail("A: reported state is not one EOS point (law %.3e, residual %.3e)"
         % (statsA["law"], statsA["res"]))
else:
    ok("every reported cell sits on one EOS point: p = PR(rG,T,y),"
       " y = flash(z,T,p).y (law %.2e, residual %.2e)"
       % (statsA["law"], statsA["res"]))
if statsA["cons"] > 1e-12:
    fail("A: exchange not conservative at frozen rL (%.3e)" % statsA["cons"])
else:
    ok("mass transfer conserves total mass at frozen rL (<=1e-12)")

# lagged 5.483 reference at t=0: p = PR(rG, T, z) instead of the fixed point
p_lag0, _ = pr_pressure(namesA, zA, T_A, RHO_G_A)
if p0_report is None or rel(p0_report, p_ideal) < 0.2:
    fail("A: t=0 pressure is not the non-ideal PR state")
elif abs(p0_report - p_lag0) / p_lag0 < 0.05:
    fail("A: coupled t=0 pressure equals the lagged frozen-z PR pressure")
else:
    ok("t=0 coupled p %.6g Pa vs lagged PR(rG,T,z) %.6g Pa and ideal rhoG gasR T"
       " %.6g Pa" % (p0_report, p_lag0, p_ideal))
if not (RHO_LA - max(c["rL"] for c in framesA[0]["cells"]) > 50.0):
    fail("A: flash liquid density did not replace the declared rhoL")
else:
    ok("flash liquid density rL %.3f kg/m3 replaces declared 800"
       % framesA[0]["cells"][0]["rL"])
betas = [fr["cells"][0]["comp"] for fr in framesA]
ps = [fr["cells"][0]["p"] for fr in framesA]
if not (betas[-1] < betas[0] - 0.2 and ps[-1] > ps[0] * 2.0):
    fail("A: expected p to rise and beta to fall across the seal")
else:
    ok("loop dynamics: beta %.3f -> %.3f, p %.4g -> %.4g Pa"
       % (betas[0], betas[-1], ps[0], ps[-1]))

# ---- twins: coupledFlash false == option removed (byte-identical); differs
twin_off = must_replace(textA, " coupledFlash true;", " coupledFlash false;",
                        "Aoff")
out_off, err_off, rc_off = run(twin_off, "sealed_cpl_off")
twin_rm = must_replace(textA, " coupledFlash true;", "", "Arm")
out_rm, err_rm, rc_rm = run(twin_rm, "sealed_cpl_rm")
if rc_off != 0 or rc_rm != 0:
    fail("A: coupledFlash false/removed twins failed to run")
elif out_off != out_rm:
    fail("A: coupledFlash false is not byte-identical to the undeclared 5.483"
         " lagged closure")
else:
    ok("coupledFlash false twin is byte-identical to the lagged 5.483 closure")
if out_off == outA:
    fail("A: coupledFlash true equals the lagged run")
else:
    ok("coupledFlash true differs from the lagged twin (t=0 p and trajectory)")
frames_off = parse(out_off)
if len(frames_off) == len(framesA):
    dlast = max_rel(framesA[-1]["cells"][0]["p"],
                    frames_off[-1]["cells"][0]["p"])
    ok("final frame pressure coupled %.6g vs lagged %.6g (rel %.3e)"
       % (framesA[-1]["cells"][0]["p"], frames_off[-1]["cells"][0]["p"],
          dlast))

# ============================================================== Part B ======
textB = open(CASE_LINE, encoding="utf-8").read()
outB = run_file(CASE_LINE)
framesB = parse(outB)
print("Part B: flowing line coupled state and transport")
namesB = ["methane", "propane", "nHexane"]
zB = [0.5, 0.3, 0.2]
T_B = 300.0
N_B = 10
DX_B = 100.0 / N_B
DT_B = 0.02
RHO_LB = 800.0
P_IN, P_OUT = 4.0e6, 2.0e6
statsB = dict(law=0.0, res=0.0, b=0.0, rL=0.0, y=0.0, rhoL_decl=RHO_LB)
consB_max = 0.0
consB_worst = None
for k, fr in enumerate(framesB):
    if len(fr["cells"]) != N_B:
        fail("B: frame %d has %d cells" % (k, len(fr["cells"])))
        break
    for c in fr["cells"]:
        z = [c["z%d" % i] for i in range(3)]
        report_checks(namesB, c, T_B, z, "B", statsB)
print("  frames %d, max: state law %.3e, fixed-point residual %.3e, beta %.3e,"
      " rL %.3e, y %.3e"
      % (len(framesB), statsB["law"], statsB["res"], statsB["b"],
         statsB["rL"], statsB["y"]))
if len(framesB) != 16:
    fail("B: expected 16 frames, got %d" % len(framesB))
elif max(statsB["law"], statsB["res"], statsB["b"], statsB["rL"],
         statsB["y"]) > 1e-7:
    fail("B: coupled state mismatch above 1e-7")
else:
    ok("every cell/frame is the coupled fixed point at its own rG and z"
       " (<=1e-7)")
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
if consB_max > 1e-8:
    fail("B: gas-mass transport continuity residual %.3e above 1e-8"
         % consB_max)
else:
    ok("gas-mass transport closes with PR upwind and ghost densities"
       " (residual <=1e-8, worst %s)" % (consB_worst,))
flows = [abs(f["G"]) for fr in framesB for f in fr["faces"]]
if max(flows) <= 0.0:
    fail("B: the line never carried a gas flux")
else:
    ok("transport active: peak face gas volume flux %.4g m/s" % max(flows))
# the lagged twin shows a larger fixed-point residual on the same line
twinB = must_replace(textB, " coupledFlash true;", "", "Brm")
outB_lag, _, rcB_lag = run(twinB, "line_lagged")
if rcB_lag != 0:
    fail("B: lagged twin of the line failed to run")
else:
    statsBl = dict(law=0.0, res=0.0, b=0.0, rL=0.0, y=0.0, rhoL_decl=RHO_LB)
    framesBl = parse(outB_lag)
    for fr in framesBl:
        for c in fr["cells"]:
            z = [c["z%d" % i] for i in range(3)]
            report_checks(namesB, c, T_B, z, "Bl", statsBl)
    if statsBl["res"] <= max(statsB["res"] * 5.0, 1e-8):
        fail("B: lagged twin fixed-point residual %.3e is not clearly larger"
             " than the coupled %.3e" % (statsBl["res"], statsB["res"]))
    else:
        ok("lagged twin shows the one-step lag: fixed-point residual %.3e vs"
           " coupled %.3e" % (statsBl["res"], statsB["res"]))

# ============================================================== Part C ======
textC = open(CASE_SINGLE, encoding="utf-8").read()
outC = run_file(CASE_SINGLE)
lag_single = os.path.join(
    os.path.dirname(os.path.dirname(CASE_SINGLE)), "twoFluidRealEos",
    "caseSingle.dict")
print("Part C: vapour-only invariance")
cellsC = [l for l in outC.splitlines() if "] cell " in l]
if os.path.exists(lag_single):
    outC_lag = subprocess.run([EXE, lag_single], capture_output=True,
                              text=True)
    if outC_lag.returncode != 0:
        fail("C: lagged single-phase twin failed to run")
    else:
        cellsL = [l for l in outC_lag.stdout.splitlines() if "] cell " in l]
        if cellsC != cellsL:
            fail("C: vapour-only coupled cells differ from the lagged twin")
        else:
            ok("vapour-only feed (beta == 1, y = z) is bit-identical to the"
               " lagged closure on every cell")
else:
    fail("C: reference deck %s not found" % lag_single)
framesC = parse(outC)
namesC = ["methane", "propane"]
zC = [0.95, 0.05]
T_C = 300.0
RHO_GC, RHO_LC = 2.0, 800.0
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
print("  %d frames, max rel dev %.3e; p=%.6g Pa, rL=%.4g"
      % (len(framesC), fc_max, pC, RHO_LC))
if fc_max > 1e-9:
    fail("C: vapour-only state mismatch above 1e-9")
elif framesC[0]["cells"][0]["rL"] == RHO_GC:
    fail("C: rL took the single-phase root density instead of declared rhoL")
else:
    ok("beta == 1 keeps the declared rhoL fallback while p is the PR state")

# ============================================================== Part D ======
print("Part D: coupled closure in the six-equation implicit saddle point")
outD = run_file(CASE_IMPLICIT)
framesD = parse(outD)
statsD = dict(law=0.0, res=0.0, b=0.0, rL=0.0, y=0.0, rhoL_decl=RHO_LB)
for k, fr in enumerate(framesD):
    for c in fr["cells"]:
        z = [c["z%d" % i] for i in range(3)]
        report_checks(["methane", "propane", "nHexane"], c, T_B, z, "D",
                      statsD)
rG0D = framesD[0]["cells"][0]["rG"]
y0D = [framesD[0]["cells"][0]["y%d" % i] for i in range(3)]
_, dpdrho0 = pr_pressure(["methane", "propane", "nHexane"], y0D, T_B, rG0D)
a0 = math.sqrt(dpdrho0)
cfl0 = a0 * 0.2 / (100.0 / 6.0)
print("  frames %d, max: state law %.3e, fixed-point residual %.3e, beta %.3e,"
      " rL %.3e, y %.3e; a0 %.2f m/s, CFL %.2f"
      % (len(framesD), statsD["law"], statsD["res"], statsD["b"], statsD["rL"],
         statsD["y"], a0, cfl0))
if len(framesD) != 3:
    fail("D: expected 3 frames, got %d" % len(framesD))
elif max(statsD["law"], statsD["res"], statsD["b"], statsD["rL"],
         statsD["y"]) > 1e-7:
    fail("D: implicit saddle arm coupled state mismatch above 1e-7")
else:
    ok("implicit saddle arm closes the coupled state at CFL %.2f" % cfl0)
textD = open(CASE_IMPLICIT, encoding="utf-8").read()
twinD = must_replace(textD, " coupledFlash true;", "", "Drm")
outD_lag, _, rcD_lag = run(twinD, "implicit_lagged")
if rcD_lag != 0:
    fail("D: lagged twin of the implicit case failed to run")
else:
    framesDl = parse(outD_lag)
    if abs(framesDl[0]["cells"][0]["p"] - framesD[0]["cells"][0]["p"]) < 1e5:
        fail("D: coupled implicit run does not move the t=0 pressure law")
    else:
        ok("implicit t=0 pressure coupled %.6g vs lagged %.6g Pa"
           % (framesD[0]["cells"][0]["p"], framesDl[0]["cells"][0]["p"]))

# ---- refusals ----
expect_fatal("coupled_no_eos",
             must_replace(textA, "eos pengRobinson; coupledFlash true;",
                          "coupledFlash true;", "ne"),
             "needs eos pengRobinson")
expect_fatal("coupled_ideal_eos",
             must_replace(textA, "eos pengRobinson; coupledFlash true;",
                          "eos ideal; coupledFlash true;", "ie"),
             "needs eos pengRobinson")
expect_fatal("coupled_scalar",
             must_replace(textA, "coupledFlash true;", "coupledFlash 1;", "sc"),
             "wants true or false")
expect_fatal("coupled_word",
             must_replace(textA, "coupledFlash true;", "coupledFlash maybe;",
                          "wd"),
             "wants true or false")
# coupledFlash false with eos ideal is accepted (the option is inert off)
twin_fi = must_replace(textA, "eos pengRobinson; coupledFlash true;",
                       "eos ideal; coupledFlash false;", "fi")
out_fi, _, rc_fi = run(twin_fi, "coupled_false_ideal")
if rc_fi != 0:
    fail("coupledFlash false with eos ideal should run")
else:
    ok("coupledFlash false with eos ideal runs (inert option)")

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED")
