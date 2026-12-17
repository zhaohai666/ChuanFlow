#!/usr/bin/env python3
"""5.519 (DISTFEED): opt-in distributed feed sources along the 1D two-fluid
path (chflow-1d-twofluid).

usage: check_two_fluid_dist_feed.py <exe> <caseSealed> <caseLine>
       <caseBlackOil> <caseImplicit>

With a top-level `feed { <name> { from m; to m; liquidRate?; gasRate?;
waterFraction?; <comp> frac ... } }` block every section whose centre lies in
[from, to] receives the declared total rates split by section length and
nominal bore area, injected after the transport step (and after the implicit
content pass under sixEquation implicitPV):
  * liquid adds dt*sL of holdup carrying its water cut and, when composition{}
    is declared, the declared mole fractions, diluting the other liquid-carried
    riders;
  * gas adds dt*sG to the cell gas inventory (the cell share proportional to
    its dx);
  * zero rates are a declared numeric no-op; the source is explicit (no
    momentum or energy source) and gas carries no separate composition tracer.
The checker never calls cf_pvt: the PR flash kernel and the black-oil
correlation set are re-derived here, and the frame-by-frame source mixing is
replayed independently.

Part A (caseSealed.dict): sealed coupled-flash line with a whole-chain feed:
local mixing replay of (alpha, water, z, gas inventory) and the coupled state
at every frame; the zero-rate twin is a numeric no-op whose state lines are
byte-identical to the twin with the block stripped.

Part B (caseLine.dict): flowing coupled-flash line with the middle window
[30, 60] m fed: every cell sits on its coupled EOS point, and the reported
face fluxes close both the liquid and gas mass balances with the injected
source term (without it the residual is orders larger); the twin without the
feed localises the source to the fed sections at the first frame.

Part C (caseBlackOil.dict): sealed black-oil line with the solution-gas
exchange and a whole-chain feed: step replay of feed -> exchange -> report
matches every PVT column, the exchange mass conservation and the pressure
rise.

Part D (caseImplicit.dict): the feed inside the sixEquation implicitPV path
at acoustic CFL ~ 3.5: every cell is one coupled EOS point, and the first
frame's fed sections close the exact local source mixing law while the two
unfed end sections stay untouched by the source.

Refusals: empty block, unknown key, missing from/to, reversed range, missing
rates, negative rate, waterFraction outside [0, 1], incomplete and
unnormalised composition, overlapping ranges, a window that covers no section,
component keys without composition{}, gasRate without the gas EOS; a
liquid-only feed without the gas EOS still runs.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_SEALED, CASE_LINE, CASE_BLACK_OIL, CASE_IMPLICIT = [
    os.path.abspath(a) for a in sys.argv[1:6]]
TMP = tempfile.mkdtemp(prefix="chflow-distfeed-")

# ---- black-oil constants (transcribed from src/pvt/src/blackOil.cpp) -------
K_PSI = 6894.757293168361
K_SCFSM3 = 5.614583333333333
K_MW_AIR = 28.9647
K_R = 8.314462618
P_STD = 101325.0
T_STD = 288.15
WATER_STD = 999.014
LBFT3 = 16.0184634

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

# ---- independent correlation set ------------------------------------------
def standing_pb_psia(gg, api, tf, rs_scf):
    a = 0.00091 * tf - 0.0125 * api
    return max(18.2 * ((rs_scf / gg) ** 0.83 * 10.0 ** a - 1.4), 0.0)


def vb_rs_psia(p_psia, gg, api, tf):
    if api <= 30.0:
        c1, c2, c3 = 0.0362, 1.0937, 25.724
    else:
        c1, c2, c3 = 0.0178, 1.187, 23.931
    return c1 * gg * max(p_psia, 0.0) ** c2 * math.exp(c3 * api / (tf + 459.67))


def vb_bo(p_psia, rs_scf, pb_psia, gg, api, tf):
    heavy = api > 30.0
    c1 = 4.670e-4 if heavy else 4.677e-4
    c2 = 1.100e-5 if heavy else 1.751e-5
    c3 = 1.337e-9 if heavy else -1.811e-8
    t_term = (tf - 60.0) * api / gg
    bob = 1.0 + c1 * rs_scf + c2 * t_term + c3 * rs_scf * t_term
    if p_psia <= pb_psia:
        return bob
    co = (-1433.0 + 5.0 * rs_scf + 17.2 * tf - 1180.0 * gg + 12.61 * api) / (
        1.0e5 * p_psia)
    return bob * math.exp(co * (pb_psia - p_psia))


def dak_z(p_psia, tr, ppc, tpc):
    a = [0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475,
         -0.7361, 0.1844, 0.1056, 0.6134, 0.7210]
    pr = max(p_psia, 1e-6) / ppc
    rt = tr / tpc

    def z_of_rho(rho):
        r2 = rho * rho
        return (1.0 + (a[0] + a[1] / rt + a[2] / rt ** 3 + a[3] / rt ** 4
                       + a[4] / rt ** 5) * rho
                + (a[5] + a[6] / rt + a[7] / rt ** 2) * r2
                - a[8] * (a[6] / rt + a[7] / rt ** 2) * rho ** 5
                + a[9] * (1.0 + a[10] * r2) * (r2 / rt ** 3)
                * math.exp(-a[10] * r2))

    def residual(z):
        return z_of_rho(0.27 * pr / (z * rt)) - z

    lo, hi = 0.05, 3.0
    if residual(lo) <= 0.0:
        return lo
    if residual(hi) >= 0.0:
        return hi
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-13 * hi:
            break
    return 0.5 * (lo + hi)


def bo_state(fluid, p_pa, T):
    gg = fluid["gg"]
    gamma_o = fluid["oil"] / WATER_STD
    api = 141.5 / gamma_o - 131.5
    tf = T * 1.8 - 459.67
    tr = T * 1.8
    p_psia = max(p_pa, 1.0) / K_PSI
    gor_scf = fluid["gor"] * K_SCFSM3
    pb_psia = standing_pb_psia(gg, api, tf, gor_scf)
    pb = pb_psia * K_PSI
    if p_pa <= pb:
        rs = min(vb_rs_psia(p_psia, gg, api, tf) / K_SCFSM3, fluid["gor"])
        bo = vb_bo(p_psia, rs * K_SCFSM3, pb_psia, gg, api, tf)
        free = fluid["gor"] - rs
    else:
        rs = fluid["gor"]
        bo = vb_bo(p_psia, gor_scf, pb_psia, gg, api, tf)
        free = 0.0
    if gg < 0.75:
        tpc = 168.0 + 325.0 * gg - 12.5 * gg * gg
        ppc = 677.0 + 15.0 * gg - 37.5 * gg * gg
    else:
        tpc = 187.0 + 330.0 * gg - 71.5 * gg * gg
        ppc = 706.0 + 51.0 * gg - 11.1 * gg * gg
    z = dak_z(p_psia, tr, ppc, tpc)
    mw = gg * K_MW_AIR * 1e-3
    rho_gas = p_pa * mw / (z * K_R * T)
    rho_oil = ((350.0 * gamma_o + 0.0764 * gg * rs * K_SCFSM3)
               / (K_SCFSM3 * bo)) * LBFT3
    mu_dead = 10.0 ** (10.0 ** (3.0324 - 0.02023 * api) * tf ** -1.163) - 1.0
    mu_live = (10.715 * (rs * K_SCFSM3 + 100.0) ** -0.515) * mu_dead ** (
        5.44 * (rs * K_SCFSM3 + 150.0) ** -0.338)
    mu_oil = mu_live * 1e-3
    mu_gas = 1e-4 * ((9.4 + 0.02 * (mw * 1000.0)) * tr ** 1.5
                     / (209.0 + 19.0 * (mw * 1000.0) + tr)) * math.exp(
        (3.5 + 986.0 / tr + 0.01 * (mw * 1000.0))
        * (rho_gas / 1000.0) ** (2.4 - 0.2 * (3.5 + 986.0 / tr
                                             + 0.01 * (mw * 1000.0)))) * 1e-3
    return dict(pb=pb, rs=rs, bo=bo, free=free, z=z, rhoGas=rho_gas,
                rhoOil=rho_oil, muOil=mu_oil, muGas=mu_gas)


def bo_liquid(fluid, st):
    v_o = st["bo"]
    wc = fluid["wc"]
    v_w = (wc / (1.0 - wc)) if wc > 0.0 else 0.0
    v_t = v_o + v_w
    rho_l = (st["rhoOil"] * v_o + fluid["rhoW"] * v_w) / v_t
    fo = v_o / v_t
    mu_l = math.exp(fo * math.log(st["muOil"])
                    + (1.0 - fo) * math.log(fluid["muW"]))
    return rho_l, mu_l


def mass_per_oil(fluid):
    rho_gas_std = P_STD * fluid["gg"] * K_MW_AIR * 1e-3 / (K_R * T_STD)
    wc = fluid["wc"]
    wor = wc / (1.0 - wc) if wc > 0.0 else 0.0
    return fluid["oil"] + fluid["gor"] * rho_gas_std + wor * fluid["rhoW"]


def rho_gas_std(fluid):
    return P_STD * fluid["gg"] * K_MW_AIR * 1e-3 / (K_R * T_STD)


def press_from_rho(fluid, T, rho):
    """Invert rhoGas(p) = rho through the black-oil gas EOS."""
    mw = fluid["gg"] * K_MW_AIR * 1e-3
    rt = K_R * T
    p = rho * rt / mw
    for _ in range(200):
        st = bo_state(fluid, p, T)
        pn = rho * rt * st["z"] / mw
        if abs(pn - p) <= 1e-13 * max(pn, 1.0):
            p = pn
            break
        p = pn
    return p


def dpdrho_at(fluid, T, p):
    hp = 1e-6 * p
    sp = bo_state(fluid, p + hp, T)
    sm = bo_state(fluid, p - hp, T)
    slope = (sp["rhoGas"] - sm["rhoGas"]) / (2.0 * hp)
    return 1.0 / slope

def cell_matches_state(c, p, st, rhoL, muL, tag, maxd):
    """Compare one reported cell against the independent black-oil state."""
    maxd["p"] = max(maxd["p"], rel(c["p"], p))
    maxd["rhoG"] = max(maxd["rhoG"], rel(c["rG"], st["rhoGas"]))
    maxd["bo"] = max(maxd["bo"], rel(c["bo"], st["bo"]))
    maxd["rs"] = max(maxd["rs"], rel(c["rs"], st["rs"]))
    maxd["rL"] = max(maxd["rL"], rel(c["rL"], rhoL))
    maxd["muL"] = max(maxd["muL"], rel(c["muL"], muL))
    maxd["muG"] = max(maxd["muG"], rel(c["muG"], st["muGas"]))


def new_maxd():
    return dict(p=0.0, rhoG=0.0, bo=0.0, rs=0.0, rL=0.0, muL=0.0, muG=0.0)


NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        fail(msg)


_ok_raw = ok


def ok(msg):
    global NCHECK
    NCHECK += 1
    _ok_raw(msg)


# ---- block helpers ---------------------------------------------------------
def block_span(text, name):
    key = name + "\n{"
    i = text.find(key)
    if i < 0:
        raise RuntimeError("block %s not found" % name)
    j = text.find("{", i)
    depth = 0
    k = j
    while k < len(text):
        if text[k] == "{":
            depth += 1
        elif text[k] == "}":
            depth -= 1
            if depth == 0:
                break
        k += 1
    if depth != 0:
        raise RuntimeError("block %s unbalanced" % name)
    return i, k + 1


def strip_block(text, name):
    i, k = block_span(text, name)
    return text[:i] + text[k:]


def replace_block(text, name, new):
    i, k = block_span(text, name)
    return text[:i] + new + text[k:]


RHO_L_DECL = 800.0
NAMES = ["methane", "propane", "nHexane"]

# ============================================================== Part A ======
print("Part A: sealed coupled-flash feed replay and zero-rate no-op")
textA = open(CASE_SEALED, encoding="utf-8").read()
outA = run_file(CASE_SEALED)
framesA = parse(outA)
if "twoFluid feed lineFeed" not in outA or "liquidRate 0.02" not in outA \
        or "waterFraction 0.25" not in outA:
    fail("A: feed declaration line missing")
else:
    ok("feed declaration line names the source, window and rates")
z0A = [0.5, 0.3, 0.2]
zfA = [0.3, 0.4, 0.3]
T_A = 300.0
D_A = 0.2
A_A = math.pi * 0.25 * D_A * D_A
L_A = 10.0
DX_A = L_A / 4.0
DT_A = 0.1
SL_A = 0.02 / (A_A * L_A)
SG_A = 0.02 * DX_A / (A_A * L_A)
WF_A = 0.25
stateA = {"a": 0.5, "w": 0.0, "z": list(z0A),
          "mG": 20.0 * 0.5 * DX_A}
y_seedA = list(z0A)
statsA = dict(p=0.0, rG=0.0, rL=0.0, y=0.0, a=0.0, w=0.0, z=0.0, b=0.0,
              law=0.0, res=0.0, rhoL_decl=RHO_L_DECL)
for k, fr in enumerate(framesA):
    if k > 0:
        a0 = stateA["a"]
        aNew = a0 + DT_A * SL_A
        wNew = (a0 * stateA["w"] + DT_A * SL_A * WF_A) / aNew
        zNew = [(a0 * stateA["z"][j] + DT_A * SL_A * zfA[j]) / aNew
                for j in range(3)]
        mGNew = stateA["mG"] + DT_A * SG_A
        stateA = {"a": aNew, "w": wNew, "z": zNew, "mG": mGNew}
    a_r, w_r, z_r = stateA["a"], stateA["w"], stateA["z"]
    rho = stateA["mG"] / ((1.0 - a_r) * DX_A)
    p_rep, fl_rep, y_rep = coupled_fixed(NAMES, z_r, T_A, rho, y_seedA)
    rL_rep = fl_rep["rhoL"] if fl_rep["beta"] < 1.0 - 1e-12 else RHO_L_DECL
    for c in fr["cells"]:
        report_checks(NAMES, c, T_A, z_r, "A", statsA)
        statsA["p"] = max(statsA["p"], max_rel(c["p"], p_rep))
        statsA["rG"] = max(statsA["rG"], max_rel(c["rG"], rho))
        statsA["rL"] = max(statsA["rL"], max_rel(c["rL"], rL_rep))
        statsA["a"] = max(statsA["a"], max_rel(c["alpha"], a_r))
        statsA["w"] = max(statsA["w"], max_rel(c["water"], w_r))
        for j in range(3):
            statsA["z"] = max(statsA["z"], max_rel(c["z%d" % j], z_r[j]))
            statsA["y"] = max(statsA["y"], max_rel(c["y%d" % j], y_rep[j]))
        statsA["b"] = max(statsA["b"], max_rel(c["comp"], fl_rep["beta"]))
    y_seedA = y_rep
print("  frames %d, max rel dev: p %.3e rG %.3e rL %.3e y %.3e alpha %.3e"
      " water %.3e z %.3e beta %.3e | state law %.3e, fixed-point residual"
      " %.3e"
      % (len(framesA), statsA["p"], statsA["rG"], statsA["rL"], statsA["y"],
         statsA["a"], statsA["w"], statsA["z"], statsA["b"], statsA["law"],
         statsA["res"]))
if len(framesA) != 11:
    fail("A: expected 11 frames, got %d" % len(framesA))
elif max(statsA["p"], statsA["rG"], statsA["rL"], statsA["y"],
         statsA["a"], statsA["w"], statsA["z"], statsA["b"]) > 1e-7:
    fail("A: source-mixing replay mismatch above 1e-7")
else:
    ok("source-mixing replay matches every column of every frame (<=1e-7)")
if max(statsA["law"], statsA["res"]) > 1e-7:
    fail("A: reported state is not one EOS point (law %.3e res %.3e)"
         % (statsA["law"], statsA["res"]))
else:
    ok("every reported cell sits on one EOS point (law %.2e, residual %.2e)"
       % (statsA["law"], statsA["res"]))
pA0 = framesA[0]["cells"][0]["p"]
pA1 = framesA[-1]["cells"][0]["p"]
aA1 = framesA[-1]["cells"][0]["alpha"]
zA1 = framesA[-1]["cells"][0]["z0"]
wA1 = framesA[-1]["cells"][0]["water"]
if not (pA1 > pA0 * 1.1 and aA1 > 0.55 and zA1 < 0.49 and wA1 > 0.02):
    fail("A: expected feed to raise p/alpha/water and lower z0")
else:
    ok("feed footprint: p %.5g -> %.5g Pa, alpha %.4f -> %.4f, water 0 ->"
       " %.4f, z0 0.5 -> %.4f" % (pA0, pA1, 0.5, aA1, wA1, zA1))

# zero-rate feed is a numeric no-op; the stripped twin has no declaration
twinZero = must_replace(textA, "liquidRate 0.02; gasRate 0.02;",
                        "liquidRate 0; gasRate 0;", "Azero")
outZero, _, rcZero = run(twinZero, "sealed_zero_feed")
twinNo = strip_block(textA, "feed")
outNo, _, rcNo = run(twinNo, "sealed_no_feed")
if rcZero != 0 or rcNo != 0:
    fail("A: zero-rate or stripped twin failed to run")
else:
    linesZero = [l for l in outZero.splitlines() if "twoFluid feed" not in l]
    linesNo = [l for l in outNo.splitlines() if "twoFluid feed" not in l]
    if linesZero != linesNo:
        fail("A: zero-rate feed state lines differ from the stripped twin")
    else:
        ok("zero-rate feed state lines are identical to the twin without the"
           " block")
    if "twoFluid feed" in outNo:
        fail("A: stripped twin still prints a feed declaration")
    elif "twoFluid feed lineFeed" not in outZero:
        fail("A: zero-rate twin misses its feed declaration")
    else:
        ok("declaration prints only when feed{} is declared")
    framesZero = parse(outZero)
    if len(framesZero) == len(framesA) and \
            rel(framesA[-1]["cells"][0]["p"],
                framesZero[-1]["cells"][0]["p"]) < 1e-2:
        fail("A: active feed does not move the last-frame pressure")
    else:
        ok("active feed differs from the zero-rate twin (last p %.5g vs %.5g"
           " Pa)" % (pA1, framesZero[-1]["cells"][0]["p"]))

# ============================================================== Part B ======
print("Part B: flowing line feed inside the coupled transport")
textB = open(CASE_LINE, encoding="utf-8").read()
outB = run_file(CASE_LINE)
framesB = parse(outB)
T_B = 300.0
N_B = 10
DX_B = 10.0
DT_B = 0.02
D_B = 0.05
A_B = math.pi * 0.25 * D_B * D_B
P_IN, P_OUT = 4.0e6, 2.0e6
FED_B = [3, 4, 5]
L_B = 30.0
SL_B = 0.002 / (A_B * L_B)
SG_B = 0.02 * DX_B / (A_B * L_B)
statsB = dict(law=0.0, res=0.0, b=0.0, rL=0.0, y=0.0, rhoL_decl=RHO_L_DECL)
for fr in framesB:
    for c in fr["cells"]:
        z = [c["z%d" % j] for j in range(3)]
        report_checks(NAMES, c, T_B, z, "B", statsB)
print("  frames %d, max: state law %.3e, fixed-point residual %.3e, beta"
      " %.3e, rL %.3e, y %.3e"
      % (len(framesB), statsB["law"], statsB["res"], statsB["b"],
         statsB["rL"], statsB["y"]))
if len(framesB) != 16:
    fail("B: expected 16 frames, got %d" % len(framesB))
elif max(statsB["law"], statsB["res"], statsB["b"], statsB["rL"],
         statsB["y"]) > 1e-7:
    fail("B: coupled state mismatch above 1e-7")
else:
    ok("every cell/frame is one coupled EOS point at its own z and rG"
       " (<=1e-7)")
alphaRes = alphaResNo = 0.0
gasRes = gasResNo = 0.0
alphaWorst = gasWorst = None
for k in range(1, len(framesB)):
    prev, cur = framesB[k - 1], framesB[k]
    if len(cur["faces"]) != N_B + 1:
        fail("B: frame %d has %d faces" % (k, len(cur["faces"])))
        break
    F = [f["F"] for f in sorted(cur["faces"], key=lambda d: d["_j"])]
    G = [f["G"] for f in sorted(cur["faces"], key=lambda d: d["_j"])]
    for i in range(N_B):
        sL = SL_B if i in FED_B else 0.0
        aPrev = prev["cells"][i]["alpha"]
        aCur = cur["cells"][i]["alpha"]
        exp = aPrev - DT_B / DX_B * (F[i + 1] - F[i]) + DT_B * sL
        e = abs(aCur - exp) / max(aPrev, 1e-9)
        eN = abs(aCur - (exp - DT_B * sL)) / max(aPrev, 1e-9)
        if e > alphaRes:
            alphaRes, alphaWorst = e, (k, i)
        alphaResNo = max(alphaResNo, eN)
    gm = []
    for j in range(N_B + 1):
        if j == 0:
            if G[j] >= 0.0:
                y0p = [prev["cells"][0]["y%d" % q] for q in range(3)]
                rho_up = pr_vapour_density(NAMES, y0p, T_B, P_IN)
            else:
                rho_up = prev["cells"][0]["rG"]
        elif j == N_B:
            if G[j] >= 0.0:
                rho_up = prev["cells"][N_B - 1]["rG"]
            else:
                ynp = [prev["cells"][N_B - 1]["y%d" % q] for q in range(3)]
                rho_up = pr_vapour_density(NAMES, ynp, T_B, P_OUT)
        else:
            rho_up = prev["cells"][j - 1]["rG"] if G[j] >= 0.0 \
                else prev["cells"][j]["rG"]
        gm.append(rho_up * G[j])
    for i in range(N_B):
        sG = SG_B if i in FED_B else 0.0
        mPrev = prev["cells"][i]["rG"] * (1.0 - prev["cells"][i]["alpha"]) \
            * DX_B
        mCur = cur["cells"][i]["rG"] * (1.0 - cur["cells"][i]["alpha"]) \
            * DX_B
        exp = mPrev - DT_B * (gm[i + 1] - gm[i]) + DT_B * sG
        e = abs(mCur - exp) / max(abs(mPrev), 1e-12)
        eN = abs(mCur - (exp - DT_B * sG)) / max(abs(mPrev), 1e-12)
        if e > gasRes:
            gasRes, gasWorst = e, (k, i)
        gasResNo = max(gasResNo, eN)
print("  liquid balance residual %.3e (worst %s), without source %.3e; gas"
      " balance residual %.3e (worst %s), without source %.3e"
      % (alphaRes, alphaWorst, alphaResNo, gasRes, gasWorst, gasResNo))
if alphaRes > 1e-8:
    fail("B: liquid balance with source residual %.3e above 1e-8" % alphaRes)
elif alphaResNo < 1e-4:
    fail("B: liquid balance without source residual %.3e is not clearly"
         " larger" % alphaResNo)
else:
    ok("liquid balance closes with the injected source term (%.2e vs %.2e"
       " without it)" % (alphaRes, alphaResNo))
if gasRes > 1e-8:
    fail("B: gas balance with source residual %.3e above 1e-8" % gasRes)
elif gasResNo < 1e-4:
    fail("B: gas balance without source residual %.3e is not clearly larger"
         % gasResNo)
else:
    ok("gas balance closes with the injected source term (%.2e vs %.2e"
       " without it)" % (gasRes, gasResNo))
flows = [abs(f["G"]) for fr in framesB for f in fr["faces"]]
if max(flows) <= 0.0:
    fail("B: the line never carried a gas flux")
else:
    ok("transport active: peak face gas volume flux %.4g m/s" % max(flows))

twinB = strip_block(textB, "feed")
outB_no, _, rcB_no = run(twinB, "line_no_feed")
if rcB_no != 0:
    fail("B: twin without feed failed to run")
else:
    f1 = framesB[1]["cells"]
    f1n = parse(outB_no)[1]["cells"]
    loc_ok = True
    for i in range(N_B):
        if i in FED_B:
            if not (f1[i]["water"] > 1e-4 and f1n[i]["water"] == 0.0
                    and f1[i]["z0"] > 0.5001
                    and abs(f1n[i]["z0"] - 0.5) < 1e-12):
                loc_ok = False
        else:
            if not (abs(f1[i]["water"] - f1n[i]["water"]) < 1e-12
                    and abs(f1[i]["alpha"] - f1n[i]["alpha"]) < 1e-12
                    and abs(f1[i]["z0"] - 0.5) < 1e-12):
                loc_ok = False
    if not loc_ok:
        fail("B: first frame source is not localised to the fed sections")
    else:
        ok("first-frame source is localised to sections 3..5: water %.2e,"
           " z0 %.6f inside; unfed sections identical to the twin"
           % (f1[4]["water"], f1[4]["z0"]))

# ============================================================== Part C ======
print("Part C: black-oil sealed feed with solution-gas exchange")
textC = open(CASE_BLACK_OIL, encoding="utf-8").read()
outC = run_file(CASE_BLACK_OIL)
framesC = parse(outC)
if "twoFluid blackOil:" not in outC or " bo " not in outC \
        or "twoFluid feed lineFeed" not in outC:
    fail("C: black-oil/feed declarations or bo columns missing")
else:
    ok("black-oil and feed declarations present")
FLUID = dict(gg=0.65, oil=850.0, gor=120.0, wc=0.2, rhoW=1000.0, muW=1e-3)
T_C = 300.0
DX_C = 10.0 / 4.0
DT_C = 0.1
TAU_C = 1.0
wC = (DT_C / TAU_C) / (1.0 + DT_C / TAU_C)
A_C = math.pi * 0.25 * 0.2 * 0.2
SL_C = 0.02 / (A_C * 10.0)
SG_C = 0.02 * DX_C / (A_C * 10.0)
WF_C = 0.35
stateC = {"a": 0.5, "w": 0.0, "mG": 20.0 * 0.5 * DX_C}
maxC = new_maxd()
maxC["alpha"] = 0.0
maxC["water"] = 0.0
maxC["cons"] = 0.0
for k, fr in enumerate(framesC):
    if k > 0:
        aF = stateC["a"] + DT_C * SL_C
        wF = (stateC["a"] * stateC["w"] + DT_C * SL_C * WF_C) / aF
        mGF = stateC["mG"] + DT_C * SG_C
        rG_pre = mGF / ((1.0 - aF) * DX_C)
        p_pre = press_from_rho(FLUID, T_C, rG_pre)
        st_pre = bo_state(FLUID, p_pre, T_C)
        rL_pre, _ = bo_liquid(FLUID, st_pre)
        wV = st_pre["free"] * rho_gas_std(FLUID) / mass_per_oil(FLUID)
        mTotal = mGF + rL_pre * aF * DX_C
        mGEq = wV * mTotal
        dM = (mGEq - mGF) * wC
        mG_new = mGF + dM
        a_new = aF - dM / (rL_pre * DX_C)
        maxC["cons"] = max(maxC["cons"],
                           abs((mG_new + rL_pre * a_new * DX_C)
                               - (mGF + rL_pre * aF * DX_C)) / mTotal)
        stateC = {"a": a_new, "w": wF, "mG": mG_new}
    a_r, w_r, mG_r = stateC["a"], stateC["w"], stateC["mG"]
    rG_rep = mG_r / ((1.0 - a_r) * DX_C)
    p_rep = press_from_rho(FLUID, T_C, rG_rep)
    st_rep = bo_state(FLUID, p_rep, T_C)
    rL_rep, muL_rep = bo_liquid(FLUID, st_rep)
    for c in fr["cells"]:
        cell_matches_state(c, p_rep, st_rep, rL_rep, muL_rep, "C", maxC)
        maxC["alpha"] = max(maxC["alpha"], rel(c["alpha"], a_r))
        maxC["water"] = max(maxC["water"],
                            abs(c["water"] - w_r) / max(w_r, 1e-12))
print("  frames %d, max rel dev: p %.3e rG %.3e bo %.3e rs %.3e rL %.3e"
      " muL %.3e muG %.3e alpha %.3e water %.3e | exchange conservation"
      " %.3e"
      % (len(framesC), maxC["p"], maxC["rhoG"], maxC["bo"], maxC["rs"],
         maxC["rL"], maxC["muL"], maxC["muG"], maxC["alpha"], maxC["water"],
         maxC["cons"]))
if len(framesC) != 11:
    fail("C: expected 11 frames, got %d" % len(framesC))
elif max(maxC.values()) > 1e-8:
    fail("C: feed+exchange replay mismatch above 1e-8")
else:
    ok("feed -> exchange -> report replay matches every column (<=1e-8)")
if maxC["cons"] > 1e-12:
    fail("C: exchange not conservative at frozen rL (%.3e)" % maxC["cons"])
else:
    ok("solution-gas exchange after the feed conserves total mass"
       " (<=1e-12)")
pC0 = framesC[0]["cells"][0]["p"]
pC1 = framesC[-1]["cells"][0]["p"]
aC1 = framesC[-1]["cells"][0]["alpha"]
wC1 = framesC[-1]["cells"][0]["water"]
if not (pC1 > 2.0 * pC0 and aC1 > 0.53 and wC1 > 0.03):
    fail("C: expected feed + solution-gas drive to raise p/alpha/water")
else:
    ok("feed + solution-gas drive: p %.4g -> %.4g Pa, alpha 0.5 -> %.4f,"
       " water 0 -> %.4f" % (pC0, pC1, aC1, wC1))
twinC = strip_block(textC, "feed")
outC_no, _, rcC_no = run(twinC, "blackoil_no_feed")
if rcC_no != 0:
    fail("C: twin without feed failed to run")
else:
    framesCn = parse(outC_no)
    if any(c["water"] != 0.0 for fr in framesCn for c in fr["cells"]):
        fail("C: stripped twin carries water without any feed")
    elif rel(framesCn[-1]["cells"][0]["p"],
             framesC[-1]["cells"][0]["p"]) < 0.02:
        fail("C: feed does not clearly move the final pressure")
    else:
        ok("stripped twin keeps water 0 and final p %.5g vs fed %.5g Pa"
           % (framesCn[-1]["cells"][0]["p"], framesC[-1]["cells"][0]["p"]))

# ============================================================== Part D ======
print("Part D: feed inside the six-equation implicitPV path")
outD = run_file(CASE_IMPLICIT)
framesD = parse(outD)
if "twoFluid feed midFeed" not in outD:
    fail("D: feed declaration line missing")
statsD = dict(law=0.0, res=0.0, b=0.0, rL=0.0, y=0.0, rhoL_decl=RHO_L_DECL)
for fr in framesD:
    for c in fr["cells"]:
        z = [c["z%d" % j] for j in range(3)]
        report_checks(NAMES, c, T_B, z, "D", statsD)
rG0D = framesD[0]["cells"][0]["rG"]
y0D = [framesD[0]["cells"][0]["y%d" % i] for i in range(3)]
_, dpdrho0 = pr_pressure(NAMES, y0D, T_B, rG0D)
a0D = math.sqrt(dpdrho0)
cfl0D = a0D * 0.2 / (100.0 / 6.0)
print("  frames %d, max: state law %.3e, fixed-point residual %.3e, beta"
      " %.3e, rL %.3e, y %.3e; a0 %.2f m/s, CFL %.2f"
      % (len(framesD), statsD["law"], statsD["res"], statsD["b"],
         statsD["rL"], statsD["y"], a0D, cfl0D))
if len(framesD) != 3:
    fail("D: expected 3 frames, got %d" % len(framesD))
elif max(statsD["law"], statsD["res"], statsD["b"], statsD["rL"],
         statsD["y"]) > 1e-7:
    fail("D: implicit-path coupled state mismatch above 1e-7")
else:
    ok("implicit saddle arm closes the coupled state at CFL %.2f" % cfl0D)
N_D = 6
DX_D = 100.0 / N_D
DT_D = 0.2
A_D = math.pi * 0.25 * 0.05 * 0.05
L_D = 4.0 * DX_D
SL_D = 0.002 / (A_D * L_D)
SG_D = 0.02 * DX_D / (A_D * L_D)
FED_D = [1, 2, 3, 4]
zfD = [0.7, 0.2, 0.1]
wfD = 0.1
# the twin without the feed reports the exact pre-source state of the first
# step; the fed run must be the source mixing applied on top of it
twinD = strip_block(open(CASE_IMPLICIT, encoding="utf-8").read(), "feed")
outD_no, _, rcD_no = run(twinD, "implicit_no_feed")
maxD = 0.0
if rcD_no != 0:
    fail("D: twin without feed failed to run")
elif len(framesD) >= 2:
    framesDn = parse(outD_no)
    base = framesDn[1]["cells"]
    for i in range(N_D):
        c = framesD[1]["cells"][i]
        b = base[i]
        if i in FED_D:
            aT = b["alpha"]
            wT = b["water"]
            zT = [b["z0"], b["z1"], b["z2"]]
            mGT = b["rG"] * (1.0 - aT) * DX_D
            aNew = aT + DT_D * SL_D
            wNew = (aT * wT + DT_D * SL_D * wfD) / aNew
            zNew = [(aT * zT[j] + DT_D * SL_D * zfD[j]) / aNew
                    for j in range(3)]
            rG = (mGT + DT_D * SG_D) / ((1.0 - aNew) * DX_D)
            y0 = [framesD[0]["cells"][i]["y%d" % q] for q in range(3)]
            p_rep, _fl, _y = coupled_fixed(NAMES, zNew, T_B, rG, y0)
            maxD = max(maxD, rel(c["alpha"], aNew))
            maxD = max(maxD, abs(c["water"] - wNew) / max(wNew, 1e-12))
            for j in range(3):
                maxD = max(maxD, max_rel(c["z%d" % j], zNew[j]))
            maxD = max(maxD, max_rel(c["rG"], rG))
            maxD = max(maxD, max_rel(c["p"], p_rep))
        else:
            for key in ("alpha", "water", "z0", "z1", "z2", "rG", "p"):
                maxD = max(maxD, abs(c[key] - b[key]) / max(abs(b[key]), 1.0))
    print("  first-frame source mixing on the twin's pre-source state max rel"
          " dev %.3e (fed sections 1..4, unfed 0 and 5 included)" % maxD)
    if maxD > 1e-8:
        fail("D: first-frame source mixing mismatch above 1e-8")
    else:
        ok("first-frame source is the exact local feed mixing on the twin's"
           " pre-source state and leaves the unfed ends bit-identical")

# ---- refusals --------------------------------------------------------------
print("Refusals:")
expect_fatal("empty", replace_block(textA, "feed", "feed { }"),
             "declares no source")
expect_fatal("unknown_key",
             must_replace(textA, "liquidRate 0.02; gasRate 0.02;",
                          "liquidRate 0.02; bogus 1; gasRate 0.02;", "uk"),
             "unknown key 'bogus'")
expect_fatal("no_from_to",
             must_replace(textA, "from 0; to 10;", "from 0;", "nf"),
             "needs from and to")
expect_fatal("reversed",
             must_replace(textA, "from 0; to 10;", "from 10; to 5;", "rv"),
             "needs 0 <= from <= to")
expect_fatal("no_rates",
             must_replace(textA, "liquidRate 0.02; gasRate 0.02;", "", "nr"),
             "needs liquidRate and/or gasRate")
expect_fatal("neg_rate",
             must_replace(textA, "liquidRate 0.02;", "liquidRate -0.01;",
                          "ng"),
             "must be non-negative and finite")
expect_fatal("water_range",
             must_replace(textA, "waterFraction 0.25;",
                          "waterFraction 1.5;", "wr"),
             "must lie in [0, 1]")
expect_fatal("missing_comp",
             must_replace(textA,
                          "methane 0.3; propane 0.4; nHexane 0.3;",
                          "methane 0.3; propane 0.7;", "mc"),
             "is missing component 'nHexane'")
expect_fatal("sum_comp",
             must_replace(textA,
                          "methane 0.3; propane 0.4; nHexane 0.3;",
                          "methane 0.3; propane 0.4; nHexane 0.4;", "sc"),
             "must sum to 1 within 1e-8")
overlap_block = ("feed\n{\n    a { from 0; to 10; liquidRate 0.02;"
                 " methane 0.3; propane 0.4; nHexane 0.3; }\n"
                 "    b { from 5; to 10; liquidRate 0.01; methane 0.3;"
                 " propane 0.4; nHexane 0.3; }\n}\n")
expect_fatal("overlap", replace_block(textA, "feed", overlap_block),
             "overlap")
expect_fatal("no_cell",
             must_replace(textA, "from 0; to 10;", "from 0; to 0.5;", "nc"),
             "covers no section")
expect_fatal("comp_without_composition",
             must_replace(textC, "waterFraction 0.35;",
                          "waterFraction 0.35; methane 0.5;", "cw"),
             "unknown key 'methane'")
no_eos = (
    "fluid { rhoL 800; rhoG 20; muL 0.005; muG 1e-5; gasR 0; }\n\n"
    "pipe { length 10; diameter 0.2; roughness 1e-4; angleDeg 0;"
    " sections 2; }\n\n"
    "closure { stratified off; model wallis; slipVelocity 0; }\n\n"
    "initial { alpha 0.5; water 0; temperature 300; }\n\n"
    "boundaries { inlet { type sealed; } outlet { type sealed; } }\n\n"
    "feed { f { from 0; to 10; gasRate 0.01; } }\n\n"
    "time { dt 0.1; endTime 0.1; reportEvery 1; }\n")
expect_fatal("gas_no_eos", no_eos, "gasRate needs the gas EOS")
liq_only = no_eos.replace("gasRate 0.01;", "liquidRate 0.01;")
blob_lo, err_lo, rc_lo = run(liq_only, "liquid_no_eos")
if rc_lo != 0:
    fail("liquid-only feed without gasR should run: %s"
         % (blob_lo + err_lo)[-400:])
else:
    fr_lo = parse(blob_lo)
    A_lo = math.pi * 0.25 * 0.2 * 0.2
    a_exp = 0.5 + 0.1 * (0.01 / (A_lo * 10.0))
    if len(fr_lo) < 2 or max(abs(c["alpha"] - a_exp)
                             for c in fr_lo[1]["cells"]) > 1e-9:
        fail("liquid-only feed alpha mismatch (expected %.12g)" % a_exp)
    else:
        ok("liquid-only feed without the gas EOS adds holdup (alpha ->"
           " %.9f)" % a_exp)

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED (%d checks)" % NCHECK)
