#!/usr/bin/env python3
"""5.520 (BLACKVISC): black-oil viscosity feedback into the wall friction,
stratified layer and interfacial drag closures (chflow-1d-twofluid).

usage: check_two_fluid_black_visc.py <exe> <caseRate> <caseStratified>
       <caseSixEq> <caseDynamic> <caseFlow>

With `blackOil { ..., viscosityFeedback true; }` every closure that prices a
phase viscosity reads the cell's black-oil state (the same `muL` / `muG` the
black-oil report columns carry: volume-weighted live-oil/water liquid
viscosity and Lee gas viscosity at the inverted cell pressure and section
temperature) instead of the declared fluid.muL / muG:
  * homogeneous wall loss: mu_mix = alpha muL + (1-alpha) muG in Churchill;
  * separated-layer closure: each layer's Churchill law priced on its own
    black-oil phase viscosity;
  * six-equation phase rows: per-phase wall friction on each phase's black-oil
    viscosity and the liquid-disperse Schiller-Naumann drag on the black-oil
    gas viscosity (continuous phase gas);
  * pressure-driven flow: the feedback moves the solved velocity and drop.
Default off (and `viscosityFeedback false`) -> every standing output stays
byte-identical; the checker never calls cf_pvt and re-derives the whole
correlation chain, Churchill law and layer solve independently.

Part A (caseRate.dict): fixed-rate line (phaseRates vM = 1 m/s) with a holdup
front; each frame's dp closes with the Churchill mixture law on the reported
muL/muG and equals a replay with declared muL/muG only when the feedback is
off; the twin without the key keeps identical cells and prices declared mu's.
Part B (caseStratified.dict): the separated-layer solve replayed from the
reported cell state (circular-segment geometry, Churchill layers, interface
shear, bisection) closes dp; both muL and muG enter the layer law.
Part C (caseSixEq.dict): first-step closed-form replay of the explicit
six-equation momentum rows (per-phase wall friction + Schiller-Naumann drag
in the Re < 1000 branch) from the uniform initial state.
Part D (caseDynamic.dict): dynamic slip closure with gas-disperse
Schiller-Naumann drag: every step's slip replay from the previous frame's
reported state (drive on the black-oil wall-loss mixture, drag continuous
liquid phase on the black-oil muL).
Part E (caseFlow.dict): pressure-driven line where the feedback moves the
velocity and pressure drop; dp closes on the reported state every frame.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 7:
    raise SystemExit(__doc__)
EXE, CASE_RATE, CASE_STRAT, CASE_SIX, CASE_DYN, CASE_FLOW = [
    os.path.abspath(a) for a in sys.argv[1:7]]
TMP = tempfile.mkdtemp(prefix="chflow-blackvisc-")

# ---- constants, transcribed from src/pvt/src/blackOil.cpp ------------------
K_PSI = 6894.757293168361
K_SCFSM3 = 5.614583333333333
K_MW_AIR = 28.9647
K_R = 8.314462618
WATER_STD = 999.014
LBFT3 = 16.0184634

FLUID = dict(gg=0.65, oil=850.0, gor=120.0, wc=0.2, rhoW=1000.0, muW=1e-3)
DECL_MUL = 0.005
DECL_MUG = 1e-5
T_CASE = 300.0

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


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


def press_from_rho(fluid, T, rho):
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


# ---- independent closure laws ----------------------------------------------
def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


def mixture_drop(frame, dx, d, rough, mul_const=None, mug_const=None):
    """Churchill mixture wall loss over the chain, priced on the reported
    cell state (alpha, rL, rG) and either the reported muL/muG columns or the
    declared constants (the no-feedback price)."""
    vm = abs(frame["vm"])
    tot = 0.0
    rr = rough / d
    for c in frame["cells"]:
        a = c["alpha"]
        rho = a * c["rL"] + (1.0 - a) * c["rG"]
        mul = c["muL"] if mul_const is None else mul_const
        mug = c["muG"] if mug_const is None else mug_const
        mu = a * mul + (1.0 - a) * mug
        if vm > 0.0:
            re = rho * vm * d / mu
            tot += churchill(re, rr) * (dx / d) * 0.5 * rho * vm * vm
    return tot


def strat_grad(a, rhol, rhog, mul, mug, vm, d, rr, angle_deg=0.0,
               angle_tol=15.0, ifac=1.0):
    """The separated-layer solve (5.410): circular-segment geometry, Churchill
    wall shear on each layer's hydraulic diameter, smooth interface shear,
    bisection on the liquid velocity enforcing g_l == g_g."""
    pi = math.pi
    if abs(math.sin(math.radians(angle_deg))) > math.sin(
            math.radians(angle_tol)):
        return None
    if a < 1e-4 or a > 1.0 - 1e-4:
        return None
    target = 2.0 * pi * a
    lo, hi = 0.0, 2.0 * pi
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if mid - math.sin(mid) < target:
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    area = 0.25 * pi * d * d
    al = a * area
    ag = (1.0 - a) * area
    sl = 0.5 * beta * d
    sg = 0.5 * (2.0 * pi - beta) * d
    si = d * math.sin(0.5 * beta)
    dl = 4.0 * al / sl
    dg = 4.0 * ag / sg

    def grads(ul):
        ug = (vm - a * ul) / (1.0 - a)
        fl = churchill(rhol * ul * dl / mul, rr)
        tl = fl * 0.125 * rhol * ul * ul
        tg = churchill(rhog * ug * dg / mug, rr) * 0.125 * rhog * ug * ug
        du = ug - ul
        ti = churchill(rhog * abs(du) * d / mug, rr) * ifac * 0.125 * rhog * du * du
        gl = (tl * sl - ti * si) / al
        gu = (tg * sg + ti * si) / ag
        return ug, gl, gu

    _, gl0, gu0 = grads(0.0)
    _, gl1, gu1 = grads(vm)
    if not (gl0 - gu0 < 0.0) or not (gl1 - gu1 > 0.0):
        return None
    blo, bhi = 0.0, vm
    for _ in range(32):
        mid = 0.5 * (blo + bhi)
        _, glx, gux = grads(mid)
        if glx - gux > 0.0:
            bhi = mid
        else:
            blo = mid
    ul = 0.5 * (blo + bhi)
    ug, gl, gu = grads(ul)
    grad = 0.5 * (gl + gu)
    us = ug - ul
    if not (us >= 0.0 and grad > 0.0):
        return None
    return grad, us


def strat_drop(frame, dx, d, rough, mul_const=None, mug_const=None):
    vm = abs(frame["vm"])
    tot = 0.0
    live = 0
    rr = rough / d
    for c in frame["cells"]:
        a = c["alpha"]
        mul = c["muL"] if mul_const is None else mul_const
        mug = c["muG"] if mug_const is None else mug_const
        g = strat_grad(a, c["rL"], c["rG"], mul, mug, vm, d, rr)
        if g is None:
            rho = a * c["rL"] + (1.0 - a) * c["rG"]
            mu = a * mul + (1.0 - a) * mug
            if vm > 0.0:
                tot += churchill(rho * vm * d / mu, rr) * (dx / d) * 0.5 * rho * vm * vm
        else:
            live += 1
            tot += g[0] * dx
    return tot, live


# ---- runner / parser -------------------------------------------------------
def run(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s\n%s"
                         % (tag, r.returncode, r.stdout[-800:],
                            r.stderr[-800:]))
    return r.stdout, r.stderr, r.returncode


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def parse(stdout):
    frames = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "cells": [], "faces": [],
                           "strat": False})
        elif not frames:
            continue
        elif tok[0] == "stratified":
            if "sections" in line and " of " in line:
                frames[-1]["strat"] = True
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


def cells_equal(fa, fb):
    if len(fa["cells"]) != len(fb["cells"]):
        return False
    for ca, cb in zip(fa["cells"], fb["cells"]):
        if ca != cb:
            return False
    return True


def state_dev(frames, maxd):
    for fr in frames:
        for c in fr["cells"]:
            rG = c["rG"]
            if not (rG > 0.0):
                maxd["rG"] = max(maxd["rG"], abs(rG))
                continue
            p = press_from_rho(FLUID, T_CASE, rG)
            st = bo_state(FLUID, p, T_CASE)
            rL, muL = bo_liquid(FLUID, st)
            maxd["p"] = max(maxd["p"], rel(c["p"], p))
            maxd["bo"] = max(maxd["bo"], rel(c["bo"], st["bo"]))
            maxd["rs"] = max(maxd["rs"], rel(c["rs"], st["rs"]))
            maxd["rL"] = max(maxd["rL"], rel(c["rL"], rL))
            maxd["muL"] = max(maxd["muL"], rel(c["muL"], muL))
            maxd["muG"] = max(maxd["muG"], rel(c["muG"], st["muGas"]))


def new_maxd():
    return dict(p=0.0, bo=0.0, rs=0.0, rL=0.0, muL=0.0, muG=0.0, rG=0.0)


# ============================================================== Part A ======
textA = open(CASE_RATE, encoding="utf-8").read()
outA = run_file(CASE_RATE)
framesA = parse(outA)
print("Part A: fixed-rate line priced by the black-oil viscosity feedback")
if "twoFluid blackOil:" in outA and "viscosityFeedback true" in outA:
    ok("declaration line names viscosityFeedback true")
    check(True, "A: declaration")
else:
    check(False, "A: declaration line missing viscosityFeedback true")
maxA = new_maxd()
state_dev(framesA, maxA)
print("  frames %d, state max rel dev: p %.3e bo %.3e rs %.3e rL %.3e"
      " muL %.3e muG %.3e"
      % (len(framesA), maxA["p"], maxA["bo"], maxA["rs"], maxA["rL"],
         maxA["muL"], maxA["muG"]))
check(len(framesA) == 11, "A: expected 11 frames, got %d" % len(framesA))
check(max(maxA.values()) < 1e-9, "A: black-oil columns mismatch above 1e-9")
check(all(abs(fr["vm"] - 1.0) < 1e-12 for fr in framesA),
      "A: phaseRates vM left 1.0 m/s")
DX_A, D_A, ROUGH_A = 10.0 / 4.0, 0.2, 1e-4
devA = 0.0
devA_decl = 0.0
effectA = 0.0
for fr in framesA:
    dp_rep = mixture_drop(fr, DX_A, D_A, ROUGH_A)
    dp_decl = mixture_drop(fr, DX_A, D_A, ROUGH_A, DECL_MUL, DECL_MUG)
    devA = max(devA, rel(dp_rep, fr["dp"]))
    devA_decl = max(devA_decl, rel(dp_decl, fr["dp"]))
    effectA = max(effectA, rel(dp_rep, dp_decl))
print("  dp replay (reported muL/muG) max rel %.3e; declared-mu replay %.3e;"
      " feedback effect %.4f" % (devA, devA_decl, effectA))
check(devA < 1e-8, "A: dp does not close on the Churchill mixture law with"
      " the reported black-oil viscosities (%.3e)" % devA)
check(1.0 - devA_decl > 1e-3, "A: declared-mu replay is indistinguishable from"
      " the reported dp - the feedback did not move the friction")
check(effectA > 0.02, "A: black-oil viscosity feedback effect on dp below"
      " 2%% (%.4f)" % effectA)
alphas0 = sorted(c["alpha"] for c in framesA[0]["cells"])
check(alphas0[0] < 0.55 and alphas0[-1] > 0.65,
      "A: holdup front not present at t=0 (%s)" % alphas0)
# twin without the key
twinA = must_replace(textA, "\n    viscosityFeedback true;", "", "Aoff")
outA_off, _, _ = run(twinA, "rate_off")
framesA_off = parse(outA_off)
check("viscosityFeedback" not in outA_off,
      "A: twin without the key still prints a viscosityFeedback declaration")
check(len(framesA_off) == len(framesA) and all(
    cells_equal(framesA[k], framesA_off[k]) for k in range(len(framesA))),
    "A: twin without the key changed the transported cells")
offDev = 0.0
for fr in framesA_off:
    offDev = max(offDev, rel(mixture_drop(fr, DX_A, D_A, ROUGH_A,
                                          DECL_MUL, DECL_MUG), fr["dp"]))
check(offDev < 1e-8, "A: twin dp does not close on declared muL/muG (%.3e)"
      % offDev)
dpA_on = framesA[-1]["dp"]
dpA_off = framesA_off[-1]["dp"]
check(rel(dpA_on, dpA_off) > 0.02,
      "A: feedback twin end dp did not move (%.6g vs %.6g)" % (dpA_on, dpA_off))
twinA_false = must_replace(textA, "viscosityFeedback true;",
                           "viscosityFeedback false;", "Afalse")
outA_false, _, _ = run(twinA_false, "rate_false")
check(outA_false == outA_off,
      "A: viscosityFeedback false is not byte-identical to the deleted key")
ok("feedback line dp %.4f vs declared %.4f (effect %.2f%%), twin state"
   " identical" % (dpA_on, dpA_off, 100.0 * rel(dpA_on, dpA_off)))

# ============================================================== Part B ======
textB = open(CASE_STRAT, encoding="utf-8").read()
outB = run_file(CASE_STRAT)
framesB = parse(outB)
print("Part B: separated-layer closure priced by the black-oil viscosities")
check("viscosityFeedback true" in outB and "stratified sections" in outB,
      "B: declaration or stratified activity line missing")
maxB = new_maxd()
state_dev(framesB, maxB)
check(len(framesB) == 11, "B: expected 11 frames, got %d" % len(framesB))
check(max(maxB.values()) < 1e-9, "B: black-oil columns mismatch above 1e-9")
check(sum(1 for fr in framesB if fr["strat"]) >= len(framesB) - 1,
      "B: stratified closure did not report live sections every step")
devB = 0.0
devB_decl = 0.0
devB_mug = 0.0
devB_mul = 0.0
effectB = 0.0
liveB = 0
for fr in framesB:
    dp_rep, live = strat_drop(fr, DX_A, D_A, ROUGH_A)
    dp_decl, _ = strat_drop(fr, DX_A, D_A, ROUGH_A, DECL_MUL, DECL_MUG)
    dp_mug, _ = strat_drop(fr, DX_A, D_A, ROUGH_A, None, DECL_MUG)
    dp_mul, _ = strat_drop(fr, DX_A, D_A, ROUGH_A, DECL_MUL, None)
    liveB += live
    devB = max(devB, rel(dp_rep, fr["dp"]))
    devB_decl = max(devB_decl, rel(dp_decl, fr["dp"]))
    effectB = max(effectB, rel(dp_rep, dp_decl))
    devB_mug = max(devB_mug, rel(dp_rep, dp_mug))
    devB_mul = max(devB_mul, rel(dp_rep, dp_mul))
print("  frames %d, live layers %d/%d, strat replay max rel %.3e; declared %s;"
      " gas-mu sensitivity %.3e, liquid-mu sensitivity %.3e"
      % (len(framesB), liveB, 4 * len(framesB), devB,
         "%.3e" % devB_decl, devB_mug, devB_mul))
check(liveB == 4 * len(framesB),
      "B: not every cell was on the live layer branch (%d/%d)"
      % (liveB, 4 * len(framesB)))
check(devB < 1e-8, "B: dp does not close on the stratified solve with the"
      " reported black-oil viscosities (%.3e)" % devB)
check(1.0 - devB_decl > 1e-3,
      "B: declared-mu stratified replay matches the reported dp")
check(devB_mug > 1e-5,
      "B: the layer dp is insensitive to the gas viscosity choice (%.3e)"
      % devB_mug)
check(devB_mul > 1e-3,
      "B: the layer dp is insensitive to the liquid viscosity choice (%.3e)"
      % devB_mul)
check(effectB > 0.02, "B: feedback effect on the layer dp below 2%% (%.4f)"
      % effectB)
twinB = must_replace(textB, "\n    viscosityFeedback true;", "", "Boff")
outB_off, _, _ = run(twinB, "strat_off")
framesB_off = parse(outB_off)
check(len(framesB_off) == len(framesB), "B: twin frame count differs")
alpha_move = max(abs(a["alpha"] - b["alpha"])
                 for fa, fb in zip(framesB, framesB_off)
                 for a, b in zip(fa["cells"], fb["cells"]))
check(alpha_move > 1e-9,
      "B: feedback did not reach the transported holdup through the layer"
      " slip (max alpha move %.3e)" % alpha_move)
devB_off = 0.0
for fr in framesB_off:
    dp_decl, _ = strat_drop(fr, DX_A, D_A, ROUGH_A, DECL_MUL, DECL_MUG)
    devB_off = max(devB_off, rel(dp_decl, fr["dp"]))
check(devB_off < 1e-8, "B: twin dp does not close on declared muL/muG (%.3e)"
      % devB_off)
ok("stratified dp %.5f vs declared %.5f (effect %.2f%%), both muL and muG"
   " choose the layer drop"
   % (framesB[-1]["dp"], framesB_off[-1]["dp"],
      100.0 * rel(framesB[-1]["dp"], framesB_off[-1]["dp"])))

# ============================================================== Part C ======
textC = open(CASE_SIX, encoding="utf-8").read()
outC = run_file(CASE_SIX)
framesC = parse(outC)
print("Part C: six-equation phase friction and droplet drag")
check("viscosityFeedback true" in outC and "sixEquation:" in outC,
      "C: declaration or sixEquation line missing")
maxC = new_maxd()
state_dev(framesC, maxC)
check(len(framesC) == 5, "C: expected 5 frames, got %d" % len(framesC))
check(max(maxC.values()) < 1e-9, "C: black-oil columns mismatch above 1e-9")
c0 = framesC[0]["cells"][0]
uniform0 = all(all(c[k] == c0[k] for k in c if k != "_i")
               for c in framesC[0]["cells"])
check(uniform0, "C: initial frame is not uniform")
check(abs(c0["uG"] - 2.0) < 1e-12 and abs(c0["uL"] - 1.0) < 1e-12,
      "C: initial phase velocities are not uG0=2/uL0=1")
DX_C, D_C, ROUGH_C, DT_C = 10.0 / 4.0, 0.2, 1e-4, 0.05
RR_C = ROUGH_C / D_C
DB_C = 2e-4


def six_step_replay(a, rhoG, rhoL, mul, mug, oldG, oldL, drag_mu):
    ag = 1.0 - a

    def pf(rho, mu, u):
        v = abs(u)
        if v == 0.0:
            return 0.0
        return churchill(rho * v * D_C / mu, RR_C) * 0.5 * rho * v * u / D_C

    rGf = pf(rhoG, mug, oldG)
    rLf = pf(rhoL, mul, oldL)
    absS = abs(oldG - oldL)
    rhoC = rhoG
    alphaD = a
    re = rhoC * absS * DB_C / drag_mu
    if re <= 0.0:
        cd = 0.0
    elif re < 1000.0:
        cd = 24.0 / re * (1.0 + 0.15 * re ** 0.687)
    else:
        cd = 0.44
    C = 0.375 * cd * rhoC * alphaD / DB_C
    if C <= 0.0:
        C = 2.0
    K = C * absS
    mG = ag * rhoG / DT_C
    mL = a * rhoL / DT_C
    dpdx = 0.0
    grav = 0.0
    bG = mG * oldG - ag * (dpdx + rhoG * grav + rGf)
    bL = mL * oldL - a * (dpdx + rhoL * grav + rLf)
    det = mG * mL + K * (mG + mL)
    uG = ((mL + K) * bG + K * bL) / det
    uL = (K * bG + (mG + K) * bL) / det
    vm = (ag * rhoG * uG + a * rhoL * uL) / (ag * rhoG + a * rhoL)
    return uG, uL, vm, C, re


uGC, uLC, vmC, CC, reC = six_step_replay(
    c0["alpha"], c0["rG"], c0["rL"], c0["muL"], c0["muG"], c0["uG"], c0["uL"],
    c0["muG"])
uG_decl, uL_decl, _, _, _ = six_step_replay(
    c0["alpha"], c0["rG"], c0["rL"], DECL_MUL, DECL_MUG, c0["uG"], c0["uL"],
    DECL_MUG)
c1 = framesC[1]["cells"][0]
devC_uG = rel(c1["uG"], uGC)
devC_uL = rel(c1["uL"], uLC)
devC_vm = rel(framesC[1]["vm"], vmC)
print("  step-1 replay uG %.12g uL %.12g vm %.12g; reported dev %.3e/%.3e/%.3e;"
      " drag Re %.1f C %.3f" % (uGC, uLC, vmC, devC_uG, devC_uL, devC_vm,
                                reC, CC))
check(devC_uG < 1e-9 and devC_uL < 1e-9 and devC_vm < 1e-9,
      "C: six-equation first-step replay mismatch (uG %.3e uL %.3e vm %.3e)"
      % (devC_uG, devC_uL, devC_vm))
check(0.0 < reC < 1000.0,
      "C: expected the Schiller-Naumann Re<1000 branch (Re=%.1f)" % reC)
check(rel(uGC, uG_decl) > 1e-4,
      "C: phase velocity insensitive to the black-oil viscosity choice"
      " (%.3e)" % rel(uGC, uG_decl))
# every frame's reported dp closes on the mixture Churchill law
devC_dp = 0.0
for fr in framesC:
    devC_dp = max(devC_dp, rel(mixture_drop(fr, DX_C, D_C, ROUGH_C), fr["dp"]))
check(devC_dp < 1e-8, "C: reported dp does not close with reported muL/muG"
      " (%.3e)" % devC_dp)
# twin without the key: frame-1 replay on declared mu
twinC = must_replace(textC, "\n    viscosityFeedback true;", "", "Coff")
outC_off, _, _ = run(twinC, "six_off")
framesC_off = parse(outC_off)
t0off = framesC_off[0]["cells"][0]
uG_off, uL_off, vm_off, _, _ = six_step_replay(
    t0off["alpha"], t0off["rG"], t0off["rL"], DECL_MUL, DECL_MUG,
    t0off["uG"], t0off["uL"], DECL_MUG)
t1off = framesC_off[1]["cells"][0]
check(rel(t1off["uG"], uG_off) < 1e-9 and rel(t1off["uL"], uL_off) < 1e-9
      and rel(framesC_off[1]["vm"], vm_off) < 1e-9,
      "C: twin first-step replay on declared muL/muG mismatch")
check(rel(c1["uG"], t1off["uG"]) > 1e-4,
      "C: feedback twin phase velocity did not move (%.3e)"
      % rel(c1["uG"], t1off["uG"]))
ok("step-1 uG %.10f vs declared %.10f (rel %.2e), drag Re %.1f on the"
   " black-oil gas viscosity" % (c1["uG"], t1off["uG"],
                                 rel(c1["uG"], t1off["uG"]), reC))

# ============================================================== Part D ======
textDY = open(CASE_DYN, encoding="utf-8").read()
outDY = run_file(CASE_DYN)
framesDY = parse(outDY)
print("Part D: dynamic slip closure with bubbly Schiller-Naumann drag")
check("viscosityFeedback true" in outDY, "D: declaration line missing")
maxDY = new_maxd()
state_dev(framesDY, maxDY)
check(len(framesDY) == 11, "D: expected 11 frames, got %d" % len(framesDY))
check(max(maxDY.values()) < 1e-9, "D: black-oil columns mismatch above 1e-9")
DX_DY, D_DY, ROUGH_DY, DT_DY = 10.0 / 4.0, 0.2, 1e-4, 0.05
RR_DY = ROUGH_DY / D_DY
DB_DY = 0.001
RHO_L_DECL = 900.0  # dragRefDensity default in the gas-disperse branch


def slip_replay(prev, mul_const=None, mug_const=None):
    vm = 1.0
    out = []
    for c in prev["cells"]:
        a = c["alpha"]
        ag = 1.0 - a
        rhoG = c["rG"]
        rhoL = c["rL"]
        mul = c["muL"] if mul_const is None else mul_const
        mug = c["muG"] if mug_const is None else mug_const
        rho_m = a * rhoL + ag * rhoG
        mu = a * mul + ag * mug
        loss = churchill(rho_m * vm * D_DY / mu, RR_DY) * (DX_DY / D_DY) \
            * 0.5 * rho_m * vm * vm
        inv = 1.0 / rhoG - 1.0 / rhoL
        ks = 1.0 + a * ag * (rhoG - rhoL) ** 2 / (rhoL * rhoG)
        drive = inv * (loss / DX_DY)
        Dd = 1.0 / (rhoL * a) + 1.0 / (rhoG * ag)
        old = c["s"]
        # gas-disperse branch: continuous phase is the (declared) liquid
        re = RHO_L_DECL * abs(old) * DB_DY / mul
        if re <= 0.0:
            cd = 0.0
        elif re < 1000.0:
            cd = 24.0 / re * (1.0 + 0.15 * re ** 0.687)
        else:
            cd = 0.44
        C = 0.375 * cd * RHO_L_DECL * ag / DB_DY
        if C <= 0.0:
            C = 2.0
        rate = C * abs(old) * Dd / ks
        s_new = (old / DT_DY + drive / ks) / (1.0 / DT_DY + rate)
        out.append(s_new)
    return out


devDY = 0.0
devDY_decl = 0.0
moveDY = 0.0
for k in range(1, len(framesDY)):
    pred = slip_replay(framesDY[k - 1])
    pred_decl = slip_replay(framesDY[k - 1], DECL_MUL, DECL_MUG)
    for j, c in enumerate(framesDY[k]["cells"]):
        devDY = max(devDY, rel(c["s"], pred[j]))
        moveDY = max(moveDY, rel(pred[j], pred_decl[j]))
print("  slip replay max rel %.3e; declared-mu slip move %.3e"
      % (devDY, moveDY))
check(devDY < 1e-8, "D: dynamic slip does not close on the black-oil priced"
      " drive and drag (%.3e)" % devDY)
check(moveDY > 1e-3, "D: slip insensitive to the black-oil liquid viscosity"
      " (%.3e)" % moveDY)
devDY_dp = 0.0
for fr in framesDY:
    devDY_dp = max(devDY_dp, rel(mixture_drop(fr, DX_DY, D_DY, ROUGH_DY),
                                 fr["dp"]))
check(devDY_dp < 1e-8, "D: reported dp does not close with reported muL/muG"
      " (%.3e)" % devDY_dp)
twinDY = must_replace(textDY, "\n    viscosityFeedback true;", "", "Doff")
outDY_off, _, _ = run(twinDY, "dyn_off")
framesDY_off = parse(outDY_off)
pred_off = slip_replay(framesDY_off[0], DECL_MUL, DECL_MUG)
check(all(rel(c["s"], pred_off[j]) < 1e-8
          for j, c in enumerate(framesDY_off[1]["cells"])),
      "D: twin first-step slip does not close on declared muL/muG")
slip_move_twin = max(
    rel(a["s"], b["s"]) for fa, fb in zip(framesDY, framesDY_off)
    for a, b in zip(fa["cells"], fb["cells"]))
check(slip_move_twin > 1e-3,
      "D: feedback twin slip did not move (%.3e)" % slip_move_twin)
ok("dynamic slip max move %.2e on the black-oil liquid viscosity"
   % moveDY)

# ============================================================== Part E ======
textD = open(CASE_FLOW, encoding="utf-8").read()
outD = run_file(CASE_FLOW)
framesD = parse(outD)
print("Part E: pressure-driven flow moved by the viscosity feedback")
check("viscosityFeedback true" in outD, "E: declaration line missing")
maxD = new_maxd()
state_dev(framesD, maxD)
check(len(framesD) == 11, "E: expected 11 frames, got %d" % len(framesD))
check(max(maxD.values()) < 1e-9, "E: black-oil columns mismatch above 1e-9")
DX_D, D_D, ROUGH_D = 100.0 / 10.0, 0.1, 0.0
devD = 0.0
for fr in framesD:
    devD = max(devD, rel(mixture_drop(fr, DX_D, D_D, ROUGH_D), fr["dp"]))
check(devD < 1e-8, "E: pressure-driven dp does not close on the reported"
      " state with reported muL/muG (%.3e)" % devD)
twinD = must_replace(textD, "\n    viscosityFeedback true;", "", "Doff")
outD_off, _, _ = run(twinD, "flow_off")
framesD_off = parse(outD_off)
offDevD = 0.0
for fr in framesD_off:
    offDevD = max(offDevD, rel(mixture_drop(fr, DX_D, D_D, ROUGH_D,
                                            DECL_MUL, DECL_MUG), fr["dp"]))
check(offDevD < 1e-8, "E: twin dp does not close on declared muL/muG (%.3e)"
      % offDevD)
vm_on = framesD[-1]["vm"]
vm_off = framesD_off[-1]["vm"]
dp_on = framesD[-1]["dp"]
dp_off = framesD_off[-1]["dp"]
print("  end vm %.9f (on) vs %.9f (off), dp %.4f vs %.4f, dp effect %.2f%%"
      % (vm_on, vm_off, dp_on, dp_off, 100.0 * rel(dp_on, dp_off)))
check(rel(dp_on, dp_off) > 0.20,
      "E: feedback pressure-drop effect below 20%% (%.4f)"
      % rel(dp_on, dp_off))
check(vm_on < vm_off and rel(vm_on, vm_off) > 1e-5,
      "E: higher black-oil liquid viscosity did not slow the solved flow"
      " (vm %.9g vs %.9g)" % (vm_on, vm_off))
# static sealed line: no flow, no friction, feedback changes nothing
sealed = must_replace(
    textD,
    "boundaries\n{\n    inlet  { type fixedPressure; p 2.5e6; alpha 0.5;"
    " temperature 300; }\n    outlet { type fixedPressure; p 2.4e6; alpha 0.5;"
    " temperature 300; }\n}",
    "boundaries { inlet { type sealed; } outlet { type sealed; } }", "Dseal")
outS_on, _, _ = run(sealed, "seal_on")
outS_off, _, _ = run(must_replace(sealed, "\n    viscosityFeedback true;", "",
                                  "Soff"), "seal_off")
framesS_on = parse(outS_on)
framesS_off = parse(outS_off)
check(len(framesS_on) == len(framesS_off) and all(
    framesS_on[k]["vm"] == 0.0 and framesS_on[k]["dp"] == 0.0
    and cells_equal(framesS_on[k], framesS_off[k])
    for k in range(len(framesS_on))),
    "E: sealed static line was moved by the feedback")
ok("pressure-driven end dp %.4f vs %.4f; sealed line identical" % (dp_on,
                                                                  dp_off))

# ---- refusals --------------------------------------------------------------
REF = [
    ("bad_word",
     must_replace(textA, "viscosityFeedback true;",
                  "viscosityFeedback yes;", "bw"),
     "must be true or false"),
    ("power_law",
     must_replace(textA,
                  "fluid { rhoL 900; rhoG 20; muL 0.005; muG 1e-5;"
                  " gasR 500; }",
                  "fluid { rhoL 900; rhoG 20; muL 0.005; muG 1e-5;"
                  " gasR 500; flowIndex 0.5; consistency 0.1; }", "pl"),
     "power-law flowIndex"),
    ("with_emulsion",
     must_replace(textA, "blackOil\n{",
                  "emulsion { model brinkman; muWater 1e-3; }\n"
                  "blackOil\n{", "em"),
     "conflicts with emulsion"),
]
for name, text, needle in REF:
    blob, err, rc = run(text, "refuse_" + name, expect_zero=False)
    msg = (blob + "\n" + err).lower()
    if rc == 0:
        check(False, "refusal %s: succeeded instead of refusing" % name)
    elif needle.lower() not in msg:
        check(False, "refusal %s: expected %r in %s" % (name, needle,
                                                        msg[-400:]))
    else:
        check(True, "refused %s (%s)" % (name, needle))
        ok("refused %s (%s)" % (name, needle))

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED (%d checks)" % NCHECK)
