#!/usr/bin/env python3
"""5.518 (BLACKOIL): opt-in transient black-oil closure for the 1D two-fluid
path (chflow-1d-twofluid).

usage: check_two_fluid_black_oil.py <exe> <caseSealed> <caseExchange>
       <caseLine> <caseImplicit>

With a top-level `blackOil { gasGravity; oilDensityStd; gorStd; waterCut;
waterDensity; waterViscosity; surfaceTension; relaxation?; }` block the
transient solve prices its per-cell fluid with the published black-oil
correlation set (Standing pb, Vazquez-Beggs Rs/Bo, Beggs-Robinson oil
viscosity, Lee gas viscosity, DAK Z) at the cell's section temperature:
  * cell pressure p inverts the gas EOS rhoGas(p) = p M_g/(z(p) R T) at the
    gas inventory density rhoG = mG/((1-alpha) dx);
  * the liquid density is the volume-weighted live-oil/water density;
  * the fixed-pressure boundary ghost density is rhoGas(p_b, T_b);
  * `relaxation tau > 0` drives a solution-gas point exchange on the free gas
    inventory with the implicit-Euler weight w = (dt/tau)/(1 + dt/tau),
    conserving total mass at the frozen black-oil liquid density.
The checker never calls cf_pvt: every correlation, the inversion, the exchange
and the transport replay are re-derived here from the published relations.

Part A (caseSealed.dict): sealed resting line. Every frame is the inverted
black-oil state at rhoG = 20; the state is frozen across the seal; every PVT
column matches; the twin without the block prices p = rhoG gasR T and never
prints the black-oil columns.

Part B (caseExchange.dict): sealed line with the solution-gas exchange: the
step-by-step replay of the exchange (pre-transfer state prices the weight,
post-transfer inventory prices the report), total-mass conservation at frozen
rhoL, and the solution-gas drive pressurisation.

Part C (caseLine.dict): fixed-pressure flowing line: every cell's pressure
is the inverted black-oil state at its own rG and the gas mass transport
closes with the black-oil boundary ghost densities.

Part D (caseImplicit.dict): the closure inside the six-equation implicit
saddle point at acoustic CFL > 1, plus the loud refusals.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_SEALED, CASE_EXCHANGE, CASE_LINE, CASE_IMPLICIT = [
    os.path.abspath(a) for a in sys.argv[1:6]]
TMP = tempfile.mkdtemp(prefix="chflow-blackoil-")

# ---- constants, transcribed from src/pvt/src/blackOil.cpp ------------------
K_PSI = 6894.757293168361
K_SCFSM3 = 5.614583333333333
K_MW_AIR = 28.9647
K_R = 8.314462618
P_STD = 101325.0
T_STD = 288.15
WATER_STD = 999.014
LBFT3 = 16.0184634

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


# ---- case constants --------------------------------------------------------
FLUID = dict(gg=0.65, oil=850.0, gor=120.0, wc=0.2, rhoW=1000.0, muW=1e-3)
T_CASE = 300.0
RHO_G = 20.0
ALPHA0 = 0.5
DX4 = 10.0 / 4.0
DT_S = 0.1
TAU = 1.0
w_EX = (DT_S / TAU) / (1.0 + DT_S / TAU)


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
            frames.append({"t": float(tok[1]), "cells": [], "faces": []})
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


# ============================================================== Part A ======
textA = open(CASE_SEALED, encoding="utf-8").read()
outA = run_file(CASE_SEALED)
framesA = parse(outA)
print("Part A: sealed black-oil state")
if "twoFluid blackOil:" not in outA or " bo " not in outA:
    check(False, "A: declaration line or bo column missing")
else:
    ok("declaration line and black-oil columns present")
pA = press_from_rho(FLUID, T_CASE, RHO_G)
stA = bo_state(FLUID, pA, T_CASE)
rhoLA, muLA = bo_liquid(FLUID, stA)
maxA = new_maxd()
for fr in framesA:
    for c in fr["cells"]:
        check(abs(c["rG"] - RHO_G) < 1e-12, "A: rG left 20")
        cell_matches_state(c, pA, stA, rhoLA, muLA, "A", maxA)
print("  frames %d, p %.9g Pa, bo %.6f rs %.6f rL %.6f muL %.6e muG %.6e"
      % (len(framesA), pA, stA["bo"], stA["rs"], rhoLA, muLA, stA["muGas"]))
print("  max rel dev: p %.3e rG %.3e bo %.3e rs %.3e rL %.3e muL %.3e muG %.3e"
      % (maxA["p"], maxA["rhoG"], maxA["bo"], maxA["rs"], maxA["rL"],
         maxA["muL"], maxA["muG"]))
if len(framesA) != 11:
    check(False, "A: expected 11 frames, got %d" % len(framesA))
elif max(maxA.values()) > 1e-9:
    check(False, "A: black-oil state mismatch above 1e-9")
else:
    ok("every cell/frame matches the independent black-oil state (<=1e-9)")
if abs(stA["rhoGas"] - RHO_G) > 1e-12:
    check(False, "A: inverted pressure does not reproduce rhoG")
else:
    ok("pressure inversion closes rhoGas(p) = rhoG = 20 kg/m3")
cellsA0 = [c for c in framesA[0]["cells"]]
frozen = all([c for c in fr["cells"]] == cellsA0 for fr in framesA[1:])
check(frozen, "A: sealed resting state moved across frames")
if frozen:
    ok("sealed resting state frozen across all frames")
# twin without the block: ideal gas p = rhoG gasR T, no black-oil columns
blockA = ("blackOil\n{\n    gasGravity 0.65;\n    oilDensityStd 850;\n"
          "    gorStd 120;\n    waterCut 0.2;\n    waterDensity 1000;\n"
          "    waterViscosity 1e-3;\n    surfaceTension 0.03;\n}\n")
twinA = must_replace(textA, blockA, "", "Adis")
outA_id, _, _ = run(twinA, "sealed_off")
if " bo " in outA_id or "twoFluid blackOil:" in outA_id:
    check(False, "A: twin without the block prints black-oil columns")
framesAi = parse(outA_id)
p_ideal = RHO_G * 500.0 * T_CASE
check(rel(framesAi[0]["cells"][0]["p"], p_ideal) < 1e-12,
      "A: twin without the block does not price p = rhoG gasR T")
check(abs(p_ideal - pA) / pA > 0.05,
      "A: black-oil pressure equals the ideal-gas twin")
ok("twin without the block: p = rhoG gasR T = %.6g Pa vs black-oil %.6g Pa"
   % (p_ideal, pA))

# ============================================================== Part B ======
textB = open(CASE_EXCHANGE, encoding="utf-8").read()
outB = run_file(CASE_EXCHANGE)
framesB = parse(outB)
print("Part B: solution-gas exchange closed loop")
state = {"a": ALPHA0, "mG": RHO_G * (1.0 - ALPHA0) * DX4}
maxB = new_maxd()
maxB["alpha"] = 0.0
maxB["cons"] = 0.0
pB0 = None
for k, fr in enumerate(framesB):
    if k > 0:
        rG_pre = state["mG"] / ((1.0 - state["a"]) * DX4)
        p_pre = press_from_rho(FLUID, T_CASE, rG_pre)
        st_pre = bo_state(FLUID, p_pre, T_CASE)
        rL_pre, _ = bo_liquid(FLUID, st_pre)
        wV = st_pre["free"] * rho_gas_std(FLUID) / mass_per_oil(FLUID)
        mTotal = state["mG"] + rL_pre * state["a"] * DX4
        mGEq = wV * mTotal
        dM = (mGEq - state["mG"]) * w_EX
        mG_new = state["mG"] + dM
        a_new = state["a"] - dM / (rL_pre * DX4)
        cons = abs((mG_new + rL_pre * a_new * DX4)
                   - (state["mG"] + rL_pre * state["a"] * DX4)) / mTotal
        maxB["cons"] = max(maxB["cons"], cons)
        state = {"a": a_new, "mG": mG_new}
    a_new, mG_new = state["a"], state["mG"]
    rG_new = mG_new / ((1.0 - a_new) * DX4)
    p_rep = press_from_rho(FLUID, T_CASE, rG_new)
    st_rep = bo_state(FLUID, p_rep, T_CASE)
    rL_rep, muL_rep = bo_liquid(FLUID, st_rep)
    if k == 0:
        pB0 = p_rep
    for c in fr["cells"]:
        cell_matches_state(c, p_rep, st_rep, rL_rep, muL_rep, "B", maxB)
        maxB["alpha"] = max(maxB["alpha"], rel(c["alpha"], a_new))
print("  frames %d, max rel dev: p %.3e rG %.3e bo %.3e rs %.3e rL %.3e"
      " muL %.3e muG %.3e alpha %.3e | exchange conservation %.3e"
      % (len(framesB), maxB["p"], maxB["rhoG"], maxB["bo"], maxB["rs"],
         maxB["rL"], maxB["muL"], maxB["muG"], maxB["alpha"], maxB["cons"]))
if len(framesB) != 11:
    check(False, "B: expected 11 frames, got %d" % len(framesB))
elif max(maxB["p"], maxB["rhoG"], maxB["bo"], maxB["rs"], maxB["rL"],
         maxB["muL"], maxB["muG"], maxB["alpha"]) > 1e-8:
    check(False, "B: exchange replay mismatch above 1e-8")
else:
    ok("exchange replay matches every column of every frame (<=1e-8)")
if maxB["cons"] > 1e-12:
    check(False, "B: exchange not conservative at frozen rL (%.3e)"
          % maxB["cons"])
else:
    ok("solution-gas exchange conserves total mass (<=1e-12)")
psB = [fr["cells"][0]["p"] for fr in framesB]
alphasB = [fr["cells"][0]["alpha"] for fr in framesB]
rGsB = [fr["cells"][0]["rG"] for fr in framesB]
if not (psB[-1] > psB[0] * 1.5 and alphasB[-1] < alphasB[0]
        and rGsB[-1] > rGsB[0]):
    check(False, "B: expected solution-gas drive to raise p and rG and lower"
                 " alpha")
else:
    ok("solution-gas drive: p %.4g -> %.4g Pa, rG %.3f -> %.3f, alpha %.4f ->"
       " %.4f" % (psB[0], psB[-1], rGsB[0], rGsB[-1], alphasB[0],
                  alphasB[-1]))

# ============================================================== Part C ======
textC = open(CASE_LINE, encoding="utf-8").read()
outC = run_file(CASE_LINE)
framesC = parse(outC)
print("Part C: flowing line state and gas transport")
N_C = 10
DX_C = 100.0 / N_C
DT_C = 0.02
P_IN, P_OUT = 4.0e6, 2.0e6
maxC = new_maxd()
maxC["alpha"] = 0.0
for fr in framesC:
    if len(fr["cells"]) != N_C:
        check(False, "C: bad cell count")
        break
    for c in fr["cells"]:
        rG = c["rG"]
        p = press_from_rho(FLUID, T_CASE, rG)
        st = bo_state(FLUID, p, T_CASE)
        rL, muL = bo_liquid(FLUID, st)
        cell_matches_state(c, p, st, rL, muL, "C", maxC)
        maxC["alpha"] = max(maxC["alpha"], rel(c["alpha"], ALPHA0))
print("  frames %d, max rel dev: p %.3e rG %.3e bo %.3e rs %.3e rL %.3e"
      " muL %.3e muG %.3e alpha %.3e"
      % (len(framesC), maxC["p"], maxC["rhoG"], maxC["bo"], maxC["rs"],
         maxC["rL"], maxC["muL"], maxC["muG"], maxC["alpha"]))
if len(framesC) != 16:
    check(False, "C: expected 16 frames, got %d" % len(framesC))
elif max(maxC.values()) > 1e-8:
    check(False, "C: line state mismatch above 1e-8")
else:
    ok("every cell/frame matches the inverted black-oil state (<=1e-8)")
consC = 0.0
for k in range(1, len(framesC)):
    prev, cur = framesC[k - 1], framesC[k]
    if len(cur["faces"]) != N_C + 1:
        check(False, "C: bad face count")
        break
    G = [f["G"] for f in sorted(cur["faces"], key=lambda d: d["_j"])]
    mG_prev = [prev["cells"][i]["rG"] * (1.0 - prev["cells"][i]["alpha"]) * DX_C
               for i in range(N_C)]
    mG_cur = [cur["cells"][i]["rG"] * (1.0 - cur["cells"][i]["alpha"]) * DX_C
              for i in range(N_C)]
    ghost_in = bo_state(FLUID, P_IN, T_CASE)["rhoGas"]
    ghost_out = bo_state(FLUID, P_OUT, T_CASE)["rhoGas"]
    gm = []
    for j in range(N_C + 1):
        if j == 0:
            rho_up = ghost_in if G[j] >= 0.0 else prev["cells"][0]["rG"]
        elif j == N_C:
            rho_up = prev["cells"][N_C - 1]["rG"] if G[j] >= 0.0 else ghost_out
        else:
            rho_up = prev["cells"][j - 1]["rG"] if G[j] >= 0.0 \
                else prev["cells"][j]["rG"]
        gm.append(rho_up * G[j])
    for i in range(N_C):
        exp = mG_prev[i] - DT_C * (gm[i + 1] - gm[i])
        consC = max(consC, abs(mG_cur[i] - exp) / max(abs(mG_prev[i]), 1e-12))
if consC > 1e-8:
    check(False, "C: gas transport residual %.3e above 1e-8" % consC)
else:
    ok("gas transport closes with black-oil boundary ghosts (residual %.2e)"
       % consC)
flows = [abs(f["G"]) for fr in framesC for f in fr["faces"]]
check(max(flows) > 0.0, "C: line never carried a gas flux")
ok("transport active: peak face gas volume flux %.4g m/s" % max(flows))

# ============================================================== Part D ======
print("Part D: implicit saddle point, refusals")
outD = run_file(CASE_IMPLICIT)
framesD = parse(outD)
maxD = new_maxd()
maxD["alpha"] = 0.0
for fr in framesD:
    for c in fr["cells"]:
        rG = c["rG"]
        p = press_from_rho(FLUID, T_CASE, rG)
        st = bo_state(FLUID, p, T_CASE)
        rL, muL = bo_liquid(FLUID, st)
        cell_matches_state(c, p, st, rL, muL, "D", maxD)
p0D = press_from_rho(FLUID, T_CASE, RHO_G)
dpdrho0 = dpdrho_at(FLUID, T_CASE, p0D)
a0 = math.sqrt(dpdrho0)
cfl0 = a0 * 0.2 / (100.0 / 6.0)
print("  frames %d, max rel dev: p %.3e rG %.3e bo %.3e rs %.3e rL %.3e"
      " muL %.3e muG %.3e; a0 %.2f m/s, CFL %.2f"
      % (len(framesD), maxD["p"], maxD["rhoG"], maxD["bo"], maxD["rs"],
         maxD["rL"], maxD["muL"], maxD["muG"], a0, cfl0))
if len(framesD) != 3:
    check(False, "D: expected 3 frames, got %d" % len(framesD))
elif max(maxD.values()) > 1e-8:
    check(False, "D: implicit saddle arm state mismatch above 1e-8")
else:
    ok("implicit saddle arm closes the inverted black-oil state at CFL %.2f"
       % cfl0)

# ---- refusals ----
REF = [
    ("unknown_key",
     must_replace(textA, "    gasGravity 0.65;",
                  "    gasGravity 0.65;\n    viscosity 1e-3;", "uk"),
     "unknown key"),
    ("gasGravity_zero",
     must_replace(textA, "gasGravity 0.65;", "gasGravity 0;", "gz"),
     "gasGravity must be positive"),
    ("waterCut_one",
     must_replace(textA, "waterCut 0.2;", "waterCut 1.0;", "wc"),
     "waterCut must lie in [0, 1)"),
    ("relaxation_neg",
     must_replace(textA, "    surfaceTension 0.03;",
                  "    surfaceTension 0.03;\n    relaxation -1;", "rn"),
     "relaxation must be non-negative"),
    ("no_gasR",
     must_replace(textA, "gasR 500;", "gasR 0;", "ng"),
     "needs the gas EOS"),
    ("with_composition",
     must_replace(textA, "time { dt 0.1; endTime 1.0; reportEvery 1; }",
                  "composition { methane 0.5; propane 0.5; }\n"
                  "time { dt 0.1; endTime 1.0; reportEvery 1; }", "wc"),
     "conflicts with composition"),
    ("with_massTransfer",
     must_replace(textA, "time { dt 0.1; endTime 1.0; reportEvery 1; }",
                  "massTransfer { relaxation 1.0; }\n"
                  "time { dt 0.1; endTime 1.0; reportEvery 1; }", "wm"),
     "declare a composition"),
    ("oilDensity_zero",
     must_replace(textA, "oilDensityStd 850;", "oilDensityStd 0;", "od"),
     "oilDensityStd must be positive"),
    ("acoustics_nonlinear",
     must_replace(textA, "time { dt 0.1; endTime 1.0; reportEvery 1; }",
                  "acoustics { enable true; initialGauge 1e5; nonlinear true; }\n"
                  "time { dt 0.1; endTime 1.0; reportEvery 1; }", "an"),
     "acoustics nonlinear"),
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
        ok("refused %s (%s)" % (name, needle))

print()
if FAILS:
    print("FAILED: %d check(s)" % len(FAILS))
    raise SystemExit(1)
print("ALL CHECKS PASSED (%d checks)" % NCHECK)
