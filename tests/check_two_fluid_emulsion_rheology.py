#!/usr/bin/env python3
"""Verification of the emulsion constitutive closure (5.531 EMULRHEO).

usage: check_two_fluid_emulsion_rheology.py <exe> <caseYield.dict> <caseSolids.dict>

`emulsion{ rheology { ... } }` adds three opt-in sub-models on top of the
5.526 Krieger-Dougherty mixing viscosity:
  * yield: tau_y = yieldStress * ((phi_eff - yieldThreshold) /
                                  (packingLimit - yieldThreshold))^yieldExponent
    for phi_eff above the percolation threshold (0 below), added with the
    liquid share alpha to the wall stress and the static hold threshold;
  * viscoelastic: a Maxwell elastic wall stress tau_e per section, frozen at
    the start of the step for the friction solve and updated by implicit Euler
      tau_e_new = (tau_e_old + G gamma_new dt) / (1 + dt/lambda),
      gamma_new = 8 |vM_new| / D;
  * solids: precipitated solid volume fraction s of the liquid relaxing by
      s_eq(T) = clamp(slope (onset - T), 0, cap)
      s_new = (s_old + dt rate s_eq(T_new)) / (1 + dt rate)
    and joining the dispersed fraction: phi_eff = phi_d(water cut) + s in
    both the KD viscosity and the yield law.

The checker does not trust the kernel: it replays every law, the two state
recurrences, the wall-stress momentum residual (Churchill on the old state,
frozen tau_e) and the reported dp sum from the report columns alone, across
the two declared decks plus parameter / sub-model / inversion variants, the
held-column latch, the `enable false` byte-identical twin, the legacy
emulsion deck, and a battery of loud refusals.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE_Y = os.path.abspath(sys.argv[2])
CASE_S = os.path.abspath(sys.argv[3])
HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp(prefix="chflow-emulrheo-")

# declared constants of caseYield.dict
RY = dict(rhoL=900.0, rhoG=20.0, muL=0.02, muG=1e-5, muW=0.001,
          pack=0.74, eta=2.5, y0=100.0, phi0=0.1, m=2.0,
          G=0.3, lam=0.5, D=0.02, L=20.0, n=20, dx=1.0, dt=0.02,
          drive=4e5, alpha0=0.5, water0=0.4)
# declared constants of caseSolids.dict
RS = dict(rhoL=900.0, rhoG=20.0, muL=0.02, muG=1e-5, muW=0.001,
          pack=0.74, eta=2.5, y0=100.0, phi0=0.1, m=2.0,
          onset=310.0, slope=0.004, cap=0.2, rate=0.2, s0=0.02,
          D=0.02, L=10.0, n=10, dx=1.0, dt=1.0, alpha0=1.0, water0=0.35)


def parse(out):
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "cells": []})
        elif tok[0] == "cell" and frames:
            c = {}
            i = 2
            while i + 1 < len(tok):
                c[tok[i]] = float(tok[i + 1])
                i += 2
            frames[-1]["cells"].append(c)
    return frames


def churchill(re):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9
    a = math.pow(2.457 * math.log(1.0 / a1), 16.0)
    b = math.pow(37530.0 / re, 16.0)
    return 8.0 * math.pow(math.pow(8.0 / re, 12.0)
                          + math.pow(a + b, -1.5), 1.0 / 12.0)


def mu_kd(phi, solid, p, inv=False, cut=0.5):
    mu_c, phi_d = p["muL"], phi
    if inv and phi >= cut:
        mu_c, phi_d = p["muW"], 1.0 - phi
    phie = phi_d + solid
    if not phie < p["pack"]:
        raise ValueError("packing")
    return mu_c * (1.0 - phie / p["pack"]) ** (-p["eta"] * p["pack"])


def yield_law(phi, solid, p, inv=False, cut=0.5, y0=None, phi0=None, m=None):
    mu_c_unused = None  # keep the signature symmetric with mu_kd
    del mu_c_unused
    y0 = p["y0"] if y0 is None else y0
    phi0 = p["phi0"] if phi0 is None else phi0
    m = p["m"] if m is None else m
    phi_d = 1.0 - phi if (inv and phi >= cut) else phi
    phie = phi_d + solid
    if not phie > phi0:
        return 0.0
    return y0 * ((phie - phi0) / (p["pack"] - phi0)) ** m


def cell_friction(a, v, mu_e, tau_y, tau_e, p):
    """|dp| per cell [Pa]: the kernel's non-Newtonian wall branch on the
    frozen state (tau_e from the step start) at trial velocity magnitude v."""
    if v == 0.0:
        return 0.0
    d = p["D"]
    rho = a * p["rhoL"] + (1.0 - a) * p["rhoG"]
    gamma = 8.0 * v / d
    tau = (a * mu_e * gamma + (1.0 - a) * p["muG"] * gamma
           + a * tau_y + a * tau_e)
    mu_eff = tau / gamma
    re = rho * v * d / mu_eff
    if re < 1e-9:
        return 4.0 * (p["dx"] / d) * tau
    return churchill(re) * (p["dx"] / d) * 0.5 * rho * v * v


def friction_sum(cell, v, p, inv=False, cut=0.5, tau_e=None,
                 y0=None, phi0=None, m=None, solid=None):
    a = cell["alpha"]
    w = cell["water"]
    s = cell.get("solid", 0.0) if solid is None else solid
    mu_e = mu_kd(w, s, p, inv, cut)
    ty = yield_law(w, s, p, inv, cut, y0=y0, phi0=phi0, m=m)
    te = 0.0 if tau_e is None else tau_e
    fr = cell_friction(a, abs(v), mu_e, ty, te, p)
    return fr if v >= 0 else -fr


def replay_dp(frames, p, inv=False, cut=0.5, y0=None, phi0=None, m=None):
    worst = 0.0
    for f in frames:
        v = f["vm"]
        want = sum(friction_sum(c, v, p, inv, cut,
                                tau_e=c.get("tauE", 0.0),
                                y0=y0, phi0=phi0, m=m)
                   for c in f["cells"])
        worst = max(worst, abs(f["dp"] - want))
    return worst


def replay_momentum(frames, p, inv=False, cut=0.5, y0=None, phi0=None,
                    m=None, tau_e=True):
    """Relative residual of the kernel's momentum row at each reported frame:
      rhoBar L (v_new - v_old)/dt + sum loss_i(old state, v_new) - drive,
    with the old alpha/water/solid/tau_e (previous frame) and the new v."""
    worst = 0.0
    for k in range(1, len(frames)):
        f0, f1 = frames[k - 1], frames[k]
        v0, v1 = f0["vm"], f1["vm"]
        rho_bar = sum(c["alpha"] * p["rhoL"]
                      + (1.0 - c["alpha"]) * p["rhoG"]
                      for c in f0["cells"]) / len(f0["cells"])
        fr = 0.0
        for c in f0["cells"]:
            te = c["tauE"] if (tau_e and "tauE" in c) else 0.0
            fr += friction_sum(c, v1, p, inv, cut, tau_e=te,
                               y0=y0, phi0=phi0, m=m)
        inertia = rho_bar * p["L"] * (v1 - v0) / p["dt"]
        res = inertia + fr - p["drive"]
        scale = max(abs(p["drive"]), abs(inertia), abs(fr), 1.0)
        worst = max(worst, abs(res) / scale)
    return worst


def replay_elastic(frames, p, G=None, lam=None):
    G = p["G"] if G is None else G
    lam = p["lam"] if lam is None else lam
    worst = 0.0
    for k in range(1, len(frames)):
        v1 = frames[k]["vm"]
        gamma = 8.0 * abs(v1) / p["D"]
        for c0, c1 in zip(frames[k - 1]["cells"], frames[k]["cells"]):
            want = (c0["tauE"] + G * gamma * p["dt"]) / (1.0 + p["dt"] / lam)
            worst = max(worst, abs(c1["tauE"] - want))
    return worst


def replay_solids(frames, p, slope=None, rate=None, cap=None):
    slope = p["slope"] if slope is None else slope
    rate = p["rate"] if rate is None else rate
    cap = p["cap"] if cap is None else cap
    worst = 0.0
    for k in range(1, len(frames)):
        for c0, c1 in zip(frames[k - 1]["cells"], frames[k]["cells"]):
            drive = slope * (p["onset"] - c1["T"])
            seq = min(max(drive, 0.0), cap)
            want = (c0["solid"] + p["dt"] * rate * seq) / (1.0 + p["dt"] * rate)
            worst = max(worst, abs(c1["solid"] - want))
    return worst


def replay_columns(frames, p, inv=False, cut=0.5, y0=None, phi0=None,
                   m=None, want_tau=True, want_te=True, want_solid=True):
    w_mu = w_ty = 0.0
    for f in frames:
        for c in f["cells"]:
            s = c.get("solid", 0.0)
            mu_want = mu_kd(c["water"], s, p, inv, cut)
            w_mu = max(w_mu, abs(c["muEff"] / mu_want - 1.0))
            if want_tau:
                ty = yield_law(c["water"], s, p, inv, cut,
                               y0=y0, phi0=phi0, m=m)
                w_ty = max(w_ty, abs(c["tauY"] - ty))
    return w_mu, w_ty


def header_values(out):
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if tok[:3] == ["twoFluid", "emulsion", "rheology:"]:
            vals = {}
            i = 3
            while i < len(tok):
                if tok[i] == "solids":
                    i += 1
                    continue
                if i + 1 < len(tok):
                    try:
                        vals[tok[i]] = float(tok[i + 1])
                        i += 2
                        continue
                    except ValueError:
                        pass
                i += 1
            return vals
    return None


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    open(path, "w").write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


srcY = open(CASE_Y).read()
srcS = open(CASE_S).read()
fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def strip_block(text, name):
    m = re.search(r"(?m)^[ \t]*" + name + r"\s*\n[ \t]*\{", text)
    assert m is not None, name
    start = m.start()
    i = text.index("{", m.start())
    depth = 0
    end = None
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                end = j + 1
                break
    assert end is not None
    while end < len(text) and text[end] in "\r\n":
        end += 1
    return text[:start] + text[end:]


def strip_lines(text, *needles):
    for n in needles:
        pat = re.compile(r"(?m)^[ \t]*" + re.escape(n) + r".*\n")
        assert pat.search(text), n
        text = pat.sub("", text, count=1)
    return text


def mk(text, pairs):
    for a, b in pairs:
        assert a in text, a
        text = text.replace(a, b, 1)
    return text


# ---- A. yield + viscoelastic deck -----------------------------------------
rcA, outA = run_text(srcY, "A_base")
check("A: declared yield+viscoelastic deck exits 0", rcA == 0, outA[-300:])
frA = parse(outA)
check("A: 51 frames x 20 cells parsed",
      len(frA) == 51 and all(len(f["cells"]) == 20 for f in frA),
      f"frames={len(frA)} cells={len(frA[0]['cells']) if frA else 0}")
hdrA = header_values(outA)
check("A: header names the declared yield and viscoelastic coefficients",
      hdrA is not None
      and abs(hdrA.get("yieldStress", -1) - RY["y0"]) < 1e-12
      and abs(hdrA.get("yieldThreshold", -1) - RY["phi0"]) < 1e-12
      and abs(hdrA.get("yieldExponent", -1) - RY["m"]) < 1e-12
      and abs(hdrA.get("elasticModulus", -1) - RY["G"]) < 1e-12
      and abs(hdrA.get("relaxationTime", -1) - RY["lam"]) < 1e-12
      and "solids" not in hdrA, str(hdrA))
c0 = frA[0]["cells"][0]
check("A: the t=0 frame reports tauE 0 and the declared columns only",
      "tauY" in c0 and "tauE" in c0 and "solid" not in c0
      and c0["tauE"] == 0.0)
w_mu, w_ty = replay_columns(frA, RY)
check(f"A: muEff matches KD(water cut) at every cell/frame (max rel {w_mu:.2e})",
      w_mu <= 2e-11, f"{w_mu:.3e}")
check(f"A: tauY matches the percolating yield law at every cell/frame "
      f"(max abs {w_ty:.2e})", w_ty <= 1e-9, f"{w_ty:.3e}")
check("A: tauY is strictly positive and below yieldStress at phi_eff=0.40",
      0.0 < c0["tauY"] < RY["y0"]
      and abs(c0["tauY"] - yield_law(0.4, 0.0, RY)) <= 1e-9)
w_el = replay_elastic(frA, RY)
check(f"A: tauE follows the implicit Maxwell recurrence (max abs {w_el:.2e})",
      w_el <= 1e-8, f"{w_el:.3e}")
w_mom = replay_momentum(frA, RY)
check(f"A: momentum residual closes on frozen tau_e and old holdup "
      f"(max rel {w_mom:.2e})", w_mom <= 2e-9, f"{w_mom:.3e}")
w_dp = replay_dp(frA, RY)
check(f"A: reported dp equals the wall-stress sum at the frame state "
      f"(max abs {w_dp:.2e})", w_dp <= 1e-2, f"{w_dp:.3e}")
vmA = [f["vm"] for f in frA]
teA = [f["cells"][0]["tauE"] for f in frA]
g_end = 8.0 * abs(vmA[-1]) / RY["D"]
check("A: the pressure drive moves the column from rest", vmA[0] == 0.0
      and vmA[-1] > 0.5 and max(vmA) > 1.0)
check("A: tauE builds from zero toward the Maxwell steady stress G lambda gamma",
      teA[0] == 0.0 and teA[-1] > 0.5 * RY["G"] * RY["lam"] * g_end
      and teA[-1] < 1.5 * RY["G"] * RY["lam"] * g_end,
      f"tauE={teA[-1]:.4g} steady={RY['G']*RY['lam']*g_end:.4g}")
check("A: the column decelerates as tauE builds (peak before final)",
      max(vmA) > vmA[-1] * 1.2, f"peak={max(vmA):.4g} end={vmA[-1]:.4g}")

# ---- B. twin without the rheology block: old path, higher terminal speed ---
twinY = strip_block(srcY, "rheology")
rcT, outT = run_text(twinY, "B_twin")
check("B: twin without the rheology block exits 0", rcT == 0, outT[-300:])
frT = parse(outT)
check("B: twin header carries no rheology line and cells carry no new keys",
      "twoFluid emulsion rheology:" not in outT
      and all("tauY" not in c and "tauE" not in c and "solid" not in c
              for f in frT for c in f["cells"]))
check("B: twin still reports the same KD muEff at the same water cut",
      all(abs(c["muEff"] - frA[0]["cells"][0]["muEff"]) <= 1e-15
          for f in frT for c in f["cells"]))
check("B: the yield+elastic closure slows the line relative to the twin",
      frA[-1]["vm"] < 0.5 * frT[-1]["vm"],
      f"{frA[-1]['vm']:.4g} vs {frT[-1]['vm']:.4g}")

# ---- C. enable false is byte-identical to deleting the block --------------
falseY = mk(srcY, [("    rheology\n    {\n",
                    "    rheology\n    {\n        enable false;\n")])
rcF, outF = run_text(falseY, "C_false")
check("C: rheology enable false exits 0", rcF == 0, outF[-300:])
check("C: rheology enable false is byte-identical to the deleted block",
      rcF == 0 and outF == outT)

# ---- D. sub-model variants: yield only / elastic only ---------------------
yieldOnly = strip_lines(srcY, "elasticModulus 0.3;", "relaxationTime 0.5;")
rcY, outYO = run_text(yieldOnly, "D_yield_only")
check("D: yield-only variant exits 0", rcY == 0, outYO[-300:])
frYO = parse(outYO)
cYO = frYO[0]["cells"][0]
check("D: yield-only reports tauY and no tauE column",
      "tauY" in cYO and "tauE" not in cYO and "solid" not in cYO)
w_mu, w_ty = replay_columns(frYO, RY, want_te=False)
w_mom = replay_momentum(frYO, RY)
w_dp = replay_dp(frYO, RY)
check(f"D: yield-only muEff/tauY/momentum/dp replay "
      f"({w_mu:.2e}, {w_ty:.2e}, {w_mom:.2e}, {w_dp:.2e})",
      w_mu <= 2e-11 and w_ty <= 1e-9 and w_mom <= 2e-9 and w_dp <= 1e-2)
check("D: yield-only still moves and ends faster than the viscoelastic deck",
      frYO[-1]["vm"] > frA[-1]["vm"] * 1.2,
      f"{frYO[-1]['vm']:.4g} vs {frA[-1]['vm']:.4g}")

elOnly = strip_lines(srcY, "yieldStress 100;", "yieldThreshold 0.1;",
                     "yieldExponent 2.0;")
rcE, outEO = run_text(elOnly, "D_elastic_only")
check("D: viscoelastic-only variant exits 0", rcE == 0, outEO[-300:])
frEO = parse(outEO)
cEO = frEO[0]["cells"][0]
check("D: viscoelastic-only reports tauE and no tauY column",
      "tauE" in cEO and "tauY" not in cEO and "solid" not in cEO)
w_mu, _ = replay_columns(frEO, RY, want_tau=False)
w_el = replay_elastic(frEO, RY)
w_mom = replay_momentum(frEO, RY, y0=0.0)
w_dp = replay_dp(frEO, RY, y0=0.0)
check(f"D: viscoelastic-only muEff/tauE/momentum/dp replay "
      f"({w_mu:.2e}, {w_el:.2e}, {w_mom:.2e}, {w_dp:.2e})",
      w_mu <= 2e-11 and w_el <= 1e-8 and w_mom <= 2e-9 and w_dp <= 1e-2)
check("D: viscoelastic-only still moves and ends faster than the base deck",
      frEO[-1]["vm"] > frA[-1]["vm"] * 1.05
      and frEO[-1]["cells"][0]["tauE"] > teA[-1],
      f"{frEO[-1]['vm']:.4g} vs {frA[-1]['vm']:.4g}")

# ---- E. parameter sensitivity of yield and elasticity ---------------------
pY2 = dict(RY, y0=200.0, G=0.6)
strong = mk(srcY, [("yieldStress 100;", "yieldStress 200;"),
                   ("elasticModulus 0.3;", "elasticModulus 0.6;")])
rcS2, outS2 = run_text(strong, "E_strong")
check("E: doubled yieldStress/elasticModulus deck exits 0", rcS2 == 0,
      outS2[-300:])
frS2 = parse(outS2)
w_mu, w_ty = replay_columns(frS2, pY2)
w_el = replay_elastic(frS2, pY2)
w_mom = replay_momentum(frS2, pY2)
check(f"E: doubled-parameter replay closes ({w_mu:.2e}, {w_ty:.2e}, "
      f"{w_el:.2e}, {w_mom:.2e})",
      w_mu <= 2e-11 and w_ty <= 1e-9 and w_el <= 1e-8 and w_mom <= 2e-9)
check("E: doubled parameters double tauY and slow the line",
      abs(frS2[0]["cells"][0]["tauY"]
          / frA[0]["cells"][0]["tauY"] - 2.0) < 1e-12
      and frS2[-1]["vm"] < frA[-1]["vm"])

# ---- F. inversion + rheology interaction ----------------------------------
invY = mk(srcY, [("    model kriegerDougherty;\n",
                  "    model kriegerDougherty;\n"
                  "    inversion true;\n"
                  "    inversionWaterCut 0.3;\n")])
rcInv, outInv = run_text(invY, "F_inversion")
check("F: inversion + rheology deck exits 0", rcInv == 0, outInv[-300:])
frInv = parse(outInv)
w_mu, w_ty = replay_columns(frInv, RY, inv=True, cut=0.3)
w_el = replay_elastic(frInv, RY)
w_mom = replay_momentum(frInv, RY, inv=True, cut=0.3)
w_dp = replay_dp(frInv, RY, inv=True, cut=0.3)
check(f"F: inverted water-continuous branch closes "
      f"({w_mu:.2e}, {w_ty:.2e}, {w_el:.2e}, {w_mom:.2e}, {w_dp:.2e})",
      w_mu <= 2e-11 and w_ty <= 1e-9 and w_el <= 1e-8
      and w_mom <= 2e-9 and w_dp <= 1e-2)
# phi_d = 1 - 0.4 = 0.6, mu_c = muWater, yield uses phi_eff = 0.6
check("F: inversion swaps in the water-continuous KD and yield branches",
      abs(frInv[0]["cells"][0]["muEff"]
          - mu_kd(0.4, 0.0, RY, True, 0.3)) < 1e-12
      and abs(frInv[0]["cells"][0]["tauY"]
              - yield_law(0.4, 0.0, RY, True, 0.3)) < 1e-12
      and frInv[0]["cells"][0]["tauY"] > 2.5 * frA[0]["cells"][0]["tauY"])

# ---- G. static-wall latch with the emulsion yield stress ------------------
heldY = mk(srcY, [("p 4e5;", "p 1e4;")])
rcH, outH = run_text(heldY, "G_held")
check("G: sub-threshold drive deck exits 0", rcH == 0, outH[-300:])
frH = parse(outH)
check("G: the emulsion yield threshold holds the column at exact rest",
      all(f["vm"] == 0.0 for f in frH)
      and all(c["vsl"] == 0.0 and c["vsg"] == 0.0
              for f in frH for c in f["cells"]))
check("G: held column keeps tauE 0 and dp 0 while tauY stays positive",
      all(c["tauE"] == 0.0 for f in frH for c in f["cells"])
      and all(f["dp"] == 0.0 for f in frH)
      and frH[0]["cells"][0]["tauY"] > 20.0)
justY = mk(strip_lines(srcY, "elasticModulus 0.3;", "relaxationTime 0.5;"),
           [("p 4e5;", "p 5e4;")])
rcJ, outJ = run_text(justY, "G_just_above")
check("G: drive just above the yield threshold exits 0", rcJ == 0,
      outJ[-300:])
frJ = parse(outJ)
w_mom = replay_momentum(frJ, dict(RY, drive=5e4))
check("G: just above threshold the column moves and the residual closes",
      frJ[-1]["vm"] > 0.0 and w_mom <= 2e-9,
      f"vm={frJ[-1]['vm']:.4g} res={w_mom:.2e}")

# ---- H. solids precipitation (sealed, thermal) ----------------------------
rcS, outS = run_text(srcS, "H_solids")
check("H: declared solids deck exits 0", rcS == 0, outS[-300:])
frS = parse(outS)
check("H: 61 frames x 10 cells parsed",
      len(frS) == 61 and all(len(f["cells"]) == 10 for f in frS),
      f"frames={len(frS)}")
hdrS = header_values(outS)
check("H: header names the solids declaration and the yield law",
      hdrS is not None
      and abs(hdrS.get("onset", -1) - RS["onset"]) < 1e-12
      and abs(hdrS.get("slope", -1) - RS["slope"]) < 1e-12
      and abs(hdrS.get("cap", -1) - RS["cap"]) < 1e-12
      and abs(hdrS.get("rate", -1) - RS["rate"]) < 1e-12
      and abs(hdrS.get("initial", -1) - RS["s0"]) < 1e-12
      and "elasticModulus" not in hdrS, str(hdrS))
cS0 = frS[0]["cells"][0]
cS1 = frS[-1]["cells"][0]
check("H: t=0 frame carries the declared initial solid and no tauE column",
      abs(cS0["solid"] - RS["s0"]) < 1e-15 and "tauE" not in cS0
      and "tauY" in cS0 and "T" in cS0)
w_s = replay_solids(frS, RS)
check(f"H: solid fraction follows the implicit relaxation recursion "
      f"(max abs {w_s:.2e})", w_s <= 1e-9, f"{w_s:.3e}")
w_mu, w_ty = replay_columns(frS, RS)
check(f"H: muEff and tauY follow phi_eff = phi_d + solid "
      f"({w_mu:.2e}, {w_ty:.2e})", w_mu <= 2e-11 and w_ty <= 1e-9,
      f"{w_mu:.3e}, {w_ty:.3e}")
check("H: the sealed column never moves (vm=0, dp=0 every frame)",
      all(f["vm"] == 0.0 and f["dp"] == 0.0 for f in frS))
Ts = [f["cells"][0]["T"] for f in frS]
ss = [f["cells"][0]["solid"] for f in frS]
check("H: section temperature decreases monotonically toward the 280 K wall",
      all(Ts[k] > Ts[k + 1] for k in range(len(Ts) - 1))
      and Ts[-1] < 281.0 and Ts[-1] > 280.0, f"T_end={Ts[-1]}")
check("H: solid first dissolves below the initial 0.02 then re-precipitates",
      min(ss) < RS["s0"] * 0.5 and ss[-1] > 5.0 * RS["s0"]
      and ss[0] == RS["s0"],
      f"min={min(ss):.4g} end={ss[-1]:.4g}")
seq_end = min(max(RS["slope"] * (RS["onset"] - Ts[-1]), 0.0), RS["cap"])
check("H: final solid fraction sits just below its equilibrium (lagging)",
      0.0 < seq_end - ss[-1] < 0.01 and ss[-1] < seq_end,
      f"s={ss[-1]:.5g} seq={seq_end:.5g}")
check("H: solid stays inside [0, cap] and muEff/tauY rise with it",
      all(0.0 <= s <= RS["cap"] for f in frS for c in f["cells"]
          for s in [c["solid"]])
      and cS1["muEff"] > 1.4 * cS0["muEff"]
      and cS1["tauY"] > 1.4 * cS0["tauY"],
      f"mu {cS0['muEff']:.4g}->{cS1['muEff']:.4g}")

# solids parameter variant (steeper slope, slower rate)
stSol = mk(srcS, [("slope 0.004;", "slope 0.008;"), ("rate 0.2;", "rate 0.05;")])
rcS3, outS3 = run_text(stSol, "H_steeper_slower")
check("H: steeper-slope/slower-rate solids deck exits 0", rcS3 == 0,
      outS3[-300:])
frS3 = parse(outS3)
pS3 = dict(RS, slope=0.008, rate=0.05)
w_s3 = replay_solids(frS3, pS3)
w_mu3, w_ty3 = replay_columns(frS3, pS3)
check(f"H: steeper/slower variant replays ({w_s3:.2e}, {w_mu3:.2e}, "
      f"{w_ty3:.2e})", w_s3 <= 1e-9 and w_mu3 <= 2e-11 and w_ty3 <= 1e-9)
check("H: steeper equilibrium and slower rate change the final solid",
      abs(frS3[-1]["cells"][0]["solid"] - frS[-1]["cells"][0]["solid"])
      > 0.05, f"{frS3[-1]['cells'][0]['solid']:.4g} vs "
               f"{frS[-1]['cells'][0]['solid']:.4g}")

# ---- I. legacy emulsion deck stays on the old report ----------------------
legacy = os.path.join(HERE, "cases", "twoFluidEmulsion", "case.dict")
if os.path.exists(legacy):
    r = subprocess.run([EXE, legacy], capture_output=True, text=True)
    outL = r.stdout + r.stderr
    frL = parse(outL)
    check("I: legacy emulsion deck exits 0 and keeps its old report keys",
          r.returncode == 0
          and "twoFluid emulsion rheology:" not in outL
          and all("tauY" not in c and "tauE" not in c and "solid" not in c
                  for f in frL for c in f["cells"]))
else:
    check("I: legacy emulsion case present", False, legacy)

# ---- J. loud refusals -----------------------------------------------------
def refuses(tag, text, needle):
    rc_, out_ = run_text(text, tag)
    ok = rc_ != 0 and needle in out_
    print(("ok:   " if ok else "FAIL: ") + f"refused: {tag}")
    if not ok:
        print("   ", (out_.splitlines()[-1] if out_ else "no output")[:200])
        fails.append(tag)
    nchecks[0] += 1


refuses("J_unknown_key", mk(srcY, [("yieldStress 100;",
                                     "yieldStress 100;\n        bogus 1;")]),
        "emulsion rheology declares unknown key 'bogus'")
emptyR = re.sub(r"(?ms)^    rheology\n    \{.*?\n    \}\n",
                "    rheology\n    {\n    }\n", srcY, count=1)
assert "yieldStress" not in emptyR
refuses("J_empty_rheology", emptyR, "emulsion rheology declares no model")
refuses("J_unknown_solids_key",
        mk(srcS, [("onset 310;", "onset 310;\n            bogus 1;")]),
        "emulsion rheology solids declares unknown key 'bogus'")
brink = mk(srcY, [("model kriegerDougherty;", "model brinkman;"),
                  ("    packingLimit 0.74;\n", ""),
                  ("    intrinsicViscosity 2.5;\n", "")])
refuses("J_model_not_kd", brink, "emulsion rheology needs model"
        " kriegerDougherty")
refuses("J_yield_partial", strip_lines(srcY, "yieldExponent 2.0;"),
        "yield needs yieldStress, yieldThreshold and yieldExponent")
refuses("J_yield_zero", mk(srcY, [("yieldStress 100;", "yieldStress 0;")]),
        "yieldStress must be positive")
refuses("J_threshold_high",
        mk(srcY, [("yieldThreshold 0.1;", "yieldThreshold 0.8;")]),
        "yieldThreshold must lie in [0, packingLimit)")
refuses("J_threshold_neg",
        mk(srcY, [("yieldThreshold 0.1;", "yieldThreshold -0.1;")]),
        "yieldThreshold must lie in [0, packingLimit)")
refuses("J_exponent_zero",
        mk(srcY, [("yieldExponent 2.0;", "yieldExponent 0;")]),
        "yieldExponent must be positive")
refuses("J_elastic_partial", strip_lines(srcY, "relaxationTime 0.5;"),
        "viscoelastic needs elasticModulus and relaxationTime")
refuses("J_modulus_zero",
        mk(srcY, [("elasticModulus 0.3;", "elasticModulus 0;")]),
        "elasticModulus must be positive")
refuses("J_relax_zero",
        mk(srcY, [("relaxationTime 0.5;", "relaxationTime 0;")]),
        "relaxationTime must be positive")
refuses("J_solids_no_thermal", strip_block(srcS, "thermal"),
        "solids needs a thermal{} block")
refuses("J_solids_no_onset", strip_lines(srcS, "onset 310;"),
        "solids needs onset")
refuses("J_solids_slope_zero",
        mk(srcS, [("slope 0.004;", "slope 0;")]),
        "solids slope must be positive")
refuses("J_solids_cap_high",
        mk(srcS, [("cap 0.2;", "cap 0.8;")]),
        "solids cap must lie in (0, packingLimit)")
refuses("J_solids_rate_zero",
        mk(srcS, [("rate 0.2;", "rate 0;")]),
        "solids rate must be positive")
refuses("J_solids_initial_high",
        mk(srcS, [("initial 0.02;", "initial 0.3;")]),
        "solids initial must lie in [0, cap]")
refuses("J_enable_bad",
        mk(srcY, [("    rheology\n    {\n",
                   "    rheology\n    {\n        enable maybe;\n")]),
        "emulsion rheology enable must be true or false")
refuses("J_runtime_packing",
        mk(srcS, [("slope 0.004;", "slope 0.02;"),
                  ("cap 0.2;", "cap 0.5;")]),
        "emulsion rheology solids reached the"
        " packingLimit")
refuses("J_initial_packing",
        mk(srcS, [("cap 0.2;", "cap 0.72;"),
                  ("initial 0.02;", "initial 0.4;")]),
        "solids initial puts the effective dispersed fraction at or above"
        " packingLimit")
# validated even while disabled: a typo in a disabled block is not swallowed
refuses("J_disabled_typo",
        mk(srcY, [("    rheology\n    {\n",
                   "    rheology\n    {\n        enable false;\n"
                   "        bogus 1;\n")]),
        "emulsion rheology declares unknown key 'bogus'")
net_src = os.path.join(HERE, "cases", "twoFluidNetworkSpan", "case.dict")
if os.path.exists(net_src):
    net_rheo = open(net_src).read() + (
        "\nemulsion\n{\n    model kriegerDougherty;\n    muWater 0.001;\n"
        "    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n"
        "    rheology { yieldStress 100; yieldThreshold 0.1;"
        " yieldExponent 2.0; }\n}\n")
    refuses("J_network_serial_only", net_rheo,
            "emulsion rheology is a serial-row feature")

print()
if fails:
    print(f"{len(fails)} EMULRHEO judgment(s) FAILED (of {nchecks[0]}):")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"all {nchecks[0]} EMULRHEO judgments passed")
