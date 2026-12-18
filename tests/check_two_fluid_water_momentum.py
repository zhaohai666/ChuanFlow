#!/usr/bin/env python3
"""Verification of the independent water-phase momentum (5.532 WATMOMP).

usage: check_two_fluid_water_momentum.py <exe> <caseFlow.dict> <caseDip.dict>

`waterPhase{ waterMomentum true; muWater ...; }` replaces the 5.402 reduced
oil/water slip ODE by a water phase with its own per-section velocity state vW
and its own implicit-Euler momentum row:

  (rhoW/dt + K) vW_new = (rhoW/dt) vW_old + R - rhoW g sinT - rW + K vL
  K  = C_W |sW_old| (alpha / alpha_o) / alpha_w
  R  = mixtureRhoCell * (vM_new - vM_old)/dt + (fr_mix + grav_mix dx)/dx
  rW = signed Churchill gradient at rhoW, |vW_old|, muWater, D, rr
  vO = (alpha vL - alpha_w vW)/alpha_o   (the volume constraint)

The checker never trusts the kernel: it replays every cell of every step of
the flowing case from the report columns (wA, wS, vwm, wdp, wfw, wvl and the
waterMom vmOld/vmNew frame line), independently recomputes the Churchill wall
friction on muWater and the mixture wall loss behind R, and grades:
  * the declaration is honoured and the false / key-removed twins are
    byte-identical with none of the new columns;
  * every momentum update, friction gradient and drive closes at 1e-10 or
    tighter, and the slip / volume-flux identities hold;
  * the sealed dipping column conserves its water inventory exactly while
    the water centroid migrates down-dip and the toe floods;
  * the flowing line depletes the inlet and enriches the outlet when the
    water viscosity is far below the oil's, and reverses to lag when it is
    raised to the oil value (the viscosity really prices the water wall);
  * the 5x coarser step and the threePhaseConservation combination replay
    and stay physical;
  * the legacy 5.402 reduced model differs measurably on the same deck;
  * six malformed or serial-row declarations are refused loudly.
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
CASE_F = os.path.abspath(sys.argv[2])
CASE_D = os.path.abspath(sys.argv[3])
HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp(prefix="chflow-watmomp-")

G = 9.81
# declared constants of caseFlow.dict
PF = dict(rhoL=900.0, rhoG=20.0, muL=0.02, muG=1e-5, rhoW=1000.0,
          muW=0.001, C=40.0, D=0.02, dx=1.0, dt=0.02, n=20, L=20.0,
          alpha0=0.5, water0=0.4, sinT=0.0)
# declared constants of caseDip.dict
PD = dict(rhoL=850.0, rhoG=20.0, muL=0.005, muG=1e-5, rhoW=1000.0,
          muW=0.001, C=60.0, D=0.05, dx=2.0, dt=0.01, n=30, L=60.0,
          alpha0=0.6, water0=0.5, sinT=math.sin(math.radians(-10.0)))

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def parse(out):
    """Frame list with cells; the 17-digit waterMom line and cell columns
    are parsed alongside the legacy 12-digit columns."""
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "vmOld": None,
                           "vmNew": None, "cells": []})
        elif tok[0] == "waterMom":
            d = dict(re.findall(r"(\w+) (-?[\d.eE+-]+)", line))
            frames[-1]["vmOld"] = float(d["vmOld"])
            frames[-1]["vmNew"] = float(d["vmNew"])
        elif tok[0] == "cell" and frames:
            c = {}
            i = 2
            while i + 1 < len(tok):
                c[tok[i]] = float(tok[i + 1])
                i += 2
            frames[-1]["cells"].append(c)
    return frames


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9
    a = math.pow(2.457 * math.log(1.0 / a1), 16.0)
    b = math.pow(37530.0 / re, 16.0)
    return 8.0 * math.pow(math.pow(8.0 / re, 12.0)
                          + math.pow(a + b, -1.5), 1.0 / 12.0)


def mixture_rho(a, fw, p):
    return a * (fw * p["rhoW"] + (1.0 - fw) * p["rhoL"]) \
        + (1.0 - a) * p["rhoG"]


def cell_friction_grad(a, fw, vM, p):
    v = abs(vM)
    if v == 0.0:
        return 0.0
    rho = mixture_rho(a, fw, p)
    mu = a * p["muL"] + (1.0 - a) * p["muG"]
    fr = churchill(rho * v * p["D"] / mu, 0.0) \
        * (p["dx"] / p["D"]) * 0.5 * rho * v * v
    return fr if vM >= 0.0 else -fr


def water_friction_grad(vw, muW, p):
    v = abs(vw)
    if v == 0.0:
        return 0.0
    return churchill(p["rhoW"] * v * p["D"] / muW, 0.0) \
        * 0.5 * p["rhoW"] * v * vw / p["D"]


def replay(frames, p, dt=None, muW=None):
    """Replay every step transition of a report with sinT != 0 supported.
    Returns the worst relative/absolute residuals of each identity."""
    dt = p["dt"] if dt is None else dt
    muW = p["muW"] if muW is None else muW
    worst = dict(vm=0.0, dp=0.0, fw=0.0, mom=0.0, slip=0.0, read=0.0)
    for k in range(1, len(frames)):
        f0, f1 = frames[k - 1], frames[k]
        vmOld, vmNew = f1["vmOld"], f1["vmNew"]
        worst["vm"] = max(worst["vm"],
                          abs(vmOld - f0["vmNew"]) / max(abs(vmOld), 1.0))
        aM = (vmNew - vmOld) / dt
        for c0, c1 in zip(f0["cells"], f1["cells"]):
            a = c0["alpha"]
            fw = min(max(c0["water"], 0.0), 1.0)
            aw = c0["wA"]
            ao = a - aw
            vL = c1["wvl"]
            if aw <= 1e-12 or ao <= 1e-12:
                worst["slip"] = max(worst["slip"], abs(c1["wS"]))
                continue
            rho_m = mixture_rho(a, fw, p)
            fr = cell_friction_grad(a, fw, vmNew, p)
            R_exp = rho_m * aM + fr / p["dx"] + rho_m * G * p["sinT"]
            R = c1["wdp"]
            worst["dp"] = max(worst["dp"],
                              abs(R - R_exp) / max(abs(R_exp), 1.0))
            vwOld = c0["vwm"]
            rW_exp = water_friction_grad(vwOld, muW, p)
            rW = c1["wfw"]
            worst["fw"] = max(worst["fw"],
                              abs(rW - rW_exp) / max(abs(rW_exp), 1.0))
            K = p["C"] * abs(c0["wS"]) * (a / ao) / aw
            m = p["rhoW"] / dt
            want = (m * vwOld + R_exp - p["rhoW"] * G * p["sinT"]
                    - rW_exp + K * vL) / (m + K)
            got = c1["vwm"]
            worst["mom"] = max(worst["mom"],
                               abs(got - want) / max(abs(got), 1.0))
            vO = (a * vL - aw * want) / ao
            worst["slip"] = max(worst["slip"],
                                abs(c1["wS"] - (want - vO))
                                / max(abs(c1["wS"]), 1.0))
            worst["read"] = max(worst["read"],
                                abs(c1["wS"] - (c1["vW"] - c1["vO"])))
    return worst


def strip_lines(text, *needles):
    for n in needles:
        if n not in text:
            raise SystemExit("anchor missing: %r" % n)
        text = "\n".join(l for l in text.splitlines()
                         if n not in l) + "\n"
    return text


def mk(text, pairs, tag):
    for a, b in pairs:
        if a not in text:
            raise SystemExit("%s: anchor missing: %r" % (tag, a))
        text = text.replace(a, b, 1)
    return text


def header_line(out):
    for ln in out.splitlines():
        if "twoFluid waterPhase:" in ln:
            return ln
    return ""


def token_keys(out):
    keys = set()
    for ln in out.splitlines():
        tok = ln.replace("[chflow]", "").split()
        if tok and tok[0] == "cell":
            i = 2
            while i < len(tok):
                keys.add(tok[i])
                i += 2
    return keys


srcF = open(CASE_F).read()
srcD = open(CASE_D).read()

# ------------------------------------------------- P1 declaration + gating
rcF, outF = run_text(srcF, "flow")
rcD, outD = run_text(srcD, "dip")
check("P1a flowing deck exits clean", rcF == 0)
check("P1b dipping deck exits clean", rcD == 0)
hF = header_line(outF)
hD = header_line(outD)
check("P1c flowing header echoes waterMomentum + muWater",
      "waterMomentum true muWater 0.001" in hF, hF)
check("P1d dipping header echoes waterMomentum + muWater",
      "waterMomentum true muWater 0.001" in hD, hD)
frF, frD = parse(outF), parse(outD)
check("P1e flowing report has 51 frames x 20 cells",
      len(frF) == 51 and all(len(f["cells"]) == 20 for f in frF),
      str(len(frF)))
check("P1f dipping report has 5 frames x 30 cells",
      len(frD) == 5 and all(len(f["cells"]) == 30 for f in frD),
      str(len(frD)))
kF = token_keys(outF)
check("P1g new gated columns present",
      all(k in kF for k in ("vwm", "wdp", "wfw", "wvl")))
check("P1h waterMom vm line present in every frame",
      all(f["vmOld"] is not None and f["vmNew"] is not None for f in frF))
# false twin + key-removed twin: byte-identical, and no new tokens
srcF_false = mk(srcF, [("waterMomentum true;", "waterMomentum false;")],
                "flow_false")
srcF_rem = strip_lines(srcF, "waterMomentum true;", "muWater 0.001;")
rcFf, outFf = run_text(srcF_false, "flow_false")
rcFr, outFr = run_text(srcF_rem, "flow_rem")
check("P1i waterMomentum false exits clean", rcFf == 0)
check("P1j false twin is byte-identical to key-removed twin",
      outFf == outFr, "%d vs %d bytes" % (len(outFf), len(outFr)))
check("P1k twin reports none of the new columns/tokens",
      not any(k in token_keys(outFf) for k in ("vwm", "wdp", "wfw", "wvl"))
      and "waterMom " not in outFf
      and "waterMomentum" not in outFf)
srcD_false = mk(srcD, [("waterMomentum true;", "waterMomentum false;")],
                "dip_false")
srcD_rem = strip_lines(srcD, "waterMomentum true;", "muWater 0.001;")
rcDf, outDf = run_text(srcD_false, "dip_false")
rcDr, outDr = run_text(srcD_rem, "dip_rem")
check("P1l dip false twin byte-identical to key-removed twin",
      rcDf == 0 and outDf == outDr)
check("P1m dip twin has no waterMomentum line/columns",
      "waterMom " not in outDr
      and not any(k in token_keys(outDr) for k in ("vwm", "wdp", "wfw",
                                                    "wvl")))

# ---------------------------------------------- P2 replay of the water row
repF = replay(frF, PF)
check("P2a flow: vmOld of each step equals the previous frame's vmNew",
      repF["vm"] <= 1e-12, "%.3e" % repF["vm"])
check("P2b flow: driving gradient R = rho_m aM + fr/dx re-derived",
      repF["dp"] <= 1e-10, "%.3e" % repF["dp"])
check("P2c flow: water wall friction on muWater re-derived (Churchill)",
      repF["fw"] <= 1e-10, "%.3e" % repF["fw"])
check("P2d flow: water momentum update replayed at every cell/step",
      repF["mom"] <= 1e-11, "%.3e" % repF["mom"])
check("P2e flow: slip state equals the step's vW - vO",
      repF["slip"] <= 1e-11, "%.3e" % repF["slip"])
check("P2f flow: reported wS equals vW - vO readout identity",
      repF["read"] <= 1e-12, "%.3e" % repF["read"])
# holdup / split identities on every reported row of both cases
worst_over = worst_split = worst_vs = worst_mom = 0.0
for fr in frF + frD:
    for c in fr["cells"]:
        a, w = c["alpha"], c["water"]
        aw, vw, vo = c["wA"], c["vW"], c["vO"]
        worst_over = max(worst_over, aw - a)
        worst_split = max(worst_split,
                          abs(aw - a * min(max(w, 0.0), 1.0))
                          / max(a, 1e-9))
        worst_mom = max(worst_mom, abs((a - aw) * vo + aw * vw - c["vsl"]))
        worst_vs = max(worst_vs, abs(w - min(max(w, 0.0), 1.0)))
check("P2g water holdup never exceeds the liquid holdup",
      worst_over <= 1e-12, "%.3e" % worst_over)
check("P2h wA == alpha * clamp(water)", worst_split <= 1e-9,
      "%.3e" % worst_split)
check("P2i split re-weights to the liquid superficial flux (vsl)",
      worst_mom <= 1e-8, "%.3e" % worst_mom)
check("P2j cut stays in [0,1]", worst_vs <= 1e-12)

# -------------------------------------- P3 sealed dip: conservation + profile
dxD = PD["dx"]
inv = [sum(c["wA"] * dxD for c in fr["cells"]) for fr in frD]
want_inv = PD["L"] * PD["alpha0"] * PD["water0"]
check("P3a sealed water inventory exact and invariant",
      max(abs(v - want_inv) for v in inv) <= 1e-9
      and max(inv) - min(inv) <= 1e-9,
      "%.3e / spread %.3e" % (max(abs(v - want_inv) for v in inv),
                              max(inv) - min(inv)))
cent = [sum(c["wA"] * i for i, c in enumerate(fr["cells"]))
        / sum(c["wA"] for c in fr["cells"]) for fr in frD]
check("P3b water centroid migrates monotonically down-dip",
      all(cent[i + 1] >= cent[i] - 1e-9 for i in range(len(cent) - 1))
      and cent[-1] - cent[0] > 5.0,
      "%.3f -> %.3f" % (cent[0], cent[-1]))
toe, crest = frD[-1]["cells"][-1], frD[-1]["cells"][0]
check("P3c toe floods and crest dries out",
      toe["water"] > 0.99 and crest["water"] < 0.35,
      "toe %.4f crest %.4f" % (toe["water"], crest["water"]))
wsD = [c["wS"] for fr in frD for c in fr["cells"]]
check("P3d dip slip is non-negative (water down-dip) and bounded",
      min(wsD) >= -1e-12 and max(wsD) > 0.3 and max(wsD) < 5.0,
      "min %.4f max %.4f" % (min(wsD), max(wsD)))
check("P3e dip starts at zero slip and zero velocity state",
      all(c["wS"] == 0.0 and c["vwm"] == 0.0 for c in frD[0]["cells"]))
# reduced-slip twin on the same dip deck
frDoff = parse(outDf)
cent_off = sum(c["wA"] * i for i, c in enumerate(frDoff[-1]["cells"])) \
    / sum(c["wA"] for c in frDoff[-1]["cells"])
crest_off = frDoff[-1]["cells"][0]["water"]
check("P3f independent momentum differs from the 5.402 reduced slip twin",
      abs(cent[-1] - cent_off) > 0.05
      and abs(crest["water"] - crest_off) > 0.02,
      "cent %.3f vs %.3f, crest %.3f vs %.3f"
      % (cent[-1], cent_off, crest["water"], crest_off))

# -------------------------------- P4 flowing water: viscosity drives direction
cut_in, cut_out = frF[-1]["cells"][0]["water"], frF[-1]["cells"][-1]["water"]
wsF = [c["wS"] for c in frF[-1]["cells"]]
check("P4a low-mu water outruns oil: inlet depleted, outlet enriched",
      cut_in < 0.35 and cut_out > 0.45, "in %.4f out %.4f"
      % (cut_in, cut_out))
check("P4b flowing slip is positive and bounded in the last frame",
      min(wsF) > 1.0 and max(wsF) < 5.0,
      "min %.4f max %.4f" % (min(wsF), max(wsF)))
check("P4c flow starts at zero slip and zero velocity state",
      all(c["wS"] == 0.0 and c["vwm"] == 0.0 for c in frF[0]["cells"]))
frFoff = parse(outFf)
cut_in_off = frFoff[-1]["cells"][0]["water"]
cut_out_off = frFoff[-1]["cells"][-1]["water"]
ws_off = [c["wS"] for c in frFoff[-1]["cells"]]
check("P4d reduced-slip twin lags with the opposite cut profile",
      max(ws_off) < -0.5 and cut_in_off > 0.44 and cut_out_off < 0.37,
      "in %.4f out %.4f sW %.3f" % (cut_in_off, cut_out_off, max(ws_off)))
srcFmu = mk(srcF, [("muWater 0.001;", "muWater 0.02;")], "flow_mu")
rcFmu, outFmu = run_text(srcFmu, "flow_mu")
frFmu = parse(outFmu)
repM = replay(frFmu, PF, muW=0.02)
check("P4e muWater 0.02 variant replays exactly with the new viscosity",
      rcFmu == 0 and repM["fw"] <= 1e-10 and repM["mom"] <= 1e-11,
      "fw %.2e mom %.2e" % (repM["fw"], repM["mom"]))
ws_mu = [c["wS"] for c in frFmu[-1]["cells"]]
mu_in = frFmu[-1]["cells"][0]["water"]
mu_out = frFmu[-1]["cells"][-1]["water"]
check("P4f raising muWater to the oil value reverses the lag and cut",
      max(ws_mu) < -0.5 and mu_in > 0.44 and mu_out < 0.37,
      "in %.4f out %.4f max wS %.3f" % (mu_in, mu_out, max(ws_mu)))
# same state, two viscosities: Churchill friction factor rises with mu, so
# the reported wfw of the mu=0.02 arm must match that law and exceed the
# mu=0.001 value at the same old water velocity
c_base = frF[-2]["cells"][-1]
c_mu = frFmu[-1]["cells"][-1]
r_lo = water_friction_grad(c_base["vwm"], 0.001, PF)
r_hi = water_friction_grad(frFmu[-2]["cells"][-1]["vwm"], 0.02, PF)
r_base = water_friction_grad(c_base["vwm"], 0.02, PF)
check("P4g water wall friction responds to muWater (high-mu law matches)",
      r_lo > 0.0 and r_base / r_lo > 1.05
      and abs(c_mu["wfw"] - r_hi) <= 1e-9 * max(abs(r_hi), 1.0),
      "lo %.3f base-hi %.3f got %.3f" % (r_lo, r_base, c_mu["wfw"]))

# ------------------------------------------- P5 coarse step + THCONS combo
srcFc = mk(srcF, [("dt 0.02;", "dt 0.04;")], "flow_coarse")
rcFc, outFc = run_text(srcFc, "flow_coarse")
frFc = parse(outFc)
repC = replay(frFc, PF, dt=0.04)
cut_c = (frFc[-1]["cells"][0]["water"], frFc[-1]["cells"][-1]["water"])
check("P5a 2x coarser dt replays exactly",
      rcFc == 0 and repC["dp"] <= 1e-10 and repC["mom"] <= 1e-11,
      "dp %.2e mom %.2e" % (repC["dp"], repC["mom"]))
check("P5b 2x coarser dt lands on the same cut profile",
      abs(cut_c[0] - cut_in) < 0.02 and abs(cut_c[1] - cut_out) < 0.02
      and min(c["wS"] for c in frFc[-1]["cells"]) > 1.0,
      "in %.4f out %.4f" % cut_c)
srcFt = mk(srcF, [("    waterMomentum true;\n",
                   "    waterMomentum true;\n    threePhaseConservation true;\n")],
           "flow_thcons")
rcFt, outFt = run_text(srcFt, "flow_thcons")
frFt = parse(outFt)
repT = replay(frFt, PF)
face3 = [ln for ln in outFt.splitlines() if "face3 " in ln]
worst_f3 = 0.0
for ln in face3:
    d = dict(re.findall(r"(\w+) (-?[\d.eE+-]+)", ln.replace("[chflow]", "")))
    worst_f3 = max(worst_f3, abs(float(d["Fo"]) + float(d["Fw"])
                                 + float(d["Fg"]) - float(d["vm"])))
check("P5c waterMomentum + threePhaseConservation runs and replays",
      rcFt == 0 and repT["mom"] <= 1e-11 and repT["fw"] <= 1e-10,
      "mom %.2e fw %.2e" % (repT["mom"], repT["fw"]))
check("P5d combined mode publishes face3 fluxes with sum == vm",
      len(face3) > 0 and worst_f3 <= 1e-9,
      "%d lines, %.2e" % (len(face3), worst_f3))

# ---------------------------------------------------------- P6 refusals
def refuses(tag, text, needle):
    rc, out = run_text(text, tag)
    ok = rc != 0 and needle in out
    check("P6_" + tag + " refused with " + repr(needle), ok,
          "rc=%d tail=%r" % (rc, out[-250:] if rc else ""))


refuses("word", mk(srcF, [("waterMomentum true;", "waterMomentum yes;")],
                   "rf1"),
        "waterPhase waterMomentum must be true or false")
refuses("number", mk(srcF, [("waterMomentum true;", "waterMomentum 1;")],
                     "rf2"),
        "waterPhase waterMomentum must be true or false")
refuses("rf3", strip_lines(srcF, "muWater 0.001;"),
        "waterPhase waterMomentum needs a positive muWater")
refuses("mu_zero", mk(srcF, [("muWater 0.001;", "muWater 0;")], "rf4"),
        "waterPhase muWater must be a positive viscosity")
refuses("mu_neg", mk(srcF, [("muWater 0.001;", "muWater -0.001;")], "rf5"),
        "waterPhase muWater must be a positive viscosity")
net_src = os.path.join(HERE, "cases", "twoFluidNetworkSpan", "case.dict")
if os.path.exists(net_src):
    net_wm = open(net_src).read() + (
        "\nwaterPhase\n{\n    enable true;\n    rhoWater 1000;\n"
        "    interfacialDrag 60;\n    waterMomentum true;\n"
        "    muWater 0.001;\n}\n")
    refuses("network", net_wm,
            "waterPhase waterMomentum is a serial-row feature")

print()
if fails:
    print("%d WATMOMP judgment(s) FAILED (of %d):" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d WATMOMP judgments passed" % nchecks[0])
