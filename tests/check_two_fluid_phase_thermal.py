#!/usr/bin/env python3
"""Verification of the phase thermal non-equilibrium + boiling/condensation
model (5.534 THPHASE).

usage: check_two_fluid_phase_thermal.py <exe> <caseNonEq.dict>
                                          <caseBoil.dict> <caseCond.dict>

`thermal{ phaseThermal{ enable true; saturationTemperature; latentHeat;
boilingHtc; condensationHtc; interphaseHtc; interfacialDiameter;
initialLiquidTemperature?; initialGasTemperature?; } }` replaces the single
mixture temperature by two phase temperatures with:

* own sensible capacities C_p = A dx alpha_p rho_p c_p (alpha_g = 1-alpha);
* own upwind phase-flux enthalpy advection;
* holdup-weighted wall conductance shares alpha_p k' dx;
* implicit interphase exchange K = interphaseHtc * 6 alpha(1-alpha)/d * A dx;
* wall phase change at the declared saturation temperature:
    boiling (Tw > Tsat):   q_b = boilingHtc (pi D dx) alpha (Tw - Tsat),
                           gam = q_b / (L A)  > 0, capped by liquid mass;
    condensation (Tw < Tsat): q_c = condensationHtc (pi D dx)(1-alpha)
                           (Tsat - Tw), gam = -q_c/(L A) < 0, capped by gas;
    alpha -= gam dt/(rhoL dx), q_pc = L gam A;
* mixture temperature Tm = (C_l T_l + C_g T_g)/(C_l + C_g);
* reported columns aPh, Tl, Tg, Tm, qpc, gam per cell (17 digits) and the
  per-frame phaseThermal: qPhase line (sum of qpc).

The checker never trusts the kernel: it replays the whole boiling /
condensation update, both implicit temperature rows, the mixture identity
and the per-step energy accounting from the reported cells alone, and adds
closed-form physics (interphase exponential, geometric boiling/condensation
holdup laws, cap-limited condensation) plus twins, variants and refusals.
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE_N = os.path.abspath(sys.argv[2])
CASE_B = os.path.abspath(sys.argv[3])
CASE_C = os.path.abspath(sys.argv[4])
HERE = os.path.dirname(os.path.abspath(__file__))
TMP = tempfile.mkdtemp(prefix="chflow-thphase-")

D = 0.1
DX = 1.0
N = 5
AREA = 3.141592653589793 * D * D / 4.0
WPERLEN = 3.141592653589793 * D
RHOL = 1000.0
RHOG = 20.0
CL = 4180.0
CG = 2100.0
DT = 0.05
TW_NEQ = 373.15
TSAT = 373.15
LAT = 2260000.0
BOIL_H = 5000.0
COND_H = 3000.0
HIG = 200.0
DIAM = 0.001

# per-deck parameters: kwall, Tw, phase-change coefficients, initial phase T
P_NEQ = dict(kwall=0.0, Tw=TW_NEQ, boil=BOIL_H, cond=COND_H, lat=LAT,
             hig=HIG, diam=DIAM, tl0=300.0, tg0=400.0, tsat=TSAT)
P_BOIL = dict(kwall=2.0 * DX, Tw=400.0, boil=BOIL_H, cond=COND_H, lat=LAT,
              hig=HIG, diam=DIAM, tl0=360.0, tg0=380.0, tsat=TSAT)
P_COND = dict(kwall=2.0 * DX, Tw=300.0, boil=BOIL_H, cond=COND_H, lat=LAT,
              hig=HIG, diam=DIAM, tl0=380.0, tg0=390.0, tsat=TSAT)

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


def mk(text, subs, tag):
    for a, b in subs:
        if a not in text:
            raise SystemExit("checker: substitution %r missing for %s"
                             % (a, tag))
        text = text.replace(a, b)
    return text


def drop_block(text):
    i = text.index("\n    phaseThermal")
    j = text.index("\n    }", i) + len("\n    }")
    return text[:i] + text[j:]


def parse(out):
    frames = []
    decl = None
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and len(tok) > 1 and tok[1] == "phaseThermal:":
            decl = tok
        elif tok[0] == "t":
            frames.append(dict(t=float(tok[1]), vm=float(tok[3]), cells=[],
                               qwall=None, qphase=None))
        elif tok[0] == "cell" and frames:
            c = {}
            i = 2
            while i + 1 < len(tok):
                c[tok[i]] = float(tok[i + 1])
                i += 2
            frames[-1]["cells"].append(c)
        elif tok[0] == "thermal:" and frames:
            idx = tok.index("qWall")
            frames[-1]["qwall"] = float(tok[idx + 1])
        elif tok[0] == "phaseThermal:" and frames:
            idx = tok.index("qPhase")
            frames[-1]["qphase"] = float(tok[idx + 1])
    return frames, decl


def relerr(want, got, scale=1.0):
    return abs(want - got) / max(scale, abs(want), abs(got))


def replay(out, P):
    frames, _ = parse(out)
    n = N
    area = AREA
    w = dict(gam=0.0, qpc=0.0, alpha=0.0, resL=0.0, resG=0.0, mix=0.0,
             qphase=0.0, qwall=0.0, scheme=0.0, legacy=0.0, flow=0.0,
             clamped=0)
    prev = None
    for fr in frames:
        if len(fr["cells"]) != n or fr["qphase"] is None:
            w["alpha"] = float("inf")
            return w, frames
        if abs(fr["vm"]) > 1e-12:
            w["flow"] = float("inf")
        if prev is None:
            prev = fr
            continue
        dt = fr["t"] - prev["t"]
        if not (dt > 0.0):
            w["resL"] = float("inf")
            return w, frames
        qsum = 0.0
        qwp = 0.0
        sens = 0.0
        for d in range(n):
            a0 = prev["cells"][d]["aPh"]
            tl0 = prev["cells"][d]["Tl"]
            tg0 = prev["cells"][d]["Tg"]
            c = fr["cells"][d]
            al = c["aPh"]
            tl = c["Tl"]
            tg = c["Tg"]
            if abs(c["vsl"]) > 1e-14 or abs(c["vsg"]) > 1e-14:
                w["flow"] = float("inf")
            if c["alpha"] != 0.0:
                w["legacy"] = max(w["legacy"],
                                  relerr(al, c["alpha"], 1.0))
            # ---- wall boiling / condensation
            gam = 0.0
            if P["Tw"] > P["tsat"] and a0 > 0.0:
                q = P["boil"] * WPERLEN * DX * a0 * (P["Tw"] - P["tsat"])
                gam = q / (P["lat"] * area)
                cap = RHOL * a0 * DX / dt
                if gam > cap:
                    gam = cap
            elif P["Tw"] < P["tsat"] and a0 < 1.0:
                q = P["cond"] * WPERLEN * DX * (1.0 - a0) \
                    * (P["tsat"] - P["Tw"])
                gam = -q / (P["lat"] * area)
                cap = RHOG * (1.0 - a0) * DX / dt
                if -gam > cap:
                    gam = -cap
            qpc = P["lat"] * gam * area
            araw = a0 - gam * dt / (RHOL * DX)
            anew = min(max(araw, 0.0), 1.0)
            w["gam"] = max(w["gam"], relerr(gam, c["gam"], 1.0))
            w["qpc"] = max(w["qpc"], relerr(qpc, c["qpc"], 100.0))
            w["alpha"] = max(w["alpha"], relerr(anew, al, 1.0))
            if anew != araw:
                w["clamped"] += 1
            # ---- implicit two-temperature rows (sealed static pipe)
            cl = area * DX * al * RHOL * CL
            cg = area * DX * (1.0 - al) * RHOG * CG
            kw = P["kwall"]
            gwl = al * kw
            gwg = (1.0 - al) * kw
            kid = P["hig"] * (6.0 * al * (1.0 - al) / P["diam"]) \
                * area * DX
            r_l = cl * (tl - tl0) / dt + gwl * (tl - P["Tw"]) \
                + kid * (tl - tg)
            r_g = cg * (tg - tg0) / dt + gwg * (tg - P["Tw"]) \
                + kid * (tg - tl)
            sc_l = 1.0 + abs(cl * (tl - tl0) / dt) \
                + abs(gwl * (tl - P["Tw"])) + abs(kid * (tl - tg))
            sc_g = 1.0 + abs(cg * (tg - tg0) / dt) \
                + abs(gwg * (tg - P["Tw"])) + abs(kid * (tg - tl))
            w["resL"] = max(w["resL"], abs(r_l) / sc_l)
            w["resG"] = max(w["resG"], abs(r_g) / sc_g)
            tmx = (cl * tl + cg * tg) / (cl + cg)
            w["mix"] = max(w["mix"], abs(tmx - c["Tm"])
                           / max(1.0, abs(tmx)))
            qsum += qpc
            qwp += gwl * (P["Tw"] - tl) + gwg * (P["Tw"] - tg) + qpc
            sens += cl * (tl - tl0) + cg * (tg - tg0)
        w["qphase"] = max(w["qphase"],
                          relerr(qsum, fr["qphase"], float(n * 1e4)))
        w["qwall"] = max(w["qwall"],
                          relerr(qwp, fr["qwall"], float(n * 1e4)))
        # scheme sensible change = dt * (qWall - qPhase)
        w["scheme"] = max(w["scheme"],
                          relerr(sens, dt * (fr["qwall"] - fr["qphase"]),
                                 1.0))
        prev = fr
    return w, frames


def ok_replay(w, eg=1e-8, eq=1e-8, ea=1e-8, er=1e-7, em=1e-9,
              ep=1e-8, ew=1e-8, es=1e-7):
    return (w["gam"] <= eg and w["qpc"] <= eq and w["alpha"] <= ea
            and w["resL"] <= er and w["resG"] <= er and w["mix"] <= em
            and w["qphase"] <= ep and w["qwall"] <= ew
            and w["scheme"] <= es and w["legacy"] <= 1e-8
            and w["flow"] == 0.0)


def wstr(w):
    return ("gam %.1e qpc %.1e alpha %.1e resL %.1e resG %.1e mix %.1e "
            "qph %.1e qw %.1e sch %.1e"
            % (w["gam"], w["qpc"], w["alpha"], w["resL"], w["resG"],
               w["mix"], w["qphase"], w["qwall"], w["scheme"]))


# =====================================================================
srcN = open(CASE_N).read()
srcB = open(CASE_B).read()
srcC = open(CASE_C).read()
rcN, outN = run_text(srcN, "neq")
rcB, outB = run_text(srcB, "boil")
rcC, outC = run_text(srcC, "cond")
frN, declN = parse(outN)
frB, declB = parse(outB)
frC, declC = parse(outC)

# ---------------------------------------------------- A. declaration surface
decl_tail = ("saturationTemperature 373.15 latentHeat 2260000 boilingHtc"
             " 5000 condensationHtc 3000 interphaseHtc 200"
             " interfacialDiameter 0.001")
check("A1 non-equilibrium deck declares the phaseThermal block once",
      rcN == 0 and declN is not None
      and " ".join(declN).count("twoFluid phaseThermal:") == 1
      and decl_tail in " ".join(declN)
      and "initialLiquidTemperature 300" in " ".join(declN)
      and "initialGasTemperature 400" in " ".join(declN),
      "rc=%d decl=%r" % (rcN, declN))
check("A2 boiling deck runs and declares its phase temperatures",
      rcB == 0 and declB is not None
      and "initialLiquidTemperature 360" in " ".join(declB)
      and "initialGasTemperature 380" in " ".join(declB), "rc=%d" % rcB)
check("A3 condensation deck runs and declares its phase temperatures",
      rcC == 0 and declC is not None
      and "initialLiquidTemperature 380" in " ".join(declC)
      and "initialGasTemperature 390" in " ".join(declC), "rc=%d" % rcC)
baseN = drop_block(srcN)
rc0, out0 = run_text(baseN, "baseN")
fr0, _ = parse(out0)
legacy_keys = set(fr0[0]["cells"][0].keys())
new_keys = {"aPh", "Tl", "Tg", "Tm", "qpc", "gam"}
cellN = frN[0]["cells"][0]
check("A4 enabled cells add exactly aPh/Tl/Tg/Tm/qpc/gam to the legacy keys",
      set(cellN.keys()) == legacy_keys | new_keys
      and "phaseThermal" not in out0 and "aPh" not in out0,
      "extra=%r" % sorted(set(cellN.keys()) ^ legacy_keys))
check("A5 t=0 snapshot starts at the declared phase temperatures and the "
      "capacity-weighted mixture temperature",
      abs(frN[0]["cells"][0]["Tl"] - 300.0) < 1e-12
      and abs(frN[0]["cells"][0]["Tg"] - 400.0) < 1e-12
      and abs(frN[0]["cells"][0]["aPh"] - 0.5) < 1e-12
      and abs(frN[0]["cells"][0]["Tm"]
              - (0.5 * RHOL * CL * 300.0 + 0.5 * RHOG * CG * 400.0)
              / (0.5 * RHOL * CL + 0.5 * RHOG * CG)) < 1e-10
      and all(abs(c["qpc"]) < 1e-30 and abs(c["gam"]) < 1e-30
              for c in frN[0]["cells"]),
      "Tl=%.6f Tg=%.6f" % (frN[0]["cells"][0]["Tl"],
                           frN[0]["cells"][0]["Tg"]))
check("A6 every frame carries one phaseThermal: qPhase line",
      sum(1 for l in outB.splitlines() if "phaseThermal: qPhase" in l)
      == len(frB) and len(frB) == 41,
      "%d vs %d" % (sum(1 for l in outB.splitlines()
                        if "phaseThermal: qPhase" in l), len(frB)))

# ---------------------------------------------------- B. independent replay
rN = replay(outN, P_NEQ)[0]
rB = replay(outB, P_BOIL)[0]
rC = replay(outC, P_COND)[0]
check("B1 non-equilibrium deck replays from the reported cells alone",
      ok_replay(rN), wstr(rN))
check("B2 boiling deck replays from the reported cells alone",
      ok_replay(rB), wstr(rB))
check("B3 condensation deck replays from the reported cells alone",
      ok_replay(rC), wstr(rC))

# ---------------------------------------------------- C. non-equilibrium physics
c_eq = 0.5 * RHOL * CL + 0.5 * RHOG * CG
T_eq = (0.5 * RHOL * CL * 300.0 + 0.5 * RHOG * CG * 400.0) / c_eq
check("C1 insulated wall at Tw = Tsat leaves phase change idle and holdup "
      "fixed",
      all(abs(c["gam"]) == 0.0 and abs(c["qpc"]) == 0.0
          and abs(c["aPh"] - 0.5) < 1e-15
          for fr in frN for c in fr["cells"])
      and all(fr["qwall"] == 0.0 and fr["qphase"] == 0.0 for fr in frN)
      and all(abs(fr["vm"]) == 0.0 for fr in frN))
tlN = [fr["cells"][0]["Tl"] for fr in frN]
tgN = [fr["cells"][0]["Tg"] for fr in frN]
mono = all(tlN[i + 1] >= tlN[i] - 1e-14 for i in range(len(tlN) - 1)) \
    and all(tgN[i + 1] <= tgN[i] + 1e-14 for i in range(len(tgN) - 1))
check("C2 liquid warms and gas cools monotonically toward equilibrium",
      mono and tlN[-1] > 300.5 and tgN[-1] < 301.5
      and all(tlN[i] <= tgN[i] + 1e-12 for i in range(len(tlN)))
      and tlN[-1] > tlN[0] + 0.9 * (T_eq - 300.0)
      and abs(tgN[-1] - tlN[-1]) < 1e-6,
      "Tl %.6f->%.6f Tg %.6f->%.6f eq %.6f"
      % (tlN[0], tlN[-1], tgN[0], tgN[-1], T_eq))
gap0 = 400.0 - 300.0
gap_final = tgN[-1] - tlN[-1]
check("C3 equilibrium reached is the capacity-weighted T_eq, mixture row "
      "constant",
      all(abs(fr["cells"][0]["Tm"] - T_eq) < 1e-10 for fr in frN)
      and all(abs(c["Tm"] - (c["aPh"] * RHOL * CL * c["Tl"]
                            + (1 - c["aPh"]) * RHOG * CG * c["Tg"])
                  / (c["aPh"] * RHOL * CL + (1 - c["aPh"]) * RHOG * CG))
              < 1e-10 for fr in frN for c in fr["cells"])
      and gap_final < 1e-6,
      "gap %.2e Tm %.9f" % (gap_final, frN[-1]["cells"][0]["Tm"]))
# exact implicit exchange factor: D_new = D_old / (1 + dt K (1/cl+1/cg))
K_N = HIG * (6.0 * 0.25 / DIAM) * AREA * DX
clN = AREA * DX * 0.5 * RHOL * CL
cgN = AREA * DX * 0.5 * RHOG * CG
fac = 1.0 / (1.0 + DT * K_N * (1.0 / clN + 1.0 / cgN))
ratios = [(tgN[i + 1] - tlN[i + 1]) / (tgN[i] - tlN[i])
          for i in range(len(tgN) - 1)]
# the gap shrinks by 0.58 per step, so after ~20 steps it approaches the
# 17-digit rounding floor of the reported temperatures; the exact-factor
# law is graded on the first dozen steps where the gap is still large
check("C4 interphase gap decays by the exact implicit factor each step",
      all(abs(r - fac) < 1e-6 for r in ratios[:12]),
      "got %.10f want %.10f" % (ratios[0], fac))
E0 = AREA * DX * (clN * 300.0 + cgN * 400.0)
check("C5 insulated exchange conserves sensible energy cell by cell",
      all(abs(AREA * DX * (clN * c["Tl"] + cgN * c["Tg"]) - E0)
          <= 1e-8 * E0
          for fr in frN for c in fr["cells"]))
# closed-form mixture drift over n steps: gap = D0 * fac^n
check("C6 closed-form exponential gap matches every frame",
      all(abs((fr["cells"][0]["Tg"] - fr["cells"][0]["Tl"])
              - gap0 * fac ** k) <= 1e-10 * max(1.0, gap0 * fac ** k)
          for k, fr in enumerate(frN)),
      "last gap %.6e vs %.6e"
      % (gap_final, gap0 * fac ** (len(frN) - 1)))

# ---------------------------------------------------- D. boiling physics
aB = [fr["cells"][0]["aPh"] for fr in frB]
gamB = [fr["cells"][0]["gam"] for fr in frB[1:]]
qpcB = [fr["cells"][0]["qpc"] for fr in frB[1:]]
check("D1 boiling holds gam > 0, qpc > 0 and drains liquid holdup",
      all(g > 0.0 for g in gamB) and all(q > 0.0 for q in qpcB)
      and all(aB[i + 1] < aB[i] for i in range(len(aB) - 1))
      and all(fr["qphase"] > 0.0 for fr in frB[1:])
      and all(fr["qwall"] > fr["qphase"] for fr in frB[1:]),
      "a %.4f->%.4f gam0 %.4f" % (aB[0], aB[-1], gamB[0]))
beta_b = BOIL_H * WPERLEN * (400.0 - TSAT) / (LAT * AREA * RHOL)
check("D2 holdup follows the geometric boiling law alpha_n = alpha_0 r^n",
      all(abs(aB[k] - 0.5 * (1.0 - beta_b * DT) ** k)
          <= 1e-10 for k in range(len(aB))),
      "a_end %.10f want %.10f"
      % (aB[-1], 0.5 * (1.0 - beta_b * DT) ** (len(aB) - 1)))
check("D3 boiling wall heat and latent heat agree at every step",
      all(abs(fr["qphase"]
              - sum(c["qpc"] for c in fr["cells"])) <= 1e-6 * abs(fr["qphase"])
          for fr in frB[1:])
      and all(abs(c["qpc"] - LAT * c["gam"] * AREA)
              <= 1e-9 * max(1.0, abs(c["qpc"]))
              for fr in frB for c in fr["cells"]))
tlB = [fr["cells"][0]["Tl"] for fr in frB]
tgB = [fr["cells"][0]["Tg"] for fr in frB]
check("D4 boiling moves the liquid up, draws the gas down to it and "
      "closes the phase gap",
      tlB[-1] > tlB[0] and tgB[-1] < tgB[0]
      and abs(tgB[-1] - tlB[-1]) < 0.1 * (tgB[0] - tlB[0])
      and tlB[-1] < 400.0 and tgB[-1] < 400.0,
      "Tl %.3f->%.3f Tg %.3f->%.3f"
      % (tlB[0], tlB[-1], tgB[0], tgB[-1]))

# ---------------------------------------------------- E. condensation physics
aC = [fr["cells"][0]["aPh"] for fr in frC]
gamC = [fr["cells"][0]["gam"] for fr in frC[1:]]
qpcC = [fr["cells"][0]["qpc"] for fr in frC[1:]]
check("E1 condensation holds gam < 0, qpc < 0 and fills liquid holdup",
      all(g < 0.0 for g in gamC) and all(q < 0.0 for q in qpcC)
      and all(aC[i + 1] > aC[i] for i in range(len(aC) - 1))
      and all(fr["qphase"] < 0.0 for fr in frC[1:])
      and all(fr["qwall"] < fr["qphase"] for fr in frC[1:]),
      "a %.4f->%.4f gam0 %.4f" % (aC[0], aC[-1], gamC[0]))
beta_c = COND_H * WPERLEN * (TSAT - 300.0) / (LAT * AREA * RHOL)
check("E2 drying follows the geometric condensation law "
      "1-alpha_n = (1-alpha_0) r^n",
      all(abs((1.0 - aC[k]) - 0.5 * (1.0 - beta_c * DT) ** k)
          <= 1e-10 for k in range(len(aC))),
      "a_end %.10f want %.10f"
      % (aC[-1], 1.0 - 0.5 * (1.0 - beta_c * DT) ** (len(aC) - 1)))
check("E3 condensed mass is bounded: holdup stays below one and gas side "
      "shrinks",
      all(0.0 < a < 1.0 for a in aC)
      and all(abs(fr["qphase"] - sum(c["qpc"] for c in fr["cells"]))
              <= 1e-6 * abs(fr["qphase"]) for fr in frC[1:]))
tlC = [fr["cells"][0]["Tl"] for fr in frC]
tgC = [fr["cells"][0]["Tg"] for fr in frC]
check("E4 condensation draws the gas down toward the liquid and closes "
      "the phase gap",
      tgC[-1] < tgC[0]
      and abs(tgC[-1] - tlC[-1]) < 0.1 * (tgC[0] - tlC[0])
      and tlC[-1] > 300.0 and tgC[-1] > 300.0
      and abs(tlC[-1] - tlC[0]) < 0.5,
      "Tl %.3f->%.3f Tg %.3f->%.3f"
      % (tlC[0], tlC[-1], tgC[0], tgC[-1]))

# ---------------------------------------------------- F. variants and gates
# F1 wall constitutive split: Tw = Tsat keeps phase change off while the
# wall conductance alpha_p k' dx heats each phase toward Tw
v = mk(srcN, [("wallHeatTransfer 0;", "wallHeatTransfer 5;")], "f_wall")
rc, out = run_text(v, "f_wall")
rw = replay(out, dict(P_NEQ, kwall=5.0 * DX))[0]
frw = parse(out)[0]
check("F1 wall conductance split replays (Tw = Tsat, no phase change)",
      rc == 0 and ok_replay(rw)
      and all(abs(c["gam"]) < 1e-30 for fr in frw for c in fr["cells"])
      and frw[-1]["qwall"] != 0.0 and frw[-1]["qphase"] == 0.0
      and frw[-1]["cells"][0]["Tl"] > 300.0
      and frw[-1]["cells"][0]["Tg"] < 400.0,
      wstr(rw))
# F2 doubled interphase HTC halves the relaxation time
v = mk(srcN, [("interphaseHtc 200;", "interphaseHtc 400;")], "f_hig")
rc, out = run_text(v, "f_hig")
rh = replay(out, dict(P_NEQ, hig=400.0))[0]
frh = parse(out)[0]
gap_h = frh[-1]["cells"][0]["Tg"] - frh[-1]["cells"][0]["Tl"]
check("F2 interphaseHtc 400 replays and narrows the gap by ~2x",
      rc == 0 and ok_replay(rh) and gap_h < 0.6 * gap_final,
      wstr(rh))
# F3 omitted initial phase temperatures default to initial temperature
v = mk(srcN, [("\n        initialLiquidTemperature 300;", ""),
              ("\n        initialGasTemperature 400;", "")], "f_def")
rc, out = run_text(v, "f_def")
frd, decld = parse(out)
rd = replay(out, dict(P_NEQ, tl0=300.0, tg0=300.0))[0]
check("F3 omitted phase initial temperatures fall back to initial "
      "temperature",
      rc == 0 and ok_replay(rd)
      and decld is not None
      and "initialLiquidTemperature 300" in " ".join(decld)
      and "initialGasTemperature 300" in " ".join(decld)
      and all(abs(c["Tl"] - 300.0) < 1e-12 and abs(c["Tg"] - 300.0) < 1e-12
              and abs(c["Tm"] - 300.0) < 1e-12
              for fr in frd for c in fr["cells"]),
      wstr(rd))
# F4 half step on the boiling deck: replay + closed form at the same time
v = mk(srcB, [("dt 0.05;", "dt 0.025;")], "f_dt")
rc, out = run_text(v, "f_dt")
frdt, _ = parse(out)
rdt = replay(out, P_BOIL)[0]
check("F4 dt 0.025 boiling run replays and matches the geometric law",
      rc == 0 and ok_replay(rdt)
      and abs(frdt[-1]["cells"][0]["aPh"]
              - 0.5 * (1.0 - beta_b * 0.025) ** (len(frdt) - 1)) <= 1e-9
      and abs(frdt[-1]["cells"][0]["aPh"] - aB[-1]) < 0.002,
      wstr(rdt))
# F5 cap-limited condensation: huge condensation Htc saturates the gas cap
v = mk(srcC, [("condensationHtc 3000;", "condensationHtc 2000000;")],
       "f_cap")
rc, out = run_text(v, "f_cap")
rcap = replay(out, dict(P_COND, cond=2000000.0))[0]
frc = parse(out)[0]
aCap = [1.0 - 0.5 * (1.0 - RHOG / RHOL) ** k
        for k in range(len(frc))]
# with gam=-(rhoG (1-a) dx/dt) alpha = a + (rhoG/rhoL)(1-a)
check("F5 huge condensationHtc saturates the gas cap and follows "
      "a_n = 1 - (1-a_0)(rhoG/rhoL)^n",
      rc == 0 and ok_replay(rcap)
      and all(abs(fr["cells"][0]["aPh"] - aCap[k]) <= 1e-10
              for k, fr in enumerate(frc))
      and abs(frc[-1]["cells"][0]["gam"]
              + RHOG * (1.0 - frc[-2]["cells"][0]["aPh"]) * DX / DT)
      <= 1e-8,
      wstr(rcap))
# F6 enable false is byte-identical to the block removed on all three decks
for name, src, out in (("neq", srcN, outN), ("boil", srcB, outB),
                       ("cond", srcC, outC)):
    base = drop_block(src)
    rc_b, out_b = run_text(base, "b_" + name)
    dis = mk(src, [("enable true;", "enable false;")], "d_" + name)
    rc_d, out_d = run_text(dis, "d_" + name)
    check("F6_" + name + " enable false and block removed are byte-identical"
          " and carry no phaseThermal output",
          rc_b == 0 and rc_d == 0 and out_b == out_d
          and "phaseThermal" not in out_b and "aPh" not in out_b
          and "Tl " not in out_b and "qpc" not in out_b)

# ---------------------------------------------------- G. refusals
def refuses(tag, text, needle):
    rc, out = run_text(text, tag)
    ok = rc != 0 and needle in out
    check("G_" + tag + " refused with " + repr(needle), ok,
          "rc=%d tail=%r" % (rc, out[-260:] if rc == 0 else ""))


def variant(sub, tag):
    return mk(srcB, sub, tag)


refuses("bad_enable", variant([("enable true;", "enable maybe;")], "g1"),
        "phaseThermal enable must be true or false")
refuses("missing_sat",
        mk(srcB, [("        saturationTemperature 373.15;\n", "")], "g2"),
        "phaseThermal needs saturationTemperature")
refuses("zero_sat", variant([("saturationTemperature 373.15;",
                              "saturationTemperature 0;")], "g3"),
        "phaseThermal saturationTemperature must be positive")
refuses("neg_latent", variant([("latentHeat 2260000;",
                                "latentHeat -1;")], "g4"),
        "phaseThermal latentHeat must be positive")
refuses("zero_boil", variant([("boilingHtc 5000;", "boilingHtc 0;")],
                             "g5"),
        "phaseThermal boilingHtc must be positive")
refuses("neg_cond", variant([("condensationHtc 3000;",
                              "condensationHtc -5;")], "g6"),
        "phaseThermal condensationHtc must be positive")
refuses("zero_hig", variant([("interphaseHtc 200;", "interphaseHtc 0;")],
                            "g7"),
        "phaseThermal interphaseHtc must be positive")
refuses("zero_diam", variant([("interfacialDiameter 0.001;",
                               "interfacialDiameter 0;")], "g8"),
        "phaseThermal interfacialDiameter must be positive")
refuses("bad_tl0", variant([("initialLiquidTemperature 360;",
                             "initialLiquidTemperature 0;")], "g9"),
        "phaseThermal initialLiquidTemperature must be positive")
refuses("bad_tg0", variant([("initialGasTemperature 380;",
                             "initialGasTemperature -3;")], "g10"),
        "phaseThermal initialGasTemperature must be positive")
refuses("unknown_key", variant([("interphaseHtc 200;",
                                 "interphaseHtc 200; bogus 1;")], "g11"),
        "thermal phaseThermal declares unknown key 'bogus'")
# combination gates in the constructor
# 5.734: formation{} now combines with phaseThermal - at tw == tsat the
# wall phase change is idle and the steady state is the exact uniform
# 373.15 K the rock march keeps (intake = storage + far, all zero flux).
formation = ("\nformation\n{\n    conductivity 2;\n"
             "    outerRadius 1;\n    rhoC 2e6;\n    shells 4;\n}\n")
rc, out = run_text(srcN + formation, "g_form")
form_lines = [ln for ln in out.splitlines() if ln.startswith("[chflow] form")]
steady = True
if form_lines:
    toks = form_lines[-1].split()
    try:
        steady = all(abs(float(v) - 373.15) < 1e-9 for v in toks[3:])
    except ValueError:
        steady = False
check("formation combines (rc=0, rock stays at tsat)",
      rc == 0 and len(form_lines) > 0 and steady,
      "rc=%d" % rc)
sixeq = ("\nsixEquation\n{\n    enable true;\n    uG0 1.0; uL0 1.0;\n"
         "    implicitPV true;\n    newtonTol 1e-10;\n"
         "    newtonMaxIter 40;\n}\n")
v = mk(srcN, [
    ("fluid { rhoL 1000; rhoG 20;",
     "fluid { rhoL 1000; rhoG 20; gasR 300;"),
    ("closure { model wallis; slipVelocity 0; }",
     "closure { model dynamic; interfacialDrag 2.0; }"),
    ("boundaries\n{\n    inlet { type sealed; }\n"
     "    outlet { type sealed; }\n}",
     "boundaries\n{\n    inlet { type fixedPressure; p 5e6;"
     " alpha 0.5; temperature 300; }\n"
     "    outlet { type fixedPressure; p 5e6; alpha 0.5;"
     " temperature 300; }\n}" + sixeq),
], "g12")
refuses("sixeq", v, "thermal phaseThermal requires sixEquation"
        " implicitPV with fullyCoupled (the four-row block has no"
        " phase-energy rows)")
# 5.734: the six-row block arm refuses a non-positive gasR (the block
# momentum rows price the live ideal-gas pressure)
v = mk(srcN, [
    ("closure { model wallis; slipVelocity 0; }",
     "closure { model dynamic; interfacialDrag 2.0; }"),
    ("boundaries\n{\n    inlet { type sealed; }\n"
     "    outlet { type sealed; }\n}",
     "boundaries\n{\n    inlet { type fixedPressure; p 5e6;"
     " alpha 0.5; temperature 300; }\n"
     "    outlet { type fixedPressure; p 5e6; alpha 0.5;"
     " temperature 300; }\n}" + sixeq.replace("    implicitPV true;",
                                              "    implicitPV true;\n"
                                              "    fullyCoupled true;")),
], "g12b")
# 5.734: the six-row block arm needs gasR > 0 - the sixEquation arm's own
# EOS gate fires first (the block momentum rows price the live gas pressure)
refuses("sixeq_fcp_nogasr", v, "sixEquation needs the gas EOS"
        " (fluid gasR > 0)")
v = mk(srcN, [("fluid { rhoL 1000; rhoG 20;", "fluid { rhoL 1000; rhoG 20;"
               " gasR 300;")], "g13")
refuses("eos", v, "phaseThermal needs the incompressible two-fluid closure")
net_src = os.path.join(HERE, "cases", "twoFluidNetworkSpan", "case.dict")
if os.path.exists(net_src):
    nsrc = open(net_src).read()
    pt = ("    wallTemperature 300;\n    phaseThermal\n    {\n"
          "        enable true;\n        saturationTemperature 373.15;\n"
          "        latentHeat 2260000;\n        boilingHtc 5000;\n"
          "        condensationHtc 3000;\n        interphaseHtc 200;\n"
          "        interfacialDiameter 0.001;\n    }\n")
    nsrc = nsrc.replace("    wallTemperature 300;\n}", pt + "}")
    refuses("network", nsrc, "thermal phaseThermal is a serial-row feature")

print()
if fails:
    print("%d THPHASE judgment(s) FAILED (of %d):" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d THPHASE judgments passed" % nchecks[0])
