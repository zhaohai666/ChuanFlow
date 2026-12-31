#!/usr/bin/env python3
"""Verification of the phaseThermal phase-change momentum coupling (5.546 PTHMOM).

usage: check_two_fluid_phase_momentum.py <exe> <caseDynamic.dict>
                                             <caseFull.dict>

`thermal{ phaseThermal{ enable true; momentum true; ... } }` couples the wall
boiling/condensation mass flux gam (the previous step's phaseThermalStep
output phaseGain_, reported as the 17-digit cell column `gam`) to the momentum
of the two-fluid slip closure. Mass crossing the wall-driven phase interface
carries the donor phase's momentum: boiling (gam > 0) delivers liquid momentum
to the gas, condensation (gam < 0) gas momentum to the liquid, equal and
opposite so the mixture momentum row is untouched. The receiving phase's
acceleration -|gam| s/(dx m_recv) enters the implicit slip row as a damping
term in the origin-secant denominator:

  closure model dynamic (5.402 reduced two-momentum slip ODE):
      m_recv = alpha_g rhoG (gam > 0) or alpha_l rhoL (gam < 0),
      rate += |gam|/(dx m_recv);
  closure model full (the vM-fixed full gas-momentum arm):
      rate += |gam|/(dx alpha_l alpha_g rho_recv),
      rho_recv = rhoG (gam > 0) or rhoL (gam < 0).

The coupling is opt-in: `momentum false`, the deleted key and every deck
without the key keep the old slip row byte for byte. The algebraic
wallis/zuber closures have no slip momentum row and are refused loudly.

The checker trusts nothing from the kernel: it extracts the old slip from the
reported superficial velocities (vM = vsl + vsg, s = vsg/alpha_g - vsl/alpha_l),
replays the complete slip row of both arms frame by frame from the previous
frame's reported holdup/gam and the new vM (dynamic: Churchill wall friction
and the reduced ODE; full: gas buoyancy, upwind vG dvG/dx convection and the
vM-fixed gas row), and adds source-removed / wrong-receiver / swapped-density
controls, the one-step lag pinned to frame 1, slip damping, twins, a
condensation variant (gam < 0) and the loud refusals.
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE_D = os.path.abspath(sys.argv[2])
CASE_F = os.path.abspath(sys.argv[3])
TMP = tempfile.mkdtemp(prefix="chflow-pthmom-")

D = 0.1
DX = 1.0
N = 5
RHOL = 1000.0
RHOG = 20.0
MUL = 0.01
MUG = 1e-5
DRAG = 50.0
GRAV = 9.80665

P_DYN = dict(arm="dynamic", drag=DRAG, angle=0.0)
P_FULL = dict(arm="full", drag=DRAG, angle=30.0)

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


def drop_line(text, needle):
    lines = [ln for ln in text.splitlines(True) if needle not in ln]
    return "".join(lines)


def strip_echo(text):
    return "\n".join(
        ln for ln in text.splitlines()
        if "phaseThermal momentum:" not in ln)


def parse(out):
    frames = []
    decl = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and len(tok) > 1 and tok[1] == "phaseThermal:":
            if frames == []:
                decl.append(" ".join(tok))
        elif (tok[0] == "twoFluid" and len(tok) > 2
              and tok[1] == "phaseThermal" and tok[2] == "momentum:"):
            decl.append(" ".join(tok))
        elif tok[0] == "t":
            frames.append(dict(t=float(tok[1]), vm=float(tok[3]), cells=[]))
        elif tok[0] == "cell" and frames:
            c = {}
            i = 2
            while i + 1 < len(tok):
                c[tok[i]] = float(tok[i + 1])
                i += 2
            frames[-1]["cells"].append(c)
    return frames, decl


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


def slip_of(c):
    return c["vsg"] / (1.0 - c["aPh"]) - c["vsl"] / c["aPh"]


def replay(frames, P, source=True, mrecv="correct"):
    """Frame-by-frame independent replay of the slip row; returns the worst
    absolute slip / superficial-flux error against the reported frames."""
    arm = P["arm"]
    drag = P["drag"]
    st = math.sin(P["angle"] * math.pi / 180.0)
    worst_s = 0.0
    worst_v = 0.0
    worst_first = 0.0  # step 1 only (the lagged gam is identically zero)
    prev_s = None
    for k in range(1, len(frames)):
        prev = frames[k - 1]
        fr = frames[k]
        dt = fr["t"] - prev["t"]
        if not (dt > 0.0):
            return float("inf"), float("inf"), float("inf")
        vm = fr["vm"]
        aM = (vm - prev["vm"]) / dt
        s_prev = [slip_of(c) for c in prev["cells"]]
        for i in range(N):
            cp = prev["cells"][i]
            cf = fr["cells"][i]
            a = cp["aPh"]
            ag = 1.0 - a
            s_old = s_prev[i]
            gam = cp["gam"] if source else 0.0
            ak = cf["aPh"]
            agk = 1.0 - ak
            rho_m = a * RHOL + ag * RHOG
            if arm == "dynamic":
                loss = 0.0
                if vm != 0.0:
                    mu = a * MUL + ag * MUG
                    re = rho_m * abs(vm) * D / mu
                    fr_pa = churchill(re, 0.0) * (DX / D) * 0.5 \
                        * rho_m * vm * vm
                    loss = fr_pa if vm >= 0 else -fr_pa
                loss += rho_m * GRAV * st * DX
                inv = 1.0 / RHOG - 1.0 / RHOL
                ks = 1.0 + a * ag * (RHOG - RHOL) ** 2 / (RHOL * RHOG)
                drive = inv * (rho_m * aM + loss / DX)
                d = 1.0 / (RHOL * a) + 1.0 / (RHOG * ag)
                rate = drag * abs(s_old) * d / ks
                if gam != 0.0:
                    if mrecv == "correct":
                        mrecv_val = ag * RHOG if gam > 0 else a * RHOL
                    elif mrecv == "swap":
                        mrecv_val = a * RHOL if gam > 0 else ag * RHOG
                    else:  # bare density instead of the phase mass
                        mrecv_val = 1.0
                    rate += abs(gam) / (DX * mrecv_val)
                s_pred = (s_old / dt + drive / ks) / (1.0 / dt + rate)
            else:
                conv = 0.0
                if i + 1 < N:
                    vGi = vm + a * s_old
                    a1 = prev["cells"][i + 1]["aPh"]
                    vGj = vm + a1 * s_prev[i + 1]
                    conv = vGi * (vGj - vGi) / DX
                r = (rho_m - RHOG) * (GRAV * st + aM) - RHOG * conv
                rate = drag * abs(s_old) / (ag * a * RHOG)
                if gam != 0.0:
                    if mrecv == "correct":
                        rrecv = RHOG if gam > 0 else RHOL
                        rate += abs(gam) / (DX * a * ag * rrecv)
                    elif mrecv == "swap":
                        rrecv = RHOL if gam > 0 else RHOG
                        rate += abs(gam) / (DX * a * ag * rrecv)
                    else:  # missing the vM-fixed alpha_l alpha_g factor
                        rrecv = RHOG if gam > 0 else RHOL
                        rate += abs(gam) / (DX * rrecv)
                s_pred = (s_old / dt + r / (a * RHOG)) / (1.0 / dt + rate)
            s_rep = slip_of(cf)
            e_s = abs(s_pred - s_rep)
            worst_s = max(worst_s, e_s)
            if k == 1:
                worst_first = max(worst_first, e_s)
            vsl_p = ak * (vm - agk * s_pred)
            vsg_p = agk * (vm + ak * s_pred)
            worst_v = max(worst_v, abs(vsl_p - cf["vsl"]),
                          abs(vsg_p - cf["vsg"]))
        prev_s = s_prev
    return worst_s, worst_v, worst_first


def wfmt(r):
    return "slip %.2e flux %.2e" % (r[0], r[1])


def last_delta(fr_a, fr_b, key):
    return max(abs(fr_a[-1]["cells"][i][key] - fr_b[-1]["cells"][i][key])
               for i in range(N))


def first_delta(fr_a, fr_b):
    return max(abs(fr_a[1]["cells"][i][k] - fr_b[1]["cells"][i][k])
               for i in range(N) for k in ("vsl", "vsg"))


def uniform_flow(frames):
    """vsl + vsg == vm and the slip read back from every cell frame."""
    worst = 0.0
    for fr in frames:
        for c in fr["cells"]:
            worst = max(worst, abs(c["vsl"] + c["vsg"] - fr["vm"]),
                        abs(c["alpha"] - c["aPh"]))
    return worst


# =====================================================================
# main decks
srcD = open(CASE_D).read()
srcF = open(CASE_F).read()
rcD, outD = run_text(srcD, "dyn")
rcF, outF = run_text(srcF, "full")
frD, declD = parse(outD)
frF, declF = parse(outF)

# ---------------------------------------------------- A. dynamic slip arm
check("A1 dynamic deck runs (5 sections, 10 steps) and echoes the momentum "
      "switch once",
      rcD == 0 and len(frD) == 11 and declD
      and sum(1 for x in declD if "momentum: true" in x) == 1
      and sum(1 for x in declD if "saturationTemperature" in x) == 1,
      "rc=%d frames=%d decl=%r" % (rcD, len(frD), declD))
check("A2 dynamic cells carry the THPHASE columns plus the unchanged "
      "superficial velocities",
      all(set(("aPh", "Tl", "Tg", "Tm", "qpc", "gam", "vsl", "vsg", "s"))
          <= set(frD[0]["cells"][0].keys()) for _ in [0])
      and uniform_flow(frD) < 1e-9,
      "flow=%.2e" % uniform_flow(frD))
rD = replay(frD, P_DYN)
check("A3 dynamic arm: slip row replayed from reported frames closes to "
      "print precision",
      rD[0] < 1e-8 and rD[1] < 1e-8, wfmt(rD))
rDn = replay(frD, P_DYN, source=False)
check("A4 dynamic arm: the same replay without the gam damping fails",
      rDn[0] > 1e-3, wfmt(rDn))
rDs = replay(frD, P_DYN, mrecv="swap")
check("A5 dynamic arm: swapping the receiving-phase mass (a rhoL for "
      "evaporation) fails",
      rDs[0] > 1e-3, wfmt(rDs))
rDb = replay(frD, P_DYN, mrecv="bare")
check("A6 dynamic arm: a bare-density denominator (no phase mass) fails",
      rDb[0] > 1e-3, wfmt(rDb))

# twins: momentum false / deleted key
srcDf = mk(srcD, [("momentum true;", "momentum false;")], "dynfalse")
srcDn = drop_line(srcD, "momentum true;")
rcDf, outDf = run_text(srcDf, "dynfalse")
rcDn, outDn = run_text(srcDn, "dynnokey")
frDf, _ = parse(outDf)
frDn, _ = parse(outDn)
check("A7 momentum false and the deleted key are byte-identical and echo no "
      "momentum line",
      rcDf == 0 and rcDn == 0 and outDf == outDn
      and "phaseThermal momentum" not in outDf,
      "same=%s echo=%s" % (outDf == outDn, "momentum" in outDf))
check("A8 decoupled twin replays without the source (and fails with it)",
      replay(frDf, P_DYN, source=False)[0] < 1e-8
      and replay(frDf, P_DYN, source=True)[0] > 1e-3,
      wfmt(replay(frDf, P_DYN, source=True)))
check("A9 one-step lag: frame 1 is identical to the decoupled twin "
      "(gam(0) = 0), frame 2 already moves",
      first_delta(frD, frDf) == 0.0
      and max(abs(frD[2]["cells"][i][k] - frDf[2]["cells"][i][k])
              for i in range(N) for k in ("vsl", "vsg")) > 1e-5)
check("A10 coupling damps the slip magnitude in every cell at the last frame",
      all(abs(frD[-1]["cells"][i]["s"]) < abs(frDf[-1]["cells"][i]["s"])
          for i in range(N))
      and last_delta(frD, frDf, "vsl") > 1e-3,
      "du=%.2e" % last_delta(frD, frDf, "vsl"))
check("A11 every dynamic frame after t=0 has positive boiling gam, falling "
      "holdup and qpc = L gam A",
      all(c["gam"] > 0 and c["qpc"] > 0
          for fr in frD[1:] for c in fr["cells"])
      and abs(frD[-1]["cells"][0]["qpc"]
              - 2260000.0 * frD[-1]["cells"][0]["gam"]
              * (math.pi * D * D / 4.0)) < 1e-3
      and frD[-1]["cells"][0]["aPh"] < frD[0]["cells"][0]["aPh"])

# ---------------------------------------------------- B. full gas-momentum arm
check("B1 full-closure deck runs (5 sections, 20 steps) and echoes the "
      "momentum switch once",
      rcF == 0 and len(frF) == 21
      and sum(1 for x in declF if "momentum: true" in x) == 1,
      "rc=%d frames=%d decl=%r" % (rcF, len(frF), declF))
check("B2 full arm: slip row (buoyancy + upwind convection + vM-fixed gas "
      "row) replayed from reported frames closes to print precision",
      replay(frF, P_FULL)[0] < 1e-8 and replay(frF, P_FULL)[1] < 1e-8,
      wfmt(replay(frF, P_FULL)))
rFn = replay(frF, P_FULL, source=False)
check("B3 full arm: replay without the gam damping fails",
      rFn[0] > 1e-3, wfmt(rFn))
rFs = replay(frF, P_FULL, mrecv="swap")
check("B4 full arm: swapping the receiving-phase density fails",
      rFs[0] > 1e-3, wfmt(rFs))
rFb = replay(frF, P_FULL, mrecv="bare")
check("B5 full arm: dropping the vM-fixed alpha_l alpha_g factor fails",
      rFb[0] > 1e-3, wfmt(rFb))
srcFf = mk(srcF, [("momentum true;", "momentum false;")], "fullfalse")
srcFn = drop_line(srcF, "momentum true;")
rcFf, outFf = run_text(srcFf, "fullfalse")
rcFn, outFn = run_text(srcFn, "fullnokey")
frFf, _ = parse(outFf)
frFn, _ = parse(outFn)
check("B6 full arm: momentum false and the deleted key are byte-identical "
      "and echo no momentum line",
      rcFf == 0 and rcFn == 0 and outFf == outFn
      and "phaseThermal momentum" not in outFf)
check("B7 full arm decoupled twin replays without the source (and fails "
      "with it)",
      replay(frFf, P_FULL, source=False)[0] < 1e-8
      and replay(frFf, P_FULL, source=True)[0] > 1e-3,
      wfmt(replay(frFf, P_FULL, source=True)))
check("B8 full arm one-step lag and damping: frame 1 identical, later frames "
      "move and every last-frame slip shrinks",
      first_delta(frF, frFf) == 0.0
      and max(abs(frF[2]["cells"][i][k] - frFf[2]["cells"][i][k])
              for i in range(N) for k in ("vsl", "vsg")) > 1e-5
      and all(abs(frF[-1]["cells"][i]["s"]) < abs(frFf[-1]["cells"][i]["s"])
              for i in range(N))
      and last_delta(frF, frFf, "vsl") > 1e-3,
      "first=%.2e last=%.2e" % (first_delta(frF, frFf),
                                last_delta(frF, frFf, "vsl")))

# ---------------------------------------------------- C. condensation (gam < 0)
srcC = mk(srcD, [("wallTemperature 400;", "wallTemperature 300;"),
                 ("initialLiquidTemperature 360;",
                  "initialLiquidTemperature 380;"),
                 ("initialGasTemperature 380;",
                  "initialGasTemperature 390;")], "cond")
rcC, outC = run_text(srcC, "cond")
srcCc = mk(srcC, [("momentum true;", "momentum false;")], "condfalse")
rcCc, outCc = run_text(srcCc, "condfalse")
frC, _ = parse(outC)
frCc, _ = parse(outCc)
check("C1 condensation deck (Tw 300 < Tsat) runs with negative gam in every "
      "cell",
      rcC == 0 and len(frC) == 11
      and all(c["gam"] < 0 and c["qpc"] < 0
              for fr in frC[1:] for c in fr["cells"]))
rC = replay(frC, P_DYN)
check("C2 condensation arm: slip row replayed with the liquid receiving "
      "mass (a rhoL) closes to print precision",
      rC[0] < 1e-8 and rC[1] < 1e-8, wfmt(rC))
rCn = replay(frC, P_DYN, source=False)
rCs = replay(frC, P_DYN, mrecv="swap")
check("C3 condensation controls: source-removed and swapped-density replays "
      "both fail",
      # the liquid receiver (a rhoL) is far heavier than the gas receiver of
      # boiling, so the condensation damping is smaller; the control residual
      # is still four orders above the 1e-11 replay closure
      rCn[0] > 1e-5 and rCs[0] > 1e-3,
      "nosrc %.2e swap %.2e" % (rCn[0], rCs[0]))
check("C4 condensation twin replays without the source, frame 1 matches and "
      "the coupling damps the slip",
      replay(frCc, P_DYN, source=False)[0] < 1e-8
      and first_delta(frC, frCc) == 0.0
      and all(abs(frC[-1]["cells"][i]["s"]) < abs(frCc[-1]["cells"][i]["s"])
              for i in range(N))
      and last_delta(frC, frCc, "vsl") > 1e-4,
      "du=%.2e" % last_delta(frC, frCc, "vsl"))

# ---------------------------------------------------- D. loud refusals
def refuses(tag, text, needle):
    rc, out = run_text(text, tag)
    check("D " + tag + ": refused loudly with '" + needle + "'",
          rc != 0 and needle in out, "rc=%d tail=%r" % (rc, out[-160:]))


refuses("wallis", mk(srcD, [
    ("model dynamic; interfacialDrag 50;",
     "model wallis; slipVelocity 0;")], "wallis"),
        "phaseThermal momentum needs closure model dynamic or full")
refuses("zuber", mk(srcD, [
    ("model dynamic; interfacialDrag 50;", "model zuber;")], "zuber"),
        "phaseThermal momentum needs closure model dynamic or full")
refuses("enablefalse", mk(srcD, [
    ("enable true;", "enable false;")], "enablefalse"),
        "phaseThermal momentum needs enable true")
refuses("nonbool", mk(srcD, [
    ("momentum true;", "momentum yes;")], "nonbool"),
        "phaseThermal momentum must be true or false")
refuses("unknownkey", mk(srcD, [
    ("momentum true;", "momentum true; bogus 1;")], "unknownkey"),
        "phaseThermal declares unknown key 'bogus'")
srcSix = mk(srcD, [
    ("fluid { rhoL 1000; rhoG 20; muL 0.01; muG 1e-5; cL 4180; cG 2100; }",
     "fluid { rhoL 1000; rhoG 20; muL 0.01; muG 1e-5; cL 4180; cG 2100;"
     " gasR 300; }"),
    ("    inlet  { type phaseRates; vsl 0.4; vsg 0.6;"
     " temperature 373.15; }\n"
     "    outlet { type fixedPressure; p 0; temperature 373.15; }",
     "    inlet  { type fixedPressure; p 5e6; alpha 0.5;"
     " temperature 373.15; }\n"
     "    outlet { type fixedPressure; p 5e6; alpha 0.5;"
     " temperature 373.15; }"),
    ("time { dt 0.1; endTime 1.0; reportEvery 1; }",
     "sixEquation { enable true; uG0 0.6; uL0 0.4; }\n"
     "time { dt 0.1; endTime 1.0; reportEvery 1; }")], "sixeq")
refuses("sixeq", srcSix, "thermal phaseThermal requires sixEquation"
        " implicitPV with fullyCoupled (the four-row block has no"
        " phase-energy rows)")

print()
if fails:
    print("FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  - " + f)
    raise SystemExit(1)
print("all %d checks passed" % nchecks[0])
