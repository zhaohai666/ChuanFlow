#!/usr/bin/env python3
"""5.563 (TSATPRES): pressure-dependent saturation temperature inside
`thermal { phaseThermal { saturationCurve { pressure (...); temperature (...); } } }`.

Tsat(p) is piecewise linear in the cell pressure of the single-pressure
profile nodePressure() (fixedPressure anchor plus friction/gravity losses,
averaged to the cell: p_i = (p_node[i] + p_node[i+1]) / 2), constant outside
the table. The wall phase-change stage reads Tsat(p_i) instead of a constant:
boiling when Tw > Tsat and liquid present, condensation when Tw < Tsat and
gas present.

Part A (registered case): vertical static column (yieldStress holds vM = 0),
cell pressures 1.6000e6 / 1.5950e6 / 1.5900e6 / 1.5850e6 / 1.5800e6 Pa on a
table p (1.57e6 1.58e6 1.59e6 1.60e6) -> T (350 375 395 410) K, wall 400 K:
cells 0,1 condense (Tsat 410 / 402.5 > 400), cells 2,3,4 boil (395 / 385 /
375 < 400). Every frame/cell replayed (Tsat(p) from the reported node
pressures of the previous frame -> gam, qpc, alpha); the report's node
pressures are checked against the hydrostatic profile.
Part B (shifted table): pressure (1.59e6 1.60e6 1.61e6 1.62e6), same T ->
every cell now boils (Tsat 375 / 362.5 / 350 (node and clamped below the
table) < 400); replay closes, and the sign of cell 0's gam flips against
Part A.
Part C (clamping): table p (1.585e6 1.59e6), T (390 380): cells at or above
1.59e6 clamp to t[-1] = 380, at or below 1.585e6 clamp to t[0] = 390; replay
closes.
Part D (twins): a flat curve (400, 400) is frame-for-frame identical to the
constant saturationTemperature 400 deck; the curved table moves the frames.
Part E (refusals): both keys, neither key, missing pressure / temperature,
length mismatch, single point, non-increasing pressure, zero temperature,
unknown curve key, curve without a fixedPressure boundary.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-tsat-")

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


D = 0.1
DX = 1.0
AREA = math.pi * D * D / 4.0
WPERLEN = math.pi * D
N = 5
DT = 0.05
RHOL = 1000.0
RHOG = 20.0
CL = 4180.0
CG = 2100.0
QT = dict(lat=2260000.0, boil=5000.0, cond=3000.0, hig=200.0,
          diam=0.001, kwall=2.0, tw=400.0)
A0 = 0.5


def tsat_of(p, press, temp):
    if not (p > press[0]):
        return temp[0]
    if p >= press[-1]:
        return temp[-1]
    k = 1
    while k + 1 < len(press) and press[k] < p:
        k += 1
    w = (p - press[k - 1]) / (press[k] - press[k - 1])
    return temp[k - 1] + w * (temp[k] - temp[k - 1])


def stage1(P, a0, p):
    tsat = tsat_of(p, P["press"], P["temp"])
    gam = 0.0
    if QT["tw"] > tsat and a0 > 0.0:
        q = QT["boil"] * WPERLEN * DX * a0 * (QT["tw"] - tsat)
        gam = q / (QT["lat"] * AREA)
        cap = RHOL * a0 * DX / DT
        if gam > cap:
            gam = cap
    elif QT["tw"] < tsat and a0 < 1.0:
        q = QT["cond"] * WPERLEN * DX * (1.0 - a0) * (tsat - QT["tw"])
        gam = -q / (QT["lat"] * AREA)
        cap = RHOG * (1.0 - a0) * DX / DT
        if -gam > cap:
            gam = -cap
    return tsat, gam


def parse(out):
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 3:
            frames.append({"t": float(tok[1]), "cells": [], "nodes": {},
                           "qphase": None})
        elif not frames:
            continue
        elif tok[0] == "node" and len(tok) >= 4 and tok[2] == "p":
            frames[-1]["nodes"][int(tok[1])] = float(tok[3])
        elif tok[0] == "cell":
            d = {}
            i = 2
            while i + 1 < len(tok):
                try:
                    d[tok[i]] = float(tok[i + 1])
                except ValueError:
                    d[tok[i]] = tok[i + 1]
                i += 2
            frames[-1]["cells"].append(d)
        elif tok[0] == "phaseThermal:" and len(tok) >= 3:
            if tok[1] == "qPhase":
                frames[-1]["qphase"] = float(tok[2])
    return frames


def replay(out, P):
    fr = parse(out)
    w = dict(gam=0.0, qpc=0.0, alpha=0.0, tsat=[])
    if len(fr) < 2:
        w["gam"] = float("inf")
        return w, fr
    for f in fr:
        if len(f["nodes"]) != N + 1:
            w["gam"] = float("inf")
            return w, fr
    for k in range(1, len(fr)):
        prev = fr[k - 1]
        cur = fr[k]
        qsum = 0.0
        if k == 1:
            w["tsat"] = []
        for i in range(N):
            c0 = prev["cells"][i]
            c = cur["cells"][i]
            a0 = c0["aPh"]
            p = 0.5 * (prev["nodes"][i] + prev["nodes"][i + 1])
            tsat, gam = stage1(P, a0, p)
            if k == 1:
                w["tsat"].append(tsat)
            qpc = QT["lat"] * gam * AREA
            anew = a0 - gam * DT / (RHOL * DX)
            anew = min(max(anew, 0.0), 1.0)
            w["gam"] = max(w["gam"], abs(gam - c["gam"]) / max(1.0, abs(gam)))
            w["qpc"] = max(w["qpc"], abs(qpc - c["qpc"]) / max(1.0, abs(qpc)))
            w["alpha"] = max(w["alpha"], abs(anew - c["aPh"]))
            qsum += c["qpc"]
        if cur["qphase"] is not None:
            w["qpc"] = max(w["qpc"],
                           abs(qsum - cur["qphase"]) / max(100.0, abs(qsum)))
    return w, fr


def run_text(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    out = r.stdout + r.stderr
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s" % (tag, r.returncode,
                                                     out[-1500:]))
    return out, r.returncode


def body(out):
    lines = out.splitlines()
    for k, ln in enumerate(lines):
        tok = ln.replace("[chflow]", "").split()
        if tok[:2] == ["t", "0"]:
            return "\n".join(lines[k:])
    return out


with open(CASE, encoding="utf-8") as fh:
    TEXT = fh.read()

CURVE = ("saturationCurve { pressure (1.57e6 1.58e6 1.59e6 1.60e6);"
         " temperature (350 375 395 410); }")
if CURVE not in TEXT:
    raise SystemExit("checker: base deck curve line not found")
P_A = dict(QT, press=[1.57e6, 1.58e6, 1.59e6, 1.60e6], temp=[350, 375, 395, 410])

print("Part A: registered case, cells across nodes and midpoints")
outA, _ = run_text(TEXT, "A_base")
wA, frA = replay(outA, P_A)
check(len(frA) == 21, "A: 21 frames expected (t=0..1), got %d" % len(frA))
check(all(len(f["nodes"]) == N + 1 and len(f["cells"]) == N for f in frA),
      "A: every frame reports 6 node pressures and 5 cells")
# hydrostatic node profile: 5002 Pa per section (rho = 510, g = 9.81)
pn0 = frA[0]["nodes"]
dp = [pn0[i] - pn0[i + 1] for i in range(N)]
g_p = 510.0 * 9.80665
check(all(abs(d - dp[0]) < 1e-6 for d in dp) and abs(dp[0] - g_p) < 0.01,
      "A: node pressures are the hydrostatic rho g dx = %.4f Pa/section"
      " profile (%.4f)" % (g_p, dp[0]))
check(wA["gam"] < 1e-9, "A: gam replays from Tsat(p) (max dev %.3e)"
      % wA["gam"])
check(wA["qpc"] < 1e-8, "A: qpc replays (max rel %.3e)" % wA["qpc"])
check(wA["alpha"] < 1e-9, "A: alpha replays (max dev %.3e)" % wA["alpha"])
ts = wA["tsat"]
exp_ts = [410.0, 402.5, 395.0, 385.0, 375.0]
check(all(abs(a - b) < 0.05 for a, b in zip(ts, exp_ts)),
      "A: Tsat(p) at the five cell centres = %s (model %s)"
      % ([round(x, 3) for x in ts], exp_ts))
gamA = [c["gam"] for c in frA[1]["cells"]]
check(all(g < 0.0 for g in gamA[:2]) and all(g > 0.0 for g in gamA[2:]),
      "A: condensation at cells 0,1 (Tsat > Tw) and boiling at 2,3,4"
      " (Tsat < Tw): gam %s" % [round(g, 3) for g in gamA])
check(frA[-1]["cells"][0]["aPh"] > A0 and frA[-1]["cells"][4]["aPh"] < A0,
      "A: liquid holdup rises where condensing and falls where boiling")
ok("Part A complete")

print("Part B: shifted table p (1.59e6..1.62e6), same T -> lower Tsat, all boil")
B = TEXT.replace(CURVE,
                 "saturationCurve { pressure (1.59e6 1.60e6 1.61e6 1.62e6);"
                 " temperature (350 375 395 410); }")
P_B = dict(P_A, press=[1.59e6, 1.60e6, 1.61e6, 1.62e6])
outB, _ = run_text(B, "B_shift")
wB, frB = replay(outB, P_B)
check(wB["gam"] < 1e-9, "B: gam replays (max dev %.3e)" % wB["gam"])
check(wB["qpc"] < 1e-8, "B: qpc replays (max rel %.3e)" % wB["qpc"])
check(wB["alpha"] < 1e-9, "B: alpha replays (max dev %.3e)" % wB["alpha"])
expB = [375.0, 362.5, 350.0, 350.0, 350.0]
check(all(abs(a - b) < 0.05 for a, b in zip(wB["tsat"], expB)),
      "B: Tsat(p) = %s" % [round(x, 3) for x in wB["tsat"]])
gamB = [c["gam"] for c in frB[1]["cells"]]
check(all(g > 0.0 for g in gamB),
      "B: all five cells boil (%s)" % [round(g, 3) for g in gamB])
check(gamB[0] > 0.0 > gamA[0],
      "B: cell 0 flips condensation -> boiling against Part A")
ok("Part B complete")

print("Part C: both clamps (table covers only 1.585e6..1.59e6)")
C = TEXT.replace(CURVE,
                 "saturationCurve { pressure (1.585e6 1.59e6);"
                 " temperature (390 380); }")
P_C = dict(P_A, press=[1.585e6, 1.59e6], temp=[390.0, 380.0])
outC, _ = run_text(C, "C_clamp")
wC, frC = replay(outC, P_C)
check(wC["gam"] < 1e-9, "C: gam replays (max dev %.3e)" % wC["gam"])
check(wC["qpc"] < 1e-8, "C: qpc replays (max rel %.3e)" % wC["qpc"])
check(wC["alpha"] < 1e-9, "C: alpha replays (max dev %.3e)" % wC["alpha"])
check(abs(wC["tsat"][0] - 380.0) < 1e-9 and abs(wC["tsat"][1] - 380.0) < 1e-9
      and abs(wC["tsat"][4] - 390.0) < 1e-9,
      "C: Tsat clamps to t[-1]=380 above the table and t[0]=390 below it"
      " (%s)" % [round(x, 3) for x in wC["tsat"]])
ok("Part C complete")

print("Part D: twins")
const = TEXT.replace(CURVE, "saturationTemperature 400;")
outK, _ = run_text(const, "D_const")
flat = TEXT.replace(CURVE,
                    "saturationCurve { pressure (1.57e6 1.60e6);"
                    " temperature (400 400); }")
outF, _ = run_text(flat, "D_flat")
check(body(outF) == body(outK),
      "D: flat curve (400, 400) is frame-for-frame identical to the"
      " constant saturationTemperature 400 deck")
check(body(outA) != body(outK),
      "D: the curved table moves the frames away from the constant-400 twin")
check(outB != outA and outC != outB, "D: the three arms differ")
ok("Part D complete")

print("Part E: refusals")
SEALED = TEXT.replace(
    "inlet { type fixedPressure; p 1.6025e6; alpha 0.5; temperature 300; }",
    "inlet { type sealed; }").replace(
    "outlet { type fixedPressure; p 1.5775e6; temperature 300; }",
    "outlet { type sealed; }")
refuse = [
    ("both", TEXT.replace(CURVE, CURVE + " saturationTemperature 400;"),
     "declares both saturationTemperature and saturationCurve"),
    ("neither", TEXT.replace(CURVE + "\n", ""),
     "needs saturationTemperature or saturationCurve"),
    ("no_pressure", TEXT.replace(CURVE,
                                 "saturationCurve { temperature (450 400); }"),
     "saturationCurve needs pressure"),
    ("no_temperature", TEXT.replace(CURVE,
                                    "saturationCurve { pressure (1e6 2e6); }"),
     "saturationCurve needs temperature"),
    ("len_mismatch", TEXT.replace(CURVE,
                                  "saturationCurve { pressure (1e6 1.5e6 2e6);"
                                  " temperature (450 400); }"),
     "need the same number of points (3 vs 2)"),
    ("single", TEXT.replace(CURVE,
                            "saturationCurve { pressure (1e6);"
                            " temperature (400); }"),
     "needs at least two points"),
    ("dup_pressure", TEXT.replace(CURVE,
                                  "saturationCurve { pressure (1e6 1.5e6 1.5e6);"
                                  " temperature (450 400 380); }"),
     "pressure must be strictly increasing (point 2)"),
    ("down_pressure", TEXT.replace(CURVE,
                                   "saturationCurve { pressure (1.5e6 1.0e6);"
                                   " temperature (450 400); }"),
     "pressure must be strictly increasing (point 1)"),
    ("zero_t", TEXT.replace(CURVE,
                            "saturationCurve { pressure (1e6 2e6);"
                            " temperature (450 0); }"),
     "temperature must be positive"),
    ("unknown_key", TEXT.replace(CURVE,
                                 "saturationCurve { pressure (1e6 2e6);"
                                 " temperature (450 400); density 5; }"),
     "saturationCurve declares unknown key 'density'"),
    ("no_anchor", SEALED,
     "saturationCurve reads the cell pressure profile: declare a"
     " fixedPressure"),
]
for tag, text, needle in refuse:
    out_r, rc_r = run_text(text, tag, expect_zero=False)
    check(rc_r != 0 and needle in out_r,
          "E: %s refused (%s)" % (tag, needle))
ok("Part E complete: %d refusals" % len(refuse))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- Tsat(p) from saturationCurve replays cell by cell"
      " at the hydrostatic node pressures (nodes/midpoints, shifted table,"
      " both clamps), flips cells between condensation and boiling by their"
      " local pressure, a flat curve twins the constant deck frame for"
      " frame, and %d malformed declarations are refused"
      % (NCHECK, len(refuse)))