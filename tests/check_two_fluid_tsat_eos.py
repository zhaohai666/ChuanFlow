#!/usr/bin/env python3
"""5.566 (TSATEOS): saturation temperature from the pure-component
Peng-Robinson fugacity equality inside `thermal phaseThermal`:
  saturationEos { criticalTemperature Tc; criticalPressure Pc;
                  acentricFactor omega; }
Tsat(p) solves ln phi_L(T, p) = ln phi_V(T, p) (cf::pvt::pureVaporPressure,
the PVT layer's PR kernel) for T at each cell pressure of nodePressure()
(fixedPressure anchor + gravity/friction losses averaged to the cell), by
bisection on the monotone p_sat(T) inside (0, Tc); a cell pressure >= Pc is
refused loudly (no subcritical Tsat).

The checker carries a stdlib reimplementation of the same PR cubic + ln phi
+ Wilson-start Newton, pins it on two published anchors (water-like PR
p_sat(373.15 K) = 96461.158 Pa vs 101325 experimental; CO2 PR p_sat(273.15 K)
= 3.477283 MPa vs 3.485 MPa experimental), then replays the vertical static
column cell by cell / frame by frame:
Part A (registered case, wall 474.1 K): Tsat(p) = 474.312883 / 474.164219 /
  474.015192 / 473.865802 / 473.716045 K -> cells 0,1 condense, 2,3,4 boil;
  gam/qpc/alpha replayed.
Part B (boundary pressures +0.3 MPa): Tsat rises with p, all five cells
  condense, cell 4 flips boiling -> condensation, replay closes.
Part C (PCRIT refused at run time): cell pressure >= Pc exits nonzero.
Part D (refusals): option clashes, missing keys, non-positive Tc/Pc, omega
  outside [-1, 1], unknown key, no fixedPressure anchor.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-tsateos-")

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


# ---- stdlib PR (same constants and operation order as pengRobinson.cpp) ----
R_GAS = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
SQRT2 = 1.4142135623730951


def pr_kappa(omega):
    if omega <= 0.491:
        return 0.37464 + 1.54226 * omega - 0.26992 * omega * omega
    return (0.379642 + 1.48503 * omega - 0.164423 * omega * omega
            + 0.016666 * omega * omega * omega)


def cubic_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 * c2 * c2 / 27.0 - c2 * c1 / 3.0 + c0
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    if disc >= 0.0:
        s = math.sqrt(disc)
        u = math.copysign(abs(-q / 2.0 + s) ** (1.0 / 3.0), -q / 2.0 + s)
        v = math.copysign(abs(-q / 2.0 - s) ** (1.0 / 3.0), -q / 2.0 - s)
        return [u + v - c2 / 3.0]
    r = math.sqrt(-p / 3.0)
    t = math.acos(max(-1.0, min(1.0, (-q / 2.0) / math.sqrt((-p / 3.0) ** 3))))
    return [2.0 * r * math.cos((t + 2.0 * math.pi * k) / 3.0) - c2 / 3.0
            for k in range(3)]


def pr_lnphi(Z, A, B):
    lt = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
    return (Z - 1.0) - math.log(Z - B) - A / (2.0 * SQRT2 * B) * lt


def pr_g(T, Tc, Pc, omega, p):
    kap = pr_kappa(omega)
    a_c = OMEGA_A * R_GAS * R_GAS * Tc * Tc / Pc
    b = OMEGA_B * R_GAS * Tc / Pc
    alpha = (1.0 + kap * (1.0 - math.sqrt(T / Tc))) ** 2
    a = a_c * alpha
    A = a * p / (R_GAS * R_GAS * T * T)
    B = b * p / (R_GAS * T)
    rs = cubic_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                     -(A * B - B * B - B * B * B))
    rs = [z for z in rs if z > B * (1.0 + 1e-12)]
    if not rs:
        return 0.0
    return pr_lnphi(min(rs), A, B) - pr_lnphi(max(rs), A, B)


def pure_vapor_pressure(T, Tc, Pc, omega):
    if T >= Tc:
        return 0.0
    p = Pc * math.exp(5.373 * (1.0 + omega) * (1.0 - Tc / T))
    if not (p > 0.0) or not math.isfinite(p):
        p = 1.0e4
    pg = pr_g(T, Tc, Pc, omega, p)
    for _ in range(200):
        if abs(pg) <= 1e-13:
            break
        dp = max(1.0, 1e-4 * p)
        slope = (pr_g(T, Tc, Pc, omega, p + dp) - pg) / dp
        if not math.isfinite(slope) or slope == 0.0:
            break
        step = max(-0.5 * p, min(0.5 * p, -pg / slope))
        p = max(p + step, 1.0)
        pg = pr_g(T, Tc, Pc, omega, p)
        if abs(step) < 1e-13 * p:
            break
    return p


def pr_tsat(p, Tc, Pc, omega):
    hi = Tc * (1.0 - 1.0e-8)
    lo = 0.5 * Tc
    g = 0
    while pure_vapor_pressure(lo, Tc, Pc, omega) > p and g < 24:
        lo *= 0.5
        g += 1
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if pure_vapor_pressure(mid, Tc, Pc, omega) > p:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 1.0e-11 * Tc:
            break
    return 0.5 * (lo + hi)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ---- deck constants / replay ----------------------------------------------
D = 0.1
DX = 1.0
AREA = math.pi * D * D / 4.0
WPERLEN = math.pi * D
N = 5
DT = 0.05
RHOL = 1000.0
RHOG = 20.0
QT = dict(lat=2260000.0, boil=5000.0, cond=3000.0, hig=200.0,
          diam=0.001, kwall=2.0, tw=474.1)
A0 = 0.5
WATER = (647.096, 22.064e6, 0.344)


def stage1(a0, p, tc, pc, om):
    tsat = pr_tsat(p, tc, pc, om)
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


def replay(out, eos, label):
    tc, pc, om = eos
    fr = parse(out)
    w = dict(gam=0.0, qpc=0.0, alpha=0.0, tsat=[])
    if len(fr) < 2:
        w["gam"] = float("inf")
        return w, fr
    for f in fr:
        if len(f["nodes"]) != N + 1 or len(f["cells"]) != N:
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
            tsat, gam = stage1(a0, p, tc, pc, om)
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

EOS = ("saturationEos { criticalTemperature 647.096;"
       " criticalPressure 22.064e6; acentricFactor 0.344; }")
if EOS not in TEXT:
    raise SystemExit("checker: base deck saturationEos line not found")

print("Part P: stdlib PR anchors")
p_w = pure_vapor_pressure(373.15, *WATER)
check(abs(p_w - 96461.158) < 0.05 and abs(rel(p_w, 101325.0)) < 0.05,
      "P: water-like PR p_sat(373.15 K) = %.3f Pa (exp 101325, %.2f%%)"
      % (p_w, 100.0 * (p_w / 101325.0 - 1.0)))
p_c = pure_vapor_pressure(273.15, 304.1282, 7.3773e6, 0.22394)
check(abs(p_c / 3.485e6 - 1.0) < 0.01,
      "P: CO2 PR p_sat(273.15 K) = %.1f Pa (exp 3.485 MPa, %.2f%%)"
      % (p_c, 100.0 * (p_c / 3.485e6 - 1.0)))
grid = [325.0 + 20.0 * k for k in range(14)]
vals = [pure_vapor_pressure(T, *WATER) for T in grid]
check(all(b > a for a, b in zip(vals, vals[1:])),
      "P: p_sat(T) strictly increasing on 325..585 K")
ok("Part P complete")

print("Part A: registered case, Tsat(p) from the PR fugacity equality")
outA, _ = run_text(TEXT, "A_base")
wA, frA = replay(outA, WATER, "A")
check(len(frA) == 21, "A: 21 frames expected (t=0..1), got %d" % len(frA))
pn0 = frA[0]["nodes"]
dp = [pn0[i] - pn0[i + 1] for i in range(N)]
g_p = 510.0 * 9.80665
check(all(abs(d - dp[0]) < 1e-6 for d in dp) and abs(dp[0] - g_p) < 0.01,
      "A: node pressures are the hydrostatic rho g dx = %.4f Pa/section"
      " profile (%.4f)" % (g_p, dp[0]))
check(wA["gam"] < 1e-7, "A: gam replays from PR Tsat(p) (max rel %.3e)"
      % wA["gam"])
check(wA["qpc"] < 1e-7, "A: qpc replays (max rel %.3e)" % wA["qpc"])
check(wA["alpha"] < 1e-9, "A: alpha replays (max dev %.3e)" % wA["alpha"])
exp_nom = [474.312883, 474.164219, 474.015192, 473.865802, 473.716045]
nom_ts = [pr_tsat(p, *WATER) for p in
          [1.6e6, 1.595e6, 1.59e6, 1.585e6, 1.58e6]]
check(all(abs(a - b) < 1e-5 for a, b in zip(nom_ts, exp_nom)),
      "A: PR Tsat at the nominal 1.60 .. 1.58 MPa centres = %s"
      % [round(x, 6) for x in nom_ts])
pcells = [0.5 * (pn0[i] + pn0[i + 1]) for i in range(N)]
exp_ts = [pr_tsat(p, *WATER) for p in pcells]
check(all(abs(a - b) < 1e-6 for a, b in zip(wA["tsat"], exp_ts)),
      "A: Tsat(p) at the five reported cell pressures = %s (expected %s)"
      % ([round(x, 6) for x in wA["tsat"]], [round(x, 6) for x in exp_ts]))
for p, t in zip(pcells, wA["tsat"]):
    check(rel(pure_vapor_pressure(t, *WATER), p) < 1e-6,
          "A: p_sat(Tsat(%.2f Pa)) = %.3f Pa closes the inversion"
          % (p, pure_vapor_pressure(t, *WATER)))
gamA = [c["gam"] for c in frA[1]["cells"]]
check(all(g < 0.0 for g in gamA[:2]) and all(g > 0.0 for g in gamA[2:]),
      "A: condensation at cells 0,1 (Tsat > Tw) and boiling at 2,3,4"
      " (Tsat < Tw): gam %s" % [round(g, 5) for g in gamA])
check(frA[-1]["cells"][0]["aPh"] > A0 and frA[-1]["cells"][4]["aPh"] < A0,
      "A: liquid holdup rises where condensing and falls where boiling")
ok("Part A complete")

print("Part B: boundary pressures +0.3 MPa -> Tsat rises, all condense")
B = TEXT.replace("p 1.6025e6;", "p 1.9025e6;").replace(
    "p 1.5775e6;", "p 1.8775e6;")
outB, _ = run_text(B, "B_highp")
wB, frB = replay(outB, WATER, "B")
check(wB["gam"] < 1e-7, "B: gam replays (max rel %.3e)" % wB["gam"])
check(wB["qpc"] < 1e-7, "B: qpc replays (max rel %.3e)" % wB["qpc"])
check(wB["alpha"] < 1e-9, "B: alpha replays (max dev %.3e)" % wB["alpha"])
check(all(b > a for a, b in zip(wA["tsat"], wB["tsat"])),
      "B: every cell Tsat rises with the pressure (%s -> %s)"
      % ([round(x, 3) for x in wA["tsat"]], [round(x, 3) for x in wB["tsat"]]))
gamB = [c["gam"] for c in frB[1]["cells"]]
check(all(g < 0.0 for g in gamB),
      "B: all five cells condense (%s)" % [round(g, 4) for g in gamB])
check(gamA[4] > 0.0 and gamB[4] < 0.0,
      "B: cell 4 flips boiling -> condensation against Part A (%.5f ->"
      " %.5f)" % (gamA[4], gamB[4]))
ok("Part B complete")

print("Part C: cell pressure at or above Pc is refused at run time")
C = TEXT.replace("p 1.6025e6;", "p 2.3e7;").replace(
    "p 1.5775e6;", "p 2.29e7;")
outC, rcC = run_text(C, "C_pcrit", expect_zero=False)
check(rcC != 0 and "is not below criticalPressure" in outC,
      "C: pressure above criticalPressure exits nonzero (no subcritical"
      " Tsat)")
ok("Part C complete")

print("Part D: refusals")
SEALED = TEXT.replace(
    "inlet { type fixedPressure; p 1.6025e6; alpha 0.5; temperature 300; }",
    "inlet { type sealed; }").replace(
    "outlet { type fixedPressure; p 1.5775e6; temperature 300; }",
    "outlet { type sealed; }")
CURVE = ("saturationCurve { pressure (1.57e6 1.58e6 1.59e6 1.60e6);"
         " temperature (350 375 395 410); }")
refuse = [
    ("const_eos", TEXT.replace(EOS, EOS + " saturationTemperature 400;"),
     "declares saturationEos together with saturationTemperature or"
     " saturationCurve"),
    ("curve_eos", TEXT.replace(EOS, EOS + " " + CURVE),
     "declares saturationEos together with saturationTemperature or"
     " saturationCurve"),
    ("no_tc", TEXT.replace(EOS, "saturationEos { criticalPressure 22.064e6;"
                          " acentricFactor 0.344; }"),
     "saturationEos needs criticalTemperature"),
    ("no_pc", TEXT.replace(EOS, "saturationEos { criticalTemperature 647.096;"
                          " acentricFactor 0.344; }"),
     "saturationEos needs criticalPressure"),
    ("no_omega", TEXT.replace(EOS, "saturationEos { criticalTemperature"
                             " 647.096; criticalPressure 22.064e6; }"),
     "saturationEos needs acentricFactor"),
    ("zero_tc", TEXT.replace("criticalTemperature 647.096;",
                             "criticalTemperature 0;"),
     "criticalTemperature must be positive and finite"),
    ("neg_pc", TEXT.replace("criticalPressure 22.064e6;",
                            "criticalPressure -1e6;"),
     "criticalPressure must be positive and finite"),
    ("omega_hi", TEXT.replace("acentricFactor 0.344;", "acentricFactor 1.5;"),
     "acentricFactor must be finite and in [-1, 1]"),
    ("unknown_key", TEXT.replace("acentricFactor 0.344;",
                                 "acentricFactor 0.344; density 5;"),
     "saturationEos declares unknown key 'density'"),
    ("no_anchor", SEALED,
     "saturationEos reads the cell pressure profile: declare a"
     " fixedPressure"),
]
for tag, text, needle in refuse:
    out_r, rc_r = run_text(text, tag, expect_zero=False)
    check(rc_r != 0 and needle in out_r, "D: %s refused (%s)"
          % (tag, needle))
ok("Part D complete: %d refusals" % len(refuse))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- PR fugacity-equal saturation temperature inside"
      " phaseThermal: Tsat(p) = 474.312883 .. 473.716045 K on the 1.60 .. 1.58"
      " MPa column (cells 0,1 condense / 2,3,4 boil), gam/qpc/alpha replayed"
      " cell by cell (max rel %.2e), +0.3 MPa shifts all five to condensation"
      " and flips cell 4, pressure >= Pc exits nonzero, and %d malformed"
      " declarations are refused" % (NCHECK, wA["gam"], len(refuse)))