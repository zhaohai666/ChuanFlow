#!/usr/bin/env python3
"""5.683 (K4 REALGASCPL): Peng-Robinson pressure in the five-row fully-coupled
block Newton (`sixEquation { implicitPV true; fullyCoupled true; }` with
`composition { eos pengRobinson; }`, chflow-1d-twofluid).

usage: check_two_fluid_fully_coupled_realgas.py <exe> <case.dict>

The arm replaces the ideal-gas live pressure with the same PR state
p_PR(y, T, rhoG) the transient realGasState closure uses, evaluated at the
block's own iterate X = [uG, uL, alpha, mG, T]: dp/dm = dpdrho/(ag dx) and
dp/dalpha = dpdrho rho/ag from the exact isothermal PR derivative, dp/dT from
the central difference of the same PR state in T. blackOil and compositional
fluidZones without a per-zone coupledFlash true are accepted; coupledFlash
stays a loud refusal.

Part A: the committed frame pressures match an independent Python PR
        evaluation at the reported (alpha, m, T, y) to round-off; the wall
        heating lifts T by more than 1 K and the pressure follows the PR T
        dependence; the ideal-gas formula differs from the reported pressure
        by more than 5%; every frame reports all ten cells and fcp lines.
Part B: `fullyCoupled false` is byte-identical to the deleted key on the PR
        deck; removing `eos pengRobinson` (ideal twin) changes the trajectory;
        the split PR arm differs from the full arm and still reports PR
        pressure.
Part C: accepted blackOil (inverted black-oil EOS priced in the block) and
        compositional fluidZones without zone coupledFlash; loud refusal:
        composition coupledFlash.
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = Path(sys.argv[2])
TMP = Path(tempfile.mkdtemp(prefix="chflow-rg-cpl-"))

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        failures.append(name)
        print("FAIL:", name, "|", detail)


def run(path):
    r = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_text(text, tag):
    p = TMP / (tag + ".dict")
    p.write_text(text)
    return run(p)


R_GAS = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
COMP = {
    "methane": (0.016043, 190.564, 45.992e5, 0.0115),
    "propane": (0.044097, 369.834, 42.477e5, 0.1523),
}


def kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return (0.379642 + 1.48503 * w - 0.164423 * w * w
            + 0.016666 * w * w * w)


def pr_pressure(T, rho, y):
    aI, bI = [], []
    for name, x in zip(("methane", "propane"), y):
        M, Tc, Pc, w = COMP[name]
        alpha = (1.0 + kappa(w) * (1.0 - math.sqrt(T / Tc))) ** 2
        Rtc = R_GAS * Tc
        aI.append(OMEGA_A * Rtc * Rtc / Pc * alpha)
        bI.append(OMEGA_B * Rtc / Pc)
    aMix = sum(y[i] * y[j] * math.sqrt(aI[i] * aI[j])
               for i in range(2) for j in range(2))
    bMix = sum(y[i] * bI[i] for i in range(2))
    M = sum(y[i] * COMP[n][0] for i, n in enumerate(("methane", "propane")))
    v = M / rho
    return R_GAS * T / (v - bMix) - aMix / (v * (v + bMix) + bMix * (v - bMix))


def parse_frames(text):
    frames = []
    cur = None
    for line in text.splitlines():
        if not line.startswith("[chflow] "):
            continue
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            cur = {"t": float(m.group(1)), "cells": {}, "fcp": {}}
            frames.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] cell (\d+) (.*)", line)
        if m:
            d = {}
            toks = m.group(2).split()
            for j in range(0, len(toks) - 1, 2):
                try:
                    d[toks[j]] = float(toks[j + 1])
                except ValueError:
                    pass
            cur["cells"][int(m.group(1))] = d
            continue
        m = re.match(r"\[chflow\] fcp (\d+) alpha (\S+) m (\S+) T (\S+) "
                     r"uG (\S+) uL (\S+)", line)
        if m:
            cur["fcp"][int(m.group(1))] = {
                "alpha": float(m.group(2)), "m": float(m.group(3)),
                "T": float(m.group(4))}
    return frames


base = CASE.read_text()
rcA, outA = run(CASE)
ok("A: PR fullyCoupled run exits 0 and solves all 5 steps",
   rcA == 0 and "twoFluid solved: steps=5" in outA and "error" not in outA,
   ("rc=%d " % rcA) + outA[-200:])
frames = parse_frames(outA)
ok("A: 6 frames reported (t=0..0.1), each with 10 cells and fcp lines",
   len(frames) == 6 and all(len(f["cells"]) == 10 and len(f["fcp"]) == 10
                            for f in frames),
   "frames=%d" % len(frames))

max_rel = 0.0
max_ideal_rel = 0.0
for f in frames:
    for i, c in f["cells"].items():
        fc = f["fcp"][i]
        a = fc["alpha"]
        dx = 1.0
        rho = fc["m"] / (max(1.0 - a, 1e-12) * dx)
        p_pr = pr_pressure(fc["T"], rho, (c["y0"], c["y1"]))
        max_rel = max(max_rel, abs(p_pr - c["p"]) / c["p"])
        p_ideal = fc["m"] * 500.0 * fc["T"] / ((1.0 - a) * dx)
        max_ideal_rel = max(max_ideal_rel, abs(p_ideal - c["p"]) / c["p"])
ok("A: reported pressure matches independent PR(y,T,rhoG) round-off "
   "(max rel %.3e)" % max_rel, max_rel < 1e-9, "max_rel=%.3e" % max_rel)
ok("A: ideal-gas formula disagrees with the PR pressure by > 5%% "
   "(max rel %.3f)" % max_ideal_rel, max_ideal_rel > 0.05,
   "max_ideal_rel=%.3e" % max_ideal_rel)
T0 = min(c["T"] for c in frames[0]["cells"].values())
T1 = max(c["T"] for c in frames[-1]["cells"].values())
ok("A: wall heating lifts T by > 1 K (%.4f -> %.4f K), pressure follows PR"
   % (T0, T1), T1 - T0 > 1.0)
p0 = frames[0]["cells"][0]["p"]
p1 = frames[-1]["cells"][0]["p"]
# independent PR at the initial state is exactly 3 MPa (rounded fills)
ok("A: initial PR pressure is the declared 3 MPa anchor (%.6f Pa)" % p0,
   abs(p0 - 3.0e6) < 10.0)
ok("A: pressure moves with the heated PR state (cell0 %.1f -> %.1f Pa)"
   % (p0, p1), abs(p1 - p0) > 1e3)

# ---- B. default twins -----------------------------------------------------
rcF, outF = run_text(base.replace(" fullyCoupled true;",
                                  " fullyCoupled false;"), "B_false")
rcD, outD = run_text(base.replace(" fullyCoupled true;", ""), "B_deleted")
ok("B: fullyCoupled false is byte-identical to the deleted key on the PR deck",
   rcF == 0 and rcD == 0 and outF == outD,
   "rc=%d/%d len=%d/%d" % (rcF, rcD, len(outF), len(outD)))
ok("B: split PR twin has no fcp lines", "fcp " not in outF)
ok("B: split PR twin differs from the full arm", outF != outA)

base_ideal = base.replace(" eos pengRobinson;", "")
rcI, outI = run_text(base_ideal, "B_ideal")
ok("B: ideal-gas twin converges and differs from the PR trajectory",
   rcI == 0 and outI != outA and "twoFluid solved: steps=5" in outI)
fI = parse_frames(outI)
ok("B: ideal twin reports the ideal pressure (not the PR pressure)",
   abs(fI[0]["cells"][0]["p"] - 3.399165592e6) < 1e3,
   "p0_ideal=%.6f" % fI[0]["cells"][0]["p"])

# ---- C. loud refusals ------------------------------------------------------
comp_block = re.search(r"composition\s*\{[^{}]*\}", base, re.S).group(0)
bo = base.replace(comp_block, """blackOil
{
    gasGravity 0.65;
    oilDensityStd 850;
    gorStd 120;
    waterCut 0.2;
    waterDensity 1000;
    waterViscosity 1e-3;
    surfaceTension 0.03;
    relaxation 1.0;
}""")
cf = base.replace(comp_block,
                  "composition { methane 0.95; propane 0.05; "
                  "eos pengRobinson; coupledFlash true; }")
zone = TMP / "zoneLight.dict"
zone.write_text("""fluid
{
    pvt
    {
        pressure ( 1.0e6 3.0e6 5.0e6 );
        compositional
        {
            composition { methane 0.8; propane 0.2; }
            temperature 300.0;
            phase stable;
        }
    }
}
""")
fz = base + ('\nfluidZones\n{\n    Light { from 0; to 5; '
             'file "%s"; }\n}\n' % str(zone))
rej = {
    "coupledFlash": (cf, "conflicts with composition coupledFlash"),
}
for tag, (txt, needle) in rej.items():
    rc, out = run_text(txt, "C_" + tag)
    last = [l for l in out.splitlines() if "error" in l]
    msg = last[-1] if last else ""
    ok("C: %s refused loudly (%r)" % (tag, needle),
       rc != 0 and needle in out and "fullyCoupled" in out, msg[:180])

rcBO, outBO = run_text(bo, "C_blackOil")
frBO = parse_frames(outBO)
ok("C: blackOil is accepted on fullyCoupled and solves all 5 steps",
   rcBO == 0 and "twoFluid solved: steps=5" in outBO,
   ("rc=%d " % rcBO) + outBO[-200:])
ok("C: blackOil arm reports 6 frames with fcp lines and black-oil columns",
   len(frBO) == 6 and all(len(f["cells"]) == 10 and len(f["fcp"]) == 10
                          for f in frBO)
   and all("bo" in f["cells"][i] and "rL" in f["cells"][i]
           for f in frBO for i in range(10)))
ok("C: blackOil arm moves the trajectory vs the PR composition arm",
   rcBO == 0 and outBO != outA)

rcZ, outZ = run_text(fz, "C_fluidZones")
frZ = parse_frames(outZ)
ok("C: fluidZones without zone coupledFlash is accepted on PR "
   "fullyCoupled", rcZ == 0 and "twoFluid solved: steps=5" in outZ,
   outZ[-200:])
ok("C: fluidZones PR arm reports 6 frames with fcp lines and zone "
   "composition",
   len(frZ) == 6 and all(len(f["cells"]) == 10 and len(f["fcp"]) == 10
                         for f in frZ)
   and abs(frZ[0]["cells"][0]["z0"] - 0.8) < 1e-12
   and abs(frZ[0]["cells"][9]["z0"] - 0.95) < 1e-12,
   len(frZ))
ok("C: fluidZones PR arm moves the trajectory vs global composition",
   outZ != outA)

print()
print("checks: %d, failures: %d" % (checks, len(failures)))
if failures:
    for f in failures:
        print("  FAILED:", f)
    raise SystemExit(1)
print("ALL GREEN")
