#!/usr/bin/env python3
"""5.565 (PHASEVOL): wall phase-change volumetric source in the linear
acoustic pressure equation (chflow-1d-twofluid).

  thermal phaseThermal { volumeSource true; }  +  acoustics { enable true;
  initialGauge ...; soundSpeed ...; openEnd none; implicit false|true; }

Boiling (gam > 0) turns liquid into vapour at rate gam/dx [kg/(m3 s)] per
mixture volume, adding net volume qV = (gam/dx)(1/rhoG - 1/rhoL) [1/s].
The linear acoustic continuity dp'/dt = -rho a^2 du'/dx + rho a^2 qV
receives S_p = rho_mix a^2 qV [Pa/s] on both the explicit leapfrog and the
implicit-midpoint arm, with gam the same step's phaseThermalStep output.

The checker replays the fully discrete coupled step cell by cell / frame by
frame on the sealed 2-section cavity of cases/twoFluidPhaseVolume/case.dict
(uniform field, u = 0, wall 400 K > Tsat 373.15 K):
    gam_n = K_b * alpha_n,   K_b = boilingHtc*4*dx*(Tw-Tsat)/(L_lat*D)
    alpha_{n+1} = alpha_n - gam_n dt/(rhoL dx)
    pA_{n+1} = pA_n + dt * rho_mix(alpha_{n+1}) a^2 (gam_n/dx)(1/rhoG-1/rhoL)
Part A (explicit boiling): alpha/pA/gam/qpc replayed to 1e-9; pA grows
  593.786227 Pa in step 1 to 105937.613294 Pa at t=0.02; face velocities 0.
Part B (implicit midpoint twin): same numbers, replay closes.
Part C (condensation, wall 350 K < Tsat): gam < 0, pA falls to 96928.2 Pa.
Part D (source off): volumeSource false == key deleted byte for byte; pA
  stays at initialGauge while alpha/gam match the source arm.
Part E: 7 malformed declarations refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-pvsrc-")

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


# deck constants (mirrored from cases/twoFluidPhaseVolume/case.dict)
RHOL, RHOG = 1000.0, 20.0
C_SOUND = 100.0
DX = 0.5
DT = 0.002
AREA = math.pi * 0.1 * 0.1 / 4.0
D_PIPE = 0.1
LAT = 2260000.0
TSAT = 373.15
N = 2
P0 = 1e5
A0 = 0.5


def k_of(htc, dT):
    # gam = htc*(pi D dx)*alpha*dT/(latentHeat*area) = htc*4*dx*dT/(L D)*alpha
    return htc * 4.0 * DX * dT / (LAT * D_PIPE)


KB = k_of(5000.0, 400.0 - TSAT)
KC = k_of(3000.0, TSAT - 350.0)


def parse(out):
    frames = []
    cur = None
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            cur = {"t": float(tok[1]), "cells": [], "au": []}
            frames.append(cur)
        elif cur is None:
            continue
        elif tok[0] == "cell":
            cur["cells"].append({
                "alpha": float(tok[3]),
                "pA": float(tok[tok.index("pA") + 1]),
                "aPh": float(tok[tok.index("aPh") + 1]),
                "gam": float(tok[tok.index("gam") + 1]),
                "qpc": float(tok[tok.index("qpc") + 1]),
            })
        elif tok[0] == "aunode":
            cur["au"].append(float(tok[3]))
    return frames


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


def replay(frames, mode, label):
    """mode: 'boil' (gam = KB*a) or 'cond' (gam = -KC*(1-a))."""
    a = A0
    p = P0
    gam_saved = 0.0
    ga = gp = gg = gq = 0.0
    max_u = 0.0
    for k, fr in enumerate(frames):
        gam_expect = gam_saved  # frame k reports the gam of the last step
        for i in range(N):
            c = fr["cells"][i]
            ga = max(ga, abs(c["aPh"] - a))
            gp = max(gp, abs(c["pA"] - p) / max(1.0, abs(p)))
            gg = max(gg, abs(c["gam"] - gam_expect)
                     / max(1.0, abs(gam_expect)))
            gq = max(gq, abs(c["qpc"] - LAT * gam_expect * AREA)
                     / max(1.0, abs(LAT * gam_expect * AREA)))
        for u in fr["au"]:
            max_u = max(max_u, abs(u))
        if k + 1 < len(frames):
            gam = KB * a if mode == "boil" else -KC * (1.0 - a)
            gam_saved = gam
            an = a - gam * DT / (RHOL * DX)
            rho = an * RHOL + (1.0 - an) * RHOG
            p = p + DT * rho * C_SOUND * C_SOUND * (gam / DX) \
                * (1.0 / RHOG - 1.0 / RHOL)
            a = an
    check(ga < 1e-12, "%s: alpha (aPh) replay closes (max %.3e)"
          % (label, ga))
    check(gp < 1e-9, "%s: pA replay closes (max rel %.3e)" % (label, gp))
    check(gg < 1e-12, "%s: gam = K*alpha replay closes (max rel %.3e)"
          % (label, gg))
    check(gq < 1e-12, "%s: qpc = latentHeat*gam*area closes (max rel %.3e)"
          % (label, gq))
    check(max_u < 1e-9, "%s: sealed uniform cavity keeps all face velocities"
          " at 0 (max |u| = %.3e)" % (label, max_u))
    return a, p


with open(CASE, encoding="utf-8") as fh:
    TEXT = fh.read()

print("Part A: explicit linear acoustics, boiling (Tw 400 K > Tsat 373.15 K)")
outA, _ = run_text(TEXT, "A_explicit")
frA = parse(outA)
check(len(frA) == 11 and all(len(f["cells"]) == N for f in frA),
      "A: 11 frames x 2 cells parsed")
check(abs(KB - 1.1880530973451327) < 1e-12,
      "A: K_b = htc*4*dx*dT/(L*D) = %.13f" % KB)
aA, pA = replay(frA, "boil", "A")
check(abs(aA - 0.49997623944617592) < 1e-12,
      "A: final alpha = 0.499976239446 (boiling liquid loss %.3e/s)"
      % (KB / (RHOL * DX)))
check(abs(pA - 105937.613294) < 1e-3,
      "A: final pA = %.6f Pa matches closed-form recurrence" % pA)
dp1 = frA[1]["cells"][0]["pA"] - frA[0]["cells"][0]["pA"]
rho1 = (A0 - KB * A0 * DT / (RHOL * DX)) * RHOL \
    + (1.0 - (A0 - KB * A0 * DT / (RHOL * DX))) * RHOG
dp1_closed = DT * rho1 * C_SOUND ** 2 * ((KB * A0) / DX) \
    * (1.0 / RHOG - 1.0 / RHOL)
check(abs(dp1 - dp1_closed) < 1e-5,
      "A: step-1 pA jump %.6f Pa = rho a^2 dt qV (%.6f)" % (dp1, dp1_closed))
check(dp1 > 0.0 and frA[-1]["cells"][0]["pA"] > frA[0]["cells"][0]["pA"],
      "A: boiling volume source raises the pressure monotonically")
ok("Part A complete")

print("Part B: implicit midpoint twin")
B = TEXT.replace("implicit false;", "implicit true;")
outB, _ = run_text(B, "B_implicit")
frB = parse(outB)
replay(frB, "boil", "B")
EB = max(abs(frB[k]["cells"][i]["pA"] - frA[k]["cells"][i]["pA"])
         for k in range(11) for i in range(N))
EBa = max(abs(frB[k]["cells"][i]["aPh"] - frA[k]["cells"][i]["aPh"])
          for k in range(11) for i in range(N))
check(EB < 1e-5 and EBa < 1e-12,
      "B: implicit midpoint matches the explicit arm (pA %.2e, alpha %.2e)"
      % (EB, EBa))
ok("Part B complete")

print("Part C: condensation (Tw 350 K < Tsat 373.15 K)")
C = TEXT.replace("wallTemperature 400;", "wallTemperature 350;")
outC, _ = run_text(C, "C_cond")
frC = parse(outC)
aC, pC = replay(frC, "cond", "C")
check(abs(pC - 96928.2144318) < 1e-3,
      "C: final pA = %.6f Pa matches the condensation recurrence" % pC)
check(frC[-1]["cells"][0]["gam"] < 0.0
      and frC[-1]["cells"][0]["pA"] < frC[0]["cells"][0]["pA"],
      "C: condensation (gam = %.6f) lowers the pressure" %
      frC[-1]["cells"][0]["gam"])
check(aC > A0, "C: condensation adds liquid (alpha %.10f > 0.5)" % aC)
ok("Part C complete")

print("Part D: source-off twin")
D1 = TEXT.replace("        volumeSource true;\n", "")
D2 = TEXT.replace("        volumeSource true;\n",
                  "        volumeSource false;\n")
outD1, _ = run_text(D1, "D_deleted")
outD2, _ = run_text(D2, "D_false")
check(body(outD1) == body(outD2),
      "D: volumeSource false is byte-identical to the deleted key")
frD = parse(outD1)
pdev = max(abs(frD[k]["cells"][i]["pA"] - P0)
           for k in range(11) for i in range(N))
check(pdev == 0.0, "D: without the source pA stays at initialGauge"
      " (max dev %.3e)" % pdev)
same_a = max(abs(frD[k]["cells"][i]["aPh"] - frA[k]["cells"][i]["aPh"])
             for k in range(11) for i in range(N))
same_g = max(abs(frD[k]["cells"][i]["gam"] - frA[k]["cells"][i]["gam"])
             for k in range(11) for i in range(N))
check(same_a < 1e-13 and same_g < 1e-13,
      "D: the phase state is untouched by the acoustic source (alpha %.2e,"
      " gam %.2e)" % (same_a, same_g))
maxu = max(abs(u) for f in frD for u in f["au"])
check(maxu == 0.0, "D: face velocities stay exactly 0")
ok("Part D complete")

print("Part E: refusals")
refusals = [
    ("no_acoustics", TEXT.replace(
        "acoustics\n{\n    enable true;\n    initialGauge 1e5;\n"
        "    soundSpeed 100;\n    cfl 0.5;\n    openEnd none;\n"
        "    implicit false;\n}\n", ""),
     "phaseThermal volumeSource needs an enabled acoustics{} block"),
    ("acoustics_off", TEXT.replace(
        "acoustics\n{\n    enable true;",
        "acoustics\n{\n    enable false;"),
     "phaseThermal volumeSource needs an enabled acoustics{} block"),
    ("nonlinear", TEXT.replace(
        "fluid { rhoL 1000;", "fluid { rhoL 1000; gasR 287;").replace(
        "    enable true;\n    initialGauge 1e5;\n    soundSpeed 100;\n"
        "    cfl 0.5;\n    openEnd none;\n    implicit false;",
        "    enable true;\n    initialGauge 1e5;\n    nonlinear true;\n"
        "    cfl 0.5;\n    openEnd none;"),
     "phaseThermal volumeSource is a linear-acoustics source"),
    ("no_soundSpeed", TEXT.replace(
        "fluid { rhoL 1000;", "fluid { rhoL 1000; gasR 287;").replace(
        "    soundSpeed 100;\n", ""),
     "phaseThermal volumeSource needs a declared acoustics soundSpeed"),
    ("bad_word", TEXT.replace("volumeSource true;", "volumeSource maybe;"),
     "phaseThermal volumeSource must be true or false"),
    ("enable_off", TEXT.replace(
        "        enable true;\n        saturationTemperature",
        "        enable false;\n        saturationTemperature"),
     "phaseThermal volumeSource needs enable true"),
    ("unknown_key", TEXT.replace("        volumeSource true;\n",
                                 "        flavour 1;\n"),
     "thermal phaseThermal declares unknown key 'flavour'"),
]
for tag, text, needle in refusals:
    out_r, rc_r = run_text(text, tag, expect_zero=False)
    check(rc_r != 0 and needle in out_r, "E: %s refused (%s)" % (tag, needle))
ok("Part E complete: %d refusals" % len(refusals))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- wall phase-change volume source qV = gam/dx"
      " (1/rhoG - 1/rhoL) enters the linear acoustic continuity as"
      " rho a^2 qV: explicit and implicit arms replay to 1e-9 (pA"
      " 100000 -> 105937.613294 Pa boiling, 96928.214432 Pa condensing),"
      " the source-off twin is byte-identical with pA frozen, and %d"
      " malformed declarations are refused"
      % (NCHECK, len(refusals)))