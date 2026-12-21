#!/usr/bin/env python3
"""5.551 (FEEDSRC): opt-in distributed feed momentum and energy sources
(chflow-1d-twofluid).

usage: check_two_fluid_feed_source.py <exe> <caseMom> <caseGasMom>
       <caseHeat>

A `feed { <name> { ... } }` source may declare the axial velocities
`liquidVelocity` / `gasVelocity` (m/s) carried by its injected liquid/gas
mass and the injection `temperature` (K). The momentum source enters the
lumped mixture momentum row as an extra driving pressure
  Fmom = sum over covered cells [ rhoL sL dx uL_inj + sG uG_inj ]   [Pa]
(same sign convention as dpDrive: the residual subtracts it), where
sL = liquidRate/(area*coveredLength) and sG = gasRate*dx/(area*coveredLength).
The energy source adds a conductance
  kFeed_i = area (cL rhoL dx sL + cG sG)                           [W/K]
to the cell's implicit temperature diagonal and kFeed_i * T_inj to the right
hand side (alongside the wall exchange kw*Tw). Keys absent -> no source and
byte-identical output; zero velocities are a declared no-op.

Part A (caseMom.dict, gasR 0 two-section pressure-driven line, whole-pipe
liquid feed with liquidVelocity 0.5): the source run is twin to the same
feed without liquidVelocity and with the inlet pressure raised by Fmom
(same momentum residual, same trajectory; max |dvm|, |dalpha| < 1e-12),
the zero-velocity declaration is byte-identical to the key removed, and
removing the source or flipping its sign moves vm by the expected amount.

Part B (caseGasMom.dict, one-section ideal-gas pressure-driven line fed
with both liquid and gas and both velocities): every frame's reported vm
closes the exact momentum residual (inertia + Churchill wall friction
- pressure drive - Fmom = 0) to 1e-9 relative, while dropping either the
liquid or the gas contribution or flipping its sign fails by > 1e-6.

Part C (caseHeat.dict, sealed two-section thermal line, feed window
[0, 10] m covering section 0 only): each cell's reported temperature closes
  T_new = (cap/dt T_old + kw Tw + kFeed T_inj) / (cap/dt + kw + kFeed)
with cap from the post-feed alpha and gas density rho = p/(gasR T); section
1 (no feed) follows the wall-only closed form and keeps alpha unchanged while
section 0 adds dt*sL holdup; the temperature-free twin follows the same
wall-only form and differs from the source run by more than a kelvin.

Part D: loud refusals - non-number liquidVelocity, liquidVelocity without a
positive liquidRate, gasVelocity without a positive gasRate, non-number /
non-positive temperature, temperature without thermal{}, temperature with
phaseThermal, momentum source with sixEquation, momentum source with a
sealed/rate inlet.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
EXE, CASE_MOM, CASE_GASMOM, CASE_HEAT = [
    os.path.abspath(a) for a in sys.argv[1:5]]
CASE_DIR = os.path.dirname(CASE_MOM)
TMP = tempfile.mkdtemp(prefix="chflow-feedsrc-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)
    return bool(cond)


def ok(msg):
    print("  ok: %s" % msg)


def near(a, b, rtol=0.0, atol=0.0):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


D = 0.05
AREA = math.pi * D * D / 4.0
GASR = 500.0
T0 = 300.0
RHOL = 800.0
MUL = 0.01
MUG = 1e-5
DT_MOM = 0.02
LEN_MOM = 20.0
DT_GAS = 0.01
LEN_GAS = 10.0
DT_HEAT = 0.5
DX_HEAT = 10.0
CL, CG = 4180.0, 2150.0
TINJ = 350.0
TW = 280.0
KW = 5.0


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16.0
    b = (37530.0 / re) ** 16.0
    return 8.0 * ((8.0 / re) ** 12.0 + (a + b) ** -1.5) ** (1.0 / 12.0)


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=CASE_DIR)
    return r.returncode, r.stdout or "", r.stderr or ""


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def parse(stdout):
    frames = []
    cur = None
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            cur = {"t": float(tok[1]), "vm": float(tok[3]), "cells": []}
            frames.append(cur)
        elif tok[0] == "cell" and cur is not None:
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
            c["_i"] = len(cur["cells"])
            cur["cells"].append(c)
    return frames


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


def expect_fatal(name, text, needle):
    rc, blob, err = run_text(text, "rej_" + re.sub(r"\W+", "_", name))
    msg = blob + "\n" + err
    okc = rc != 0 and ("error" in msg or "fatal" in msg) \
        and (needle is None or needle.lower() in msg.lower())
    check(okc, "rejection '%s' expected %r, rc=%d msg=%s"
          % (name, needle, rc, msg.strip()[-220:]))


# =============================================================== Part A =====
print("Part A: liquid feed momentum source equals the driving pressure Fmom")
textA = open(CASE_MOM, encoding="utf-8").read()
outA = run_file(CASE_MOM)
framesA = parse(outA)
check(len(framesA) >= 4 and len(framesA[0]["cells"]) == 2,
      "caseMom expected >=4 frames of 2 cells")
fmom = RHOL * (0.001 / AREA) * 0.5
twin = must_replace(textA, "        liquidVelocity 0.5;\n", "", "novel")
twin = must_replace(twin, "inlet  { type fixedPressure; p 400000;",
                    "inlet  { type fixedPressure; p %.17g;"
                    % (400000.0 + fmom), "pshift")
rc, out_twin, err = run_text(twin, "mom_pshift_twin")
check(rc == 0, "pressure-shift twin failed rc=%d %s" % (rc, err[-200:]))
framesT = parse(out_twin)
max_dv = max_da = 0.0
if len(framesT) == len(framesA):
    for fa, ft in zip(framesA, framesT):
        max_dv = max(max_dv, abs(fa["vm"] - ft["vm"]))
        for ca, ct in zip(fa["cells"], ft["cells"]):
            max_da = max(max_da, abs(ca["alpha"] - ct["alpha"]))
check(len(framesT) == len(framesA) and max_dv < 1e-12 and max_da < 1e-12,
      "source run must equal the pressure-shift twin: |dvm| %.2e, |dalpha| "
      "%.2e" % (max_dv, max_da))
ok("caseMom (liquidVelocity 0.5) is the exact twin of the no-velocity feed "
   "with inlet (p->p+%.6f Pa): max |dvm| %.2e, |dalpha| %.2e"
   % (fmom, max_dv, max_da))

zero = must_replace(textA, "liquidVelocity 0.5;", "liquidVelocity 0;",
                    "zerovel")
rc_z, out_zero, _ = run_text(zero, "mom_zero")
rc_n, out_none, _ = run_text(twin.replace("p %.17g" % (400000.0 + fmom),
                                          "p 400000"), "mom_none")
check(rc_z == 0 and rc_n == 0 and out_zero == out_none,
      "liquidVelocity 0 must be byte-identical to the key removed")
ok("a zero-velocity declaration is byte-identical to the key removed")

framesN = parse(out_none)
vm_last = framesA[-1]["vm"]
vm_none = framesN[-1]["vm"]
check(vm_last > vm_none + 1e-3,
      "the liquid momentum source must speed up vm: %.9g vs no source %.9g"
      % (vm_last, vm_none))
neg = must_replace(textA, "liquidVelocity 0.5;", "liquidVelocity -0.5;",
                   "negvel")
rc_neg, out_neg, _ = run_text(neg, "mom_neg")
framesNeg = parse(out_neg)
vm_neg = framesNeg[-1]["vm"]
check(rc_neg == 0 and vm_neg < vm_none - 1e-3,
      "a negative liquidVelocity must slow vm: %.9g vs no source %.9g"
      % (vm_neg, vm_none))
ok("source on/off/reversed vm at t=0.1: %.6f / %.6f / %.6f m/s"
   % (vm_last, vm_none, vm_neg))

# =============================================================== Part B =====
print("Part B: gas + liquid momentum residual replay on the gasR>0 line")
textB = open(CASE_GASMOM, encoding="utf-8").read()
outB = run_file(CASE_GASMOM)
framesB = parse(outB)
check(len(framesB) >= 4 and len(framesB[0]["cells"]) == 1,
      "caseGasMom expected >=4 frames of 1 cell")
fmom_liq = RHOL * (0.002 / AREA) * 1.5
fmom_gas = (0.01 / AREA) * 20.0
fmom_tot = fmom_liq + fmom_gas
dp_drive = 5.0e6 - 4.5e6


def residual_replay(fmom_use):
    max_rel = 0.0
    prev = None
    for fr in framesB:
        if prev is not None:
            cp, cc = prev["cells"][0], fr["cells"][0]
            a = cp["alpha"]
            rho_g = cp["p"] / (GASR * T0)
            rho_mix = a * RHOL + (1.0 - a) * rho_g
            inertia = rho_mix * LEN_GAS
            u, u_old = fr["vm"], prev["vm"]
            mu = a * MUL + (1.0 - a) * MUG
            v = abs(u)
            if v > 0.0:
                re = rho_mix * v * D / mu
                frc = churchill(re, 0.0) * (LEN_GAS / D) \
                    * 0.5 * rho_mix * v * v
                frc = math.copysign(frc, u)
            else:
                frc = 0.0
            res = inertia * (u - u_old) / DT_GAS + frc - dp_drive - fmom_use
            scale = inertia * (abs(u_old) + 1.0) / DT_GAS \
                + abs(dp_drive) + 1.0
            max_rel = max(max_rel, abs(res) / scale)
        prev = fr
    return max_rel


res_ok = residual_replay(fmom_tot)
check(res_ok < 1e-9, "caseGasMom momentum residual: max rel %.2e" % res_ok)
res_liq = residual_replay(fmom_liq)
res_gas = residual_replay(fmom_gas)
res_none = residual_replay(0.0)
res_neg = residual_replay(fmom_liq - fmom_gas)
check(res_liq > 1e-6, "dropping the gas momentum term must fail: %.2e"
      % res_liq)
check(res_gas > 1e-6, "dropping the liquid momentum term must fail: %.2e"
      % res_gas)
check(res_none > 1e-6, "dropping the whole source must fail: %.2e" % res_none)
check(res_neg > 1e-6, "flipping the gas term sign must fail: %.2e" % res_neg)
ok("reported vm closes inertia + Churchill friction - drive - Fmom "
   "(%.3f liquid + %.3f gas Pa) to %.2e relative; dropping either phase "
   "fails (%.2e / %.2e)" % (fmom_liq, fmom_gas, res_ok, res_liq, res_gas))

twinB = must_replace(textB, "        liquidVelocity 1.5; gasVelocity 20;\n",
                     "", "novelB")
rc_b, out_b, _ = run_text(twinB, "gas_novel")
framesBN = parse(out_b)
check(rc_b == 0 and framesB[-1]["vm"] > framesBN[-1]["vm"] + 0.01,
      "gas+liq momentum source must accelerate vm: %.6f vs %.6f"
      % (framesB[-1]["vm"], framesBN[-1]["vm"]))
ok("caseGasMom source accelerates vm from %.6f to %.6f m/s"
   % (framesBN[-1]["vm"], framesB[-1]["vm"]))

# =============================================================== Part C =====
print("Part C: feed temperature source on the sealed thermal line")
textC = open(CASE_HEAT, encoding="utf-8").read()
outC = run_file(CASE_HEAT)
framesC = parse(outC)
check(len(framesC) >= 4 and len(framesC[0]["cells"]) == 2,
      "caseHeat expected >=4 frames of 2 cells")
len_feed = 10.0
sL = 0.002 / (AREA * len_feed)
sG = 0.01 * DX_HEAT / (AREA * len_feed)
kfeed_cell0 = AREA * (CL * RHOL * DX_HEAT * sL + CG * sG)
kw = KW * DX_HEAT
max_T = 0.0
max_alpha = 0.0
prev = None
for fr in framesC:
    for i, c in enumerate(fr["cells"]):
        a = c["alpha"]
        Tnew = c["T"]
        rho_g = c["p"] / (GASR * Tnew)
        cap = AREA * DX_HEAT * (a * RHOL * CL + (1.0 - a) * rho_g * CG)
        kf = kfeed_cell0 if i == 0 else 0.0
        if prev is not None:
            Told = prev["cells"][i]["T"]
            max_alpha = max(max_alpha, abs(a - prev["cells"][i]["alpha"]
                                           - (DT_HEAT * sL if i == 0
                                              else 0.0)))
            want = (cap / DT_HEAT * Told + kw * TW + kf * TINJ) \
                / (cap / DT_HEAT + kw + kf)
            max_T = max(max_T, abs(Tnew - want))
    prev = fr
check(max_T < 1e-8, "feed temperature closed form: max %.2e K" % max_T)
check(max_alpha < 1e-12, "feed holdup split: max %.2e" % max_alpha)
ok("both sections close the implicit temperature update (max %.2e K): "
   "section 0 heated to %.6f K by kFeed %.6f W/K, section 1 wall-only to "
   "%.6f K"
   % (max_T, framesC[-1]["cells"][0]["T"], kfeed_cell0,
      framesC[-1]["cells"][1]["T"]))

# temperature-free twin: wall-only closed form and a clear gap
twinC = must_replace(textC, "        temperature 350;\n", "", "noT")
rc_c, out_c, _ = run_text(twinC, "heat_noT")
framesCN = parse(out_c)
max_Tn = 0.0
prev = None
for fr in framesCN:
    for i, c in enumerate(fr["cells"]):
        a = c["alpha"]
        Tnew = c["T"]
        rho_g = c["p"] / (GASR * Tnew)
        cap = AREA * DX_HEAT * (a * RHOL * CL + (1.0 - a) * rho_g * CG)
        if prev is not None:
            Told = prev["cells"][i]["T"]
            want = (cap / DT_HEAT * Told + kw * TW) / (cap / DT_HEAT + kw)
            max_Tn = max(max_Tn, abs(Tnew - want))
    prev = fr
gap = abs(framesC[-1]["cells"][0]["T"] - framesCN[-1]["cells"][0]["T"])
check(rc_c == 0 and max_Tn < 1e-8,
      "temperature-free twin must follow the wall-only form: max %.2e"
      % max_Tn)
check(gap > 1.0,
      "feed temperature source must raise section 0 by > 1 K (gap %.4f)"
      % gap)
ok("temperature-free twin closes the wall-only form (max %.2e K) and the "
   "feed source raises section 0 by %.4f K" % (max_Tn, gap))

# =============================================================== Part D =====
print("Part D: loud refusals")
expect_fatal("liquidVelocity non-number",
             must_replace(textA, "liquidVelocity 0.5;",
                          "liquidVelocity abc;", "vnum"),
             "must be a number (m/s)")
expect_fatal("liquidVelocity without liquidRate",
             must_replace(textA, "liquidRate 0.001;",
                          "liquidRate 0;", "vliq0"),
             "liquidVelocity needs a positive liquidRate")
expect_fatal("gasVelocity without gasRate",
             must_replace(textB, "gasRate 0.01;", "gasRate 0;", "vgas0"),
             "gasVelocity needs a positive gasRate")
expect_fatal("temperature non-number",
             must_replace(textC, "temperature 350;", "temperature hot;",
                          "tnum"),
             "must be a number (K)")
expect_fatal("temperature zero",
             must_replace(textC, "temperature 350;", "temperature 0;",
                          "t0"),
             "temperature must be positive and finite (K)")
expect_fatal("temperature negative",
             must_replace(textC, "temperature 350;", "temperature -5;",
                          "tneg"),
             "temperature must be positive and finite (K)")
no_thermal = re.sub(r"\nthermal\n\{[^}]*\}\n", "\n", textC)
expect_fatal("temperature without thermal",
             no_thermal, "needs thermal{}")
pth = must_replace(textC, "    wallTemperature 280;\n}",
                   "    wallTemperature 280;\n    phaseThermal\n    {\n"
                   "        enable true;\n"
                   "        saturationTemperature 373.15;\n"
                   "        latentHeat 2260000;\n"
                   "        boilingHtc 5000;\n"
                   "        condensationHtc 3000;\n"
                   "        interphaseHtc 200;\n"
                   "        interfacialDiameter 0.001;\n"
                   "        initialLiquidTemperature 300;\n"
                   "        initialGasTemperature 300;\n    }\n}",
                   "pth")
expect_fatal("temperature with phaseThermal", pth,
             "conflicts with thermal phaseThermal")
six = must_replace(
    must_replace(textB,
                 "closure { stratified off; model wallis; slipVelocity 0; }",
                 "closure { model dynamic; interfacialDrag 2.0; }", "sixclo"),
    "time { dt 0.01; endTime 0.05; reportEvery 1; }",
    "sixEquation\n{\n    uG0 3.0;\n    uL0 1.0;\n}\n\n"
    "time { dt 0.01; endTime 0.05; reportEvery 1; }", "sixblock")
expect_fatal("momentum with sixEquation", six,
             "conflicts with sixEquation")
seal = must_replace(
    must_replace(textB,
                 "inlet  { type fixedPressure; p 5e6; alpha 0.5; }",
                 "inlet  { type sealed; }", "seali"),
    "outlet { type fixedPressure; p 4.5e6; alpha 0.5; }",
    "outlet { type sealed; }", "sealo")
expect_fatal("momentum with sealed inlet", seal,
             "needs a pressure-driven inlet (fixedPressure)")

print("")
print("checks: %d, failures: %d" % (NCHECK, len(FAILS)))
if FAILS:
    raise SystemExit(1)
print("ALL GREEN")
