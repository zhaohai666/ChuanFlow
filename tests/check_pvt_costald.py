#!/usr/bin/env python3
"""batch-olga-pvt: COSTALD (Hankinson-Thomson 1979) verification.

The published closed form is re-derived in Python:

  Vr0 = 1 + a1 (1-Tr)^(1/3) + a2 (1-Tr)^(2/3) + a3 (1-Tr) + a4 (1-Tr)^(4/3)
  Vr1 = (b0 + b1 Tr + b2 Tr^2 + b3 Tr^3) / (Tr - 1.00001)
  a = (-1.52816, 1.43907, -0.81446, 0.190454)   b = (-0.296123, 0.386914,
                                                     -0.0427258, -0.0480645)
  pure:    Vs = V* Vr0 (1 - omega Vr1)
  mixture: V*m = (1/4) sum xi V*i + (3/4)(sum xi V*i^(2/3))(sum xi V*i^(1/3))
           Tcm  = (sum_i xi (V*i Tci)^(1/2))^2 / V*m   (kij = 0 factorised form)
           omegam = sum xi omega_i ;  Vs = V*m Vr0(T/Tcm)(1 - omegam Vr1)

plus: the pure limit of the mixture (one component, fraction 1) must equal
the pure arm at 1e-12, the published worked examples must be reproduced
(API Handbook propane: rho = 530.3009967969844 kg/m3 at M = 44.097 g/mol,
T = 272.03889 K, Tc = 369.83333 K, V* = 2.0008161e-4 m3/mol, w = 0.1532;
chemicals COSTALD_mixture example: Vs = 2.706589e-05 m3/mol at
T = 298 K, xs = (0.4576, 0.5424), Tcs = (512.58, 647.29),
Vcs = (1.17e-4, 5.6e-5), omegas = (0.559, 0.344)), and a non-positive /
out-of-band Tr is refused.

usage: check_pvt_costald.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PVT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

A1, A2, A3, A4 = -1.52816, 1.43907, -0.81446, 0.190454
B0, B1, B2, B3 = -0.296123, 0.386914, -0.0427258, -0.0480645

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want) + 1e-300


def vr01(tr):
    om = 1.0 - tr
    vr0 = 1.0 + A1 * om ** (1 / 3) + A2 * om ** (2 / 3) + A3 * om + A4 * om ** (4 / 3)
    vr1 = (B0 + B1 * tr + B2 * tr * tr + B3 * tr ** 3) / (tr - 1.00001)
    return vr0, vr1


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


src = open(CASE).read()
T = float(re.search(r"costald \{[^}]*temperature ([-+0-9.eE]+)", src, re.S).group(1))
pTc = float(re.search(r"pure \{ Tc ([-+0-9.eE]+)", src).group(1))
pW = float(re.search(r"pure \{ Tc [-+0-9.eE]+; omega ([-+0-9.eE]+)", src).group(1))
pVs = float(re.search(r"pure \{ Tc [-+0-9.eE]+; omega [-+0-9.eE]+; Vstar ([-+0-9.eE]+)", src).group(1))

def nums(tag, src_):
    return [float(v) for v in
            re.search(tag + r" \(([^)]*)\)", src_).group(1).split()]

mFrac = nums("fractions", src)
mTc = nums("Tc", src)
mW = nums("omega", src)
mV = nums("Vstar", src)

rc, out = run(CASE)
check("app ran", rc == 0, out[-200:] if rc else "")

# --- pure arm ---
vr0, vr1 = vr01(T / pTc)
vsPure = pVs * vr0 * (1.0 - pW * vr1)
m = re.search(r"costald pure Vr0 ([-+0-9.eE]+) Vr1 ([-+0-9.eE]+) Vs ([-+0-9.eE]+)", out)
check("pure echoed", m is not None)
if m:
    check("pure Vr0 (1e-12)", near(float(m.group(1)), vr0))
    check("pure Vr1 (1e-12)", near(float(m.group(2)), vr1))
    check("pure Vs (1e-12)", near(float(m.group(3)), vsPure),
          f"{m.group(3)} vs {vsPure}")

# --- mixture arm ---
s = sum(mFrac)
xs = [x / s for x in mFrac]
s1 = sum(x * v for x, v in zip(xs, mV))
s23 = sum(x * v ** (2 / 3) for x, v in zip(xs, mV))
s13 = sum(x * v ** (1 / 3) for x, v in zip(xs, mV))
vm = 0.25 * s1 + 0.75 * s23 * s13
term = sum(x * math.sqrt(v * t) for x, v, t in zip(xs, mV, mTc))
tcm = term * term / vm
wm = sum(x * w for x, w in zip(xs, mW))
v0m, v1m = vr01(T / tcm)
vsMix = vm * v0m * (1.0 - wm * v1m)
m2 = re.search(r"costald mixture Vr0 ([-+0-9.eE]+) Vr1 ([-+0-9.eE]+)"
               r" Vs ([-+0-9.eE]+)", out)
check("mixture echoed", m2 is not None)
if m2:
    check("mixture Vr0 (1e-12)", near(float(m2.group(1)), v0m))
    check("mixture Vr1 (1e-12)", near(float(m2.group(2)), v1m))
    check("mixture Vs (1e-12)", near(float(m2.group(3)), vsMix),
          f"{m2.group(3)} vs {vsMix}")

# --- pure limit of the mixture == the pure arm ---
lim = src.replace("fractions (0.5 0.3 0.2);", "fractions (1.0 0.0 0.0);")
lim = re.sub(r"Tc \(305\.32 369\.89 507\.6\);", "Tc (305.32 305.32 305.32);", lim)
lim = re.sub(r"omega \(0\.1532 0\.2776 0\.3013\);", "omega (0.1532 0.1532 0.1532);", lim)
lim = re.sub(r"Vstar \(2\.09e-4 2\.59e-4 3\.5e-4\);", "Vstar (2.09e-4 2.09e-4 2.09e-4);", lim)
with open("/tmp/_cf_costald_pure.dict", "w") as fh:
    fh.write(lim)
rc2, out2 = run("/tmp/_cf_costald_pure.dict")
check("pure-limit twin ran", rc2 == 0)
m3 = re.search(r"costald mixture Vr0 ([-+0-9.eE]+) Vr1 ([-+0-9.eE]+)"
               r" Vs ([-+0-9.eE]+)", out2)
check("mixture pure limit == pure arm (1e-12)",
      m3 and near(float(m3.group(3)), vsPure),
      m3.group(3) if m3 else "no echo")

# --- external anchors: published worked examples ---
api = src.replace("pure { Tc 305.32; omega 0.1532; Vstar 2.09e-4; }",
                  "pure { Tc 369.83333; omega 0.1532; Vstar 2.0008161e-4; }")
api = api.replace("temperature 300.0;\n    pure",
                  "temperature 272.03889;\n    pure")
with open("/tmp/_cf_costald_api.dict", "w") as fh:
    fh.write(api)
rcA, outA = run("/tmp/_cf_costald_api.dict")
check("API anchor ran", rcA == 0, outA[-150:] if rcA else "")
mA = re.search(r"costald pure Vr0 [-+0-9.eE]+ Vr1 [-+0-9.eE]+ Vs ([-+0-9.eE]+)", outA)
if mA:
    rho = 44.097e-3 / float(mA.group(1))
    check("API propane anchor (1e-9)", near(rho, 530.3009967969844, 1e-9),
          f"{rho}")

chem = src.replace(
    "fractions (0.5 0.3 0.2);", "fractions (0.4576 0.5424 0.0);")
chem = re.sub(r"Tc \(305\.32 369\.89 507\.6\);",
              "Tc (512.58 647.29 512.58);", chem)
chem = re.sub(r"omega \(0\.1532 0\.2776 0\.3013\);",
              "omega (0.559 0.344 0.559);", chem)
chem = re.sub(r"Vstar \(2\.09e-4 2\.59e-4 3\.5e-4\);",
              "Vstar (1.17e-4 5.6e-5 1.17e-4);", chem)
chem = chem.replace("temperature 300.0;\n    pure",
                    "temperature 298.0;\n    pure")
with open("/tmp/_cf_costald_chem.dict", "w") as fh:
    fh.write(chem)
rcB, outB = run("/tmp/_cf_costald_chem.dict")
check("chemicals anchor ran", rcB == 0, outB[-150:] if rcB else "")
mB = re.search(r"costald mixture Vr0 [-+0-9.eE]+ Vr1 [-+0-9.eE]+ Vs ([-+0-9.eE]+)", outB)
if mB:
    check("chemicals mixture anchor (1e-6)",
          near(float(mB.group(1)), 2.706589e-05, 1e-6), mB.group(1))

# --- refusals ---
bad = src.replace("temperature 300.0;\n    pure", "temperature 320.0;\n    pure")
with open("/tmp/_cf_costald_bad.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_costald_bad.dict")
check("reject Tr >= 1 (pure)", rc3 != 0 and "COSTALD" in err3, err3[-120:])

bad = src.replace("temperature 300.0;\n    pure", "temperature 60.0;\n    pure")
with open("/tmp/_cf_costald_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_costald_bad2.dict")
check("reject Tr <= 0.25 (pure)", rc4 != 0)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
