#!/usr/bin/env python3
"""batch-olga-pvt: Sutton package verification (gas pseudo-criticals,
Wichert-Aziz sour correction, Lee-Gonzalez-Eakin viscosity).

Published closed forms re-derived in Python (field units, converted on
comparison):

  Sutton 1985 (SPE 14265):
      Tpc[degR] = 169 + 314 g - 71.3 g^2
      Ppc[psia] = 787 - 147 g - 7.5 g^2
  Wichert-Aziz 1972 (A = yH2S + yCO2, B = yH2S):
      eps  = 120 (A^0.9 - A^1.6) + 15 (B^0.5 - B^4.0)
      Tpc' = Tpc - eps ;  Ppc' = Ppc Tpc' / (Tpc + B (1-B) eps)
  Lee-Gonzalez-Eakin 1966 (SPE 1340-PA; T degR, rho lbm/ft3, MW g/mol):
      mu[cP] = 1e-4 kv exp( xv (rho/62.4)^yv )
      kv = (9.4 + 0.02 MW) T^1.5 / (209 + 19 MW + T)
      xv = 3.5 + 986.4/T + 0.01 MW ;  yv = 2.4 - 0.2 xv

Plus the sweet-gas twin (h2s = co2 = 0): eps == 0 bitwise, so the corrected
line equals the Sutton line exactly.

usage: check_pvt_gas_pvt.py <pvtExe> <caseDict>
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

K_PER_R = 1.0 / 1.8
PA_PER_PSIA = 6894.757293168
LBFT3_PER_KGM3 = 0.0624279606
PAS_PER_CP = 1.0e-3
MW_AIR = 28.964

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want) + 1e-300


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


src = open(CASE).read()
g = float(re.search(r"specificGravity ([-+0-9.eE]+)", src).group(1))
T = float(re.search(r"gasPvt \{[^}]*temperature ([-+0-9.eE]+)", src, re.S).group(1))
rho = float(re.search(r"gasDensity ([-+0-9.eE]+)", src).group(1))
yH2S = float(re.search(r"h2s ([-+0-9.eE]+)", src).group(1))
yCO2 = float(re.search(r"co2 ([-+0-9.eE]+)", src).group(1))

rc, out = run(CASE)
check("app ran", rc == 0, out[-200:] if rc else "")

m = re.search(r"gasPvt sutton Tpc ([-+0-9.eE]+) Ppc ([-+0-9.eE]+)", out)
check("sutton line echoed", m is not None)
m2 = re.search(r"gasPvt wichertAziz Tpc ([-+0-9.eE]+) Ppc ([-+0-9.eE]+)", out)
check("wichertAziz line echoed", m2 is not None)
m3 = re.search(r"gasPvt lge MW ([-+0-9.eE]+) T ([-+0-9.eE]+) rho ([-+0-9.eE]+)"
               r" mu ([-+0-9.eE]+)", out)
check("lge line echoed", m3 is not None)

# --- published arms re-derived ---
tpcR = 169.0 + 314.0 * g - 71.3 * g * g
ppcPsia = 787.0 - 147.0 * g - 7.5 * g * g
A = yH2S + yCO2
B = yH2S
eps = 120.0 * (A ** 0.9 - A ** 1.6) + 15.0 * (B ** 0.5 - B ** 4.0)
tpcAdjR = tpcR - eps
ppcAdjPsia = ppcPsia * tpcAdjR / (tpcR + B * (1.0 - B) * eps)

if m:
    check("sutton Tpc (1e-12)", near(float(m.group(1)), tpcR * K_PER_R),
          f"{m.group(1)} vs {tpcR * K_PER_R}")
    check("sutton Ppc (1e-12)", near(float(m.group(2)), ppcPsia * PA_PER_PSIA))
if m2:
    check("wichertAziz Tpc (1e-12)", near(float(m2.group(1)), tpcAdjR * K_PER_R))
    check("wichertAziz Ppc (1e-12)", near(float(m2.group(2)), ppcAdjPsia * PA_PER_PSIA))

if m3:
    MW = g * MW_AIR
    tR = T * 1.8
    rhoF = rho * LBFT3_PER_KGM3
    xv = 3.5 + 986.4 / tR + 0.01 * MW
    yv = 2.4 - 0.2 * xv
    kv = (9.4 + 0.02 * MW) * tR ** 1.5 / (209.0 + 19.0 * MW + tR)
    muCp = 1.0e-4 * kv * math.exp(xv * (rhoF / 62.4) ** yv)
    check("lge MW (1e-12)", near(float(m3.group(1)), MW))
    check("lge mu (1e-12)", near(float(m3.group(4)), muCp * PAS_PER_CP),
          f"{m3.group(4)} vs {muCp * PAS_PER_CP}")
    # physical sanity: natural gas ~ 1e-5 Pa s at these conditions
    check("lge mu in the 0.005..0.05 cP band",
          5e-6 <= muCp * PAS_PER_CP <= 5e-5, f"{muCp * PAS_PER_CP}")

# --- sweet twin: eps == 0, corrected == sutton BITWISE ---
sweet = re.sub(r"h2s [-+0-9.eE]+;", "h2s 0.0;", src)
sweet = re.sub(r"co2 [-+0-9.eE]+;", "co2 0.0;", sweet)
with open("/tmp/_cf_gas_sweet.dict", "w") as fh:
    fh.write(sweet)
rc2, out2 = run("/tmp/_cf_gas_sweet.dict")
check("sweet twin ran", rc2 == 0)
s1 = re.search(r"gasPvt sutton Tpc ([-+0-9.eE]+) Ppc ([-+0-9.eE]+)", out2)
s2 = re.search(r"gasPvt wichertAziz Tpc ([-+0-9.eE]+) Ppc ([-+0-9.eE]+)", out2)
check("sweet: correction is the identity (bitwise strings)",
      s1 and s2 and s1.group(1) == s2.group(1) and s1.group(2) == s2.group(2))

# --- refusals ---
bad = re.sub(r"specificGravity [-+0-9.eE]+;", "specificGravity 0.0;", src)
with open("/tmp/_cf_gas_badg.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_gas_badg.dict")
check("reject zero specific gravity", rc3 != 0)

bad = re.sub(r"h2s [-+0-9.eE]+;", "h2s 0.95;", src)
with open("/tmp/_cf_gas_badf.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_gas_badf.dict")
check("reject yH2S + yCO2 > 1", rc4 != 0 and "Wichert" in err4, err4[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
