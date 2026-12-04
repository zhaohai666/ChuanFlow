#!/usr/bin/env python3
"""batch-olga-pvt: Antoine + Wagner vapour-pressure verification.

The published forms are re-derived in Python:

  Antoine (NIST mmHg/degC transcription):
      log10(P[mmHg]) = A - B / (T[degC] + C)
  Wagner (IAPWS-92 Eq. 1 transcription):
      ln(P/Pc) = (Tc/T)(a1 tau + a2 tau^1.5 + a3 tau^3 + a4 tau^3.5
                       + a5 tau^4 + a6 tau^7.5)
      tau = 1 - T/Tc

External anchors (not from the kernel):
  * water at 100 degC:  Antoine(8.07131, 1730.63, 233.426) ~ 760 mmHg
    (101325 Pa within 0.05 %);
  * IAPWS Table 1: the Wagner water set gives 611.657 Pa at 273.16 K and
    101325 Pa at 373.1243 K (normal boiling point);
  * T >= Tc: the Wagner arm returns 0 (no saturation line above critical).

usage: check_pvt_psat_corr.py <pvtExe> <caseDict>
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

PA_PER_MMHG = 101325.0 / 760.0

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
T = float(re.search(r"psatCorr \{[^}]*temperature ([-+0-9.eE]+)", src, re.S).group(1))
aA = float(re.search(r"antoine \{ A ([-+0-9.eE]+)", src).group(1))
aB = float(re.search(r"antoine \{ A [-+0-9.eE]+; B ([-+0-9.eE]+)", src).group(1))
aC = float(re.search(r"antoine \{ A [-+0-9.eE]+; B [-+0-9.eE]+; C ([-+0-9.eE]+)", src).group(1))
w = re.search(r"wagner \{\s*a1 ([-+0-9.eE]+); a2 ([-+0-9.eE]+); a3 ([-+0-9.eE]+);"
              r"\s*a4 ([-+0-9.eE]+); a5 ([-+0-9.eE]+); a6 ([-+0-9.eE]+);"
              r"\s*Tc ([-+0-9.eE]+); Pc ([-+0-9.eE]+);", src)
a1, a2, a3, a4, a5, a6 = (float(w.group(i)) for i in range(1, 7))
Tc, Pc = float(w.group(7)), float(w.group(8))


def wagner(t):
    if t >= Tc:
        return 0.0
    tau = 1.0 - t / Tc
    s = math.sqrt(tau)
    lnPr = (Tc / t) * (a1 * tau + a2 * tau * s + a3 * tau ** 3
                       + a4 * tau ** 3 * s + a5 * tau ** 4
                       + a6 * tau ** 7.5)
    return Pc * math.exp(lnPr)


def antoine(t):
    return 10.0 ** (aA - aB / ((t - 273.15) + aC)) * PA_PER_MMHG


rc, out = run(CASE)
check("app ran", rc == 0, out[-200:] if rc else "")

m = re.search(r"psatCorr antoine P ([-+0-9.eE]+)", out)
check("antoine echoed", m is not None)
if m:
    want = antoine(T)
    check("antoine re-derived (1e-12)", near(float(m.group(1)), want),
          f"{m.group(1)} vs {want}")
    # external anchor: the water set at 100 degC is ~760 mmHg
    check("antoine water anchor 100 degC ~ 1 atm",
          abs(antoine(373.15) - 101325.0) / 101325.0 < 5e-4,
          f"{antoine(373.15)} Pa")

m2 = re.search(r"psatCorr wagner P ([-+0-9.eE]+)", out)
check("wagner echoed", m2 is not None)
if m2:
    want = wagner(T)
    check("wagner re-derived (1e-12)", near(float(m2.group(1)), want),
          f"{m2.group(1)} vs {want}")
    # external anchors: IAPWS-92 Table 1 verification values
    check("wagner anchor 273.16 K = 611.657 Pa (1e-6)",
          abs(wagner(273.16) - 611.657) / 611.657 < 1e-6, f"{wagner(273.16)} Pa")
    check("wagner anchor 373.1243 K = 101325 Pa (1e-6)",
          abs(wagner(373.1243) - 101325.0) / 101325.0 < 1e-6,
          f"{wagner(373.1243)} Pa")

# --- twin above Tc: Wagner returns exactly 0 ---
twin = src.replace(f"temperature {T};", "temperature 700.0;", 2)
with open("/tmp/_cf_psat_twin.dict", "w") as fh:
    fh.write(twin)
rc2, out2 = run("/tmp/_cf_psat_twin.dict")
check("above-Tc twin ran", rc2 == 0, out2[-150:] if rc2 else "")
m3 = re.search(r"psatCorr wagner P ([-+0-9.eE]+)", out2)
check("wagner above Tc == 0", m3 and float(m3.group(1)) == 0.0)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
