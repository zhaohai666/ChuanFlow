#!/usr/bin/env python3
"""Batch-10: de Waard & Milliams (1975) CO2 corrosion rate.

log10(V[mm/yr]) = 7.28 - 1720/T[K] + 0.62 log10(pCO2[bar]). The checker
re-derives each rate from the published closed form at 1e-12 (17-digit echo),
pins the declared velocity-correction arm log10(V)+exp*log10(v/vRef), checks
monotonicity in pCO2 and velocity, and grades the refusals + the byte-identity
gate.

usage: check_pvt_corrosion_batch10.py <pvtExe> <caseDict>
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
src = open(CASE).read()

T = 350.0
VEXP, VREF = 0.8, 1.0
PCO2 = [1.0e5, 5.0e5, 1.0e6]
VEL = [1.0, 3.0]

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-15):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_tmp(text, tag):
    path = f"/tmp/_cf_dw_{tag}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return path


def base_rate(pco2):
    return 10.0 ** (7.28 - 1720.0 / T + 0.62 * math.log10(pco2 / 1.0e5))


# --- base arm (no velocities declared) ---
base_src = src.replace("    velocities (1.0 3.0);\n", "")
rc, out = run(write_tmp(base_src, "base"))
check("base arm ran", rc == 0)
base_lines = re.findall(r"pvt corrosionDeWaard T ([-+0-9.eE]+) pCo2 ([-+0-9.eE]+) mmYr ([-+0-9.eE]+)", out)
check("three base rates echoed", len(base_lines) == 3, str(len(base_lines)))
prev = None
for t, p, v in base_lines:
    p, v = float(p), float(v)
    check(f"base rate pCO2={p:g} closed form (1e-12)", near(v, base_rate(p)),
          f"{v!r} vs {base_rate(p)!r}")
    check(f"base rate positive pCO2={p:g}", v > 0.0)
    if prev is not None:
        check(f"rate increases with pCO2 past {p:g}", v > prev)
    prev = v

# --- velocity-corrected arm ---
rc2, out2 = run(CASE)
check("velocity arm ran", rc2 == 0)
vel_lines = re.findall(r"pvt corrosionDeWaard T ([-+0-9.eE]+) pCo2 ([-+0-9.eE]+)"
                       r" v ([-+0-9.eE]+) mmYr ([-+0-9.eE]+)", out2)
check("six velocity rates echoed", len(vel_lines) == 6, str(len(vel_lines)))
for t, p, vel, vc in vel_lines:
    p, vel, vc = float(p), float(vel), float(vc)
    want = 10.0 ** (math.log10(base_rate(p)) + VEXP * math.log10(vel / VREF))
    check(f"vel-corrected pCO2={p:g} v={vel:g} (1e-12)", near(vc, want),
          f"{vc!r} vs {want!r}")
    if vel == VREF:
        check(f"v==vRef reproduces base rate", near(vc, base_rate(p)))

# monotonicity in velocity at fixed pCO2
by_pco2 = {}
for t, p, vel, vc in vel_lines:
    by_pco2.setdefault(float(p), []).append((float(vel), float(vc)))
for p, pairs in by_pco2.items():
    pairs.sort()
    check(f"rate increases with velocity at pCO2={p:g}", pairs[1][1] > pairs[0][1])

# --- loud refusals ---
bad = src.replace("temperature 350.0;\n    pCo2Pa", "temperature -1.0;\n    pCo2Pa")
rc3, err3 = run(write_tmp(bad, "negT"))
check("reject negative temperature", rc3 != 0 and "temperature must be positive" in err3, err3[-120:])

bad = src.replace("pCo2Pa (1.0e5 5.0e5 1.0e6)", "pCo2Pa (0.0)")
rc4, err4 = run(write_tmp(bad, "zeroP"))
check("reject non-positive pCO2", rc4 != 0 and "positive CO2 partial pressure" in err4, err4[-120:])

bad = src.replace("velocities (1.0 3.0)", "velocities (-1.0)")
rc5, err5 = run(write_tmp(bad, "negV"))
check("reject negative velocity", rc5 != 0 and "positive velocity" in err5, err5[-120:])

bad = src.replace("velocityExponent 0.8", "velocityExponent -0.5")
rc6, err6 = run(write_tmp(bad, "negExp"))
check("reject negative exponent", rc6 != 0 and "exponent must be non-negative" in err6, err6[-120:])

# --- opt-in gate ---
stripped = src[:src.index("\ncorrosionDeWaard {")]
rc7, out7 = run(write_tmp(stripped, "strip"))
check("stripped ran", rc7 == 0)
check("stripped has no corrosionDeWaard lines", "corrosionDeWaard" not in out7)
check("report byte-identical without the block",
      [ln for ln in out2.splitlines() if "corrosionDeWaard" not in ln] == out7.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
