#!/usr/bin/env python3
"""5.297 (I1): independent verification of the Peneloux volume translation.

The translation p = P_EoS(v + c_mix) with c_mix = sum x_i c_i shifts every
fugacity coefficient by exp(-c_i p / RT) -- the SAME factor in both phases.
Judgements:
  * lnPhiShifted == lnPhi - c_i p/(R T) BITWISE (operation order reproduced);
  * the liquid/vapour lnPhi difference (the K exponent) is unchanged at
    1e-12: VLE is translation-invariant;
  * vShifted == v - c_mix and rhoShifted == M / vShifted closed form;
  * the translation changes the DENSITY (vShifted != v, non-trivial arm);
  * loud rejection: negative temperature;
  * opt-in gate: stripping the block leaves the report byte-identical.

usage: check_pvt_volume_shift.py <pvtExe> <caseDict>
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

R_GAS = 8.314462618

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


comps = {"propane": dict(x=0.8, M=0.044097), "nButane": dict(x=0.2, M=0.058123)}
order = ["propane", "nButane"]
sblock = src[src.index("volumeShift {"):]
T = float(re.search(r"temperature ([-+0-9.eE]+);", sblock).group(1))
p = float(re.search(r"pressure ([-+0-9.eE]+);", sblock).group(1))
c = [float(v) for v in re.search(r"c\s*\(([-+0-9.eE ]+)\);", sblock).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)

comps_echo = {}
for m in re.finditer(r"pvt volumeShift comp (\w+) c ([-+0-9.eE]+)"
                     r" lnPhiL ([-+0-9.eE]+) lnPhiLshift ([-+0-9.eE]+)"
                     r" lnPhiV ([-+0-9.eE]+) lnPhiVshift ([-+0-9.eE]+)", out):
    comps_echo[m.group(1)] = dict(c=float(m.group(2)), lnL=float(m.group(3)),
                                  lnLs=float(m.group(4)), lnV=float(m.group(5)),
                                  lnVs=float(m.group(6)))
arms = {}
for m in re.finditer(r"pvt volumeShift arm (\w+) shift ([-+0-9.eE]+)"
                     r" lnPhiDiff ([-+0-9.eE]+) lnPhiDiffShifted ([-+0-9.eE]+)",
                     out):
    arms[m.group(1)] = dict(shift=float(m.group(2)), diff=float(m.group(3)),
                            diffS=float(m.group(4)))
check("every component echoed in both arms",
      set(comps_echo) == set(order) and set(arms) == set(order))
mm = re.search(r"pvt volumeShift cMix ([-+0-9.eE]+) v ([-+0-9.eE]+)"
               r" vShifted ([-+0-9.eE]+) rhoShifted ([-+0-9.eE]+)", out)
check("state echoed", mm is not None)
cMix, v, vS, rhoS = (float(mm.group(1)), float(mm.group(2)),
                     float(mm.group(3)), float(mm.group(4)))

# per-component arms
for i, name in enumerate(order):
    e = comps_echo[name]
    a = arms[name]
    check(f"{name} c echoed", e["c"] == c[i])
    check(f"{name} shift == c p/(R T) BITWISE",
          a["shift"] == c[i] * p / (R_GAS * T), f"{a['shift']!r}")
    check(f"{name} lnPhiLshift == lnPhiL - shift BITWISE",
          e["lnLs"] == e["lnL"] - a["shift"])
    check(f"{name} lnPhiVshift == lnPhiV - shift BITWISE",
          e["lnVs"] == e["lnV"] - a["shift"])
    check(f"{name} K exponent invariant (1e-12)",
          abs((e["lnL"] - e["lnV"]) - (e["lnLs"] - e["lnVs"])) < 1e-12,
          f"{e['lnL'] - e['lnV']!r} vs {e['lnLs'] - e['lnVs']!r}")
    check(f"{name} K exponent non-trivial", a["diff"] != 0.0)

# mixture state
cMix_ref = 0.0
for i in range(len(order)):
    cMix_ref += [comps[n]["x"] for n in order][i] * c[i]
check("cMix closed form (1e-12)", near(cMix, cMix_ref), f"{cMix!r} vs {cMix_ref!r}")
check("vShifted == v - cMix BITWISE", vS == v - cMix)
Mmix = sum(comps[n]["M"] * comps[n]["x"] for n in order)
check("rhoShifted == M / vShifted (1e-12)", near(rhoS, Mmix / vS))
check("translation is non-trivial (vShifted != v)", vS != v)
check("density increased", rhoS > Mmix / v)

# loud rejection
bad = sblock.replace("temperature 300.0;", "temperature -1.0;")
with open("/tmp/_cf_vs_badT.dict", "w") as fh:
    fh.write(src.replace(sblock, bad))
rc2, err2 = run("/tmp/_cf_vs_badT.dict")
check("reject negative volumeShift temperature", rc2 != 0 and "volumeShift" in err2,
      err2[-120:])

# opt-in gate
stripped = src[:src.index("volumeShift {")]
with open("/tmp/_cf_vs_strip.dict", "w") as fh:
    fh.write(stripped)
rc3, out3 = run("/tmp/_cf_vs_strip.dict")
check("stripped ran", rc3 == 0)
check("stripped has no volumeShift lines", "volumeShift" not in out3)
check("flash report byte-identical without the block",
      [ln for ln in out.splitlines() if "volumeShift" not in ln]
      == out3.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
