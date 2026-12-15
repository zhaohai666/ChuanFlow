#!/usr/bin/env python3
"""5.471 (PVT): independent verification of the temperature-dependent volume
translation VSHIFT(T) (src/pvt/src/volumeShift.cpp, linearShiftC/tableShiftC,
echoed by the `volumeShift {}` block with `method linearT` / `method tableT`).

Published forms (>= 2 independent sources, recorded in VolumeShift.h):
  * linear arm c_i(T) = c0_i + c1_i (T - tRef): Ungerer & Batut, Rev. Inst.
    Fr. Petrol. 52(6):609-623 (1997), eqs. (6)-(7) -- c(T) = [v(Tref,Pref) -
    MW/rho_ref] + (0.023 - 0.00056 MW)(T - Tref), c in cm3/mol;
  * table-driven c(T): the PSRK/VTPR data convention of DDBST "DDB Regression
    Pure" section 10 (c(T) from DIPPR105/DIPPR116/Polynomial fits).
Boundary recorded: Privat & Jaubert 2023 (FPE 567:113697) argue T-dependent c
breaks covolume consistency; the read-out here is VLE-invariant at FIXED T.

Judgements:
  * c_i(T), cMix, vShifted, rhoShifted, lnPhiShifted re-derived in Python at
    1e-12 / bitwise operation order (lnPhiShifted == lnPhi - c_i(T) p/(R T));
  * GOLDEN slope transcription: the declared c1 equals (0.023 - 0.00056 MW)
    * 1e-6 m3/(mol K) for each component's published MW (1e-15);
  * GOLDEN c1 == 0 twin: the whole linearT report is bitwise identical to the
    constant `c (c0...)` arm at the same (T, p) -- the historical path;
  * tableT arm (generated twin): exact node hit returns the declared value
    BITWISE, midpoint returns the linear blend (1e-12), out-of-range T is
    refused loudly;
  * VLE invariance: lnPhiDiff == lnPhiDiffShifted at 1e-12 (fixed-T witness);
  * directionality: c1 > 0 at T > tRef increases cMix and rhoShifted;
  * gated twin: stripping the block leaves the report byte-identical;
  * loud rejections: negative tRef, missing tRef, c1 length mismatch, unknown
    method, cTable name outside the composition, unsorted table temperatures.

usage: check_pvt_vshift_t.py <pvtExe> <caseDict>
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
MW = {"propane": 0.044097, "nButane": 0.058123}
X = {"propane": 0.8, "nButane": 0.2}
ORDER = ["propane", "nButane"]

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


def parse_vs(out):
    comps = {}
    for m in re.finditer(r"pvt volumeShift comp (\w+) c ([-+0-9.eE]+)"
                         r" lnPhiL ([-+0-9.eE]+) lnPhiLshift ([-+0-9.eE]+)"
                         r" lnPhiV ([-+0-9.eE]+) lnPhiVshift ([-+0-9.eE]+)", out):
        comps[m.group(1)] = dict(c=float(m.group(2)), lnL=float(m.group(3)),
                                 lnLs=float(m.group(4)), lnV=float(m.group(5)),
                                 lnVs=float(m.group(6)))
    arms = {}
    for m in re.finditer(r"pvt volumeShift arm (\w+) shift ([-+0-9.eE]+)"
                         r" lnPhiDiff ([-+0-9.eE]+) lnPhiDiffShifted"
                         r" ([-+0-9.eE]+)", out):
        arms[m.group(1)] = dict(shift=float(m.group(2)), diff=float(m.group(3)),
                                diffS=float(m.group(4)))
    mm = re.search(r"pvt volumeShift cMix ([-+0-9.eE]+) v ([-+0-9.eE]+)"
                   r" vShifted ([-+0-9.eE]+) rhoShifted ([-+0-9.eE]+)", out)
    state = None
    if mm:
        state = dict(cMix=float(mm.group(1)), v=float(mm.group(2)),
                     vS=float(mm.group(3)), rhoS=float(mm.group(4)))
    return comps, arms, state


# ---- main linearT run ------------------------------------------------------
blk = src[src.index("volumeShift {"):]
T = float(re.search(r"temperature ([-+0-9.eE]+);", blk).group(1))
p = float(re.search(r"pressure ([-+0-9.eE]+);", blk).group(1))
tRef = float(re.search(r"tRef ([-+0-9.eE]+);", blk).group(1))
c0 = [float(v) for v in re.search(r"c0\s*\(([-+0-9.eE ]+)\);", blk).group(1).split()]
c1 = [float(v) for v in re.search(r"c1\s*\(([-+0-9.eE ]+)\);", blk).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)
comps, arms, state = parse_vs(out)
check("every component echoed", set(comps) == set(ORDER) and set(arms) == set(ORDER))
check("state echoed", state is not None)

cT = [c0[i] + c1[i] * (T - tRef) for i in range(len(ORDER))]
for i, name in enumerate(ORDER):
    e, a = comps[name], arms[name]
    check(f"{name} cT echoed", near(e["c"], cT[i]), f"{e['c']!r} vs {cT[i]!r}")
    check(f"{name} shift == cT p/(R T) BITWISE",
          a["shift"] == cT[i] * p / (R_GAS * T), f"{a['shift']!r}")
    check(f"{name} lnPhiLshift == lnPhiL - shift BITWISE",
          e["lnLs"] == e["lnL"] - a["shift"])
    check(f"{name} lnPhiVshift == lnPhiV - shift BITWISE",
          e["lnVs"] == e["lnV"] - a["shift"])
    check(f"{name} K exponent invariant (1e-12)",
          abs((e["lnL"] - e["lnV"]) - (e["lnLs"] - e["lnVs"])) < 1e-12)

cMix = sum(X[n] * cT[i] for i, n in enumerate(ORDER))
check("cMix closed form (1e-12)", near(state["cMix"], cMix),
      f"{state['cMix']!r} vs {cMix!r}")
check("vShifted == v - cMix BITWISE", state["vS"] == state["v"] - cMix)
Mmix = sum(X[n] * MW[n] for n in ORDER)
check("rhoShifted == M / vShifted (1e-12)", near(state["rhoS"], Mmix / state["vS"]))

# ---- GOLDEN: Ungerer-Batut published slope transcription -------------------
for i, name in enumerate(ORDER):
    want = (0.023 - 0.00056 * MW[name] * 1e3) * 1e-6  # MW g/mol -> cm3/mol/K -> SI
    check(f"{name} c1 == (0.023 - 0.00056 MW) cm3/mol/K (1e-14)",
          abs(c1[i] - want) <= 1e-14 * abs(want), f"{c1[i]!r} vs {want!r}")

# ---- GOLDEN: c1 == 0 twin is bitwise the constant arm ----------------------
zero = src.replace(f"c1 ({c1[0]:g} {c1[1]:g});", "c1 (0.0 0.0);")
if zero == src:  # textual fallback: rebuild the c1 line
    zero = re.sub(r"c1\s*\([^)]*\);", "c1 (0.0 0.0);", src)
with open("/tmp/_cf_vst_zero.dict", "w") as fh:
    fh.write(zero)
rc0, out0 = run("/tmp/_cf_vst_zero.dict")
check("c1=0 twin ran", rc0 == 0)
comps0, arms0, state0 = parse_vs(out0)
fix = re.sub(r"method linearT;\s*tRef [-+0-9.eE]+;\s*c0 \(([-+0-9.eE ]+)\);\s*c1 \(([-+0-9.eE ]+)\);",
             r"c (\1);", src)
check("fixed-arm twin built",
      re.search(r"volumeShift \{[^}]*method linearT", fix, re.S) is None)
with open("/tmp/_cf_vst_fix.dict", "w") as fh:
    fh.write(fix)
rcf, outf = run("/tmp/_cf_vst_fix.dict")
check("fixed-arm twin ran", rcf == 0)
compsF, armsF, stateF = parse_vs(outf)
for name in ORDER:
    check(f"{name} c1=0 == fixed arm c BITWISE", comps0[name]["c"] == compsF[name]["c"])
    check(f"{name} c1=0 == fixed arm lnPhi arms BITWISE",
          (comps0[name]["lnLs"], comps0[name]["lnVs"]) ==
          (compsF[name]["lnLs"], compsF[name]["lnVs"]))
check("c1=0 == fixed arm state BITWISE",
      (state0["cMix"], state0["vS"], state0["rhoS"]) ==
      (stateF["cMix"], stateF["vS"], stateF["rhoS"]))

# ---- tableT arm (generated twin): node bitwise + midpoint blend ------------
def strip_block(text, key):
    i = text.index(key)
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
        j += 1
    raise SystemExit("unbalanced block: " + key)


rows = {"propane": [4.0e-5, 5.5e-5, 7.0e-5], "nButane": [1.0e-4, 1.2e-4, 1.5e-4]}
tbl = strip_block(src, "volumeShift {")
tbl += ("volumeShift {\n    temperature 315.0;\n    pressure 1.0e6;\n"
        "    method tableT;\n    temperatures (280.0 315.0 350.0);\n"
        "    cTable {\n        propane (4.0e-5 5.5e-5 7.0e-5);\n"
        "        nButane (1.0e-4 1.2e-4 1.5e-4);\n    }\n}\n")
with open("/tmp/_cf_vst_table_node.dict", "w") as fh:
    fh.write(tbl)
rcn, outn = run("/tmp/_cf_vst_table_node.dict")
check("tableT node run", rcn == 0)
compsN, _, stateN = parse_vs(outn)
for i, name in enumerate(ORDER):
    check(f"{name} node hit BITWISE", compsN[name]["c"] == rows[name][1],
          f"{compsN[name]['c']!r} vs {rows[name][1]!r}")
mid = re.sub(r"temperature 315.0;", "temperature 297.5;", tbl)
with open("/tmp/_cf_vst_table_mid.dict", "w") as fh:
    fh.write(mid)
rcm, outm = run("/tmp/_cf_vst_table_mid.dict")
check("tableT midpoint run", rcm == 0)
compsM, _, stateM = parse_vs(outm)
for i, name in enumerate(ORDER):
    want = rows[name][0] + (rows[name][1] - rows[name][0]) * 0.5
    check(f"{name} midpoint blend (1e-12)", near(compsM[name]["c"], want),
          f"{compsM[name]['c']!r} vs {want!r}")
cmixM = sum(X[n] * (rows[n][0] + (rows[n][1] - rows[n][0]) * 0.5) for n in ORDER)
check("tableT cMix (1e-12)", near(stateM["cMix"], cmixM))

# ---- directionality: positive slope raises cMix and rhoShifted -------------
pos = re.sub(r"c1\s*\([^)]*\);", "c1 (2.0e-7 4.0e-7);", src)
with open("/tmp/_cf_vst_pos.dict", "w") as fh:
    fh.write(pos)
rcp, outp = run("/tmp/_cf_vst_pos.dict")
check("positive-slope run", rcp == 0)
_, _, stateP = parse_vs(outp)
check("c1>0 raises cMix", stateP["cMix"] > state["cMix"],
      f"{stateP['cMix']!r} vs {state['cMix']!r}")
check("c1>0 raises rhoShifted", stateP["rhoS"] > state["rhoS"],
      f"{stateP['rhoS']!r} vs {state['rhoS']!r}")

# ---- gated twin ------------------------------------------------------------
twin = strip_block(src, "volumeShift {")
with open("/tmp/_cf_vst_strip.dict", "w") as fh:
    fh.write(twin)
rc2, out2 = run("/tmp/_cf_vst_strip.dict")
check("stripped ran", rc2 == 0)
check("stripped has no volumeShift lines", "volumeShift" not in out2)
check("flash report byte-identical without the block",
      [ln for ln in out.splitlines() if "volumeShift" not in ln]
      == out2.splitlines())

# ---- loud rejections ---------------------------------------------------------
bad = src.replace("tRef 300.0;", "tRef -1.0;")
with open("/tmp/_cf_vst_badref.dict", "w") as fh:
    fh.write(bad)
r3, e3 = run("/tmp/_cf_vst_badref.dict")
check("reject negative tRef", r3 != 0 and "tRef" in e3, e3[-120:])

bad = src.replace("tRef 300.0;\n", "")
with open("/tmp/_cf_vst_noref.dict", "w") as fh:
    fh.write(bad)
r4, e4 = run("/tmp/_cf_vst_noref.dict")
check("reject missing tRef", r4 != 0 and "tRef" in e4, e4[-120:])

bad = re.sub(r"c1 \([^)]*\);", "c1 (2.0e-7);", src)
with open("/tmp/_cf_vst_badlen.dict", "w") as fh:
    fh.write(bad)
r5, e5 = run("/tmp/_cf_vst_badlen.dict")
check("reject c1 length mismatch", r5 != 0 and "volumeShift" in e5, e5[-120:])

bad = src.replace("method linearT;", "method quadT;")
with open("/tmp/_cf_vst_badm.dict", "w") as fh:
    fh.write(bad)
r6, e6 = run("/tmp/_cf_vst_badm.dict")
check("reject unknown method", r6 != 0 and "quadT" in e6, e6[-120:])

bad = tbl.replace("nButane (1.0e-4 1.2e-4 1.5e-4);",
                  "ghost (1.0e-4 1.2e-4 1.5e-4);")
with open("/tmp/_cf_vst_ghost.dict", "w") as fh:
    fh.write(bad)
r7, e7 = run("/tmp/_cf_vst_ghost.dict")
check("reject cTable name outside composition", r7 != 0 and "ghost" in e7,
      e7[-120:])

bad = tbl.replace("temperatures (280.0 315.0 350.0);",
                  "temperatures (280.0 350.0 315.0);")
with open("/tmp/_cf_vst_unsorted.dict", "w") as fh:
    fh.write(bad)
r8, e8 = run("/tmp/_cf_vst_unsorted.dict")
check("reject unsorted table temperatures", r8 != 0 and "increasing" in e8,
      e8[-120:])

bad = tbl.replace("temperature 315.0;", "temperature 400.0;")
with open("/tmp/_cf_vst_extrap.dict", "w") as fh:
    fh.write(bad)
r9, e9 = run("/tmp/_cf_vst_extrap.dict")
check("reject out-of-range table temperature (no extrapolation)",
      r9 != 0 and "outside" in e9, e9[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
