#!/usr/bin/env python3
"""Batch-5 (I1): Zudkevitch-Joffe (1970) volume translation from the declared
experimental critical compressibility.

The unshifted cubic EoS fixes the critical volume at Omega_c R Tc / Pc (PR
0.3074, SRK 1/3); matching the experimental Vc = Zc_exp R Tc / Pc gives the
closed form c_i = (Omega_c - Zc_i) R Tc_i / Pc_i. Judgements:
  * the derived c_i match that closed form BITWISE (same operation order,
    17-digit round-trip);
  * Omega_c echo: pr -> 0.3074, srk -> 1/3 (the srk arm re-runs the case);
  * VLE invariance: lnPhiL - lnPhiV unchanged by the shift at 1e-12;
  * method zudkevitchJoffe == the same case with the derived explicit c list
    (every volumeShift line identical bar the method echo);
  * loud rejections: method + explicit c together, unknown method, unknown
    eos word, missing criticalCompressibility, non-positive value;
  * opt-in gate: stripping the block leaves the flash report byte-identical.

usage: check_pvt_zj.py <pvtExe> <caseDict>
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
OMEGA_C = {"pr": 0.3074, "srk": 1.0 / 3.0}

# declared custom-component constants (feed order)
comps = {
    "propane": dict(Tc=369.834, Pc=4.2477e6, zc=0.2766),
    "nButane": dict(Tc=425.125, Pc=3.796e6, zc=0.2739),
}
order = ["propane", "nButane"]

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_tmp(text, tag):
    path = f"/tmp/_cf_zj_{tag}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return path


def parse(out):
    me = re.search(r"pvt volumeShift method zudkevitchJoffe eos (\w+)"
                   r" omegaC ([-+0-9.eE]+)", out)
    echo = {} if me is None else dict(eos=me.group(1), omegaC=float(me.group(2)))
    comp = {}
    for m in re.finditer(r"pvt volumeShift comp (\w+) c ([-+0-9.eE]+)"
                         r" lnPhiL ([-+0-9.eE]+) lnPhiLshift ([-+0-9.eE]+)"
                         r" lnPhiV ([-+0-9.eE]+) lnPhiVshift ([-+0-9.eE]+)", out):
        comp[m.group(1)] = dict(c=float(m.group(2)), lnL=float(m.group(3)),
                                lnLs=float(m.group(4)), lnV=float(m.group(5)),
                                lnVs=float(m.group(6)))
    arms = {}
    for m in re.finditer(r"pvt volumeShift arm (\w+) shift ([-+0-9.eE]+)"
                         r" lnPhiDiff ([-+0-9.eE]+) lnPhiDiffShifted ([-+0-9.eE]+)",
                         out):
        arms[m.group(1)] = dict(diff=float(m.group(3)), diffS=float(m.group(4)))
    return echo, comp, arms


rc, out = run(CASE)
check("app ran", rc == 0)
echo, comp, arms = parse(out)
check("method echo present", echo and echo["eos"] == "pr", str(echo))
check("every component echoed", set(comp) == set(order) and set(arms) == set(order))

# closed form, same operation order as the kernel: (omegaC - zc) * R * Tc / Pc
for name in order:
    k = comps[name]
    want = (0.3074 - k["zc"]) * R_GAS * k["Tc"] / k["Pc"]
    check(f"{name} c == (Omega_c - Zc) R Tc / Pc BITWISE",
          comp[name]["c"] == want, f"{comp[name]['c']!r} vs {want!r}")
    check(f"{name} c non-trivial", comp[name]["c"] != 0.0)
    check(f"{name} K exponent invariant (1e-12)",
          abs(arms[name]["diff"] - arms[name]["diffS"]) < 1e-12,
          f"{arms[name]['diff']!r} vs {arms[name]['diffS']!r}")
    check(f"{name} K exponent non-trivial", arms[name]["diff"] != 0.0)

# srk arm: Omega_c = 1/3
srk_src = src.replace("eos pr;", "eos srk;")
rc2, out2 = run(write_tmp(srk_src, "srk"))
check("srk arm ran", rc2 == 0)
echo2, comp2, _ = parse(out2)
check("srk omegaC == 1/3", echo2 and echo2["omegaC"] == 1.0 / 3.0,
      str(echo2.get("omegaC") if echo2 else None))
for name in order:
    k = comps[name]
    want = (1.0 / 3.0 - k["zc"]) * R_GAS * k["Tc"] / k["Pc"]
    check(f"srk {name} c closed form BITWISE", comp2[name]["c"] == want,
          f"{comp2[name]['c']!r} vs {want!r}")

# method == explicit c list carrying the derived values
explicit = src.replace("    method zudkevitchJoffe;\n    eos pr;\n",
                       "    c (%.17g %.17g);\n" % (comp["propane"]["c"],
                                                   comp["nButane"]["c"]))
rc3, out3 = run(write_tmp(explicit, "explicit"))
check("explicit-c twin ran", rc3 == 0)
vs_lines = [ln for ln in out.splitlines()
            if "volumeShift" in ln and "method" not in ln]
vs_lines3 = [ln for ln in out3.splitlines()
             if "volumeShift" in ln and "method" not in ln]
check("method arm == explicit c (line-identical)",
      vs_lines and vs_lines == vs_lines3)

# loud rejections
bad = src.replace("    method zudkevitchJoffe;\n    eos pr;\n",
                  "    method zudkevitchJoffe;\n    c (5.0e-5 1.0e-4);\n")
rc4, err4 = run(write_tmp(bad, "dual"))
check("reject method + explicit c", rc4 != 0 and "do not declare c" in err4,
      err4[-120:])

bad = src.replace("method zudkevitchJoffe;", "method peneloux;")
rc5, err5 = run(write_tmp(bad, "unknown"))
check("reject unknown method", rc5 != 0 and "unknown volumeShift method" in err5,
      err5[-120:])

bad = src.replace("eos pr;", "eos rk;")
rc6, err6 = run(write_tmp(bad, "badEos"))
check("reject unknown eos word", rc6 != 0 and "must be pr or srk" in err6,
      err6[-120:])

bad = src.replace(" criticalCompressibility 0.2766;", ";")
rc7, err7 = run(write_tmp(bad, "noZc"))
check("reject missing criticalCompressibility",
      rc7 != 0 and "criticalCompressibility" in err7, err7[-120:])

bad = src.replace("criticalCompressibility 0.2766", "criticalCompressibility -0.1")
rc8, err8 = run(write_tmp(bad, "negZc"))
check("reject non-positive criticalCompressibility",
      rc8 != 0 and "criticalCompressibility must be positive" in err8,
      err8[-120:])

# opt-in gate: stripping the block keeps the flash report byte-identical
stripped = src[:src.index("volumeShift {")]
rc9, out9 = run(write_tmp(stripped, "strip"))
check("stripped ran", rc9 == 0)
check("stripped has no volumeShift lines", "volumeShift" not in out9)
check("flash report byte-identical without the block",
      [ln for ln in out.splitlines() if "volumeShift" not in ln]
      == out9.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
