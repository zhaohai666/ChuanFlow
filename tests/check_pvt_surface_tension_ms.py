#!/usr/bin/env python3
"""5.257 (D7): independent verification of Macleod-Sugden parachor surface
tension (cgs, dyn/cm).

surfaceTensionMS{} echoes the per-component terms P_i (x_i rhoL - y_i rhoV),
the mixture sigma and the pure-component limit. The checker re-derives:

  sigma[dyn/cm] = ( sum_i Pch_i (x_i rhoL - y_i rhoV) )^4

and pins the defining PARACHOR LINEAR ADDITIVITY: sigma^(1/4) equals the sum
of the echoed terms exactly, and equals the sum of the per-component fourth
roots only in the pure limit. Cross-anchor: the same declared state run
through the SI Weinaug-Katz form (P_SI = P_cgs * 1e-6.75, Vm = 1/rho) must
reproduce sigmaNm exactly -- the two transcriptions are the same algebra.

Removing the block leaves the report byte-identical; a denser vapour (negative
sigma^(1/4)) and mismatched arrays are refused loudly.

usage: check_pvt_surface_tension_ms.py <pvtExe> <caseDict>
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

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want)


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def strip_block(src, name):
    out, depth, inb = [], 0, False
    for line in src.splitlines(True):
        if not inb and re.match(r"\s*" + name + r"\s*$", line):
            inb = True
        if inb:
            depth += line.count("{") - line.count("}")
            if depth <= 0 and "}" in line:
                inb = False
            continue
        out.append(line)
    return "".join(out)


src = open(CASE).read()
src_nocomment = "\n".join(
    l for l in src.splitlines() if not l.strip().startswith("//"))
body = re.search(r"surfaceTensionMS\s*\{([^}]*)\}", src_nocomment, re.S).group(1)


def lst(k):
    return [float(t) for t in
            re.search(r"\b" + k + r"\s*\(([^)]*)\)", body).group(1).split()]


def sc(k):
    return float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))


pch, xs, ys = lst("parachorsCgs"), lst("xs"), lst("ys")
rhoL, rhoV = sc("rhoLcm3"), sc("rhoVcm3")

rc, out = run(CASE)
check("app ran", rc == 0)

terms = [float(m.group(2)) for m in
         re.finditer(r"surfaceTensionMS term (\d+) ([-+0-9.eE]+)", out)]
check("term count matches components", len(terms) == len(pch))
want_terms = [p * (x * rhoL - y * rhoV) for p, x, y in zip(pch, xs, ys)]
for i, (e, w) in enumerate(zip(terms, want_terms)):
    check(f"term {i} linear additivity (1e-12)", near(e, w),
          f"{e!r} vs {w!r}")

me = re.search(r"surfaceTensionMS sigmaDynCm ([-+0-9.eE]+) sigmaNm"
               r" ([-+0-9.eE]+) pureSigmaDynCm ([-+0-9.eE]+)", out)
check("sigma line echoed", me is not None)
sig, sig_nm, pure = (float(v) for v in me.groups()) if me else (0, 0, 0)

s = sum(want_terms)
check("sigma = (sum terms)^4 (1e-12)", near(sig, s ** 4), f"{sig!r} vs {s**4!r}")
check("sigma^(1/4) == sum of echoed terms (1e-12)",
      near(sig ** 0.25, sum(terms), rtol=1e-11))
check("sigmaNm = sigmaDynCm * 1e-3 (1e-12)", near(sig_nm, sig * 1e-3))
check("pure limit (P0 rhoL)^4 (1e-12)",
      near(pure, (pch[0] * rhoL) ** 4), f"{pure!r} vs {(pch[0]*rhoL)**4!r}")

# cross-anchor: SI Weinaug-Katz transcription of the same declared state
si = sum(p * 10.0 ** -6.75 * (x * rhoL * 1e6 - y * rhoV * 1e6)
         for p, x, y in zip(pch, xs, ys))
check("SI Weinaug-Katz cross-anchor (1e-12)", near(si ** 4, sig_nm, rtol=1e-11),
      f"{si**4!r} vs {sig_nm!r}")

# positive and finite
check("sigma positive", sig > 0.0 and math.isfinite(sig))

# --- gated twin ---
twin_src = strip_block(src, "surfaceTensionMS")
with open("/tmp/_cf_sms_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_sms_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no MS line", "surfaceTensionMS" not in out2)
base_lines = [l for l in out.splitlines() if "surfaceTensionMS" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("rhoLcm3 0.0068;", "rhoLcm3 0.00001;")  # vapour denser
with open("/tmp/_cf_sms_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_sms_bad1.dict")
check("reject negative sigma^(1/4)", rc3 != 0 and "non-negative" in err3,
      err3[-100:])

bad = src.replace("xs (0.15 0.30 0.55);", "xs (0.15 0.30);")
with open("/tmp/_cf_sms_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_sms_bad2.dict")
check("reject mismatched arrays", rc4 != 0 and "equal length" in err4,
      err4[-100:])

bad = src.replace("parachorsCgs (99.0 147.0 197.0);",
                  "parachorsCgs (99.0 -147.0 197.0);")
with open("/tmp/_cf_sms_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_sms_bad3.dict")
check("reject non-positive parachor", rc5 != 0 and "positive" in err5,
      err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
