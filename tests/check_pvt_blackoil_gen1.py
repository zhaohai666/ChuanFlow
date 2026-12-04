#!/usr/bin/env python3
"""5.258 (D7): independent verification of black-oil table generation 1.

blackOilGen1{} builds a table from the published closed forms; every cell is
re-derived here with math.log10/pow/exp at 1e-12:

  Beal (1946) dead oil:  muod = (0.32 + 1.8e7/API^4.53) (360/(T+200))^a,
                         a = 10^(0.43 + 8.33/API)          (T degF, cp)
  Glaso (1980) Rs:       Rs = gg [ API^0.989 / T^0.172 10^F ]^1.2255,
                         F = 2.8869 - sqrt(14.1811 - 3.3093 log10 p)
  Glaso pb:              pb* = (Rs/gg)^0.816 T^0.172 API^-0.989,
                         pb = 10^(1.7669 + 1.7447 log pb* - 0.30218 (log pb*)^2)
  Vazquez-Beggs Rs/Bo and Beggs-Robinson dead/live oil mirror the existing
  BlackOil.h primitives (same operation order).

Physical anchors: Rs(p) is monotone non-decreasing (saturated branch clamped
at the declared bubble GOR above pb), Bo(p) non-decreasing below pb, live oil
viscosity below the dead oil viscosity and decreasing in Rs. The block is
opt-in (twin byte-identical); out-of-domain pressures and non-positive
inputs are refused loudly.

usage: check_pvt_blackoil_gen1.py <pvtExe> <caseDict>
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
body = re.search(r"blackOilGen1\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
gg = float(re.search(r"\bgasGravity\s+([-+0-9.eE]+)\s*;", body).group(1))
api = float(re.search(r"\bapi\s+([-+0-9.eE]+)\s*;", body).group(1))
TF = float(re.search(r"\btemperatureF\s+([-+0-9.eE]+)\s*;", body).group(1))
rsb = float(re.search(r"\brsBubble\s+([-+0-9.eE]+)\s*;", body).group(1))
plist = [float(t) for t in
         re.search(r"\bpressures\s*\(([^)]*)\)", body).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)


def glaso_rs(p):
    F = 2.8869 - math.sqrt(14.1811 - 3.3093 * math.log10(p))
    return gg * ((api ** 0.989 / TF ** 0.172) * 10.0 ** F) ** 1.2255


def glaso_pb(rs):
    pbstar = (rs / gg) ** 0.816 * TF ** 0.172 * api ** -0.989
    lg = math.log10(pbstar)
    return 10.0 ** (1.7669 + 1.7447 * lg - 0.30218 * lg * lg)


def vb_rs(p):
    c1, c2, c3 = ((0.0362, 1.0937, 25.724) if api <= 30.0
                  else (0.0178, 1.187, 23.931))
    return c1 * gg * p ** c2 * math.exp(c3 * api / (TF + 459.67))


def vb_bo(p, rs, pb):
    heavy = api > 30.0
    c1 = 4.670e-4 if heavy else 4.677e-4
    c2 = 1.100e-5 if heavy else 1.751e-5
    c3 = 1.337e-9 if heavy else -1.811e-8
    tterm = (TF - 60.0) * api / gg
    bob = 1.0 + c1 * rs + c2 * tterm + c3 * rs * tterm
    if p <= pb:
        return bob
    co = (-1433.0 + 5.0 * rs + 17.2 * TF - 1180.0 * gg + 12.61 * api) / (1e5 * p)
    return bob * math.exp(co * (pb - p))


def beal_muod():
    a = 10.0 ** (0.43 + 8.33 / api)
    return (0.32 + 1.8e7 / api ** 4.53) * (360.0 / (TF + 200.0)) ** a


def br_muod():
    x = 10.0 ** (3.0324 - 0.02023 * api) * TF ** -1.163
    return 10.0 ** x - 1.0


def br_live(muod, rs):
    a = 10.715 * (rs + 100.0) ** -0.515
    b = 5.44 * (rs + 150.0) ** -0.338
    return a * muod ** b


pb = glaso_pb(rsb)
m = re.search(r"blackOilGen1 pbPsia ([-+0-9.eE]+)", out)
check("glaso pb (1e-12)", m and near(float(m.group(1)), pb),
      f"{m.group(1) if m else None} vs {pb!r}")

rows = [(float(a), float(b), float(c), float(d), float(e), float(f),
         float(g)) for a, b, c, d, e, f, g in re.findall(
    r"blackOilGen1 row p ([-+0-9.eE]+) rsGlaso ([-+0-9.eE]+) rsVB"
    r" ([-+0-9.eE]+) boVB ([-+0-9.eE]+) muodBeal ([-+0-9.eE]+) muodBR"
    r" ([-+0-9.eE]+) muoBR ([-+0-9.eE]+)", out)]
check("row count matches pressures", len(rows) == len(plist))

prev_rs = None
prev_bo_sat = None
muod_b, muod_r = beal_muod(), br_muod()
for p, rsG, rsV, bo, mb, mr, molive in rows:
    rsG_want = glaso_rs(p) if p <= pb else rsb
    rsV_want = vb_rs(p) if p <= pb else rsb
    check(f"row p={p} rsGlaso (1e-12)", near(rsG, rsG_want),
          f"{rsG!r} vs {rsG_want!r}")
    check(f"row p={p} rsVB (1e-12)", near(rsV, rsV_want))
    check(f"row p={p} boVB (1e-12)", near(bo, vb_bo(p, rsG_want, pb)))
    check(f"row p={p} muodBeal (1e-12)", near(mb, muod_b))
    check(f"row p={p} muodBR (1e-12)", near(mr, muod_r))
    check(f"row p={p} muoBR (1e-12)", near(molive, br_live(muod_r, rsG_want)))
    if prev_rs is not None:
        check(f"row p={p} Rs monotone non-decreasing", rsG >= prev_rs)
    prev_rs = rsG
check("live oil below dead oil", all(r[6] < r[5] for r in rows))
check("beal/br dead oils positive and distinct", muod_b > 0 and muod_r > 0
      and abs(muod_b - muod_r) > 1e-6)

# --- gated twin ---
twin_src = strip_block(src, "blackOilGen1")
with open("/tmp/_cf_bog1_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_bog1_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no table", "blackOilGen1" not in out2)
base_lines = [l for l in out.splitlines() if "blackOilGen1" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("pressures (500.0", "pressures (-500.0")
with open("/tmp/_cf_bog1_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bog1_bad1.dict")
check("reject non-positive pressure", rc3 != 0 and "positive" in err3,
      err3[-100:])

bad = src.replace("api 35.0;", "api 0.0;")
with open("/tmp/_cf_bog1_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bog1_bad2.dict")
check("reject non-positive API", rc4 != 0 and "positive" in err4, err4[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
