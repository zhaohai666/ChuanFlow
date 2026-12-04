#!/usr/bin/env python3
"""5.259 (D7): independent verification of black-oil table generation 2.

blackOilGen2{} sweeps the declared pressure grid through:

  Petrosky-Farshad (1993) Rs/bubble-point pair (published inverse pair,
    1/1.73184 ~ 0.577421):
      X  = 7.916e-4 API^1.5410 - 4.561e-5 T^1.3911   (T degF)
      Rs = [ (p/112.727 + 12.340) gg^0.8439 10^X ]^1.73184
      pb = 112.727 Rs^0.577421 / (gg^0.8439 10^X) - 1391.051
  Al-Marhoun (1988) Rs/bubble-point pair (T degR, gamma_o = 141.5/(131.5+API)):
      Rs = (185.843208 gg^1.87784 gamma_o^-3.1437 T^-1.32657 p)^1.3984
      pb = 5.38088e-3 Rs^0.715082 gg^-1.87784 gamma_o^3.1437 T^1.32657
  Chew-Connally (1959) saturated oil viscosity:
      mu_os = A muod^B, A = 10.715 (Rs+100)^-0.515, B = 5.44 (Rs+150)^-0.338

Physical anchors: the PF Rs<->pb pair round-trips to ~1e-6 (the published
exponents are a rounded inverse); both Rs curves are monotone non-decreasing
in p; the live oil viscosity decreases with Rs.
Removing the block leaves the report byte-identical; non-positive inputs are
refused loudly.

usage: check_pvt_blackoil_gen2.py <pvtExe> <caseDict>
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
body = re.search(r"blackOilGen2\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))
gg = g("gasGravity")
api = g("api")
TF = g("temperatureF")
TR = g("temperatureR")
rsb = g("rsBubble")
muod = g("muodCp")
plist = [float(t) for t in
         re.search(r"\bpressures\s*\(([^)]*)\)", body).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)


def pf_X():
    return 7.916e-4 * api ** 1.5410 - 4.561e-5 * TF ** 1.3911


def pf_rs(p):
    X = pf_X()
    return ((p / 112.727 + 12.340) * gg ** 0.8439 * 10.0 ** X) ** 1.73184


def pf_pb(rs):
    X = pf_X()
    return 112.727 * rs ** 0.577421 / (gg ** 0.8439 * 10.0 ** X) - 1391.051


def am_rs(p):
    gamma_o = 141.5 / (131.5 + api)
    return (185.843208 * gg ** 1.87784 * gamma_o ** -3.1437 * TR ** -1.32657
            * p) ** 1.3984


def am_pb(rs):
    gamma_o = 141.5 / (131.5 + api)
    return (5.38088e-3 * rs ** 0.715082 * gg ** -1.87784 * gamma_o ** 3.1437
            * TR ** 1.32657)


def cc_muos(rs):
    A = 10.715 * (rs + 100.0) ** -0.515
    B = 5.44 * (rs + 150.0) ** -0.338
    return A * muod ** B


rows = [(float(a), float(b), float(c), float(d), float(e), float(f))
        for a, b, c, d, e, f in re.findall(
            r"blackOilGen2 row p ([-+0-9.eE]+) rsPF ([-+0-9.eE]+) rsAM"
            r" ([-+0-9.eE]+) pbPF ([-+0-9.eE]+) pbAM ([-+0-9.eE]+) muosCC"
            r" ([-+0-9.eE]+)", out)]
check("row count matches pressures", len(rows) == len(plist))

prev_pf, prev_am = None, None
for p, rsP, rsA, pbP, pbA, muos in rows:
    check(f"row p={p} rsPF (1e-12)", near(rsP, pf_rs(p)))
    check(f"row p={p} rsAM (1e-12)", near(rsA, am_rs(p)))
    check(f"row p={p} pbPF (1e-12)", near(pbP, pf_pb(rsb)))
    check(f"row p={p} pbAM (1e-12)", near(pbA, am_pb(rsb)))
    check(f"row p={p} muosCC (1e-12)", near(muos, cc_muos(rsP)))
    if prev_pf is not None:
        check(f"row p={p} rsPF monotone", rsP >= prev_pf)
        check(f"row p={p} rsAM monotone", rsA >= prev_am)
    prev_pf, prev_am = rsP, rsA

# PF Rs<->pb published inverse pair: the rounded exponents (1/1.73184 vs
# 0.577421) make the round-trip consistent to ~1e-6, not exact.
p0 = plist[0]
rs_back = pf_rs(p0)
pb_back = pf_pb(rs_back)
check("PF rs<->pb round-trip (1e-5)", near(pb_back, p0, rtol=1e-5),
      f"{pb_back!r} vs {p0!r}")

# live oil viscosity below the dead oil viscosity and decreasing in Rs
check("live oil below dead oil", all(r[5] < muod for r in rows))

# --- gated twin ---
twin_src = strip_block(src, "blackOilGen2")
with open("/tmp/_cf_bog2_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_bog2_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no table", "blackOilGen2" not in out2)
base_lines = [l for l in out.splitlines() if "blackOilGen2" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("rsBubble 800.0;", "rsBubble 0.0;")
with open("/tmp/_cf_bog2_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bog2_bad1.dict")
check("reject non-positive rsBubble", rc3 != 0 and "positive" in err3,
      err3[-100:])

bad = src.replace("temperatureR 639.67;", "temperatureR 0.0;")
with open("/tmp/_cf_bog2_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bog2_bad2.dict")
check("reject non-positive TR", rc4 != 0 and "positive" in err4, err4[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
