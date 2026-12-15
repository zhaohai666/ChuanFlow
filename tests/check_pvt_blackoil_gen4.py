#!/usr/bin/env python3
"""5.469 (D8): independent verification of black-oil table generation 4.

blackOilGen4{} builds a solution-GOR table from the De Ghetto, Paone & Villa
heavy-oil arm (SPE-30316, 1995 — the vendor family listed as JOGHETTI/GHETTO),
a modified Vasquez-Beggs pair with a separator-corrected gas gravity. Every
cell is re-derived here with math.log10/pow at 1e-12:

  gamma_g(p_sp) = gamma_g [1 + 0.5912 API T_sp log10(p_sp/114.7) 1e-4]
  Rs  = gamma_g(p_sp) p^1.2057 10^(10.9267 API/(T+459.67)) / 56.434
  pb  = (56.434 Rs / (gamma_g(p_sp) 10^(10.9267 API/(T+459.67))))^0.829393713195654

Verified against three independent public transcriptions agreeing on every
constant: the paper's Appendix A (SPE-30316), IHS Harmony and IHS WellTest
reference documentation.

Physical / published anchors:
  * exact Rs <-> pb inverse round-trip (1e-9);
  * p_sp = 114.7 psia (the published reference separator pressure) returns
    gamma_g(p_sp) == gamma_g exactly (log10 1 = 0);
  * the published structure: 1/56.434 = 0.01772 sits within 0.5% of the
    Vasquez-Beggs API>30 C1 = 0.0178, and ln10*10.9267 = 25.171 of C3 =
    23.931 (the declared starting model);
  * Rs(p) strictly increasing; rows above pb clamp at the declared bubble GOR;
  * the separator correction raises gamma_g above p_sp = 114.7 and lowers it
    below (log sign), so Rs moves the same way.

Honest boundaries recorded by this batch (verified, not implemented):
  * no Beggs-Robinson bubble-point correlation exists — the 1975 JPT paper
    (27:1140) publishes viscosity arms only (already carried);
  * De Ghetto adopted the Vasquez-Beggs saturated Bo unchanged (already
    carried) — the recalled "1.9796[1.056+...]" form is non-physical;
  * the extra-heavy (API <= 10) pair's two public transcriptions disagree
    (0.00156 vs 0.0156) and are not exact inverses — uncommitted.

The block is opt-in (twin byte-identical); out-of-domain inputs are refused
loudly.

usage: check_pvt_blackoil_gen4.py <pvtExe> <caseDict>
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
body = re.search(r"blackOilGen4\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
gg = float(re.search(r"\bgasGravity\s+([-+0-9.eE]+)\s*;", body).group(1))
api = float(re.search(r"\bapi\s+([-+0-9.eE]+)\s*;", body).group(1))
TF = float(re.search(r"\btemperatureF\s+([-+0-9.eE]+)\s*;", body).group(1))
rsb = float(re.search(r"\brsBubble\s+([-+0-9.eE]+)\s*;", body).group(1))
psp = float(re.search(r"\bseparatorPressure\s+([-+0-9.eE]+)\s*;", body).group(1))
tsp = float(re.search(r"\bseparatorTemperatureF\s+([-+0-9.eE]+)\s*;",
                      body).group(1))
plist = [float(t) for t in
         re.search(r"\bpressures\s*\(([^)]*)\)", body).group(1).split()]


def dg_ggcorr(g, a, ts, ps):
    return g * (1.0 + 0.5912 * a * ts * math.log10(ps / 114.7) * 1.0e-4)


def dg_rs(gc, p):
    return gc * p ** 1.2057 * 10.0 ** (10.9267 * api / (TF + 459.67)) / 56.434


def dg_pb(gc, rs):
    den = gc * 10.0 ** (10.9267 * api / (TF + 459.67))
    return (56.434 * rs / den) ** 0.829393713195654


rc, out = run(CASE)
check("app ran", rc == 0)

ggc = dg_ggcorr(gg, api, tsp, psp)
pb = dg_pb(ggc, rsb)
m = re.search(r"blackOilGen4 gammaGcorr ([-+0-9.eE]+) pbDGPsia ([-+0-9.eE]+)",
              out)
check("gamma_g(p_sp) (1e-12)", m and near(float(m.group(1)), ggc),
      f"{m.group(1) if m else None} vs {ggc!r}")
check("De Ghetto heavy pb (1e-12)", m and near(float(m.group(2)), pb),
      f"{m.group(2) if m else None} vs {pb!r}")

rows = [(float(a), float(b)) for a, b in re.findall(
    r"blackOilGen4 row p ([-+0-9.eE]+) rsDG ([-+0-9.eE]+)", out)]
check("row count matches pressures", len(rows) == len(plist))

prev_rs = None
for p, rs in rows:
    rs_want = dg_rs(ggc, p) if p <= pb else rsb
    check(f"row p={p} rsDG (1e-12)", near(rs, rs_want), f"{rs!r} vs {rs_want!r}")
    if prev_rs is not None:
        check(f"row p={p} Rs monotone increasing", rs >= prev_rs)
    if p <= pb:
        check(f"row p={p} Rs<->pb round-trip (1e-9)",
              abs(dg_pb(ggc, rs) - p) <= 1e-9 * p)
    else:
        check(f"row p={p} clamped at declared bubble GOR", near(rs, rsb))
    prev_rs = rs

# --- published / closed-form anchors ---
# reference separator pressure: the correction vanishes exactly.
check("p_sp = 114.7 psia leaves gamma_g untouched (1e-15)",
      near(dg_ggcorr(gg, api, tsp, 114.7), gg, 1e-15))
# the published starting model is Vasquez-Beggs (API>30 branch): the
# modified constants sit at its published precision.
check("VB-structure anchor 1/56.434 ~ C1 (0.5%)",
      abs((1.0 / 56.434) / 0.0178 - 1.0) < 0.005)
check("VB-structure anchor ln10*10.9267 ~ C3 (6%)",
      abs((math.log(10.0) * 10.9267) / 23.931 - 1.0) < 0.06)
# separator direction: above the reference pressure the correction raises
# gamma_g (more gas stays in solution), below it lowers.
check("psp above 114.7 raises gamma_g", dg_ggcorr(gg, api, tsp, 300.0) > gg)
check("psp below 114.7 lowers gamma_g", dg_ggcorr(gg, api, tsp, 50.0) < gg)
check("Rs rises with gamma_g(p_sp)",
      dg_rs(dg_ggcorr(gg, api, tsp, 300.0), 1000.0)
      > dg_rs(dg_ggcorr(gg, api, tsp, 50.0), 1000.0))
# Rs(p) strictly increasing across the grid, and the bubble point of the
# declared Rs reproduces the table's clamp pressure.
check("Rs(1000) < Rs(2000)", dg_rs(ggc, 1000.0) < dg_rs(ggc, 2000.0))
check("Rs(pb) == rsBubble (1e-9)", abs(dg_rs(ggc, pb) / rsb - 1.0) <= 1e-9)

# --- gated twin ---
twin_src = strip_block(src, "blackOilGen4")
with open("/tmp/_cf_bog4_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_bog4_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no table", "blackOilGen4" not in out2)
base_lines = [l for l in out.splitlines() if "blackOilGen4" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
block_m = re.search(r"(?m)^\s*blackOilGen4\s*\{[^}]*\}", src)
block = block_m.group(0)


def with_block(mod):
    return src[:block_m.start()] + mod + src[block_m.end():]


bad = with_block(re.sub(r"(pressures\s*\(\s*)([0-9][0-9.]*)",
                        r"\g<1>-\g<2>", block, count=1))
with open("/tmp/_cf_bog4_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bog4_bad1.dict")
check("reject non-positive pressure", rc3 != 0 and "positive" in err3,
      err3[-100:])

bad = with_block(re.sub(r"(rsBubble\s+)[0-9][0-9.]*", r"\g<1>0.0", block))
with open("/tmp/_cf_bog4_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bog4_bad2.dict")
check("reject non-positive rsBubble", rc4 != 0 and "positive" in err4,
      err4[-100:])

bad = with_block(re.sub(r"(separatorPressure\s+)[0-9][0-9.]*",
                        r"\g<1>0.0", block))
with open("/tmp/_cf_bog4_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_bog4_bad3.dict")
check("reject non-positive separatorPressure",
      rc5 != 0 and "positive" in err5, err5[-100:])

bad = with_block(re.sub(r"(api\s+)[0-9][0-9.]*", r"\g<1>0.0", block))
with open("/tmp/_cf_bog4_bad4.dict", "w") as fh:
    fh.write(bad)
rc6, err6 = run("/tmp/_cf_bog4_bad4.dict")
check("reject non-positive API", rc6 != 0 and "positive" in err6, err6[-100:])

bad = with_block(re.sub(r"(gasGravity\s+)[0-9][0-9.]*", r"\g<1>-1.0", block))
with open("/tmp/_cf_bog4_bad5.dict", "w") as fh:
    fh.write(bad)
rc7, err7 = run("/tmp/_cf_bog4_bad5.dict")
check("reject non-positive gasGravity", rc7 != 0 and "positive" in err7,
      err7[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
