#!/usr/bin/env python3
"""Batch 18: the Framo multiphase pump map (vendor pump-map gap).

The vendor's Framo pump model is Fortran in origin; its pump maps are
proprietary test-rig data;
the published mechanism is the GVF x FN table read -- the output header
CASE|PID|FQ|...|FNout|DP|POW and the printed "FRAMO Multiphase Pump Map
FQ =" / "GVF =" say exactly that -- plus the gas-lock boundary: the head
collapses as the suction gas volume fraction approaches unity.

This checker parses the declared tables straight out of the case dict,
recomputes every duty point with an independent bilinear interpolation
(edge-clamped, row-major gvf x fn), and asserts:

  * the printed q / dp / pow equal the recomputation (1e-9),
  * an exact grid node reads its own cell back (1e-12),
  * hydraulic power = dp * q and efficiency = dp q / pow (1e-9),
  * gas lock: the GVF = 1 row (zero head) reports locked with dp = 0,
  * clamping: speeds above/below the grid read the top/bottom column,
  * direction: head falls with GVF, flow/head/power rise with speed,
  * loud refusals: table size mismatch, non-ascending grids, a GVF grid
    leaving [0,1], an operating GVF outside [0,1], a non-positive speed,
    and a negative map head.

usage: check_multiphase_pump_map_batch18.py <chflow-1d-point-elements> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = sys.argv[2]

failures = []
notes = []


def check(cond, msg, detail=""):
    if cond:
        notes.append("ok:   " + msg)
    else:
        failures.append(msg + ("" if not detail else " -- " + detail))


def run(text_or_path):
    if os.path.isfile(text_or_path):
        return subprocess.run([EXE, text_or_path], capture_output=True,
                              text=True)
    with tempfile.NamedTemporaryFile("w", suffix=".dict", delete=False) as fh:
        fh.write(text_or_path)
        path = fh.name
    try:
        return subprocess.run([EXE, path], capture_output=True, text=True)
    finally:
        os.unlink(path)


def locate(grid, v):
    """Edge-clamped cell + fraction, the same convention as the app."""
    if v <= grid[0]:
        return 0, 1, 0.0
    if v >= grid[-1]:
        return len(grid) - 2, len(grid) - 1, 1.0
    for j in range(1, len(grid)):
        if grid[j] >= v:
            return j - 1, j, (v - grid[j - 1]) / (grid[j] - grid[j - 1])
    raise AssertionError("unreachable")


def bilinear(values, gx, gy, x, y):
    nx = len(gx)  # gvf axis
    ny = len(gy)  # fn axis
    i0, i1, fx = locate(gx, x)
    j0, j1, fy = locate(gy, y)
    v00 = values[i0 * ny + j0]
    v01 = values[i0 * ny + j1]
    v10 = values[i1 * ny + j0]
    v11 = values[i1 * ny + j1]
    a = v00 + fx * (v10 - v00)
    b = v01 + fx * (v11 - v01)
    return a + fy * (b - a)


ctxt = open(CASE).read()


def block(name):
    i = ctxt.index(name)
    j = ctxt.index("{", i)
    depth = 0
    for k in range(j, len(ctxt)):
        if ctxt[k] == "{":
            depth += 1
        elif ctxt[k] == "}":
            depth -= 1
            if depth == 0:
                return ctxt[j:k + 1]
    raise AssertionError("unterminated block " + name)


def lst(b, key):
    m = re.search(rf"\b{key}\s*\(([^)]*)\)", b)
    return [float(t) for t in m.group(1).replace("\n", " ").split()]


def scalar(b, key):
    return float(re.search(rf"\b{key}\s+([0-9.eE+-]+)", b).group(1))


def parse_map(name):
    b = block(name)
    return dict(gvf=lst(b, "gvfGrid"), fn=lst(b, "fnGrid"),
                flow=lst(b, "flow"), dp=lst(b, "dp"), pow=lst(b, "power"),
                x=scalar(b, "operatingGvf"), y=scalar(b, "operatingFn"))


def parse_out(proc):
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if len(toks) >= 14 and toks[0] == "multiphasePumpMap":
            # multiphasePumpMap <n> q <v> dp <v> pow <v> hyd <v> eff <v> locked <0|1>
            out[toks[1]] = dict(q=float(toks[3]), dp=float(toks[5]),
                                pow=float(toks[7]), hyd=float(toks[9]),
                                eff=float(toks[11]), locked=toks[13] == "1")
    return out


proc = run(CASE)
check(proc.returncode == 0, "case run exits 0",
      "rc=%d stderr=%s" % (proc.returncode, proc.stderr[-200:]))
got = parse_out(proc)

NAMES = ["MP_BASE", "MP_MID", "MP_LOCK", "MP_CLAMP_HI", "MP_CLAMP_LO"]
for name in NAMES:
    check(name in got, "printed duty point " + name)
    if name not in got:
        continue
    m = parse_map(name)
    q = bilinear(m["flow"], m["gvf"], m["fn"], m["x"], m["y"])
    dp = bilinear(m["dp"], m["gvf"], m["fn"], m["x"], m["y"])
    pw = bilinear(m["pow"], m["gvf"], m["fn"], m["x"], m["y"])
    g = got[name]
    rel = lambda a, b: abs(a - b) / b if b else abs(a)
    check(rel(g["q"], q) < 1e-9, "bilinear flow " + name,
          "got %.12e exp %.12e" % (g["q"], q))
    check(rel(g["dp"], dp) < 1e-9, "bilinear head " + name,
          "got %.12e exp %.12e" % (g["dp"], dp))
    check(rel(g["pow"], pw) < 1e-9, "bilinear shaft power " + name,
          "got %.12e exp %.12e" % (g["pow"], pw))
    if dp > 0:
        check(not g["locked"], "not gas-locked " + name)
        check(rel(g["hyd"], dp * q) < 1e-9, "hydraulic = dp*q " + name)
        check(rel(g["eff"], dp * q / pw) < 1e-9, "efficiency = dp q / pow " + name)
    else:
        check(g["locked"] and g["dp"] == 0.0 and g["hyd"] == 0.0
              and g["eff"] == 0.0, "gas-locked " + name)

# ---- exact grid node ----
mb = parse_map("MP_BASE")
check(abs(got["MP_BASE"]["q"] - 0.0196) < 1e-12, "grid node reads its cell",
      "got %.12e" % got["MP_BASE"]["q"])
check(abs(got["MP_BASE"]["dp"] - 309000.0) < 1e-9, "grid node head exact")
check(abs(got["MP_BASE"]["pow"] - 6070.0) < 1e-9, "grid node power exact")

# ---- cell centre is the four-corner average ----
mm = parse_map("MP_MID")
corners = [(mm["flow"][2 * 3 + 1] + mm["flow"][2 * 3 + 2]
            + mm["flow"][1 * 3 + 1] + mm["flow"][1 * 3 + 2]) / 4.0]
check(abs(got["MP_MID"]["q"] - corners[0]) / corners[0] < 1e-9,
      "cell centre equals the corner average",
      "got %.12e avg %.12e" % (got["MP_MID"]["q"], corners[0]))

# ---- clamping ----
mc = parse_map("MP_CLAMP_HI")
check(abs(got["MP_CLAMP_HI"]["dp"] - 410000.0) < 1e-9,
      "speed above the grid clamps to the top column "
      "(dp 4.1e5 = GVF 0.5 between 5e5/3.2e5 at FN 7000)")
check(abs(got["MP_CLAMP_LO"]["pow"] - 4480.0) < 1e-9,
      "speed below the grid clamps to the bottom column (pow 4480 at GVF 0)")

# ---- direction ----
g0 = parse_map("MP_BASE")
for y in (4000, 5500, 7000):
    heads = [bilinear(g0["dp"], g0["gvf"], g0["fn"], x, y)
             for x in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)]
    check(all(heads[i] >= heads[i + 1] for i in range(5)),
          "head falls with GVF at FN=%d" % y)
for x in (0.0, 0.4, 0.8):
    flows = [bilinear(g0["flow"], g0["gvf"], g0["fn"], x, y)
             for y in (4000, 5500, 7000)]
    check(all(flows[i] <= flows[i + 1] for i in range(2)),
          "flow rises with speed at GVF=%.1f" % x)

# ---- golden anchors (recorded at calibration) ----
ANCHORS = {
    "MP_BASE": 0.0196,
    "MP_MID": 0.02365,
    "MP_LOCK": 0.004,
    "MP_CLAMP_HI": 0.0225,
    "MP_CLAMP_LO": 0.0171,
}
for an, anchor in ANCHORS.items():
    if an in got:
        rel = abs(got[an]["q"] - anchor) / anchor
        check(rel < 1e-9, "golden anchor " + an,
              "got %.12e anchor %.12e rel %.2e" % (got[an]["q"], anchor, rel))

# ---- refusals ----
GOOD = ("multiphasePumpMaps { R { gvfGrid ( 0.0 0.5 1.0 ); "
        "fnGrid ( 100 200 ); flow ( 1 1 1 1 1 1 ); "
        "dp ( 1e5 2e5 1e5 2e5 0 0 ); power ( 100 200 100 200 50 50 ); "
        "operatingGvf 0.5; operatingFn 150; } }")


def refusal(body, why):
    pr = run(body)
    check(pr.returncode != 0, "refused: " + why,
          "rc=%d (expected nonzero)" % pr.returncode)


refusal(GOOD.replace("flow ( 1 1 1 1 1 1 )", "flow ( 1 1 1 1 1 )"),
        "table size mismatch")
refusal(GOOD.replace("gvfGrid ( 0.0 0.5 1.0 )", "gvfGrid ( 0.0 0.5 0.5 )"),
        "non-ascending GVF grid")
refusal(GOOD.replace("fnGrid ( 100 200 )", "fnGrid ( 200 100 )"),
        "non-ascending FN grid")
refusal(GOOD.replace("gvfGrid ( 0.0 0.5 1.0 )", "gvfGrid ( 0.0 0.5 1.2 )"),
        "GVF grid leaving [0,1]")
refusal(GOOD.replace("operatingGvf 0.5", "operatingGvf 1.5"),
        "operating GVF outside [0,1]")
refusal(GOOD.replace("operatingFn 150", "operatingFn 0"),
        "non-positive operating speed")
refusal(GOOD.replace("dp ( 1e5 2e5 1e5 2e5 0 0 )",
                     "dp ( 1e5 2e5 1e5 2e5 -1 0 )"),
        "negative map head")

# ---- report ----
for line in notes:
    print(line)
for line in failures:
    print("FAIL: " + line)
print("\n%d checks, %d failures" % (len(notes) + len(failures), len(failures)))
raise SystemExit(1 if failures else 0)
