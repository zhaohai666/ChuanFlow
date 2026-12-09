#!/usr/bin/env python3
"""5.430 (T32): the nodal engine's non-isothermal VLP.

The VLP march was hard-refused any thermal key (nodal.cpp "the VLP march is
isothermal"). This honours `well { geothermalGradient; surfaceTemperature;
segments; }` as a prescribed wellbore temperature profile: the black-oil column is
marched in depth segments, each priced at its own temperature, so a cooler (near-
surface) fluid is denser -> a heavier hydrostatic column -> a different lift curve
and operating point. A well with no profile keeps the isothermal whole-column march
bit for bit.

Anchors (a vogel-IPR + Beggs-Brill-VLP producing well, T=340 K):
  A. ISOTHERMAL DEFAULT BIT-EXACT. No profile keys reproduces the standing operating
     point (q ~= 0.002908, column ~= 18.64 MPa).
  B. PROFILE REACHES THE VLP. A geothermal gradient changes the static column and the
     operating point (this is a solve, not a print-only knob).
  C. PHYSICS DIRECTION. Hotter-down profile -> cooler, denser near-surface fluid ->
     HEAVIER static column (higher rate-0 bottom pressure) and a LOWER rate (the
     well lifts against more back-pressure), regime toward intermittent.
  D. MONOTONE. Larger geothermalGradient -> heavier column -> lower rate.
  E. SURFACE ANCHOR. surfaceTemperature alone (a uniform cold column) also lifts the
     column above the isothermal value.
  F. REFUSALS. negative geothermalGradient, sub-1 surfaceTemperature, segments < 1;
     and the steady-transport-march keys (wallTemperature / heatCapacity) still refuse.

usage: check_thermal_nodal.py <nodal-bin> <nodal-case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
WORK = tempfile.mkdtemp(prefix="chflow-tnodal-")
FAILURES = []
PASSES = 0


def ok(m):
    global PASSES
    PASSES += 1
    print("  ok: " + m)


def fail(m):
    FAILURES.append(m)
    print("  FAIL: " + m)


def run(text, tag):
    p = os.path.join(WORK, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr


def fields(out):
    q = re.search(r"well q (\S+) pwf (\S+)", out)
    col = re.search(r"column p (\S+)", out)
    hu = re.search(r"well holdup (\S+) regime (\S+)", out)
    return {
        "q": float(q.group(1)) if q else None,
        "pwf": float(q.group(2)) if q else None,
        "column": float(col.group(1)) if col else None,
        "holdup": float(hu.group(1)) if hu else None,
        "regime": hu.group(2) if hu else None,
        "conv": "nodal solved" in out and "converged" in out,
    }


SRC = open(CASE).read()


def with_well(extra):
    # inject keys just after `elevation ...;` inside the well block
    return re.sub(r"(elevation\s+\S+;)", r"\1 " + extra, SRC, count=1)


# A isothermal default
rc, out = run(SRC, "iso")
f = fields(out)
if f["q"] is not None and abs(f["q"] - 0.00290813254206) < 1e-8 and abs(f["column"] - 18641266.279) < 1.0:
    ok("A: isothermal default reproduces the standing point (q %.10f column %.1f)" % (f["q"], f["column"]))
else:
    fail("A: isothermal default drifted: %r" % f)

# B profile reaches the VLP
rcg, outg = run(with_well("geothermalGradient 0.03;"), "geo")
fg = fields(outg)
if fg["q"] is not None and abs(fg["q"] - f["q"]) > 1e-6 and abs(fg["column"] - f["column"]) > 1.0:
    ok("B: geothermal gradient changes column (%.3e->%.3e) and rate (%.6f->%.6f): the "
       "profile reaches the VLP solve" % (f["column"], fg["column"], f["q"], fg["q"]))
else:
    fail("B: profile had no effect: %r vs %r" % (fg, f))

# C physics direction: heavier column, lower rate, toward intermittent
if fg["column"] > f["column"] and fg["q"] < f["q"]:
    ok("C: a geothermal profile (cooler, denser near surface) gives a HEAVIER static "
       "column (%.3e > %.3e) and LOWER rate (%.6f < %.6f)" % (fg["column"], f["column"], fg["q"], f["q"]))
else:
    fail("C: direction wrong: col %.3e vs %.3e, q %.6f vs %.6f" % (fg["column"], f["column"], fg["q"], f["q"]))

# D monotone in gradient
qs = []
cols = []
for g in (0.01, 0.03, 0.06):
    rcm, om = run(with_well("geothermalGradient %g;" % g), "g%g" % g)
    fm = fields(om)
    qs.append(fm["q"]); cols.append(fm["column"])
if all(x is not None for x in qs) and qs[0] > qs[1] > qs[2] and cols[0] < cols[1] < cols[2]:
    ok("D: rate strictly falls and column strictly rises with geothermalGradient "
       "(q %.6f>%.6f>%.6f)" % (qs[0], qs[1], qs[2]))
else:
    fail("D: not monotone: q=%r col=%r" % (qs, cols))

# E surface anchor
rcs, outs = run(with_well("surfaceTemperature 280;"), "surf")
fe = fields(outs)
if fe["column"] is not None and fe["column"] > f["column"]:
    ok("E: a uniform colder surface-anchored column lifts the static column above the "
       "isothermal value (%.3e > %.3e)" % (fe["column"], f["column"]))
else:
    fail("E: surface anchor did not lift the column: %r" % fe)

# F refusals
def refuses(tag, text, needle):
    rcx, outx = run(text, tag)
    return rcx != 0 and needle in outx

for tag, extra, needle in [
    ("neggrad", "geothermalGradient -0.01;", "negative gradient"),
    ("badsurf", "surfaceTemperature 0.5;", "kelvin"),
    ("segs", "segments 0;", "depth-segment count"),
    ("wallT", "wallTemperature 300;", "temperature-march"),
    ("cp", "heatCapacity 2000;", "temperature-march"),
]:
    if refuses(tag, with_well(extra), needle):
        ok("F: refused %s (%s)" % (tag, needle))
    else:
        fail("F: %s not refused" % tag)

print("check_thermal_nodal: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-thermal-nodal: all anchors passed")
