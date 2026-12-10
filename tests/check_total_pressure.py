#!/usr/bin/env python3
"""5.445: the total-pressure inlet, end to end through chflow-piso-foam.

A free-slip channel with a total pressure p0 on the inlet and p = 0 on the
outlet has one exact answer: the Bernoulli speed sqrt(2 p0) fills the channel
as a plug (uniform U, uniform p = 0, so every term of the momentum equation
vanishes on its own), and the mass flow is A sqrt(2 p0). Three arms:

  A  p0 = 0.5   -> mdot = A * 1
  B  p0 = 2.0   -> mdot = A * 2, and the A:B ratio witnesses the sqrt scale
  C  outlet p = 2 p0 > p0 -> backflow: the inlet face clamps to zero speed,
     the channel sits at rest, and nothing is NaN.

Plus the refusals the app must print rather than solve: an unknown key in the
totalPressure block and a zero direction.

The carrier is the transient step, not SIMPLE: the boundary flux is an explicit
sqrt of the cell pressure the last sweep solved, so in the steady iteration the
loop (p drops -> faster inflow -> p drops) has a gain the pressure relaxation
cannot damp -- measured on this very channel, dp 2.2 -> 8e4 -> 6e10 by sweep 3.
PISO bounds the same loop with rAU ~ V/dt per step, which is the same lesson
5.444 priced on the rotating duct. And both solvers carry the boundary's flux
response into the pressure matrix (coupleTotalPressureFlux): without it even
PISO's exact plug -- U = sqrt(2 p0), p = 0, every term zero on its own --
grew to 95x the Bernoulli speed within 40 steps, because the Poisson closed
the old face flux while the boundary re-read the new pressure.

Each arm starts from a perturbed plug (0.8 of the Bernoulli speed) rather than
from rest: the inviscid channel has no damping to spend a cold-start impulse
on, and the seed-to-plug relaxation is the statement being witnessed anyway.

usage: check_total_pressure.py <piso-binary>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    sys.exit("usage: check_total_pressure.py <piso-binary>")

PISO = os.path.abspath(sys.argv[1])
FAILURES = []

H, W, LX = 0.2, 0.1, 1.0          # channel section H x W, length LX
AREA = H * W
TMP = tempfile.mkdtemp(prefix="chflow-totalpressure-")


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def case_text(p0, p_out):
    u0 = 0.8 * math.sqrt(2.0 * p0)
    return """
block
{{
    min   (0 0 0);
    max   ({lx} {h} {w});
    cells (20 10 1);

    xmin  {{ name inlet;   type inlet;    }}
    xmax  {{ name outlet;  type outlet;   }}
    ymin  {{ name bottom;  type wall;     }}
    ymax  {{ name top;     type wall;     }}
    zmin  {{ name front;   type symmetry; }}
    zmax  {{ name back;    type symmetry; }}
}}

nu 1e-5;

initial {{ U ({u0} 0 0); }}

patches
{{
    inlet
    {{
        UType totalPressure;
        pType zeroGradient;
        totalPressure {{ p0 {p0}; direction (1 0 0); }}
    }}
    outlet {{ UType zeroGradient; p {pout}; pType fixedValue; }}
}}

schemes
{{
    ddt       Euler;
    div       upwind;
    laplacian corrected;
    grad      corrected;
}}

piso
{{
    dt            0.005;
    endTime       6.0;
    correctors    2;
    continuityTol 1e-8;
    reportEvery   500;
}}

output
{{
    vtk out_tp.vtu;
}}
""".format(lx=LX, h=H, w=W, p0=p0, pout=p_out, u0=("%.6f" % u0))


def run(tag, text, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([PISO, path], capture_output=True, text=True, cwd=TMP)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-900:]))
        return None
    if not expect_zero and p.returncode == 0:
        fail("%s: run was supposed to be refused but exited 0" % tag)
    return blob


def read_cells(path):
    """Cell centroids plus U.x and p, straight from the ascii vtu."""
    txt = open(path, encoding="utf-8").read()
    pts = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    coords = [float(v) for v in pts.split()]
    points = list(zip(coords[0::3], coords[1::3], coords[2::3]))
    conn = re.search(r'Name="connectivity" format="ascii">\s*(.*?)</DataArray>',
                     txt, re.S).group(1)
    offs = re.search(r'Name="offsets" format="ascii">\s*(.*?)</DataArray>',
                     txt, re.S).group(1)
    uvals = re.search(
        r'<DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    uv = [float(v) for v in uvals.split()]
    pvals = re.search(
        r'<DataArray type="Float64" Name="p" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    pv = [float(v) for v in pvals.split()]
    ci = [int(v) for v in conn.split()]
    oi = [int(v) for v in offs.split()]
    cells = []
    prev = 0
    k = 0
    for o in oi:
        vids = ci[prev:o]
        prev = o
        n = len(vids)
        cx = sum(points[v][0] for v in vids) / n
        cy = sum(points[v][1] for v in vids) / n
        cz = sum(points[v][2] for v in vids) / n
        cells.append((cx, cy, cz, uv[3 * k], uv[3 * k + 1], uv[3 * k + 2], pv[k]))
        k += 1
    return cells


def mdot_and_health(cells, tag):
    """Flux through the last interior column, plus the NaN/inf sweep."""
    for c in cells:
        for v in c[3:]:
            if not math.isfinite(v):
                fail("%s: non-finite field value %r" % (tag, v))
                return None
    xs = sorted({round(c[0], 6) for c in cells})
    col = [c for c in cells if abs(c[0] - xs[-1]) < 1e-6]
    dy = H / 10.0
    dz = W / 1.0
    return sum(c[3] * dy * dz for c in col)


def main():
    # ---- arm A: p0 = 0.5 -> plug at sqrt(2 p0) = 1 ----
    blob = run("armA", case_text(0.5, 0.0))
    if blob is not None:
        cells = read_cells(os.path.join(TMP, "out_tp.vtu"))
        m = mdot_and_health(cells, "armA")
        exact = AREA * math.sqrt(2.0 * 0.5)
        if m is not None:
            err = abs(m / exact - 1.0)
            print("  armA mdot=%.6e exact=%.6e rel=%.3e" % (m, exact, err))
            if err > 0.03:
                fail("armA: mdot %.6e is not within 3%% of A sqrt(2 p0) = %.6e"
                     % (m, exact))
            else:
                ok("armA: mdot = A sqrt(2 p0) within 3%")
            # the plug is the exact state, not just its integral
            u = [c[3] for c in cells]
            if max(u) - min(u) > 0.05 * max(u):
                fail("armA: U.x is not plug-like: spread %.3e" % (max(u) - min(u)))
            else:
                ok("armA: the profile stays plug-like")

    # ---- arm B: p0 = 2.0 -> speed 2, and the ratio witnesses the sqrt ----
    blob = run("armB", case_text(2.0, 0.0))
    if blob is not None:
        cells = read_cells(os.path.join(TMP, "out_tp.vtu"))
        m = mdot_and_health(cells, "armB")
        exact = AREA * math.sqrt(2.0 * 2.0)
        if m is not None:
            err = abs(m / exact - 1.0)
            print("  armB mdot=%.6e exact=%.6e rel=%.3e" % (m, exact, err))
            if err > 0.03:
                fail("armB: mdot %.6e is not within 3%% of A sqrt(2 p0) = %.6e"
                     % (m, exact))
            else:
                ok("armB: mdot = A sqrt(2 p0) within 3%")

    # the two arms together: quadrupling p0 doubles the flow. Each run writes
    # the same out_tp.vtu, so read it before launching the next one.
    blobA = run("armA2", case_text(0.5, 0.0))
    blobB = None
    mA = mB = None
    if blobA is not None:
        mA = mdot_and_health(read_cells(os.path.join(TMP, "out_tp.vtu")), "armA2")
        blobB = run("armB2", case_text(2.0, 0.0))
        if blobB is not None:
            mB = mdot_and_health(read_cells(os.path.join(TMP, "out_tp.vtu")), "armB2")
    if mA is not None and mB is not None:
        ratio = mB / mA
        print("  ratio mdot(4 p0)/mdot(p0) = %.4f (sqrt scale: 2)" % ratio)
        if abs(ratio - 2.0) > 0.03:
            fail("the flow does not scale with sqrt(p0): ratio %.4f" % ratio)
        else:
            ok("mdot scales with sqrt(p0)")

    # ---- arm C: backflow clamps the inlet, the channel rests, no NaN ----
    blob = run("armC", case_text(0.5, 1.0))
    if blob is not None:
        cells = read_cells(os.path.join(TMP, "out_tp.vtu"))
        m = mdot_and_health(cells, "armC")
        if m is not None:
            print("  armC mdot=%.3e (rest expected)" % m)
            if abs(m) > 0.02 * AREA * math.sqrt(2.0 * 0.5):
                fail("armC: backflow did not clamp the inlet: mdot %.3e" % m)
            else:
                ok("armC: backflow clamps the inlet to zero flux, fields finite")

    # ---- refusals: the app must say no, not silently solve something else ----
    blob = run("refuseKey",
               case_text(0.5, 0.0).replace("direction (1 0 0);",
                                           "direction (1 0 0); temperature 300;"),
               expect_zero=False)
    if blob is not None and "unknown key" not in blob:
        fail("refuseKey: exited %s but did not name the unknown key" % "nonzero")
    elif blob is not None:
        ok("unknown totalPressure key refused by name")

    blob = run("refuseDir",
               case_text(0.5, 0.0).replace("direction (1 0 0);",
                                           "direction (0 0 0);"),
               expect_zero=False)
    if blob is not None and "zero flow direction" not in blob:
        fail("refuseDir: exited nonzero but did not name the zero direction")
    elif blob is not None:
        ok("zero totalPressure direction refused by name")

    if FAILURES:
        raise SystemExit("%d totalPressure checks FAILED" % len(FAILURES))
    print("totalPressure verify: all checks pass")


if __name__ == "__main__":
    main()
