#!/usr/bin/env python3
"""5.415 (T11): grade the axisymmetric diffusion correction on a wedge mesh.

usage: check_wedge_diffusion.py <scalar-binary> \
        <blockN8> <blockN16> <blockN32> <blockOff> <prismOn> <prismOff>

Steady diffusion between the radial faces of a thin sector, no advection. The
cylindrical operator (1/r) d/dr (r dT/dr) with T=0 at r1 and T=1 at r2 has the
logarithmic line-source solution T(r) = ln(r/r1)/ln(r2/r1); the slab Laplacian
alone gives the linear ramp, so the source-off twin must miss the log law.

The block ladder (orthogonal hexes) is graded on the convergence ORDER toward
the log law. The prism pair (gmsh type 6, the wedge cell type) is graded on
the on/off GAP only: splitting the rectangle into two triangles leaves the
x-faces 27 deg off the centre chain, and the linear scheme there carries a
mesh-fixed anisotropy bias that the source cannot remove.
"""
import math
import os
import re
import subprocess
import sys

R1 = 0.02
R2 = 0.10


def read_cells(path):
    txt = open(path).read()
    pts = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    coords = [float(v) for v in pts.split()]
    points = list(zip(coords[0::3], coords[1::3], coords[2::3]))
    conn = re.search(r'Name="connectivity" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    offs = re.search(r'Name="offsets" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    tv = re.search(
        r'<DataArray type="Float64" Name="T" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    tvals = [float(v) for v in tv.split()]
    ci = [int(v) for v in conn.split()]
    oi = [int(v) for v in offs.split()]
    cells = []
    prev = 0
    for k, o in enumerate(oi):
        vids = ci[prev:o]
        prev = o
        n = len(vids)
        cx = sum(points[v][0] for v in vids) / n
        cy = sum(points[v][1] for v in vids) / n
        cells.append((cx, cy, tvals[k]))
    return cells


def run(binary, case):
    workdir = os.path.dirname(case)
    r = subprocess.run([binary, case], capture_output=True, text=True, cwd=workdir)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        print(r.stderr[-2000:])
        raise SystemExit("solver failed on " + case)
    return read_cells(os.path.join(workdir, "out_wedge_diffusion.vtu"))


def log_law(r):
    return math.log(r / R1) / math.log(R2 / R1)


def deviation(binary, case):
    cells = run(binary, case)
    dev = 0.0
    for (cx, cy, t) in cells:
        r = math.sqrt(cx * cx + cy * cy)
        dev = max(dev, abs(t - log_law(r)))
    return dev


def main():
    binary = sys.argv[1]
    errors = [deviation(binary, c) for c in sys.argv[2:5]]
    off_err = deviation(binary, sys.argv[5])
    prism_on = deviation(binary, sys.argv[6])
    prism_off = deviation(binary, sys.argv[7])
    for name, e in zip(sys.argv[2:5], errors):
        print("%s: deviation from the log law %.3e" % (os.path.basename(os.path.dirname(name)), e))
    print("block off: %.3e | prism on: %.3e | prism off: %.3e" % (off_err, prism_on, prism_off))

    bad = []
    if not (errors[0] > errors[1] > errors[2]):
        bad.append("block deviations must decrease monotonically along the ladder")
    if errors[1] / errors[2] < 2.5 or errors[0] / errors[1] < 2.5:
        bad.append("block refinement rate below 2.5x per halving (observed %.2f, %.2f)"
                   % (errors[0] / errors[1], errors[1] / errors[2]))
    if errors[2] > 5e-3:
        bad.append("finest block deviation %.3e above 5e-3" % errors[2])
    if off_err < 0.1:
        bad.append("block source-off deviation %.3e too small to prove the source matters" % off_err)
    if prism_on > 0.06:
        bad.append("prism deviation %.3e above the mesh-bias ceiling 0.06" % prism_on)
    if prism_on > prism_off / 3.0:
        bad.append("prism on/off gap too small (%.3e vs %.3e)" % (prism_on, prism_off))
    if prism_off < 0.1:
        bad.append("prism source-off deviation %.3e too small" % prism_off)

    if bad:
        for b in bad:
            print("FAIL: " + b)
        raise SystemExit(1)
    print("wedge diffusion: the block ladder converges to the cylindrical"
          " log-law, and the prism wedge cells move toward it with the source on")


if __name__ == "__main__":
    main()
