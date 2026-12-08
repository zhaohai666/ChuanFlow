#!/usr/bin/env python3
"""5.415 (T11): grade the axisymmetric wedge source on the thin-sector mesh.

usage: check_wedge_poiseuille.py <piso-binary> <caseN8> <caseN16> <caseN32> <caseOff>

The domain is a sector one cell thick, closed in z by a period, driven by a
uniform axial body force f. The analytic steady answer is the Hagen-Poiseuille
parabola u_z(r) = f/(4 mu) (R^2 - r^2); without the 1/r geometric source the
same mesh solves the plane-channel problem f/(2 mu) (R^2 - r^2), whose peak is
exactly twice as high -- the false-axisymmetric error. The ladder of three
refinements must reduce the error monotonically at a visible rate, and the
source-off twin must show the factor-2 signature.
"""
import math
import os
import re
import subprocess
import sys

R = 0.1
NU = 0.01
F = 0.01
U_PEAK = F * R * R / (4.0 * NU)  # analytic pipe peak


def read_cells(path):
    txt = open(path).read()
    pts = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    coords = [float(v) for v in pts.split()]
    points = list(zip(coords[0::3], coords[1::3], coords[2::3]))
    conn = re.search(r'Name="connectivity" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    offs = re.search(r'Name="offsets" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    uv = re.search(
        r'<DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    uvals = [float(v) for v in uv.split()]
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
        cells.append((cx, cy, uvals[3 * k], uvals[3 * k + 1], uvals[3 * k + 2]))
    return cells


def run(binary, case):
    workdir = os.path.dirname(case)
    r = subprocess.run([binary, case], capture_output=True, text=True, cwd=workdir)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        print(r.stderr[-2000:])
        raise SystemExit("solver failed on " + case)
    return read_cells(os.path.join(workdir, "out_wedge_poiseuille.vtu"))


def pipe_profile(r):
    return F / (4.0 * NU) * (R * R - r * r)


def main():
    binary = sys.argv[1]
    ladder = sys.argv[2:5]
    off_case = sys.argv[5]

    errors = []
    for case in ladder:
        cells = run(binary, case)
        err = 0.0
        for (cx, cy, ux, uy, uz) in cells:
            r = math.sqrt(cx * cx + cy * cy)
            err = max(err, abs(uz - pipe_profile(r)) / U_PEAK)
        errors.append(err)
        print("%s: relative error vs Hagen-Poiseuille %.3e" % (os.path.basename(case), err))

    # the source-off twin: the plane-channel answer, peak exactly 2x the pipe
    cells = run(binary, off_case)
    off_err = 0.0
    off_peak = 0.0
    for (cx, cy, ux, uy, uz) in cells:
        r = math.sqrt(cx * cx + cy * cy)
        off_err = max(off_err, abs(uz - pipe_profile(r)) / U_PEAK)
        off_peak = max(off_peak, uz)
    print("%s: source-off error %.3e, peak ratio %.4f" %
          (os.path.basename(off_case), off_err, off_peak / U_PEAK))

    bad = []
    if not (errors[0] > errors[1] > errors[2]):
        bad.append("errors must decrease monotonically along the ladder")
    if errors[1] / errors[2] < 1.5 or errors[0] / errors[1] < 1.5:
        bad.append("refinement rate below 1.5x per halving (observed %.2f, %.2f)"
                   % (errors[0] / errors[1], errors[1] / errors[2]))
    if errors[2] > 5e-3:
        bad.append("finest mesh error %.3e above 5e-3" % errors[2])
    if not (1.8 < off_peak / U_PEAK < 2.2):
        bad.append("source-off peak ratio %.3f not the plane-channel 2.0" % (off_peak / U_PEAK))
    if off_err < 0.5:
        bad.append("source-off error %.3e too small to prove the source matters" % off_err)

    if bad:
        for b in bad:
            print("FAIL: " + b)
        raise SystemExit(1)
    print("wedge Poiseuille: ladder converges to the analytic pipe profile,"
          " the source-off twin reproduces the false-axisymmetric factor 2")


if __name__ == "__main__":
    main()
