#!/usr/bin/env python3
"""Verify 5.501 S1: transient sliding mesh (rotating annular rotor zone).

usage: check_sliding_mesh.py <chflow-3d-sliding-mesh> <slidingMesh/case.dict>

The checker parses the case zones and the `SLIDING ...` log lines, rebuilds the
annular interface geometry (chordal face radius r_m cos(d/2), chord area
2 r_m sin(d/2) dz, face-centre angles (k+1/2)d + omega t for the rotor and
(k+1/2)d for the stator), the azimuthal overlap weights
    w_ij = overlap(theta_i, theta_j) / d
of the circular intervals, and re-derives every printed face value
    value_i = sum_j w_ij donor_j
plus row sums, area-weighted conservation and the GCL / volume drift of the
rigid rotation. At the final step the ten turns sweep exactly one cell pitch,
so the rotated rotor face set must coincide with the stator face set.
Malformed declarations are refused.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
TWO_PI = 2.0 * math.pi

fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-14):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


def wrap(a):
    return a % TWO_PI


def signed(a):
    a = (a + math.pi) % TWO_PI - math.pi
    return a


def block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    depth, i = 1, m.end()
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[m.end():i - 1]


def remove_block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    depth, i = 1, m.end()
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[:m.start()] + text[i:]


def num(text, pattern, default=None):
    m = re.search(pattern, text)
    if not m:
        if default is not None:
            return default
        raise SystemExit("cannot read %r" % pattern)
    return float(m.group(1))


def parse_zone(d):
    r = d.get("r")
    c = d.get("cells")
    z = d.get("z")
    return dict(r0=r[0], r1=r[1], nr=int(c[0]), nt=int(c[1]), nz=int(c[2]),
                z0=z[0], z1=z[1])


def parse_case(text):
    s = block(text, "slidingMesh")
    cfg = dict(
        omega=num(s, r"\bomega\s+(" + NUM + r")\s*;"),
        dt=num(s, r"\bdt\s+(" + NUM + r")\s*;"),
        steps=int(num(s, r"\bsteps\s+(" + NUM + r")\s*;")),
        reportEvery=int(num(s, r"\breportEvery\s+(" + NUM + r")\s*;")),
    )
    for zone in ("rotor", "stator"):
        zd = block(s, zone)
        cfg[zone] = parse_zone({
            "r": [float(v) for v in re.search(r"\br\s*\(([^)]*)\)", zd).group(1).split()],
            "cells": [float(v) for v in re.search(r"\bcells\s*\(([^)]*)\)", zd).group(1).split()],
            "z": [float(v) for v in re.search(r"\bz\s*\(([^)]*)\)", zd).group(1).split()],
        })
    for fk in ("rotorField", "statorField"):
        fd = block(s, fk)
        cfg[fk] = dict(
            a=float(re.search(r"\ba\s+(" + NUM + r")\s*;", fd).group(1)),
            b=num(fd, r"\bb\s+(" + NUM + r")\s*;", 0.0),
            c=num(fd, r"\bc\s+(" + NUM + r")\s*;", 0.0),
        )
    return cfg


def overlap(a, b, width):
    total = 0.0
    a1, a2 = a - width / 2, a + width / 2
    b1, b2 = b - width / 2, b + width / 2
    for k in (-1, 0, 1):
        lo = max(a1, b1 + TWO_PI * k)
        hi = min(a2, b2 + TWO_PI * k)
        if hi > lo:
            total += hi - lo
    return total


def run(exe, work, text, name="case.dict"):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([exe, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def parse_log(out):
    mesh = re.search(r"SLIDING mesh: rotorCells (\d+) statorCells (\d+) "
                     r"rotorFaces (\d+) statorFaces (\d+)", out)
    steps = {}
    for m in re.finditer(
            r"SLIDING step (\d+): t (" + NUM + r") angle (" + NUM + r") "
            r"maxGcl (" + NUM + r") maxVolDrift (" + NUM + r") "
            r"rowErrR (" + NUM + r") rowErrS (" + NUM + r") "
            r"consR (" + NUM + r") consS (" + NUM + r")", out):
        steps[int(m.group(1))] = dict(t=float(m.group(2)), angle=float(m.group(3)),
                                      maxGcl=float(m.group(4)),
                                      maxVolDrift=float(m.group(5)),
                                      rowErrR=float(m.group(6)),
                                      rowErrS=float(m.group(7)),
                                      consR=float(m.group(8)),
                                      consS=float(m.group(9)))
    rotor = {}
    stator = {}
    pat = (r"SLIDING (rotor|stator)Face (\d+) (\d+): theta (" + NUM
           + r") r (" + NUM + r") area (" + NUM + r") donor (" + NUM
           + r") value (" + NUM + r")")
    for m in re.finditer(pat, out):
        row = dict(theta=float(m.group(4)), r=float(m.group(5)),
                   area=float(m.group(6)), donor=float(m.group(7)),
                   value=float(m.group(8)))
        (rotor if m.group(1) == "rotor" else stator)[
            (int(m.group(2)), int(m.group(3)))] = row
    return mesh, steps, rotor, stator


def expected_cell_angle(k, nt):
    return TWO_PI * (k + 0.5) / nt


def verify_main(work, text, cfg):
    r, out = run(EXE, work, text)
    check("runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    mesh, steps, rotor, stator = parse_log(out)
    check("mesh line", mesh is not None)
    if not mesh:
        return
    zoneR, zoneS = cfg["rotor"], cfg["stator"]
    nt = zoneR["nt"]
    dth = TWO_PI / nt
    rm = zoneR["r1"]
    dz = zoneR["z1"] - zoneR["z0"]
    faceR = rm * math.cos(dth / 2.0)
    faceArea = 2.0 * rm * math.sin(dth / 2.0) * dz
    check("rotor cells", int(mesh.group(1)) == zoneR["nr"] * nt * zoneR["nz"])
    check("stator cells", int(mesh.group(2)) == zoneS["nr"] * nt * zoneS["nz"])
    check("interface face count", int(mesh.group(3)) == nt and int(mesh.group(4)) == nt)

    rep_steps = sorted(set([0] + [s for s in range(1, cfg["steps"] + 1)
                                  if s % cfg["reportEvery"] == 0 or s == cfg["steps"]]))
    check("reported steps", sorted(steps.keys()) == rep_steps,
          "got %s want %s" % (sorted(steps.keys()), rep_steps))
    for st in rep_steps:
        if st not in steps:
            continue
        line = steps[st]
        angle = cfg["omega"] * cfg["dt"] * st
        close("step %d time" % st, line["t"], st * cfg["dt"], 1e-12, 1e-14)
        close("step %d angle" % st, line["angle"], angle, 1e-12, 1e-14)
        check("step %d gcl small" % st, line["maxGcl"] < 1e-11, line["maxGcl"])
        check("step %d volume drift small" % st, line["maxVolDrift"] < 1e-11,
              line["maxVolDrift"])
        check("step %d row errors" % st,
              line["rowErrR"] < 1e-11 and line["rowErrS"] < 1e-11,
              "%g %g" % (line["rowErrR"], line["rowErrS"]))
        check("step %d conservation" % st,
              line["consR"] < 1e-11 and line["consS"] < 1e-11,
              "%g %g" % (line["consR"], line["consS"]))

        rotor_faces = {j: rotor[(st, j)] for j in range(nt) if (st, j) in rotor}
        stator_faces = {i: stator[(st, i)] for i in range(nt) if (st, i) in stator}
        check("step %d rotor face lines" % st, len(rotor_faces) == nt)
        check("step %d stator face lines" % st, len(stator_faces) == nt)
        if len(rotor_faces) != nt or len(stator_faces) != nt:
            continue
        # geometry and donor field values
        rotor_angles = []
        for j, row in rotor_faces.items():
            close("step %d rotor %d theta" % (st, j), row["theta"],
                  wrap((j + 0.5) * dth + angle), 1e-9, 1e-10)
            close("step %d rotor %d r" % (st, j), row["r"], faceR, 1e-9, 1e-12)
            close("step %d rotor %d area" % (st, j), row["area"], faceArea, 1e-9, 1e-11)
            th0 = expected_cell_angle(j, nt)
            f = cfg["rotorField"]
            want = f["a"] + f["b"] * math.cos(th0) + f["c"] * math.sin(th0)
            close("step %d rotor %d donor" % (st, j), row["donor"], want, 1e-10, 1e-11)
            rotor_angles.append((row["theta"], row["donor"]))
        stator_angles = []
        for i, row in stator_faces.items():
            close("step %d stator %d theta" % (st, i), row["theta"],
                  wrap((i + 0.5) * dth), 1e-9, 1e-10)
            close("step %d stator %d r" % (st, i), row["r"], faceR, 1e-9, 1e-12)
            close("step %d stator %d area" % (st, i), row["area"], faceArea, 1e-9, 1e-11)
            th0 = expected_cell_angle(i, nt)
            f = cfg["statorField"]
            want = f["a"] + f["b"] * math.cos(th0) + f["c"] * math.sin(th0)
            close("step %d stator %d donor" % (st, i), row["donor"], want, 1e-10, 1e-11)
            stator_angles.append((row["theta"], row["donor"]))
        # transferred values: stator<-rotor and rotor<-stator
        for i, row in stator_faces.items():
            val = 0.0
            for thd, dv in rotor_angles:
                w = overlap(row["theta"], thd, dth) / dth
                val += w * dv
            close("step %d stator %d value" % (st, i), row["value"], val, 1e-9, 1e-10)
        for j, row in rotor_faces.items():
            val = 0.0
            for thd, dv in stator_angles:
                w = overlap(row["theta"], thd, dth) / dth
                val += w * dv
            close("step %d rotor %d value" % (st, j), row["value"], val, 1e-9, 1e-10)
        # row sums and area-weighted conservation rebuilt from the lines
        for side, faces, donors in (("stator", stator_faces, rotor_angles),
                                    ("rotor", rotor_faces, stator_angles)):
            for idx, row in faces.items():
                s = sum(overlap(row["theta"], thd, dth) / dth for thd, _ in donors)
                close("step %d %s %d row sum" % (st, side, idx), s, 1.0, 1e-10, 1e-10)
            int_t = sum(f["area"] * f["value"] for f in faces.values())
            int_d = sum(faceArea * dv for _, dv in donors)
            close("step %d %s integral" % (st, side), int_t, int_d, 1e-9, 1e-11)
        # after a whole cell pitch the two face sets coincide
        if abs(wrap(angle)) < 1e-12 or abs(wrap(angle) - TWO_PI) < 1e-12:
            rot_set = sorted(round(r["theta"], 10) for r in rotor_faces.values())
            sta_set = sorted(round(r["theta"], 10) for r in stator_faces.values())
            check("step %d aligned face sets" % st, rot_set == sta_set)

    # one full pitch rotation coincidence
    total_angle = cfg["omega"] * cfg["dt"] * cfg["steps"]
    check("case sweeps one cell pitch", abs(total_angle - dth) < 1e-9,
          "%.12g vs %.12g" % (total_angle, dth))


def verify_rejects(work, text):
    def reject(label, new_text, needle):
        r, out = run(EXE, work, new_text, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in out,
              "rc=%d %s" % (r.returncode, out.strip()[-180:]))

    reject("mismatched radius",
           text.replace("r (0.2 0.4);", "r (0.2 0.45);", 1),
           "rotor outer radius must equal stator inner radius")
    reject("mismatched nt",
           text.replace("cells (2 8 1);", "cells (2 6 1);", 1),
           "must share nt, nz and z range")
    reject("zero dt", text.replace("dt 0.01;", "dt 0;", 1), "dt must be positive")
    reject("zero reportEvery",
           text.replace("reportEvery 5;", "reportEvery 0;", 1),
           "reportEvery must be >= 1")
    reject("bad centre",
           text.replace("centre (0 0);", "centre (0 0 0);", 1),
           "centre needs two components")
    reject("missing stator", re.sub(r"stator\s*\{[^}]*\}", "", text, count=1, flags=re.S),
           "needs rotor{} and stator{}")
    reject("zero axis", text.replace("axis  (0 0 1);", "axis  (0 0 0);", 1),
           "axis must be finite and non-zero")
    reject("bad annulus",
           text.replace("r (0.2 0.4);", "r (0.2 0.2);", 1),
           "needs 0 < r0 < r1")
    reject("z mismatch",
           text.replace("z (-0.05 0.05);", "z (-0.05 0.06);", 1),
           "must share nt, nz and z range")


def main():
    work = tempfile.mkdtemp(prefix="chflow_sliding_")
    with open(CASE) as fh:
        text = fh.read()
    cfg = parse_case(text)
    verify_main(work, text, cfg)
    verify_rejects(work, text)
    if fails:
        print("FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:40]:
            print("  -", f)
        sys.exit(1)
    print("check_sliding_mesh: all %d checks passed" % total)


if __name__ == "__main__":
    main()
