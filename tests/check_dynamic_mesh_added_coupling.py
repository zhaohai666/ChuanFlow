#!/usr/bin/env python3
"""Verify 5.584 DOFCOUPLING: symmetric x-theta_z added-inertia coupling on the
6DOF rigid body (declarative and fluidStress paths).

usage: check_dynamic_mesh_added_coupling.py <chflow-3d-dynamic-mesh> <case.dict>

Pure stdlib.  Replays the coupled 2x2 effective mass system
  [[m+addedMass, c], [c, I+addedInertia]] [v', omega']^T = [r1, r2]^T
with an independent RK4 and a 20x-substep convergence reference.  Twins cover
c=+0.8, -0.8, explicit 0 vs absent (byte-identical and equal to the 5.583
diagonal result), near-definite c=1.9, fluidStress gravity-x arm (both F_x and
M_z), scalar invariance/GCL, log line, and two positive-definite refusals.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
count = 0


def check(cond, msg, detail=""):
    global count
    count += 1
    if not cond:
        fails.append((msg + (" " + detail if detail else "")).strip())


def close(a, b, rel, abs_=0.0):
    global count
    count += 1
    if not abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_):
        fails.append("close got %.12g want %.12g" % (a, b))


def block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        raise RuntimeError("no " + name + " block")
    start = m.end() - 1
    depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[start + 1:j]
    raise RuntimeError("unbalanced " + name + " block")


def scalar(txt, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", txt)
    if not m:
        if default is not None:
            return default
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))


def vectors(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(\s*(" + NUM + r")\s+("
                  + NUM + r")\s+(" + NUM + r")\s*\)", txt)
    if not m:
        raise RuntimeError("no vector " + key)
    return tuple(float(m.group(i)) for i in (1, 2, 3))


def set_scalar(txt, key, val):
    pat = r"(\b" + re.escape(key) + r"\s+)" + NUM + r"(\s*;)"
    if not re.search(pat, txt):
        raise RuntimeError("cannot set scalar " + key)
    return re.sub(pat, lambda m: m.group(1) + str(val) + m.group(2), txt, count=1)


def strip_scalar_line(txt, key):
    return re.sub(r"^\s*" + re.escape(key) + r"\s+" + NUM + r"\s*;\s*$\n?", "",
                  txt, count=1, flags=re.M)


def run(txt, tag):
    with tempfile.TemporaryDirectory(prefix="cf_cpl_") as td:
        p = os.path.join(td, tag + ".dict")
        with open(p, "w") as fh:
            fh.write(txt)
        return subprocess.run([sys.argv[1], p], capture_output=True, text=True)


def parse_dynmesh(out):
    keys = ("t", "x", "v", "theta", "omega", "scalarMean", "massBalance")
    pat = re.compile(r"DYNMESH\s+" + r"\s+".join("(" + NUM + ")" for _ in keys))
    recs = []
    for line in out.splitlines():
        m = pat.search(line)
        if m:
            recs.append({k: float(m.group(i + 1)) for i, k in enumerate(keys)})
    return recs


def coupled_deriv(q, p, F, M, mEff, iEff, cpl):
    det = mEff * iEff - cpl * cpl
    r1 = F - p["drag"] * q[1]
    r2 = M - p["rotDrag"] * q[3] - p["rotStiffness"] * q[2]
    return (q[1], (iEff * r1 - cpl * r2) / det,
            q[3], (-cpl * r1 + mEff * r2) / det)


def rk4_step(q, p, F, M, mEff, iEff, cpl, h):
    def d(z):
        return coupled_deriv(z, p, F, M, mEff, iEff, cpl)
    k1 = d(q)
    q2 = tuple(q[i] + 0.5 * h * k1[i] for i in range(4))
    k2 = d(q2)
    q3 = tuple(q[i] + 0.5 * h * k2[i] for i in range(4))
    k3 = d(q3)
    q4 = tuple(q[i] + h * k3[i] for i in range(4))
    k4 = d(q4)
    return tuple(q[i] + h / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
                 for i in range(4))


def integrate(p, F, M, substeps=1):
    mEff = p["mass"] + p["addedMass"]
    iEff = p["inertia"] + p["addedInertia"]
    cpl = p["addedCoupling"]
    q = (0.0, 0.0, p["theta0"], p["omega0"])
    for _ in range(p["steps"]):
        for _ in range(substeps):
            q = rk4_step(q, p, F, M, mEff, iEff, cpl, p["dt"] / substeps)
    return q


def parse_case(txt):
    dm = block(txt, "dynamicMesh")
    return {
        "mass": scalar(dm, "mass"),
        "drag": scalar(dm, "drag"),
        "inertia": scalar(dm, "inertia"),
        "rotDrag": scalar(dm, "rotDrag"),
        "rotStiffness": scalar(dm, "rotStiffness"),
        "theta0": scalar(dm, "theta0"),
        "omega0": scalar(dm, "omega0"),
        "dt": scalar(dm, "dt"),
        "steps": int(scalar(dm, "steps")),
        "bodyForce": vectors(dm, "bodyForce"),
        "addedMass": scalar(dm, "addedMass", 0.0),
        "addedInertia": scalar(dm, "addedInertia", 0.0),
        "addedCoupling": scalar(dm, "addedCoupling", 0.0),
    }


def check_arm(work, label, txt, stress=False):
    p = parse_case(txt)
    proc = run(txt, label)
    check(label + " runs", proc.returncode == 0, proc.stderr[-300:])
    if proc.returncode != 0:
        return None
    recs = parse_dynmesh(proc.stdout)
    check(label + " record count", len(recs) == p["steps"] + 1)
    if stress:
        # closed box V=0.01, gravity (-9.81 0 0): F_x=98.1, M_z=-4.905;
        # the stress load replaces bodyForce/drag, keeping rotDrag/rotStiffness
        F = -1000.0 * (-9.81) * 0.01
        M = -0.05 * F
        p = dict(p)
        p["drag"] = 0.0
    else:
        F = p["bodyForce"][0]
        M = 0.0
    q1 = integrate(p, F, M, 1)
    for key, idx in (("x", 0), ("v", 1), ("theta", 2), ("omega", 3)):
        close(recs[-1][key], q1[idx], 1e-10, 1e-11)
    q20 = integrate(p, F, M, 20)
    for key, idx in (("x", 0), ("v", 1), ("theta", 2), ("omega", 3)):
        close(recs[-1][key], q20[idx], 1e-5, 1e-7)
    check(label + " scalar preserved",
          all(r["scalarMean"] == 7.0 for r in recs))
    check(label + " GCL tight",
          max(abs(r["massBalance"]) for r in recs) < 1e-12)
    return {"p": p, "out": proc.stdout, "recs": recs, "final": recs[-1]}


base_txt = open(sys.argv[2]).read() if len(sys.argv) == 3 else None
if len(sys.argv) != 3:
    raise SystemExit(__doc__)
with tempfile.TemporaryDirectory(prefix="cf_cpl_parent_") as work:
    base = check_arm(work, "base", base_txt)
    if not base:
        raise SystemExit("base failed")
    p = base["p"]
    check("base coupling nonzero", p["addedCoupling"] != 0.0)
    check("base log has addedCoupling",
          "dynamicMesh: addedMass " in base["out"]
          and " addedCoupling " in base["out"])
    print("base final: x=%.12g v=%.12g theta=%.12g omega=%.12g"
          % (base["final"]["x"], base["final"]["v"],
             base["final"]["theta"], base["final"]["omega"]))

    # explicit zero == absent, and equals the 5.583 diagonal result
    zero_txt = set_scalar(base_txt, "addedCoupling", 0.0)
    absent_txt = strip_scalar_line(zero_txt, "addedCoupling")
    pz = run(zero_txt, "zero")
    pa = run(absent_txt, "absent")
    check("zero twin runs", pz.returncode == 0)
    check("absent twin runs", pa.returncode == 0)
    check("zero == absent stdout", pz.stdout == pa.stdout)
    check("zero twin log has no addedCoupling",
          "dynamicMesh: addedMass " in pz.stdout
          and "addedCoupling" not in pz.stdout)
    rz = parse_dynmesh(pz.stdout)[-1]
    close(rz["x"], 4.26122638851, 1e-9)
    close(rz["v"], 3.93469340287, 1e-9)
    close(rz["theta"], -0.0609403288686, 1e-7)
    close(rz["omega"], 0.136851424964, 1e-7)
    check("base coupling changes trajectory",
          abs(base["final"]["x"] - rz["x"]) > 1e-3
          and abs(base["final"]["omega"] - rz["omega"]) > 1e-3)

    # negative coupling replay
    neg_txt = set_scalar(base_txt, "addedCoupling", -0.8)
    neg = check_arm(work, "negative_c", neg_txt)
    if neg:
        check("coupling sign changes result",
              abs(neg["final"]["x"] - base["final"]["x"]) > 1e-4
              and abs(neg["final"]["omega"] - base["final"]["omega"]) > 1e-4)

    # near-limit positive c=1.9 (det = 4*1 - 3.61 = 0.39)
    near_txt = set_scalar(base_txt, "addedCoupling", 1.9)
    near = check_arm(work, "near_limit", near_txt)
    if near:
        check("near-definite coupling runs", near["p"]["addedCoupling"] == 1.9)
        check("near-definite result differs",
              abs(near["final"]["x"] - base["final"]["x"]) > 1e-4)

    # fluidStress gravity-x arm with coupling
    stress_txt = base_txt + ('\nfluidStress\n{\n    density 1000;\n'
                             '    viscosity 1.0;\n'
                             '    gravity (-9.81 0 0);\n'
                             '    pressureRef 0;\n}\n')
    ss = check_arm(work, "stress", stress_txt, stress=True)
    if ss:
        check("stress coupling changes x",
              abs(ss["final"]["x"] - 49.05) > 1e-3,
              "x=%.12g" % ss["final"]["x"])
        check("stress coupling changes theta",
              abs(ss["final"]["theta"] - (-2.03447111162)) > 1e-3)
    # stress zero-coupling twin returns the 5.583 stress result
    sz_txt = strip_scalar_line(stress_txt, "addedCoupling")
    sz = run(sz_txt, "stress_zero")
    check("stress zero twin runs", sz.returncode == 0)
    if sz.returncode == 0:
        rsz = parse_dynmesh(sz.stdout)[-1]
        close(rsz["x"], 49.05, 1e-8)
        close(rsz["v"], 49.05, 1e-8)
        close(rsz["theta"], -2.03447111162, 1e-7)

    # refusals: det <= 0 at c = 2.0 and c = 2.5
    for cval in (2.0, 2.5):
        pr = run(set_scalar(base_txt, "addedCoupling", cval), "rej_%g" % cval)
        check("non-positive-definite c=%g refused" % cval,
              pr.returncode != 0
              and "effective mass matrix positive definite" in pr.stderr,
              pr.stderr[-200:])

if fails:
    print("%d/%d checks failed" % (len(fails), count))
    for f in fails:
        print("  FAIL:", f)
    raise SystemExit(1)
print("OK: %d checks passed" % count)
