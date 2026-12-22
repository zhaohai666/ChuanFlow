#!/usr/bin/env python3
"""Verify 5.583 DOFADDED: constant diagonal added mass / added inertia on the
rigid 6DOF body (declarative and fluid-stress paths).

usage: check_dynamic_mesh_added_mass.py <chflow-3d-dynamic-mesh> <case.dict>

Pure stdlib.  Replays the RK4 body update with m_eff=m+addedMass and
I_eff=I+addedInertia and compares against the closed-form translational
(F/k(1-exp), damped oscillator) and fluid-stress analytic solutions.  Twins
cover explicit zero vs absent keys (byte-identical), larger added mass /
inertia slowing the response, the fluidStress arm with gravity along x
(drives both F_x and M_z), scalar invariance/GCL non-regression, log line only
when nonzero, and two loud refusals for negative added mass/inertia.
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
    with tempfile.TemporaryDirectory(prefix="cf_added_") as td:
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


def rk4_step(x, v, th, om, m, k, F, I, c, K, dt):
    def deriv(q):
        return (q[1], (F - k * q[1]) / m,
                q[3], (-c * q[3] - K * q[2]) / I)
    q = (x, v, th, om)
    k1 = deriv(q)
    q2 = tuple(q[i] + 0.5 * dt * k1[i] for i in range(4))
    k2 = deriv(q2)
    q3 = tuple(q[i] + 0.5 * dt * k2[i] for i in range(4))
    k3 = deriv(q3)
    q4 = tuple(q[i] + dt * k3[i] for i in range(4))
    k4 = deriv(q4)
    return tuple(q[i] + dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
                 for i in range(4))


def body_exact(t, m, k, F, I, c, K, theta0, omega0):
    if k > 0:
        tau = m / k
        vt = F / k
        decay = math.exp(-t / tau)
        v = vt * (1.0 - decay)
        x = vt * (t - tau * (1.0 - decay))
    else:
        v = F * t / m
        x = F * t * t / (2.0 * m)
    alpha = c / (2.0 * I)
    disc = K / I - alpha * alpha
    if K > 0 and disc > 0:
        wd = math.sqrt(disc)
        A = theta0
        B = (omega0 + alpha * theta0) / wd
        env = math.exp(-alpha * t)
        th = env * (A * math.cos(wd * t) + B * math.sin(wd * t))
        om = env * (omega0 * math.cos(wd * t)
                    - (alpha * B + A * wd) * math.sin(wd * t))
    elif K > 0 and disc == 0:
        w = alpha
        A = theta0
        B = omega0 + w * theta0
        env = math.exp(-w * t)
        th = env * (A + B * t)
        om = env * (B - w * (A + B * t))
    elif K > 0:
        r = math.sqrt(-disc)
        l1, l2 = -alpha + r, -alpha - r
        B = (omega0 - l1 * theta0) / (l2 - l1)
        A = theta0 - B
        th = A * math.exp(l1 * t) + B * math.exp(l2 * t)
        om = A * l1 * math.exp(l1 * t) + B * l2 * math.exp(l2 * t)
    elif c > 0:
        om = omega0 * math.exp(-c * t / I)
        th = theta0 + omega0 * I / c * (1.0 - math.exp(-c * t / I))
    else:
        om = omega0
        th = theta0 + omega0 * t
    return x, v, th, om


def parse_case(txt):
    dm = block(txt, "dynamicMesh")
    p = {
        "mass": scalar(dm, "mass"),
        "drag": scalar(dm, "drag"),
        "inertia": scalar(dm, "inertia"),
        "rotDrag": scalar(dm, "rotDrag"),
        "rotStiffness": scalar(dm, "rotStiffness"),
        "theta0": scalar(dm, "theta0"),
        "omega0": scalar(dm, "omega0"),
        "initialValue": scalar(dm, "initialValue"),
        "dt": scalar(dm, "dt"),
        "steps": int(scalar(dm, "steps")),
        "reportEvery": int(scalar(dm, "reportEvery", 1)),
        "bodyForce": vectors(dm, "bodyForce"),
        "addedMass": scalar(dm, "addedMass", 0.0),
        "addedInertia": scalar(dm, "addedInertia", 0.0),
    }
    return p


if len(sys.argv) != 3:
    raise SystemExit(__doc__)
BINARY, CASE = sys.argv[1], sys.argv[2]
base_txt = open(CASE).read()
p = parse_case(base_txt)
mEff = p["mass"] + p["addedMass"]
iEff = p["inertia"] + p["addedInertia"]
check("base has positive added mass", p["addedMass"] > 0)
check("base has positive added inertia", p["addedInertia"] > 0)

# ---- base arm: replay RK4 and compare analytic plus app output ----
proc = run(base_txt, "base")
check("base runs", proc.returncode == 0, proc.stderr[-300:])
recs = parse_dynmesh(proc.stdout)
check("base record count", len(recs) == p["steps"] + 1,
      "got %d" % len(recs))
check("base log line", ("dynamicMesh: addedMass " in proc.stdout
                        and "addedInertia " in proc.stdout))
F = p["bodyForce"][0]
q = (0.0, 0.0, p["theta0"], p["omega0"])
for step in range(1, p["steps"] + 1):
    q = rk4_step(q[0], q[1], q[2], q[3], mEff, p["drag"], F,
                 iEff, p["rotDrag"], p["rotStiffness"], p["dt"])
    if step in (1, p["steps"] // 2, p["steps"]):
        r = recs[step]
        close(r["x"], q[0], 1e-11, 1e-12)
        close(r["v"], q[1], 1e-11, 1e-12)
        close(r["theta"], q[2], 1e-11, 1e-12)
        close(r["omega"], q[3], 1e-11, 1e-12)
last = recs[-1]
tEnd = p["steps"] * p["dt"]
xa, va, tha, oma = body_exact(tEnd, mEff, p["drag"], F, iEff,
                              p["rotDrag"], p["rotStiffness"],
                              p["theta0"], p["omega0"])
close(last["x"], xa, 2e-6)
close(last["v"], va, 2e-6)
close(last["theta"], tha, 2e-5)
close(last["omega"], oma, 2e-5)
check("scalar uniform preserved", all(r["scalarMean"] == 7.0 for r in recs))
check("GCL mass balance tight",
      max(abs(r["massBalance"]) for r in recs) < 1e-12)

# ---- explicit zero twin == absent keys (byte-identical stdout) ----
zero_txt = set_scalar(base_txt, "addedMass", 0.0)
zero_txt = set_scalar(zero_txt, "addedInertia", 0.0)
absent_txt = strip_scalar_line(strip_scalar_line(zero_txt, "addedMass"),
                               "addedInertia")
pz = run(zero_txt, "zero")
pa = run(absent_txt, "absent")
check("zero added twin runs", pz.returncode == 0)
check("absent added twin runs", pa.returncode == 0)
check("zero == absent stdout byte-identical", pz.stdout == pa.stdout)
check("zero twin omits addedMass log",
      "dynamicMesh: addedMass" not in pz.stdout)
rz = parse_dynmesh(pz.stdout)
# default m=2 -> faster than base mEff=4 at t=2, still below terminal 10
check("zero added accelerates faster than base",
      rz[-1]["v"] > last["v"] and rz[-1]["x"] > last["x"])

# ---- larger added mass/inertia slows the response ----
big_txt = set_scalar(set_scalar(base_txt, "addedMass", 4.0),
                     "addedInertia", 1.0)
pb = run(big_txt, "big")
check("big added twin runs", pb.returncode == 0)
rb = parse_dynmesh(pb.stdout)
check("larger addedMass slows translation",
      rb[-1]["v"] < last["v"] and rb[-1]["x"] < last["x"])
check("larger addedInertia changes rotation",
      abs(rb[-1]["omega"] - last["omega"]) > 1e-4)
qb = (0.0, 0.0, p["theta0"], p["omega0"])
for step in range(p["steps"]):
    qb = rk4_step(qb[0], qb[1], qb[2], qb[3], p["mass"] + 4.0, p["drag"], F,
                  p["inertia"] + 1.0, p["rotDrag"], p["rotStiffness"], p["dt"])
close(rb[-1]["x"], qb[0], 1e-11, 1e-12)
close(rb[-1]["omega"], qb[3], 1e-11, 1e-12)

# ---- fluidStress arm: gravity along x gives both F_x and M_z ----
stress_txt = base_txt + ('\nfluidStress\n{\n    density 1000;\n'
                         '    viscosity 1.0;\n'
                         '    gravity (-9.81 0 0);\n'
                         '    pressureRef 0;\n}\n')
ps = run(stress_txt, "stress")
check("stress added arm runs", ps.returncode == 0, ps.stderr[-300:])
rs = parse_dynmesh(ps.stdout)
# closed box V=1*0.1*0.1=0.01; F_x=-rho*g_x*V=98.1; center (0.5,0.05,*),
# M_z=-r_y*F_x=-4.905
Fx = -1000.0 * (-9.81) * 0.01
Mz = -0.05 * Fx
skeys = ("t", "fpx", "fpy", "fpz", "fvx", "fvy", "fvz", "mx", "my", "mz", "vol")
spat = re.compile(r"STRESS\s+" + r"\s+".join("(" + NUM + ")" for _ in skeys))
srecs = []
for line in ps.stdout.splitlines():
    m = spat.search(line)
    if m:
        srecs.append({k: float(m.group(i + 1)) for i, k in enumerate(skeys)})
check("stress rows present", len(srecs) == p["steps"] + 1,
      "got %d" % len(srecs))
if srecs:
    s0 = srecs[0]
    close(s0["fpx"], Fx, 1e-10)
    close(s0["fpy"], 0.0, 0, 1e-9)
    close(s0["fpz"], 0.0, 0, 1e-9)
    close(s0["mz"], Mz, 1e-10)
    close(s0["vol"], 0.01, 1e-12)
thetaEq = Mz / p["rotStiffness"]
qs = (0.0, 0.0, p["theta0"], p["omega0"])
for step in range(p["steps"]):
    # advanceBodyStress: mEff v'=Fx, Ieff theta''=(Mz - c omega - K theta)
    # use the same RK4 with shifted equilibrium
    def deriv(q):
        return (q[1], Fx / mEff, q[3],
                (Mz - p["rotDrag"] * q[3] - p["rotStiffness"] * q[2]) / iEff)
    k1 = deriv(qs)
    q2 = tuple(qs[i] + 0.5 * p["dt"] * k1[i] for i in range(4))
    k2 = deriv(q2)
    q3 = tuple(qs[i] + 0.5 * p["dt"] * k2[i] for i in range(4))
    k3 = deriv(q3)
    q4 = tuple(qs[i] + p["dt"] * k3[i] for i in range(4))
    k4 = deriv(q4)
    qs = tuple(qs[i] + p["dt"] / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
               for i in range(4))
close(rs[-1]["x"], qs[0], 1e-11, 1e-12)
close(rs[-1]["v"], qs[1], 1e-11, 1e-12)
close(rs[-1]["theta"], qs[2], 1e-11, 1e-12)
close(rs[-1]["omega"], qs[3], 1e-11, 1e-12)
# analytic stress translation (drag and bodyForce replaced by stress load):
close(rs[-1]["x"], Fx * tEnd * tEnd / (2.0 * mEff), 1e-8)
close(rs[-1]["v"], Fx * tEnd / mEff, 1e-8)
xa2, _, tha2, oma2 = body_exact(tEnd, mEff, 0.0, 0.0, iEff,
                                p["rotDrag"], p["rotStiffness"],
                                p["theta0"] - thetaEq, p["omega0"])
close(rs[-1]["theta"], tha2 + thetaEq, 2e-5)
close(rs[-1]["omega"], oma2, 2e-5)
# stress twin without added mass/inertia must respond faster/stronger
ps0 = run(strip_scalar_line(strip_scalar_line(stress_txt, "addedMass"),
                            "addedInertia"), "stress0")
check("stress zero twin runs", ps0.returncode == 0)
rs0 = parse_dynmesh(ps0.stdout)
check("stress addedMass slows x", rs[-1]["x"] < rs0[-1]["x"])
check("stress addedInertia slows rotation",
      abs(rs[-1]["theta"]) < abs(rs0[-1]["theta"]))

# ---- refusals ----
p1 = run(set_scalar(base_txt, "addedMass", -1.0), "rej_mass")
check("negative addedMass refused",
      p1.returncode != 0
      and "addedMass must be finite and non-negative" in p1.stderr)
p2 = run(set_scalar(base_txt, "addedInertia", -0.5), "rej_inertia")
check("negative addedInertia refused",
      p2.returncode != 0
      and "addedInertia must be finite and non-negative" in p2.stderr)

if fails:
    print("%d/%d checks failed" % (len(fails), count))
    for f in fails:
        print("  FAIL:", f)
    raise SystemExit(1)
print("OK: %d checks passed" % count)
