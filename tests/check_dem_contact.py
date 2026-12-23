#!/usr/bin/env python3
"""5.594 (DEMCONTACT): two-sphere Kelvin-Voigt DEM normal contact.

Independent closed-form damped harmonic oscillator reference for max overlap,
contact time, restitution and energy ratio; elastic limit, damping/stiffness
scaling, dt convergence, and loud refusals.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
PI = math.pi
fails = []
ncheck = 0


def check(cond, msg):
    global ncheck
    ncheck += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel=1e-4, abs_=1e-9):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


P1 = re.compile(
    r"dem: radius (" + NUM + r") density (" + NUM + r") mass (" + NUM + r")"
    r" reducedMass (" + NUM + r") stiffness (" + NUM + r") gamma (" + NUM + r")"
    r" zeta (" + NUM + r") omega0 (" + NUM + r") omegaD (" + NUM + r")")
P2 = re.compile(
    r"dem: maxOverlap (" + NUM + r") contactTime (" + NUM + r") v1Post (" + NUM +
    r") v2Post (" + NUM + r") restitution (" + NUM + r") momentumFinal (" + NUM +
    r") energyRatio (" + NUM + r") stepsDone (\d+)")


def parse(out):
    m1 = P1.search(out)
    m2 = P2.search(out)
    assert m1 and m2, out
    return dict(radius=float(m1.group(1)), density=float(m1.group(2)),
                mass=float(m1.group(3)), reducedMass=float(m1.group(4)),
                stiffness=float(m1.group(5)), gamma=float(m1.group(6)),
                zeta=float(m1.group(7)), omega0=float(m1.group(8)),
                omegaD=float(m1.group(9)), maxOverlap=float(m2.group(1)),
                contactTime=float(m2.group(2)), v1Post=float(m2.group(3)),
                v2Post=float(m2.group(4)), restitution=float(m2.group(5)),
                momentumFinal=float(m2.group(6)), energyRatio=float(m2.group(7)),
                stepsDone=int(m2.group(8)))


def analytic(R, rho, k, e, v0):
    mass = 4.0 / 3.0 * PI * R ** 3 * rho
    mstar = 0.5 * mass
    zeta = -math.log(e) / math.sqrt(PI * PI + math.log(e) ** 2)
    w0 = math.sqrt(k / mstar)
    wd = w0 * math.sqrt(1.0 - zeta * zeta)
    gamma = 2.0 * zeta * math.sqrt(k * mstar)
    a = zeta * w0
    tp = math.atan2(wd, a) / wd
    overlap = (2.0 * v0 / wd) * math.exp(-a * tp) * math.sin(wd * tp)
    return dict(mass=mass, mstar=mstar, zeta=zeta, w0=w0, wd=wd, gamma=gamma,
                maxOverlap=overlap, contactTime=PI / wd, restitution=e,
                energyRatio=e * e, v1=-e * v0, v2=e * v0)


def run(exe, text, cwd):
    path = os.path.join(cwd, "case.dict")
    with open(path, "w") as f:
        f.write(text + "\n")
    return subprocess.run([exe, path], cwd=cwd, capture_output=True, text=True)


def main():
    exe = os.path.abspath(sys.argv[1])
    case = os.path.abspath(sys.argv[2])
    r = subprocess.run([exe, case], cwd=os.path.dirname(case), capture_output=True, text=True)
    check(r.returncode == 0, f"base failed: {r.stderr}")
    g = parse(r.stdout + r.stderr)
    ref = analytic(0.01, 2500, 1e4, 0.6, 1.0)
    check(close(g["mass"], ref["mass"], 1e-9), "base mass")
    check(close(g["reducedMass"], ref["mstar"], 1e-9), "base reduced mass")
    check(close(g["zeta"], ref["zeta"], 1e-9), "base zeta")
    check(close(g["gamma"], ref["gamma"], 1e-9), "base gamma")
    check(close(g["omega0"], ref["w0"], 1e-9) and close(g["omegaD"], ref["wd"], 1e-9), "base omega")
    check(close(g["maxOverlap"], ref["maxOverlap"], 2e-3), f"base overlap {g['maxOverlap']} vs {ref['maxOverlap']}")
    check(close(g["contactTime"], ref["contactTime"], 3e-3), f"base tc {g['contactTime']} vs {ref['contactTime']}")
    check(close(g["restitution"], 0.6, 3e-3), f"base restitution {g['restitution']}")
    check(close(g["v1Post"], -0.6, 3e-3) and close(g["v2Post"], 0.6, 3e-3), "base post velocities")
    check(abs(g["momentumFinal"]) < 1e-12, "base momentum zero")
    check(close(g["energyRatio"], 0.36, 3e-3), f"base energy ratio {g['energyRatio']}")
    check(close(g["maxOverlap"], 0.0011509459452, 1e-3), "base overlap pinned")
    check(g["stepsDone"] == 8000, "base stepsDone")

    tmp = tempfile.mkdtemp(prefix="dem_")
    try:
        base = 'radius 0.01; density 2500; stiffness 1e4; v0 1.0; dt 1e-6; steps 9000; gap 0.5;'
        # elastic limit
        rr = run(exe, "dem { " + base + " restitution 1.0; }", tmp)
        check(rr.returncode == 0, "elastic ran")
        ge = parse(rr.stdout + rr.stderr)
        re = analytic(0.01, 2500, 1e4, 1.0, 1.0)
        check(close(ge["restitution"], 1.0, 2e-4), f"elastic restitution {ge['restitution']}")
        check(close(ge["energyRatio"], 1.0, 2e-3), f"elastic energy {ge['energyRatio']}")
        check(close(ge["maxOverlap"], re["maxOverlap"], 1e-3), "elastic overlap")
        check(close(ge["contactTime"], re["contactTime"], 2e-3), "elastic tc")
        check(ge["zeta"] == 0.0 and ge["gamma"] == 0.0, "elastic zero damping")

        # stronger damping
        rr = run(exe, "dem { " + base + " restitution 0.2; }", tmp)
        gd = parse(rr.stdout + rr.stderr)
        rd = analytic(0.01, 2500, 1e4, 0.2, 1.0)
        check(close(gd["restitution"], 0.2, 1e-2), f"e=0.2 restitution {gd['restitution']}")
        check(close(gd["maxOverlap"], rd["maxOverlap"], 5e-3), f"e=0.2 overlap {gd['maxOverlap']} vs {rd['maxOverlap']}")
        check(gd["maxOverlap"] < g["maxOverlap"], "more damping less overlap")
        check(close(gd["energyRatio"], 0.04, 2e-3), "e=0.2 energy")

        # stiffness scaling: x4 stiffness -> w0 x2, overlap and tc halve
        rr = run(exe, "dem { radius 0.01; density 2500; stiffness 4e4; v0 1.0; dt 5e-7; steps 9000; gap 0.5; restitution 0.6; }", tmp)
        gk = parse(rr.stdout + rr.stderr)
        check(close(gk["omega0"] / g["omega0"], 2.0, 1e-9), "stiffness omega0 x2")
        check(close(gk["maxOverlap"] / g["maxOverlap"], 0.5, 3e-3), "stiffness overlap halves")
        check(close(gk["contactTime"] / g["contactTime"], 0.5, 3e-3), "stiffness tc halves")
        check(close(gk["restitution"], 0.6, 3e-3), "stiffness keeps restitution")

        # mass scaling: density x8 -> w0 / sqrt8, overlap x sqrt8
        rr = run(exe, "dem { radius 0.01; density 20000; stiffness 1e4; v0 1.0; dt 2e-6; steps 8000; gap 0.5; restitution 0.6; }", tmp)
        gm = parse(rr.stdout + rr.stderr)
        check(close(gm["omega0"] / g["omega0"], 1.0 / math.sqrt(8), 1e-9), "density omega0")
        check(close(gm["maxOverlap"] / g["maxOverlap"], math.sqrt(8), 3e-3), "density overlap sqrt8")
        check(close(gm["restitution"], 0.6, 3e-3), "density keeps restitution")

        # dt halving: results converge
        def at_dt(dt, n):
            rr = run(exe, f"dem {{ radius 0.01; density 2500; stiffness 1e4; v0 1.0; dt {dt}; steps {n}; gap 0.5; restitution 0.6; }}", tmp)
            return parse(rr.stdout + rr.stderr)
        g1 = at_dt(2e-6, 4000)
        g2 = at_dt(1e-6, 8000)
        g3 = at_dt(5e-7, 16000)
        check(abs(g2["restitution"] - 0.6) < abs(g1["restitution"] - 0.6), "dt halving improves restitution")
        check(abs(g3["restitution"] - 0.6) < abs(g2["restitution"] - 0.6), "dt quarter improves restitution")
        check(close(g3["maxOverlap"], g2["maxOverlap"], 1e-3), "dt converged overlap")

        # gap 0: starts just touching, same post-collision restitution
        rr = run(exe, "dem { radius 0.01; density 2500; stiffness 1e4; v0 1.0; dt 1e-6; steps 6000; gap 0; restitution 0.6; }", tmp)
        gg = parse(rr.stdout + rr.stderr)
        check(close(gg["restitution"], 0.6, 3e-3), "gap0 restitution")
        check(close(gg["maxOverlap"], g["maxOverlap"], 2e-3), "gap0 overlap")
        check(close(gg["contactTime"], g["contactTime"], 2e-3), "gap0 contact time")

        cases = [
            ("missing_block", "other { a 1; }", "needs a dem"),
            ("missing_radius", "dem { density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; }", "needs radius"),
            ("missing_stiffness", "dem { radius 0.01; density 2500; restitution 0.6; v0 1; dt 1e-6; }", "needs stiffness"),
            ("zero_radius", "dem { radius 0; density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; }", "radius"),
            ("zero_density", "dem { radius 0.01; density 0; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; }", "density"),
            ("neg_stiffness", "dem { radius 0.01; density 2500; stiffness -1; restitution 0.6; v0 1; dt 1e-6; }", "stiffness"),
            ("bad_rest", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 1.5; v0 1; dt 1e-6; }", "restitution"),
            ("zero_rest", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0; v0 1; dt 1e-6; }", "restitution"),
            ("zero_v0", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0.6; v0 0; dt 1e-6; }", "v0"),
            ("zero_dt", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 0; }", "dt"),
            ("zero_steps", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; steps 0; }", "steps"),
            ("neg_gap", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; gap -1; }", "gap"),
            ("unknown_key", "dem { radius 0.01; density 2500; stiffness 1e4; restitution 0.6; v0 1; dt 1e-6; foo 1; }", "unknown key"),
        ]
        for name, text, needle in cases:
            rr = run(exe, text, tmp)
            check(rr.returncode != 0, f"refusal {name}: expected nonzero")
            check(needle in (rr.stdout + rr.stderr), f"refusal {name}: missing '{needle}'")
        n_reject = len(cases)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    if fails:
        print(f"FAILED {len(fails)}/{ncheck} checks")
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print(f"demContact: {ncheck} checks passed, {n_reject} loud refusals")


if __name__ == "__main__":
    main()
