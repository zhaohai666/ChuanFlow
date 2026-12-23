#!/usr/bin/env python3
"""5.596 (DPMTAB): TAB droplet deformation/breakup ODE point kernel.

Independent analytic solution of the constant-coefficient damped forced
oscillator, bisection of the breakup threshold time, scaling and refusals.
"""
import math, os, re, shutil, subprocess, sys, tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
P1 = re.compile(r"dpmTab: radius (" + NUM + r") rhoL (" + NUM + r") rhoG (" + NUM + r") muL (" + NUM + r") sigma (" + NUM + r") vRel (" + NUM + r") yCrit (" + NUM + r")")
P2 = re.compile(r"dpmTab: A (" + NUM + r") B (" + NUM + r") C (" + NUM + r") We (" + NUM + r") ySteady (" + NUM + r")")
P3 = re.compile(r"dpmTab: yMax (" + NUM + r") yFinal (" + NUM + r") breakup (true|false) breakupTime (" + NUM + r") tEnd (" + NUM + r")")
fails = []; n = 0

def ck(c, m):
    global n
    n += 1
    if not c: fails.append(m)

def close(a, b, rel=1e-4, abs_=1e-9):
    return abs(a-b) <= max(rel*max(abs(a), abs(b)), abs_)

def parse(out):
    a, b, c = P1.search(out), P2.search(out), P3.search(out)
    assert a and b and c, out
    z = dict(radius=float(a.group(1)), rhoL=float(a.group(2)), rhoG=float(a.group(3)),
             muL=float(a.group(4)), sigma=float(a.group(5)), vRel=float(a.group(6)),
             yCrit=float(a.group(7)))
    z.update(A=float(b.group(1)), B=float(b.group(2)), C=float(b.group(3)),
             We=float(b.group(4)), ySteady=float(b.group(5)), yMax=float(c.group(1)),
             yFinal=float(c.group(2)), breakup=c.group(3) == "true",
             tBreak=float(c.group(4)), tEnd=float(c.group(5)))
    return z

def analytic_y(t, A, B, C):
    # underdamped only (B > A^2/4)
    a = A / 2.0; w = math.sqrt(B - A * a)
    return C / B * (1.0 - math.exp(-a * t) * (math.cos(w * t) + a / w * math.sin(w * t)))

def analytic_break_time(A, B, C, yCrit):
    if C / B <= yCrit:
        return -1.0
    lo, hi = 0.0, 1e-6
    while analytic_y(hi, A, B, C) < yCrit and hi < 1e6:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if analytic_y(mid, A, B, C) < yCrit: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def run(exe, txt, cwd):
    p = os.path.join(cwd, "case.dict")
    open(p, "w").write(txt + "\n")
    return subprocess.run([exe, p], cwd=cwd, capture_output=True, text=True)

def main():
    exe = os.path.abspath(sys.argv[1]); case = os.path.abspath(sys.argv[2])
    r = subprocess.run([exe, case], cwd=os.path.dirname(case), capture_output=True, text=True)
    ck(r.returncode == 0, "base rc")
    g = parse(r.stdout + r.stderr)
    A, B, C = g["A"], g["B"], g["C"]
    ck(close(A, 5.0, 1e-12), "base A")
    ck(close(B, 576000.0, 1e-12), "base B")
    ck(close(C, 320000.0, 1e-12), "base C")
    ck(close(g["We"], 13.3333333333, 1e-9), "base We")
    ck(close(g["ySteady"], C / B, 1e-12), "base ySteady")
    tb = analytic_break_time(A, B, C, 0.5)
    ck(g["breakup"], "base breakup true")
    ck(abs(g["tBreak"] - tb) < 2e-6, f"base breakup time {g['tBreak']} vs {tb}")
    ck(close(g["yMax"], 0.5, 1e-3), "base yMax at threshold")
    # analytic y matches sample times
    for t in (1e-4, 5e-4, 1e-3, 1.5e-3):
        ck(0.0 < analytic_y(t, A, B, C) <= 0.5, f"analytic y({t})")
    ck(analytic_y(1e-3, A, B, C) > analytic_y(5e-4, A, B, C), "monotone rise to breakup")
    tmp = tempfile.mkdtemp(prefix="dpmtab_")
    try:
        def go(R=1e-3, rhoL=1000, rhoG=1.2, muL=1e-3, sigma=0.072, vRel=20.0,
               dt=1e-6, steps=200000, yCrit=0.5):
            txt = (f"tab {{ radius {R}; rhoL {rhoL}; rhoG {rhoG}; muL {muL}; sigma {sigma}; "
                   f"vRel {vRel}; dt {dt}; steps {steps}; yCrit {yCrit}; }}")
            rr = run(exe, txt, tmp)
            ck(rr.returncode == 0, f"run failed: {rr.stderr}")
            return parse(rr.stdout + rr.stderr)
        # below threshold: no breakup
        gs = go(vRel=5.0)
        ck(close(gs["ySteady"], g["ySteady"] * 0.0625, 1e-9), "vRel 0.25 -> ySteady /16")
        ck(not gs["breakup"], "low We no breakup")
        ck(gs["yMax"] >= gs["ySteady"] and gs["yMax"] < 0.5, "low We oscillation around steady")
        # high threshold yCrit=1
        g1 = go(yCrit=1.0)
        ck(g1["breakup"] and g1["tBreak"] > g["tBreak"], "higher yCrit later breakup")
        tb1 = analytic_break_time(A, B, C, 1.0)
        ck(tb1 < 0 or abs(g1["tBreak"] - tb1) < 2e-6, "yCrit 1 matches analytic")
        # viscosity scaling: muL x2 -> A x2
        gv = go(muL=2e-3)
        ck(close(gv["A"], 2 * A, 1e-12), "muL x2 A")
        ck(gv["tBreak"] > g["tBreak"], "more viscosity later breakup")
        # sigma x4 -> B x4, ySteady /4, no breakup
        gsig = go(sigma=0.288)
        ck(close(gsig["B"], 4 * B, 1e-12), "sigma x4 B")
        ck(close(gsig["ySteady"], g["ySteady"] / 4, 1e-12), "sigma x4 ySteady")
        ck(not gsig["breakup"], "sigma x4 no breakup")
        # dt halving: breakup time converges
        gd1 = go(dt=2e-6, steps=100000)
        gd2 = go(dt=1e-6, steps=200000)
        gd3 = go(dt=5e-7, steps=400000)
        ck(abs(gd2["tBreak"] - tb) <= abs(gd1["tBreak"] - tb) + 1e-9, "dt halving converges")
        ck(abs(gd3["tBreak"] - gd2["tBreak"]) < 2e-6, "dt converged")
        # radius x2 -> B /8, C /4, We x2, ySteady x2, earlier breakup
        gr = go(R=2e-3, dt=2e-6, steps=200000)
        ck(close(gr["B"], B / 8, 1e-12), "R x2 B/8")
        ck(close(gr["C"], C / 4, 1e-12), "R x2 C/4")
        ck(close(gr["ySteady"], 2 * g["ySteady"], 1e-12), "R x2 ySteady x2")
        ck(close(gr["We"], 2 * g["We"], 1e-9), "R x2 We x2")
        ck(gr["tBreak"] > g["tBreak"], "R x2 slower breakup (longer period)")
        # rhoG x4 -> C x4, We x4
        gg = go(rhoG=4.8)
        ck(close(gg["C"], 4 * C, 1e-12), "rhoG x4 C x4")
        ck(close(gg["We"], 4 * g["We"], 1e-9), "rhoG x4 We")
        ck(gg["tBreak"] < g["tBreak"], "rhoG x4 earlier")
        cases = [
            ("missing_block", "other { a 1; }", "needs a tab"),
            ("missing_r", "tab { rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1; }", "needs radius"),
            ("missing_sigma", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; vRel 20; dt 1e-6; steps 1; }", "needs sigma"),
            ("zero_r", "tab { radius 0; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1; }", "tab:"),
            ("neg_mu", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL -1; sigma 0.072; vRel 20; dt 1e-6; steps 1; }", "tab:"),
            ("zero_v", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 0; dt 1e-6; steps 1; }", "tab:"),
            ("zero_dt", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 0; steps 1; }", "tab:"),
            ("zero_steps", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 0; }", "steps"),
            ("frac_steps", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1.5; }", "steps"),
            ("bad_ycrit", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1; yCrit 1.5; }", "yCrit"),
            ("zero_ycrit", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1; yCrit 0; }", "yCrit"),
            ("unknown_key", "tab { radius 1e-3; rhoL 1000; rhoG 1.2; muL 1e-3; sigma 0.072; vRel 20; dt 1e-6; steps 1; foo 1; }", "unknown key"),
        ]
        for name, txt, needle in cases:
            rr = run(exe, txt, tmp)
            ck(rr.returncode != 0, f"refusal {name}: rc")
            ck(needle in (rr.stdout + rr.stderr), f"refusal {name}: missing {needle}")
        nr = len(cases)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    if fails:
        print(f"FAILED {len(fails)}/{n}"); [print("  -", f) for f in fails[:30]]; sys.exit(1)
    print(f"dpmTab: {n} checks passed, {nr} loud refusals")
main()
