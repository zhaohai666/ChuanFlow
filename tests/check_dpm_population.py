#!/usr/bin/env python3
"""5.595 (DPMPOP): 0D DPM droplet coalescence population balance (constant kernel).

Independent analytic Smoluchowski reference n_k = N0 tau^k/(1+tau)^(k+2),
number N0/(1+tau), mean mass 1+tau; kernel/time scaling, dt convergence,
and loud refusals.
"""
import os, re, shutil, subprocess, sys, tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
P1 = re.compile(r"dpmPop: numberDensity (" + NUM + r") kernel (" + NUM + r") tEnd (" + NUM + r") tau (" + NUM + r") classes (\d+)")
P2 = re.compile(r"dpmPop: numberFinal (" + NUM + r") numberExact (" + NUM + r") massFinal (" + NUM + r") meanMass (" + NUM + r") meanMassExact (" + NUM + r")")
P3 = re.compile(r"dpmPop: maxRelError (" + NUM + r") tailClass (" + NUM + r") negativeClamp (\w+)")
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
    return dict(n0=float(a.group(1)), K=float(a.group(2)), tEnd=float(a.group(3)),
                tau=float(a.group(4)), classes=int(a.group(5)),
                N=float(b.group(1)), Nex=float(b.group(2)), mass=float(b.group(3)),
                mean=float(b.group(4)), meanEx=float(b.group(5)),
                maxRel=float(c.group(1)), tail=float(c.group(2)), clamp=c.group(3))

def run(exe, txt, cwd):
    p = os.path.join(cwd, "case.dict")
    open(p, "w").write(txt + "\n")
    return subprocess.run([exe, p], cwd=cwd, capture_output=True, text=True)

def main():
    exe = os.path.abspath(sys.argv[1]); case = os.path.abspath(sys.argv[2])
    r = subprocess.run([exe, case], cwd=os.path.dirname(case), capture_output=True, text=True)
    ck(r.returncode == 0, "base rc")
    g = parse(r.stdout + r.stderr)
    ck(g["classes"] == 64, "base classes")
    ck(close(g["tau"], 2.0, 1e-12), "base tau")
    ck(close(g["tEnd"], 0.4, 1e-12), "base tEnd")
    ck(close(g["N"], g["Nex"], 2e-4), f"base number {g['N']} vs {g['Nex']}")
    ck(close(g["Nex"], 1000.0/3.0, 1e-9), "base number exact")
    ck(close(g["mean"], g["meanEx"], 2e-4), f"base mean {g['mean']}")
    ck(close(g["mass"], 1000.0, 2e-5), f"base mass {g['mass']}")
    ck(g["maxRel"] < 1e-5, f"base maxRel {g['maxRel']}")
    ck(g["clamp"] == "false", "no clamp needed")
    ck(g["tail"] < 1e-4, "tail negligible")
    tmp = tempfile.mkdtemp(prefix="dpmpop_")
    try:
        def go(n0, K, dt, steps, cls=64):
            rr = run(exe, f"population {{ numberDensity {n0}; kernel {K}; dt {dt}; steps {steps}; classes {cls}; }}", tmp)
            ck(rr.returncode == 0, f"run failed {n0},{K},{dt},{steps}: {rr.stderr}")
            return parse(rr.stdout + rr.stderr)
        # tau=1
        g1 = go(1000, 0.01, 1e-4, 2000)
        ck(close(g1["tau"], 1.0, 1e-12), "tau1")
        ck(close(g1["N"], 500.0, 2e-4), "tau1 N")
        ck(close(g1["mean"], 2.0, 2e-4), "tau1 mean")
        ck(close(g1["mass"], 1000.0, 1e-5), "tau1 mass")
        ck(g1["maxRel"] < 1e-5, "tau1 maxRel")
        # kernel x2 at same steps -> tau 2 -> same state
        gk = go(1000, 0.02, 1e-4, 2000)
        ck(close(gk["N"], g["N"], 2e-4), "kernel2x matches")
        ck(close(gk["mean"], g["mean"], 2e-4), "kernel2x mean")
        # numberDensity x2 at same steps -> tau 4
        gn = go(2000, 0.01, 1e-4, 4000)
        ck(close(gn["tau"], 4.0, 1e-12), "n0 x2 tau")
        ck(close(gn["N"], 2000.0/5.0, 2e-4), "n0 x2 N")
        ck(close(gn["mass"], 2000.0, 1e-4), "n0 x2 mass")
        ck(close(gn["mean"], 5.0, 2e-4), "n0 x2 mean")
        # dt convergence: halving dt reduces maxRelError
        gd1 = go(1000, 0.01, 2e-4, 2000)
        gd2 = go(1000, 0.01, 1e-4, 4000)
        gd3 = go(1000, 0.01, 5e-5, 8000)
        ck(gd2["maxRel"] < gd1["maxRel"], "dt halving improves")
        ck(gd3["maxRel"] <= gd2["maxRel"] * 1.01, "dt quarter not worse")
        ck(close(gd3["N"], gd2["N"], 2e-5), "dt converged N")
        # monotone decay of monomer: mass grows with tau
        ck(gn["mean"] > g["mean"] > g1["mean"], "mean mass monotone")
        # fewer classes loses some tail mass but still close
        gsmall = go(1000, 0.01, 1e-4, 4000, 16)
        ck(gsmall["mass"] < g["mass"] and gsmall["mass"] > 990.0, "truncation loses tail only")
        cases = [
            ("missing_block", "other { a 1; }", "needs a population"),
            ("missing_n0", "population { kernel 0.01; dt 1e-4; steps 1; }", "needs numberDensity"),
            ("missing_kernel", "population { numberDensity 1000; dt 1e-4; steps 1; }", "needs kernel"),
            ("missing_dt", "population { numberDensity 1000; kernel 0.01; steps 1; }", "needs dt"),
            ("missing_steps", "population { numberDensity 1000; kernel 0.01; dt 1e-4; }", "needs steps"),
            ("zero_n0", "population { numberDensity 0; kernel 0.01; dt 1e-4; steps 1; }", "numberDensity"),
            ("neg_n0", "population { numberDensity -5; kernel 0.01; dt 1e-4; steps 1; }", "numberDensity"),
            ("zero_kernel", "population { numberDensity 1000; kernel 0; dt 1e-4; steps 1; }", "kernel"),
            ("neg_kernel", "population { numberDensity 1000; kernel -1; dt 1e-4; steps 1; }", "kernel"),
            ("zero_dt", "population { numberDensity 1000; kernel 0.01; dt 0; steps 1; }", "dt"),
            ("zero_steps", "population { numberDensity 1000; kernel 0.01; dt 1e-4; steps 0; }", "steps"),
            ("frac_steps", "population { numberDensity 1000; kernel 0.01; dt 1e-4; steps 1.5; }", "steps"),
            ("few_classes", "population { numberDensity 1000; kernel 0.01; dt 1e-4; steps 1; classes 2; }", "classes"),
            ("frac_classes", "population { numberDensity 1000; kernel 0.01; dt 1e-4; steps 1; classes 8.5; }", "classes"),
            ("unknown_key", "population { numberDensity 1000; kernel 0.01; dt 1e-4; steps 1; foo 1; }", "unknown key"),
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
    print(f"dpmPopulation: {n} checks passed, {nr} loud refusals")
main()
