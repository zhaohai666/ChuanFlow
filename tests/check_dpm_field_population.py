#!/usr/bin/env python3
"""5.654 (P1-11): field-level DPM breakup / coalescence / DEM contact and the
QMOM-compatible PBM moment report. usage: check_dpm_field_population.py <dpm>"""
import os, re, shutil, subprocess, sys, tempfile
BIN = os.path.abspath(sys.argv[1])
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def base(pop, streams):
    return f"""block {{
 min (0 0 0); max (1 0.2 0.1); cells (10 4 1);
 xmin {{ name inlet; type inlet; }} xmax {{ name outlet; type outlet; }}
 ymin {{ name bottom; type wall; }} ymax {{ name top; type wall; }}
 zmin {{ name front; type symmetry; }} zmax {{ name back; type symmetry; }}
}}
nu 1e-5;
patches {{
 inlet {{ U (0.1 0 0); UType fixedValue; pType zeroGradient; }}
 outlet {{ UType zeroGradient; p 0; pType fixedValue; }}
 bottom {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
 top {{ U (0 0 0); UType fixedValue; pType zeroGradient; }}
}}
initial {{ U (0.1 0 0); }}
schemes {{ ddt steady; div upwind; laplacian corrected; grad corrected; }}
simple {{ maxIterations 1; continuityTol 1e9; pcorrTol 1e9; momentumTol 1e9; relaxU 0.5; relaxP 0.1; pRelaxStart 0.05; }}
dpm {{
 dt 1e-5; maxSteps 1; carrierRho 1000; gravity (0 0 0); drag schillerNaumann;
 reportEvery 1; traceId 0; traceSteps 0;
 population {{ {pop} }}
 {streams}
}}
"""

def run(text):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict"); open(p, "w").write(text)
        r = subprocess.run([BIN, p], capture_output=True, text=True, cwd=d, timeout=90)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

def popvals(out):
    m = re.search(r"dpm population: breakup ([0-9]+) coalescence ([0-9]+) demContacts ([0-9]+) demMaxOverlap (" + F + ") pbmQuadrature ([0-9])", out)
    pm = re.search(r"dpm pbm moments: M0 (" + F + ") M1 (" + F + ") M2 (" + F + ") M3 (" + F + ") nodes (" + F + ") (" + F + ") weights (" + F + ") (" + F + ")", out)
    return m, pm

s_break = """stream0 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 1e-3; density 2500; count 1; }
stream1 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 2e-3; density 2500; count 1; }"""
rc, out = run(base("breakupWe 0.001; surfaceTension 0.07; coalescenceKernel 0; demStiffness 0;", s_break))
m, pm = popvals(out)
check("breakup run succeeds", rc in (0, 1) and m is not None, f"rc={rc}")
if m:
    check("two TAB-Weber breakup events", int(m.group(1)) == 2, f"breakup={m.group(1)}")
    check("no coalescence/DEM when disabled", int(m.group(2)) == 0 and int(m.group(3)) == 0)
    check("PBM quadrature available", int(m.group(5)) == 1, f"quad={m.group(5)}")
if pm:
    vals = [float(pm.group(i)) for i in range(1, 5)]
    check("PBM moments monotone and positive", all(v > 0 for v in vals)
          and vals[0] > vals[1] > vals[2] > vals[3], str(vals))
    check("PBM nodes/weights finite positive", all(float(pm.group(i)) > 0 for i in range(5, 9)))
else:
    check("PBM moment line present", False)

s_coal = """stream0 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 1e-3; density 2500; count 1; }
stream1 { point (0.05 0.1 0.05); velocity (0 0 0); diameter 1e-3; density 2500; count 1; }"""
rc, out = run(base("breakupWe 100; surfaceTension 0.07; coalescenceKernel 1; demStiffness 0;", s_coal))
m, _ = popvals(out)
check("coalescence run succeeds", rc in (0, 1) and m is not None, f"rc={rc}")
if m:
    check("one coalescence event", int(m.group(2)) == 1, f"coal={m.group(2)}")
    check("summary keeps one coalesced daughter", "dpm summary: particles 2" in out)

s_dem = """stream0 { point (0.05 0.1 0.05); velocity (0.01 0 0); diameter 1e-3; density 2500; count 1; }
stream1 { point (0.0504 0.1 0.05); velocity (-0.01 0 0); diameter 1e-3; density 2500; count 1; }"""
rc, out = run(base("breakupWe 100; surfaceTension 0.07; coalescenceKernel 0; demStiffness 1; demRestitution 1;", s_dem))
m, _ = popvals(out)
check("DEM run succeeds", rc in (0, 1) and m is not None, f"rc={rc}")
if m:
    check("one DEM contact", int(m.group(3)) == 1, f"contacts={m.group(3)}")
    check("DEM overlap recorded positive", float(m.group(4)) > 0, f"overlap={m.group(4)}")

for label, pop in [
    ("negative breakupWe", "breakupWe -1;"),
    ("bad restitution", "breakupWe 1; demStiffness 1; demRestitution 2;"),
]:
    rc, out = run(base(pop, s_coal))
    ok = rc != 0 and "dpm: population" in out
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
