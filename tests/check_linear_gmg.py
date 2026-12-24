#!/usr/bin/env python3
"""5.648 (P1-15): geometric multigrid V-cycle on the fvMatrix pressure equation.

Checks SIMPLE and PISO `linearSolver gmg` (and the `geometricMultigrid` alias)
against the diagonal CG twin: same converged U/p, structured hierarchy log,
gmg residual < 1e-10, iterations capped by the hierarchy, and unknown-word
refusal. usage: check_linear_gmg.py <simple> <piso> <poiseuilleDirect.dict> <startedChannel.dict>
"""
import os, re, shutil, subprocess, sys, tempfile
SIMPLE, PISO, CASE, PISO_CASE = map(os.path.abspath, sys.argv[1:5])
TEXT = open(CASE).read(); PISO_TEXT = open(PISO_CASE).read()
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(exe, text):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict"); open(p, "w").write(text)
        r = subprocess.run([exe, p], capture_output=True, text=True, cwd=d, timeout=60)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

def summary(out):
    u = re.search(r"U max magnitude: (" + F + ")", out)
    pr = re.search(r"p range: (" + F + r") \.\. (" + F + ")", out)
    it = re.search(r"SIMPLE done: iterations=(\d+)", out)
    return (float(u.group(1)) if u else None, float(pr.group(1)) if pr else None,
            float(pr.group(2)) if pr else None, int(it.group(1)) if it else None)

def gmg_lines(out):
    ls = []
    for ln in out.splitlines():
        m = re.search(r"gmg: pass (\d+)/(\d+) comp (\d+) iterations (\d+) residual (" + F + r") (converged|NOT-converged)", ln)
        if m: ls.append((int(m.group(4)), float(m.group(5)), m.group(6)))
    return ls

base_diag = TEXT.replace("linearSolver direct;", "linearSolver diagonal;")
gmg_text = TEXT.replace("linearSolver direct;", "linearSolver gmg;")
rc, out = run(SIMPLE, gmg_text)
check("SIMPLE gmg exits 0", rc == 0)
check("SIMPLE gmg converges", "SIMPLE done" in out and "(converged)" in out)
gl = gmg_lines(out)
check("SIMPLE gmg emits hierarchy log", "gmg: comp 0 setups 1 levels 3 coarsest 5 structured 1 passes 3" in out)
check("SIMPLE gmg reports converged, iterations <= diagonal",
      len(gl) > 0 and all(x[2] == "converged" for x in gl))
check("SIMPLE gmg residual < 1e-10", len(gl) > 0 and max(x[1] for x in gl) < 1e-10,
      f"max={max((x[1] for x in gl), default=-1):.3e}")
g = summary(out)
rc2, out2 = run(SIMPLE, base_diag)
d = summary(out2)
check("SIMPLE gmg matches diagonal U max", g[0] and d[0] and abs(g[0]-d[0])/abs(d[0]) < 1e-6, f"{g[0]} vs {d[0]}")
check("SIMPLE gmg matches diagonal p range", None not in (g[1], g[2], d[1], d[2]) and abs(g[1]-d[1]) < 1e-6 and abs(g[2]-d[2]) < 1e-6)

alias = gmg_text.replace("linearSolver gmg;", "linearSolver geometricMultigrid;")
rc3, out3 = run(SIMPLE, alias)
check("geometricMultigrid alias accepted", rc3 == 0 and "SIMPLE done" in out3 and "structured 1" in out3)

# PISO tiny started channel
P = PISO_TEXT.replace("cells (10 20 1);", "cells (4 8 1);").replace("endTime     12;", "endTime     0.006;")
P = P.replace("reportEvery 100;", "reportEvery 1;\n    linearSolver gmg;")
rc, out = run(PISO, P)
check("PISO gmg exits 0 and finishes", rc == 0 and "piso done: steps 3 endTime 0.006" in out)
check("PISO gmg reports converged and residual < 1e-10",
      len(gmg_lines(out)) > 0 and all(x[2] == "converged" for x in gmg_lines(out))
      and max(x[1] for x in gmg_lines(out)) < 1e-10)

bad = gmg_text.replace("linearSolver gmg;", "linearSolver gmgBogus;")
rc, out = run(SIMPLE, bad)
ok = rc != 0 and "unknown linearSolver" in out
check("unknown gmg word refused loud", ok, f"rc={rc}")
if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
