#!/usr/bin/env python3
"""5.647 (P1-15): native sparse direct solver on the field pressure equation.

Checks:
  1. SIMPLE: linearSolver direct solves the pressure Poisson with SparseDirect
     (one CSR LU factor/solve per non-orthogonal pass), every report line has
     iterations=1 and residual < 1e-10, no singular fallback, and the solved
     Umax / p range match the diagonal Krylov twin.
  2. PISO: the same option reaches the transient pressure solve; a tiny
     started-channel run converges with direct residual < 1e-10 and matches
     the diagonal twin's worst continuity.
  3. Unknown linearSolver words stay loud refusals.

usage: check_linear_direct.py <simple-exe> <piso-exe> <poiseuilleDirect.dict> <startedChannel.dict>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

SIMPLE = os.path.abspath(sys.argv[1])
PISO = os.path.abspath(sys.argv[2])
CASE = os.path.abspath(sys.argv[3])
PISO_CASE = os.path.abspath(sys.argv[4])
TEXT = open(CASE).read()
PISO_TEXT = open(PISO_CASE).read()
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []
checks = 0
refused = 0


def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(exe, text):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict")
        open(p, "w").write(text)
        r = subprocess.run([exe, p], capture_output=True, text=True, cwd=d)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)


def parse_summary(out):
    u = re.search(r"U max magnitude: (" + F + ")", out)
    pr = re.search(r"p range: (" + F + r") \.\. (" + F + ")", out)
    it = re.search(r"SIMPLE done: iterations=(\d+)", out)
    cont = re.search(r"piso done: steps (\d+) endTime (" + F + r") maxCorrectors (\d+) worstContinuity (" + F + ")", out)
    return {
        "u": float(u.group(1)) if u else None,
        "p0": float(pr.group(1)) if pr else None,
        "p1": float(pr.group(2)) if pr else None,
        "iters": int(it.group(1)) if it else None,
        "piso": cont.groups() if cont else None,
    }


def direct_lines(out):
    ls = []
    for ln in out.splitlines():
        m = re.search(r"direct: pass (\d+)/(\d+) comp (\d+) iterations (\d+) residual (" + F + r") (converged|NOT-converged)", ln)
        if m:
            ls.append((int(m.group(4)), float(m.group(5)), m.group(6), ln))
    return ls


# ---- 1. SIMPLE direct vs diagonal -----------------------------------------
rc, out = run(SIMPLE, TEXT)
check("SIMPLE direct run exits 0", rc == 0)
check("SIMPLE direct converges", "SIMPLE done" in out and "(converged)" in out)
dl = direct_lines(out)
check("SIMPLE emits direct solve reports", len(dl) > 0, f"lines={len(dl)}")
check("SIMPLE direct is factor+solve, iterations=1 everywhere",
      bool(dl) and all(x[0] == 1 for x in dl))
check("SIMPLE direct residual < 1e-10 everywhere",
      bool(dl) and max(x[1] for x in dl) < 1e-10,
      f"max={max((x[1] for x in dl), default=-1):.3e}")
check("SIMPLE direct never falls back", "direct: comp" not in out or "fallback" not in out)
s_d = parse_summary(out)

diag_text = TEXT.replace("linearSolver direct;", "linearSolver diagonal;")
rc2, out2 = run(SIMPLE, diag_text)
check("SIMPLE diagonal twin converges", rc2 == 0 and "SIMPLE done" in out2)
s_k = parse_summary(out2)
check("SIMPLE direct matches diagonal U max",
      s_d["u"] is not None and s_k["u"] is not None
      and abs(s_d["u"] - s_k["u"]) / max(abs(s_k["u"]), 1e-30) < 1e-6,
      f"direct={s_d['u']} diag={s_k['u']}")
check("SIMPLE direct matches diagonal p range",
      None not in (s_d["p0"], s_d["p1"], s_k["p0"], s_k["p1"])
      and abs(s_d["p0"] - s_k["p0"]) < 1e-6
      and abs(s_d["p1"] - s_k["p1"]) < 1e-6,
      f"direct=({s_d['p0']},{s_d['p1']}) diag=({s_k['p0']},{s_k['p1']})")

# ---- 2. PISO direct vs diagonal (tiny started channel) --------------------
P = PISO_TEXT.replace("cells (10 20 1);", "cells (4 8 1);")
P = P.replace("endTime     12;", "endTime     0.006;")
P = P.replace("reportEvery 100;", "reportEvery 1;\n    linearSolver direct;")
rc, out = run(PISO, P)
check("PISO direct run exits 0", rc == 0)
check("PISO direct finishes and converges",
      "piso done: steps 3 endTime 0.006" in out)
dlp = direct_lines(out)
check("PISO direct emits solve reports and never falls back",
      len(dlp) > 0 and all(x[0] == 1 for x in dlp)
      and max(x[1] for x in dlp) < 1e-10,
      f"lines={len(dlp)}")
P_diag = P.replace("linearSolver direct;", "linearSolver diagonal;")
rc2, out2 = run(PISO, P_diag)
check("PISO diagonal twin converges", rc2 == 0 and "piso done" in out2)
p_d = parse_summary(out)["piso"]
p_k = parse_summary(out2)["piso"]
check("PISO direct matches diagonal worst continuity",
      p_d is not None and p_k is not None
      and abs(float(p_d[3]) - float(p_k[3])) /
          max(abs(float(p_k[3])), 1e-30) < 1e-6,
      f"direct={p_d[3] if p_d else None} diag={p_k[3] if p_k else None}")

# ---- 3. unknown word refusal ------------------------------------------------
bad = TEXT.replace("linearSolver direct;", "linearSolver bogus;")
rc, out = run(SIMPLE, bad)
ok = rc != 0 and "unknown linearSolver" in out
check("unknown linearSolver word refused loud", ok, f"rc={rc}")
if ok:
    refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
if fails:
    for f in fails:
        print("FAIL:", f)
    sys.exit(1)
