#!/usr/bin/env python3
"""Increment 5c-8 (wellout): the well OUTPUT surface on the 1D kernel.

The OLGA Well group (output_variables.json, group=Well) names 39 variables,
most of them std-condition volume families (Q*STWELL/ACCQ*STWELL), the
steady-state twins (GGSWST/GLTWST/...), cone fronts (GASFRT/OILFRT/WATFRT),
Forchheimer coefficients (BINJCALC/...), enthalpy (HWELL), the water phase
and the composition fractions (X*/Z*). The single-phase PI influx honestly
carries four: GTWELL = rho*q, CGGWELL = rho*q*g (the declared sandface gas
fraction the march injects with), GLWELL = GTWELL - CGGWELL and PTRES (the
declared pore pressure). The app prints one `wellOut <res> node <n> ptres
... glwell` line per reservoir per sample -- a different first word from
every pre-existing line, so all existing parsers stay byte-identical.

usage: check_kernel_wellout.py <chflow-1d-steady> <chflow-1d-transient>
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY = sys.argv[1]
TRANSIENT = sys.argv[2]

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(exe, body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "c.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return subprocess.run([exe, path], capture_output=True, text=True)


def toks_of(line):
    return line.replace("[chflow]", "").split()


def kv_of(toks):
    d = {}
    for i in range(0, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            d[toks[i]] = toks[i + 1]
    return d


def parse_frames(stdout, word):
    frames = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[0] == word and t is not None:
            frames.setdefault(t, []).append((toks[1], kv_of(toks[2:])))
    return frames


def parse_node_p(stdout, name):
    out = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[:2] == ["node", name] and toks[2] == "p" and t is not None:
            out[t] = float(toks[3])
    return out


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


RHO = 1000.0
P_RES = 5e6
PJ = 2e-8      # m3/(s Pa)
FG = 0.2

# ------------------------------------------------ underbalanced: PI law holds
CASE = """
fluid { rho 1000; mu 0.001; }
nodes {
  BH { volume 1.0; bulkModulus 2e9; pressure 3e6; }
  SURF { fixedPressure 1e6; volume 1.0; }
}
pipes { W { from BH; to SURF; length 100; diameter 0.1; valve 100; } }
reservoir { RES { node BH; pressure 5e6; productivityIndex 2e-8;
                  gasFraction 0.2; depth 1000; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
tr = run(TRANSIENT, CASE)
check("reservoir case converges", transient_solved(tr), tr.stdout[-160:])
wo = parse_frames(tr.stdout, "wellOut")
check("only the declared reservoir prints, one line per frame",
      all(len(rows) == 1 and rows[0][0] == "RES" for rows in wo.values())
      and len(wo) == 9,
      f"{len(wo)} frames")
check("the line names its node",
      all(rows[0][1]["node"] == "BH" for rows in wo.values()))
fps = parse_node_p(tr.stdout, "BH")
check("PTRES is the declared pore pressure on every frame",
      all(near(r["ptres"], P_RES) for rows in wo.values() for _, r in rows))
check("GTWELL = rho * J * max(p_res - p_frame, 0) on every frame",
      all(near(r["gtwell"], RHO * PJ * max(P_RES - fps[t], 0.0))
          for t, rows in wo.items() for _, r in rows)
      and len(fps) == len(wo))
check("CGGWELL = GTWELL * declared gasFraction on every frame",
      all(near(r["cggwell"], r["gtwell"] * FG)
          for rows in wo.values() for _, r in rows))
check("GLWELL = GTWELL - CGGWELL on every frame",
      all(near(r["glwell"], r["gtwell"] - r["cggwell"])
          for rows in wo.values() for _, r in rows))
res = parse_frames(tr.stdout, "reservoir")
check("GTWELL = rho * the same frame's reservoir q line (no new number)",
      all(near(r["gtwell"], RHO * res[t][0][1]["q"])
          for t, rows in wo.items() for _, r in rows))
check("the node stays below p_res, so the influx is positive every frame",
      all(fps[t] < P_RES for t in fps)
      and all(r["gtwell"] > 0 for rows in wo.values() for _, r in rows))

# ------------------------------------------- overbalanced: the law is one-sided
OVER = """
fluid { rho 1000; mu 0.001; }
nodes {
  BH { volume 1.0; bulkModulus 2e9; pressure 6e6; }
  SURF { fixedPressure 1e6; volume 1.0; }
}
pipes { W { from BH; to SURF; length 100; diameter 0.1; valve 100; } }
reservoir { RES { node BH; pressure 5e6; productivityIndex 2e-8;
                  gasFraction 0.2; depth 1000; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
ov = run(TRANSIENT, OVER)
check("overbalanced case converges", transient_solved(ov), ov.stdout[-160:])
ovo = parse_frames(ov.stdout, "wellOut")
ovp = parse_node_p(ov.stdout, "BH")
check("at or above p_res the influx is exactly zero",
      all(near(r["gtwell"], 0) and near(r["cggwell"], 0)
          and near(r["glwell"], 0)
          for t, rows in ovo.items() for _, r in rows if ovp[t] >= P_RES)
      and ovp[0.0] > P_RES)
check("identities re-derive from the frame's own node line",
      all(near(r["gtwell"], RHO * PJ * max(P_RES - ovp[t], 0.0))
          and near(r["cggwell"], r["gtwell"] * FG)
          and near(r["glwell"], r["gtwell"] - r["cggwell"])
          for t, rows in ovo.items() for _, r in rows))

# ------------------------------------------------ no reservoir: nothing printed
NR = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NR)
check("no reservoir: transient converges and prints no wellOut line",
      transient_solved(nt) and "wellOut" not in nt.stdout)

# ------------------------------------------------ steady kernel: no wellOut
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no wellOut line leaks into the steady report",
      "wellOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("WELLOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
