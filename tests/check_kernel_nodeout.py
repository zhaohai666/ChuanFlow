#!/usr/bin/env python3
"""Increment 5c-9 (nodeout): the boundary-node OUTPUT surface on the 1D kernel.

The OLGA Node group (output_variables.json, group=Node) names 15 variables,
all of them readings AT a boundary node: pressure, per-phase mass flows, the
pressure-derivative pair of each flow, the fluid temperature and the
per-component families. The kernel's boundary influx node is the 5.185
reservoir -- q = J max(p_res - p_node, 0) with a declared gas fraction -- so
the honest subset is the flow quad (PTBOU/GTBOU/GGBOU/GLTHLBOU, the same
committed numbers the `reservoir`/`wellOut` lines print) plus the law's own
closed-form slope (DGGDPB/DGLTHLDPB and their reciprocals DPBDGG/DPBDGLTHL).
The water phase, the temperature and the composition families have no
counterpart in a single-phase incompressible PI influx: recorded boundaries.
The app prints one `nodeOut <res> node <n> ptbou ... dpbdglthl` line per
reservoir per sample -- a different first word from every pre-existing line,
so all existing parsers stay byte-identical.

usage: check_kernel_nodeout.py <chflow-1d-steady> <chflow-1d-transient>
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
no = parse_frames(tr.stdout, "nodeOut")
check("only the declared reservoir prints, one line per frame",
      all(len(rows) == 1 and rows[0][0] == "RES" for rows in no.values())
      and len(no) == 9,
      f"{len(no)} frames")
check("the line names its node",
      all(rows[0][1]["node"] == "BH" for rows in no.values()))
fps = parse_node_p(tr.stdout, "BH")
check("PTBOU is the same frame's node line pressure (no new number)",
      all(near(r["ptbou"], fps[t])
          for t, rows in no.items() for _, r in rows)
      and len(fps) == len(no))
check("GTBOU = rho * J * max(p_res - p_frame, 0) on every frame",
      all(near(r["gtbou"], RHO * PJ * max(P_RES - fps[t], 0.0))
          for t, rows in no.items() for _, r in rows))
check("GGBOU = GTBOU * declared gasFraction on every frame",
      all(near(r["ggbou"], r["gtbou"] * FG)
          for rows in no.values() for _, r in rows))
check("GLTHLBOU = GTBOU - GGBOU on every frame",
      all(near(r["glthlbou"], r["gtbou"] - r["ggbou"])
          for rows in no.values() for _, r in rows))
check("DGGDPB = -rho * J * gasFraction while underbalanced",
      all(near(r["dggdpb"], -RHO * PJ * FG)
          for t, rows in no.items() for _, r in rows if fps[t] < P_RES))
check("DGLTHLDPB = -rho * J * (1 - gasFraction) while underbalanced",
      all(near(r["dglthldpb"], -RHO * PJ * (1.0 - FG))
          for t, rows in no.items() for _, r in rows if fps[t] < P_RES))
check("DPBDGG * DGGDPB = 1 and DPBDGLTHL * DGLTHLDPB = 1 (exact inverses)",
      all(near(r["dpbdgg"] * r["dggdpb"], 1.0)
          and near(r["dpbdglthl"] * r["dglthldpb"], 1.0)
          for t, rows in no.items() for _, r in rows if fps[t] < P_RES))
res = parse_frames(tr.stdout, "reservoir")
check("GTBOU = rho * the same frame's reservoir q line (same influx account)",
      all(near(r["gtbou"], RHO * res[t][0][1]["q"])
          for t, rows in no.items() for _, r in rows))
check("the node stays below p_res, so the influx is positive every frame",
      all(fps[t] < P_RES for t in fps)
      and all(r["gtbou"] > 0 for rows in no.values() for _, r in rows))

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
ovno = parse_frames(ov.stdout, "nodeOut")
ovp = parse_node_p(ov.stdout, "BH")
check("at or above p_res the flows AND the derivative family are exactly zero",
      all(near(r["gtbou"], 0) and near(r["ggbou"], 0)
          and near(r["glthlbou"], 0) and near(r["dggdpb"], 0)
          and near(r["dglthldpb"], 0) and near(r["dpbdgg"], 0)
          and near(r["dpbdglthl"], 0)
          for t, rows in ovno.items() for _, r in rows if ovp[t] >= P_RES)
      and ovp[0.0] > P_RES)
check("identities re-derive from the frame's own node line",
      all(near(r["gtbou"], RHO * PJ * max(P_RES - ovp[t], 0.0))
          and near(r["ggbou"], r["gtbou"] * FG)
          and near(r["glthlbou"], r["gtbou"] - r["ggbou"])
          for t, rows in ovno.items() for _, r in rows))

# ------------------------------------------- gasFraction 0: no gas inverse
G0 = """
fluid { rho 1000; mu 0.001; }
nodes {
  BH { volume 1.0; bulkModulus 2e9; pressure 3e6; liquidFraction 0.7; }
  SURF { fixedPressure 1e6; volume 1.0; }
}
pipes { W { from BH; to SURF; length 100; diameter 0.1; valve 100; } }
reservoir { RES { node BH; pressure 5e6; productivityIndex 2e-8; depth 1000; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
g0 = run(TRANSIENT, G0)
check("gasFraction-0 case converges", transient_solved(g0), g0.stdout[-160:])
g0no = parse_frames(g0.stdout, "nodeOut")
g0p = parse_node_p(g0.stdout, "BH")
check("g = 0: GGBOU/DGGDPB/DPBDGG are zero, the liquid pair stays exact",
      all(near(r["ggbou"], 0) and near(r["dggdpb"], 0)
          and near(r["dpbdgg"], 0)
          and near(r["dglthldpb"], -RHO * PJ)
          and near(r["dpbdglthl"], -1.0 / (RHO * PJ))
          for t, rows in g0no.items() for _, r in rows if g0p[t] < P_RES))

# ------------------------------------------------ no reservoir: nothing printed
NR = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NR)
check("no reservoir: transient converges and prints no nodeOut line",
      transient_solved(nt) and "nodeOut" not in nt.stdout)

# ------------------------------------------------ steady kernel: no nodeOut
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no nodeOut line leaks into the steady report",
      "nodeOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("NODEOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
