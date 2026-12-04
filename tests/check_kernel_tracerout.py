#!/usr/bin/env python3
"""Increment 5c-4 (tracerout): the tracer OUTPUT surface on the 1D kernel.

The OLGA Tracer age group (output_variables.json, group=Tracer age) names 36
variables, almost all of them per-phase fields of a multiphase flow (droplet/
film/gas mass flows, carrier-split concentrations). The single-phase lumped
network honestly carries four: AGETRACER (the age the `tracerAge` line already
reports), CONCTRACER (the advected passive fraction -- OLGA splits it by
carrier phase, a single-phase network has exactly one carrier, so the unified
name is the honest reading and the split is a recorded boundary), MTRACER =
conc*rho*A*L and GTTRACER = conc*rho*|Q| (the constant-density readings under
that carrier). The app prints one `tracerOut <pipe> <slot> <name> ...` line
per species per sample -- a different first word from the pre-existing
`tracerAge` line, so it and every existing parser stay byte-identical.

usage: check_kernel_tracerout.py <chflow-1d-steady> <chflow-1d-transient>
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


def kv_of(toks):
    d = {}
    for i in range(0, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            d[toks[i]] = toks[i + 1]
    return d


def parse_tracerouts(stdout):
    outs = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "tracerOut":
            outs.setdefault((toks[1], toks[2]), []).append(
                {"name": toks[3], **kv_of(toks[4:])})
    return outs


def parse_tracerages(stdout):
    ages = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "tracerAge":
            ages.setdefault(toks[1], []).append(float(toks[3]))
    return ages


def parse_pipe_q(stdout, name):
    qs = []
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "pipe" and toks[1] == name and toks[2] == "Q":
            qs.append(float(toks[3]))
    return qs


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


RHO = 1000.0
D = 0.1
L = 100.0
VOL = math.pi * D * D / 4.0 * L

CASE = """
fluid { rho 1000; mu 0.001; }
tracers { count 2; names (T1 T2); }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 100; diameter 0.1;
      tracerInjection { T1 1.0; T2 0.5; } }
}
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
tr = run(TRANSIENT, CASE)
check("tracer case converges", transient_solved(tr), tr.stdout[-160:])
to = parse_tracerouts(tr.stdout)
ta = parse_tracerages(tr.stdout)
qs = parse_pipe_q(tr.stdout, "P")
check("two species keys, one line per species per frame",
      sorted(to.keys()) == [("P", "0"), ("P", "1")]
      and len(to[("P", "0")]) == len(ta["P"]) // 2 == 5,
      f"{ {k: len(v) for k, v in to.items()} } vs {len(ta['P'])}")
check("species names carried from the case",
      all(r["name"] == "T1" for r in to[("P", "0")])
      and all(r["name"] == "T2" for r in to[("P", "1")]))
f0 = to[("P", "0")][0]
check("frame 0: injected concentrations, age 0, rate 0 (pipe at rest)",
      near(f0["conc"], 1.0) and near(f0["age"], 0)
      and near(f0["mass"], RHO * VOL) and near(f0["rate"], 0),
      str(f0))
check("frame 0 T2: half the concentration, half the mass",
      near(to[("P", "1")][0]["conc"], 0.5)
      and near(to[("P", "1")][0]["mass"], 0.5 * RHO * VOL))
check("age mirrors the pre-existing tracerAge line, frame by frame",
      all(near(to[("P", "0")][i]["age"], ta["P"][2 * i])
          and near(to[("P", "1")][i]["age"], ta["P"][2 * i + 1])
          for i in range(5)),
      f"{[r['age'] for r in to[('P','0')]]} vs {ta['P']}")
check("mass identity MTRACER = conc * rho * A * L on every frame",
      all(near(r["mass"], r["conc"] * RHO * VOL, 1e-9)
          for rows in to.values() for r in rows))
check("rate identity GTTRACER = conc * rho * |Q| on every frame",
      all(near(r["rate"], r["conc"] * RHO * abs(q), 1e-9)
          for rows in to.values()
          for r, q in zip(rows, qs)))
check("concentrations stay inside the injected range (passive advection)",
      all(0.0 <= r["conc"] <= 1.0 + 1e-12
          for rows in to.values() for r in rows))
check("the pre-existing tracerAge line count is untouched (2 per frame)",
      len(ta["P"]) == 10)

# ------------------------------------------------- no tracer: nothing printed
NT = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NT)
check("no tracer: transient converges and prints no tracerOut line",
      transient_solved(nt) and "tracerOut" not in nt.stdout
      and "tracerAge" not in nt.stdout)

# ------------------------------------------- steady kernel: no leak at all
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 2.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no tracerOut line leaks into the steady report",
      "tracerOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("TRACEROUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
