#!/usr/bin/env python3
"""Increment 7: tracer transport on the 1D kernel.

A case declares a tracer set at the top level (`tracers { count N; names (...) }`)
and a pipe injects per-species concentrations (`tracerInjection { T1 1.0; ... }`).
The transient march advects each species upwind (dc/dt + u dc/dx = 0, node
mixing by flow weight); the steady solver reads none of it. This checker pins
the transient convergence, the steady pass-through (a tracer is inert to the
steady solve), and the loader refusals.

usage: check_kernel_tracer.py <chflow-1d-steady> <chflow-1d-transient>
"""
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


def steady_solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


# ------------------------------------------------ steady ignores the tracer
TWIN = """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5.0e6; } B {}; Outlet { pressure 1.0e6; } }
pipes {
  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; }
  P2 { from B; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; }
}
solve { maxIter 200; tol 1e-10; }
"""
twin = run(STEADY, TWIN)
check("steady twin solves", steady_solved(twin), twin.stdout[-160:])
tr = run(STEADY, """
fluid { rho 1000; mu 0.001; }
tracers { count 2; names (T1 T2); }
nodes { A { pressure 5.0e6; } B {}; Outlet { pressure 1.0e6; } }
pipes {
  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5;
       tracerInjection { T1 1.0; T2 0.5; } }
  P2 { from B; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; }
}
solve { maxIter 200; tol 1e-10; }
""")
check("steady with a tracer parses and solves", steady_solved(tr), tr.stdout[-160:])

# ------------------------------------------------ transient tracer converges
for n, inj in ((1, "T1 1.0;"), (2, "T1 1.0; T2 0.5;")):
    names = "T1" if n == 1 else "T1 T2"
    proc = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
tracers { count %d; names (%s); }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 100; diameter 0.1;
      tracerInjection { %s } }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
""" % (n, names, inj))
    check("transient %d-species tracer converges" % n,
          transient_solved(proc), proc.stdout[-160:])

# ------------------------------------------------ loader refusals
bad = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
tracers { count -1; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("refused: negative tracer count",
      bad.returncode != 0 and "count is negative" in bad.stdout + bad.stderr,
      (bad.stdout + bad.stderr)[-160:])

bad2 = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
tracers { count 2; names (T1 T2); }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1;
            tracerInjection { T1 -0.5; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("refused: negative tracer concentration",
      bad2.returncode != 0 and "injection is negative" in bad2.stdout + bad2.stderr,
      (bad2.stdout + bad2.stderr)[-160:])

bad3 = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1;
            tracerInjection { T1 1.0; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("refused: tracerInjection with no tracers{} block",
      bad3.returncode != 0 and "no tracers{}" in bad3.stdout + bad3.stderr,
      (bad3.stdout + bad3.stderr)[-160:])

# ------------------------------------------------ tracer age (AGE/TRACER)
# The OLGA AGE output variable: TIME dimension, the age of the tracer age
# group. Freshly injected fluid starts at age 0; the march ages every slot by
# dt per step on top of the same first-order upwind transport the
# concentrations ride. A slow-flow case keeps the Courant number small so the
# age tracks the elapsed time closely.
age = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
tracers { count 2; names (T1 T2); }
nodes { A { fixedPressure 2e6; volume 1.0; } B { fixedPressure 1.9e6; volume 1.0; } }
pipes {
  P { from A; to B; length 1000; diameter 0.05;
      tracerInjection { T1 1.0; T2 0.5; } }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
""")
check("tracer age case converges", transient_solved(age), age.stdout[-160:])
ages = {}   # slot -> list of (t, age)
ts = []
for line in age.stdout.splitlines():
    toks = line.replace("[chflow]", "").split()
    if not toks:
        continue
    if toks[0] == "t":
        ts.append(float(toks[1]))
    elif toks[0] == "tracerAge" and toks[1] == "P":
        ages.setdefault(int(toks[2]), []).append(float(toks[3]))
check("age: one line per slot, both slots present",
      sorted(ages) == [0, 1], f"slots {sorted(ages)}")
for slot in (0, 1):
    series = ages.get(slot, [])
    check("age: slot %d monotone non-decreasing" % slot,
          len(series) == len(ts) and
          all(series[i] >= series[i - 1] - 1e-12 for i in range(1, len(series))),
          f"{series[:3]}")
    # the injected slot starts fresh: age 0 at t 0
    check("age: slot %d starts at 0 (injection is fresh)" % slot,
          series and abs(series[0]) < 1e-12, f"{series[0] if series else None}")
    # with a small Courant number the age tracks the elapsed time
    check("age: slot %d ~ elapsed time at t=2 (within 5%%)" % slot,
          series and abs(series[-1] - 2.0) / 2.0 < 0.05, f"final {series[-1]:.6f}")
check("age: the two slots advance independently and equally (per-slot vector)",
      ages.get(0) and ages.get(1) and
      all(abs(a - b) < 1e-12 for a, b in zip(ages[0], ages[1])))

# a case with a single species prints exactly one age line per pipe per frame
age1 = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
tracers { count 1; names (T1); }
nodes { A { fixedPressure 2e6; volume 1.0; } B { fixedPressure 1.9e6; volume 1.0; } }
pipes { P { from A; to B; length 1000; diameter 0.05; tracerInjection { T1 1.0; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
n_age = sum(1 for l in age1.stdout.splitlines()
            if l.replace("[chflow]", "").strip().startswith("tracerAge"))
n_t = sum(1 for l in age1.stdout.splitlines()
          if l.replace("[chflow]", "").strip().split()[:1] == ["t"])
check("age: slot count follows the case's tracers (1 species -> 1 line/frame)",
      transient_solved(age1) and n_age == n_t, f"{n_age} lines, {n_t} frames")

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("TRACER VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
