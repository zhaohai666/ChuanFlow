#!/usr/bin/env python3
"""Increment 6: the leak orifice on the 1D kernel.

A leak is a hole to atmosphere (101325 Pa) whose rate is
Q = Cd * A * sqrt(2 rho dp) with dp = p_node - 101325. The steady march books
it on the node mass balance (the to-node's balance sees the demand); the
transient accumulates the discharged mass into leakRate. This checker pins the
steady effect against a leak-free twin, the transient convergence, and the
loader refusals.

usage: check_kernel_leak.py <chflow-1d-steady> <chflow-1d-transient>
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


def kv_of(toks):
    d = {}
    for i in range(0, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            d[toks[i]] = toks[i + 1]
    return d


def parse(stdout):
    nodes, pipes = {}, {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "node":
            nodes[toks[1]] = float(toks[3])
        elif toks[0] == "pipe":
            pipes[toks[1]] = kv_of(toks[2:])
    return nodes, pipes


def steady_solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


# ------------------------------------------------ steady leak moves the balance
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
check("steady twin (no leak) solves", steady_solved(twin), twin.stdout[-160:])
tn, tp = parse(twin.stdout)

leak = run(STEADY, TWIN.replace(
    "  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; }",
    "  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5;"
    " leak { on 1; diameter 0.01; Cd 0.6; } }"))
check("steady with a leak parses and solves", steady_solved(leak),
      leak.stdout[-160:])
ln, lp = parse(leak.stdout)
# the leak drains B, so B sits below the leak-free twin
check("steady leak pulls B below the leak-free twin",
      ln["B"] < tn["B"], f"{ln['B']:.1f} vs {tn['B']:.1f}")
# P1 now feeds both P2 and the leak: its rate is the twin's P1 plus the leak
check("steady leak opens a gap between P1 and P2 (the leak's share)",
      abs(lp["P1"]["Q"] - lp["P2"]["Q"]) > 1e-6,
      f"P1 {lp['P1']['Q']:.6f} vs P2 {lp['P2']['Q']:.6f}")

# ------------------------------------------------ transient leak converges
tr = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 100; diameter 0.1;
      leak { on 1; diameter 0.01; Cd 0.6; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("transient leak converges", transient_solved(tr), tr.stdout[-160:])

# ------------------------------------------------ loader refusals
bad = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
            leak { on 1; diameter -0.01; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("refused: leak on with non-positive diameter",
      bad.returncode != 0 and "diameter is not positive" in bad.stdout + bad.stderr,
      (bad.stdout + bad.stderr)[-160:])

bad2 = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
            leak { on 1; diameter 0.01; Cd 1.5; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("refused: leak Cd outside (0,1]",
      bad2.returncode != 0 and "Cd is outside" in bad2.stdout + bad2.stderr,
      (bad2.stdout + bad2.stderr)[-160:])

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("LEAK VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
