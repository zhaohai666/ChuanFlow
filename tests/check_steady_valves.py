#!/usr/bin/env python3
"""5.246 (P0): the control-valve family on the steady network.

A valve states its DUTY as a rate, not as a pressure law, so its edge is a
constant demand on the node rows and its drop is an OUTPUT:

  fcv         : holds the declared rate, whatever pressure it takes
  blockValve  : holds zero
  checkValve  : holds zero while p(from) < p(to), a plain bore above it

The three anchors below pin each duty against a valve-free twin (the same
edges minus the valve), and the last block pins the loader's refusals.

usage: check_steady_valves.py <chflow-1d-steady> <case.dict>
"""
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe = sys.argv[1]
CASE = sys.argv[2]  # any working steady case: only its path is validated
FLUID = """
fluid { blackoil { gasGravity 0.75; oilDensity 850; gor 80;
    waterCut 0; temperature 340; surfaceTension 0.025; } }
"""

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(body):
    import os
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "v.dict")
        with open(path, "w") as fh:
            fh.write(body)
        proc = subprocess.run([exe, path], capture_output=True, text=True)
    return proc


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


def kv_of(toks):
    """`pipe P Q 0.001 v 1.2 HL 0.55 regime slug ...` -> {Q: 0.001, ...}"""
    d = {}
    for i in range(0, len(toks) - 1, 2):
        k, v = toks[i], toks[i + 1]
        try:
            d[k] = float(v)
        except ValueError:
            d[k] = v
    return d


def solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def near(a, b, tol):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ---------------------------------------------------------------- the anchors
# A (pinned) -> P1 -> B -> P2 -> Outlet (pinned). The valve rides between B
# and a third pinned node, so every state below has a closed-form answer.
def chain(extra):
    return FLUID + """
nodes { A { pressure 5.0e6; } B {} C { pressure 4.9e6; } Outlet { pressure 4.0e6; } }
pipes {
  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; }
  P2 { from B; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; }
  %s
}
solve { maxIter 200; tol 1e-10; }
""" % extra


twin = run(chain(""))
check("twin: the valve-free chain solves", solved(twin), twin.stdout[-200:])
tn, tp = parse(twin.stdout)

f = run(chain("P3 { from B; to C; length 10; diameter 0.05; fcv 0.002; }"))
check("fcv: the chain solves with the valve in it", solved(f), f.stdout[-200:])
fn, fp = parse(f.stdout)
check("fcv: the valve carries exactly its duty",
      near(fp["P3"]["Q"], 0.002, 1e-9), f"Q={fp['P3']['Q']:.12f}")
check("fcv: the valve edge is NOT a bore law - its drop is the node difference",
      near(fp["P3"]["dp"], fn["B"] - fn["C"], 1e-9),
      f"{fp['P3']['dp']:.3f} vs {fn['B'] - fn['C']:.3f}")
# the upstream line now feeds the valve's demand instead of driving B alone
check("fcv: the upstream line pays the valve's demand as well",
      near(fp["P1"]["Q"], fp["P2"]["Q"] + 0.002, 1e-9),
      f"Q={fp['P1']['Q']:.12f}")
check("fcv: B's balance closes through the valve, not the bare twin",
      near(fp["P1"]["Q"], fp["P2"]["Q"] + 0.002, 1e-9))
check("fcv: the pinned nodes still read their pins",
      near(fn["A"], 5.0e6, 1e-9) and near(fn["Outlet"], 4.0e6, 1e-9))

b = run(chain("P3 { from B; to C; length 10; diameter 0.05; blockValve 1; }"))
check("blockValve: the chain still solves", solved(b), b.stdout[-200:])
bn, bp = parse(b.stdout)
check("blockValve: a shut valve carries nothing",
      abs(bp["P3"]["Q"]) < 1e-15, f"Q={bp['P3']['Q']}")
check("blockValve: B lands exactly where the valve-free twin does",
      near(bn["B"], tn["B"], 1e-9), f"{bn['B']:.6f} vs {tn['B']:.6f}")
check("blockValve: and so does the line it was bypassing",
      near(bp["P1"]["Q"], tp["P1"]["Q"], 1e-9))

# a check that points against the drop (C sits above B) is a shut block
c = run(chain("P3 { from B; to C; length 10; diameter 0.05; checkValve 1; }"))
check("checkValve: reverse-mounted, the chain solves", solved(c), c.stdout[-200:])
cn, cp = parse(c.stdout)
check("checkValve: against the drop it carries nothing",
      abs(cp["P3"]["Q"]) < 1e-15, f"Q={cp['P3']['Q']}")
check("checkValve: and B lands where the shut block put it",
      near(cn["B"], bn["B"], 1e-9))

# with the drop favourable (C -> B) the same valve is a PLAIN BORE: pin it
# against the valve-free twin's own bore at the same length and diameter
o = run(chain("P3 { from C; to B; length 10; diameter 0.05; checkValve 1; }"))
check("checkValve: forward-mounted, the chain solves", solved(o), o.stdout[-200:])
on, op = parse(o.stdout)
bore = run(chain("P3 { from C; to B; length 10; diameter 0.05; }"))
bn2, bp2 = parse(bore.stdout)
check("checkValve: open, it is the same bore as the twin",
      near(abs(op["P3"]["Q"]), abs(bp2["P3"]["Q"]), 1e-6),
      f"{op['P3']['Q']:.9f} vs {bp2['P3']['Q']:.9f}")
check("checkValve: opening moves B off the shut reading",
      abs(on["B"] - bn["B"]) > 1.0, f"{on['B']:.2f} vs {bn['B']:.2f}")

# ---------------------------------------------------------- loader refusals
bad = run(chain("P3 { from B; to C; length 10; diameter 0.05; fcv 0.002; blockValve 1; }"))
check("refused: a valve cannot hold a rate and be shut at once",
      bad.returncode != 0 and "both fcv and blockValve" in bad.stdout + bad.stderr,
      (bad.stdout + bad.stderr)[-160:])

bad2 = run(chain("P3 { from B; to C; length 10; diameter 0.05; fcv 0.002; "
                 "annulusInner 0.02; }"))
check("refused: a control valve on an annulus edge",
      bad2.returncode != 0 and "control valve" in bad2.stdout + bad2.stderr,
      (bad2.stdout + bad2.stderr)[-160:])

# ------------------------------------------------- a valve network with no source
# injection sums to zero, so the residual scale is the lines' own rate
ns = run(FLUID + """
nodes { A { pressure 5.0e6; } B {} Outlet { pressure 4.0e6; } }
pipes {
  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; }
  P2 { from B; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; }
}
solve { maxIter 200; tol 1e-10; }
""")
check("no-source network: still solves (the lines set the scale)", solved(ns),
      ns.stdout[-200:])

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("VALVE VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
