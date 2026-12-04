#!/usr/bin/env python3
"""Increment 5c-11 (volumeout): the Volume OUTPUT surface on the 1D kernel.

The OLGA Volume group (output_variables.json, group=Volume) names 346
variables, most of them per-phase film/droplet/bed splits (HOLHL*/HOLWT*/
ALFM*/CHOL*), deposition thicknesses (DXWL/DXWX), specific masses (CM*/MD*/
MG*) and particle-bed statistics. The single-phase incompressible transient
network honestly carries the lumped node's own inventory the march already
books: VOLUME (the declared section volume), HOL = vL/V (liquid holdup --
exactly the `node` line's alpha), BEHYD = vH/V (hydrate share of the section)
and AL = 1 - HOL - BEHYD (the void the compliance fills with gas). The
fractions sum to one on every frame, and the inventory change between
consecutive frames re-derives from the same frames' `pipe` Q, `node` alpha and
`reservoir` q lines plus the declared source -- the volume-conservation
identity closes from the output alone. The app prints one `volumeOut <node>
volume ... al ...` line per node per sample -- a different first word from
every pre-existing line, so all existing parsers stay byte-identical.

usage: check_kernel_volumeout.py <chflow-1d-steady> <chflow-1d-transient>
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


def parse_pipe_q(stdout, name):
    out = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[:3] == ["pipe", name, "Q"] and t is not None:
            out[t] = float(toks[3])
    return out


def parse_node_alpha(stdout):
    """{t: {node: (alpha, hydrate_mixfrac)}} from the pre-existing node line."""
    out = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[0] == "node" and len(toks) >= 8 and t is not None:
            out.setdefault(t, {})[toks[1]] = (float(toks[5]), float(toks[7]))
    return out


def parse_reservoir_q(stdout, name):
    out = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[0] == "reservoir" and toks[1] == name and t is not None:
            out[t] = float(toks[5])
    return out


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ------------------------------------------- two pipes + source + PI influx
CASE = """
fluid { rho 1000; mu 0.001; }
nodes {
  A { fixedPressure 5e6; volume 1.0; }
  M { volume 2.0; bulkModulus 2e9; pressure 3e6; liquidFraction 0.8; }
  N { volume 1.0; bulkModulus 2e9; pressure 3e6; liquidFraction 0.6; }
  B { fixedPressure 1e6; volume 1.0; }
}
pipes {
  P { from A; to M; length 1000; diameter 0.1; }
  R { from M; to B; length 1000; diameter 0.1; }
  T { from M; to N; length 500; diameter 0.1; }
}
sources { S { node M; rate 0.01; fraction 0.5; } }
reservoir { W { node N; pressure 4e6; productivityIndex 1e-8; gasFraction 0.3;
                depth 1000; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
VOL = {"A": 1.0, "M": 2.0, "N": 1.0, "B": 1.0}
tr = run(TRANSIENT, CASE)
check("case converges", transient_solved(tr), tr.stdout[-160:])
vo = parse_frames(tr.stdout, "volumeOut")
check("every node prints one line per frame",
      all(sorted(n for n, _ in rows) == ["A", "B", "M", "N"]
          for rows in vo.values())
      and len(vo) == 9,
      f"{len(vo)} frames")
rows = {t: dict(r) for t, r in vo.items()}
alpha = parse_node_alpha(tr.stdout)
check("VOLUME is the declared node volume, constant on every frame",
      all(near(r["volume"], VOL[n]) for t in vo for n, r in rows[t].items()))
check("HOL is the same frame's node-line alpha (no new number)",
      all(near(rows[t][n]["hol"], alpha[t][n][0])
          for t in vo for n in ("A", "M", "N", "B")))
check("fractions close: HOL + BEHYD + AL = 1 on every frame",
      all(near(r["hol"] + r["behyd"] + r["al"], 1.0, tol=1e-12)
          for t in vo for r in rows[t].values()))
check("node-line hydrate (vH/(vL+vH)) re-derives from HOL/BEHYD",
      all(near(alpha[t][n][1], rows[t][n]["behyd"]
               / (rows[t][n]["hol"] + rows[t][n]["behyd"]))
          for t in vo for n in ("M",)
          if rows[t][n]["hol"] + rows[t][n]["behyd"] > 0))

# volume conservation on the interior node: the inventory the kinetics step
# moves is conserved, so d(vL+vH)/dt is exactly the upwind liquid flux in.
qP = parse_pipe_q(tr.stdout, "P")
qR = parse_pipe_q(tr.stdout, "R")
qT = parse_pipe_q(tr.stdout, "T")
qW = parse_reservoir_q(tr.stdout, "W")
seq = sorted(vo)


def upwind(q, a_from, a_to):
    """Liquid flux carried from the `from` node to the `to` node: the
    upstream alpha rides the committed rate, sign included."""
    return q * (a_from if q >= 0 else a_to)


check("conservation per frame (source node): d(vL+vH) = dt*(in - out + src*f)",
      all(near((rows[tt]["M"]["hol"] + rows[tt]["M"]["behyd"]
                - rows[tp]["M"]["hol"] - rows[tp]["M"]["behyd"]) * VOL["M"],
               0.5 * (upwind(qP[tt], alpha[tp]["A"][0], alpha[tp]["M"][0])
                      - upwind(qR[tt], alpha[tp]["M"][0], alpha[tp]["B"][0])
                      - upwind(qT[tt], alpha[tp]["M"][0], alpha[tp]["N"][0])
                      + 0.01 * 0.5), tol=1e-6)
          for tp, tt in zip(seq, seq[1:])))
check("conservation per frame (PI node): d(vL+vH) = dt*(in + qPI*(1-g))",
      all(near((rows[tt]["N"]["hol"] + rows[tt]["N"]["behyd"]
                - rows[tp]["N"]["hol"] - rows[tp]["N"]["behyd"]) * VOL["N"],
               0.5 * (upwind(qT[tt], alpha[tp]["M"][0], alpha[tp]["N"][0])
                      + qW[tt] * 0.7), tol=1e-6)
          for tp, tt in zip(seq, seq[1:])))
check("Dirichlet nodes keep their initial inventory (transport skips fixed)",
      all(rows[t]["A"]["hol"] == 1.0 and rows[t]["A"]["behyd"] == 0.0
          and rows[t]["B"]["hol"] == 1.0 and rows[t]["B"]["behyd"] == 0.0
          for t in vo))

# ------------------------------------------- isolated node: closed-form kinetics
KINET = """
fluid { rho 1000; mu 0.001; }
nodes {
  A { fixedPressure 3e6; volume 1.0; }
  H { volume 4.0; bulkModulus 2e9; pressure 3e6; liquidFraction 0.7;
      hydrateFraction 0.2; hydrateRate 0.2; }
}
pipes { P { from A; to H; length 1000; diameter 0.1; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
kr = run(TRANSIENT, KINET)
check("kinetics case converges", transient_solved(kr), kr.stdout[-160:])
kvo = {t: dict(r) for t, r in parse_frames(kr.stdout, "volumeOut").items()}
kq = parse_pipe_q(kr.stdout, "P")
check("zero drive keeps the node isolated (no flux to confuse the law)",
      all(abs(kq[t]) < 1e-12 for t in kq))
check("HOL decays exactly: vL(t) = vL0 * exp(-k t) at the report clock",
      all(near(kvo[t]["H"]["hol"], 0.7 * 0.8 * math.exp(-0.2 * t), tol=1e-9)
          for t in kvo))
check("kinetics conserves the inventory: HOL + BEHYD = declared liquidFraction",
      all(near(kvo[t]["H"]["hol"] + kvo[t]["H"]["behyd"], 0.7, tol=1e-9)
          for t in kvo))
check("void stays put: AL = 1 - liquidFraction on every frame",
      all(near(kvo[t]["H"]["al"], 0.3, tol=1e-9) for t in kvo))

# ------------------------------------------------ steady kernel: no volumeOut
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no volumeOut line leaks into the steady report",
      "volumeOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("VOLUMEOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
