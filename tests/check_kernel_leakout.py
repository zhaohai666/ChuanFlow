#!/usr/bin/env python3
"""Increment 5c-6 (leakout): the leak OUTPUT surface on the 1D kernel.

The OLGA Leak group (output_variables.json, group=Leak) names 51 variables,
most of them per-phase splits (CG*/GL*/GW*/X*/AC*), std-condition volumes
(Q*STLK) or temperature/enthalpy readings of a multiphase leak point. The
single-phase orifice honestly carries five: LMLEAK (the running discharged-
mass total the march accumulates), GTLEAK = rho*q, QTLKEX = Cd*A*sqrt(2*rho*
dp) (the volume rate to the surroundings), PTLEAK (the committed upstream
pressure the orifice sees) and WLLEAK = GTLEAK/A (the orifice mass flux).
The app prints one `leakOut <pipe> lmlkg ... ...` line per leaking pipe per
sample -- a different first word from every pre-existing line, so all
existing parsers stay byte-identical.

usage: check_kernel_leakout.py <chflow-1d-steady> <chflow-1d-transient>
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
P_ATM = 101325.0
LD = 0.02
LA = 0.25 * math.pi * LD * LD
CD = 0.6


def q_leak(p):
    dp = p - P_ATM
    return CD * LA * math.sqrt(2.0 * RHO * dp) if dp > 0 else 0.0


# ---------------------------------------------- fixed downstream: exact laws
CASE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 3e6; volume 1.0; } }
pipes {
  L { from A; to B; length 100; diameter 0.1;
      leak { on 1; diameter 0.02; Cd 0.6; } }
  R { from A; to B; length 100; diameter 0.1; }
}
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
tr = run(TRANSIENT, CASE)
check("leak case converges", transient_solved(tr), tr.stdout[-160:])
lo = parse_frames(tr.stdout, "leakOut")
check("only the leaking pipe prints, one line per frame",
      all(len(rows) == 1 and rows[0][0] == "L" for rows in lo.values())
      and len(lo) == 9,
      f"{len(lo)} frames")
q_expect = q_leak(3e6)
g_expect = RHO * q_expect
check("PTLEAK equals the committed downstream node pressure line",
      all(near(rows[0][1]["ptleak"], 3e6) for rows in lo.values()))
check("QTLKEX = Cd*A*sqrt(2*rho*(p - p_atm)) identity on every frame",
      all(near(rows[0][1]["qtleak"], q_expect) for rows in lo.values()))
check("GTLEAK = rho * QTLKEX identity on every frame",
      all(near(rows[0][1]["gtleak"], g_expect) for rows in lo.values()))
check("WLLEAK = GTLEAK / A_orifice identity on every frame",
      all(near(rows[0][1]["wlleak"], g_expect / LA) for rows in lo.values()))
check("LMLEAK starts at zero and accumulates GTLEAK * dt every frame",
      near(lo[0.0][0][1]["lmlkg"], 0.0)
      and all(near(rows[0][1]["lmlkg"], g_expect * t)
              for t, rows in lo.items()),
      str({t: rows[0][1]["lmlkg"] for t, rows in lo.items()}))

# ------------------------------------------------- floating node: law holds
FLOAT = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { volume 1.0; } }
pipes {
  L { from A; to B; length 100; diameter 0.1;
      leak { on 1; diameter 0.02; Cd 0.6; } }
}
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
fl = run(TRANSIENT, FLOAT)
check("floating-node leak case converges", transient_solved(fl),
      fl.stdout[-160:])
flo = parse_frames(fl.stdout, "leakOut")
fps = parse_node_p(fl.stdout, "B")
check("orifice identities re-derive from the frame's own node line",
      all(near(r["qtleak"], q_leak(r["ptleak"]))
          and near(r["gtleak"], RHO * r["qtleak"])
          and near(r["wlleak"], r["gtleak"] / LA)
          and near(r["ptleak"], fps[t])
          for t, rows in flo.items() for _, r in rows)
      and len(flo) == len(fps))
lm = [rows[0][1]["lmlkg"] for _, rows in sorted(flo.items())]
check("LMLEAK is monotone non-decreasing (mass only leaves)",
      all(b >= a for a, b in zip(lm, lm[1:])))

# ------------------------------------------- below atmosphere: nothing leaks
NEG = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e5; volume 1.0; } B { fixedPressure 0; } }
pipes {
  L { from A; to B; length 100; diameter 0.1;
      leak { on 1; diameter 0.02; Cd 0.6; } }
}
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
ng = run(TRANSIENT, NEG)
check("sub-atmospheric node: converges with zero leak on every frame",
      transient_solved(ng)
      and all(near(r["gtleak"], 0) and near(r["qtleak"], 0)
              and near(r["wlleak"], 0) and near(r["lmlkg"], 0)
              for rows in parse_frames(ng.stdout, "leakOut").values()
              for _, r in rows),
      str(parse_frames(ng.stdout, "leakOut")))

# ------------------------------------------------- no leak: nothing printed
NL = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NL)
check("no leak: transient converges and prints no leakOut line",
      transient_solved(nt) and "leakOut" not in nt.stdout)

# ------------------------------------------- steady kernel: no leak at all
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no leakOut line leaks into the steady report",
      "leakOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("LEAKOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
