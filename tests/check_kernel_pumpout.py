#!/usr/bin/env python3
"""Increment 5c-7 (pumpout): the pump OUTPUT surface on the 1D kernel.

The OLGA Pump group (output_variables.json, group=Pump) names 27 variables,
most of them bypass/recycle families (PUBY*/PURE*), per-phase splits
(PUMPQG/QL/GG/GL), clearance back-flow (PUMPQB) or efficiency/torque readings
(PUMPHEFF/PUMPVOLEFF/PUMPTH) of a multiphase pump battery. The single-phase
ESP honestly carries six: PUMPSPEED (the N/Nref the march latched), PUMPHEAD
(the affinity curve at the committed rate), PUMPDP = rho*g*H, PUMPQT (the
committed pipe rate), PUMPGT = rho*Q and PUMPHP = PUMPDP*PUMPQT. The app
prints one `pumpOut <pipe> pumpspeed ... pumphp` line per ESP pipe per sample
-- a different first word from every pre-existing line, so all existing
parsers stay byte-identical.

usage: check_kernel_pumpout.py <chflow-1d-steady> <chflow-1d-transient>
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
        elif toks[:2] == ["pipe", name] and toks[2] == "Q" and t is not None:
            out[t] = float(toks[3])
    return out


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


RHO = 1000.0
G = 9.80665


def head_curve(stages, h0, hq, qr, q, n):
    raw = stages * (n * n * h0 - (h0 - hq) * q * q / (qr * qr))
    return max(raw, 0.0)


# ------------------------------------------------- fixed pump: exact identities
CASE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 3e6; volume 1.0; } }
pipes {
  E { from A; to B; length 1000; diameter 0.1; }
  R { from A; to B; length 1000; diameter 0.1; }
}
esp { P1 { pipe E; stages 100; shutoffHead 50; headAtRate 40; rate 0.02; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
tr = run(TRANSIENT, CASE)
check("esp case converges", transient_solved(tr), tr.stdout[-160:])
po = parse_frames(tr.stdout, "pumpOut")
check("only the esp pipe prints, one line per frame",
      all(len(rows) == 1 and rows[0][0] == "E" for rows in po.values())
      and len(po) == 9,
      f"{len(po)} frames")
qs = parse_pipe_q(tr.stdout, "E")
check("PUMPQT equals the committed pipe Q line on every frame",
      all(near(r["pumpqt"], qs[t]) for t, rows in po.items()
          for _, r in rows) and len(qs) == len(po))
check("PUMPGT = rho * PUMPQT identity on every frame",
      all(near(r["pumpgt"], RHO * r["pumpqt"])
          for rows in po.values() for _, r in rows))
check("PUMPDP = rho * g * PUMPHEAD identity on every frame",
      all(near(r["pumpdp"], RHO * G * r["pumphead"])
          for rows in po.values() for _, r in rows))
check("PUMPHP = PUMPDP * PUMPQT identity on every frame",
      all(near(r["pumphp"], r["pumpdp"] * r["pumpqt"])
          for rows in po.values() for _, r in rows))
# The curve's dH/dQ = -stages*2*(H0-Hq)*Q/Qr^2 is ~1e5 here, so re-deriving
# from the printed (rounded) rate carries a relative error the exact identities
# do not: the tolerance is the print rounding, not the law.
check("PUMPHEAD re-derives from the declared curve on the printed state",
      all(abs(r["pumphead"] - head_curve(100, 50, 40, 0.02,
                                         r["pumpqt"], r["pumpspeed"]))
          <= 1e-6 * max(1.0, r["pumphead"])
          for rows in po.values() for _, r in rows))

# ------------------------------------------------ speed command: exact law
CMD = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 3e6; volume 1.0; } }
pipes { E { from A; to B; length 1000; diameter 0.1; } }
esp { P1 { pipe E; stages 100; shutoffHead 50; headAtRate 40; rate 0.02;
           speed0 1; speedCmd 0.5; speedCmdTime 2; speedTau 1; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
cm = run(TRANSIENT, CMD)
check("speed-command case converges", transient_solved(cm), cm.stdout[-160:])
cmo = parse_frames(cm.stdout, "pumpOut")


def speed_at(t):
    if t < 2.0:
        return 1.0
    return 0.5 + 0.5 * math.exp(-(t - 2.0) / 1.0)


check("PUMPSPEED equals the closed-form speed law on every frame",
      all(near(r["pumpspeed"], speed_at(t))
          for t, rows in cmo.items() for _, r in rows),
      str({t: rows[0][1]["pumpspeed"] for t, rows in cmo.items()}))
check("head curve re-derives from the frame's own speed and rate",
      all(abs(r["pumphead"] - head_curve(100, 50, 40, 0.02,
                                         r["pumpqt"], r["pumpspeed"]))
          <= 1e-6 * max(1.0, r["pumphead"])
          for rows in cmo.values() for _, r in rows))

# ------------------------------------------------- clipping: the curve floors
CLIP = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 8e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { E { from A; to B; length 50; diameter 0.2; } }
esp { P1 { pipe E; stages 1; shutoffHead 5; headAtRate 4; rate 0.001; } }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
cl = run(TRANSIENT, CLIP)
check("clipping case converges", transient_solved(cl), cl.stdout[-160:])
clo = parse_frames(cl.stdout, "pumpOut")
raw_neg = [t for t, rows in clo.items()
           if head_curve(1, 5, 4, 0.001, rows[0][1]["pumpqt"],
                         rows[0][1]["pumpspeed"]) is not None
           and 1 * (1 * 5 - 1 * rows[0][1]["pumpqt"] ** 2 / (0.001 ** 2)) < 0]
check("the run drives the curve below zero and the readout floors it",
      len(raw_neg) > 0
      and all(abs(r["pumphead"] - head_curve(1, 5, 4, 0.001, r["pumpqt"],
                                             r["pumpspeed"]))
              <= 1e-6 * max(1.0, r["pumphead"])
              for rows in clo.values() for _, r in rows))

# ------------------------------------------------- no esp: nothing printed
NE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NE)
check("no esp: transient converges and prints no pumpOut line",
      transient_solved(nt) and "pumpOut" not in nt.stdout)

# ------------------------------------------------ steady kernel: no pumpOut
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no pumpOut line leaks into the steady report",
      "pumpOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("PUMPOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
