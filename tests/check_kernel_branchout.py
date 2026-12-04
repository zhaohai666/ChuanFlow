#!/usr/bin/env python3
"""Increment 5c-10 (branchout): the branch OUTPUT surface on the 1D kernel.

The OLGA Branch group (output_variables.json, group=Branch) names 100
variables, most of them per-phase contents (GAS*/OIL*/WAT*/LIQ*), accumulated
boundary flows (C*IN/C*OUT/R*IN/R*OUT), hydrate/wax statistics and
temperature extrema. The single-phase incompressible network honestly carries
the committed momentum row's own terms re-read at the report clock: DPBR (the
node-pair drop), DPFBR (the wall law at the committed rate), DPGBR (the
static head rho*g*elevation), DPABR (the pipe's additional charges: the base
valve K term plus the 5.70 convective term), MEANPTBRCT, TOTRHO and TOTMASS.
The row's remaining accounts each have their own line -- an ESP rise on the
pumpOut row, a controller opening on the ctrl row, an SSSV/choke K on its own
row -- and the inertance rho*L/A*(q-qPrev)/dt re-derives from consecutive
frames, so the identity closes from the output alone. The app prints one
`branchOut <pipe> dpbr ... totmass` line per pipe per sample -- a different
first word from every pre-existing line, so all existing parsers stay
byte-identical.

usage: check_kernel_branchout.py <chflow-1d-steady> <chflow-1d-transient>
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


def valve_k_at(k_open, k_closed, cs, ce, os_, oe, t):
    """Mirror of the kernel's valveKAt: ramp, hold, optional ramp back."""
    if cs < 0 or t < cs:
        return k_open
    if t < ce:
        return k_open + (t - cs) / (ce - cs) * (k_closed - k_open)
    if os_ < 0 or t < os_:
        return k_closed
    if t < oe:
        return k_closed + (t - os_) / (oe - os_) * (k_open - k_closed)
    return k_open


RHO = 1000.0
MU = 0.001
G = 9.80665


def churchill_dp(q, length, d, area):
    """Signed Darcy-Weisbach drop with the published Churchill factor
    (roughness 0), the same law the kernel's wall line closes with."""
    if q == 0:
        return 0.0
    u = abs(q) / area
    re = RHO * u * d / MU
    a = (2.457 * math.log(1.0 / ((7.0 / re) ** 0.9))) ** 16
    b = (37530.0 / re) ** 16
    f = 8.0 * ((8.0 / re) ** 12 + 1.0 / (a + b) ** 1.5) ** (1.0 / 12.0)
    dp = f * length / d * 0.5 * RHO * u * u
    return dp if q > 0 else -dp


# ------------------------------------------- two pipes: valved+rise, bare
CASE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 1000; diameter 0.1; elevation 10; valve 20; }
  R { from A; to B; length 1000; diameter 0.1; }
}
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
D = 0.1
AREA = math.pi * D * D / 4.0
tr = run(TRANSIENT, CASE)
check("valved case converges", transient_solved(tr), tr.stdout[-160:])
bo = parse_frames(tr.stdout, "branchOut")
check("every pipe prints one line per frame",
      all(sorted(n for n, _ in rows) == ["P", "R"] for rows in bo.values())
      and len(bo) == 9,
      f"{len(bo)} frames")
pa = parse_node_p(tr.stdout, "A")
pb = parse_node_p(tr.stdout, "B")
qP = parse_pipe_q(tr.stdout, "P")
rowsP = {t: dict(rows)["P"] for t, rows in bo.items()}
rowsR = {t: dict(rows)["R"] for t, rows in bo.items()}
check("DPBR is the same frame's node-pair drop (no new number)",
      all(near(rowsP[t]["dpbr"], pa[t] - pb[t])
          and near(rowsR[t]["dpbr"], pa[t] - pb[t]) for t in bo))
check("DPGBR = rho * g * elevation exactly (and 0 for the flat pipe)",
      all(near(rowsP[t]["dpgbr"], RHO * G * 10.0)
          and near(rowsR[t]["dpgbr"], 0.0) for t in bo))
check("MEANPTBRCT = (p_from + p_to) / 2 on every frame",
      all(near(rowsP[t]["meanptbrct"], (pa[t] + pb[t]) / 2.0) for t in bo))
check("TOTRHO = rho and TOTMASS = rho * A * L (declared geometry)",
      all(near(r["totrho"], RHO) and near(r["totmass"], RHO * AREA * 1000.0)
          for t in bo for _, r in bo[t]))
check("DPFBR = signed Churchill on the same frame's pipe Q line",
      all(near(rowsP[t]["dpfbr"], churchill_dp(qP[t], 1000.0, D, AREA))
          for t in bo))
check("bare pipe: DPABR is exactly zero (no valve, no beta, no controller)",
      all(near(rowsR[t]["dpabr"], 0.0) for t in bo))
check("valved pipe: DPABR = 20 * rho * |Q| Q / (2 A^2) on every frame",
      all(near(rowsP[t]["dpabr"],
               20.0 * RHO * abs(qP[t]) * qP[t] / (2.0 * AREA * AREA))
          for t in bo))
qR = parse_pipe_q(tr.stdout, "R")
seq = sorted(bo)
check("row identity per frame: DPBR-DPGBR-DPFBR-DPABR = rho*L/A * dq/dt",
      all(near(rowsP[tt]["dpbr"] - rowsP[tt]["dpgbr"]
               - rowsP[tt]["dpfbr"] - rowsP[tt]["dpabr"],
               RHO * 1000.0 / AREA * (qP[tt] - qP[tp]) / 0.5, tol=1e-6)
          for tp, tt in zip(seq, seq[1:]))
      and all(near(rowsR[tt]["dpbr"] - rowsR[tt]["dpfbr"],
                   RHO * 1000.0 / AREA * (qR[tt] - qR[tp]) / 0.5, tol=1e-6)
          for tp, tt in zip(seq, seq[1:])))
check("flow direction: positive rate prices positive drops",
      all(qP[t] > 0 and rowsP[t]["dpfbr"] > 0 and rowsP[t]["dpabr"] > 0
          for t in bo if t > 0.0))

# ------------------------------------------- ramp schedule re-read in DPABR
RAMP = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 1000; diameter 0.1; valve 5;
      valveClose { start 2; end 4; closedK 1.0e6; } }
}
time { dt 0.5; endTime 6.0; reportEvery 1; }
"""
rp = run(TRANSIENT, RAMP)
check("ramp case converges", transient_solved(rp), rp.stdout[-160:])
rbo = {t: dict(rows)["P"] for t, rows in parse_frames(rp.stdout, "branchOut").items()}
rP = parse_pipe_q(rp.stdout, "P")
check("DPABR rides the same schedule valveKAt the row used",
      all(near(rbo[t]["dpabr"],
               valve_k_at(5.0, 1.0e6, 2.0, 4.0, -1.0, -1.0, t)
               * RHO * abs(rP[t]) * rP[t] / (2.0 * AREA * AREA))
          for t in rbo))
check("closing the valve collapses the rate (physics anchor: K=1e6 is a"
      " near-shutoff, the residual q balances the drop on the closed K)",
      rP[max(rbo)] < 0.05 * max(rP.values()))

# ------------------------------------------------ steady kernel: no branchOut
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no branchOut line leaks into the steady report",
      "branchOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("BRANCHOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
