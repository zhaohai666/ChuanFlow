#!/usr/bin/env python3
"""Increment 5c-12 (sourceout): the Source OUTPUT surface on the 1D kernel.

The OLGA Source group (output_variables.json, group=Source) names 38
variables, most of them standard-volume splits (Q*STSOUR and their ACCQ*
integrals), per-phase oil/water mass rates, tracer, enthalpy/temperature,
flow-pressure derivatives and composition fractions. The single-phase
transient network honestly carries the declared source's own rate account:
the schedule re-read at the report clock (the same value step() priced the
transport with -- no new latch), through the one fluid density and the
declared liquid fraction:
  q        = rate(t_)   (the declared volumetric injection, echoed)
  GTSOUR   = rho * q
  GLSOUR   = rho * q * fraction
  CGGSOUR  = GTSOUR - GLSOUR
  PTSOUR   = p at the target node (the same frame's `node` line p)
The app prints one `sourceOut <name> node <n> q ... ptsour ...` line per
declared source per sample -- a distinct first word, so every pre-existing
parser stays byte-identical, and a case with no sources prints nothing new.
The checker pins the mass identities frame by frame, re-derives q(t) from
external mirrors of both schedule kinds (the single-cycle ramp and the
multi-segment event table, steps included), closes the node inventory
change against the printed glsour values and the same frames' pipe Q, and
shows the untouched surface: no sources, no lines; steady, no leak.

usage: check_kernel_sourceout.py <chflow-1d-steady> <chflow-1d-transient>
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


def parse_node(stdout):
    """{t: {node: (p, alpha)}} from the pre-existing node line."""
    out = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[0] == "node" and len(toks) >= 8 and t is not None:
            out.setdefault(t, {})[toks[1]] = (float(toks[3]), float(toks[5]))
    return out


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def valve_k_at(k_open, k_closed, cs, ce, os_, oe, t):
    """Mirror of the kernel's valveKAt (the ramp sourceRateAt delegates to)."""
    if cs < 0 or t < cs:
        return k_open
    if t < ce:
        return k_open + (t - cs) / (ce - cs) * (k_closed - k_open)
    if os_ < 0 or t < os_:
        return k_closed
    if t < oe:
        return k_closed + (t - os_) / (oe - os_) * (k_open - k_closed)
    return k_open


def source_rate_at(rate, open_rate, start, end, reopen_start, reopen_end, t):
    """Mirror of the kernel's sourceRateAt: off before start, ramp to
    openRate, hold, optional ramp back; start < 0 = the constant rate."""
    if start < 0:
        return rate
    return valve_k_at(0.0, open_rate, start, end, reopen_start, reopen_end, t)


def event_table_at(ts, vs, t):
    """Mirror of the kernel's eventTableAt: piecewise linear, equal adjacent
    times are a STEP (the after value), clamped outside the ends."""
    if t < ts[0]:
        return vs[0]
    if t >= ts[-1]:
        return vs[-1]
    hi = 0
    while hi < len(ts) and ts[hi] <= t:
        hi += 1
    lo = hi - 1
    span = ts[hi] - ts[lo]
    if not span > 0:
        return vs[hi]
    return vs[lo] + (t - ts[lo]) / span * (vs[hi] - vs[lo])


def upwind(q, a_from, a_to):
    """Liquid flux carried from the `from` node to the `to` node: the
    upstream alpha rides the committed rate, sign included."""
    return q * (a_from if q >= 0 else a_to)


RHO = 1000.0

# --------------------------------- one constant source on M, one ramp on N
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
sources {
  S1 { node M; rate 0.01; fraction 0.5; }
  S2 { node N; fraction 1.0;
       schedule { openRate 0.02; close { start 1.0; end 2.0; }
                  open { start 3.0; end 4.0; } } }
}
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
FRAC = {"S1": 0.5, "S2": 1.0}
NODE_OF = {"S1": "M", "S2": "N"}
VOL = {"M": 2.0, "N": 1.0}

tr = run(TRANSIENT, CASE)
check("case converges", transient_solved(tr), tr.stdout[-160:])
so = parse_frames(tr.stdout, "sourceOut")
check("one line per declared source per frame",
      all(sorted(n for n, _ in rows) == ["S1", "S2"]
          for rows in so.values())
      and len(so) == 9,
      f"{len(so)} frames")
rows = {t: {n: d for n, d in so[t]} for t in so}
check("each line names its target node",
      all(d["node"] == NODE_OF[n] for t in so for n, d in rows[t].items()))
check("GTSOUR = rho * q on every frame",
      all(near(d["gtsour"], RHO * d["q"], tol=1e-12)
          for t in so for d in rows[t].values()))
check("GLSOUR = GTSOUR * declared fraction on every frame",
      all(near(d["glsour"], d["gtsour"] * FRAC[n], tol=1e-12)
          for t in so for n, d in rows[t].items()))
check("mass identity closes: GTSOUR = GLSOUR + CGGSOUR every frame",
      all(near(d["glsour"] + d["cggsour"], d["gtsour"], tol=1e-12)
          for t in so for d in rows[t].values()))
check("unscheduled source: q is the constant declared rate",
      all(near(rows[t]["S1"]["q"], 0.01) for t in so))
check("ramped source: q(t) equals the external ramp mirror",
      all(near(rows[t]["S2"]["q"],
               source_rate_at(0.0, 0.02, 1.0, 2.0, 3.0, 4.0, t))
          for t in so))
node = parse_node(tr.stdout)
check("PTSOUR is the same frame's node-line p of the target",
      all(near(rows[t][n]["ptsour"], node[t][NODE_OF[n]][0])
          for t in so for n in FRAC))

# conservation: the node inventory change closes against the same frames'
# pipe Q (upwind) plus the printed glsour values -- the source line is the
# transport's own rate account, so the two cannot disagree.
qP = parse_pipe_q(tr.stdout, "P")
qR = parse_pipe_q(tr.stdout, "R")
qT = parse_pipe_q(tr.stdout, "T")
seq = sorted(so)
check("conservation per frame (source node M): d(vL) = dt*(in - out + gl/rho)",
      all(near((node[tt]["M"][1] - node[tp]["M"][1]) * VOL["M"],
               0.5 * (upwind(qP[tt], node[tp]["A"][1], node[tp]["M"][1])
                      - upwind(qR[tt], node[tp]["M"][1], node[tp]["B"][1])
                      - upwind(qT[tt], node[tp]["M"][1], node[tp]["N"][1])
                      + rows[tt]["S1"]["glsour"] / RHO), tol=1e-6)
          for tp, tt in zip(seq, seq[1:])))
check("conservation per frame (source node N): d(vL) = dt*(in + gl/rho)",
      all(near((node[tt]["N"][1] - node[tp]["N"][1]) * VOL["N"],
               0.5 * (upwind(qT[tt], node[tp]["M"][1], node[tp]["N"][1])
                      + rows[tt]["S2"]["glsour"] / RHO), tol=1e-6)
          for tp, tt in zip(seq, seq[1:])))

# ------------------------------------------- multi-segment event table
SCHED = """
fluid { rho 1000; mu 0.001; }
nodes {
  A { fixedPressure 5e6; volume 1.0; }
  M { volume 2.0; bulkModulus 2e9; pressure 3e6; liquidFraction 0.8; }
  B { fixedPressure 1e6; volume 1.0; }
}
pipes {
  P { from A; to M; length 1000; diameter 0.1; }
  R { from M; to B; length 1000; diameter 0.1; }
}
sourceSchedule { node M; events {
  e0 { t 0.0; rate 0.0; }
  e1 { t 1.0; rate 0.03; }
  e2 { t 2.0; rate 0.03; }
  e3 { t 2.0; rate 0.005; }
  e4 { t 3.0; rate 0.005; }
} }
time { dt 0.5; endTime 4.0; reportEvery 1; }
"""
TS = [0.0, 1.0, 2.0, 2.0, 3.0]
VS = [0.0, 0.03, 0.03, 0.005, 0.005]
sr = run(TRANSIENT, SCHED)
check("sourceSchedule case converges", transient_solved(sr), sr.stdout[-160:])
srows = {t: {n: d for n, d in sr_frames}
         for t, sr_frames in parse_frames(sr.stdout, "sourceOut").items()}
check("schedule entry prints one line named after its target node",
      all(sorted(srows[t]) == ["M"] for t in srows))
check("q(t) equals the external event-table mirror (step included)",
      all(near(srows[t]["M"]["q"], event_table_at(TS, VS, t))
          for t in srows))
check("pure-liquid schedule: CGGSOUR is exactly zero, GTSOUR = GLSOUR",
      all(srows[t]["M"]["cggsour"] == 0.0
          and near(srows[t]["M"]["glsour"], srows[t]["M"]["gtsour"])
          for t in srows))

# ------------------------------------- no sources: the surface stays silent
PLAIN = """
fluid { rho 1000; mu 0.001; }
nodes {
  A { fixedPressure 5e6; volume 1.0; }
  B { fixedPressure 1e6; volume 1.0; }
}
pipes { P { from A; to B; length 1000; diameter 0.1; } }
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
pr = run(TRANSIENT, PLAIN)
check("undeclared case prints no sourceOut line",
      transient_solved(pr) and "sourceOut" not in pr.stdout)

# ------------------------------------------------ steady kernel: no leak
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 4.0; reportEvery 1; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no sourceOut line leaks into the steady report",
      "sourceOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("SOURCEOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
