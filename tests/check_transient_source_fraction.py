#!/usr/bin/env python3
"""Increment 5.302 (source-fraction): per-entry liquid-fraction booking.

The transient march used to run a node's WHOLE summed source rate through one
node-level fraction account (the last declaration on the node won), so a node
fed by a half-liquid source and a pure-liquid source booked both entries at
the last declared fraction. The fix books the liquid share per entry:

    vL += dt * sum_i( q_i(t) * fraction_i )

and the sourceOut surface prints each entry's GLSOUR through that entry's own
fraction, so the entries' GLSOURs still sum to exactly what transport booked.

The checker pins this from the output alone, re-derived from external mirrors
of the schedules (never the kernel's own latches):

case A  two constant sources on one node, fractions 0.5 and 1.0 (the last
        declaration is the pure one, so the OLD rule would have booked the
        half-liquid entry at 1.0): per-entry GLSOUR, the mass identity, the
        node inventory closure against the same frames' pipe Q and printed
        glsour, and a positive control that the closure against the OLD
        summed-rate-through-last-fraction formula is off by a measurable
        margin (the fix is live, not decoration).

case B  equal-fraction pair vs one merged source of the summed rate: the node
        alpha trajectories agree -- a node whose entries share a fraction
        cannot tell the two accountings apart, which is the byte-level
        regression the whole suite already vouches for, restated here.

case C  a constant source and a single-cycle ramp on one node with different
        fractions: the closure holds frame by frame against the external
        schedule mirror, so the per-step re-sum and the per-entry fraction
        cannot drift apart when the rates move.

usage: check_transient_source_fraction.py <chflow-1d-steady> <chflow-1d-transient>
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


def upwind(q, a_from, a_to):
    """Liquid flux carried from the `from` node to the `to` node: the
    upstream alpha rides the committed rate, sign included."""
    return q * (a_from if q >= 0 else a_to)


RHO = 1000.0
DT = 0.5
VOL = 2.0

# ------------------------------------------------- case A: shared node,
# two constant sources with DIFFERENT fractions. The last declaration is the
# pure one, so the old node-level account would have booked BOTH at 1.0.
CASE_A = """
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
sources {
  S1 { node M; rate 0.01; fraction 0.5; }
  S2 { node M; rate 0.004; fraction 1.0; }
}
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
FRA = {"S1": 0.5, "S2": 1.0}
QRA = {"S1": 0.01, "S2": 0.004}

ta = run(TRANSIENT, CASE_A)
check("case A converges", transient_solved(ta), ta.stdout[-160:])
soa = {t: {n: d for n, d in rows}
       for t, rows in parse_frames(ta.stdout, "sourceOut").items()}
check("case A prints both entries every frame, both on M",
      all(sorted(soa[t]) == ["S1", "S2"]
          and all(d["node"] == "M" for d in soa[t].values())
          for t in soa) and len(soa) == 5,
      f"{len(soa)} frames")
check("case A GLSOUR uses the ENTRY's own fraction (S1: 0.5, not the last "
      "declaration's 1.0)",
      all(near(soa[t][n]["glsour"], RHO * QRA[n] * FRA[n], tol=1e-12)
          for t in soa for n in FRA))
check("case A mass identity closes per entry",
      all(near(d["glsour"] + d["cggsour"], d["gtsour"], tol=1e-12)
          for t in soa for d in soa[t].values()))
nodea = parse_node(ta.stdout)
qPa = parse_pipe_q(ta.stdout, "P")
qRa_ = parse_pipe_q(ta.stdout, "R")
seqa = sorted(soa)
booked_a = lambda t: sum(QRA[n] * FRA[n] for n in FRA)
check("case A inventory closes against the per-entry sum",
      all(near((nodea[tt]["M"][1] - nodea[tp]["M"][1]) * VOL,
               DT * (upwind(qPa[tt], nodea[tp]["A"][1], nodea[tp]["M"][1])
                    - upwind(qRa_[tt], nodea[tp]["M"][1], nodea[tp]["B"][1])
                    + booked_a(tt)), tol=1e-6)
          for tp, tt in zip(seqa, seqa[1:])))
# Positive control: the OLD formula (summed rate through the last declared
# fraction 1.0) must NOT close -- the fix is live, not a relabelling.
old_a = lambda t: sum(QRA[n] for n in FRA) * FRA["S2"]
check("case A old summed-rate-through-last-fraction formula is off "
      "(the two accountings differ measurably)",
      all(abs((nodea[tt]["M"][1] - nodea[tp]["M"][1]) * VOL
              - DT * (upwind(qPa[tt], nodea[tp]["A"][1], nodea[tp]["M"][1])
                      - upwind(qRa_[tt], nodea[tp]["M"][1], nodea[tp]["B"][1])
                      + old_a(tt))) > 1e-4 * DT * 0.014
          for tp, tt in zip(seqa, seqa[1:])))

# ------------------------------------------------- case B: equal fractions
# A node whose entries share a fraction cannot tell per-entry booking from
# the summed-rate account: merged single source vs the pair, same trajectory.
CASE_B_PAIR = """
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
sources {
  S1 { node M; rate 0.01; fraction 0.6; }
  S2 { node M; rate 0.004; fraction 0.6; }
}
time { dt 0.5; endTime 2.0; reportEvery 1; }
"""
CASE_B_MERGED = CASE_B_PAIR.replace(
    "  S1 { node M; rate 0.01; fraction 0.6; }\n"
    "  S2 { node M; rate 0.004; fraction 0.6; }\n",
    "  S1 { node M; rate 0.014; fraction 0.6; }\n")

tb1 = run(TRANSIENT, CASE_B_PAIR)
tb2 = run(TRANSIENT, CASE_B_MERGED)
check("case B both variants converge",
      transient_solved(tb1) and transient_solved(tb2),
      tb1.stdout[-100:] + tb2.stdout[-100:])
nb1, nb2 = parse_node(tb1.stdout), parse_node(tb2.stdout)
check("case B equal fractions: pair and merged source give the same node "
      "trajectory",
      sorted(nb1) == sorted(nb2)
      and all(near(nb1[t]["M"][1], nb2[t]["M"][1], tol=1e-9)
              and near(nb1[t]["M"][0], nb2[t]["M"][0], tol=1e-9)
              for t in nb1))
sob1 = {t: {n: d for n, d in rows}
        for t, rows in parse_frames(tb1.stdout, "sourceOut").items()}
sob2 = {t: {n: d for n, d in rows}
        for t, rows in parse_frames(tb2.stdout, "sourceOut").items()}
check("case B the pair's GLSOURs sum to the merged entry's GLSOUR",
      all(near(sob1[t]["S1"]["glsour"] + sob1[t]["S2"]["glsour"],
               sob2[t]["S1"]["glsour"], tol=1e-9) for t in sob2))

# ------------------------------------------------- case C: constant + ramp
# on one node with different fractions -- the per-step re-sum and the
# per-entry fraction must not drift apart while the rates move.
CASE_C = """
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
sources {
  S1 { node M; rate 0.012; fraction 0.5; }
  S2 { node M; fraction 0.2;
       schedule { openRate 0.02; close { start 1.0; end 2.0; } } }
}
time { dt 0.5; endTime 3.0; reportEvery 1; }
"""
tc = run(TRANSIENT, CASE_C)
check("case C converges", transient_solved(tc), tc.stdout[-160:])
soc = {t: {n: d for n, d in rows}
       for t, rows in parse_frames(tc.stdout, "sourceOut").items()}
mirror_c = lambda t: (0.012 * 0.5
                      + source_rate_at(0.0, 0.02, 1.0, 2.0, -1, -1, t) * 0.2)
check("case C q(t) matches the external schedule mirror per entry",
      all(near(soc[t]["S1"]["q"], 0.012)
          and near(soc[t]["S2"]["q"],
                   source_rate_at(0.0, 0.02, 1.0, 2.0, -1, -1, t))
          for t in soc))
check("case C GLSOUR prices each moving rate by its OWN fraction",
      all(near(soc[t]["S1"]["glsour"], RHO * 0.012 * 0.5, tol=1e-12)
          and near(soc[t]["S2"]["glsour"],
                   RHO * source_rate_at(0.0, 0.02, 1.0, 2.0, -1, -1, t) * 0.2,
                   tol=1e-12)
          for t in soc))
nodec = parse_node(tc.stdout)
qPc = parse_pipe_q(tc.stdout, "P")
qRc = parse_pipe_q(tc.stdout, "R")
seqc = sorted(soc)
check("case C inventory closes against the mirror while the rates move",
      all(near((nodec[tt]["M"][1] - nodec[tp]["M"][1]) * VOL,
               DT * (upwind(qPc[tt], nodec[tp]["A"][1], nodec[tp]["M"][1])
                    - upwind(qRc[tt], nodec[tp]["M"][1], nodec[tp]["B"][1])
                    + mirror_c(tt)), tol=1e-6)
          for tp, tt in zip(seqc, seqc[1:])))

# ------------------------------------------------- default fraction is 1
CASE_D = CASE_A.replace("S1 { node M; rate 0.01; fraction 0.5; }",
                        "S1 { node M; rate 0.01; }")
td = run(TRANSIENT, CASE_D)
sod = {t: {n: d for n, d in rows}
       for t, rows in parse_frames(td.stdout, "sourceOut").items()}
check("undeclared fraction defaults to pure liquid (GLSOUR = GTSOUR)",
      transient_solved(td)
      and all(near(d["glsour"], d["gtsour"], tol=1e-12)
              for t in sod for d in sod[t].values()))

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("SOURCE-FRACTION VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
