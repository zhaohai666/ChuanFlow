#!/usr/bin/env python3
"""Increment 5c-5 (valveout): the valve OUTPUT surface on the 1D kernel.

The OLGA Valve group (output_variables.json, group=Valve) names 23 variables,
most of them critical-flow, acoustic or temperature readings of a choke-sized
valve in a multiphase line. The single-phase K-row honestly carries its own
hydraulic six: the effective K(t) the committed row used (KV, the kernel's
position reading -- OLGA prices opening/Cv instead and the conversion is a
recorded boundary), GVALVE = rho*|Q|, VALVDP = K*rho*U^2/2, UVALVE = Q/A,
PVALVE (committed upstream node pressure) and ARCH (the bore area K is priced
against). The critical-flow family (GCRIT/UCRIT/WCRIT/ICRIT/NCRITTR), the
noise family (NSA*), the temperature family (TVALVE/TVALVEOUT/TTHRC),
THROATSLIP, VALSCC and the sizing keys (CV/VALVAR/VALVESIZE/VALVOP) have no
counterpart in an incompressible single-phase K-row. The app prints one
`valveOut <pipe> kv ... ...` line per valved pipe per sample -- a different
first word from every pre-existing line, so all existing parsers stay
byte-identical.

usage: check_kernel_valveout.py <chflow-1d-steady> <chflow-1d-transient>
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


def parse_frames(stdout, word, key_index):
    """[{frame_key: value}] in print order, keyed by the frame's `t` line."""
    frames = {}
    t = None
    for raw in stdout.splitlines():
        toks = toks_of(raw)
        if not toks:
            continue
        if toks[0] == "t":
            t = float(toks[1])
        elif toks[0] == word and t is not None:
            frames.setdefault(t, []).append(
                {key_index: toks[1], **kv_of(toks[2:])})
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


def event_table_at(ts, vs, t):
    """Mirror of the kernel's eventTableAt: equal adjacent times are a step,
    at the step instant the AFTER value answers."""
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


RHO = 1000.0
D = 0.1
AREA = math.pi * D * D / 4.0

# ------------------------------------------------ single-cycle ramp schedule
CASE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 100; diameter 0.1;
      valve 5; valveClose { start 2; end 4; closedK 1.0e6; }
      valveOpen { start 8; end 10; } }
  R { from A; to B; length 100; diameter 0.1; }
}
time { dt 0.5; endTime 12.0; reportEvery 2; }
"""
tr = run(TRANSIENT, CASE)
check("valve case converges", transient_solved(tr), tr.stdout[-160:])
vo = parse_frames(tr.stdout, "valveOut", 0)
qs = parse_pipe_q(tr.stdout, "P")
ps = parse_node_p(tr.stdout, "A")
check("one valveOut line per frame, frame set matches the pipe Q frames",
      all(len(rows) == 1 for rows in vo.values())
      and sorted(vo.keys()) == sorted(qs.keys()) and len(vo) == len(qs) == 13,
      f"{len(vo)} frames vs {len(qs)} Q lines")
check("only the valved pipe P prints; the bare pipe R carries no valveOut line",
      all(rows[0][0] == "P" for rows in vo.values()))
f0 = vo[0.0][0]
check("frame 0: open K, pipe at rest, upstream pressure, declared bore",
      near(f0["kv"], 5.0) and near(f0["gvalve"], 0) and near(f0["valvdp"], 0)
      and near(f0["uvalve"], 0) and near(f0["pvalve"], 5e6)
      and near(f0["arch"], AREA),
      str(f0))
check("KV mirrors the K(t) schedule the row used, frame by frame",
      all(near(rows[0]["kv"],
               valve_k_at(5.0, 1.0e6, 2.0, 4.0, 8.0, 10.0, t))
          for t, rows in vo.items()),
      str({t: rows[0]["kv"] for t, rows in vo.items()}))
check("GVALVE = rho * |Q| against the pipe Q line, frame by frame",
      all(near(rows[0]["gvalve"], RHO * abs(qs[t]))
          for t, rows in vo.items()))
check("UVALVE = Q / A against the pipe Q line, frame by frame",
      all(near(rows[0]["uvalve"], qs[t] / AREA) for t, rows in vo.items()))
check("VALVDP = KV * rho * U^2 / 2 identity on every frame",
      all(near(rows[0]["valvdp"],
               rows[0]["kv"] * RHO * rows[0]["uvalve"] ** 2 / 2.0)
          for rows in vo.values()))
check("PVALVE equals the committed upstream node pressure line",
      all(near(rows[0]["pvalve"], ps[t]) for t, rows in vo.items()))
check("closed window holds at 1e6 and chokes the rate far below open flow",
      near(vo[4.0][0]["kv"], 1.0e6) and near(vo[6.0][0]["kv"], 1.0e6)
      and vo[6.0][0]["gvalve"] < 0.01 * max(
          vo[2.0][0]["gvalve"], vo[12.0][0]["gvalve"]),
      f"closed {vo[6.0][0]['gvalve']} vs open {vo[2.0][0]['gvalve']}")
check("open ramp returns KV to the declared open value at the end",
      near(vo[10.0][0]["kv"], 5.0) and near(vo[12.0][0]["kv"], 5.0))

# ------------------------------------------- event table: ramps AND a step
EV_TS = [0.0, 2.0, 4.0, 4.0, 6.0, 8.0]
EV_KS = [20.0, 1.0e6, 1.0e6, 20.0, 20.0, 5.0e5]
EVCASE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  V { from A; to B; length 100; diameter 0.1;
      valveSchedule { events {
        { t 0.0; k 20.0; }
        { t 2.0; k 1.0e6; }
        { t 4.0; k 1.0e6; }
        { t 4.0; k 20.0; }
        { t 6.0; k 20.0; }
        { t 8.0; k 5.0e5; }
      } } }
}
time { dt 0.5; endTime 8.0; reportEvery 1; }
"""
ev = run(TRANSIENT, EVCASE)
check("event-table case converges", transient_solved(ev), ev.stdout[-160:])
evo = parse_frames(ev.stdout, "valveOut", 0)
evq = parse_pipe_q(ev.stdout, "V")
check("event table prices every frame, identities hold throughout",
      len(evo) == len(evq) == 17
      and all(near(rows[0]["kv"], event_table_at(EV_TS, EV_KS, t))
              and near(rows[0]["gvalve"], RHO * abs(evq[t]))
              and near(rows[0]["valvdp"],
                       rows[0]["kv"] * RHO * rows[0]["uvalve"] ** 2 / 2.0)
              for t, rows in evo.items()),
      str({t: rows[0]["kv"] for t, rows in evo.items()}))
check("the step at t = 4 answers with the AFTER value",
      near(evo[4.0][0]["kv"], 20.0) and near(evo[3.0][0]["kv"], 1.0e6))

# ------------------------------------------------- no valve: nothing printed
NV = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.1; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nt = run(TRANSIENT, NV)
check("no valve: transient converges and prints no valveOut line",
      transient_solved(nt) and "valveOut" not in nt.stdout)

# ------------------------------------------- steady kernel: no leak at all
st = run(STEADY, CASE.replace(
    "time { dt 0.5; endTime 12.0; reportEvery 2; }",
    "solve { maxIter 200; tol 1e-10; }"))
check("steady: no valveOut line leaks into the steady report",
      "valveOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("VALVEOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
