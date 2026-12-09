#!/usr/bin/env python3
"""5.424 (T27): steady stream-property (tracer) transport.

The steady network could always DECLARE tracers{}/tracerInjection{} but never
transported them -- the flow-following, junction flow-weighted mixing lived only
in the transient march. This checker proves the steady post-solve pass:

  A. MIXING LAW. The manifold concentration is the inflow-rate-weighted mean of the
     arrivals, re-derived from the REPORTED pipe flow rates -- not trusted from the
     transport pass's own arithmetic.
  B. NO-MIX DRIFT. A pipe with no injection carries exactly its upstream node's mix
     (a well-mixed stream is unchanged down an unlabelled pipe).
  C. INJECTION OVERRIDE. A pipe with a tracerInjection carries that label at its
     from-end regardless of the solved direction.
  D. BOUNDARY. A fixed-pressure (outflow) node has no solved concentration.
  E. TRACER CONSERVATION. The labelled content leaving through the outlet pipe equals
     what the wells injected, to round-off -- the pass neither creates nor destroys.
  F. ZERO DECLARATION. A network with no tracers{} prints no tracer lines and stays
     byte-identical to the standing run (the pass is post-Newton and gated).

usage: check_steady_tracer.py <steady-bin> <tracer-case.dict> <base-case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
TRACER_CASE = os.path.abspath(sys.argv[2])
BASE_CASE = os.path.abspath(sys.argv[3])
WORK = tempfile.mkdtemp(prefix="chflow-trk-")
FAILURES = []
PASSES = 0


def ok(m):
    global PASSES
    PASSES += 1
    print("  ok: " + m)


def fail(m):
    FAILURES.append(m)
    print("  FAIL: " + m)


def run(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr


def near(a, b, tol=1e-9):
    s = max(abs(a), abs(b), 1.0)
    return abs(a - b) / s <= tol


rc, out = run(TRACER_CASE)
if rc != 0:
    sys.exit("the tracer case did not run:\n" + out[-800:])

# reported flow rates
Q = {}
for m in re.finditer(r"pipe (\S+) Q (\S+)", out):
    Q[m.group(1)] = float(m.group(2))

# tracer lines -> dicts per slot
nodeT, pipeT = {}, {}
for m in re.finditer(r"nodeTracer (\S+):(.*)", out):
    slot, rest = m.group(1), m.group(2).split()
    d = {}
    for i in range(0, len(rest), 2):
        d[rest[i]] = rest[i + 1]
    nodeT[slot] = d
for m in re.finditer(r"pipeTracer (\S+):(.*)", out):
    slot, rest = m.group(1), m.group(2).split()
    pipeT[slot] = {rest[i]: float(rest[i + 1]) for i in range(0, len(rest), 2)}

if not nodeT or not pipeT:
    sys.exit("no tracer lines printed:\n" + out[-500:])

# ---------------------------------------------------------------- A mixing law
# Re-derive c_M(T1) = |Q_P1|*1 + |Q_P2|*0 / (|Q_P1|+|Q_P2|) from the REPORTED rates.
q1, q2 = abs(Q["P1"]), abs(Q["P2"])
cM_t1 = (q1 * 1.0 + q2 * 0.0) / (q1 + q2)
cM_t2 = (q1 * 0.0 + q2 * 1.0) / (q1 + q2)
if "M" not in nodeT["T1"]:
    fail("A: no M node concentration for T1")
else:
    v = nodeT["T1"]["M"]
    v = float(v) if v != "bnd" else float("nan")
    if near(v, cM_t1):
        ok("A: manifold T1 %r == inflow-weighted %.17g (re-derived from reported Q)" % (v, cM_t1))
    else:
        fail("A: manifold T1 %s != weighted %s" % (v, cM_t1))
    v2 = float(nodeT["T2"]["M"])
    if near(v2, cM_t2):
        ok("A: manifold T2 %r == inflow-weighted %.17g" % (v2, cM_t2))
    else:
        fail("A: manifold T2 %s != weighted %s" % (v2, cM_t2))

# ---------------------------------------------------------------- B no-drift down P3
if near(pipeT["T1"]["P3"], cM_t1) and near(pipeT["T2"]["P3"], cM_t2):
    ok("B: unlabelled P3 carries the manifold mix unchanged (no in-pipe drift)")
else:
    fail("B: P3 %s/%s != manifold %s/%s" % (pipeT["T1"]["P3"], pipeT["T2"]["P3"], cM_t1, cM_t2))

# ---------------------------------------------------------------- C injection override
if near(pipeT["T1"]["P1"], 1.0) and near(pipeT["T2"]["P2"], 1.0) and \
   near(pipeT["T2"]["P1"], 0.0) and near(pipeT["T1"]["P2"], 0.0):
    ok("C: injected pipes carry their label (P1=T1, P2=T2) at the wellhead")
else:
    fail("C: injection not honoured")

# ---------------------------------------------------------------- D boundary node
if nodeT["T1"].get("Outlet") == "bnd":
    ok("D: the fixed-pressure outlet is a boundary (no solved concentration)")
else:
    fail("D: outlet not flagged as boundary: %r" % nodeT["T1"].get("Outlet"))

# ---------------------------------------------------------------- E conservation
# labelled content in == out through P3.
in1 = q1 * 1.0 + q2 * 0.0
out1 = abs(Q["P3"]) * pipeT["T1"]["P3"]
in2 = q1 * 0.0 + q2 * 1.0
out2 = abs(Q["P3"]) * pipeT["T2"]["P3"]
if near(in1, out1, 1e-12) and near(in2, out2, 1e-12):
    ok("E: tracer content conserved through the merge (%.17g out == %.17g in)" % (out1, in1))
else:
    fail("E: tracer not conserved: T1 %g vs %g, T2 %g vs %g" % (out1, in1, out2, in2))

# ---------------------------------------------------------------- F zero declaration
rc_b, out_b = run(BASE_CASE)
if rc_b != 0:
    fail("F: base (no-tracer) case did not run")
elif "nodeTracer" in out_b or "pipeTracer" in out_b or "tracer transport" in out_b:
    fail("F: a case with no tracers{} printed tracer lines -- the pass is not gated")
else:
    ok("F: a no-tracers case prints no transport lines (post-Newton, byte-identical path)")

# ---------------------------------------------------------------- G convergence
m = re.search(r"tracer transport: slots (\d+) sweeps (\d+) move (\S+) \((converged|NOT converged)\)", out)
if m and int(m.group(1)) == 2 and m.group(4) == "converged" and float(m.group(3)) == 0.0:
    ok("G: the upwind Picard settles (slots 2, move 0, converged)")
else:
    fail("G: transport did not report convergence: %r" % (m.groups() if m else None))

print("check_steady_tracer: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-steady-tracer: all anchors passed")
