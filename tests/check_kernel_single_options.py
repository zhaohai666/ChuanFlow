#!/usr/bin/env python3
"""5.476 (OLGA-keys): SINGLEOPTIONS pressure guard + OPTIONS steadyState/masseq.

Two keys from the OLGA keyword inventory are implemented as honest subsets:
  * SINGLEOPTIONS { minPressure; maxPressure; } -- a SIMULATION-LEVEL pressure
    guard (distinct from the steadyNetworkApp optimization constraints
    minPressure/maxPressure). Both kernels refuse loudly when a solved node
    pressure leaves the declared interval; with bounds that enclose the solve
    the block is a pure check and the trace is byte-identical to its block-free
    twin. Every malformed block is refused at load time.
  * OPTIONS { steadyState ON|OFF; masseqScheme 1STORDER; } -- steadyState ON
    runs the steady hydraulic pre-processor over the plain single-phase
    topology and loads its node pressures / pipe rates as the transient initial
    state (OFF and any undeclared case keep the declared initial state, byte
    for byte); masseqScheme accepts the implemented 1STORDER implicit upwind
    (byte-identical twin) and refuses any other word as a recorded boundary.
    A declared options{} in the steady kernel is refused loudly (the steady
    kernel is already steady and has no time discretisation).

usage: check_kernel_single_options.py <steady> <transient> <case> <plain>
                                      <transient_case> <transient_plain>
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 7:
    raise SystemExit(__doc__)

STEADY, TRANSIENT = sys.argv[1], sys.argv[2]
CASE, PLAIN, TCASE, TPLAIN = sys.argv[3:7]

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(exe, path):
    return subprocess.run([exe, path], capture_output=True, text=True)


def with_tmp(text, fn):
    fd, path = tempfile.mkstemp(suffix=".dict")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(text)
        return fn(path)
    finally:
        os.unlink(path)


def run_text(exe, text):
    return with_tmp(text, lambda p: run(exe, p))


def read(path):
    with open(path) as f:
        return f.read()


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def q_of(stdout, t_target=None):
    """The pipe Q printed on the frame with time t (first frame if None)."""
    cur_t = None
    for raw in stdout.splitlines():
        toks = raw.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "t":
            cur_t = float(toks[1])
        elif toks[0] == "pipe" and toks[1] == "P" and toks[2] == "Q":
            if t_target is None or (cur_t is not None and near(cur_t, t_target, 1e-12)):
                return float(toks[3])
    return None


def expect_fail(name, exe, text, fragments):
    proc = run_text(exe, text)
    err = (proc.stderr + proc.stdout).lower()
    ok = proc.returncode != 0 and all(f.lower() in err for f in fragments)
    check(name, ok, f"rc={proc.returncode} {(proc.stderr or proc.stdout).strip()[-200:]}")


# ---- the canonical steady guard case: inside bounds = pure check twin ----
case_text = read(CASE)
plain_text = read(PLAIN)
tcase_text = read(TCASE)
tplain_text = read(TPLAIN)
p_plain = run(STEADY, PLAIN)
p_case = run(STEADY, CASE)
check("steady canonical case and plain twin both run",
      p_plain.returncode == 0 and p_case.returncode == 0,
      (p_case.stderr + p_plain.stderr)[-200:])
check("steady singleOptions inside bounds is byte-identical to the twin",
      p_plain.returncode == 0 and p_plain.stdout == p_case.stdout)

# ---- steady guard refuses on a crossed bound, and names the node ----
expect_fail("steady guard refuses maxPressure violation",
            STEADY, case_text.replace("maxPressure 1.0e6", "maxPressure 1.0e5"),
            ["singleOptions pressure guard", "node 'A'", "above maxPressure"])
expect_fail("steady guard refuses minPressure violation",
            STEADY, case_text.replace("minPressure 0", "minPressure 6.0e5"),
            ["singleOptions pressure guard", "node 'A'", "below minPressure"])
ok_hi = run_text(STEADY, plain_text + "\nsingleOptions { maxPressure 1.0e6; }\n")
ok_lo = run_text(STEADY, plain_text + "\nsingleOptions { minPressure 0; }\n")
check("steady guard accepts a single-bound block (max only / min only)",
      ok_hi.returncode == 0 and ok_lo.returncode == 0,
      (ok_hi.stderr + ok_lo.stderr)[-200:])

# ---- malformed SINGLEOPTIONS blocks are refused loudly ----
expect_fail("singleOptions unknown key refused",
            STEADY, plain_text + "\nsingleOptions { foo 1; }\n",
            ["singleOptions declares unknown key 'foo'"])
expect_fail("singleOptions empty block refused",
            STEADY, plain_text + "\nsingleOptions { }\n",
            ["singleOptions needs at least one bound"])
expect_fail("singleOptions negative minPressure refused",
            STEADY, plain_text + "\nsingleOptions { minPressure -1; }\n",
            ["minPressure must be non-negative"])
expect_fail("singleOptions non-positive maxPressure refused",
            STEADY, plain_text + "\nsingleOptions { maxPressure 0; }\n",
            ["maxPressure must be positive"])
expect_fail("singleOptions crossed bounds refused",
            STEADY, plain_text + "\nsingleOptions { minPressure 2e5; maxPressure 1e5; }\n",
            ["minPressure is above maxPressure"])

# ---- OPTIONS in the steady kernel is refused loudly ----
expect_fail("steady kernel refuses options{}",
            STEADY, plain_text + "\noptions { steadyState ON; }\n",
            ["options{} carries transient solver keys"])

# ---- transient: canonical steadyState pre-processor vs plain twin ----
tp_plain = run(TRANSIENT, TPLAIN)
tp_case = run(TRANSIENT, TCASE)
check("transient canonical case and plain twin both run",
      tp_plain.returncode == 0 and tp_case.returncode == 0,
      (tp_case.stderr + tp_plain.stderr)[-200:])
# The declared network is a laminar line (Re ~ 10), steady rate dp / R.
R = 128.0 * 0.1 * 1000.0 / (math.pi * 0.02 ** 4)
q_ss = 5.0e5 / R
q0_plain = q_of(tp_plain.stdout, 0.0)
q0_ss = q_of(tp_case.stdout, 0.0)
q1_ss = q_of(tp_case.stdout, 0.05)
check("transient plain twin starts at the declared zero flow",
      q0_plain is not None and q0_plain == 0.0, f"{q0_plain}")
check("options steadyState ON initialises the pipe at the steady rate dp/R",
      q0_ss is not None and near(q0_ss, q_ss, 1e-7), f"{q0_ss} vs {q_ss}")
check("steadyState ON holds the steady rate at the next frame (dQ/dt = 0)",
      q1_ss is not None and near(q1_ss, q_ss, 1e-7), f"{q1_ss}")

# ---- OPTIONS / guard twins and refusals on the transient kernel ----
twin_mass = run_text(TRANSIENT, "options { masseqScheme 1STORDER; }\n" + tplain_text)
check("options masseqScheme 1STORDER is a byte-identical twin",
      twin_mass.returncode == 0 and twin_mass.stdout == tp_plain.stdout)
twin_off = run_text(TRANSIENT, "options { steadyState OFF; masseqScheme 1STORDER; }\n" + tplain_text)
check("options steadyState OFF is a byte-identical twin",
      twin_off.returncode == 0 and twin_off.stdout == tp_plain.stdout)
twin_guard = run_text(TRANSIENT, "singleOptions { minPressure 0; maxPressure 1.0e6; }\n" + tplain_text)
check("transient singleOptions inside bounds is byte-identical to the twin",
      twin_guard.returncode == 0 and twin_guard.stdout == tp_plain.stdout)

expect_fail("transient guard refuses a crossed bound at the first committed step",
            TRANSIENT, "singleOptions { maxPressure 1.0e5; }\n" + tplain_text,
            ["singleOptions pressure guard", "node 'A'", "above maxPressure", "at t="])
expect_fail("options unknown key refused",
            TRANSIENT, "options { foo ON; }\n" + tplain_text,
            ["options declares unknown key 'foo'"])
expect_fail("options masseqScheme higher order is a recorded boundary",
            TRANSIENT, "options { masseqScheme 2NDORDER; }\n" + tplain_text,
            ["masseqScheme '2NDORDER'", "only 1STORDER"])
expect_fail("options steadyState accepts only ON/OFF",
            TRANSIENT, "options { steadyState MAYBE; }\n" + tplain_text,
            ["steadyState 'MAYBE'", "ON or OFF"])
expect_fail("steadyState ON refuses a valve pipe it cannot pre-process",
            TRANSIENT,
            "options { steadyState ON; }\n"
            + tplain_text.replace("elevation 0;", "elevation 0; valve 1.0;"),
            ["steady pre-processor", "valve", "pipe 'P'"])
expect_fail("transient refuses materials{} (steady wall library)",
            TRANSIENT, tplain_text + "\nmaterials { steel { conductivity 45; } }\n",
            ["materials{}", "steadyNetwork"])
expect_fail("transient refuses a pipe-level wall{}",
            TRANSIENT,
            tplain_text.replace("elevation 0;",
                                "elevation 0; wall { power 10; }"),
            ["declares a thermal parameter"])

bad = [(n, note) for n, ok, note in checks if not ok]
for n, ok, note in checks:
    if not ok:
        print("FAIL", n, note)
print(f"singleOptions/options: {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks passed")
if bad:
    sys.exit(1)
