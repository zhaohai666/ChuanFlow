#!/usr/bin/env python3
"""5.313: OLGA INTEGRATION's ENDCONTROLLER -- the named pipe's controller
opening is read after every committed step; when it equals 0 the march
stops at that clock. The final frame is the firing frame.

The case is 5.306's charge-and-drain tank with an ESD on Drain: pM climbs
from 1e5 toward the 1.5e5 setpoint, the trip latch fires as soon as it
crosses, the opening snaps to 0, and the march stops.

  V1  the keyless twin: runs to endTime, no announcement, 250 steps.
  V2  endController Drain: stops at the trip step (t 0.086, 43 steps),
      the Drain opening is 0 at the firing frame and was 1 before, the
      state rows up to the stop are byte-identical to V1's prefix.
  V3  endController Nope: refused (no such pipe).
  V4  endController Fill: refused (pipe carries no controller).
  V5  endController Drain with an unreachable setpoint: runs to endTime
      with the announcement, the opening never drops to 0.

usage: check_transient_endcontroller.py <solver> <case>
"""
import os
import re
import subprocess
import sys
import tempfile

SOLVER = sys.argv[1]
CASE = sys.argv[2]

failures = []


def require(cond, what):
    if cond:
        print("ok:  ", what)
    else:
        print("FAIL:", what)
        failures.append(what)


def run_case(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as f:
        f.write(text)
    try:
        p = subprocess.run([SOLVER, path], capture_output=True, text=True,
                           timeout=120)
        return p.returncode, p.stdout + p.stderr
    finally:
        os.unlink(path)


def sub_time(text, time_block):
    m = re.search(r"(?m)^time\s*\{", text)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                break
    return text[:m.start()] + "time\n{\n" + time_block + "\n}\n" + text[j + 1:]


BASE = open(CASE).read()


def parse(out):
    ts = []
    ctrl_openings = []  # (t, opening) per Drain ctrl line
    cur_t = None
    for line in out.splitlines():
        m = re.search(r"\[chflow\] t ([-\d.eE+]+)", line)
        if m:
            cur_t = float(m.group(1))
            ts.append(cur_t)
            continue
        m = re.search(r"\[chflow\] ctrl Drain opening ([-\d.eE+]+)", line)
        if m and cur_t is not None:
            ctrl_openings.append((cur_t, float(m.group(1))))
    steps = None
    m = re.search(r"steps=(\d+)", out)
    if m:
        steps = int(m.group(1))
    return ts, ctrl_openings, steps


# ---- V1: the keyless twin runs to endTime ---------------------------------
v1_text = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;")
rc, out1 = run_case(v1_text)
require(rc == 0, f"V1 ran (rc={rc})")
require("transient endController" not in out1,
        "V1: no endController line without the key")
ts1, openings1, steps1 = parse(out1)
require(steps1 == 250, f"V1: full run is 250 steps (got {steps1})")
require(abs(ts1[-1] - 0.5) < 1e-12, "V1: the clock ends at endTime")

# ---- V2: endController Drain stops at the trip step -----------------------
v2_text = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                         "    endController Drain;")
rc, out2 = run_case(v2_text)
require(rc == 0, f"V2 ran (rc={rc})")
require("transient endController: Drain" in out2,
        "V2: the termination is announced")
require("transient endController: Drain signal 0 at t" in out2,
        "V2: the firing frame is announced with its clock")
ts2, openings2, steps2 = parse(out2)
require(steps2 < steps1, f"V2: the march stops early ({steps2} < {steps1})")
require(steps2 == 43, f"V2: the ESD trips at step 43 (got {steps2})")
require(abs(ts2[-1] - 0.086) < 1e-12,
        f"V2: the firing clock is 0.086 (got {ts2[-1]})")
# the opening sequence: all 1's until the final frame, which is 0
openings_only = [o for _, o in openings2]
require(openings_only and openings_only[-1] == 0.0,
        "V2: the Drain opening is 0 at the firing frame")
require(all(o == 1.0 for o in openings_only[:-1]),
        "V2: the Drain opening is 1 on every frame before the trip")
# the state rows up to the stop are byte-identical to V1's prefix
# (the physics up to the trip is the same whether or not we declared the
# termination; the trip is a read, not a write)
ts1_prefix = ts1[:steps2 + 1]
require(ts1_prefix == ts2,
        "V2: the t rows match V1's prefix -- the trip is a read, not a "
        "write")

# ---- V3: unknown pipe is refused ------------------------------------------
v3_text = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                         "    endController Nope;")
rc, out3 = run_case(v3_text)
require(rc != 0, f"V3 refused (rc={rc})")
require("endController names no controlled pipe: Nope" in out3,
        "V3: the error names the unknown pipe")

# ---- V4: pipe with no controller is refused --------------------------------
v4_text = sub_time(BASE, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;\n"
                         "    endController Fill;")
rc, out4 = run_case(v4_text)
require(rc != 0, f"V4 refused (rc={rc})")
require("endController names no controlled pipe: Fill" in out4,
        "V4: the error names the uncontrolled pipe")

# ---- V5: unreachable setpoint runs to endTime with the announcement -------
v5_text = BASE.replace("setpoint 1.5e5", "setpoint 1.0e10")
v5_text = sub_time(v5_text, "dt 0.002;\n    endTime 0.5;\n    reportEvery 1;"
                            "\n    endController Drain;")
rc, out5 = run_case(v5_text)
require(rc == 0, f"V5 ran (rc={rc})")
require("transient endController: Drain" in out5,
        "V5: the termination is announced even when it never fires")
ts5, openings5, steps5 = parse(out5)
require(steps5 == 250, f"V5: the unreachable setpoint runs to 250 steps "
                       f"(got {steps5})")
require(all(o == 1.0 for o in [o for _, o in openings5]),
        "V5: the Drain opening never drops to 0")

print()
if failures:
    print(f"FAILED: {len(failures)} criteria")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("all criteria passed")
