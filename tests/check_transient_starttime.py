#!/usr/bin/env python3
"""5.307: OLGA INTEGRATION's STARTTIME -- the march clock starts on a
declared time instead of zero. The span walked is endTime - startTime, every
schedule (valve K(t), the 5.306 clamp tables) reads the ABSOLUTE clock, and
elapsed-time readouts (the pig's TSINCELAUNCH, UPIG_AVRG) measure from
startTime, not from zero. Absent (or 0), the march is 5.66's bit for bit.

Variants (dt = 2^-9 so every clock value is exact in binary and the twins
compare byte for byte, not approximately):

  V1  the keyless base: the trace is 5.66's, no startTime line is printed.
  V2  `startTime 0`: byte-identical to V1, announcement included.
  V3  the offset twin: [0.25, 0.5] rides the same h-sequence as [0, 0.25],
      so the state rows are byte-identical and the t rows differ by exactly
      0.25 -- the offset moves the clock labels, not the physics.
  V4  the absolute-clock table: a valveSchedule step at 0.5 with
      startTime 0.25 IS a step at 0.25 with startTime 0 (the table holds on
      wall-clock time, so shifting the start shifts what the march sees).
  V5  adaptive + the 5.306 clamp table on the absolute clock: the ceiling
      steps 0.05 -> 0.004 at t 0.35 of the table, read at the start clock of
      the step it governs, the march starting at 0.2.
  V6  the pig's elapsed origin: TSINCELAUNCH and UPIG_AVRG of the run
      [0.25, 0.5] are byte-identical to [0, 0.25]'s -- the pig launched at
      startTime has zero age there, not 0.25.

plus the refusals: a negative startTime, one at endTime and one past it.

usage: check_transient_starttime.py <solver> <case>
"""
import bisect
import math
import os
import re
import subprocess
import sys
import tempfile

SOLVER = sys.argv[1]
CASE = sys.argv[2]

RHO = 850.0
MU = 0.1
P_A, P_B = 2.0e5, 1.0e5
SRC = 1.0e-4
VOL_M = 0.02
K_M = 1.0e8
L, D = 5.0, 0.01
AREA = math.pi * D * D / 4.0
DT = 0.001953125  # 2^-9, exact in binary

failures = []


def require(cond, what):
    if cond:
        print("ok:  ", what)
    else:
        print("FAIL:", what)
        failures.append(what)


def rel(a, b):
    scale = max(abs(a), abs(b))
    return abs(a - b) / scale if scale > 0 else 0.0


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


def parse(out):
    ts, ps, qs = [], {}, {}
    pigrows = []
    cur_t = None
    for line in out.splitlines():
        m = re.search(r"\[chflow\] t ([-\d.eE+]+)", line)
        if m:
            cur_t = float(m.group(1))
            ts.append(cur_t)
            continue
        m = re.search(r"\[chflow\] node (\w+) p ([-\d.eE+]+) alpha ([-\d.eE+]+)",
                      line)
        if m and cur_t is not None:
            ps.setdefault(m.group(1), []).append(line.strip())
            continue
        m = re.search(r"\[chflow\] pipe (\w+) Q ([-\d.eE+]+)", line)
        if m and cur_t is not None:
            qs.setdefault(m.group(1), []).append(line.strip())
            continue
        m = re.search(r"\[chflow\] pigOut (\w+) (.*)", line)
        if m:
            pigrows.append(line.strip())
    steps = None
    m = re.search(r"steps=(\d+)", out)
    if m:
        steps = int(m.group(1))
    return ts, ps, qs, pigrows, steps


def state_rows(ps, qs, pigrows):
    """Every printed row except the t stamps -- the physics, without the
    clock labels."""
    rows = []
    for k in sorted(ps):
        rows.extend(ps[k])
    for k in sorted(qs):
        rows.extend(qs[k])
    rows.extend(pigrows)
    return rows


def sub_time(text, time_block):
    """Replace the top-level time{...} block (balanced braces)."""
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


FILL = "Fill  { from A; to M; length 5; diameter 0.01; }"


def sub_fill(text, body):
    return text.replace(FILL, "Fill\n    {\n        from A; to M; length 5; "
                              "diameter 0.01;\n" + body + "\n    }")


BASE = open(CASE).read()

# ---- V1: the keyless base is 5.66's trace ---------------------------------
v1_text = sub_time(BASE, f"dt {DT};\n    endTime 0.25;\n    reportEvery 1;")
rc, out1 = run_case(v1_text)
require(rc == 0, f"V1 ran (rc={rc})")
require("transient startTime" not in out1,
        "V1: no startTime line without the key")
ts1, ps1, qs1, _, steps1 = parse(out1)
require(ts1 and abs(ts1[0]) < 1e-15, "V1: the clock starts at 0")
require(abs(ts1[-1] - 0.25) < 1e-12, "V1: the clock ends at endTime")

# ---- V2: startTime 0 is the keyless case byte for byte --------------------
rc, out2 = run_case(sub_time(v1_text,
                             f"dt {DT};\n    endTime 0.25;\n    reportEvery 1;"
                             f"\n    startTime 0;"))
require(rc == 0, f"V2 ran (rc={rc})")
require(out2 == out1, "V2: `startTime 0` is byte-identical to the keyless "
                      "case, announcement included")

# ---- V3: the offset twin -- labels move, physics does not -----------------
rc, outA = run_case(sub_time(BASE, f"dt {DT};\n    endTime 0.25;"
                                  f"\n    reportEvery 1;"))
require(rc == 0, f"V3 twin ran (rc={rc})")
rc, outB = run_case(sub_time(BASE, f"dt {DT};\n    endTime 0.5;"
                                  f"\n    reportEvery 1;\n    startTime 0.25;"))
require(rc == 0, f"V3 offset ran (rc={rc})")
require("transient startTime: 0.25" in outB,
        "V3: the offset is announced")
tsA, psA, qsA, pigA, stepsA = parse(outA)
tsB, psB, qsB, pigB, stepsB = parse(outB)
require(stepsA == stepsB == 128,
        f"V3: both spans are 128 steps (got {stepsA}, {stepsB})")
require(all(b - a == 0.25 for a, b in zip(tsA, tsB)),
        "V3: every t row is shifted by exactly startTime")
require(state_rows(psB, qsB, pigB) == state_rows(psA, qsA, pigA),
        "V3: the state rows are byte-identical -- the offset moves the "
        "clock labels, not the physics")

# ---- V4: the valve table holds on the absolute clock ----------------------
VALVE = ("        valveSchedule\n        {\n            events\n"
         "            {\n                { t 0; k 20; }\n"
         "                { t {step}; k 20; }\n"
         "                { t {step}; k 1.0e12; }\n"
         "            }\n        }")


def valve_at(step):
    return VALVE.replace("{step}", str(step))


rc, outA = run_case(sub_time(sub_fill(BASE, valve_at(0.25)),
                             f"dt {DT};\n    endTime 0.5;\n    reportEvery 1;"))
require(rc == 0, f"V4 wall-clock ran (rc={rc})")
rc, outB = run_case(sub_time(sub_fill(BASE, valve_at(0.5)),
                             f"dt {DT};\n    endTime 0.75;\n    reportEvery 1;"
                             f"\n    startTime 0.25;"))
require(rc == 0, f"V4 shifted ran (rc={rc})")
tsA, psA, qsA, pigA, stepsA = parse(outA)
tsB, psB, qsB, pigB, stepsB = parse(outB)
require(stepsA == stepsB, f"V4: equal step counts ({stepsA} = {stepsB})")
require(all(b - a == 0.25 for a, b in zip(tsA, tsB)),
        "V4: the t rows differ by exactly startTime")
require(state_rows(psB, qsB, pigB) == state_rows(psA, qsA, pigA),
        "V4: a step at 0.5 with startTime 0.25 IS a step at 0.25 with "
        "startTime 0 -- the table holds on the absolute clock")
# the step really fired: the flow after it is orders of magnitude below the
# flow before (K 20 -> 1e12 chokes Fill)
qA = [float(re.search(r"Q ([-\d.eE+]+)", r).group(1)) for r in qsA["Fill"]]
cut = len(qA) // 2
require(abs(qA[-1]) < 1e-3 * abs(qA[1]),
        "V4: the valve step choked Fill (the twin has the same rows, so it "
        "proves the table was read where it says)")

# ---- V5: the 5.306 clamp table on the absolute clock ----------------------
MAXT = ([0.2, 0.35, 0.35], [0.05, 0.05, 0.004])
v5_text = sub_time(BASE, f"dt 0.002;\n    endTime 0.5;\n    reportEvery 1;"
                         f"\n    startTime 0.2;\n    cfl 0.8;\n"
                         f"    dtMin 0.0005;\n    dtMax 0.05;\n"
                         f"    dtMaxSchedule\n    {{\n        events\n"
                         f"        {{\n            e1 {{ t 0.2; value 0.05; }}"
                         f"\n            e2 {{ t 0.35; value 0.05; }}"
                         f"\n            e3 {{ t 0.35; value 0.004; }}"
                         f"\n        }}\n    }};")
rc, out5 = run_case(v5_text)
require(rc == 0, f"V5 ran (rc={rc})")
require("transient startTime: 0.2" in out5, "V5: the start is announced")
require("transient dt schedule: maxDt 3 points minDt 0 points" in out5,
        "V5: the table is announced")
ts5, _, _, _, steps5 = parse(out5)
require(steps5 == len(ts5) - 1, "V5: steps equals the number of t rows")
require(abs(ts5[0] - 0.2) < 1e-15 and abs(ts5[-1] - 0.5) < 1e-12,
        "V5: the march runs [0.2, 0.5]")
hs5 = [b - a for a, b in zip(ts5, ts5[1:])]
ok = abs(hs5[0] - 0.002) < 1e-12
for h, t in zip(hs5[1:-1], ts5[1:-1]):
    hi = 0.05 if t < 0.35 else 0.004
    if rel(h, hi) > 1e-9:
        ok = False
        break
require(ok, "V5: every interior step after the first rides hi(t) of the "
            "table read on the absolute clock")
pre = [h for t, h in zip(ts5[1:-1], hs5[1:-1]) if t < 0.35]
post = [h for t, h in zip(ts5[1:-1], hs5[1:-1]) if t >= 0.35]
require(all(abs(h - 0.05) < 1e-12 for h in pre) and
        all(abs(h - 0.004) < 1e-12 for h in post) and pre and post,
        f"V5: the ceiling steps 0.05 -> 0.004 at the table's 0.35 "
        f"(pre {len(pre)}, post {len(post)})")

# ---- V6: the pig's elapsed origin ------------------------------------------
PIG = ("        pigging\n        {\n            startX 0.5;\n"
       "            endX 4.5;\n            u0 0.02;\n"
       "            blockage 0.8;\n            pushEfficiency 0.35;\n"
       "            frontCapacity 0.9;\n            liquidFraction 0.9;\n"
       "        }")
rc, outA = run_case(sub_time(sub_fill(BASE, PIG),
                             f"dt {DT};\n    endTime 0.25;\n    reportEvery 1;"))
require(rc == 0, f"V6 base ran (rc={rc})")
rc, outB = run_case(sub_time(sub_fill(BASE, PIG),
                             f"dt {DT};\n    endTime 0.5;\n    reportEvery 1;"
                             f"\n    startTime 0.25;"))
require(rc == 0, f"V6 offset ran (rc={rc})")
tsA, psA, qsA, pigA, stepsA = parse(outA)
tsB, psB, qsB, pigB, stepsB = parse(outB)
require(pigA and len(pigA) == len(pigB),
        f"V6: both runs print the pig rows ({len(pigA)} = {len(pigB)})")
require(pigB == pigA,
        "V6: TSINCELAUNCH and UPIG_AVRG of [0.25, 0.5] are byte-identical "
        "to [0, 0.25]'s -- the pig launched at startTime has zero age there")
require(all(b - a == 0.25 for a, b in zip(tsA, tsB)),
        "V6: the t rows differ by exactly startTime")
tl = [float(re.search(r"tlaunched ([-\d.eE+]+)", r).group(1)) for r in pigA]
require(abs(tl[0]) < 1e-15 and abs(tl[-1] - 0.25) < 1e-12,
        "V6: tlaunched spans [0, 0.25] in both frames")

# ---- refusals ---------------------------------------------------------------
def refuses(time_block, what):
    rc, out = run_case(sub_time(BASE, time_block))
    require(rc != 0, f"refused: {what}")


refuses(f"dt {DT};\n    endTime 0.25;\n    startTime -0.1;",
        "a negative startTime")
refuses(f"dt {DT};\n    endTime 0.25;\n    startTime 0.25;",
        "a startTime at endTime")
refuses(f"dt {DT};\n    endTime 0.25;\n    startTime 0.3;",
        "a startTime past endTime")

print()
if failures:
    print(f"FAILED: {len(failures)} criteria")
    for f in failures:
        print("  -", f)
    sys.exit(1)
print("all criteria passed")
