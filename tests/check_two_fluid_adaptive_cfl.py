#!/usr/bin/env python3
"""5.689 verification: opt-in explicit Godunov CFL-adaptive time step.

The two-fluid app reads `time { cfl; dtMin; dtMax; }`.  With cfl present,
the declared dt is only the first step; after every committed step the next
dt is clamp(cfl * dx_min / max|dF/dalpha|, dtMin, dtMax), and the last step
is clipped to endTime.  Without cfl (or with dtMin/dtMax alone) the fixed
step path is unchanged and the malformed declarations refuse loudly.
"""
import re
import subprocess
import sys
from pathlib import Path

EXE = sys.argv[1]
ROOT = Path(__file__).resolve().parent
TMP = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("/tmp/twoFluidAdaptiveTmp")
TMP.mkdir(parents=True, exist_ok=True)

checks = 0
failures = []
def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        failures.append(name + ((" | " + str(detail)) if detail else ""))
        print("FAIL:", name, "|", detail)

def run(path):
    p = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr

def times(text):
    return [float(m.group(1)) for m in
            re.finditer(r"^\[chflow\] t (\S+) vm ", text, re.M)]

def solved_steps(text):
    m = re.search(r"twoFluid solved: steps=(\d+)", text)
    return int(m.group(1)) if m else None

def replace_time(text, block):
    i = text.index("time {")
    j = text.index("\n", i)
    return text[:i] + block + text[j:]

shut0 = (ROOT / "cases/twoFluidShutInAlias/case.dict").read_text()
six0 = (ROOT / "cases/twoFluidSixEquation/case.dict").read_text()

# 1. baseline fixed path untouched (absent cfl): endTime=2 of the shut-in
#    deck with reportEvery 1 is exactly 9 frames at t=0,0.25,...2.
fixed = TMP / "fixed.dict"
fixed.write_text(replace_time(shut0,
    "time { dt 0.25; endTime 2.0; reportEvery 1; }"))
rc, out = run(fixed)
ts = times(out)
ok("fixed twin exits 0", rc == 0, rc)
ok("fixed twin has 9 frames ending at 2.0",
   len(ts) == 9 and abs(ts[-1] - 2.0) < 1e-12 and
   all(abs((ts[k] - ts[k - 1]) - 0.25) < 1e-12 for k in range(1, 9)), ts)

# 2. dtMax clamp arm: first step is declared dt(0.25), then 1.0, final clip .75
ad = TMP / "adaptive_max.dict"
ad.write_text(replace_time(shut0,
    "time { dt 0.25; endTime 2.0; reportEvery 1; cfl 0.5;"
    " dtMin 1e-4; dtMax 1.0; }"))
rc, out = run(ad)
ts = times(out)
ok("adaptive dtMax arm exits 0", rc == 0, rc)
ok("adaptive dtMax arm first step is declared dt 0.25",
   len(ts) >= 2 and abs(ts[1] - 0.25) < 1e-12, ts)
ok("adaptive dtMax arm clamps subsequent steps to 1.0 and clips endTime",
   len(ts) == 4 and all(abs(a - b) < 1e-12 for a, b in
                        zip(ts, [0.0, 0.25, 1.25, 2.0])), ts)
ok("adaptive dtMax arm reports steps=3", solved_steps(out) == 3,
   solved_steps(out))
ok("adaptive dtMax final frame lands at endTime",
   abs(float(re.findall(r"^\[chflow\] t (\S+) vm ", out, re.M)[-1]) - 2.0)
   < 1e-12)

# 3. cfl-limited arm on the six-equation deck: first 0.005, then dtMax
#    0.02 until the clipped 0.015 last step (11 steps total).
ad6 = TMP / "adaptive_six.dict"
ad6.write_text(replace_time(six0,
    "time { dt 0.005; endTime 0.2; reportEvery 1; cfl 0.8;"
    " dtMin 0.0005; dtMax 0.02; }"))
rc, out = run(ad6)
ts = times(out)
dts = [ts[k] - ts[k - 1] for k in range(1, len(ts))]
ok("adaptive six-equation arm exits 0", rc == 0, rc)
ok("adaptive six-equation last dt is clipped to endTime",
   abs(ts[-1] - 0.2) < 1e-12 and abs(dts[-1] - 0.015) < 1e-12,
   (ts, dts))
ok("adaptive six-equation later steps obey dtMax",
   len(dts) >= 2 and all(d <= 0.02 + 1e-12 for d in dts[1:]), dts)
ok("adaptive six-equation first step is declared dt",
   len(dts) >= 1 and abs(dts[0] - 0.005) < 1e-12, dts)
ok("adaptive six-equation reports 11 steps", solved_steps(out) == 11,
   solved_steps(out))

# 4. dtMin clamp arm: tiny cfl drive -> raw step ~7e-6 clamped to 0.1
admin = TMP / "adaptive_min.dict"
admin.write_text(replace_time(shut0,
    "time { dt 0.01; endTime 0.3; reportEvery 1; cfl 1e-6;"
    " dtMin 0.1; dtMax 0.5; }"))
rc, out = run(admin)
ts = times(out)
ok("adaptive dtMin arm exits 0", rc == 0, rc)
ok("adaptive dtMin arm clamps later steps to dtMin 0.1 and clips endTime",
   len(ts) == 5 and all(abs(a - b) < 1e-12 for a, b in
                        zip(ts, [0.0, 0.01, 0.11, 0.21, 0.3])), ts)

# 5. loud refusals
def refusal(tag, dict_text, needle):
    q = TMP / ("reject_" + tag + ".dict")
    q.write_text(dict_text)
    rc, out = run(q)
    ok("refuses " + tag, rc != 0 and needle in out,
       out.strip().splitlines()[-1] if out.strip() else "no output")

refusal("cflZero", replace_time(shut0,
    "time { dt 0.25; endTime 1; reportEvery 1; cfl 0; }"),
    "cfl must be positive")
refusal("cflNegative", replace_time(shut0,
    "time { dt 0.25; endTime 1; reportEvery 1; cfl -0.5; }"),
    "cfl must be positive")
refusal("dtMinGtDtMax", replace_time(shut0,
    "time { dt 0.25; endTime 1; reportEvery 1; cfl 0.5;"
    " dtMin 0.5; dtMax 0.1; }"), "0 <= dtMin <= dtMax")
refusal("dtMinWithoutCfl", replace_time(shut0,
    "time { dt 0.25; endTime 1; reportEvery 1; dtMin 0.01; }"),
    "dtMin/dtMax need cfl")
refusal("dtMaxWithoutCfl", replace_time(shut0,
    "time { dt 0.25; endTime 1; reportEvery 1; dtMax 1; }"),
    "dtMin/dtMax need cfl")

print()
print("checks:", checks, "failures:", len(failures))
if failures:
    for f in failures:
        print("FAILED:", f)
    sys.exit(1)
