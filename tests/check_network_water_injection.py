#!/usr/bin/env python3
"""5.288 (I6): water-injection network checker.

Injectors are parallel conductances G_i = open_i * injectivity_i from a
common header to reservoir nodes. With a declared totalRate Q the header
pressure is fixed by the conductance divider
    p_h = (Q + sum G_i p_res_i) / sum G_i,
and each injector takes q_i = G_i (p_h - p_res_i).
The checker re-derives the allocation in closed form, asserts the sum
equals the declared total (closure ~ 0), and runs the loader rejections.
"""
import re
import subprocess
import sys

STEADY_EXE, CASE = sys.argv[1:3]
TOL = 1e-9

INJECTORS = {
    "i1": dict(injectivity=1.0e-9, reservoirPressure=2.0e7, open=1.0),
    "i2": dict(injectivity=2.0e-9, reservoirPressure=2.0e7, open=0.5),
    "i3": dict(injectivity=1.0e-9, reservoirPressure=2.1e7, open=1.0),
    "i4": dict(injectivity=1.5e-9, reservoirPressure=1.9e7, open=0.8),
}
TOTAL = 0.05

fails = 0


def check(name, ok):
    global fails
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        fails += 1


out = subprocess.run([STEADY_EXE, CASE], capture_output=True, text=True)
log = out.stdout + out.stderr
check("exit zero", out.returncode == 0)

gsum = sum(v["open"] * v["injectivity"] for v in INJECTORS.values())
ph = (TOTAL + sum(v["open"] * v["injectivity"] * v["reservoirPressure"]
                  for v in INJECTORS.values())) / gsum

m = re.search(r"waterInjection headerPressure (\S+)", log)
check("header line", m is not None)
if m:
    check("header pressure", abs(float(m.group(1)) - ph) < 1e-6 * ph)

total_q = 0.0
for name, v in INJECTORS.items():
    G = v["open"] * v["injectivity"]
    q = G * (ph - v["reservoirPressure"])
    total_q += q
    mm = re.search(r"waterInjection injector %s q (\S+) dp (\S+) open (\S+)" % name, log)
    check(name + " line", mm is not None)
    if mm:
        check(name + " q", abs(float(mm.group(1)) - q) < TOL * max(1e-6, abs(q)))
        check(name + " dp", abs(float(mm.group(2)) - (ph - v["reservoirPressure"])) < 1e-3)

mt = re.search(r"waterInjection totalQ (\S+) totalRate (\S+) closure (\S+)", log)
check("totals line", mt is not None)
if mt:
    check("allocation sums to total", abs(float(mt.group(1)) - TOTAL) < 1e-12)
    check("closure ~ 0", abs(float(mt.group(3))) < 1e-12)

base = open(CASE).read()


def reject(case_text, why):
    import tempfile, os
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as f:
        f.write(case_text)
    r = subprocess.run([STEADY_EXE, path], capture_output=True, text=True)
    os.unlink(path)
    check(why, r.returncode != 0)


reject(base.replace("totalRate 0.05", "totalRate -1"), "negative totalRate refused")
reject(base.replace("open 1.0", "open -0.1", 1), "negative open refused")
reject(base.replace("injectivity 1.0e-9", "injectivity 0", 1), "zero injectivity refused")

print("FAILURES:", fails)
sys.exit(1 if fails else 0)
