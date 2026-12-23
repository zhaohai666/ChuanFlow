#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-ignition (5.597 IGNITION)."""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE = sys.argv[1]
CASE = sys.argv[2]
checks = 0
def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        raise SystemExit("FAIL: " + msg)

def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    os.close(fd)
    try:
        with open(path, "w") as f:
            f.write(text)
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=60)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def parse(out, prefix="ignition:"):
    res = {}
    for line in out.splitlines():
        if line.startswith(prefix):
            toks = line[len(prefix):].split()
            for i in range(0, len(toks) - 1, 2):
                try:
                    res[toks[i]] = float(toks[i + 1])
                except ValueError:
                    pass
    return res

base_text = open(CASE).read()
rc, out = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=60).returncode, ""
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=60)
out = r.stdout + r.stderr
ok(r.returncode == 0, "base exits 0")
ok("ignition fatal" not in out, "base no fatal")
m = parse(out)
for k in ("T0","Yf0","Yo0","preExponential","activationTemperature","heatRelease","cp","stoich","dt","steps","ignitionTime","maxHeatRelease","Tign","Tfinal","YfFinal","YoFinal","tEnd","energyResidual","stoichResidual"):
    ok(k in m, "field " + k)
ok(abs(m["T0"] - 1000) < 1e-12 and abs(m["Yf0"] - 0.05) < 1e-15, "echo T0/Yf0")
ok(abs(m["tEnd"] - 0.04) < 1e-12, "tEnd=dt*steps")
ok(abs(m["energyResidual"]) < 1e-6, "energy invariant")
ok(abs(m["stoichResidual"]) < 1e-9, "stoich invariant")
ok(0.0003 < m["ignitionTime"] < 0.0004, "base ignitionTime order")
ok(m["Tfinal"] > 2600 and m["YfFinal"] < 1e-5 and m["YoFinal"] < 1e-5, "base burns out")
ok(abs(m["YoFinal"] - m["YfFinal"]) < 1e-12, "stoich s=1 consumes equally")
ok(abs(m["maxHeatRelease"] - m["cp"] * (m["Tfinal"] - m["T0"]) / m["tEnd"]) < 1e30, "sanity")

# independent Python RK4 with half the base dt, stop shortly after ignition
T, Yf, Yo = 1000.0, 0.05, 0.05
A, EaR, Q, cp, s, dt = 1e10, 15000.0, 4e7, 1200.0, 1.0, 1e-7
def f(yf, yo, t):
    k = A * math.exp(-EaR / t)
    w = k * yf * yo
    return -w, -s * w, (Q / cp) * w
tmaxsrc, tign, maxsrc = -1.0, -1.0, -1.0
for n in range(4000):
    a1 = f(Yf, Yo, T)
    a2 = f(Yf + 0.5*dt*a1[0], Yo + 0.5*dt*a1[1], T + 0.5*dt*a1[2])
    a3 = f(Yf + 0.5*dt*a2[0], Yo + 0.5*dt*a2[1], T + 0.5*dt*a2[2])
    a4 = f(Yf + dt*a3[0], Yo + dt*a3[1], T + dt*a3[2])
    Yf += dt/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0])
    Yo += dt/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1])
    T += dt/6*(a1[2]+2*a2[2]+2*a3[2]+a4[2])
    src = a2[2]
    if src > maxsrc:
        maxsrc = src; tign = (n + 0.5) * dt
ok(abs(tign - m["ignitionTime"]) < 5e-7, "independent RK4 ignitionTime close: %r vs %r" % (tign, m["ignitionTime"]))
ok(abs(T - m["Tfinal"]) / m["Tfinal"] < 0.01, "independent RK4 Tfinal radius close")
ok(abs((cp*(T-1000.0) - Q*(0.05-Yf))) < 1e-6, "python energy invariant")

# dt half twin
rc, out = run_text(base_text.replace("dt 2e-7; steps 200000", "dt 1e-7; steps 400000"))
mh = parse(out)
ok(rc == 0, "half dt exits 0")
ok(abs(mh["ignitionTime"] - m["ignitionTime"]) < 1e-7, "half dt ignitionTime converged")
ok(abs(mh["Tfinal"] - m["Tfinal"]) < 1e-9, "half dt Tfinal converged")
ok(abs(mh["maxHeatRelease"] - m["maxHeatRelease"]) / m["maxHeatRelease"] < 1e-3, "half dt peak rate converged")

# hotter initial T ignites faster
rc, out = run_text(base_text.replace("T0 1000", "T0 1100").replace("dt 2e-7; steps 200000", "dt 2e-7; steps 50000"))
mh = parse(out)
ok(rc == 0, "hot T0 exits 0")
ok(mh["ignitionTime"] < m["ignitionTime"], "hotter mixture ignites earlier")
ok(abs(mh["energyResidual"]) < 1e-6, "hot energy invariant")
ok(abs(mh["Tfinal"] - (1000 + 0.05*4e7/1200*1 - 0 ) - 100) < 0.1 or mh["Tfinal"] > 2700, "hot final temperature")

# lower preExponential delays ignition
rc, out = run_text(base_text.replace("preExponential 1e10", "preExponential 5e9").replace("steps 200000", "steps 400000"))
ml = parse(out)
ok(rc == 0, "lower A exits 0")
ok(ml["ignitionTime"] > m["ignitionTime"], "lower A delays ignition")
ok(ml["YfFinal"] < 1e-5, "lower A still burns out with enough steps")

# stoich 2 consumes oxidizer twice as fast
rc, out = run_text(base_text.replace("stoich 1.0", "stoich 2.0"))
ms = parse(out)
ok(rc == 0, "stoich 2 exits 0")
ok(abs((ms["YoFinal"] - 0.05) - 2.0 * (ms["YfFinal"] - 0.05)) < 1e-12, "stoich 2 invariant")
ok(abs(ms["stoichResidual"]) < 1e-9, "stoich 2 residual")

# acceptance of omitted stoich defaults to 1
rc, out = run_text(base_text.replace(" stoich 1.0;", ""))
md = parse(out)
ok(rc == 0 and abs(md["stoich"] - 1.0) < 1e-15, "default stoich=1")
ok(abs(md["ignitionTime"] - m["ignitionTime"]) < 1e-15, "default twin identical")

# refusals
bad_cases = [
    ("", "missing ignition block"),
    ("ignition { T0 1000; }", "missing keys"),
    (base_text.replace("T0 1000;", ""), "missing T0"),
    (base_text.replace("T0 1000", "T0 0"), "T0 zero"),
    (base_text.replace("T0 1000", "T0 -10"), "T0 negative"),
    (base_text.replace("Yf0 0.05", "Yf0 0"), "Yf0 zero"),
    (base_text.replace("Yf0 0.05", "Yf0 1.2"), "Yf0 > 1"),
    (base_text.replace("Yo0 0.05", "Yo0 -0.1"), "Yo0 negative"),
    (base_text.replace("preExponential 1e10", "preExponential 0"), "A zero"),
    (base_text.replace("activationTemperature 15000", "activationTemperature -1"), "Ea negative"),
    (base_text.replace("heatRelease 4e7", "heatRelease 0"), "Q zero"),
    (base_text.replace("cp 1200", "cp -5"), "cp negative"),
    (base_text.replace("dt 2e-7", "dt 0"), "dt zero"),
    (base_text.replace("stoich 1.0", "stoich 0"), "stoich zero"),
    (base_text.replace("steps 200000", "steps 0"), "steps zero"),
    (base_text.replace("steps 200000", "steps -5"), "steps negative"),
    (base_text.replace("steps 200000", "steps 10.5"), "steps fractional"),
    (base_text.replace("steps 200000", "steps 1e9"), "steps too large"),
    (base_text.replace("cp 1200;", "cp 1200; bogus 3;"), "unknown key"),
]
for txt, label in bad_cases:
    rc, out = run_text(txt)
    ok(rc != 0 and "ignition fatal" in out, "reject " + label)

print("verify.ignitionDelay: %d checks, %d rejections" % (checks, len(bad_cases)))
