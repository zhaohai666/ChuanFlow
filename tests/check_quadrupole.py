#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-quadrupole (5.601 QUADRUPOLE)."""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE, CASE = sys.argv[1], sys.argv[2]
checks = 0
def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        raise SystemExit("FAIL: " + msg)

def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict"); os.close(fd)
    try:
        open(path, "w").write(text)
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=60)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def run_case(text):
    rc, out = run_text(text)
    vals = []
    for line in out.splitlines():
        m = re.search(r"quadrupole observer (\d+) t ([^ ]+) p ([^ ]+)", line)
        if m:
            vals.append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
    return rc, out, vals

base = open(CASE).read()
c = 340.0; A = 1.0; freq = 100.0; w = 2 * math.pi * freq
rc, out, vals = run_case(base)
ok(rc == 0 and "quadrupole:" not in out, "base exits cleanly")
ok("quadrupole summary: observers 3 samples 201" in out, "summary line")
ok(len(vals) == 603, "603 observer samples")
o0 = [p for o, t, p in vals if o == 0]
o1 = [p for o, t, p in vals if o == 1]
o2 = [p for o, t, p in vals if o == 2]
ts = [t for o, t, p in vals if o == 0]
ok(len(o0) == 201 and len(o1) == 201 and len(o2) == 201, "three observers each 201")
ok(abs(ts[0] - 0.035) < 1e-12 and abs(ts[1] - 0.03505) < 1e-12, "output time grid")

def analytic(t, r, weight=1.0):
    return -weight * A * w * w / (4 * math.pi * c * c * r) * math.cos(w * (t - r / c))

err0 = max(abs(p - analytic(t, 10.0)) for t, p in zip(ts, o0))
ok(err0 < 1e-4, "observer0 matches analytic max err %.3e" % err0)
ok(max(abs(p) for p in o1) < 1e-15, "observer1 nodal plane zero")
ok(max(abs(p2 - 0.5 * p0) for p0, p2 in zip(o0, o2)) < 1e-12, "observer2 45deg half amplitude")
rms0 = math.sqrt(sum(p * p for p in o0) / len(o0))
rmsAnalytic = math.sqrt(sum(analytic(t, 10.0) ** 2 for t in ts) / len(ts))
ok(abs(rms0 - rmsAnalytic) / rmsAnalytic < 1e-3, "observer0 RMS matches analytic window")
ok(rms0 > 0.01, "observer0 RMS nonzero")
ok(abs(sum(o0) - sum(analytic(t, 10.0) for t in ts)) < 1e-3, "window sum matches analytic")

# observer at r=5 verifies 1/r amplitude and retarded phase shift
rc, out, vals5 = run_case(base.replace("(10 0 0", "(5 0 0"))
ok(rc == 0, "r=5 arm exits 0")
o50 = [p for o, t, p in vals5 if o == 0]
err5 = max(abs(p - analytic(t, 5.0)) for t, p in zip(ts, o50))
ok(err5 < 1e-4, "r=5 analytic err %.3e" % err5)
ok(abs(o50[0] / o0[0]) > 1.5, "smaller radius larger amplitude and phase")

# Qyy: x-axis nodal, y-axis same as Qxx x-axis
qyy_text = base.replace("qxx", "qyy")
rc, out, valsy = run_case(qyy_text)
ok(rc == 0, "qyy arm exits 0")
sy0 = [p for o, t, p in valsy if o == 0]
sy1 = [p for o, t, p in valsy if o == 1]
sy2 = [p for o, t, p in valsy if o == 2]
ok(max(abs(p) for p in sy0) < 1e-15, "qyy x-axis nodal")
ok(max(abs(p - p0) for p, p0 in zip(sy1, o0)) < 1e-12, "qyy y-axis equals qxx x-axis")
ok(max(abs(p - p0) for p, p0 in zip(sy2, o2)) < 1e-12, "qyy 45deg equals qxx 45deg")

# Qxy: x-axis nodal, 45deg double Qxx (weight 2*rx*ry = 1 vs 0.5)
qxy_text = base.replace("qxx", "qxy")
rc, out, valsxy = run_case(qxy_text)
ok(rc == 0, "qxy arm exits 0")
sx0 = [p for o, t, p in valsxy if o == 0]
sx2 = [p for o, t, p in valsxy if o == 2]
ok(max(abs(p) for p in sx0) < 1e-15, "qxy x-axis nodal")
ok(max(abs(p - 2 * p0) for p, p0 in zip(sx2, o2)) < 1e-12, "qxy 45deg doubles qxx")

# superposition Qxx+Qyy: x-axis unchanged, 45deg doubles
m = re.search(r"qxx\s*\{.*?\}", base, re.S)
block = m.group(0)
bt = base.rstrip()
assert bt.endswith("}")
sup = bt[:-1] + "    " + block.replace("qxx", "qyy") + "\n}\n"
rc, out, valsub = run_case(sup)
ok(rc == 0, "superposition arm exits 0")
su0 = [p for o, t, p in valsub if o == 0]
su2 = [p for o, t, p in valsub if o == 2]
ok(max(abs(p - p0) for p, p0 in zip(su0, o0)) < 1e-11, "superposition x-axis unchanged")
ok(max(abs(p - 2 * p0) for p, p0 in zip(su2, o2)) < 1e-11, "superposition 45deg doubles")

# refusals
bad = [
    ("", "missing block"),
    (base.replace("quadrupole\n{", "quadrupole\n{").replace("    c 340.0;\n", ""), "missing c"),
    (base.replace("c 340.0", "c 0"), "c zero"),
    (base.replace("c 340.0", "c -10"), "c negative"),
    (re.sub(r"output \{[^}]*\}\s*;?", "", base), "missing output"),
    (base.replace("tStart 0.035; ", ""), "missing tStart"),
    (base.replace("tEnd 0.045", "tEnd 0.035"), "tEnd not greater"),
    (base.replace("dt 5e-5", "dt 0"), "dt zero"),
    (base.replace("dt 5e-5", "dt -1e-5"), "dt negative"),
    (base.replace("tEnd 0.045", "tEnd 0.0351"), "window fewer than 5"),
    (re.sub(r"observers \{[^}]*\}\s*;?", "", base), "missing observers"),
    (re.sub(r"positions \([^)]*\);", "", base), "missing positions"),
    (re.sub(r"positions \([^)]*\)", "positions (10 0 0  0 10)", base), "positions not multiple 3"),
    (base.replace("(10 0 0", "(0 0 0"), "observer at origin"),
    (re.sub(r"qxx \{.*?\}", "", base, flags=re.S), "no source component"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { value (1 2 3); }", base, flags=re.S), "table missing time"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { time (0 1 2); }", base, flags=re.S), "table missing value"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { time (0 1 2); value (1 2); }", base, flags=re.S), "table size mismatch"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { time (0 1); value (1 2); }", base, flags=re.S), "table fewer than 3"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { time (0 1 1); value (1 2 3); }", base, flags=re.S), "time not increasing"),
    (re.sub(r"qxx\s*\{.*?\}", "qxx { time (0 0.01 0.02); value (1 2 3); extra 4; }", base, flags=re.S), "unknown table key"),
    (base.replace("c 340.0;", "c 340.0; bogus 1;"), "unknown top key"),
    (base.replace("(10 0 0", "(1000 0 0"), "retarded time out of table"),
]
for txt, label in bad:
    rc, out = run_text(txt)
    ok(rc != 0 and "quadrupole:" in out, "reject " + label)
print("verify.quadrupole: %d checks, %d rejections" % (checks, len(bad)))
