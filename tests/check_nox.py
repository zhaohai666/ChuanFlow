#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-nox (5.599 NOX)."""
import math
import os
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
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=30)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def parse(out):
    res = {}
    for line in out.splitlines():
        if line.startswith("nox:"):
            t = line[len("nox:"):].split()
            for i in range(0, len(t) - 1, 2):
                try: res[t[i]] = float(t[i + 1])
                except ValueError: pass
    return res

base = open(CASE).read()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=30)
out = r.stdout + r.stderr
ok(r.returncode == 0 and "nox fatal" not in out, "base exits cleanly")
m = parse(out)
for k in ("T","O","OH","O2","N2","NO0","k1","k2","k3","lambda","nSteady","rate1","rate2","rate3","noRate","fracO2","fracOH","tEnd","NOFinal","NOIncrement","NFinal","NTransient"):
    ok(k in m, "field " + k)

T, O, OH, O2, N2, NO0, dt, steps = 2000.0, 0.001, 0.001, 0.05, 0.7, 0.0, 1e-7, 1000
k1 = 1.8e11 * math.exp(-38370.0 / T)
k2 = 1.8e10 * math.exp(-4685.0 / T)
k3 = 7.1e10 * math.exp(-450.0 / T)
lam = k2 * O2 + k3 * OH
r1 = k1 * O * N2
nss = r1 / lam
tend = dt * steps
decay = math.exp(-lam * tend)
nend = nss * (1 - decay)
noend = NO0 + 2 * r1 * tend - nss * (1 - decay)
ok(abs(m["k1"] - k1) / k1 < 1e-10 and abs(m["k2"] - k2) / k2 < 1e-10 and abs(m["k3"] - k3) / k3 < 1e-10, "rate constants")
ok(abs(m["lambda"] - lam) / lam < 1e-10, "lambda")
ok(abs(m["rate1"] - r1) / r1 < 1e-10, "rate1")
ok(abs(m["rate2"] + m["rate3"] - m["rate1"]) / m["rate1"] < 1e-9, "r2+r3=r1")
ok(abs(m["noRate"] - 2 * r1) / (2 * r1) < 1e-10, "noRate=2*r1")
ok(abs(m["nSteady"] - nss) / nss < 1e-9, "nSteady")
ok(abs(m["fracO2"] + m["fracOH"] - 1) < 1e-12, "fractions sum to 1")
ok(abs(m["fracO2"] - k2 * O2 / lam) < 1e-12, "fracO2")
ok(abs(m["tEnd"] - tend) < 1e-18, "tEnd")
ok(abs(m["NOFinal"] - noend) / noend < 1e-9, "NOFinal closed form")
ok(abs(m["NFinal"] - nend) / nss < 1e-9, "NFinal closed form")
ok(abs(m["NOIncrement"] - (m["NOFinal"] - NO0)) / noend < 1e-9, "NOIncrement")
ok(abs(m["NTransient"] - (nss - nend)) / nss < 1e-9, "NTransient")
ok(m["NOFinal"] > 0 and m["NFinal"] > 0 and m["NFinal"] <= nss * (1 + 1e-9), "bounded positive")

# short-time arm exercises the N transient (lambda*t ~ 0.14)
rc, out = run_text(base.replace("dt 1e-7", "dt 1e-12"))
ms = parse(out)
ok(rc == 0, "short arm exits 0")
lam_s = lam; tend_s = 1e-12 * 1000
ok(abs(ms["NTransient"]) > 0 and ms["NFinal"] < ms["nSteady"], "short arm has N transient")
ok(abs(ms["NFinal"] - nss * (1 - math.exp(-lam * tend_s))) / nss < 1e-9, "short arm N values")
ok(abs(ms["NOFinal"] - (2 * r1 * tend_s - nss * (1 - math.exp(-lam * tend_s)))) < 1e-12, "short arm NO correction")

# higher T accelerates NO strongly
rc, out = run_text(base.replace("T 2000", "T 2100"))
mt = parse(out)
ok(rc == 0 and mt["NOFinal"] > 2 * m["NOFinal"], "hotter T strongly faster NO")
ok(mt["k1"] > 2 * m["k1"] and mt["k2"] > m["k2"] and mt["k3"] > m["k3"], "all k rise with T")
# lower T suppresses NO
rc, out = run_text(base.replace("T 2000", "T 1800"))
mc = parse(out)
ok(rc == 0 and mc["NOFinal"] < 0.2 * m["NOFinal"], "cooler T suppresses NO")

# O and N2 linearity
rc, out = run_text(base.replace("O 0.001", "O 0.002"))
mo = parse(out)
ok(rc == 0 and abs(mo["NOFinal"] / m["NOFinal"] - 2) < 1e-9, "O linearity")
ok(abs(mo["nSteady"] / m["nSteady"] - 2) < 1e-9, "O linearity Nss")
rc, out = run_text(base.replace("N2 0.7", "N2 0.35"))
mn = parse(out)
ok(rc == 0 and abs(mn["NOFinal"] / m["NOFinal"] - 0.5) < 1e-9, "N2 linearity")

# NO0 additive
rc, out = run_text(base.replace("NO0 0.0", "NO0 1e-5"))
mi = parse(out)
ok(rc == 0 and abs(mi["NOFinal"] - (m["NOFinal"] + 1e-5)) < 1e-15, "NO0 additive")
ok(abs(mi["NOIncrement"] - m["NOIncrement"]) < 1e-15, "NO increment independent of NO0")

# OH-only and O2-only branches
rc, out = run_text(base.replace("O2 0.05", "O2 0.0"))
mh = parse(out)
ok(rc == 0 and abs(mh["fracOH"] - 1) < 1e-12 and abs(mh["fracO2"]) < 1e-12, "OH-only branch")
rc, out = run_text(base.replace("OH 0.001", "OH 0.0"))
mg = parse(out)
ok(rc == 0 and abs(mg["fracO2"] - 1) < 1e-12 and abs(mg["fracOH"]) < 1e-12, "O2-only branch")

# zero O gives zero source and zero N
rc, out = run_text(base.replace("O 0.001", "O 0.0"))
mz = parse(out)
ok(rc == 0 and mz["NOFinal"] == 0 and mz["NFinal"] == 0 and mz["nSteady"] == 0, "O=0 zero source")

# degenerate radical pool is rejected
rc, out = run_text(base.replace("O2 0.05", "O2 0.0").replace("OH 0.001", "OH 0.0"))
ok(rc != 0 and "degenerate radical pool" in out, "reject degenerate radical pool")

# refusals
bad = [
    ("", "missing block"),
    ("nox { T 2000; }", "missing keys"),
    (base.replace("T 2000;", ""), "missing T"),
    (base.replace("T 2000", "T 0"), "T zero"),
    (base.replace("T 2000", "T -5"), "T negative"),
    (base.replace("O 0.001", "O -0.001"), "O negative"),
    (base.replace("OH 0.001", "OH -0.001"), "OH negative"),
    (base.replace("O2 0.05", "O2 -0.01"), "O2 negative"),
    (base.replace("N2 0.7", "N2 -0.1"), "N2 negative"),
    (base.replace("NO0 0.0", "NO0 -1"), "NO0 negative"),
    (base.replace("dt 1e-7", "dt 0"), "dt zero"),
    (base.replace("dt 1e-7", "dt -1e-7"), "dt negative"),
    (base.replace("steps 1000", "steps 0"), "steps zero"),
    (base.replace("steps 1000", "steps -10"), "steps negative"),
    (base.replace("steps 1000", "steps 1.5"), "steps fractional"),
    (base.replace("steps 1000", "steps 1e9"), "steps too large"),
    (base.replace("NO0 0.0;", "NO0 0.0; bogus 2;"), "unknown key"),
]
for txt, label in bad:
    rc, out = run_text(txt)
    ok(rc != 0 and "nox fatal" in out, "reject " + label)
print("verify.nox: %d checks, %d rejections + 1 degenerate pool)" % (checks, len(bad) + 1))
