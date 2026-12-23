#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-vof-dpm (5.598 VOFDPM)."""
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

def run_text(text, timeout=120):
    fd, path = tempfile.mkstemp(suffix=".dict"); os.close(fd)
    try:
        open(path, "w").write(text)
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=timeout)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def parse(out):
    res = {}
    for line in out.splitlines():
        if line.startswith("vofDpm:"):
            t = line[len("vofDpm:"):].split()
            for i in range(0, len(t) - 1, 2):
                try: res[t[i]] = float(t[i + 1])
                except ValueError: pass
    return res

base = open(CASE).read()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=120)
out = r.stdout + r.stderr
ok(r.returncode == 0 and "vofDpm fatal" not in out, "base exits cleanly")
m = parse(out)
for k in ("gasMass","particleMass","area","uEq","ugFinal","upFinal","slipFinal","momentumInitial","momentumFinal","momentumResidual","tEnd","kineticInitial","kineticFinal","kineticResidual"):
    ok(k in m, "field " + k)
mg = 0.9 * 1.2 * 1e-6
mp = 4.0 / 3.0 * math.pi * 1e-4**3 * 1000.0
ok(abs(m["gasMass"] - mg) / mg < 1e-12, "gasMass")
ok(abs(m["particleMass"] - mp) / mp < 1e-12, "particleMass")
ok(abs(m["area"] - math.pi * 1e-8) / (math.pi * 1e-8) < 1e-12, "area")
ok(abs(m["uEq"] - mg * 1.0 / (mg + mp)) < 1e-12, "uEq from momentum")
ok(abs(m["tEnd"] - 0.4) < 1e-12, "tEnd=dt*steps")
ok(abs(m["momentumResidual"]) < 1e-18, "momentum conserved")
ok(abs(m["momentumFinal"] - m["momentumInitial"]) < 1e-18, "momentum initial=final")
ok(abs(m["slipFinal"] - (m["ugFinal"] - m["upFinal"])) < 1e-14, "slipFinal definition")
ok(m["upFinal"] > 0.95 and m["upFinal"] < m["uEq"], "particle accelerated toward uEq")
ok(m["ugFinal"] < 1.0 and m["ugFinal"] > m["uEq"], "gas decelerated toward uEq")
ok(m["slipFinal"] > 0 and m["slipFinal"] < 0.02, "slip shrinks")
ok(m["kineticFinal"] < m["kineticInitial"], "kinetic dissipated")
ok(abs(m["kineticResidual"] - (m["kineticFinal"] - m["kineticInitial"])) < 1e-18, "kineticResidual def")

# independent Python RK4 for the first 20000 steps of the same base case
def py_run(text, steps_override):
    toks = text.replace("vofDpm {", "").replace("}", "").replace(";", " ").split()
    d = {toks[i]: float(toks[i + 1]) for i in range(0, len(toks), 2)}
    rhoG, muG, alphaG, V, rhoP, r, ug, up, dt = (d[k] for k in ("rhoG","muG","alphaG","volume","rhoP","radius","ug","up","dt"))
    mgp = alphaG * rhoG * V; mpp = 4.0 / 3.0 * math.pi * r**3 * rhoP; A = math.pi * r * r
    def F(ugv, upv):
        s = ugv - upv; a = abs(s)
        if a < 1e-12: return 0.0
        Re = 2 * r * rhoG * a / muG
        Cd = 24.0 / Re * (1 + 0.15 * Re**0.687) if Re <= 1000 else 0.44
        return 0.5 * Cd * rhoG * A * a * s
    def rhs(u1, u2):
        f = F(u1, u2); return -f / mgp, f / mpp
    for _ in range(steps_override):
        a1, b1 = rhs(ug, up)
        a2, b2 = rhs(ug + 0.5*dt*a1, up + 0.5*dt*b1)
        a3, b3 = rhs(ug + 0.5*dt*a2, up + 0.5*dt*b2)
        a4, b4 = rhs(ug + dt*a3, up + dt*b3)
        ug += dt/6*(a1+2*a2+2*a3+a4); up += dt/6*(b1+2*b2+2*b3+b4)
    return ug, up
rc, out = run_text(base.replace("steps 200000", "steps 20000"))
m20 = parse(out)
pug, pup = py_run(base, 20000)
ok(rc == 0, "short run exits 0")
ok(abs(m20["ugFinal"] - pug) < 1e-9 and abs(m20["upFinal"] - pup) < 1e-9, "independent RK4 matches")
ok(abs(pug * mg + pup * mp - m["momentumInitial"]) < 1e-18, "python momentum invariant")

# dt half twin (same tEnd) should be identical / converged
rc, out = run_text(base.replace("dt 2e-6; steps 200000", "dt 1e-6; steps 400000"))
mh = parse(out)
ok(rc == 0, "half dt exits 0")
ok(abs(mh["ugFinal"] - m["ugFinal"]) < 1e-12 and abs(mh["upFinal"] - m["upFinal"]) < 1e-12, "dt convergence")
ok(abs(mh["momentumResidual"]) < 1e-18, "half dt momentum")

# larger radius: mp x8, area x4, coupling weaker -> larger residual slip
rc, out = run_text(base.replace("radius 1e-4", "radius 2e-4"))
mr = parse(out)
ok(rc == 0, "radius x2 exits 0")
ok(abs(mr["particleMass"] / m["particleMass"] - 8) < 1e-9, "mass scales r^3")
ok(abs(mr["area"] / m["area"] - 4) < 1e-9, "area scales r^2")
ok(mr["slipFinal"] > m["slipFinal"], "larger droplet keeps larger slip")
ok(abs(mr["momentumResidual"]) < 1e-18, "radius x2 momentum")

# alphaG=1 scales only gas mass / momentum
rc, out = run_text(base.replace("alphaG 0.9", "alphaG 1.0"))
ma = parse(out)
ok(rc == 0 and abs(ma["gasMass"] - 1.2e-6) < 1e-18, "alpha=1 gasMass")
ok(abs(ma["momentumResidual"]) < 1e-18, "alpha=1 momentum")

# equal initial velocities: no force, no change
rc, out = run_text(base.replace("ug 1.0; up 0.0", "ug 0.5; up 0.5"))
me = parse(out)
ok(rc == 0 and abs(me["ugFinal"] - 0.5) < 1e-15 and abs(me["upFinal"] - 0.5) < 1e-15, "zero slip static")
ok(abs(me["momentumResidual"]) < 1e-18 and abs(me["kineticResidual"]) < 1e-18, "zero slip residuals")

# reverse slip mirrors base
rc, out = run_text(base.replace("ug 1.0; up 0.0", "ug 0.0; up 1.0"))
mv = parse(out)
ok(rc == 0, "reverse slip exits 0")
ok(abs(mv["ugFinal"] - (1.0 - m["ugFinal"])) < 1e-9, "reverse ug mirror")
ok(abs(mv["upFinal"] - (1.0 - m["upFinal"])) < 1e-9, "reverse up mirror")
ok(abs(mv["momentumResidual"]) < 1e-18, "reverse momentum")

# high slip drives Re>1000 branch (Cd=0.44) and still conserves momentum
rc, out = run_text(base.replace("ug 1.0; up 0.0", "ug 1000; up 0.0").replace("dt 2e-6; steps 200000", "dt 1e-6; steps 20000"))
hi = parse(out)
ok(rc == 0 and hi["upFinal"] > 0, "Re>1000 branch advances")
ok(abs(hi["momentumResidual"]) < 1e-12, "Re>1000 momentum")
ok(hi["kineticFinal"] < hi["kineticInitial"], "Re>1000 dissipates")

# refusals
bad = [
    ("", "missing block"),
    ("vofDpm { rhoG 1.2; }", "missing keys"),
    (base.replace("rhoG 1.2;", ""), "missing rhoG"),
    (base.replace("muG 1.8e-5", "muG 0"), "muG zero"),
    (base.replace("muG 1.8e-5", "muG -1"), "muG negative"),
    (base.replace("rhoG 1.2", "rhoG 0"), "rhoG zero"),
    (base.replace("alphaG 0.9", "alphaG 0"), "alphaG zero"),
    (base.replace("alphaG 0.9", "alphaG 1.2"), "alphaG > 1"),
    (base.replace("volume 1e-6", "volume 0"), "volume zero"),
    (base.replace("rhoP 1000", "rhoP -1"), "rhoP negative"),
    (base.replace("radius 1e-4", "radius 0"), "radius zero"),
    (base.replace("dt 2e-6", "dt 0"), "dt zero"),
    (base.replace("steps 200000", "steps 0"), "steps zero"),
    (base.replace("steps 200000", "steps -3"), "steps negative"),
    (base.replace("steps 200000", "steps 2.5"), "steps fractional"),
    (base.replace("steps 200000", "steps 2e8"), "steps too large"),
    (base.replace("muG 1.8e-5;", "muG 1.8e-5; bogus 1;"), "unknown key"),
]
for txt, label in bad:
    rc, out = run_text(txt)
    ok(rc != 0 and "vofDpm fatal" in out, "reject " + label)
print("verify.vofDpmCoupling: %d checks, %d rejections" % (checks, len(bad)))
