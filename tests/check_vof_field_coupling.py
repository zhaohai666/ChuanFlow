#!/usr/bin/env python3
"""5.650 (P1-11): field-level VOF-DPM drag source + Wood compressible VOF
pressure storage in chflow-vof. usage: check_vof_field_coupling.py <vof> <vofDroplet.dict>"""
import os, re, shutil, subprocess, sys, tempfile
VOF, CASE = map(os.path.abspath, sys.argv[1:3])
BASE = open(CASE).read().replace("cells (80 80 1);", "cells (40 40 1);").replace(
    "endTime            0.04;", "endTime            0.004;").replace(
    "reportEvery        4;", "reportEvery        1;")
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(text):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict"); open(p, "w").write(text)
        r = subprocess.run([VOF, p], capture_output=True, text=True, cwd=d, timeout=60)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

def last_t(out):
    ls = [ln for ln in out.splitlines() if "vof t 0.004" in ln]
    return ls[-1] if ls else ""

def num_after(line, key):
    m = re.search(re.escape(key) + r"\s+(" + F + ")", line)
    return float(m.group(1)) if m else None

rc0, out0 = run(BASE)
t0 = last_t(out0)
check("base VOF droplet run completes", rc0 == 0 and bool(t0) and "error" not in out0)

# compressible Wood model
comp = BASE + "\ncompressible { rhoL 1000; rhoG 1; cL 1500; cG 340; }\n"
rc, out = run(comp)
tc = last_t(out)
check("compressible VOF exits 0 and completes", rc == 0 and bool(tc) and "error" not in out)
check("compressible VOF logs Wood betaK", "vof compressible: rhoL 1000 rhoG 1 cL 1500 cG 340" in out and "betaK [" in out)
p0c = num_after(tc, "pIn"); p0b = num_after(t0, "pIn")
check("compressible VOF pressure differs from incompressible",
      p0c is not None and p0b is not None and abs(p0c - p0b) > 1e-4, f"pIn comp={p0c} base={p0b}")
cont = num_after(tc, "cont")
check("compressible continuity residual finite and small", cont is not None and cont < 1e-9, f"cont={cont}")
me_c = num_after(tc, "massErr")
check("compressible VOF mass conservation unchanged",
      me_c is not None and abs(me_c) < 1e-9, f"massErr={me_c}")

# field-level VOF-DPM source
dpm = BASE + "\nvofDpm { particlesPerCell 1; rhoP 1000; radius 0.0005; slip (0 0 0.5); }\n"
rc, out = run(dpm)
td = last_t(out)
check("vofDpm exits 0 and completes", rc == 0 and bool(td) and "error" not in out)
check("vofDpm logs seeding and final slip/drag", "vof dpm: particlesPerCell 1 rhoP 1000 radius 0.0005" in out
      and "vof dpm: slipMax" in out and "dragAccelMax" in out)
slip = re.search(r"vof dpm: slipMax (" + F + r") dragAccelMax (" + F + ")", out)
check("vofDpm drag acceleration is nonzero", bool(slip) and float(slip.group(1)) > 0 and float(slip.group(2)) > 0)
p0d = num_after(td, "pIn")
check("vofDpm changes solved pressure vs no droplets",
      p0d is not None and p0b is not None and abs(p0d - p0b) > 1e-4, f"pIn dpm={p0d} base={p0b}")
me_d = num_after(td, "massErr")
check("vofDpm mass conservation unchanged",
      me_d is not None and abs(me_d) < 1e-9, f"massErr={me_d}")

# refusals
bad = [
    ("unknown compressible key", BASE + "\ncompressible { rhoL 1000; rhoG 1; cL 1500; cG 340; foo 1; }\n"),
    ("negative cL", BASE + "\ncompressible { rhoL 1000; rhoG 1; cL -1; cG 340; }\n"),
    ("unknown vofDpm key", BASE + "\nvofDpm { particlesPerCell 1; rhoP 1000; radius 0.0005; bogus 1; }\n"),
    ("zero particles", BASE + "\nvofDpm { particlesPerCell 0; rhoP 1000; radius 0.0005; }\n"),
    ("dpm without momentum mode", open(CASE).read().replace("surfaceTension", "//surfaceTension") + "\nvofDpm { particlesPerCell 1; rhoP 1000; radius 0.0005; }\n"),
]
for label, txt in bad:
    rc, out = run(txt)
    ok = rc != 0 and ("fatal" in out or "vof:" in out)
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
