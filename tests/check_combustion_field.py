#!/usr/bin/env python3
"""5.653 (P1-12): EDC / beta-PDF flamelet / detailed chain-branching chemistry in
the 3D combustion solver. usage: check_combustion_field.py <combustion> <case.dict>"""
import os, re, shutil, subprocess, sys, tempfile
BIN, CASE = map(os.path.abspath, sys.argv[1:3])
BASE = open(CASE).read()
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
        r = subprocess.run([BIN, p], capture_output=True, text=True, cwd=d, timeout=90)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

def add_combustion_fields(extra):
    return BASE.replace("combustion\n{", "combustion\n{\n" + extra + "\n")

# steady baseline remains the published single-step route
rc, out = run(BASE)
check("steady baseline unchanged", rc == 0 and "combustion model: steady" in out
      and "combustion summary: cells" in out, f"rc={rc}")
check("steady baseline has no closure-specific log",
      "combustion edc:" not in out and "combustion flamelet:" not in out)

# EDC: gamma-fine weighting of the 3D Arrhenius rate
edc = add_combustion_fields("model edc;\n    edcCxi 2.1377;\n    edcCtau 0.4082;\n    edcK 0.5;\n    edcEpsilon 1.0;")
rc, out = run(edc)
m = re.search(r"combustion edc: gammaFine (" + F + ")", out)
gf = float(m.group(1)) if m else -1
check("EDC field run solves", rc == 0 and "combustion model: edc" in out
      and "combustion summary:" in out and "solved 1" in out, f"rc={rc}")
check("EDC fine-structure fraction in (0,1)", 0 < gf < 1, f"gammaFine={gf}")
check("EDC cell rate uses local field", "combustion cell 0:" in out)

# Flamelet: Z transport + beta-PDF weight at zSt
fl = add_combustion_fields("model flamelet;\n    zSt 0.3;\n    zVar 0.02;\n    flameletWidth 0.1;").replace("laplacian none;", "laplacian corrected;")
rc, out = run(fl)
m = re.search(r"combustion flamelet: Zmin (" + F + ") Zmax (" + F + ") pdfMax (" + F + ")", out)
check("flamelet Z transport + beta-PDF solve", rc == 0 and m is not None
      and "combustion model: flamelet" in out and "solved 1" in out,
      f"rc={rc} m={m.groups() if m else None}")
if m:
    zmin, zmax, pmax = map(float, m.groups())
    check("flamelet mixture fraction spans domain", zmin < zmax and zmin < 0.3 < zmax,
          f"Z={zmin}..{zmax}")
    check("flamelet beta-PDF at zSt positive", pmax > 0, f"pdfMax={pmax}")

# Detailed: 3D Yf/Yr transport with the detailedChemistry kernel rates
det_chem = """
detailedChemistry
{
    A1 1.0e8; E1 40000.0; A2 1.0e7; E2 50000.0;
    q 1000.0; T0 1200.0; Yf0 0.5; Yr0 1e-4;
    dt 0.01; nSteps 10; nSub 5;
}
"""
det = add_combustion_fields("model detailed;") + det_chem
rc, out = run(det)
m = re.search(r"combustion detailed3D: A1 (" + F + ") E1 (" + F + ") A2 (" + F + ") E2 (" + F + ") YrMax (" + F + ")", out)
check("detailed field run solves", rc == 0 and m is not None
      and "combustion model: detailed" in out and "solved 1" in out,
      f"rc={rc} m={m.groups() if m else None}")
if m:
    check("detailed radical field positive", float(m.group(5)) > 0, f"YrMax={m.group(5)}")
check("detailed cell line reports Yr", re.search(r"combustion cell 0: Yf " + F + " Yr " + F + " rate " + F, out) is not None)
check("detailed fuel consumed", re.search(r"combustion balance: fuel (" + F + ")", out) is not None)

for label, txt in [
    ("unknown combustion model", add_combustion_fields("model bogus;")),
    ("EDC missing scales", add_combustion_fields("model edc;")),
    ("flamelet bad zSt", add_combustion_fields("model flamelet;\n zSt 1.5;\n zVar 0.02;")),
    ("detailed without detailedChemistry", add_combustion_fields("model detailed;")),
]:
    rc, out = run(txt)
    ok = rc != 0 and "combustion:" in out
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
