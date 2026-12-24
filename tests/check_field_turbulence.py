#!/usr/bin/env python3
"""5.649 (P1-10): field-level LRR/SSG RSM, dynamic Smagorinsky and WMLES in the
main SIMPLE solver. usage: check_field_turbulence.py <simple> <poiseuilleDirect.dict>"""
import os, re, shutil, subprocess, sys, tempfile
SIMPLE, CASE = map(os.path.abspath, sys.argv[1:3])
TEXT = open(CASE).read().replace("linearSolver direct;", "linearSolver diagonal;")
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
        r = subprocess.run([SIMPLE, p], capture_output=True, text=True, cwd=d, timeout=60)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

def with_model(model):
    return TEXT.replace("nu 0.01;", f"nu 0.01;\nturbulence {{ model {model}; }}")

for model in ["lrrRsm", "ssgRsm", "dynamicSmagorinsky", "wmles"]:
    rc, out = run(with_model(model))
    u = re.search(r"U max magnitude: (" + F + ")", out)
    pr = re.search(r"p range: (" + F + r") \.\. (" + F + ")", out)
    ok = (rc == 0 and "SIMPLE done" in out and "(converged)" in out
          and u and pr and 0.01 < float(u.group(1)) < 0.5
          and abs(float(pr.group(1)) - 0.021) < 0.01
          and abs(float(pr.group(2)) - 0.845) < 0.02
          and "finite" not in out and "nan" not in out.lower())
    check(f"{model} field run converges to finite Poiseuille range", ok,
          f"rc={rc} u={u.group(1) if u else None} p={pr.groups() if pr else None}")
    check(f"{model} reported as main-solver turbulence",
          f"turbulence: {model}" in out, "")

# aliases + SSG pressure-strain word in the standalone RSM parser
for alias in ["lrr", "ssg", "dynamicSmag"]:
    rc, out = run(with_model(alias))
    check(f"alias {alias} accepted", rc == 0 and "SIMPLE done" in out)

# bad model / bad parameters stay loud refusals
bad_cases = [
    ("unknown model", with_model("bogusTurb")),
    ("testRatio below one", with_model("dynamicSmagorinsky").replace("dynamicSmagorinsky; }", "dynamicSmagorinsky; testRatio 0.5; }")),
    ("negative wmles Cdes", with_model("wmles").replace("wmles; }", "wmles; Cdes -1; }")),
]
for label, txt in bad_cases:
    rc, out = run(txt)
    ok = rc != 0 and ("turbulence:" in out or "unknown model" in out)
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1


# 5.652 (P1-10): SAS / v2-f field models and the explicit wall-function switch.
for model in ["sas", "v2f"]:
    rc, out = run(with_model(model))
    u = re.search(r"U max magnitude: (" + F + ")", out)
    pr = re.search(r"p range: (" + F + r") \.\. (" + F + ")", out)
    ok = (rc == 0 and "SIMPLE done" in out and "(converged)" in out
          and u and pr and 0.01 < float(u.group(1)) < 0.5
          and abs(float(pr.group(1)) - 0.021) < 0.01
          and abs(float(pr.group(2)) - 0.845) < 0.02
          and "nan" not in out.lower())
    check(f"{model} field run converges to finite Poiseuille range", ok,
          f"rc={rc} u={u.group(1) if u else None} p={pr.groups() if pr else None}")
    check(f"{model} reported as main-solver turbulence",
          f"turbulence: model {model}" in out or f"turbulence: {model}" in out, "")

wf_off = TEXT.replace("nu 0.01;",
    "nu 0.01;\nturbulence { model kOmegaSST; wallFunction false; }")
rc, out = run(wf_off)
check("wallFunction false solver wiring", rc == 0 and "SIMPLE done" in out
      and "(converged)" in out and "U max magnitude:" in out,
      f"rc={rc}")

for label, txt in [
    ("bad sasC", with_model("sas").replace("sas; }", "sas; sasC -1; }")),
    ("bad v2fCmu", with_model("v2f").replace("v2f; }", "v2f; v2fCmu 0; }")),
    ("bad wallFunction word", TEXT.replace("nu 0.01;",
        "nu 0.01;\nturbulence { model kEpsilon; wallFunction maybe; }")),
]:
    rc, out = run(txt)
    ok = rc != 0 and ("turbulence:" in out or "wallFunction" in out)
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
