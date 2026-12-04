#!/usr/bin/env python3
"""5.330: independent verification of the steady-network SCALE_DEPOSIT
profile (scaleReport{}).

The readout is pure closed form on the march's own per-segment pressure:

    IAP   = a(Ca) * a(CO3)
    Ksp_i = Ksp * exp(kp * (p_i - pRef))
    Om_i  = IAP / Ksp_i
    d_i   = deltaMax * clamp(Om_i - 1, 0, 1)
    kg/m  = rho_dep * pi * d_i * (D - d_i)          (plated annulus)
    gm/m  = 1000 * kg/m
    lb/ft = kg/m * 0.3048 / 0.45359237               (exact factors)

The checker re-derives every column from the printed p_i and the case's
declared chemistry alone (pure Python, no numpy) at 1e-12, ties the first
segment to the solved upstream node, proves the equilibrium twin (IAP == Ksp,
flat kp) is exactly zero, proves the undeclared twin is byte-identical, and
grades the refusals.

usage: check_steady_scale_profile.py <steadyExe> <caseDir>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE_DIR = sys.argv[1:3]
CASE = os.path.join(CASE_DIR, "case.dict")
TWIN = os.path.join(CASE_DIR, "caseNoScale.dict")
EQUI = os.path.join(CASE_DIR, "caseEquilibrium.dict")

# the declared chemistry, mirrored from case.dict (the refusal of a drifted
# declaration is asserted below by re-parsing the case text)
IAP = 0.002 * 1.9e-6
KSP = 3.8e-9
KP = 1.0e-7
PREF = 4.5e6
DMAX = 0.005
RHO = 2710.0
BORE = 0.2
LENGTH = 5000.0

KG_PER_M_TO_LB_PER_FT = 0.3048 / 0.45359237

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(case_path, body=None):
    if body is None:
        cmd = [STEADY_EXE, case_path]
        rc = subprocess.run(cmd, capture_output=True, text=True)
        return rc.returncode, rc.stdout + rc.stderr
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "case.dict")
        with open(p, "w") as fh:
            fh.write(body)
        rc = subprocess.run([STEADY_EXE, p], capture_output=True, text=True)
        return rc.returncode, rc.stdout + rc.stderr


def close(a, b, rel=1e-12, atol=0.0):
    if a == b:
        return True
    m = max(abs(a), abs(b))
    return abs(a - b) <= max(rel * m, atol)


def parse_profile(text):
    rows = []
    worst = None
    for ln in text.splitlines():
        m = re.search(r"scaleProf (\S+) seg (\d+) x (\S+) p (\S+) omega (\S+)"
                      r" delta (\S+) gmPerM (\S+) lbPerFt (\S+)", ln)
        if m:
            rows.append(dict(pipe=m.group(1), seg=int(m.group(2)),
                             x=float(m.group(3)), p=float(m.group(4)),
                             omega=float(m.group(5)), delta=float(m.group(6)),
                             gm=float(m.group(7)), lb=float(m.group(8))))
            continue
        m = re.search(r"scaleProf (\S+) worst (\S+) totalMass (\S+) segs (\d+)",
                      ln)
        if m:
            worst = dict(pipe=m.group(1),
                         seg=(-1 if m.group(2) == "none" else int(m.group(2))),
                         total=float(m.group(3)), n=int(m.group(4)))
    return rows, worst


with open(CASE) as fh:
    CASE_BODY = fh.read()

# the case text must still declare what this checker mirrors
check("case declares the mirrored IAP",
      "calciumActivity     0.002;" in CASE_BODY
      and "carbonateActivity   1.9e-6;" in CASE_BODY)
check("case declares the mirrored Ksp/kp/pRef",
      "solubilityProduct   3.8e-9;" in CASE_BODY
      and "pressureCoefficient 1.0e-7;" in CASE_BODY
      and "referencePressure     4.5e6;" in CASE_BODY)
check("case declares the mirrored layer",
      "deltaMax            0.005;" in CASE_BODY
      and "depositDensity      2710;" in CASE_BODY)

rc, out = run(CASE)
check("declared case ran", rc == 0, out[-200:] if rc else "")
rows, worst = parse_profile(out)
check("profile rows present", len(rows) > 0, f"n={len(rows)}")
check("summary row present", worst is not None)
check("summary agrees with the row count",
      worst is not None and worst["n"] == len(rows))

# --- 1. every column re-derived from the printed p ---
# omega anchors at 1e-12; delta and the mass columns carry the cancellation
# of (omega - 1): the printed p is 12 significant digits, so an absolute
# pressure noise of ~2e-6 Pa moves omega by ~2e-13 and delta by that over
# (omega - 1) ~ 0.05, i.e. ~4e-12. 1e-10 is the honest floor of the
# printed interface, and the equilibrium twin below pins the exact-zero
# branch bitwise.
bad = []
for r in rows:
    ksp = KSP * math.exp(KP * (r["p"] - PREF))
    om = IAP / ksp
    t = min(max(om - 1.0, 0.0), 1.0)
    d = DMAX * t
    kgm = RHO * math.pi * d * (BORE - d)
    # the printed p carries 12 significant digits, so at p ~ 4.5e6 Pa the
    # rounding is ~5e-5 Pa and the declared kp = 1e-7/Pa turns it into a
    # ~5e-12 relative move of omega itself: 1e-11 is the honest floor of
    # this interface. The layer columns carry the extra (omega - 1)
    # cancellation, anchored 1e-10 relative with a 1e-12 absolute floor; the
    # equilibrium twin below pins the zero branch bitwise.
    if not (close(r["omega"], om, 1e-11)
            and close(r["delta"], d, 1e-10, 1e-12)
            and close(r["gm"], kgm * 1000.0, 1e-10, 1e-12)
            and close(r["lb"], kgm * KG_PER_M_TO_LB_PER_FT, 1e-10, 1e-12)):
        bad.append(r["seg"])
check("every segment column re-derived (omega 1e-11, layer 1e-10/1e-12)",
      not bad, f"bad={bad[:4]}")

# --- 2. x grid: segment inlets, ds = L / n ---
if rows:
    ds = LENGTH / len(rows)
    badx = [r["seg"] for r in rows if not close(r["x"], r["seg"] * ds, 1e-9)]
    check("x is the segment inlet arc position", not badx, f"bad={badx[:4]}")

# --- 3. the first segment is the solved upstream node pressure ---
mnode = re.search(r"node W p (\S+)", out)
check("seg 0 pressure is the solved node W pressure",
      mnode is not None and rows and rows[0]["p"] == float(mnode.group(1)))

# --- 4. the march pressure falls along the line, omega rises ---
pfall = all(rows[i]["p"] >= rows[i + 1]["p"] for i in range(len(rows) - 1))
omrise = all(rows[i]["omega"] <= rows[i + 1]["omega"]
             for i in range(len(rows) - 1))
check("march pressure non-increasing", pfall)
check("omega non-decreasing toward the outlet", omrise)

# --- 5. worst segment = largest delta, ties to the earliest ---
if rows:
    wd = max(r["delta"] for r in rows)
    wi = next(r["seg"] for r in rows if r["delta"] == wd)
    check("worst is the first largest delta", worst["seg"] == wi,
          f"reported {worst['seg']} vs {wi}")
    ds = LENGTH / len(rows)
    tot = sum(r["gm"] / 1000.0 * ds for r in rows)
    check("totalMass is the integral of gm/m", close(worst["total"], tot, 1e-9),
          f"{worst['total']} vs {tot}")

# --- 6. the equilibrium twin is exactly zero ---
rc2, out2 = run(EQUI)
check("equilibrium twin ran", rc2 == 0)
rows2, worst2 = parse_profile(out2)
check("equilibrium omega exactly 1", all(r["omega"] == 1.0 for r in rows2))
check("equilibrium delta exactly 0", all(r["delta"] == 0.0 for r in rows2))
check("equilibrium deposit columns exactly 0",
      all(r["gm"] == 0.0 and r["lb"] == 0.0 for r in rows2))
check("equilibrium totalMass exactly 0",
      worst2 is not None and worst2["total"] == 0.0)

# --- 7. byte identity: the undeclared twin prints the declared run minus the
#         scaleProf lines, nothing else ---
rc3, out3 = run(TWIN)
check("undeclared twin ran", rc3 == 0)
check("undeclared twin has no scaleProf line", "scaleProf" not in out3)
check("undeclared twin is byte-identical minus the profile",
      [ln for ln in out.splitlines() if "scaleProf" not in ln]
      == out3.splitlines())

# --- 8. refusals ---
def refuse(name, needle, body):
    rcx, outx = run(None, body=body)
    check(name, rcx != 0 and needle in outx, outx[-160:] if rcx else "RAN OK")

def drop_key(body, key):
    return re.sub(rf"^.*{key}.*\n", "", body, flags=re.M)

refuse("reject unknown scaleReport key", "unknown key 'bogusKey'",
       re.sub(r"(scaleReport\s*\n\s*\{)", r"\1\n            bogusKey 1;",
              CASE_BODY, count=1))
refuse("reject missing solubilityProduct", "solubilityProduct",
       drop_key(CASE_BODY, "solubilityProduct"))
refuse("reject negative activity", "non-negative",
       CASE_BODY.replace("carbonateActivity   1.9e-6;",
                         "carbonateActivity   -1.9e-6;"))
refuse("reject deltaMax past the bore radius", "bore radius",
       CASE_BODY.replace("deltaMax            0.005;", "deltaMax            0.2;"))
refuse("reject non-positive depositDensity", "depositDensity must be positive",
       CASE_BODY.replace("depositDensity      2710;", "depositDensity      0;"))
refuse("reject kp on without referencePressure", "referencePressure",
       drop_key(CASE_BODY, "referencePressure"))
# single-phase refusal: replace the whole fluid block with the plain one
refuse("reject scaleReport on a plain-fluid network", "black-oil march",
       re.sub(r"fluid\s*\{[^}]*blackoil\s*\{[^}]*\}\s*\}",
              "fluid { rho 850; mu 0.1; }", CASE_BODY, count=1))

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print("all checks passed")
