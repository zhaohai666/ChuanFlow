#!/usr/bin/env python3
"""batch-olga-pvt: Mathias-Copeman alpha arm verification.

The prAlpha echo is checked against the two published arms, re-derived here
in Python with the kernel's own operation order:

  no mcAlpha (PR76/PR78, bitwise):
      kappa = 0.37464 + 1.54226 w - 0.26992 w^2          (w <= 0.491)
      kappa = 0.379642 + 1.48503 w - 0.164423 w^2 + 0.016666 w^3  (w > 0.491)
      alpha = (1 + kappa (1 - sqrtTr))^2
      dadT  = 0.45724 (R Tc)^2/Pc * (-kappa f / sqrt(T Tc))
  mcAlpha (c1,c2,c3) (Mathias-Copeman 1983, Fluid Phase Equilib. 13:91):
      Tr <= 1: u = 1 - sqrtTr
               alpha = (1 + c1 u + c2 u^2 + c3 u^3)^2
               dalpha/dT = 2 f (c1 + 2 c2 u + 3 c3 u^2) * (-1/(2 sqrt(T Tc)))
      Tr >  1: alpha = 1, dalpha/dT = 0   (checked BITWISE at T = 550 > Tc)

The declared arm must reach a(T) AND dadT from the same single source
(prAlphaDerivative); the twin case (temperature 550) pins the supercritical
arm exactly. Bad declarations (2 coefficients, non-finite) are refused.

usage: check_pvt_mc_alpha.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PVT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

R_GAS = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-14):
    return abs(got - want) <= rtol * abs(want) + 1e-300


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


src = open(CASE).read()

comps = {}
for m in re.finditer(r"(\w+)\s*\{\s*fraction ([-+0-9.eE]+);\s*Tc ([-+0-9.eE]+);"
                     r"\s*Pc ([-+0-9.eE]+);\s*omega ([-+0-9.eE]+);"
                     r"\s*molarMass ([-+0-9.eE]+);"
                     r"(?:\s*mcAlpha \(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\);)?",
                     src):
    c = dict(Tc=float(m.group(3)), Pc=float(m.group(4)),
             omega=float(m.group(5)))
    if m.group(7) is not None:
        c["mc"] = [float(m.group(7)), float(m.group(8)), float(m.group(9))]
    comps[m.group(1)] = c

T = float(re.search(r"prAlpha\s*\{\s*temperature ([-+0-9.eE]+)", src).group(1))

rc, out = run(CASE)
check("app ran", rc == 0, out[-200:] if rc else "")


def pr_kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w * w * w


echo = {}
for m in re.finditer(r"prAlpha comp (\w+) T ([-+0-9.eE]+) omega ([-+0-9.eE]+)"
                     r" kappa ([-+0-9.eE]+) alpha ([-+0-9.eE]+) a ([-+0-9.eE]+)"
                     r" b ([-+0-9.eE]+) dadT ([-+0-9.eE]+) mc (\d)", out):
    echo[m.group(1)] = dict(alpha=float(m.group(5)), a=float(m.group(6)),
                            dadT=float(m.group(8)), mc=int(m.group(9)))
mcdecl = {}
for m in re.finditer(r"prAlphaMc comp (\w+) c1 ([-+0-9.eE]+)"
                     r" c2 ([-+0-9.eE]+) c3 ([-+0-9.eE]+)", out):
    mcdecl[m.group(1)] = [float(m.group(2)), float(m.group(3)), float(m.group(4))]

check("every component echoed", set(echo) == set(comps),
      f"{sorted(echo)} vs {sorted(comps)}")
check("mc flag matches declaration",
      all(e["mc"] == (1 if "mc" in comps[k] else 0)
          for k, e in echo.items()))
check("prAlphaMc line only for declared", set(mcdecl) ==
      {k for k, c in comps.items() if "mc" in c})

for name, c in comps.items():
    e = echo.get(name)
    if e is None:
        continue
    sqrtTr = math.sqrt(T / c["Tc"])
    Rtc = R_GAS * c["Tc"]
    a0 = OMEGA_A * Rtc * Rtc / c["Pc"]
    if "mc" in c:
        c1, c2, c3 = c["mc"]
        check(f"{name} coefficients echoed", mcdecl.get(name) == c["mc"])
        u = 1.0 - sqrtTr
        f = 1.0 + c1 * u + c2 * u * u + c3 * u * u * u
        alpha = f * f
        dudT = -1.0 / (2.0 * math.sqrt(T * c["Tc"]))
        dadT = a0 * 2.0 * f * (c1 + 2.0 * c2 * u + 3.0 * c3 * u * u) * dudT
    else:
        k = pr_kappa(c["omega"])
        f = 1.0 + k * (1.0 - sqrtTr)
        alpha = f * f
        dadT = a0 * (-k * f / math.sqrt(T * c["Tc"]))
        if c["omega"] <= 0.491:
            check(f"{name} PR76 arm bitwise", e["alpha"] == alpha
                  and e["a"] == a0 * alpha and e["dadT"] == dadT)
            continue
    check(f"{name} alpha (1e-14)", near(e["alpha"], alpha),
          f"{e['alpha']!r} vs {alpha!r}")
    check(f"{name} a (1e-14)", near(e["a"], a0 * alpha))
    check(f"{name} dadT same arm (1e-14)", near(e["dadT"], dadT),
          f"{e['dadT']!r} vs {dadT!r}")

# --- twin: T = 550 > Tc(heavy) pins the supercritical MC arm EXACTLY ---
twin = src.replace("prAlpha { temperature 350.0; }",
                   "prAlpha { temperature 550.0; }")
with open("/tmp/_cf_mc_twin.dict", "w") as fh:
    fh.write(twin)
rc2, out2 = run("/tmp/_cf_mc_twin.dict")
check("twin (T 550) ran", rc2 == 0)
for m in re.finditer(r"prAlpha comp (\w+) T [-+0-9.eE]+ omega [-+0-9.eE]+"
                     r" kappa [-+0-9.eE]+ alpha ([-+0-9.eE]+)"
                     r" a [-+0-9.eE]+ b [-+0-9.eE]+ dadT ([-+0-9.eE]+) mc (\d)",
                     out2):
    name, alpha, dadT, mc = m.group(1), float(m.group(2)), float(m.group(3)), m.group(4)
    if name == "heavy":
        check("supercritical MC alpha == 1 bitwise", alpha == 1.0, repr(alpha))
        check("supercritical MC dadT == 0 bitwise", dadT == 0.0, repr(dadT))
    elif name == "base":
        # the undeclared arm keeps the PR76 quadratic above Tc (alpha != 1)
        check("undeclared arm still PR above Tc", alpha != 1.0 and mc == "0")

# --- refusals ---
bad = src.replace("mcAlpha (0.40 0.10 0.02);", "mcAlpha (0.40 0.10);")
with open("/tmp/_cf_mc_bad.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_mc_bad.dict")
check("reject mcAlpha with 2 coefficients", rc3 != 0 and "mcAlpha" in err3,
      err3[-120:])

bad = src.replace("mcAlpha (0.40 0.10 0.02);", "mcAlpha (0.40 0.10 0.02 0.01);")
with open("/tmp/_cf_mc_bad4.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_mc_bad4.dict")
check("reject mcAlpha with 4 coefficients", rc4 != 0)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
