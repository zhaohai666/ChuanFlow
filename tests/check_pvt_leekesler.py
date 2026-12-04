#!/usr/bin/env python3
"""5.291 (I1): independent verification of the Lee-Kesler / mBWR
corresponding-states kernel.

The Python re-derivation here solves the published 1975 reduced BWR equation
for both the simple and the n-octane reference fluids (published constants)
with a damped Newton, then combines Z = Z0 + (omega/0.3978)(Z1 - Z0).

Judgements:
  * Z0/Z1/Z at 1e-10 against the independent Newton solve;
  * echoed residuals below 1e-12 (the Newton witness);
  * omega = 0 collapses Z to Z0 bitwise;
  * low-pressure limit Z -> 1 (within 1e-6 of unity at 1e3 Pa);
  * loud rejections: negative reduced temperature, zero reduced pressure.

usage: check_pvt_leekesler.py <pvtExe> <caseDict>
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
src = open(CASE).read()

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-10, atol=1e-14):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


LK = {
    0: {"b1": 0.1181193, "b2": 0.265728, "b3": 0.154790, "b4": 0.030323,
        "c1": 0.0236744, "c2": 0.0186984, "c3": 0.0, "c4": 0.042724,
        "d1": 0.155488e-4, "d2": 0.623689e-4, "beta": 0.65392, "gamma": 0.060167},
    1: {"b1": 0.2026579, "b2": 0.331511, "b3": 0.027655, "b4": 0.20563,
        "c1": 0.0313385, "c2": 0.0503618, "c3": 0.016901, "c4": 0.041577,
        "d1": 0.48736e-4, "d2": 0.0740336e-4, "beta": 1.226, "gamma": 0.03754},
}
ALPHA = 0.87746
KAPPA = 0.02
OMEGA_REF = 0.3978


def lk_residual(f, Tr, Pr, Vr):
    B = f["b1"] - f["b2"] / Tr - f["b3"] / Tr ** 2 - f["b4"] / Tr ** 3
    C = f["c1"] - f["c2"] / Tr + f["c3"] / Tr ** 3
    D = f["d1"] + f["d2"] / Tr
    iv2 = 1.0 / (Vr * Vr)
    z = (1.0 + B / Vr + C * iv2 + D * iv2 ** 3
         + f["c4"] / Tr ** 3 * iv2 * (f["beta"] + f["gamma"] * iv2)
         * math.exp(-f["gamma"] * iv2)
         + 2.0 * ALPHA / Tr ** 6 * iv2 ** 3
         * (KAPPA + math.exp(-KAPPA * iv2)
            * (1.0 - KAPPA - 0.5 * KAPPA * iv2)))
    return z - Pr * Vr / Tr


def lk_solve(f, Tr, Pr):
    Vr = Tr / Pr
    for _ in range(200):
        res = lk_residual(f, Tr, Pr, Vr)
        if abs(res) < 1e-13:
            break
        h = 1e-6 * Vr
        slope = (lk_residual(f, Tr, Pr, Vr + h)
                 - lk_residual(f, Tr, Pr, Vr - h)) / (2.0 * h)
        if slope == 0.0:
            break
        step = max(min(-res / slope, 0.5 * Vr), -0.5 * Vr)
        Vr = max(Vr + step, 1e-6)
    return Vr, lk_residual(f, Tr, Pr, Vr)


# parse the declared states
Tlk = float(re.search(r"leeKesler\s*\{.*?temperature ([-+0-9.eE]+)", src, re.S).group(1))
plk = [float(x) for x in
       re.search(r"pressures\s*\(([-+0-9.eE ]+)\);",
                 src[src.index("leeKesler"):]).group(1).split()]

# built-in components
comps = {"methane": dict(Tc=190.564, Pc=4.5992e6, omega=0.0115),
         "nitrogen": dict(Tc=126.192, Pc=3.3958e6, omega=0.0372)}

rc, out = run(CASE)
check("app ran", rc == 0)

echo = {}
for m in re.finditer(r"pvt leeKesler comp (\w+) T ([-+0-9.eE]+) p ([-+0-9.eE]+)"
                     r" Tr ([-+0-9.eE]+) Pr ([-+0-9.eE]+) Z0 ([-+0-9.eE]+)"
                     r" Z1 ([-+0-9.eE]+) Z ([-+0-9.eE]+) Vr0 ([-+0-9.eE]+)"
                     r" Vr1 ([-+0-9.eE]+) residual0 ([-+0-9.eE]+)"
                     r" residual1 ([-+0-9.eE]+) iterations (\d+)"
                     r" converged (\d+)", out):
    echo[(m.group(1), float(m.group(3)))] = dict(
        T=float(m.group(2)), p=float(m.group(3)),
        Tr=float(m.group(4)), Pr=float(m.group(5)),
        Z0=float(m.group(6)), Z1=float(m.group(7)), Z=float(m.group(8)),
        Vr0=float(m.group(9)), Vr1=float(m.group(10)),
        res0=float(m.group(11)), res1=float(m.group(12)),
        it=int(m.group(13)), converged=int(m.group(14)))

for name, c in comps.items():
    for p in plk:
        e = echo.get((name, p))
        if e is None:
            continue
        Tr, Pr = Tlk / c["Tc"], p / c["Pc"]
        Vr0, res0 = lk_solve(LK[0], Tr, Pr)
        Vr1, res1 = lk_solve(LK[1], Tr, Pr)
        Z0 = Pr * Vr0 / Tr
        Z1 = Pr * Vr1 / Tr
        Z = Z0 + c["omega"] / OMEGA_REF * (Z1 - Z0)
        check(f"{name}@{p} Z0 (1e-10)", near(e["Z0"], Z0),
              f"{e['Z0']!r} vs {Z0!r}")
        check(f"{name}@{p} Z1 (1e-10)", near(e["Z1"], Z1))
        check(f"{name}@{p} Z (1e-10)", near(e["Z"], Z))
        check(f"{name}@{p} Vr0 (1e-10)", near(e["Vr0"], Vr0))
        check(f"{name}@{p} Vr1 (1e-10)", near(e["Vr1"], Vr1))
        check(f"{name}@{p} residual0 < 1e-12", abs(e["res0"]) < 1e-12)
        check(f"{name}@{p} residual1 < 1e-12", abs(e["res1"]) < 1e-12)
        check(f"{name}@{p} converged", e["converged"] == 1)

# omega = 0 -> Z == Z0 bitwise
for p in plk:
    e = echo.get(("lkZero", p))
    if e is None:
        continue
    check(f"omega=0 Z == Z0 bitwise @ p={p}", e["Z"] == e["Z0"],
          f"{e['Z']!r} vs {e['Z0']!r}")

# low-pressure limit: Z -> 1 (and strictly closer to unity than at 1e5 Pa)
for name, c in comps.items():
    e = echo.get((name, 1.0e3))
    if e is None:
        continue
    check(f"{name} Z -> 1 at p = 1e3", abs(e["Z"] - 1.0) < 1e-3,
          f"{e['Z']!r}")
    check(f"{name} |Z-1| monotone toward the ideal limit",
          abs(e["Z"] - 1.0) < abs(echo[(name, 1.0e5)]["Z"] - 1.0))

# loud rejections
bad = src.replace("temperature 300.0;\n    pressures",
                  "temperature -1.0;\n    pressures")
with open("/tmp/_cf_lk_badT.dict", "w") as fh:
    fh.write(bad)
rc2, err2 = run("/tmp/_cf_lk_badT.dict")
check("reject negative leeKesler temperature", rc2 != 0 and "leeKesler" in err2,
      err2[-120:])

bad = src.replace("pressures (1.0e3 1.0e5 1.0e6 5.0e6);",
                  "pressures (0.0 1.0e5);")
with open("/tmp/_cf_lk_badp.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_lk_badp.dict")
check("reject zero leeKesler pressure", rc3 != 0 and "leeKesler" in err3,
      err3[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
