#!/usr/bin/env python3
"""5.294 (I1): independent verification of the truncated virial kernel.

The Python re-derivation implements the published Tsonopoulos (1974) closed
form and the pressure-series truncation:
  B0 = 0.083 - 0.422 / Tr^1.6
  B1 = 0.139 - 0.172 / Tr^4.2
  B  = (R Tc / Pc) (B0 + omega B1 + B2),  B2 = 0 (non-polar arm)
  B' = B / (R T)
  Z  = 1 + (Bmix / RT) p + ((C - Bmix^2) / (RT)^2) p^2

Judgements:
  * B0/B1/B/Bp closed forms at 1e-12 per component;
  * mixture Z at 1e-12, v = Z R T / p and rho = M / v;
  * low-pressure limit: Z(1e3) - 1 within 1e-4 and strictly smaller in
    magnitude than Z(1e5) - 1 (the series is ordered by powers of p);
  * loud rejection: negative temperature.

usage: check_pvt_virial.py <pvtExe> <caseDict>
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

R_GAS = 8.314462618

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-16):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


comps = {"methane": dict(Tc=190.564, Pc=4.5992e6, omega=0.0115, M=0.016043, x=0.6),
         "nitrogen": dict(Tc=126.192, Pc=3.3958e6, omega=0.0372, M=0.028014, x=0.4)}

vblock = src[src.index("virial {"):]
T = float(re.search(r"temperature ([-+0-9.eE]+);", vblock).group(1))
plist = [float(v) for v in
         re.search(r"pressures\s*\(([-+0-9.eE ]+)\);", vblock).group(1).split()]
Cdecl = re.search(r"C\s*\(([-+0-9.eE ]+)\);", vblock)
Cmix = float(Cdecl.group(1).split()[0]) if Cdecl else 0.0

rc, out = run(CASE)
check("app ran", rc == 0)

# per-component B closed form (echoed at the first pressure state)
echoed_comp = {}
for m in re.finditer(r"pvt virial comp (\w+) T ([-+0-9.eE]+) B0 ([-+0-9.eE]+)"
                     r" B1 ([-+0-9.eE]+) B ([-+0-9.eE]+) Bp ([-+0-9.eE]+)", out):
    echoed_comp[m.group(1)] = dict(B0=float(m.group(3)), B1=float(m.group(4)),
                                   B=float(m.group(5)), Bp=float(m.group(6)))
check("every component echoed", set(echoed_comp) == set(comps))

Bmix = 0.0
for name, c in comps.items():
    Tr = T / c["Tc"]
    B0 = 0.083 - 0.422 / Tr ** 1.6
    B1 = 0.139 - 0.172 / Tr ** 4.2
    B = R_GAS * c["Tc"] / c["Pc"] * (B0 + c["omega"] * B1)
    Bp = B / (R_GAS * T)
    Bmix += c["x"] * B
    e = echoed_comp.get(name)
    if e:
        check(f"{name} B0 (1e-12)", near(e["B0"], B0), f"{e['B0']!r} vs {B0!r}")
        check(f"{name} B1 (1e-12)", near(e["B1"], B1))
        check(f"{name} B (1e-12)", near(e["B"], B))
        check(f"{name} B' = B/(RT) (1e-12)", near(e["Bp"], Bp))

Mmix = sum(c["x"] * c["M"] for c in comps.values())
state = {}
for m in re.finditer(r"pvt virial T ([-+0-9.eE]+) p ([-+0-9.eE]+) Bmix ([-+0-9.eE]+)"
                     r" Z ([-+0-9.eE]+) v ([-+0-9.eE]+) rho ([-+0-9.eE]+)", out):
    state[float(m.group(2))] = dict(Bmix=float(m.group(3)), Z=float(m.group(4)),
                                    v=float(m.group(5)), rho=float(m.group(6)))

for p in plist:
    RT = R_GAS * T
    Z = 1.0 + Bmix / RT * p + (Cmix - Bmix * Bmix) / (RT * RT) * p * p
    v = Z * RT / p
    rho = Mmix / v
    e = state.get(p)
    if e is None:
        continue
    check(f"p={p} Bmix (1e-12)", near(e["Bmix"], Bmix))
    check(f"p={p} Z (1e-12)", near(e["Z"], Z), f"{e['Z']!r} vs {Z!r}")
    check(f"p={p} v (1e-12)", near(e["v"], v))
    check(f"p={p} rho (1e-12)", near(e["rho"], rho))

# low-pressure limit
if 1.0e3 in state and 1.0e5 in state:
    check("Z -> 1 at p = 1e3", abs(state[1.0e3]["Z"] - 1.0) < 1e-4,
          f"{state[1.0e3]['Z']!r}")
    check("|Z-1| ordered by powers of p",
          abs(state[1.0e3]["Z"] - 1.0) < abs(state[1.0e5]["Z"] - 1.0))

# loud rejection
bad = vblock.replace("temperature 300.0;", "temperature -1.0;")
with open("/tmp/_cf_virial_badT.dict", "w") as fh:
    fh.write(src.replace(vblock, bad))
rc2, err2 = run("/tmp/_cf_virial_badT.dict")
check("reject negative virial temperature", rc2 != 0 and "virial" in err2,
      err2[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
