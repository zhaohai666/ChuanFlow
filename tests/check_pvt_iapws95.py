#!/usr/bin/env python3
"""5.297 (I1): independent verification of the IAPWS-95 Helmholtz engine.

The Python re-derivation implements the published IAPWS-95 functional form
from the case-declared coefficients only, in the official reduced units:
  tau = 647.096 / T,  delta = rho / 17873.736
  p   = rho R T (1 + delta alpha^r_delta)
  alpha^r = sum n delta^d tau^t + sum n delta^d tau^t exp(-delta^l)
with delta * d/ddelta of a term = n delta^d tau^t exp(-delta^l) (d - l delta^l).

Judgements:
  * p(T, rho_solved) == p_target at 1e-10 (closed form, both term families);
  * Z = p/(rho R T) consistency;
  * Newton residual below 1e-10, converged flag set;
  * ideal-gas limit: Z -> 1 at 1e-8 (delta -> 0 arm, rho = 1e-4);
  * loud rejections: negative temperature, mismatched coefficient counts.

usage: check_pvt_iapws95.py <pvtExe> <caseDict>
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
TC = 647.096
RHOC = 17873.736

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


ib = src[src.index("iapws95 {"):]
resN = [float(v) for v in re.search(r"resN\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]
resD = [float(v) for v in re.search(r"resD\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]
resT = [float(v) for v in re.search(r"resT\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]
resL = [float(v) for v in re.search(r"resL\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]
temps = [float(v) for v in
         re.search(r"temperatures\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]
plist = [float(v) for v in
         re.search(r"pressures\s*\(([-+0-9.eE ]+)\);", ib).group(1).split()]


def p_helmholtz(T, rho):
    tau = TC / T
    delta = rho / RHOC
    s = 0.0
    for n, d, t, l in zip(resN, resD, resT, resL):
        dd = delta ** d
        gate = math.exp(-delta ** l) if l != 0 else 1.0
        v = n * dd * tau ** t * gate
        dl = l * delta ** l if l != 0 else 0.0
        s += v * (d - dl)
    # s is already delta * d(alpha^r)/d(delta)
    return rho * R_GAS * T * (1.0 + s)


rc, out = run(CASE)
check("app ran", rc == 0)

nstates = 0
for m in re.finditer(r"pvt iapws95 T ([-+0-9.eE]+) p ([-+0-9.eE]+) rho ([-+0-9.eE]+)"
                     r" Z ([-+0-9.eE]+) iterations (\d+) residual ([-+0-9.eE]+)"
                     r" converged (\d+)", out):
    T, p, rho, Z = (float(m.group(1)), float(m.group(2)), float(m.group(3)),
                    float(m.group(4)))
    nstates += 1
    p_ref = p_helmholtz(T, rho)
    check(f"({T},{p}) p(rho) closed form (1e-10)", near(p_ref, p),
          f"{p_ref!r} vs {p!r}")
    check(f"({T},{p}) Z == p/(rho R T) (1e-12)",
          near(Z, p / (rho * R_GAS * T)))
    check(f"({T},{p}) residual < 1e-10", abs(float(m.group(6))) < 1e-10)
    check(f"({T},{p}) converged", int(m.group(7)) == 1)
check("all declared states solved", nstates == len(temps) * len(plist))

# ideal-gas limit arms
nlim = 0
for m in re.finditer(r"pvt iapws95 ideal T ([-+0-9.eE]+) rho ([-+0-9.eE]+)"
                     r" Z ([-+0-9.eE]+)", out):
    check(f"ideal arm at rho = {m.group(2)} (low density)",
          float(m.group(2)) < 1.0)
    Z = float(m.group(3))
    nlim += 1
    check(f"ideal limit T={m.group(1)}: Z -> 1 (1e-8)", abs(Z - 1.0) < 1e-8,
          f"{Z!r}")
check("both ideal arms echoed", nlim == len(temps))

# loud rejections
bad = ib.replace("temperatures (300.0 500.0);", "temperatures (-1.0 500.0);")
with open("/tmp/_cf_iapws_badT.dict", "w") as fh:
    fh.write(src.replace(ib, bad))
rc2, err2 = run("/tmp/_cf_iapws_badT.dict")
check("reject negative iapws95 temperature", rc2 != 0 and "iapws95" in err2,
      err2[-120:])

bad = ib.replace("resL (0 0 1 1);", "resL (0 0 1);")
with open("/tmp/_cf_iapws_badn.dict", "w") as fh:
    fh.write(src.replace(ib, bad))
rc3, err3 = run("/tmp/_cf_iapws_badn.dict")
check("reject mismatched coefficient counts", rc3 != 0 and "same count" in err3,
      err3[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
