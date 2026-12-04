#!/usr/bin/env python3
"""5.292 (I1): independent verification of the GERG-2008 subset (Helmholtz
engine).

The Python re-derivation here implements the published GERG-2008 functional
form from the case-declared coefficients only:
  p = rho R T (1 + delta alpha^r_delta)
with alpha^r = sum n delta^d tau^t exp(-delta^l) and the mixture architecture
  alpha^r_mix = sum_i x_i alpha^r_i(tau_i, delta_i),  delta_i = x_i rho/rhoc_i
plus the declared binary excess arm.

Judgements:
  * pure p(T, rho) closed form at 1e-10 against the declared residual;
  * mixture density Newton residual below 1e-10;
  * ideal-gas limit Z -> 1 (within 1e-6 at rho = 10 mol/m3);
  * mixture p at the solved rho is ABOVE the PR one-fluid p at the same
    (T, rho) -- the declared residual is positive, so the deviation
    direction is robust;
  * loud rejections: non-positive Tc, non-positive rhoc, non-positive
    temperature, non-positive density.

usage: check_pvt_gerg.py <pvtExe> <caseDict>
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


def near(got, want, rtol=1e-10, atol=1e-14):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


# ---------- parse declared fluids ----------
gblock = src[src.index("gerg {"):]
fluids = {}
for m in re.finditer(r"(\w+)\s*\{\s*Tc ([-+0-9.eE]+);\s*rhoc ([-+0-9.eE]+);"
                     r"\s*idealN\s*\(([-+0-9.eE ]+)\);\s*idealJ\s*\(([-+0-9.eE ]+)\);"
                     r"\s*residual\s*\(([-+0-9.eE ]+)\);", gblock):
    fluids[m.group(1)] = dict(
        Tc=float(m.group(2)), rhoc=float(m.group(3)),
        residual=[float(x) for x in m.group(6).split()])

excess = [float(x) for x in re.search(r"excess\s*\{.*?terms\s*\(([-+0-9.eE ]+)\);",
                                      gblock, re.S).group(1).split()]
excessTc = float(re.search(r"excess\s*\{\s*Tc ([-+0-9.eE]+);", gblock).group(1))
excessRhoc = float(re.search(r"rhoc ([-+0-9.eE]+);", gblock[gblock.index("excess"):]).group(1))

comps = {"methane": dict(x=0.5, Tc=190.564, Pc=4.5992e6, omega=0.0115),
         "nitrogen": dict(x=0.3, Tc=126.192, Pc=3.3958e6, omega=0.0372),
         "carbonDioxide": dict(x=0.2, Tc=304.128, Pc=7.3773e6, omega=0.2239)}
x = [comps[c]["x"] for c in ("methane", "nitrogen", "carbonDioxide")]


def helmholtz_delta_alpha(fluid, tau, delta):
    s = 0.0
    for i in range(0, len(fluid["residual"]), 4):
        n, d, t, l = fluid["residual"][i:i + 4]
        dd = delta ** d
        gate = math.exp(-delta ** l) if l != 0 else 1.0
        v = n * dd * tau ** t * gate
        dl = l * delta ** l if l != 0 else 0.0
        s += v * (d - dl)
    return s


def gerg_pressure(xvec, T, rho):
    s = 0.0
    for i, name in enumerate(("methane", "nitrogen", "carbonDioxide")):
        f = fluids[name]
        tau = f["Tc"] / T
        delta = xvec[i] * rho / f["rhoc"]
        if delta > 0.0:
            s += xvec[i] * helmholtz_delta_alpha(f, tau, delta)
    if len(excess) > 0:
        tau = excessTc / T
        delta = rho / excessRhoc
        s_ex = 0.0
        for i in range(0, len(excess), 4):
            n, d, t, l = excess[i:i + 4]
            dd = delta ** d
            gate = math.exp(-delta ** l) if l != 0 else 1.0
            v = n * dd * tau ** t * gate
            dl = l * delta ** l if l != 0 else 0.0
            s_ex += v * (d - dl)
        s += xvec[0] * xvec[1] * s_ex
    return rho * R_GAS * T * (1.0 + s)


def pr_kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w ** 3


def pr_pressure(xvec, T, rho):
    """PR cubic p = rho R T / (1 - b rho) - a rho^2 / (1 + 2 b rho - b^2 rho^2)."""
    a_i = []
    b_i = []
    for name in ("methane", "nitrogen", "carbonDioxide"):
        c = comps[name]
        Rtc = R_GAS * c["Tc"]
        kappa = pr_kappa(c["omega"])
        alpha = (1 + kappa * (1 - math.sqrt(T / c["Tc"]))) ** 2
        a_i.append(0.45723552892138218 * Rtc * Rtc / c["Pc"] * alpha)
        b_i.append(0.07779607390388846 * Rtc / c["Pc"])
    b_mix = sum(xvec[i] * b_i[i] for i in range(3))
    a_mix = 0.0
    for i in range(3):
        for j in range(3):
            a_mix += xvec[i] * xvec[j] * math.sqrt(a_i[i] * a_i[j])
    return rho * R_GAS * T / (1.0 - b_mix * rho) - a_mix * rho * rho / (
        1.0 + 2.0 * b_mix * rho - b_mix * b_mix * rho * rho)


rc, out = run(CASE)
check("app ran", rc == 0)

# pure p(T, rho)
for m in re.finditer(r"pvt gerg pure (\w+) T ([-+0-9.eE]+) rho ([-+0-9.eE]+)"
                     r" p ([-+0-9.eE]+)", out):
    name, T, rho, p = m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4))
    f = fluids[name]
    xi = [1.0 if n == name else 0.0
          for n in ("methane", "nitrogen", "carbonDioxide")]
    p_ref = gerg_pressure(xi, T, rho)
    check(f"pure {name} p(T={T}, rho={rho}) (1e-10)", near(p, p_ref),
          f"{p!r} vs {p_ref!r}")

# mixture density solve
for m in re.finditer(r"pvt gerg mix T ([-+0-9.eE]+) p ([-+0-9.eE]+)"
                     r" rho ([-+0-9.eE]+) iterations (\d+)"
                     r" residual ([-+0-9.eE]+) converged (\d+)", out):
    T, p, rho, it, res, conv = (float(m.group(1)), float(m.group(2)),
                                float(m.group(3)), int(m.group(4)),
                                float(m.group(5)), int(m.group(6)))
    check(f"mix@{T},{p} residual < 1e-10", abs(res) < 1e-10, f"{res!r}")
    check(f"mix@{T},{p} converged", conv == 1)
    # p(T, rho_solved) == p_target
    p_check = gerg_pressure(x, T, rho)
    check(f"mix@{T},{p} p(rho_solved) == p_target (1e-10)", near(p_check, p))
    # direction vs PR at the same (T, rho)
    p_pr = pr_pressure(x, T, rho)
    check(f"mix@{T},{p} gerg p > PR p at same rho", p > p_pr,
          f"{p!r} vs {p_pr!r}")

# ideal-gas limit at rho = 10 mol/m3
for m in re.finditer(r"pvt gerg pure (\w+) T 200.0 rho 10.0 p ([-+0-9.eE]+)", out):
    p = float(m.group(2))
    Z = p / (10.0 * R_GAS * 200.0)
    check(f"ideal limit {m.group(1)} at rho=10", abs(Z - 1.0) < 1e-6,
          f"Z={Z!r}")

# loud rejections
bad = src.replace("Tc 190.564;", "Tc -1.0;")
with open("/tmp/_cf_gerg_badTc.dict", "w") as fh:
    fh.write(bad)
rc2, err2 = run("/tmp/_cf_gerg_badTc.dict")
check("reject non-positive Tc", rc2 != 0 and "Tc" in err2, err2[-120:])

bad = src.replace("rhoc 10139.12;", "rhoc 0.0;")
with open("/tmp/_cf_gerg_badrhoc.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_gerg_badrhoc.dict")
check("reject non-positive rhoc", rc3 != 0 and "rhoc" in err3, err3[-120:])

bad = src.replace("temperatures (200.0 300.0);", "temperatures (-1.0 300.0);")
with open("/tmp/_cf_gerg_badT.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_gerg_badT.dict")
check("reject negative temperature", rc4 != 0 and "gerg" in err4, err4[-120:])

bad = src.replace("densities (10.0 4000.0);", "densities (-1.0 4000.0);")
with open("/tmp/_cf_gerg_badrho.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_gerg_badrho.dict")
check("reject negative density", rc5 != 0 and "gerg" in err5, err5[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
