#!/usr/bin/env python3
"""5.293 (I1): independent verification of the CPA (SRK + Wertheim 1A)
kernel.

The Python re-derivation implements the published CPA state function:
  a_i^A = a1 exp(eta (1/T - 1/Tref))
  X_i   = (-1 + sqrt(1 + 8 rho a_i^A)) / (4 rho a_i^A)   (mass action, 1A)
  p     = RT/(v-b) - a/(v(v+b)) - (RT/2) sum x_i^2 (4X-2X^2-1) a_i^A / v^2
with the SRK arm from Soave (1972) on the kernel's exact omega constants
(0.42748023354034 / 0.08664007007534, identical to srk.cpp):
alpha = (1 + m(1-sqrt(Tr)))^2, m = 0.480+1.574w-0.176w^2.

Judgements:
  * X_i against the mass-action closed form at 1e-12;
  * the echoed v reproduces p to 1e-10 (the Newton witness);
  * SRK-degeneracy twin: a1 = 0 -> X == 1 BITWISE and v equals the SRK
    vapour cubic root at 1e-10;
  * loud rejections: negative a1, non-positive Tref.

usage: check_pvt_cpa.py <pvtExe> <caseDict>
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


# ---------- parse the case ----------
comps = {}
order = []
for m in re.finditer(r"(\w+)\s*\{\s*fraction ([-+0-9.eE]+);\s*Tc ([-+0-9.eE]+);"
                     r"\s*Pc ([-+0-9.eE]+);\s*omega ([-+0-9.eE]+);"
                     r"\s*molarMass ([-+0-9.eE]+);", src):
    comps[m.group(1)] = dict(fraction=float(m.group(2)), Tc=float(m.group(3)),
                             Pc=float(m.group(4)), omega=float(m.group(5)))
    order.append(m.group(1))
s = sum(comps[c]["fraction"] for c in order)
x = [comps[c]["fraction"] / s for c in order]

cbd = src[src.index("cpa {"):]
T = float(re.search(r"temperature ([-+0-9.eE]+);", cbd).group(1))
Tref = float(re.search(r"Tref ([-+0-9.eE]+);", cbd).group(1))
a1 = [float(v) for v in re.search(r"a1\s*\(([-+0-9.eE ]+)\);", cbd).group(1).split()]
eta = [float(v) for v in re.search(r"eta\s*\(([-+0-9.eE ]+)\);", cbd).group(1).split()]
plist = [float(v) for v in
         re.search(r"pressures\s*\(([-+0-9.eE ]+)\);", cbd).group(1).split()]


def srk_ab(c, t):
    m = 0.480 + 1.574 * c["omega"] - 0.176 * c["omega"] ** 2
    alpha = (1 + m * (1 - math.sqrt(t / c["Tc"]))) ** 2
    Rtc = R_GAS * c["Tc"]
    return (0.42748023354034 * Rtc * Rtc / c["Pc"] * alpha,
            0.08664007007534 * Rtc / c["Pc"])


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0:
        sq = math.sqrt(disc)
        return [math.copysign(abs(-q / 2 + sq) ** (1 / 3), -q / 2 + sq)
                + math.copysign(abs(-q / 2 - sq) ** (1 / 3), -q / 2 - sq) + shift]
    if p >= 0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m2 = 2.0 * math.sqrt(-p / 3.0)
    theta = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m2 * math.cos((theta + 2 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def srk_vapor_v(t, p):
    """Largest SRK Z root -> molar volume."""
    aI, bI = zip(*[srk_ab(comps[c], t) for c in order])
    aMix = sum(x[i] * x[j] * math.sqrt(aI[i] * aI[j])
               for i in range(len(order)) for j in range(len(order)))
    bMix = sum(x[i] * bI[i] for i in range(len(order)))
    A = aMix * p / (R_GAS * t) ** 2
    B = bMix * p / (R_GAS * t)
    roots = [z for z in cubic_real_roots(-1.0, A - B - B * B, -A * B) if z > B]
    return max(roots) * R_GAS * t / p


rc, out = run(CASE)
check("app ran", rc == 0)

comp_echo = {}
for m in re.finditer(r"pvt cpa comp (\w+) T ([-+0-9.eE]+) p ([-+0-9.eE]+)"
                     r" aSRK ([-+0-9.eE]+) bSRK ([-+0-9.eE]+)"
                     r" aAssoc ([-+0-9.eE]+) X ([-+0-9.eE]+)", out):
    comp_echo.setdefault(float(m.group(3)), {})[m.group(1)] = dict(
        aSRK=float(m.group(4)), bSRK=float(m.group(5)),
        aAssoc=float(m.group(6)), X=float(m.group(7)))
state_echo = {}
for m in re.finditer(r"pvt cpa T ([-+0-9.eE]+) p ([-+0-9.eE]+) v ([-+0-9.eE]+)"
                     r" aMix ([-+0-9.eE]+) bMix ([-+0-9.eE]+) iterations (\d+)"
                     r" residual ([-+0-9.eE]+) converged (\d+)", out):
    state_echo[float(m.group(2))] = dict(
        v=float(m.group(3)), aMix=float(m.group(4)), bMix=float(m.group(5)),
        res=float(m.group(7)), conv=int(m.group(8)))

for p in plist:
    v = state_echo[p]["v"]
    rho = 1.0 / v
    aI, bI = zip(*[srk_ab(comps[c], T) for c in order])
    aMix = sum(x[i] * x[j] * math.sqrt(aI[i] * aI[j])
               for i in range(len(order)) for j in range(len(order)))
    bMix = sum(x[i] * bI[i] for i in range(len(order)))
    check(f"p={p} aMix closed form (1e-12)", near(state_echo[p]["aMix"], aMix))
    check(f"p={p} bMix closed form (1e-12)", near(state_echo[p]["bMix"], bMix))
    for i, name in enumerate(order):
        e = comp_echo[p][name]
        aAssoc = a1[i] * math.exp(eta[i] * (1.0 / T - 1.0 / Tref))
        check(f"p={p} {name} aAssoc (1e-12)", near(e["aAssoc"], aAssoc))
        g = rho * aAssoc
        X = 1.0 if g <= 0 else (-1.0 + math.sqrt(1.0 + 8.0 * g)) / (4.0 * g)
        check(f"p={p} {name} X mass-action closed form (1e-12)",
              near(e["X"], X), f"{e['X']!r} vs {X!r}")
    assoc = sum(x[i] ** 2 * (4 * comp_echo[p][order[i]]["X"]
                             - 2 * comp_echo[p][order[i]]["X"] ** 2 - 1)
                * comp_echo[p][order[i]]["aAssoc"] for i in range(len(order)))
    p_ref = (R_GAS * T * rho / (1.0 - bMix * rho)
             - aMix * rho * rho / (1.0 + bMix * rho)
             - 0.5 * R_GAS * T * rho * rho * assoc)
    check(f"p={p} v reproduces p (1e-10)", near(p_ref, p), f"{p_ref!r}")
    check(f"p={p} residual < 1e-10", abs(state_echo[p]["res"]) < 1e-10)
    check(f"p={p} converged", state_echo[p]["conv"] == 1)

# ---------- SRK-degeneracy twin: a1 = 0 ----------
twin = re.sub(r"a1\s*\([^)]*\);", "a1 (0 0);", cbd)
full = src.replace(cbd, twin)
with open("/tmp/_cf_cpa_srk.dict", "w") as fh:
    fh.write(full)
rc2, out2 = run("/tmp/_cf_cpa_srk.dict")
check("SRK twin ran", rc2 == 0)
for m in re.finditer(r"pvt cpa comp (\w+) T [-+0-9.eE]+ p ([-+0-9.eE]+)"
                     r" aSRK ([-+0-9.eE]+) bSRK ([-+0-9.eE]+)"
                     r" aAssoc ([-+0-9.eE]+) X ([-+0-9.eE]+)", out2):
    check(f"SRK twin {m.group(1)} X == 1 bitwise", float(m.group(6)) == 1.0,
          m.group(6))
    check(f"SRK twin {m.group(1)} aAssoc == 0 bitwise", float(m.group(5)) == 0.0)
for m in re.finditer(r"pvt cpa T [-+0-9.eE]+ p ([-+0-9.eE]+) v ([-+0-9.eE]+)",
                     out2):
    p = float(m.group(1))
    v_srk = srk_vapor_v(T, p)
    check(f"SRK twin v == SRK vapour root (1e-10) @ p={p}",
          near(float(m.group(2)), v_srk), f"{m.group(2)} vs {v_srk!r}")

# ---------- loud rejections ----------
bad = re.sub(r"a1\s*\([^)]*\);", "a1 (-0.001 0.006);", cbd)
with open("/tmp/_cf_cpa_bad.dict", "w") as fh:
    fh.write(src.replace(cbd, bad))
rc3, err3 = run("/tmp/_cf_cpa_bad.dict")
check("reject negative association strength", rc3 != 0 and "non-negative" in err3,
      err3[-120:])

bad = re.sub(r"Tref [-+0-9.eE]+;", "Tref -1.0;", cbd)
with open("/tmp/_cf_cpa_badTref.dict", "w") as fh:
    fh.write(src.replace(cbd, bad))
rc4, err4 = run("/tmp/_cf_cpa_badTref.dict")
check("reject non-positive Tref", rc4 != 0 and "Tref" in err4, err4[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
