#!/usr/bin/env python3
"""5.296 (I1): independent verification of the LCVM mixing rule.

The Python re-derivation implements Vilchez et al. (1992):
  a_MHV1 = a_vdw + (b/L) R T (gE/RT - sum x ln(b/b_i))   (PSRK arm, 5.295)
  a_HV   = a_vdw + (b/L) R T (gE/RT + sum x ln(b/b_i))   (Vidal arm)
  a_mix  = C a_HV + (1 - C) a_MHV1,  L = -0.91
with the UNIFAC g^E arm re-implemented from the case-declared tables.

Judgements:
  * aMHV1/aHV/aMix at 1e-12;
  * the linear combination reproduces C*aHV + (1-C)*aMHV1 BITWISE;
  * endpoint twins: rewriting the case to weight 0 makes aMix equal the
    MHV1 arm bitwise, weight 1 equal the HV arm bitwise (the PSRK family);
  * loud rejection: weight outside [0, 1].

usage: check_pvt_lcvm.py <pvtExe> <caseDict>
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


# ---------- parse ----------
comps = {}
order = []
for m in re.finditer(r"(\w+)\s*\{\s*fraction ([-+0-9.eE]+);\s*Tc ([-+0-9.eE]+);"
                     r"\s*Pc ([-+0-9.eE]+);\s*omega ([-+0-9.eE]+);"
                     r"\s*molarMass ([-+0-9.eE]+);", src):
    comps[m.group(1)] = dict(frac=float(m.group(2)), Tc=float(m.group(3)),
                             Pc=float(m.group(4)), omega=float(m.group(5)))
    order.append(m.group(1))
s = sum(c["frac"] for c in comps.values())
x = [comps[c]["frac"] / s for c in order]

ub = src[src.index("unifac {"):]
groups = {}
gblock = re.search(r"groups\s*\{(.*?)\n        \}", ub, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*R ([-+0-9.eE]+);\s*Q ([-+0-9.eE]+);"
                     r"\s*main (\w+);", gblock):
    groups[m.group(1)] = dict(R=float(m.group(2)), Q=float(m.group(3)),
                              main=m.group(4))
inter = {}
iblock = re.search(r"interactions\s*\{(.*?)\n        \}", ub, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*((?:\w+\s*\([^)]*\);\s*)+)\}", iblock):
    for mm in re.finditer(
            r"(\w+)\s*\(([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\);",
            m.group(2)):
        inter[(m.group(1), mm.group(1))] = (float(mm.group(2)), float(mm.group(3)),
                                            float(mm.group(4)))
compgroups = {}
cblock = re.search(r"componentGroups\s*\{(.*?)\n        \}", ub, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*((?:\w+\s+[-+0-9.eE]+;\s*)+)\}", cblock):
    compgroups[m.group(1)] = {mm.group(1): float(mm.group(2))
                              for mm in re.finditer(r"(\w+)\s+([-+0-9.eE]+);",
                                                    m.group(2))}
T = float(re.search(r"unifac\s*\{.*?temperature ([-+0-9.eE]+);", src,
                    re.S).group(1))
C = float(re.search(r"weight ([-+0-9.eE]+);", src).group(1))


def unifac_gE():
    def psi(m, n):
        a, b, c = inter.get((m, n), (0.0, 0.0, 0.0))
        return math.exp(-(a + b * T + c * T * T) / T)

    def glg(X):
        sq = sum(groups[k]["Q"] * v for k, v in X.items())
        th = {k: groups[k]["Q"] * v / sq for k, v in X.items()}
        out = {}
        for k in X:
            s1 = sum(th[m] * psi(groups[m]["main"], groups[k]["main"]) for m in X)
            s2 = 0.0
            for m in X:
                den = sum(th[n] * psi(groups[n]["main"], groups[m]["main"])
                          for n in X)
                s2 += th[m] * psi(groups[k]["main"], groups[m]["main"]) / den
            out[k] = groups[k]["Q"] * (1.0 - math.log(s1) - s2)
        return out

    n = len(order)
    r = [sum(v * groups[g]["R"] for g, v in compgroups[c].items()) for c in order]
    q = [sum(v * groups[g]["Q"] for g, v in compgroups[c].items()) for c in order]
    sR = sum(x[i] * r[i] for i in range(n))
    sQ = sum(x[i] * q[i] for i in range(n))
    Xmix = {}
    for i in range(n):
        for g, v in compgroups[order[i]].items():
            Xmix[g] = Xmix.get(g, 0.0) + x[i] * v
    lnGmix = glg(Xmix)
    ln = []
    for i in range(n):
        phiX = r[i] / sR
        thPhi = (q[i] / sQ) / phiX
        li = 5.0 * (r[i] - q[i]) - (r[i] - 1.0)
        sumXL = sum(x[j] * (5.0 * (r[j] - q[j]) - (r[j] - 1.0)) for j in range(n))
        lnC = math.log(phiX) + 5.0 * q[i] * math.log(thPhi) + li - phiX * sumXL
        lnGi = glg(dict(compgroups[order[i]]))
        lnR = sum(v * (lnGmix[g] - lnGi[g]) for g, v in compgroups[order[i]].items())
        ln.append(lnC + lnR)
    return sum(x[i] * ln[i] for i in range(n))


aI, bI = [], []
for c in order:
    cc = comps[c]
    mm = 0.480 + 1.574 * cc["omega"] - 0.176 * cc["omega"] ** 2
    alpha = (1 + mm * (1 - math.sqrt(T / cc["Tc"]))) ** 2
    Rtc = R_GAS * cc["Tc"]
    aI.append(0.42748023354034 * Rtc * Rtc / cc["Pc"] * alpha)
    bI.append(0.08664007007534 * Rtc / cc["Pc"])
aVdw = 0.0
for i in range(len(order)):
    for j in range(len(order)):
        aVdw += x[i] * x[j] * math.sqrt(aI[i] * aI[j]) * (1.0 - 0.0)
bMix = sum(x[i] * bI[i] for i in range(len(order)))
gE = unifac_gE()
lnB = sum(x[i] * math.log(bMix / bI[i]) for i in range(len(order)))
L = -0.91
K = (bMix / L) * R_GAS * T
aMHV1 = aVdw + K * (gE - lnB)
aHV = aVdw + K * (gE + lnB)
aMix = C * aHV + (1.0 - C) * aMHV1

rc, out = run(CASE)
check("app ran", rc == 0)
m = re.search(r"pvt lcvm T ([-+0-9.eE]+) p ([-+0-9.eE]+) weight ([-+0-9.eE]+)"
              r" aVdw ([-+0-9.eE]+) aMHV1 ([-+0-9.eE]+) aHV ([-+0-9.eE]+)"
              r" aMix ([-+0-9.eE]+) bMix ([-+0-9.eE]+) gE_RT ([-+0-9.eE]+)"
              r" lambda ([-+0-9.eE]+)", out)
check("lcvm echoed", m is not None)
e = dict(w=float(m.group(3)), aVdw=float(m.group(4)), aMHV1=float(m.group(5)),
         aHV=float(m.group(6)), aMix=float(m.group(7)), bMix=float(m.group(8)),
         gE=float(m.group(9)), lam=float(m.group(10)))

check("weight echoed", e["w"] == C)
check("lambda == -0.91 bitwise", e["lam"] == L)
check("aVdw (1e-12)", near(e["aVdw"], aVdw))
check("bMix (1e-12)", near(e["bMix"], bMix))
check("gE_RT (1e-12)", near(e["gE"], gE))
check("aMHV1 (1e-12)", near(e["aMHV1"], aMHV1), f"{e['aMHV1']!r} vs {aMHV1!r}")
check("aHV (1e-12)", near(e["aHV"], aHV), f"{e['aHV']!r} vs {aHV!r}")
check("aMix (1e-12)", near(e["aMix"], aMix))
check("linear combination BITWISE",
      e["aMix"] == e["w"] * e["aHV"] + (1.0 - e["w"]) * e["aMHV1"])
check("arms differ (size term live)", e["aHV"] != e["aMHV1"])

# ---------- endpoint twins ----------
for w, want, label in (("0", "aMHV1", "C=0 -> MHV1/PSRK arm"),
                       ("1", "aHV", "C=1 -> HV arm")):
    twin = src.replace("weight 0.3;", f"weight {w};")
    path = f"/tmp/_cf_lcvm_w{w}.dict"
    with open(path, "w") as fh:
        fh.write(twin)
    rc2, out2 = run(path)
    check(f"{label} ran", rc2 == 0)
    m2 = re.search(r"pvt lcvm T [-+0-9.eE]+ p [-+0-9.eE]+ weight [-+0-9.eE]+"
                   r" aVdw [-+0-9.eE]+ aMHV1 ([-+0-9.eE]+) aHV ([-+0-9.eE]+)"
                   r" aMix ([-+0-9.eE]+)", out2)
    check(f"{label} aMix == {want} BITWISE",
          float(m2.group(3)) == float(m2.group(1) if w == "0" else m2.group(2)),
          m2.group(3))

# ---------- loud rejection ----------
bad = src.replace("weight 0.3;", "weight 1.5;")
with open("/tmp/_cf_lcvm_badw.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_lcvm_badw.dict")
check("reject weight outside [0,1]", rc3 != 0 and "lcvm weight" in err3,
      err3[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
