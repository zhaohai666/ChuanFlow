#!/usr/bin/env python3
"""5.295 (I1): independent verification of the PSRK g^E mixing rule.

The Python re-derivation implements Michelsen's (1990) simplified
Huron-Vidal rule for SRK (lambda = -0.91) with the UNIFAC g^E arm from the
case-declared group tables (the full 5.290 model re-implemented here):

  a_mix = a_vdw + (b_mix / L) R T (gE/RT - sum_i x_i ln(b_mix/b_i))
  a_vdw = sum_ij x_i x_j sqrt(a_i a_j)(1 - k_ij),  b_mix = sum x_i b_i
  SRK: a_i = 0.42747 (R Tc)^2/Pc alpha, b_i = 0.08664 R Tc/Pc,
       alpha = (1 + m(1-sqrt(Tr)))^2, m = 0.480 + 1.574 w - 0.176 w^2

Judgements:
  * aVdw/bMix/gE_RT/aMix at 1e-12;
  * single-component twin (caseSingle.dict): aMix == aVdw BITWISE -- the
    g^E contribution arm is exactly zero, the rule degenerates to SRK;
  * loud rejection: a psrk block without the unifac arm.

usage: check_pvt_psrk.py <pvtExe> <caseDict>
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
SINGLE = os.path.join(os.path.dirname(CASE), "caseSingle.dict")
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


def parse_case(text):
    comps = {}
    order = []
    for m in re.finditer(r"(\w+)\s*\{\s*fraction ([-+0-9.eE]+);\s*Tc ([-+0-9.eE]+);"
                         r"\s*Pc ([-+0-9.eE]+);\s*omega ([-+0-9.eE]+);"
                         r"\s*molarMass ([-+0-9.eE]+);", text):
        comps[m.group(1)] = dict(frac=float(m.group(2)), Tc=float(m.group(3)),
                                 Pc=float(m.group(4)), omega=float(m.group(5)))
        order.append(m.group(1))
    s = sum(c["frac"] for c in comps.values())
    x = [comps[c]["frac"] / s for c in order]

    ub = text[text.index("unifac {"):]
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
            inter[(m.group(1), mm.group(1))] = (float(mm.group(2)),
                                                float(mm.group(3)),
                                                float(mm.group(4)))
    compgroups = {}
    cblock = re.search(r"componentGroups\s*\{(.*?)\n        \}", ub, re.S).group(1)
    for m in re.finditer(r"(\w+)\s*\{\s*((?:\w+\s+[-+0-9.eE]+;\s*)+)\}", cblock):
        compgroups[m.group(1)] = {mm.group(1): float(mm.group(2))
                                  for mm in re.finditer(r"(\w+)\s+([-+0-9.eE]+);",
                                                        m.group(2))}
    T = float(re.search(r"unifac\s*\{.*?temperature ([-+0-9.eE]+);", text,
                        re.S).group(1))
    return comps, order, x, groups, inter, compgroups, T


def unifac_gE(groups, inter, compgroups, order, x, T):
    def psi(m, n):
        a, b, c = inter.get((m, n), (0.0, 0.0, 0.0))
        return math.exp(-(a + b * T + c * T * T) / T)

    def group_ln_gamma(X):
        s = sum(groups[k]["Q"] * v for k, v in X.items())
        theta = {k: groups[k]["Q"] * v / s for k, v in X.items()}
        out = {}
        for k in X:
            s1 = sum(theta[m] * psi(groups[m]["main"], groups[k]["main"])
                     for m in X)
            s2 = 0.0
            for m in X:
                den = sum(theta[n] * psi(groups[n]["main"], groups[m]["main"])
                          for n in X)
                s2 += theta[m] * psi(groups[k]["main"], groups[m]["main"]) / den
            out[k] = groups[k]["Q"] * (1.0 - math.log(s1) - s2)
        return out

    n = len(order)
    r = [sum(v * groups[g]["R"] for g, v in compgroups[c].items()) for c in order]
    q = [sum(v * groups[g]["Q"] for g, v in compgroups[c].items()) for c in order]
    sumR = sum(x[i] * r[i] for i in range(n))
    sumQ = sum(x[i] * q[i] for i in range(n))
    Xmix = {}
    for i in range(n):
        for g, v in compgroups[order[i]].items():
            Xmix[g] = Xmix.get(g, 0.0) + x[i] * v
    lnGmix = group_ln_gamma(Xmix)
    ln = []
    for i in range(n):
        phiX = r[i] / sumR
        thPhi = (q[i] / sumQ) / phiX
        li = 5.0 * (r[i] - q[i]) - (r[i] - 1.0)
        sumXL = sum(x[j] * (5.0 * (r[j] - q[j]) - (r[j] - 1.0)) for j in range(n))
        lnC = math.log(phiX) + 5.0 * q[i] * math.log(thPhi) + li - phiX * sumXL
        lnGi = group_ln_gamma(dict(compgroups[order[i]]))
        lnR = sum(v * (lnGmix[g] - lnGi[g]) for g, v in compgroups[order[i]].items())
        ln.append(lnC + lnR)
    return sum(x[i] * ln[i] for i in range(n))


def psrk_recompute(comps, order, x, T):
    aI, bI = [], []
    for c in order:
        cc = comps[c]
        m = 0.480 + 1.574 * cc["omega"] - 0.176 * cc["omega"] ** 2
        alpha = (1 + m * (1 - math.sqrt(T / cc["Tc"]))) ** 2
        Rtc = R_GAS * cc["Tc"]
        aI.append(0.42748023354034 * Rtc * Rtc / cc["Pc"] * alpha)
        bI.append(0.08664007007534 * Rtc / cc["Pc"])
    aVdw = 0.0
    for i in range(len(order)):
        for j in range(len(order)):
            aVdw += x[i] * x[j] * math.sqrt(aI[i] * aI[j]) * (1.0 - 0.0)
    bMix = sum(x[i] * bI[i] for i in range(len(order)))
    return aVdw, bMix


# ---------- mixture arm ----------
comps, order, x, groups, inter, compgroups, Tu = parse_case(src)
pblock = src[src.index("psrk {"):]
Tps = float(re.search(r"psrk\s*\{\s*temperature ([-+0-9.eE]+);", pblock).group(1))
p = float(re.search(r"pressures\s*\(([-+0-9.eE]+)\);", src).group(1))

rc, out = run(CASE)
check("app ran", rc == 0)
m = re.search(r"pvt psrk T ([-+0-9.eE]+) p ([-+0-9.eE]+) aVdw ([-+0-9.eE]+)"
              r" aMix ([-+0-9.eE]+) bMix ([-+0-9.eE]+) gE_RT ([-+0-9.eE]+)"
              r" lambda ([-+0-9.eE]+)", out)
check("psrk echoed", m is not None)
e = dict(aVdw=float(m.group(3)), aMix=float(m.group(4)), bMix=float(m.group(5)),
         gE=float(m.group(6)), lam=float(m.group(7)))

aVdw, bMix = psrk_recompute(comps, order, x, Tps)
gE = unifac_gE(groups, inter, compgroups, order, x, Tps)
lnB = sum(x[i] * math.log(bMix / (0.08664007007534 * R_GAS * comps[c]["Tc"]
                                  / comps[c]["Pc"]))
          for i, c in enumerate(order))
L = -0.91
aMix = aVdw + (bMix / L) * R_GAS * Tps * (gE - lnB)

check("aVdw (1e-12)", near(e["aVdw"], aVdw), f"{e['aVdw']!r} vs {aVdw!r}")
check("bMix (1e-12)", near(e["bMix"], bMix))
check("gE_RT == UNIFAC gE (1e-12)", near(e["gE"], gE), f"{e['gE']!r} vs {gE!r}")
check("lambda == -0.91 bitwise", e["lam"] == L)
check("aMix (1e-12)", near(e["aMix"], aMix), f"{e['aMix']!r} vs {aMix!r}")
check("gE arm is live (aMix != aVdw)", e["aMix"] != e["aVdw"])

# ---------- single-component SRK degeneracy ----------
scomps, sorder, sx, sgroups, sinter, scompgroups, sTu = parse_case(open(SINGLE).read())
rc2, out2 = run(SINGLE)
check("single-component twin ran", rc2 == 0)
m2 = re.search(r"pvt psrk T [-+0-9.eE]+ p [-+0-9.eE]+ aVdw ([-+0-9.eE]+)"
               r" aMix ([-+0-9.eE]+) bMix ([-+0-9.eE]+) gE_RT ([-+0-9.eE]+)", out2)
check("single echoed", m2 is not None)
check("single gE_RT == 0 bitwise", float(m2.group(4)) == 0.0)
check("single aMix == aVdw BITWISE (SRK degeneracy)",
      float(m2.group(1)) == float(m2.group(2)),
      f"{m2.group(1)} vs {m2.group(2)}")
sa, sb = psrk_recompute(scomps, sorder, sx, sTu)
check("single aVdw == a_1 closed form (1e-12)", near(float(m2.group(1)), sa))

# ---------- loud rejection: psrk without the unifac arm ----------
bad = re.sub(r"psrk \{\s*temperature 330.15;\n    unifac \{.*?\n    \}\n\}",
             "psrk {\n    temperature 330.15;\n}", src, flags=re.S)
check("rejection case built", "unifac" not in bad[bad.index("psrk"):])
with open("/tmp/_cf_psrk_bad.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_psrk_bad.dict")
check("reject psrk without unifac arm", rc3 != 0 and "unifac" in err3,
      err3[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
