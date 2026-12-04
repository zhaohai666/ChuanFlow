#!/usr/bin/env python3
"""5.290 (I1): independent verification of the UNIFAC / modified-Dortmund
activity-coefficient kernel.

The Python re-derivation here implements the published defining equations
from the CASE-DECLARED group tables only (no C++ output is trusted):

  original combinatorial (Fredenslund et al. 1975, z = 10):
    ln gC = ln(Phi/x) + 5 q ln(theta/Phi) + l - (Phi/x) sum(x l)
    l = 5 (r - q) - (r - 1),  r_i = sum nu R,  q_i = sum nu Q
  Dortmund combinatorial (Weidlich & Gmehling 1987):
    ln gC = 1 - V' + ln V' - 5 q (1 - V/F + ln(V/F)),  V' on r^(3/4)
  residual (both): Psi_mn = exp(-(a + b T + c T^2)/T) and the group solution

Judgements:
  * mixture lnGammaC/lnGammaR/lnGamma/gamma at 1e-12;
  * pure-ethanol point: gamma == 1 BITWISE (the model's own identity);
  * temperature-correction twin: switching model original -> dortmund with
    b = c = 0 leaves every lnGammaR BITWISE identical (the residual arm of
    Dortmund with zero temperature correction IS the original UNIFAC
    residual) while the combinatorial arm differs;
  * LYNGBY variant (5.290 follow-up, PIPESIM gap 11): Mod-UNIFAC (Lyngby)
    shares the Dortmund equation form, so cases/pvtUnifacLyngby/case.dict --
    identical declarations except the model word -- must reproduce the
    dortmund twin byte-for-byte, must still match the corrected-arm closed
    form at 1e-12, and must differ from `original` in the combinatorial arm
    while sharing its residual BITWISE;
  * gE_RT == sum x lnGamma consistency;
  * loud rejections: negative temperature, undeclared subgroup, unknown
    model word.

usage: check_pvt_unifac.py <pvtExe> <caseDict>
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


def near(got, want, rtol=1e-12, atol=1e-12):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


# ---------- parse the declared group model ----------
groups = {}
gblock = re.search(r"groups\s*\{(.*?)\n    \}", src, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*R ([-+0-9.eE]+);\s*Q ([-+0-9.eE]+);"
                     r"\s*main (\w+);", gblock):
    groups[m.group(1)] = dict(R=float(m.group(2)), Q=float(m.group(3)),
                              main=m.group(4))

inter = {}
iblock = re.search(r"interactions\s*\{(.*?)\n    \}", src, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*((?:\w+\s*\([^)]*\);\s*)+)\}", iblock):
    row = m.group(2)
    for mm in re.finditer(r"(\w+)\s*\(([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\);",
                          row):
        inter[(m.group(1), mm.group(1))] = (float(mm.group(2)),
                                            float(mm.group(3)),
                                            float(mm.group(4)))

compgroups = {}
cblock = re.search(r"componentGroups\s*\{(.*?)\n    \}", src, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\{\s*((?:\w+\s+[-+0-9.eE]+;\s*)+)\}", cblock):
    compgroups[m.group(1)] = {mm.group(1): float(mm.group(2))
                              for mm in re.finditer(r"(\w+)\s+([-+0-9.eE]+);",
                                                    m.group(2))}

comps = [m.group(1) for m in
         re.finditer(r"(\w+)\s*\{\s*fraction", src)]
T = float(re.search(r"unifac\s*\{.*?temperature ([-+0-9.eE]+)", src, re.S).group(1))
points = {}
pblock = re.search(r"points\s*\{(.*?)\n    \}", src, re.S).group(1)
for m in re.finditer(r"(\w+)\s*\(([-+0-9.eE ]+)\);", pblock):
    points[m.group(1)] = [float(v) for v in m.group(2).split()]

mains = sorted({g["main"] for g in groups.values()})


def psi(m, n, t):
    a, b, c = inter.get((m, n), (0.0, 0.0, 0.0))
    return math.exp(-(a + b * t + c * t * t) / t)


def group_ln_gamma(X):
    """X: dict subgroup -> group amount. Returns dict subgroup -> ln GAMMA_k."""
    s = sum(groups[k]["Q"] * v for k, v in X.items())
    theta = {k: groups[k]["Q"] * v / s for k, v in X.items()}
    out = {}
    for k in X:
        s1 = sum(theta[m] * psi(groups[m]["main"], groups[k]["main"], T)
                 for m in X)
        s2 = 0.0
        for m in X:
            den = sum(theta[n] * psi(groups[n]["main"], groups[m]["main"], T)
                      for n in X)
            s2 += theta[m] * psi(groups[k]["main"], groups[m]["main"], T) / den
        out[k] = groups[k]["Q"] * (1.0 - math.log(s1) - s2)
    return out


def unifac(x, dortmund):
    n = len(comps)
    r = [sum(v * groups[g]["R"] for g, v in compgroups[c].items()) for c in comps]
    q = [sum(v * groups[g]["Q"] for g, v in compgroups[c].items()) for c in comps]
    sumR = sum(x[i] * r[i] for i in range(n))
    sumQ = sum(x[i] * q[i] for i in range(n))
    lnC = []
    for i in range(n):
        if dortmund:
            sumR34 = sum(x[j] * r[j] ** 0.75 for j in range(n))
            Vp = r[i] ** 0.75 / sumR34
            if Vp <= 0.0:
                lnC.append(0.0)
                continue
            V = r[i] / sumR
            F = q[i] / sumQ
            vf = V / F
            lnC.append(1.0 - Vp + math.log(Vp)
                       - 5.0 * q[i] * (1.0 - vf + math.log(vf)))
        else:
            phiX = r[i] / sumR
            thPhi = (q[i] / sumQ) / phiX
            li = 5.0 * (r[i] - q[i]) - (r[i] - 1.0)
            sumXL = sum(x[j] * (5.0 * (r[j] - q[j]) - (r[j] - 1.0))
                        for j in range(n))
            lnC.append(math.log(phiX) + 5.0 * q[i] * math.log(thPhi)
                       + li - phiX * sumXL)
    Xmix = {}
    for i in range(n):
        for g, v in compgroups[comps[i]].items():
            Xmix[g] = Xmix.get(g, 0.0) + x[i] * v
    lnGmix = group_ln_gamma(Xmix)
    lnR = []
    for i in range(n):
        lnGi = group_ln_gamma(dict(compgroups[comps[i]]))
        lnR.append(sum(v * (lnGmix[g] - lnGi[g])
                       for g, v in compgroups[comps[i]].items()))
    ln = [lnC[i] + lnR[i] for i in range(n)]
    gE = sum(x[i] * ln[i] for i in range(n))
    return lnC, lnR, ln, [math.exp(v) for v in ln], r, q, gE


# ---------- run and parse the echo ----------
rc, out = run(CASE)
check("app ran", rc == 0)
check("unifac model echoed", "pvt unifac model original" in out)

echo = {}
for m in re.finditer(r"pvt unifac point (\w+) comp (\w+) x ([-+0-9.eE]+)"
                     r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+)"
                     r" lnGamma ([-+0-9.eE]+) gamma ([-+0-9.eE]+)"
                     r" r ([-+0-9.eE]+) q ([-+0-9.eE]+)", out):
    echo.setdefault(m.group(1), {})[m.group(2)] = dict(
        x=float(m.group(3)), lnC=float(m.group(4)), lnR=float(m.group(5)),
        ln=float(m.group(6)), gamma=float(m.group(7)),
        r=float(m.group(8)), q=float(m.group(9)))
ge = {}
for m in re.finditer(r"pvt unifac point (\w+) gE_RT ([-+0-9.eE]+)", out):
    ge[m.group(1)] = float(m.group(2))

check("every declared point echoed", set(echo) == set(points),
      f"{sorted(echo)} vs {sorted(points)}")

for pt, x in points.items():
    lnC, lnR, ln, gam, r, q, gE = unifac(x, dortmund=False)
    for i, name in enumerate(comps):
        e = echo.get(pt, {}).get(name)
        if e is None:
            continue
        check(f"{pt}/{name} lnGammaC (1e-12)", near(e["lnC"], lnC[i]),
              f"{e['lnC']!r} vs {lnC[i]!r}")
        check(f"{pt}/{name} lnGammaR (1e-12)", near(e["lnR"], lnR[i]),
              f"{e['lnR']!r} vs {lnR[i]!r}")
        check(f"{pt}/{name} lnGamma (1e-12)", near(e["ln"], ln[i]))
        check(f"{pt}/{name} gamma (1e-12)", near(e["gamma"], gam[i]))
        check(f"{pt}/{name} r/q closed form", near(e["r"], r[i]) and near(e["q"], q[i]))
    check(f"{pt} gE_RT == sum x lnGamma", near(ge.get(pt, 1e9), gE),
          f"{ge.get(pt)!r} vs {gE!r}")
    if name and pt == "pureEthanol":
        e = echo[pt]["ethanol"]
        check("pure ethanol gamma == 1 BITWISE", e["gamma"] == 1.0
              and e["lnC"] == 0.0 and e["lnR"] == 0.0,
              f"{e['gamma']!r}")

# ---------- temperature-correction twin: dortmund with b = c = 0 ----------
twin = src.replace("model original;", "model dortmund;")
with open("/tmp/_cf_unifac_dort.dict", "w") as fh:
    fh.write(twin)
rc2, out2 = run("/tmp/_cf_unifac_dort.dict")
check("dortmund twin ran", rc2 == 0)
echo2 = {}
for m in re.finditer(r"pvt unifac point (\w+) comp (\w+) x ([-+0-9.eE]+)"
                     r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+)", out2):
    echo2.setdefault(m.group(1), {})[m.group(2)] = dict(
        lnC=float(m.group(4)), lnR=float(m.group(5)))

for pt in points:
    for name in comps:
        a = echo.get(pt, {}).get(name)
        b = echo2.get(pt, {}).get(name)
        if a is None or b is None:
            continue
        check(f"dortmund twin {pt}/{name} lnGammaR BITWISE (b=c=0)",
              a["lnR"] == b["lnR"], f"{a['lnR']!r} vs {b['lnR']!r}")
        if pt == "mix":
            check(f"dortmund combinatorial arm live {pt}/{name}",
                  a["lnC"] != b["lnC"], f"{a['lnC']!r} vs {b['lnC']!r}")
        # and the Dortmund combinatorial matches its own closed form
        lnC, lnR, ln, gam, r, q, gE = unifac(points[pt], dortmund=True)
        i = comps.index(name)
        check(f"dortmund {pt}/{name} lnGammaC (1e-12)", near(b["lnC"], lnC[i]))

# ---------- LYNGBY variant: same form as dortmund, tables live in the case ---
# Mod-UNIFAC (Lyngby, Larsen/Thomsen/Rasmussen 1997) shares the Dortmund
# equation form (r^(3/4) corrected combinatorial + a + bT + cT^2 residual);
# the variants differ only in the fitted parameter tables, which this kernel
# never ships. So with identical case declarations lyngby must reproduce the
# dortmund twin exactly.
LYNGBY_CASE = os.path.join(os.path.dirname(os.path.dirname(CASE)),
                           "pvtUnifacLyngby", "case.dict")
check("lyngby twin case exists", os.path.isfile(LYNGBY_CASE), LYNGBY_CASE)
rc7, out7 = run(LYNGBY_CASE)
check("lyngby twin ran", rc7 == 0)
# The model-word echo line legitimately differs (it prints the declared
# word); every other line -- flash report and every unifac point number --
# must be byte for byte identical, the equation-form claim made concrete.
check("lyngby model word echoed", "pvt unifac model lyngby" in out7)
def numerics(text):
    return [ln for ln in text.splitlines() if "pvt unifac model " not in ln]
check("lyngby == dortmund byte-for-byte (same declarations)",
      numerics(out7) == numerics(out2), LYNGBY_CASE)

echoLy = {}
for m in re.finditer(r"pvt unifac point (\w+) comp (\w+) x ([-+0-9.eE]+)"
                     r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+)"
                     r" lnGamma ([-+0-9.eE]+)", out7):
    echoLy.setdefault(m.group(1), {})[m.group(2)] = dict(
        lnC=float(m.group(4)), lnR=float(m.group(5)), ln=float(m.group(6)))

for pt, x in points.items():
    lnC, lnR, ln, gam, r, q, gE = unifac(x, dortmund=True)
    for i, name in enumerate(comps):
        e = echoLy.get(pt, {}).get(name)
        if e is None:
            continue
        check(f"lyngby {pt}/{name} lnGammaC corrected arm (1e-12)",
              near(e["lnC"], lnC[i]), f"{e['lnC']!r} vs {lnC[i]!r}")
        check(f"lyngby {pt}/{name} lnGamma (1e-12)",
              near(e["ln"], ln[i]), f"{e['ln']!r} vs {ln[i]!r}")

for name in comps:
    a = echo.get("mix", {}).get(name)
    b = echoLy.get("mix", {}).get(name)
    if a is None or b is None:
        continue
    check(f"lyngby != original combinatorial mix/{name}",
          a["lnC"] != b["lnC"], f"{a['lnC']!r} vs {b['lnC']!r}")
    check(f"lyngby mix/{name} shares original residual BITWISE",
          a["lnR"] == b["lnR"], f"{a['lnR']!r} vs {b['lnR']!r}")

# ---------- loud rejections ----------
bad = src.replace("temperature 330.15;\n    groups", "temperature -1.0;\n    groups")
with open("/tmp/_cf_unifac_badT.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_unifac_badT.dict")
check("reject negative unifac temperature", rc3 != 0 and "unifac" in err3,
      err3[-120:])

bad = src.replace("water   { H2O 1; }", "water   { COOH 1; }")
with open("/tmp/_cf_unifac_badg.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_unifac_badg.dict")
check("reject undeclared subgroup", rc4 != 0 and "subgroup" in err4, err4[-120:])

bad = src.replace("CH3 1;", "CH3 -1;")
with open("/tmp/_cf_unifac_badn.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_unifac_badn.dict")
check("reject negative group count", rc5 != 0 and "positive" in err5,
      err5[-120:])

bad = src.replace("model original;", "model bogus;")
with open("/tmp/_cf_unifac_badmodel.dict", "w") as fh:
    fh.write(bad)
rc8, err8 = run("/tmp/_cf_unifac_badmodel.dict")
check("reject unknown unifac model word", rc8 != 0 and "lyngby" in err8,
      err8[-120:])

# ---------- opt-in gate: strip the block, report byte-identical ----------
stripped = src[:src.index("unifac {")]
with open("/tmp/_cf_unifac_stripped.dict", "w") as fh:
    fh.write(stripped)
rc6, out6 = run("/tmp/_cf_unifac_stripped.dict")
check("zero-declaration twin ran", rc6 == 0)
check("zero-declaration twin has no unifac lines", "unifac" not in out6)
base_lines = [ln for ln in out.splitlines() if "unifac" not in ln]
check("flash report identical after stripping the block",
      base_lines == out6.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
