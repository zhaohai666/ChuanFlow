#!/usr/bin/env python3
"""Batch-9 (LLE): the isoactivity two-liquid split on the NRTL binary.

The kernel solves x_i^I gamma_i^I = x_i^II gamma_i^II with the feed balance
z_i = beta x_i^I + (1-beta) x_i^II. The checker verifies the CONVERGED STATE by
the defining equations (not by re-running the SS loop) and pins the NRTL gamma
with an independent Python re-derivation of the published binary form.
Judgements:
  * NRTL gamma at xI/xII re-derived at 1e-12 (proves the LLE used the declared
    model);
  * isoactivity x_i gamma_i equal across phases at 1e-9; mass balance + closure;
  * non-trivial split, phase I rich in water; symmetric tau => beta=0.5 and
    xI == reverse(xII); lnK == ln(gI/gII);
  * loud refusals: no activityModels, size mismatch, two models declared,
    non-positive temperature;
  * opt-in gate: stripping the lle block leaves the activityModels + flash
    report byte-identical.

usage: check_pvt_lle.py <pvtExe> <caseDict>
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

TAU = 4.0
ALPHA = 0.2
Z = [0.5, 0.5]
T = 300.0

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-9, atol=1e-12):
    return abs(got - want) <= rtol * abs(want) + atol


def nrtl_gamma(x):
    """Independent binary NRTL (Renon-Prausnitz) ln gamma -> gamma.
    tau_ii=0, tau_ij=TAU, G_ij=exp(-ALPHA*tau_ij)."""
    n = len(x)
    tau = [[0.0 if i == j else TAU for j in range(n)] for i in range(n)]
    G = [[1.0 if i == j else math.exp(-ALPHA * tau[i][j]) for j in range(n)]
         for i in range(n)]
    lng = []
    for i in range(n):
        s1 = sum(x[j] * tau[j][i] * G[j][i] for j in range(n)) / \
            sum(x[k] * G[k][i] for k in range(n))
        s2 = 0.0
        for j in range(n):
            den = sum(x[k] * G[k][j] for k in range(n))
            inner = sum(x[m] * tau[m][j] * G[m][j] for m in range(n)) / den
            s2 += x[j] * G[i][j] / den * (tau[i][j] - inner)
        lng.append(s1 + s2)
    return [math.exp(v) for v in lng]


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_tmp(text, tag):
    path = f"/tmp/_cf_lle_{tag}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return path


rc, out = run(CASE)
check("app ran", rc == 0)

m = re.search(r"pvt lle converged (\d) trivial (\d) iterations (\d+) beta ([-+0-9.eE]+)"
              r" iso ([-+0-9.eE]+) mb ([-+0-9.eE]+)", out)
check("lle summary echoed", m is not None)
conv, triv, iters = int(m.group(1)), int(m.group(2)), int(m.group(3))
beta, iso, mb = float(m.group(4)), float(m.group(5)), float(m.group(6))
check("converged non-trivial", conv == 1 and triv == 0)

comp = {}
for mm in re.finditer(r"pvt lle comp (\w+) xI ([-+0-9.eE]+) xII ([-+0-9.eE]+)"
                      r" gI ([-+0-9.eE]+) gII ([-+0-9.eE]+) lnK ([-+0-9.eE]+)", out):
    comp[mm.group(1)] = dict(xI=float(mm.group(2)), xII=float(mm.group(3)),
                             gI=float(mm.group(4)), gII=float(mm.group(5)),
                             lnK=float(mm.group(6)))
order = ["water", "oil"]
check("both components echoed", set(comp) == set(order))

xI = [comp[c]["xI"] for c in order]
xII = [comp[c]["xII"] for c in order]
gI = [comp[c]["gI"] for c in order]
gII = [comp[c]["gII"] for c in order]

# independent NRTL gamma re-derivation at the reported compositions
gI_ref = nrtl_gamma(xI)
gII_ref = nrtl_gamma(xII)
for i, c in enumerate(order):
    check(f"{c} gammaI == Python NRTL (1e-12)", near(gI[i], gI_ref[i], 1e-12, 1e-12),
          f"{gI[i]!r} vs {gI_ref[i]!r}")
    check(f"{c} gammaII == Python NRTL (1e-12)", near(gII[i], gII_ref[i], 1e-12, 1e-12))
    check(f"{c} lnK == ln(gI/gII) (1e-12)",
          near(comp[c]["lnK"], math.log(gI[i] / gII[i]), 1e-12, 1e-12))

# defining equations
for i, c in enumerate(order):
    check(f"{c} isoactivity xI gI == xII gII (1e-9)",
          near(xI[i] * gI[i], xII[i] * gII[i]))
    check(f"{c} mass balance z == beta xI + (1-beta) xII (1e-9)",
          near(Z[i], beta * xI[i] + (1 - beta) * xII[i]))
check("closure sum xI == 1", near(sum(xI), 1.0, 1e-12, 1e-12))
check("closure sum xII == 1", near(sum(xII), 1.0, 1e-12, 1e-12))
check("iso residual echoed tiny", iso < 1e-16, f"{iso!r}")
check("mb residual echoed tiny", mb < 1e-16, f"{mb!r}")

# non-trivial + direction + symmetry
check("split is non-trivial", abs(xI[0] - xII[0]) > 0.5)
check("phase I rich in water", xI[0] > xII[0])
check("symmetric tau => beta 0.5", near(beta, 0.5, 1e-9, 1e-9))
check("xI water == xII oil (symmetry)", near(xI[0], xII[1], 1e-9, 1e-9))
check("xI oil == xII water (symmetry)", near(xI[1], xII[0], 1e-9, 1e-9))

# loud refusals
# build an lle block with no activityModels present
stripped_am = src.replace("activityModels {", "activityModelsX {")
rc3, err3 = run(write_tmp(stripped_am, "noam"))
check("reject lle without activityModels",
      rc3 != 0 and "lle needs an activityModels" in err3, err3[-120:])

bad = src.replace("feed (0.5 0.5);", "feed (0.5);")
rc4, err4 = run(write_tmp(bad, "size"))
check("reject feed size mismatch",
      rc4 != 0 and "one value per component" in err4, err4[-120:])

bad = src.replace("temperature 300.0;\n    feed", "temperature -1.0;\n    feed")
rc5, err5 = run(write_tmp(bad, "negT"))
check("reject non-positive lle temperature",
      rc5 != 0 and "lle temperature must be positive" in err5, err5[-120:])

# two activity models declared -> LLE cannot pick one
bad = src.replace("        alpha { water { oil 0.2; } }\n    }",
                  "        alpha { water { oil 0.2; } }\n    }\n    wilson {\n"
                  "        molarVolumes (18e-6 100e-6);\n"
                  "        tau { water { oil 100.0; } oil { water 200.0; } }\n    }")
rc6, err6 = run(write_tmp(bad, "twomodel"))
check("reject two activity models for LLE",
      rc6 != 0 and "exactly one activity model" in err6, err6[-120:])

# opt-in gate: stripping the lle block keeps activityModels + flash identical
stripped = src[:src.index("\nlle {")]
rc7, out7 = run(write_tmp(stripped, "strip"))
check("stripped ran", rc7 == 0)
check("stripped has no lle lines", "pvt lle" not in out7)
check("report byte-identical without the lle block",
      [ln for ln in out.splitlines() if "pvt lle" not in ln] == out7.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
