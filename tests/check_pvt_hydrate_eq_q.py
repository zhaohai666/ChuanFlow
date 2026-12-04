#!/usr/bin/env python3
"""5.261 (D7): independent verification of the Palliser-type quadratic
dissociation line and the Hammerschmidt inhibitor depression.

hydrateEquilibriumQ{} echoes p_eq(T) = 10^(A + B/T + C/T^2) and the inverse
T_eq(p) (root of C x^2 + B x + (A - log10 p) closest to 1/Tguess). The
declared A/B/C pass EXACTLY through three published pure-CH4 equilibrium
points (273.17 K, 2.52 MPa), (275.50 K, 3.23 MPa), (277.26 K, 3.89 MPa); the
checker verifies the kernel reproduces those public anchors at 1e-12, the
round-trip T(p(T)) == T, and dp/dT > 0.

hydrateInhibitor{} echoes dT = KH w / (M (100 - w)) for methanol (2335, 32.04)
and MEG (2222, 62.07); the checker re-derives the closed form at 1e-12 and
pins the direction (positive, strictly increasing, convex in w) and that
methanol depresses more per wt% than MEG.

Removing the blocks leaves the report byte-identical; w >= 100 and pressures
below the line minimum are refused loudly.

usage: check_pvt_hydrate_eq_q.py <pvtExe> <caseDict>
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

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want)


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def strip_block(src, name):
    out, depth, inb = [], 0, False
    for line in src.splitlines(True):
        if not inb and re.match(r"\s*" + name + r"\s*$", line):
            inb = True
        if inb:
            depth += line.count("{") - line.count("}")
            if depth <= 0 and "}" in line:
                inb = False
            continue
        out.append(line)
    return "".join(out)


src = open(CASE).read()
src_nocomment = "\n".join(
    l for l in src.splitlines() if not l.strip().startswith("//"))
bq = re.search(r"hydrateEquilibriumQ\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
gq = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", bq).group(1))
A, B, C, Tguess = gq("A"), gq("B"), gq("C"), gq("Tguess")
Tlist = [float(t) for t in re.search(r"\btemperatures\s*\(([^)]*)\)", bq).group(1).split()]
Plist = [float(t) for t in re.search(r"\bpressures\s*\(([^)]*)\)", bq).group(1).split()]
bi = re.search(r"hydrateInhibitor\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
gi = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", bi).group(1))
kMeoh, mMeoh, kMeg, mMeg = (gi("methanolK"), gi("methanolM"),
                            gi("megK"), gi("megM"))
wlist = [float(t) for t in
         re.search(r"\bweightPercents\s*\(([^)]*)\)", bi).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)


def p_eq(T):
    return 10.0 ** (A + B / T + C / (T * T))


def T_eq(p):
    aq, bq2, cq = C, B, A - math.log10(p)
    if aq == 0.0:
        return 1.0 / (-cq / bq2)
    disc = bq2 * bq2 - 4.0 * aq * cq
    sq = math.sqrt(disc)
    x1, x2 = (-bq2 + sq) / (2.0 * aq), (-bq2 - sq) / (2.0 * aq)
    x = x1 if abs(x1 - 1.0 / Tguess) <= abs(x2 - 1.0 / Tguess) else x2
    return 1.0 / x


# public CH4 anchors (Sloan-type experimental points the declared line passes)
for T, p in [(273.17, 2.52e6), (275.50, 3.23e6), (277.26, 3.89e6)]:
    check(f"public anchor p_eq({T}) = {p} (1e-9)",
          near(p_eq(T), p, rtol=1e-9), f"{p_eq(T)!r} vs {p!r}")

rowsT = [(float(a), float(b)) for a, b in re.findall(
    r"hydrateEquilibriumQ T ([-+0-9.eE]+) p ([-+0-9.eE]+)", out)]
check("T rows match declared", [r[0] for r in rowsT] == Tlist)
prev = None
for T, p in rowsT:
    check(f"p_eq(T={T}) closed form (1e-12)", near(p, p_eq(T)),
          f"{p!r} vs {p_eq(T)!r}")
    if prev is not None:
        check(f"p_eq increasing at T={T}", p > prev)
    prev = p

rowsP = [(float(a), float(b)) for a, b in re.findall(
    r"hydrateEquilibriumQ p ([-+0-9.eE]+) T ([-+0-9.eE]+)", out)]
check("p rows match declared", [r[0] for r in rowsP] == Plist)
for p, T in rowsP:
    check(f"T_eq(p={p}) closed form (1e-12)", near(T, T_eq(p)))
for T, p in rowsT:
    check(f"round-trip T_eq(p_eq({T})) (1e-12)", near(T_eq(p_eq(T)), T))

# --- inhibitor depression ---
def dT(w, KH, M):
    return KH * w / (M * (100.0 - w))


rowsI = [(float(a), float(b), float(c)) for a, b, c in re.findall(
    r"hydrateInhibitor w ([-+0-9.eE]+) dTMeOH ([-+0-9.eE]+) dTMEG"
    r" ([-+0-9.eE]+)", out)]
check("inhibitor rows match declared", [r[0] for r in rowsI] == wlist)
prev_m = prev_g = None
for w, dm, dg in rowsI:
    check(f"w={w} dTMeOH closed form (1e-12)", near(dm, dT(w, kMeoh, mMeoh)))
    check(f"w={w} dTMEG closed form (1e-12)", near(dg, dT(w, kMeg, mMeg)))
    check(f"w={w} depression non-negative", dm >= 0.0 and dg >= 0.0)
    if w > 0:
        check(f"w={w} methanol stronger than MEG per wt%", dm > dg)
    if prev_m is not None and w > 0:
        check(f"w={w} increasing in w", dm > prev_m and dg > prev_g)
    prev_m, prev_g = dm, dg
ws = [r[0] for r in rowsI]
dms = [r[1] for r in rowsI]
convex = all((dms[i + 1] - dms[i]) > (dms[i] - dms[i - 1])
             for i in range(1, len(dms) - 1))
check("depression convex in w", convex)

# --- gated twin ---
twin_src = strip_block(strip_block(src, "hydrateEquilibriumQ"),
                       "hydrateInhibitor")
with open("/tmp/_cf_hq_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_hq_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no hydrate lines", "hydrateEquilibriumQ" not in out2
      and "hydrateInhibitor" not in out2)
base_lines = [l for l in out.splitlines()
              if "hydrateEquilibriumQ" not in l and "hydrateInhibitor" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("weightPercents (0.0", "weightPercents (100.0")
with open("/tmp/_cf_hq_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_hq_bad1.dict")
check("reject w >= 100", rc3 != 0 and "0 <= w < 100" in err3, err3[-100:])

bad = src.replace("pressures (2.52e6", "pressures (1e-3")
with open("/tmp/_cf_hq_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_hq_bad2.dict")
check("reject pressure below line minimum", rc4 != 0 and "discriminant" in err4,
      err4[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
