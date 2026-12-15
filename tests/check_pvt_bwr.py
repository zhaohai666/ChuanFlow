#!/usr/bin/env python3
"""5.470 (EoS): independent verification of the BWR (1940) eight-constant
pure-form density kernel (src/pvt/src/bwr.cpp).

The Python re-derivation here solves the published equation (Cengel & Boles
Eq. 3-26, Table 3-4(b) constants; provenance chain Wark A-21M <- Cooper &
Goldfrank, Hydrocarbon Processing 46(12), 1967, p.141 <- BWR 1940) for rho
with the same damped-Newton recipe in the published unit system
(p kPa, rho kmol/m3), and never reads the kernel's own steps.

Judgements:
  * rho/Z at 1e-9/1e-10 against the independent Newton solve on every
    converged arm; echoed |residual| < 1e-6 Pa, iterations <= 100,
    converged == 1;
  * the RECORDED boundary arm (n-butane at 5.05 / 10 MPa, liquid root behind
    the van der Waals loop) must stay loud: converged == 0, iterations == 100,
    |residual| > 1e6 Pa;
  * the in-case coefficients override reproduces the built-in methane row
    bitwise (same coefficients, same state);
  * GOLDEN NIST anchors (webbook, Setzmann-Wagner, methane 300 K):
    0.1/5.05/10 MPa -> 40.158467/2203.4859/4685.9330 mol/m3, BWR within 0.5 %;
  * GOLDEN book worked example: nitrogen 175 K, v = 0.10505 m3/kmol gives
    10,009 kPa (Cengel & Boles Example 3-8, reproduced to < 1 kPa);
  * Z -> 1 at 1e2 Pa (|Z-1| < 1e-3) and strictly closer to unity than at
    1e5 Pa; Z < 1 at 1e5 Pa (negative second-coefficient arm, attractive);
  * rho strictly increasing with p at fixed T on the converged arms;
  * gated twin: stripping the bwr block leaves every other line byte-identical;
  * loud rejections: bwr temperature <= 0, pressure <= 0, a component without
    a table row (water), a coefficients entry with 7 values, a coefficients
    name outside the composition.

usage: check_pvt_bwr.py <pvtExe> <caseDict>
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


RU = 8.314462618  # kPa m3 / (kmol K)

# Cengel & Boles Table 3-4(b), published SI units (see Bwr.h).
TAB = {
    "methane":       dict(A0=187.91, B0=0.04260, C0=2.286e6, a=5.00,
                          b=0.003380, c=2.578e5, alpha=1.244e-4, gamma=0.0060),
    "nitrogen":      dict(A0=106.73, B0=0.04074, C0=8.164e5, a=2.54,
                          b=0.002328, c=7.379e4, alpha=1.272e-4, gamma=0.0053),
    "carbonDioxide": dict(A0=277.30, B0=0.04991, C0=1.404e7, a=13.86,
                          b=0.007210, c=1.511e6, alpha=8.470e-5, gamma=0.00539),
    "nButane":       dict(A0=1021.6, B0=0.12436, C0=1.006e8, a=190.68,
                          b=0.039998, c=3.205e7, alpha=1.101e-3, gamma=0.0340),
}


def bwr_p(k, T, rho):
    r2 = rho * rho
    r3 = r2 * rho
    return (RU * T * rho
            + (k["B0"] * RU * T - k["A0"] - k["C0"] / (T * T)) * r2
            + (k["b"] * RU * T - k["a"]) * r3
            + k["a"] * k["alpha"] * r3 * r3
            + (k["c"] * r3 / (T * T)) * (1.0 + k["gamma"] * r2)
            * math.exp(-k["gamma"] * r2))


def bwr_solve(k, T, pKPa, maxIter=100, tol=1e-10):
    rho = pKPa / (RU * T)
    res = bwr_p(k, T, rho) - pKPa
    it = 0
    while it < maxIter and abs(res) > tol:
        h = 1e-6 * rho
        slope = (bwr_p(k, T, rho + h) - bwr_p(k, T, rho - h)) / (2.0 * h)
        if not math.isfinite(slope) or slope == 0.0:
            break
        step = max(min(-res / slope, 0.5 * rho), -0.5 * rho)
        rho = max(rho + step, 1e-9)
        res = bwr_p(k, T, rho) - pKPa
        it += 1
    return rho, res, it, abs(res) <= tol


# ---- parse the declared bwr states -------------------------------------
Tb = float(re.search(r"bwr\s*\{\s*temperature ([-+0-9.eE]+)", src).group(1))
pb = [float(x) for x in
      re.search(r"pressures\s*\(([-+0-9.eE ]+)\);",
                src[src.index("bwr {"):]).group(1).split()]

# in-case coefficient rows (override / extension of the built-in table)
declared = {}
cm = re.search(r"coefficients\s*\{([^}]*)\}", src, re.S)
if cm:
    for m in re.finditer(r"(\w+)\s*\(([-+0-9.eE ]+)\)\s*;", cm.group(1)):
        declared[m.group(1)] = dict(
            zip(["A0", "B0", "C0", "a", "b", "c", "alpha", "gamma"],
                [float(x) for x in m.group(2).split()]))

# composition members: bare "name 0.5;" and block "name { fraction ...; }"
compblock = re.search(r"composition \{(.*?)^\}", src, re.S | re.M).group(1)
comp_names = re.findall(r"^ {4}(\w+) (?:0\.\d+;|\{)", compblock, re.M)
comps = {n: declared.get(n) or TAB.get(n) for n in comp_names}

rc, out = run(CASE)
check("app ran", rc == 0)

echo = {}
for m in re.finditer(r"pvt bwr comp (\w+) T ([-+0-9.eE]+) p ([-+0-9.eE]+)"
                     r" rho ([-+0-9.eE]+) Z ([-+0-9.eE]+) residual"
                     r" ([-+0-9.eE]+) iterations (\d+) converged (\d+)", out):
    echo[(m.group(1), float(m.group(3)))] = dict(
        T=float(m.group(2)), p=float(m.group(3)), rho=float(m.group(4)),
        Z=float(m.group(5)), res=float(m.group(6)), it=int(m.group(7)),
        converged=int(m.group(8)))

check("echo line count", len(echo) == len(comps) * len(pb),
      f"{len(echo)} vs {len(comps) * len(pb)}")

# The recorded boundary: n-butane above 1 MPa cannot cross the van der Waals
# loop from the ideal-gas start; the kernel must report it, not fake it.
BOUNDARY = {("nButane", 5.05e6), ("nButane", 1.0e7)}

for name, k in comps.items():
    for p in pb:
        e = echo.get((name, p))
        if e is None:
            check(f"{name}@{p} echoed", False)
            continue
        check(f"{name}@{p} T echoed", e["T"] == Tb and e["p"] == p)
        rho, res, it, conv = bwr_solve(k, Tb, p / 1000.0)
        if (name, p) in BOUNDARY:
            check(f"{name}@{p} boundary stays loud (converged==0)",
                  e["converged"] == 0, f"{e['converged']}")
            check(f"{name}@{p} boundary hit the cap", e["it"] == 100,
                  f"it={e['it']}")
            check(f"{name}@{p} boundary residual is big", abs(e["res"]) > 1.0e6,
                  f"{e['res']!r} Pa")
            continue
        check(f"{name}@{p} converged", e["converged"] == 1)
        check(f"{name}@{p} iterations <= 100", e["it"] <= 100, f"it={e['it']}")
        check(f"{name}@{p} residual < 1e-6 Pa", abs(e["res"]) < 1e-6,
              f"{e['res']!r}")
        check(f"{name}@{p} rho (1e-9)", near(e["rho"], rho * 1000.0, rtol=1e-9),
              f"{e['rho']!r} vs {rho * 1000.0!r}")
        check(f"{name}@{p} Z (1e-10)",
              near(e["Z"], (p / 1000.0) / (RU * Tb * rho)))

# ---- in-case coefficients override reproduces the built-in row ---------
for p in pb:
    a = echo.get(("bwrCustom", p))
    m = echo.get(("methane", p))
    if a is None or m is None:
        check(f"override arm echoed @ {p}", False)
        continue
    check(f"bwrCustom == methane bitwise @ p={p} rho", a["rho"] == m["rho"])
    check(f"bwrCustom == methane bitwise @ p={p} Z", a["Z"] == m["Z"])

# ---- GOLDEN anchors -----------------------------------------------------
NIST = {1.0e5: 40.158467, 5.05e6: 2203.4859, 1.0e7: 4685.9330}
for p, want in NIST.items():
    e = echo.get(("methane", p))
    if e is None:
        check(f"methane@{p} echoed for NIST anchor", False)
        continue
    dev = abs(e["rho"] / want - 1.0)
    check(f"methane@{p:.0f} Pa vs NIST webbook (within 0.5 %)", dev < 0.005,
          f"dev {dev * 100:.4f} %  got {e['rho']!r} want {want}")

# Book worked example (Cengel & Boles, nitrogen at 175 K, v = 0.10505
# m3/kmol -> 10,009 kPa). Pure-Python literature anchor on the equation.
p_book = bwr_p(TAB["nitrogen"], 175.0, 1.0 / 0.10505)
check("book worked example N2 175 K -> 10,009 kPa", abs(p_book - 10009.0) < 1.0,
      f"got {p_book:.3f} kPa")

# ---- directionality -----------------------------------------------------
for name in comps:
    e = echo.get((name, 1.0e2))
    if e is None:
        continue
    check(f"{name} Z -> 1 at p = 1e2", abs(e["Z"] - 1.0) < 1e-3, f"{e['Z']!r}")
    check(f"{name} |Z-1| monotone toward the ideal limit",
          abs(e["Z"] - 1.0) < abs(echo[(name, 1.0e5)]["Z"] - 1.0))
    check(f"{name} Z < 1 at 1e5 Pa 300 K (attractive arm)",
          echo[(name, 1.0e5)]["Z"] < 1.0, f"{echo[(name, 1.0e5)]['Z']!r}")

for name, k in comps.items():
    rhos = [echo[(name, p)]["rho"] for p in pb
            if (name, p) in echo and (name, p) not in BOUNDARY]
    check(f"{name} rho strictly increasing with p",
          all(b > a for a, b in zip(rhos, rhos[1:])), f"{rhos}")

# ---- gated twin: strip the bwr block, everything else byte-identical ----
def strip_block(text, key):
    i = text.index(key)
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
        j += 1
    raise SystemExit("unbalanced block: " + key)


twin = strip_block(src, "bwr {")
with open("/tmp/_cf_bwr_twin.dict", "w") as fh:
    fh.write(twin)
rc_t, out_t = run("/tmp/_cf_bwr_twin.dict")
check("twin ran", rc_t == 0)
check("twin byte-identical (bwr lines removed from the reference run)",
      out_t == "".join(line for line in out.splitlines(keepends=True)
                       if "pvt bwr comp " not in line))

# ---- loud rejections ----------------------------------------------------
bad = src.replace("temperature 300.0;\n    pressures (1.0e2",
                  "temperature -1.0;\n    pressures (1.0e2")
with open("/tmp/_cf_bwr_badT.dict", "w") as fh:
    fh.write(bad)
rc2, err2 = run("/tmp/_cf_bwr_badT.dict")
check("reject negative bwr temperature", rc2 != 0 and "bwr" in err2,
      err2[-120:])

bad = src.replace("pressures (1.0e2 1.0e5 5.05e6 1.0e7);",
                  "pressures (0.0 1.0e5);")
with open("/tmp/_cf_bwr_badp.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bwr_badp.dict")
check("reject zero bwr pressure", rc3 != 0 and "bwr" in err3, err3[-120:])

bad = src.replace("nButane 0.20;", "water 0.20;")
with open("/tmp/_cf_bwr_badwater.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bwr_badwater.dict")
check("reject component without a published row (water)",
      rc4 != 0 and "bwr" in err4 and "water" in err4, err4[-120:])

bad = src.replace("bwrCustom (187.91 0.04260 2.286e6 5.00 0.003380 2.578e5"
                  " 1.244e-4 0.0060);",
                  "bwrCustom (187.91 0.04260 2.286e6 5.00 0.003380 2.578e5"
                  " 1.244e-4);")
with open("/tmp/_cf_bwr_bad7.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_bwr_bad7.dict")
check("reject coefficients entry with 7 values",
      rc5 != 0 and "8 values" in err5, err5[-120:])

bad = src.replace("bwrCustom (187.91", "ghostC2 (187.91")
with open("/tmp/_cf_bwr_ghost.dict", "w") as fh:
    fh.write(bad)
rc6, err6 = run("/tmp/_cf_bwr_ghost.dict")
check("reject coefficients name outside the composition",
      rc6 != 0 and "ghostC2" in err6, err6[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
