#!/usr/bin/env python3
"""5.255 (D7): independent verification of the LBC liquid/gas viscosity
density power law (declared-input closure).

The lbcViscosity{} echo is checked against the Lohrenz-Bray-Clark closed form
re-derived here with the kernel's own operation order:

  poly(rr) = 0.1023 + 0.023364 rr + 0.058533 rr^2 - 0.040758 rr^3
             + 0.0093324 rr^4
  residual = (poly^4 - 1e-4) / xi ;  mu = mu0 + residual ; Pa.s = cP * 1e-3

The lbcDiluteGas{} echo pins the dilute limit to the COMPONENT closed form:
per-component Stiel-Thodos dilute-gas viscosities (both Tr branches) mixed by
Herning-Zipperer sqrt(MW) weights, and at rr = 0 the total equals
mu0 + (0.1023^4 - 1e-4)/xi exactly. The density power law is strictly
increasing in rr. Removing the two blocks leaves every other report line
byte-identical (opt-in gate); non-physical inputs are refused loudly.

usage: check_pvt_lbc_visc.py <pvtExe> <caseDict>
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


def block_vals(name, keys):
    m = re.search(name + r"\s*\{([^}]*)\}", src_nocomment, re.S)
    body = m.group(1)
    vals = {}
    for k in keys:
        lm = re.search(r"\b" + k + r"\s*\(([^)]*)\)", body)
        if lm:
            vals[k] = [float(t) for t in lm.group(1).split()]
        else:
            sm = re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body)
            vals[k] = float(sm.group(1))
    return vals


lv = block_vals("lbcViscosity", ["xi", "mu0Cp", "reducedDensities"])
ld = block_vals("lbcDiluteGas",
                ["temperature", "fractions", "molarMasses", "Tcs", "Pcs"])

rc, out = run(CASE)
check("app ran", rc == 0)

# --- dilute-gas component closed form: Stiel-Thodos + Herning-Zipperer ---
def stiel_thodos_pa(T, Tc, Pc, MW):
    Tr = T / Tc
    xi = Tc ** (1.0 / 6.0) / (math.sqrt(MW) * (Pc / 101325.0) ** (2.0 / 3.0))
    if Tr > 1.5:
        mu_cp = 17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / xi
    else:
        mu_cp = 34.0e-5 * Tr ** 0.94 / xi
    return mu_cp * 1e-3


mus = [stiel_thodos_pa(ld["temperature"], Tc, Pc, MW)
       for Tc, Pc, MW in zip(ld["Tcs"], ld["Pcs"], ld["molarMasses"])]
echo_st = [float(m.group(1)) for m in
           re.finditer(r"lbcDiluteGas comp \d+ stielThodosPaS ([-+0-9.eE]+)", out)]
check("stiel-thodos count", len(echo_st) == len(mus))
for i, (e, m) in enumerate(zip(echo_st, mus)):
    check(f"comp {i} stiel-thodos (1e-12)", near(e, m), f"{e!r} vs {m!r}")

num = den = 0.0
for z, MW, mu in zip(ld["fractions"], ld["molarMasses"], mus):
    r = math.sqrt(MW)
    num += z * mu * r
    den += z * r
mu0_cp = num / den * 1e3
m0 = re.search(r"lbcDiluteGas mu0Cp ([-+0-9.eE]+)", out)
check("herning-zipperer mu0 (1e-12)", m0 and near(float(m0.group(1)), mu0_cp),
      f"{m0.group(1) if m0 else None} vs {mu0_cp!r}")

# --- density power law ---
def lbc_residual(rr, xi):
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr * rr
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    return (poly ** 4 - 1e-4) / xi


xi, mu0 = lv["xi"], lv["mu0Cp"]
dil = re.search(r"lbcViscosity diluteResidualCp ([-+0-9.eE]+)", out)
dil_want = (0.1023 ** 4 - 1e-4) / xi
check("dilute residual closed form (1e-12)",
      dil and near(float(dil.group(1)), dil_want),
      f"{dil.group(1) if dil else None} vs {dil_want!r}")

rows = [(float(m.group(1)), float(m.group(2)), float(m.group(3)),
         float(m.group(4))) for m in re.finditer(
    r"lbcViscosity rr ([-+0-9.eE]+) residualCp ([-+0-9.eE]+)"
    r" totalCp ([-+0-9.eE]+) totalPaS ([-+0-9.eE]+)", out)]
check("rr rows match declared list",
      [r[0] for r in rows] == lv["reducedDensities"])
prev = None
for rr, res, tot, pas in rows:
    want = lbc_residual(rr, xi)
    check(f"power law rr={rr} residual (1e-12)", near(res, want),
          f"{res!r} vs {want!r}")
    check(f"power law rr={rr} total (1e-12)", near(tot, mu0 + want))
    check(f"power law rr={rr} Pa.s (1e-12)", near(pas, (mu0 + want) * 1e-3))
    if prev is not None:
        check(f"power law rr={rr} increasing", res > prev)
    prev = res
dil_row = [r for r in rows if r[0] == 0.0]
check("dilute limit total = mu0 + dilute residual (1e-12)",
      dil_row and near(dil_row[0][2], mu0 + dil_want))

# --- gated twin: strip both blocks, rest byte-identical ---
twin_src = strip_block(strip_block(src, "lbcViscosity"), "lbcDiluteGas")
with open("/tmp/_cf_lbcvisc_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_lbcvisc_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no lbc lines", "lbcViscosity" not in out2
      and "lbcDiluteGas" not in out2)
base_lines = [l for l in out.splitlines()
              if "lbcViscosity" not in l and "lbcDiluteGas" not in l]
check("twin byte-identical elsewhere",
      base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("reducedDensities (0.0", "reducedDensities (-0.1")
with open("/tmp/_cf_lbcvisc_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_lbcvisc_bad1.dict")
check("reject negative reduced density", rc3 != 0 and "non-negative" in err3,
      err3[-100:])

bad = src.replace("xi 1.2345678e-3;", "xi 0.0;")
with open("/tmp/_cf_lbcvisc_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_lbcvisc_bad2.dict")
check("reject non-positive xi", rc4 != 0 and "positive xi" in err4, err4[-100:])

bad = src.replace("mu0Cp 8.642e-3;", "mu0Cp 0.0;")
with open("/tmp/_cf_lbcvisc_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_lbcvisc_bad3.dict")
check("reject non-positive mu0", rc5 != 0 and "dilute-gas" in err5, err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
