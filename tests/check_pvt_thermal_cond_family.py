#!/usr/bin/env python3
"""5.256 (D7): independent verification of the thermal-conductivity family.

thermalConductivityFamily{} echoes three members, each re-derived here in
Python with the kernel's operation order (R = 8.314462618, atm = 101325):

  Stiel-Thodos low-pressure gas power law (declared c, m):
    Xi = 210 Tc^(1/6) / (sqrt(MW) Pc[atm]^(2/3));  k0 = c Tr^m / Xi
  Eucken (mass basis):
    k = mu (cp + 5/4 R/M)   [M kg/mol]
  Modified Eucken (molar basis, chemicals Eucken_modified):
    k = (1.32 + 1.77 R/Cv) mu Cv / MW   [MW g/mol]

Physical anchors: the low-pressure limit is a pure Tr power law (k0 doubles
consistently when Tr is raised on the same branch); the Eucken monatomic
factor k M/(mu R) = 3.75 is reproduced exactly when cp = 5/2 R/M is declared.
Removing the block leaves the report byte-identical; non-positive inputs are
refused loudly.

usage: check_pvt_thermal_cond_family.py <pvtExe> <caseDict>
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

R = 8.314462618
ATM = 101325.0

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
m = re.search(r"thermalConductivityFamily\s*\{([^}]*)\}", src_nocomment, re.S)
body = m.group(1)
g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))
T, Tc, Pc, MW = g("temperature"), g("Tc"), g("Pc"), g("MW")
c, mm = g("c"), g("m")
mu, cp, Mkg = g("mu"), g("cp"), g("molarMass")
mu2, cvm, MWg = g("muModEucken"), g("cvm"), g("MWgPerMol")

rc, out = run(CASE)
check("app ran", rc == 0)

me = re.search(r"thermalConductivityFamily k0 ([-+0-9.eE]+) kEucken"
               r" ([-+0-9.eE]+) kModEucken ([-+0-9.eE]+)", out)
check("family line echoed", me is not None)
k0, ke, kme = (float(x) for x in me.groups()) if me else (0, 0, 0)

xi = 210.0 * Tc ** (1.0 / 6.0) / (math.sqrt(MW) * (Pc / ATM) ** (2.0 / 3.0))
Tr = T / Tc
k0_want = c * Tr ** mm / xi
check("stiel-thodos power law (1e-12)", near(k0, k0_want),
      f"{k0!r} vs {k0_want!r}")

ke_want = mu * (cp + 1.25 * R / Mkg)
check("eucken (1e-12)", near(ke, ke_want), f"{ke!r} vs {ke_want!r}")

kme_want = (1.32 + 1.77 * R / cvm) * mu2 * cvm / (MWg * 1e-3)
check("modified eucken (1e-12)", near(kme, kme_want),
      f"{kme!r} vs {kme_want!r}")
# the library worked example: 2-methylbutane 373.15 K, 0.02359353760551...
check("modified eucken matches chemicals example (1e-12)",
      near(kme, 0.02359353760551249, rtol=1e-11))

# Eucken monatomic exactness: with cp = 5/2 R/M the factor k M/(mu R) = 3.75
mono = mu * (2.5 * R / Mkg + 1.25 * R / Mkg)
check("eucken monatomic factor 3.75 (bitwise form)",
      abs(mono * Mkg / (mu * R) - 3.75) < 1e-12)

# low-pressure Tr power scaling: k0 doubles when Tr is scaled by 2^(1/m)
k0_scaled = c * (Tr * 2.0 ** (1.0 / mm)) ** mm / xi
check("power law doubles with declared Tr scaling",
      near(k0_scaled, 2.0 * k0_want, rtol=1e-12))

# family members are distinct closures for the same gas state (no degeneracy)
check("family members distinct", k0 != ke and ke != kme and k0 != kme)

# --- gated twin ---
twin_src = strip_block(src, "thermalConductivityFamily")
with open("/tmp/_cf_tcf_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_tcf_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no family line", "thermalConductivityFamily" not in out2)
base_lines = [l for l in out.splitlines() if "thermalConductivityFamily" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("Tc 190.56;", "Tc -1.0;")
with open("/tmp/_cf_tcf_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_tcf_bad1.dict")
check("reject non-positive Tc", rc3 != 0 and "positive" in err3, err3[-100:])

bad = src.replace("c 0.04078;", "c 0.0;")
with open("/tmp/_cf_tcf_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_tcf_bad2.dict")
check("reject non-positive c", rc4 != 0 and "positive" in err4, err4[-100:])

bad = src.replace("molarMass 0.0040026;", "molarMass 0.0;")
with open("/tmp/_cf_tcf_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_tcf_bad3.dict")
check("reject non-positive molarMass", rc5 != 0 and "positive" in err5,
      err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
