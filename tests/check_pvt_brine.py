#!/usr/bin/env python3
"""5.262 (D7): independent verification of brine properties.

brine{} echoes the McCain (1991) density, viscosity (atm + reservoir
pressure) and Osif (1988) compressibility for each declared salinity. Every
cell is re-derived here at 1e-12:

  rho_w[1b/ft3] = 62.368 + 0.438603 S + 1.60074e-3 S^2
  rho_w[kg/m3]  = rho_w * 16.018463374
  mu_w1[cp]     = A T^-B, A = 109.574 - 8.40564 S + 0.313314 S^2
                  + 8.72213e-3 S^3, B = 1.12166 - 2.63951e-2 S
                  + 6.79461e-4 S^2 + 5.47119e-5 S^3 - 1.55586e-6 S^4
  mu_w[cp]      = mu_w1 (0.9994 + 4.0295e-5 p + 3.1062e-9 p^2)
  Cw[1/psi]     = 1 / (7.033 p + 0.5415 S_mgL - 537.0 T + 403300),
                  S_mgL = 1e4 * S_wt%

The S = 0 row is the pure-water twin: density = 62.368, mu_w1 = 109.574
T^-1.12166, Cw = 1/(7.033 p - 537 T + 403300) -- the kernel's polynomials
collapse to these constants exactly, so the checker pins the twin at 1e-12.
Removing the block leaves the report byte-identical; salinity outside the
published domain is refused loudly.

usage: check_pvt_brine.py <pvtExe> <caseDict>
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

K_LB_FT3_TO_KG_M3 = 16.018463374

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
body = re.search(r"brine\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))
TF = g("temperatureF")
pPsia = g("pressurePsia")
Slist = [float(t) for t in
         re.search(r"\bsalinitiesWtPct\s*\(([^)]*)\)", body).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)


def rho_lbf(S):
    return 62.368 + 0.438603 * S + 1.60074e-3 * S * S


def mu_w1(S):
    A = (109.574 - 8.40564 * S + 0.313314 * S * S
         + 8.72213e-3 * S * S * S)
    S2 = S * S
    B = (1.12166 - 2.63951e-2 * S + 6.79461e-4 * S2
         + 5.47119e-5 * S2 * S - 1.55586e-6 * S2 * S2)
    return A * TF ** -B


def mu_w(S):
    return mu_w1(S) * (0.9994 + 4.0295e-5 * pPsia + 3.1062e-9 * pPsia * pPsia)


def Cw(S_mgL):
    return 1.0 / (7.033 * pPsia + 0.5415 * S_mgL - 537.0 * TF + 403300.0)


rows = [(float(a), float(b), float(c), float(d), float(e), float(f))
        for a, b, c, d, e, f in re.findall(
            r"pvt brine S ([-+0-9.eE]+) rhoLbFt3 ([-+0-9.eE]+) rhoKgM3"
            r" ([-+0-9.eE]+) muW1Cp ([-+0-9.eE]+) muWCp ([-+0-9.eE]+) cwPsiInv"
            r" ([-+0-9.eE]+)", out)]
check("row count matches salinities", len(rows) == len(Slist))

prev_rho = prev_mu = None
for (S, rl, rk, m1, mw, cw), S_decl in zip(rows, Slist):
    check(f"S={S} matches declared", near(S, S_decl))
    check(f"S={S} rhoLbFt3 (1e-12)", near(rl, rho_lbf(S)))
    check(f"S={S} rhoKgM3 (1e-12)", near(rk, rho_lbf(S) * K_LB_FT3_TO_KG_M3))
    check(f"S={S} muW1Cp (1e-12)", near(m1, mu_w1(S)))
    check(f"S={S} muWCp (1e-12)", near(mw, mu_w(S)))
    check(f"S={S} cwPsiInv (1e-12)", near(cw, Cw(S * 1.0e4)))
    if prev_rho is not None:
        check(f"S={S} rho increases with S", rl > prev_rho)
        check(f"S={S} mu increases with S", mw > prev_mu)
    prev_rho, prev_mu = rl, mw

# pure-water twin at S = 0
row0 = [r for r in rows if r[0] == 0.0]
check("S=0 row present", bool(row0))
r0 = row0[0]
check("S=0 pure-water density twin (1e-12)", near(r0[1], 62.368))
check("S=0 pure-water muW1 twin (1e-12)",
      near(r0[3], 109.574 * TF ** -1.12166))
check("S=0 pure-water Cw twin (1e-12)",
      near(r0[5], 1.0 / (7.033 * pPsia - 537.0 * TF + 403300.0)))

# --- gated twin ---
twin_src = strip_block(src, "brine")
with open("/tmp/_cf_br_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_br_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no brine lines", "pvt brine" not in out2)
base_lines = [l for l in out.splitlines() if "pvt brine" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("salinitiesWtPct (0.0 3.5 10.0 15.0 20.0);",
                  "salinitiesWtPct (0.0 3.5 10.0 15.0 26.0);")
with open("/tmp/_cf_br_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_br_bad1.dict")
check("reject Osif salinity out of domain", rc3 != 0 and "mg/L" in err3,
      err3[-100:])

bad = src.replace("temperatureF 150.0;", "temperatureF 0.0;")
with open("/tmp/_cf_br_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_br_bad2.dict")
check("reject non-positive T", rc4 != 0 and "positive" in err4, err4[-100:])

bad = src.replace("salinitiesWtPct (0.0", "salinitiesWtPct (-0.1")
with open("/tmp/_cf_br_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_br_bad3.dict")
check("reject negative salinity", rc5 != 0 and "0 <= S" in err5, err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
