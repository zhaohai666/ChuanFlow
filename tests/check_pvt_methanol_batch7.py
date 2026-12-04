#!/usr/bin/env python3
"""Batch-7: methanol (and MEG) inhibitor DOSAGE from the target depression.

The kernel forward arm is Hammerschmidt dT = KH w / (M (100 - w)); this
checker pins the batch-7 inverse w = 100 M dT / (KH + M dT) and the aqueous
mass rate rate = water * w / (100 - w). Judgements:
  * forward and inverse closed forms BITWISE (same operation order, 17-digit
    round-trip through the echo);
  * round-trip forward(inverse(dT)) == dT at 1e-12 relative;
  * w strictly increasing in dT, w(0)=0, methanol needs LESS wt% than MEG at
    the same dT (KH/M 2335/32.04 > 2222/62.07);
  * dose rate closed form BITWISE, zero at dT = 0;
  * loud rejections: negative dT, negative waterMassRate;
  * backward gate: a weightPercents-only block emits no Req/Dose lines;
  * opt-in gate: stripping the block leaves the flash report byte-identical.

usage: check_pvt_methanol_batch7.py <pvtExe> <caseDict>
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

K_MEOH, M_MEOH = 2335.0, 32.04
K_MEG, M_MEG = 2222.0, 62.07
WATER = 0.5

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-15):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_tmp(text, tag):
    path = f"/tmp/_cf_meoh_{tag}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return path


rc, out = run(CASE)
check("app ran", rc == 0)

fwd = []
for m in re.finditer(r"pvt hydrateInhibitor w ([-+0-9.eE]+) dTMeOH ([-+0-9.eE]+)"
                     r" dTMEG ([-+0-9.eE]+)", out):
    fwd.append(tuple(float(m.group(i)) for i in (1, 2, 3)))
inv = []
for m in re.finditer(r"pvt hydrateInhibitorReq dT ([-+0-9.eE]+) wMeOH ([-+0-9.eE]+)"
                     r" wMEG ([-+0-9.eE]+)", out):
    inv.append(tuple(float(m.group(i)) for i in (1, 2, 3)))
dose = []
for m in re.finditer(r"pvt hydrateInhibitorDose dT ([-+0-9.eE]+) rateMeOH ([-+0-9.eE]+)"
                     r" rateMEG ([-+0-9.eE]+)", out):
    dose.append(tuple(float(m.group(i)) for i in (1, 2, 3)))
check("forward arm echoed", len(fwd) == 4, str(len(fwd)))
check("inverse arm echoed", len(inv) == 4, str(len(inv)))
check("dose arm echoed", len(dose) == 4, str(len(dose)))

# forward closed form bitwise + round-trip through the inverse
for w, dtm, dtg in fwd:
    check(f"fwd w={w} MeOH bitwise", dtm == K_MEOH * w / (M_MEOH * (100.0 - w)))
    check(f"fwd w={w} MEG bitwise", dtg == K_MEG * w / (M_MEG * (100.0 - w)))

# inverse closed form bitwise, round-trip, monotonicity, methanol < MEG
prev = None
for dT, wm, wg in inv:
    check(f"inv dT={dT} MeOH bitwise", wm == 100.0 * M_MEOH * dT / (K_MEOH + M_MEOH * dT))
    check(f"inv dT={dT} MEG bitwise", wg == 100.0 * M_MEG * dT / (K_MEG + M_MEG * dT))
    check(f"inv dT={dT} round-trip MeOH (1e-12)",
          near(K_MEOH * wm / (M_MEOH * (100.0 - wm)), dT),
          f"{K_MEOH * wm / (M_MEOH * (100.0 - wm))!r} vs {dT!r}")
    check(f"inv dT={dT} round-trip MEG (1e-12)",
          near(K_MEG * wg / (M_MEG * (100.0 - wg)), dT))
    if dT == 0.0:
        check("inv dT=0 gives w=0", wm == 0.0 and wg == 0.0)
    if dT > 0.0:
        check(f"inv dT={dT} methanol needs less than MEG", wm < wg,
              f"{wm} vs {wg}")
    if prev is not None:
        check(f"inv monotone past dT={dT}", wm > prev[0] and wg > prev[1])
    prev = (wm, wg)

# dose closed form bitwise against the echoed w
for (dT, wm, wg), (dTd, rm, rg) in zip(inv, dose):
    check(f"dose dT={dT} arms agree", dTd == dT)
    check(f"dose dT={dT} MeOH rate bitwise", rm == WATER * wm / (100.0 - wm))
    check(f"dose dT={dT} MEG rate bitwise", rg == WATER * wg / (100.0 - wg))
    if dT == 0.0:
        check("dose dT=0 gives zero rate", rm == 0.0 and rg == 0.0)
check("dose grows with dT", dose[-1][1] > dose[1][1])

# loud rejections
bad = src.replace("requiredDepressions (0.0 5.0 10.0 20.0)",
                  "requiredDepressions (-1.0)")
rc2, err2 = run(write_tmp(bad, "negdT"))
check("reject negative dT", rc2 != 0 and "non-negative dT" in err2, err2[-120:])

bad = src.replace("waterMassRate 0.5;", "waterMassRate -0.5;")
rc3, err3 = run(write_tmp(bad, "negWater"))
check("reject negative waterMassRate",
      rc3 != 0 and "waterMassRate must be non-negative" in err3, err3[-120:])

# backward gate: weightPercents-only block emits no Req/Dose lines
old = src.replace("    requiredDepressions (0.0 5.0 10.0 20.0);\n", "")
old = old.replace("    waterMassRate 0.5;\n", "")
rc4, out4 = run(write_tmp(old, "legacy"))
check("legacy arm ran", rc4 == 0)
check("legacy arm has no Req/Dose lines",
      "hydrateInhibitorReq" not in out4 and "hydrateInhibitorDose" not in out4)
check("legacy forward lines identical to batch-7 run",
      [ln for ln in out.splitlines() if "pvt hydrateInhibitor w " in ln]
      == [ln for ln in out4.splitlines() if "pvt hydrateInhibitor w " in ln])

# opt-in gate
stripped = src[:src.index("hydrateInhibitor {")]
rc5, out5 = run(write_tmp(stripped, "strip"))
check("stripped ran", rc5 == 0)
check("stripped has no hydrateInhibitor lines", "hydrateInhibitor" not in out5)
check("flash report byte-identical without the block",
      [ln for ln in out.splitlines() if "hydrateInhibitor" not in ln]
      == out5.splitlines())

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
