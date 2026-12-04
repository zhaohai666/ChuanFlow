#!/usr/bin/env python3
"""5.331: independent verification of the pump design-diagnostic layer.

Rod pump (chflow-1d-steady pumpDesign{}): every diagnostic is arithmetic on
the dynamometer card the base solve already reports --

    load   : maxLoad / ratedPeakLoad
    stress : maxLoad / (pi/4 rodDiameter^2) / ratedRodStress
    fillage: card.efficiency vs minFillage
    power  : hydraulicPower / ratedMotorPower

The checker parses the card row of the SAME run, re-derives each ratio and
each OVER/LOW/OK flag at 1e-10 (the 12-digit print), and grades the refusals
and the byte identity of the undeclared case.

ESP (chflow-1d-point-elements motorPower): the design line is the solved
shaft power against the declared motor rating and the duty flow against the
speed-corrected BEP flow -- both re-derived from the esp row of the same run.

usage: check_pump_design.py <steadyExe> <pointElementsExe> <cardCase>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

STEADY_EXE, PE_EXE, CARD_CASE = sys.argv[1:4]

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(exe, body=None, case=None):
    args = case if case is not None else None
    if body is not None:
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, "case.dict")
            with open(p, "w") as fh:
                fh.write(body)
            rc = subprocess.run([exe, p], capture_output=True, text=True)
            return rc.returncode, rc.stdout + rc.stderr
    rc = subprocess.run([exe, case], capture_output=True, text=True)
    return rc.returncode, rc.stdout + rc.stderr


def close(a, b, rel=1e-10):
    if a == b:
        return True
    return abs(a - b) <= rel * max(abs(a), abs(b))


with open(CARD_CASE) as fh:
    BODY = fh.read()

# ---- 0. the undeclared baseline prints no design lines ----
rc0, out0 = run(STEADY_EXE, case=CARD_CASE)
check("baseline case ran", rc0 == 0)
check("baseline has no pumpDesign line", "pumpDesign" not in out0)

# ---- parse the cards of the baseline run ----
def card_of(text, pipe):
    m = re.search(r"pipe " + pipe + r" .*? rod (\S+) wmax ([-+0-9.eE]+) "
                  r"wmin ([-+0-9.eE]+).*? ev ([-+0-9.eE]+) disp "
                  r"[-+0-9.eE]+ m [-+0-9.eE]+ work [-+0-9.eE]+ power "
                  r"([-+0-9.eE]+)", text)
    if not m:
        return None
    return dict(state=m.group(1), wmax=float(m.group(2)),
                wmin=float(m.group(3)), ev=float(m.group(4)),
                power=float(m.group(5)))

c1 = card_of(out0, "RP_FLOOD")
c2 = card_of(out0, "RP_DEPR")
check("RP_FLOOD card parsed", c1 is not None)
check("RP_DEPR card parsed", c2 is not None)
if not (c1 and c2):
    print("FAILED: card parse")
    raise SystemExit(1)

# the rod area is pi/4 d^2 from the pipe's own declared rodDiameter
def rod_area_of(pipe_name):
    blk = re.search(pipe_name + r"\s*\{.*?\}", BODY, re.S)
    d = float(re.search(r"rodDiameter ([-+0-9.eE]+);", blk.group(0)).group(1))
    return math.pi / 4.0 * d * d

ra1 = rod_area_of("RP_FLOOD")

# ---- 1. all four ratings on RP_FLOOD, one OVER on RP_DEPR ----
body = BODY + f"""
pumpDesign
{{
    RP_FLOOD
    {{
        ratedPeakLoad   {c1['wmax'] * 2.0};
        ratedRodStress  {c1['wmax'] / ra1 * 2.0};
        minFillage      {c1['ev'] * 0.5};
        ratedMotorPower {c1['power'] * 2.0};
    }}
    RP_DEPR
    {{
        ratedPeakLoad   {c2['wmax'] * 0.5};
        minFillage      {min(c2['ev'] + (1.0 - c2['ev']) * 0.5, 0.999)};
    }}
}}
"""
rc, out = run(STEADY_EXE, body=body)
check("declared case ran", rc == 0, out[-200:] if rc else "")
check("design lines only on declared pipes",
      len(re.findall(r"pumpDesign ANN", out)) == 0)

m = re.search(r"pumpDesign RP_FLOOD load wmax ([-+0-9.eE]+) rated "
              r"([-+0-9.eE]+) ratio ([-+0-9.eE]+) (\w+)", out)
check("load line printed", m is not None)
if m:
    check("load wmax ties to the card bitwise", float(m.group(1)) == c1["wmax"])
    check("load ratio == wmax/rated (1e-10)",
          close(float(m.group(3)), c1["wmax"] / float(m.group(2))))
    check("load flag OK", m.group(4) == "OK")

m = re.search(r"pumpDesign RP_FLOOD stress ([-+0-9.eE]+) rated "
              r"([-+0-9.eE]+) ratio ([-+0-9.eE]+) (\w+)", out)
check("stress line printed", m is not None)
if m:
    check("stress == wmax/rodArea (1e-10)",
          close(float(m.group(1)), c1["wmax"] / ra1))
    check("stress ratio (1e-10)",
          close(float(m.group(3)), float(m.group(1)) / float(m.group(2))))
    check("stress flag OK", m.group(4) == "OK")

m = re.search(r"pumpDesign RP_FLOOD fillage ([-+0-9.eE]+) min "
              r"([-+0-9.eE]+) (\w+)", out)
check("fillage line printed", m is not None)
if m:
    check("fillage ties to the card ev bitwise", float(m.group(1)) == c1["ev"])
    check("fillage flag OK", m.group(3) == "OK")

m = re.search(r"pumpDesign RP_FLOOD power ([-+0-9.eE]+) rated "
              r"([-+0-9.eE]+) ratio ([-+0-9.eE]+) (\w+)", out)
check("power line printed", m is not None)
if m:
    check("power ratio (1e-10)",
          close(float(m.group(3)), float(m.group(1)) / float(m.group(2))))
    check("power flag OK", m.group(4) == "OK")

m = re.search(r"pumpDesign RP_DEPR load wmax ([-+0-9.eE]+) rated "
              r"([-+0-9.eE]+) ratio ([-+0-9.eE]+) (\w+)", out)
check("RP_DEPR over-load flagged", m is not None and m.group(4) == "OVER")
m = re.search(r"pumpDesign RP_DEPR fillage ([-+0-9.eE]+) min "
              r"([-+0-9.eE]+) (\w+)", out)
check("RP_DEPR low-fillage flagged", m is not None and m.group(3) == "LOW")

# ---- 2. refusals ----
def refuse(name, needle, extra):
    rcx, outx = run(STEADY_EXE, body=BODY + extra)
    check(name, rcx != 0 and needle in outx, outx[-160:] if rcx else "RAN OK")

refuse("reject non-pump pipe", "not a rod pump",
       "\npumpDesign { ANN1 { ratedPeakLoad 1e5; } }\n")
refuse("reject unknown rating key", "unknown key 'bogus'",
       "\npumpDesign { RP_FLOOD { bogus 1; } }\n")
refuse("reject empty rating block", "declares no rating",
       "\npumpDesign { RP_FLOOD { } }\n")
refuse("reject no pipes", "declares no pump pipe",
       "\npumpDesign { }\n")
refuse("reject minFillage out of range", "in (0,1)",
       "\npumpDesign { RP_FLOOD { minFillage 1.5; } }\n")
refuse("reject non-positive rating", "must be positive",
       "\npumpDesign { RP_FLOOD { ratedPeakLoad 0; } }\n")
refuse("reject unknown pipe", "is not in the network",
       "\npumpDesign { NOPE { ratedPeakLoad 1e5; } }\n")

# ---- 3. ESP design margin (pointElementsApp) ----
ESP = """
espPumps {
    E1 {
        ratedSpeed 3000; operatingSpeed 2400;
        bepFlow 0.004; bepHead 1200; shutoffHead 1800;
        bepEfficiency 0.6; operatingFlow 0.003;
        gvf 0.1; rhoL 900; rhoG 30;
    }
}
"""
rc, out = run(PE_EXE, body=ESP)
check("esp baseline ran", rc == 0, out[-200:] if rc else "")
check("esp baseline has no design line", "espDesign" not in out)
me = re.search(r"esp E1 r [-+0-9.eE]+ h [-+0-9.eE]+ rhom [-+0-9.eE]+ "
               r"dp [-+0-9.eE]+ ph [-+0-9.eE]+ ps ([-+0-9.eE]+) qb "
               r"([-+0-9.eE]+)", out)
check("esp row parsed", me is not None)
if me:
    ps, qb = float(me.group(1)), float(me.group(2))
    rc2, out2 = run(PE_EXE, body=ESP.replace("gvf 0.1;",
                                             f"gvf 0.1; motorPower {ps*0.8};"))
    check("esp with rating ran", rc2 == 0)
    md = re.search(r"espDesign E1 ps ([-+0-9.eE]+) motor ([-+0-9.eE]+) "
                   r"powerRatio ([-+0-9.eE]+) (\w+) q ([-+0-9.eE]+) qb "
                   r"([-+0-9.eE]+) flowRatio ([-+0-9.eE]+)", out2)
    check("espDesign line printed", md is not None)
    if md:
        check("powerRatio == ps/motor (1e-10)",
              close(float(md.group(3)), ps / float(md.group(2))))
        check("OVER flagged", md.group(4) == "OVER")
        check("flowRatio == q/qb (1e-10)",
              close(float(md.group(7)), float(md.group(5)) / qb))
        check("duty flow ties to the declaration",
              close(float(md.group(5)), 0.003, 1e-12))
    rc3, out3 = run(PE_EXE, body=ESP.replace("gvf 0.1;", "gvf 0.1; motorPower -1;"))
    check("reject negative motorPower",
          rc3 != 0 and "non-negative" in out3)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print("all checks passed")
