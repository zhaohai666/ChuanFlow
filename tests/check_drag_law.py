#!/usr/bin/env python3
"""5.429 (T31): Re/morphology-dependent interfacial drag law (Schiller-Naumann)
on the dynamic-slip two-fluid closure.

Standing behaviour: the interfacial drag coefficient `interfacialDrag` C is a
constant isotropic secant that has to be hand-calibrated per system, with no
Reynolds or morphology dependence. This test proves the opt-in `dragLaw
schillerNaumann` replaces C per cell with a physical dispersed-inclusion drag
    C_i = (3/8) C_D(Re) rhoC alphaD / d_b,   Re = rhoC |s| d_b / muC,
    C_D = 24/Re (1 + 0.15 Re^0.687) (Re<1000), else 0.44,
so the momentum exchange rises with slip Reynolds number and with the interfacial
area concentration (disperse fraction / droplet diameter).

Anchors:
  A. DEFAULT BIT-EXACT. Stripping the dragLaw (or `dragLaw none`) reproduces the
     standing constant-C terminal (alpha* ~= 0.5529, s* ~= 0.6186).
  B. LAW REACHES THE EQUATION. With the law on, the terminal slip differs from the
     constant-C value (it is not a print-only declaration).
  C. MORPHOLOGY. Slip is strictly monotone in droplet diameter over
     (2 mm, 20 mm, 200 mm): more area concentration -> more drag -> less slip.
  D. Re-REGIME. A 200 mm inclusion slips MORE than the constant-C twin (Newtonian
     plateau, tiny area); a 2 mm inclusion slips far LESS (Stokes, huge area) --
     so the constant-C answer sits BRACKETED, not a re-scaled constant.
  E. RE-FORCE. Lowering the declared continuous viscosity (dragRefViscosity) raises
     Re and changes the terminal slip (Re-dependence through the phase property).
  F. REFUSALS. Unknown law; a law without dropletDiameter.

usage: check_drag_law.py <twofluid-bin> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
WORK = tempfile.mkdtemp(prefix="chflow-draglaw-")
FAILURES = []
PASSES = 0


def ok(m):
    global PASSES
    PASSES += 1
    print("  ok: " + m)


def fail(m):
    FAILURES.append(m)
    print("  FAIL: " + m)


def run(text, tag):
    p = os.path.join(WORK, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr


def terminal(text, tag):
    rc, out = run(text, tag)
    if rc != 0:
        return None, out
    m = list(re.finditer(r"cell \d+ alpha (\S+) water \S+ vsl \S+ vsg \S+ s (\S+)", out))
    if not m:
        return None, out
    last = m[-1]
    return (float(last.group(1)), float(last.group(2))), out


BASE = open(CASE).read()
DRAG = re.compile(
    r"\n\s*dragLaw[^\n]*|\n\s*dropletDiameter[^\n]*|\n\s*dragRefDensity[^\n]*"
    r"|\n\s*dragRefViscosity[^\n]*|\n\s*dragDispersePhase[^\n]*")
CONST = DRAG.sub("", BASE)  # interfacialDrag 500 only, bit-exact standing path

# ---- A default bit-exact
(a_c, s_c), _ = terminal(CONST, "const")
if a_c is None:
    sys.exit("constant-C twin did not run")
if abs(s_c - 0.6185779) < 1e-3 and abs(a_c - 0.5529126) < 1e-3:
    ok("A: constant-C twin reproduces the standing terminal (s* %.6f a* %.6f)" % (s_c, a_c))
else:
    fail("A: constant-C twin off the known terminal: s*=%.6f a*=%.6f" % (s_c, a_c))

# dragLaw none explicit == stripped, bit-identical output
none_text = re.sub(r"dragLaw schillerNaumann;", "dragLaw none;", BASE)
rcn, outn = run(none_text, "none")
rc0, out0 = run(CONST, "const2")
if rcn == 0 and outn == out0:
    ok("A: `dragLaw none` is byte-identical to the no-law constant-C path")
else:
    fail("A: dragLaw none != constant path")

# ---- B/D law reaches the equation + bracketing (Re-regime)
def sn(db, mu=None, rho=None):
    t = re.sub(r"dropletDiameter \S+;", "dropletDiameter %g;" % db, BASE)
    if mu is not None:
        t = re.sub(r"dragRefViscosity \S+;", "dragRefViscosity %g;" % mu, t)
    if rho is not None:
        t = re.sub(r"dragRefDensity \S+;", "dragRefDensity %g;" % rho, t)
    return terminal(t, "db%g_%s_%s" % (db, mu, rho))

(a2, s2), _ = sn(0.002)   # Stokes-ish: huge area, tiny slip
(a20, s20), _ = sn(0.02)  # the case default
(a200, s200), _ = sn(0.2) # Newton plateau: tiny area, slip above constant
if None in (s2, s20, s200):
    sys.exit("a drag-law arm did not run")
if abs(s20 - s_c) > 1e-3:
    ok("B: Schiller-Naumann terminal slip (%.4f) differs from constant-C (%.4f): "
       "the law reaches the momentum equation, not a print-only knob" % (s20, s_c))
else:
    fail("B: SN did not move the terminal slip")
if s2 < 1e-1 < s_c < s200:
    ok("D: constant-C slip is BRACKETED by the law (2mm Stokes %.4f < const %.4f < 200mm "
       "Newton %.4f) -> Re/area dependence, not a rescaled constant" % (s2, s_c, s200))
else:
    fail("D: slip not bracketed: 2mm %.4f, const %.4f, 200mm %.4f" % (s2, s_c, s200))

# ---- C morphology monotone in droplet diameter
if s2 < s20 < s200:
    ok("C: slip strictly rises with droplet diameter (%.4f < %.4f < %.4f): more area "
       "concentration -> more drag -> less slip" % (s2, s20, s200))
else:
    fail("C: slip not monotone in d_b: %.4f / %.4f / %.4f" % (s2, s20, s200))

# ---- E Re-force via continuous-phase viscosity
(m_lo, s_lo), _ = sn(0.02, mu=0.0005)   # 20x lower muL -> 20x higher Re -> plateau CD
if s_lo is not None and s_lo > s20 + 1e-4:
    ok("E: lowering dragRefViscosity (higher Re, CD toward plateau) raises slip "
       "(%.4f -> %.4f): Re-dependence through the phase property" % (s20, s_lo))
else:
    fail("E: viscosity/Re did not move slip as expected (const %.4f, low-mu %.4f)" % (s20, s_lo))

# ---- F refusals
rcu, outu = run(re.sub(r"dragLaw schillerNaumann;", "dragLaw maccy;", BASE), "badlaw")
if rcu != 0 and "not one of none / schillerNaumann" in outu:
    ok("F: unknown dragLaw refused at parse")
else:
    fail("F: unknown dragLaw accepted")
rcm, outm = run(re.sub(r"\n\s*dropletDiameter[^\n]*", "", BASE), "nodb")  # law on, no diameter
if rcm != 0 and "needs a positive dropletDiameter" in outm:
    ok("F: dragLaw without dropletDiameter refused (no physical drag length)")
else:
    fail("F: dragLaw with no diameter accepted")

print("check_drag_law: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-drag-law: all anchors passed")
