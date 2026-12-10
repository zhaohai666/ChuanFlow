#!/usr/bin/env python3
"""5.412 (T12, §11): BDF2 on every equation the 3D kernel time-marches.

Before this increment `backward` existed in exactly one place: the momentum
equation of the PISO loop, and only for the one app that carried the third time
level. Energy, turbulence, VOF and cavitation each wrote their own unsteady term
as `fvm::ddt(eqn, old, dt)` and ignored the case's time scheme entirely, while
cavitation / les / melting / rsm refused the word `backward` outright -- they
forced `schemes.ddt = "Euler"` because their loops had nowhere to keep a level
two steps back. A case could therefore ask for second order in the momentum and
get first order everywhere else, with nothing in the report saying so.

Now every time-marched equation asks the scheme set what *it* should use, through
a per-field word (`ddtExceptions { T Euler; }`) that defaults to the global `ddt`,
and every one of them owns the history it steps on: the energy model, the RANS
bank (k / epsilon / omega / gamma), the Reynolds-stress bank (R0..R6 + epsilon)
and the cavitation void fraction each roll their own, because the object that
owns the equation is the one that cannot forget to advance it. The VOF transport
is a free function whose caller may re-solve a step, so there the caller hands
the level down.

Graded on:

  A. UNDECLARED MEANS UNCHANGED. With `ddt Euler` every count reads "quadratic 0
     of N" and the temperature is the number this kernel has always produced
     (0.373514030031). A default path that moves when a scheme is added is a
     regression.

  B. THE ENERGY EQUATION IS SECOND ORDER IN TIME, AND SAYS SO. dt/2 ladder on a
     cosine mode in a closed box: Euler's amplitude differences halve (order
     1.00), backward's quarter (order 2.00), and the two Richardson
     extrapolations land on the same limit to 1e-7 - which is what makes the
     slope a measurement instead of a tautology.

  C. THE EXCEPTION ADDRESSES EQUATIONS, NOT VIBRATIONS. `ddt backward` with
     `ddtExceptions { T Euler; }` leaves the momentum on three levels and puts the
     temperature back on two - and the temperature is then bit-identical to the
     pure-Euler reference. The reverse combination moves only the temperature.

  D. THE TURBULENCE BANKS CARRY THREE LEVELS. k-omega (RANS) and the seven
     stresses plus epsilon (RSM) report n-1 of n quadratic steps. The RSM `E`
     ladder is NOT a slope anchor and is graded as a boundary instead: both arms
     come out at order 0.85, because production and the pressure-strain return
     are split explicitly, so the observed order is the splitting's, not the
     unsteady term's.

  E. THE VOF INTERFACE TRAVELS SECOND ORDER. The centroid of a translated column:
     Euler ratio 2.0, backward ratio 4.0, and the two extrapolated limits agree
     to 2e-6, so the second-order arm is genuinely closer to the same answer
     rather than a different one.

  F. THE FOUR APPS THAT USED TO REFUSE backward now honour it (and still refuse
     words that are not time schemes, and still normalise `steady`).

  G. MALFORMED DECLARATIONS ARE FATAL: an unknown global word, an unknown
     exception value, an exception naming an equation the kernel does not have,
     and an exception entry that is not a word.

Usage: check_bdf2_fields.py <piso> <vof> <rsm> <cavitation> <melting> <les>
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 8:
    sys.exit("usage: check_bdf2_fields.py <piso> <vof> <rsm> <cavitation>"
             " <melting> <les> <eulerEuler>")

EXE = [os.path.abspath(a) for a in sys.argv[1:]]
PISO, VOF, RSM, CAV, MELT, LES, EE = EXE
CASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


TMP = tempfile.mkdtemp(prefix="chflow-bdf2-")


def case(name):
    with open(os.path.join(CASE, name, "case.dict"), encoding="utf-8") as f:
        return f.read()


def setword(text, word):
    return re.sub(r"^([ \t]*ddt[ \t]+)\w+;", r"\g<1>%s;" % word, text, flags=re.M)


def setdt(text, dt, key="dt"):
    return re.sub(r"([ \t]%s[ \t]+)[\d.eE+-]+;" % key, r"\g<1>%g;" % dt, text, count=1)


def run(exe, text, tag, expect_zero=True):
    meshdir = os.path.join(CASE, "..", "meshes")
    text = text.replace('../../meshes/', os.path.abspath(meshdir) + '/')
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-700:]))
    return blob


def last(blob, pat):
    m = list(re.finditer(pat, blob))
    return m[-1] if m else None


def slope(d1, d2):
    """log2 of the ratio between two successive refinement differences."""
    if d1 <= 0 or d2 <= 0:
        return float("nan")
    return math.log2(d1 / d2)


# The temperature the closed-box cosine mode reaches at t=0.2 with dt=1e-3,
# measured on this kernel before and after the increment (5.401 lineage).
T_EULER_REF = "0.373514030031"

# ---------------------------------------------------------------------------
# A. undeclared means unchanged
# ---------------------------------------------------------------------------
print("A. ddt Euler leaves the thermal answer where it was, and admits it")
en = case("energyDecay")
a_euler = run(PISO, setword(en, "Euler"), "a_euler")
m = last(a_euler, r"energy t \S+ Tmin (\S+) Tmax (\S+)")
if not m:
    fail("A: no energy report line")
else:
    if m.group(2) != T_EULER_REF:
        fail("A: Euler temperature drifted to %s (expected %s)"
             % (m.group(2), T_EULER_REF))
    else:
        ok("Euler arm reproduces the pre-increment reading %s" % T_EULER_REF)
mm = last(a_euler, r"time scheme T \w+: quadratic (\d+) of (\d+)")
if not mm or (mm.group(1), mm.group(2)) != ("0", "200"):
    fail("A: the thermal count is %r, expected 'quadratic 0 of 200'"
         % (mm.groups() if mm else None))
else:
    ok("the equation reports 0 quadratic steps out of 200 - an Euler run does not"
       " claim three levels")
if "time scheme: Euler (1st order)" not in a_euler:
    fail("A: the solver's own header no longer states the order it runs at")
else:
    ok("the 5.401 header line is intact (the momentum path was not rewritten)")

# ---------------------------------------------------------------------------
# B. Richardson on the energy equation
# ---------------------------------------------------------------------------
print("B. time order of the energy equation, measured")
ladder = {}
for arm in ("Euler", "backward"):
    amps = []
    for f in (1, 2, 4):
        txt = setdt(setword(en, arm), 1e-3 / f)
        blob = run(PISO, txt, "b_%s_%d" % (arm, f))
        mm = last(blob, r"energy t \S+ Tmin (\S+) Tmax (\S+)")
        if not mm:
            fail("B: %s dt=%g printed no energy line" % (arm, 1e-3 / f))
            amps.append(float("nan"))
            continue
        amps.append((float(mm.group(2)) - float(mm.group(1))) / 2.0)
        q = last(blob, r"time scheme T backward: quadratic (\d+) of (\d+)")
        if arm == "backward" and (not q or int(q.group(1)) != int(q.group(2)) - 1):
            fail("B: %s dt=%g quadratic count %r is not n-1 of n"
                 % (arm, 1e-3 / f, q.groups() if q else None))
    ladder[arm] = amps

for arm, want_lo, want_hi in (("Euler", 0.7, 1.4), ("backward", 1.6, 2.6)):
    a = ladder[arm]
    s1 = slope(abs(a[0] - a[1]), abs(a[1] - a[2]))
    if not (want_lo <= s1 <= want_hi):
        fail("%s: observed time order %r, expected ~%g (amplitudes %s)"
             % (arm, round(s1, 3), 1.0 if arm == "Euler" else 2.0, a))
    else:
        ok("%-8s amplitudes %s -> order %r"
           % (arm, ["%.12g" % v for v in a], round(s1, 3)))

# The two arms must be solving the same problem: their extrapolated limits agree.
e = ladder["Euler"]
b = ladder["backward"]
lim_e = e[2] + (e[2] - e[1]) / (2.0 ** 1 - 1)
lim_b = b[2] + (b[2] - b[1]) / (2.0 ** 2 - 1)
if abs(lim_e - lim_b) > 1e-5:
    fail("B: the arms extrapolate to different limits (%.12g vs %.12g) - one of"
         " the two slopes is meaningless" % (lim_e, lim_b))
else:
    ok("extrapolated limits agree to %.2g (%.12g)" % (abs(lim_e - lim_b), lim_b))
err_e = abs(e[0] - lim_b)
err_b = abs(b[0] - lim_b)
if err_b * 50 >= err_e:
    fail("B: at the coarsest step backward (%.3g) is not clearly better than"
         " Euler (%.3g)" % (err_b, err_e))
else:
    ok("at dt=1e-3 backward is %.0fx closer to the dt->0 limit than Euler"
       % (err_e / err_b))

# ---------------------------------------------------------------------------
# C. per-field addressing
# ---------------------------------------------------------------------------
print("C. ddtExceptions addresses one equation at a time")
exc = en.replace("    div       upwind;",
                 "    div       upwind;\n    ddtExceptions { T Euler; }", 1)
c1 = run(PISO, setword(exc, "backward"), "c_backward_Teuler")
mm = last(c1, r"time scheme T Euler: quadratic (\d+) of (\d+)")
if not mm or mm.group(1) != "0":
    fail("C: with ddtExceptions { T Euler; } the thermal count is %r, expected 0"
         % (mm.groups() if mm else None))
else:
    ok("T held at first order inside a backward run (quadratic 0 of %s)"
       % mm.group(2))
mm = last(c1, r"time scheme backward: BDF2 steps (\d+) of (\d+)")
if not mm or mm.group(1) != "199":
    fail("C: the momentum did not stay second order (%r)"
         % (mm.groups() if mm else None))
else:
    ok("momentum still ran 199 of 200 steps on three levels")
m = last(c1, r"energy t \S+ Tmin (\S+) Tmax (\S+)")
if not m or m.group(2) != T_EULER_REF:
    fail("C: an equation pinned to Euler must reproduce the Euler answer exactly,"
         " got %r vs %s" % (m.group(2) if m else None, T_EULER_REF))
else:
    ok("and it is bit-identical to the Euler reference (%s)" % T_EULER_REF)

exc2 = en.replace("    div       upwind;",
                  "    div       upwind;\n    ddtExceptions { T backward; }", 1)
c2 = run(PISO, setword(exc2, "Euler"), "c_euler_Tbackward")
mm = last(c2, r"time scheme T backward: quadratic (\d+) of (\d+)")
if not mm or mm.group(1) != "199":
    fail("C: ddtExceptions { T backward; } in an Euler run gave %r, expected"
         " 199 of 200" % (mm.groups() if mm else None))
else:
    ok("a single equation can be lifted to backward while the run stays Euler")
if "time scheme backward: BDF2 steps" in c2:
    fail("C: the momentum count appeared although ddt is Euler - the exception"
         " leaked into the wrong equation")
else:
    ok("the momentum stayed first order, and said so by not claiming BDF2 steps")
m = last(c2, r"energy t \S+ Tmin (\S+) Tmax (\S+)")
if m and m.group(2) == T_EULER_REF:
    fail("C: the lifted temperature is identical to the Euler reference, so the"
         " exception had no effect on the solve")
else:
    ok("and the answer moved off the Euler value (%s)" % (m.group(2) if m else "?"))

# ---------------------------------------------------------------------------
# D. turbulence banks
# ---------------------------------------------------------------------------
print("D. the transported turbulence fields carry three levels")
KSST = case("energyDecay").replace(
    "schemes\n{",
    "turbulence\n{\n    model kOmegaSST;\n    intensity 0.05;\n"
    "    lengthScale 0.01;\n}\n\npiso\n{\n    dt 0.001;\n    endTime 0.2;\n"
    "    correctors 2;\n}\n\nschemes\n{", 1)
for arm in ("Euler", "backward"):
    blob = run(PISO, setword(KSST, arm), "d_ksst_%s" % arm)
    for field in ("k", "omega"):
        m = last(blob, r"time scheme %s \w+: quadratic (\d+) of (\d+)" % field)
        if not m:
            fail("D: no %s count printed in the %s arm" % (field, arm))
            continue
        q, tot = int(m.group(1)), int(m.group(2))
        want = 0 if arm == "Euler" else tot - 1
        if q != want:
            fail("D: %s quadratic=%d of %d in the %s arm, expected %d"
                 % (field, q, tot, arm, want))
        else:
            ok("kOmegaSST %s: %d quadratic of %d (%s arm)"
               % (field, q, tot, arm))

rs = case("rsmShear")
counts = {}
for f in (1, 2, 4):
    blob = run(RSM, setdt(setword(rs, "backward"), 0.02 / f), "d_rsm_%d" % f)
    m = last(blob, r"stress R0 quadratic (\d+) of (\d+), epsilon (\d+) of (\d+)")
    if not m:
        fail("D: the RSM run at dt=%g reported no stress history" % (0.02 / f))
        continue
    q, tot, eq, et = (int(g) for g in m.groups())
    counts[f] = float(last(blob, r"E (\S+)").group(1))
    if not (q == tot - 1 and eq == et - 1 and q == eq):
        fail("D: RSM counts %r are not all n-1 of n" % (m.groups(),))
    else:
        ok("RSM dt=%g: 7 stresses + epsilon each ran %d of %d steps quadratic"
           % (0.02 / f, q, tot))
eul = run(RSM, setword(rs, "Euler"), "d_rsm_euler")
if "quadratic" in eul:
    fail("D: the RSM Euler arm published a quadratic count it never earned")
else:
    ok("RSM Euler arm claims no quadratic steps at all")
if 1 in counts and counts.get(1) is not None:
    # Registered boundary, not a pass: the splitting, not ddt, sets the order.
    d1 = abs(counts[1] - counts[2])
    d2 = abs(counts[2] - counts[4])
    s = slope(d1, d2)
    if abs(s - 2.0) < 0.4:
        fail("D: the RSM E ladder came out second order (%.3f) - the boundary"
             " note that claims the explicit split caps it is wrong" % s)
    elif not (1.5 <= d1 / d2 <= 2.2):
        fail("D: the RSM E ladder ratio %r is off the ~1.8 the split predicts"
             % (d1 / d2))
    else:
        ok("RSM E ladder: ratio %.3f (order %.2f) in the implicit-only arm - the"
           " production / pressure-strain split is explicitly evaluated, so this"
           " case measures the splitting, not ddt; recorded as a boundary"
           % (d1 / d2, s))
if abs(counts.get(2, 0) - float(last(eul, r"E (\S+)").group(1))) < 1e-9:
    fail("D: backward and Euler agree to the last digit in RSM, so the unsteady"
         " term of the stresses was never switched")
else:
    ok("backward changes the RSM answer (E %.9g vs %.9g at the same dt)"
       % (counts.get(2, 0), float(last(eul, r"E (\S+)").group(1))))

# ---------------------------------------------------------------------------
# E. VOF transport
# ---------------------------------------------------------------------------
print("E. the interface transport runs second order")
vt = case("vofTranslation")
vals = {}
for arm in ("Euler", "backward"):
    for f in (1, 2, 4):
        blob = run(VOF, setdt(setword(vt, arm), 0.025 / f), "e_vof_%s_%d" % (arm, f))
        m = last(blob, r"vof t \S+.*? cx (\S+) cy")
        h = last(blob, r"vof alpha history: three-level steps (\d+) of (\d+)")
        if not m:
            fail("E: %s dt=%g printed no transport line" % (arm, 0.025 / f))
            continue
        vals[(arm, f)] = float(m.group(1))
        if not h:
            fail("E: %s dt=%g printed no alpha history line" % (arm, 0.025 / f))
            continue
        q, tot = int(h.group(1)), int(h.group(2))
        want = 0 if arm == "Euler" else tot - 1
        if q != want:
            fail("E: %s dt=%g alpha history %d of %d, expected %d"
                 % (arm, 0.025 / f, q, tot, want))
        else:
            ok("%-8s dt=%-8g alpha advanced on 3 levels %d of %d"
               % (arm, 0.025 / f, q, tot))
for arm, want_lo, want_hi in (("Euler", 0.7, 1.4), ("backward", 1.6, 2.6)):
    v = [vals[(arm, f)] for f in (1, 2, 4)]
    s1 = slope(abs(v[0] - v[1]), abs(v[1] - v[2]))
    if not (want_lo <= s1 <= want_hi):
        fail("E: %s interface-centroid order %r, expected ~%g"
             % (arm, round(s1, 3), 1.0 if arm == "Euler" else 2.0))
    else:
        ok("%-8s centroid sequence %s -> order %r"
           % (arm, ["%.9f" % x for x in v], round(s1, 3)))
lim_v_e = vals[("Euler", 4)] + (vals[("Euler", 4)] - vals[("Euler", 2)])
lim_v_b = vals[("backward", 4)] + (vals[("backward", 4)] - vals[("backward", 2)]) / 3.0
if abs(lim_v_e - lim_v_b) > 2e-6:
    fail("E: the arms extrapolate apart (%.9f vs %.9f)" % (lim_v_e, lim_v_b))
else:
    ok("both arms extrapolate to the same interface position (agreement %.2g)"
       % abs(lim_v_e - lim_v_b))
if abs(vals[("Euler", 1)] - lim_v_b) < abs(vals[("backward", 1)] - lim_v_b):
    fail("E: backward is not closer than Euler to the common limit at the"
         " coarsest step")
else:
    ok("at dt=0.025 backward is %.1fx closer to the dt->0 position than Euler"
       % (abs(vals[("Euler", 1)] - lim_v_b)
          / abs(vals[("backward", 1)] - lim_v_b)))
# the transport must still conserve while it is second order
for arm in ("Euler", "backward"):
    blob = run(VOF, setdt(setword(vt, arm), 0.025), "e_mass_%s" % arm)
    m = last(blob, r"vof t 0\.2 mass (\S+) massErr (\S+)")
    if not m:
        fail("E: no conservation line for %s" % arm)
    elif float(m.group(2)) > 1.0000001 or float(m.group(2)) < 0.9999:
        fail("E: %s conserved %s%% of the phase - BDF2 must not leak"
             % (arm, m.group(2)))
    else:
        ok("%-8s keeps %.6f%% of the phase volume at Courant 1" % (arm, float(m.group(2))))

# ---------------------------------------------------------------------------
# F. the apps that refused backward
# ---------------------------------------------------------------------------
print("F. cavitation / les / melting honour backward and still refuse nonsense")
for exe, name, tag in ((CAV, "cavitationVenturi", "void fraction"),
                       (MELT, "meltingFront", "temperature"),
                       (LES, "lesSgs", "momentum")):
    src = case(name)
    blob = run(exe, setword(src, "backward"), "f_%s_backward" % name)
    m = last(blob, r"time scheme backward: BDF2 momentum steps (\d+) of (\d+)")
    if not m or int(m.group(1)) != int(m.group(2)) - 1:
        fail("F: %s did not carry the momentum history (%r)"
             % (name, m.groups() if m else None))
    else:
        ok("%-18s momentum %s of %s steps on three levels"
           % (name, m.group(1), m.group(2)))
    if tag == "momentum":
        if "LES adds no transported field" not in blob:
            fail("F: lesSgs must state that it marches no additional equation")
        else:
            ok("lesSgs says plainly that it transports nothing beyond the momentum")
    else:
        m = last(blob, r"%s quadratic (\d+) of (\d+)" % tag)
        if not m or int(m.group(1)) != int(m.group(2)) - 1:
            fail("F: %s equation history for %s is %r"
                 % (name, tag, m.groups() if m else None))
        else:
            ok("%-18s %s %s of %s quadratic" % (name, tag, m.group(1), m.group(2)))
    bad = run(exe, setword(src, "crank"), "f_%s_crank" % name, expect_zero=False)
    if "not a transient scheme" not in bad and "is not a time scheme" not in bad:
        fail("F: %s accepted a non-scheme word (last line: %s)"
             % (name, bad.strip().splitlines()[-1:]))
    else:
        ok("%-18s still refuses 'crank' instead of downgrading it" % name)
    steady = run(exe, setword(src, "steady"), "f_%s_steady" % name)
    if "time scheme backward" in steady:
        fail("F: %s turned 'steady' into a BDF2 run" % name)
    else:
        ok("%-18s normalises 'steady' to the first-order step, as before" % name)

# ---------------------------------------------------------------------------
# G. malformed declarations
# ---------------------------------------------------------------------------
print("G. malformed time-scheme declarations are fatal")
REJ = (
    ("an unknown global word", setword(en, "crank"), "schemes ddt 'crank'"),
    ("an unknown exception value", exc.replace("T Euler;", "T crank;"),
     "ddtExceptions 'T' = 'crank'"),
    ("a field the kernel does not own", exc.replace("T Euler;", "TemperTure Euler;"),
     "no equation of this kernel answers to"),
    ("an entry that is not a word", exc.replace("T Euler;", "T 3;"),
     "must be a word"),
)
for tag, txt, needle in REJ:
    blob = run(PISO, txt, "g_" + re.sub(r"\W+", "_", tag), expect_zero=False)
    if needle not in blob:
        fail("G: %s was not refused with %r (tail: %s)"
             % (tag, needle, blob.strip().splitlines()[-1:]))
    else:
        ok("%-34s refused: %s" % (tag, [l for l in blob.splitlines() if needle in l][-1][:96]))

# ---------------------------------------------------------------------------
# H. eulerEuler phase-fraction BDF2 (5.443 increment 1)
# ---------------------------------------------------------------------------
# The EE step's ONLY ddtScheme field is alphaG: the phase momenta carry their
# own alpha-weighted backward-Euler mass by construction and never consult the
# scheme word. So the exception arm (ddt backward + ddtExceptions { alpha
# Euler; }) must be BIT-identical to the Euler arm - the upgrade is isolated
# to the transport, nothing else moves. The front-crossing arm gives the
# coarse-CFL ladder: Euler order ~1, backward ~1.7 (the gap to 2.0 is the
# alpha-weighted momentum, first order by construction, and the ratio decays
# toward 1 as dt -> 0 for the same reason -
# recorded as a boundary, not graded as a slope anchor.
print("H. eulerEuler carries the phase fraction onto three levels")
enE = case("3dEulerEuler")
eulerE = run(EE, enE, "h_euler")
backE = run(EE, setword(enE, "backward"), "h_back")
excE = run(EE, enE.replace("schemes\n{", "schemes\n{\n    ddtExceptions { alpha Euler; }", 1), "h_exc")
if excE != eulerE:
    fail("H: ddt backward + alpha-Euler exception is not bit-identical to the"
         " Euler arm (the scheme word must reach ONLY the transport)")
else:
    ok("backward + alpha-Euler exception is bit-identical to the Euler arm")
m = last(backE, r"alpha BDF2 steps (\d+) of (\d+)")
if not m or int(m.group(1)) != int(m.group(2)) - 1:
    fail("H: the backward arm did not carry the transport history (%r)"
         % (m.groups() if m else None))
else:
    ok("backward arm reports alpha BDF2 %s of %s steps" % m.groups())
if "alpha BDF2" in excE:
    fail("H: the exception arm published a quadratic count it never took")
else:
    ok("the exception arm publishes no quadratic count (it stayed first order)")
badE = run(EE, setword(enE, "crank"), "h_crank", expect_zero=False)
if "is not a time scheme" not in badE:
    fail("H: eulerEuler accepted a non-scheme word instead of refusing")
else:
    ok("eulerEuler refuses 'crank' loudly")
# steady identity: a uniform state must stay exact on three levels
uniE = (enE.replace("UG (0 0 0.3);", "UG (0 0 0.1);")
           .replace("UL (0 0 -0.000240480961923848);", "UL (0 0 0.1);")
           .replace("steps 200;", "steps 60;"))
m = last(run(EE, setword(uniE, "backward"), "h_uni"),
         r"alphaGmax (\S+) UGz.*alphaGmin (\S+)")
if not m or abs(float(m.group(1)) - 0.4) > 1e-13 or abs(float(m.group(2)) - 0.4) > 1e-13:
    fail("H: the quadratic step did not hold the uniform state (%s)"
         % (m.groups() if m else "no frame"))
else:
    ok("uniform alpha stays exact (1e-13) under the quadratic step")
# front-crossing ladder: the front crosses 8 cells; the centroid is the only
# dt-sensitive observable (the boundary flux fixes the mass exactly per dt)
advE = (enE.replace("max   (0.1 0.1 0.5);", "max   (0.1 0.1 0.4);")
            .replace("cells (2 2 10);", "cells (2 2 40);")
            .replace("inlet  { patches (); }",
                     "inlet  { patches (bottom); UG (0 0 0.4); UL (0 0 0.4);"
                     " alphaG 0.7; }")
            .replace("outlet { patches (bottom top); p 0; }",
                     "outlet { patches (top); p 0; }")
            .replace("UG (0 0 0.3);", "UG (0 0 0.4);")
            .replace("UL (0 0 -0.000240480961923848);", "UL (0 0 0.4);"))
def cent(txt, tag):
    blob = run(EE, txt, tag)
    m = last(blob, r"alphaCent (\S+)")
    return float(m.group(1)) if m else float("nan")
for arm, lo, hi in (("Euler", 0.7, 1.3), ("backward", 1.4, 2.3)):
    v = [cent(setdt(setdt(setword(advE, arm), 0.01 / f),
                    int(round(0.2 * f / 0.01)), key="steps"),
              "h_%s_%d" % (arm, f)) for f in (1, 2, 4)]
    d1, d2 = abs(v[0] - v[1]), abs(v[1] - v[2])
    s = math.log2(d1 / d2) if d1 > 0 and d2 > 0 else float("nan")
    if not lo <= s <= hi:
        fail("H: %s front-phase ladder came out at order %.3f, outside [%.1f,%.1f]"
             % (arm, s, lo, hi))
    else:
        ok("%-8s front-phase order %.2f at CFL 0.4 (sequence %s)"
           % (arm, s, ["%.9f" % x for x in v]))
def advc(arm, f):
    return cent(setdt(setdt(setword(advE, arm), 0.01 / f),
                      int(round(0.2 * f / 0.01)), key="steps"),
                "h_%s_f%d" % (arm, f))
if abs(advc("backward", 1) - advc("backward", 4)) >= \
   abs(advc("Euler", 1) - advc("Euler", 4)):
    fail("H: backward is not closer to its own fine limit than Euler at the"
         " same coarse step")
else:
    ok("at dt=0.01 the quadratic arm is %.1fx closer to its fine-dt limit than"
       " Euler (momentum stays first order by construction, so the ratio sits"
       " below 4 - recorded boundary)"
       % (abs(advc("Euler", 1) - advc("Euler", 4))
          / abs(advc("backward", 1) - advc("backward", 4))))

# ---------------------------------------------------------------------------
print()
if FAILURES:
    print("FAILED (%d):" % len(FAILURES))
    for f in FAILURES:
        print(" - %s" % f)
    sys.exit(1)
print("verify.bdf2_fields: all anchors green (5.412 T12 - BDF2 on energy,"
      " turbulence, VOF, cavitation; per-field ddtExceptions; 5.443 -"
      " eulerEuler phase fraction on three levels)")
sys.exit(0)
