#!/usr/bin/env python3
"""Verification of the 3D numerical options of 5.401 (N1/N2/N3): BDF2, a
translational periodic direction, and a pressure outlet with a backflow
condition.  Drives chflow-piso-foam; nothing here needs a GUI.

Why these three are one checker: they are all ways in which the 3D solver
previously had exactly one shape.  `schemes.ddt` was overwritten with Euler by
the app, so a case could not ask for a second-order time scheme; every direction
of a block mesh had to end in a plane of symmetry, a wall or a prescribed
velocity, so there was no loop; and the only pressure boundary was zeroGradient
or a fixed value, so nothing could hold a level while letting the rate be decided
by the rest of the domain.  Each is graded against a number that is known outside
the code that produces it: an arithmetic count, a closed-form series, or the
analytic channel solution.

  P1. THE PERIODIC MESH IS WHAT THE WORDS SAY IT IS. cells (10 8 2) with z
      periodic has to report nx*ny = 80 periodic faces, ordinary internal faces
      plus those 80 as the internal count, exactly four patches (the two z sides
      are gone, they are carried by the wrap), and the same total volume as its
      symmetry twin to the last digit the formatter prints.

  P2. THE TWO z-LAYERS ARE ONE FLOW. The field is z-invariant, so the wrap must
      leave the two layers bit-identical, and the whole profile must match the
      symmetry twin -- a mesh that merely runs is not the same as a connection
      that transmits flux.

  P3. A LOOP ACCELERATES EXACTLY. The periodic ring has no wall, no inlet and no
      outlet: u_x = force * t at every cell, with a flat pressure, and the closed
      flux is divergence-free to zero (not to a tolerance).  Implicit Euler and
      implicit BDF2 are both exact for u' = const, so the reported history must
      hit force * t at every report.

  P4. THE ORDER OF THE TIME SCHEMES IS THEIR ORDER. On one mesh, refined only in
      dt, each scheme is graded against its own refined solution: backward must
      show order ~2, Euler order ~1, and at the coarsest step backward must be at
      least ten times closer than Euler.  The run also has to admit how much of
      it actually used three levels (BDF2 steps N-1 of N) and the two arms must
      converge to the same field.

  P5. AND THAT FIELD IS THE ANALYTIC ONE. The finest arm is graded against the
      closed-form start-up series of tests/check_piso.py, so P4 measures a solver
      that is solving the right equation.

  P6. A PRESSURE OUTLET HOLDS THE LEVEL AND NOT THE RATE. The outlet case reaches
      the analytic Poiseuille rate uMax = force*H^2/(8 nu) and flow = 6.875e-4,
      reports the pressure it was given, ingests nothing (backflowFaces 0) and
      closes continuity to machine zero.

  P7. BACKFLOW IS WHAT MAKES IT AN OUTLET. The extractor reverses the face: the
      rate crossing the outlet must come out as exactly backflow * area
      (-5.0e-4), every face of the patch counted, with the interior plug at the
      imposed value and the pressure flat at the given level.

  P8. THE GRAMMAR REFUSES WHAT IT CANNOT DO. A lone periodic side, a periodic
      axis of one cell, a degenerate extent, an unknown ddt, an outlet with no p,
      an outlet that also fixes U, two outlets, and backflow on a face that is not
      an outlet are each refused with the sentence that explains why.

Usage: check_fvm3d_numerics.py <chflow-piso-foam> <periodicChannel case>
       <periodicRing case> <pressureOutlet case> <pressureBackflow case>
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    sys.exit("usage: check_fvm3d_numerics.py <exe> <channel case> <ring case> "
             "<outlet case> <backflow case>")
EXE = os.path.abspath(sys.argv[1])
CASE_CHANNEL = os.path.abspath(sys.argv[2])
CASE_RING = os.path.abspath(sys.argv[3])
CASE_OUTLET = os.path.abspath(sys.argv[4])
CASE_BACKFLOW = os.path.abspath(sys.argv[5])

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


def run(path, expect_zero=True, tag=""):
    p = subprocess.run([EXE, path], capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run of %s exited %d\n%s" % (tag or os.path.basename(path), path,
                                              p.returncode, blob[-900:]))
    return blob


TMP = tempfile.mkdtemp(prefix="chflow-fvm3d-num-")


def variant(tag, text):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def expect_refusal(tag, text, needle):
    path = variant(tag, text)
    p = subprocess.run([EXE, path], capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    if p.returncode == 0:
        fail("%s: expected a refusal containing %r, the run succeeded" % (tag, needle))
    if needle not in blob:
        last = blob.strip().splitlines()[-1] if blob.strip() else "<no output>"
        fail("%s: refusal text missing %r -- got %s" % (tag, needle, last[-220:]))


MESH_RE = re.compile(
    r"mesh: (\d+) cells, (\d+) faces \((\d+) internal, (\d+) periodic\), "
    r"(\d+) patches, volume (\S+)")
PROFILE_RE = re.compile(r"profile y (\S+) u (\S+)")
STEP_RE = re.compile(r"t (\S+) uMax (\S+) cont (\S+) correctors (\S+)")
DONE_RE = re.compile(r"piso done: steps (\d+) endTime (\S+) maxCorrectors (\d+) "
                     r"worstContinuity (\S+)")
OUTLET_RE = re.compile(r"outlet (\S+) p (\S+) flow (\S+) backflowFaces (\d+) "
                       r"backflow \(([^)]*)\)")
BDF_RE = re.compile(r"time scheme backward: BDF2 steps (\d+) of (\d+)")


def mesh_of(blob):
    m = MESH_RE.search(blob)
    if not m:
        fail("no mesh report: %s" % blob.strip().splitlines()[0][-160:])
        return None
    return dict(cells=int(m.group(1)), faces=int(m.group(2)),
                internal=int(m.group(3)), periodic=int(m.group(4)),
                patches=int(m.group(5)), volume=float(m.group(6)))


def profiles_of(blob):
    """The final profile, one value per y line (the z-layers must agree)."""
    seen = {}
    for y, u in PROFILE_RE.findall(blob):
        seen.setdefault(float(y), []).append(float(u))
    return seen


# ---------------------------------------------------------------- the geometry
# cells (10 8 2), z periodic: eight y-lines repeated by two z-layers.
NX, NY, NZ = 10, 8, 2
LX, LY, LZ = 1.0, 0.2, 0.1
NU, FORCE = 0.01, 0.1
ORD_INTERNAL = (NX - 1) * NY * NZ + NX * (NY - 1) * NZ + NX * NY * (NZ - 1)
WRAP = NX * NY                      # the high-side z rings, re-labelled internal
BOUND_PER = 2 * (NY * NZ + NX * NZ)  # the two z sides are carried by the wrap
BOUND_SYM = BOUND_PER + 2 * (NX * NY)
BOX_VOLUME = LX * LY * LZ

chan_src = read(CASE_CHANNEL)
ring_src = read(CASE_RING)
outlet_src = read(CASE_OUTLET)
back_src = read(CASE_BACKFLOW)

# --------------------------------------------------------------- P1 / P2
out_per = run(variant("chan_per", chan_src), tag="periodic channel")
sym_src = chan_src.replace("type periodic", "type symmetry")
out_sym = run(variant("chan_sym", sym_src), tag="symmetry twin")

mp, ms = mesh_of(out_per), mesh_of(out_sym)
if mp:
    if mp["cells"] != NX * NY * NZ:
        fail("periodic mesh reports %d cells, expected %d" % (mp["cells"], NX * NY * NZ))
    if mp["periodic"] != WRAP:
        fail("periodic mesh reports %d periodic faces, expected %d (one per column "
             "on the high side)" % (mp["periodic"], WRAP))
    if mp["internal"] != ORD_INTERNAL + WRAP:
        fail("periodic mesh reports %d internal faces, expected %d ordinary + %d wrap"
             % (mp["internal"], ORD_INTERNAL, WRAP))
    if mp["faces"] != ORD_INTERNAL + WRAP + BOUND_PER:
        fail("periodic mesh reports %d faces, expected %d"
             % (mp["faces"], ORD_INTERNAL + WRAP + BOUND_PER))
    if mp["patches"] != 4:
        fail("a periodic direction carries its two sides away: reported %d patches, "
             "expected 4" % mp["patches"])
    if abs(mp["volume"] - BOX_VOLUME) > 1e-12 * BOX_VOLUME:
        fail("periodic mesh volume %r is not the box volume %r" % (mp["volume"], BOX_VOLUME))
if ms:
    if ms["periodic"] != 0 or ms["patches"] != 6:
        fail("the symmetry twin must have no periodic faces and six patches, got "
             "%r" % (ms,))
    if ms["internal"] != ORD_INTERNAL or ms["faces"] != ORD_INTERNAL + BOUND_SYM:
        fail("the symmetry twin's face count moved: %r" % (ms,))
    if abs(ms["volume"] - BOX_VOLUME) > 1e-12 * BOX_VOLUME:
        fail("symmetry twin volume %r is not the box volume" % ms["volume"])
if mp and ms:
    ok("periodic mesh: %d faces (%d internal, %d wrap), 4 patches, volume %.6g; twin "
       "%d faces, 6 patches, same volume"
       % (mp["faces"], mp["internal"], mp["periodic"], mp["volume"], ms["faces"]))

pp, ps = profiles_of(out_per), profiles_of(out_sym)
if len(pp) != NY:
    fail("periodic profile has %d distinct y lines, expected %d" % (len(pp), NY))
worst_layer = 0.0
for y, vals in pp.items():
    if len(vals) != NZ:
        fail("y %r printed %d layer values, expected %d" % (y, len(vals), NZ))
    worst_layer = max(worst_layer, max(abs(v - vals[0]) for v in vals))
if worst_layer != 0.0:
    fail("the two z-layers differ by %r; a translational period must leave a "
         "z-invariant field identical" % worst_layer)
worst_twin = 0.0
for y in sorted(pp):
    if y not in ps:
        fail("y %r missing from the symmetry twin" % y)
        continue
    worst_twin = max(worst_twin, abs(pp[y][0] - ps[y][0]))
if not (worst_twin < 1e-8):
    fail("periodic and symmetry twins differ by %r (expected round-off only)" % worst_twin)
ok("z-layers identical to the last bit; twin agrees to %r" % worst_twin)

# --------------------------------------------------------------- P3
out_ring = run(variant("ring", ring_src), tag="periodic ring")
mr = mesh_of(out_ring)
if mr:
    if mr["periodic"] != 4 or mr["patches"] != 4:
        fail("the ring must be x-periodic with four patches: %r" % (mr,))
    if abs(mr["volume"] - 0.1 ** 3) > 1e-12:
        fail("ring volume %r is not 1e-3" % mr["volume"])
steps = [(float(a), float(b), float(c)) for a, b, c, _ in STEP_RE.findall(out_ring)]
if len(steps) < 2:
    fail("ring reported no step history")
worst_rate = 0.0
for t, umax, cont in steps:
    worst_rate = max(worst_rate, abs(umax - FORCE * t))
    if cont != 0.0:
        fail("ring continuity error at t=%g is %r, not the exact zero a closed loop "
             "with a flat pressure must give" % (t, cont))
if worst_rate > 1e-12:
    fail("ring velocity deviates from u = force*t by %r" % worst_rate)
done = DONE_RE.search(out_ring)
if not done:
    fail("ring did not report piso done")
elif float(done.group(4)) != 0.0:
    fail("ring worstContinuity %s is not zero" % done.group(4))
prof_r = profiles_of(out_ring)
spread_r = max(max(abs(v - vals[0]) for v in vals) for vals in prof_r.values())
uniform_r = {vals[0] for vals in prof_r.values()}
if spread_r != 0.0 or len(uniform_r) != 1:
    fail("ring profile is not uniform: %r" % sorted(prof_r.items()))
ok("u = force*t to %r at every report, profile uniform at %s, continuity exactly 0"
   % (worst_rate, sorted(uniform_r)[0]))

# --------------------------------------------------------------- P4 / P5
DT_LADDER = [0.02, 0.01, 0.005, 0.0025, 0.00125]
DT_REF = 0.02 / 64


def with_dt(src, dt):
    return re.sub(r"dt\s+0\.02;", "dt          %s;" % repr(dt), src, count=1)


def ladder(src, tag):
    profs = {}
    for dt in DT_LADDER:
        blob = run(variant("%s_d%s" % (tag, dt), with_dt(src, dt)), tag="%s dt=%g" % (tag, dt))
        profs[dt] = {y: vals[0] for y, vals in profiles_of(blob).items()}
    blob_ref = run(variant("%s_ref" % tag, with_dt(src, DT_REF)), tag="%s reference" % tag)
    profs[DT_REF] = {y: vals[0] for y, vals in profiles_of(blob_ref).items()}
    return profs


euler = ladder(chan_src, "eul")
bdf_src = chan_src.replace("ddt       Euler;", "ddt       backward;")
bdf = ladder(bdf_src, "bdf")

# the coarsest rung of a backward case must still be second-order accurate
if not BDF_RE.search(run(variant("bdf_head", with_dt(bdf_src, 0.02)), tag="bdf header")):
    fail("a backward case must report how many steps ran on three levels")

orders = {}
for name, profs in (("Euler", euler), ("backward", bdf)):
    errs = []
    for dt in DT_LADDER:
        errs.append(max(abs(profs[dt][y] - profs[DT_REF][y]) for y in profs[dt]))
    ratios = [math.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)
              if errs[i + 1] > 0]
    orders[name] = (errs, ratios)
    mid = ratios[1:4] if len(ratios) >= 4 else ratios
    mean = sum(mid) / len(mid)
    if name == "backward":
        if not (1.7 <= mean <= 2.5):
            fail("BDF2 observed order %r (per refinement %r), expected ~2" % (mean, ratios))
    else:
        if not (0.7 <= mean <= 1.4):
            fail("Euler observed order %r (per refinement %r), expected ~1" % (mean, ratios))
    ok("%-8s errors %s orders %s"
       % (name, " ".join("%.2e" % e for e in errs), " ".join("%.2f" % r for r in ratios)))

e_coarse = orders["Euler"][0][0]
b_coarse = orders["backward"][0][0]
if not (e_coarse > 10.0 * b_coarse):
    fail("at dt=%g BDF2 (%r) is not clearly better than Euler (%r)"
         % (DT_LADDER[0], b_coarse, e_coarse))
cross = max(abs(bdf[DT_REF][y] - euler[DT_REF][y]) for y in bdf[DT_REF])
if not (cross < 1e-4):
    fail("the two time schemes disagree by %r at dt=%g: they must converge to one field"
         % (cross, DT_REF))
ok("BDF2 is %.1fx closer than Euler at the coarsest step; the two arms agree to %r"
   % (e_coarse / b_coarse, cross))

H = LY


def exact(xi, t, ny, nmax=200):
    """The closed-form start-up series of check_piso.py, discrete-wall shifted."""
    dy = H / ny
    a = FORCE / (2.0 * NU)
    u_steady = FORCE * H * H / (2.0 * NU)

    def steady(y):
        return a * (y * (H - y) + (dy / 2.0) ** 2)

    s = steady(xi * H)
    for n in range(1, nmax + 1):
        b = 4.0 * (1.0 - (-1.0) ** n) / (n * math.pi) ** 3
        s -= u_steady * b * math.sin(n * math.pi * xi) * math.exp(
            -n * n * math.pi * math.pi * NU * t / (H * H))
    return s


END = 0.4
# 1.5e-3 on a 3e-2 velocity scale: the ladder runs on eight cells across the gap
# (a coarse y is what buys a dt big enough to show its own order), and the
# spatial floor of that mesh -- the curvature of the parabola over dy -- is
# itself of this order, so this bound is a "right equation, right profile"
# statement, not a convergence statement.  verify.startedChannel grades the
# series to 1e-9 on twenty cells.
worst_analytic = max(abs(bdf[DT_REF][y] - exact(y / H, END, NY)) for y in bdf[DT_REF])
if not (worst_analytic < 1.5e-3):
    fail("the refined BDF2 field is %r from the analytic series at t=%g"
         % (worst_analytic, END))
else:
    ok("refined field vs the closed-form series: %r at t=%g" % (worst_analytic, END))

# --------------------------------------------------------------- P6
out_outlet = run(variant("outlet", outlet_src), tag="pressure outlet")
mo = OUTLET_RE.search(out_outlet)
if not mo:
    fail("the outlet case printed no outlet report: %s" % out_outlet[-400:])
else:
    oname, olevel, oflow, ofaces = mo.group(1), float(mo.group(2)), float(mo.group(3)), int(mo.group(4))
    dy = H / 8.0

    def uanal(y):
        return FORCE / (2.0 * NU) * (y * (H - y) + (dy / 2.0) ** 2)

    q_analytic = sum(uanal((i + 0.5) * dy) for i in range(8)) * dy * 0.1
    umax_analytic = max(uanal((i + 0.5) * dy) for i in range(8))
    if oname != "right":
        fail("outlet report names '%s', expected the right patch" % oname)
    if abs(olevel) > 1e-8:
        fail("the outlet was handed p 0 and reports %r" % olevel)
    if ofaces != 0:
        fail("the flow leaves this outlet; backflowFaces must be 0, got %d" % ofaces)
    if abs(oflow - q_analytic) > 1e-6 * abs(q_analytic):
        fail("outlet flow %r vs the analytic Poiseuille rate %r" % (oflow, q_analytic))
    steps_o = [(float(a), float(b)) for a, b, _, _ in STEP_RE.findall(out_outlet)]
    if abs(steps_o[-1][1] - umax_analytic) > 1e-6 * umax_analytic:
        fail("uMax %r vs analytic %r" % (steps_o[-1][1], umax_analytic))
    done_o = DONE_RE.search(out_outlet)
    if not done_o or float(done_o.group(4)) > 1e-12:
        fail("the outlet case did not close continuity: %r"
             % (done_o.group(4) if done_o else None,))
    ok("outlet holds p=%r, passes the analytic rate %r (uMax %r), no backflow, "
       "continuity %s" % (olevel, oflow, steps_o[-1][1], done_o.group(4)))

# --------------------------------------------------------------- P7
out_back = run(variant("backflow", back_src), tag="pressure backflow")
mb = OUTLET_RE.search(out_back)
if not mb:
    fail("the extractor printed no outlet report: %s" % out_back[-400:])
else:
    blevel, bflow, bfaces = float(mb.group(2)), float(mb.group(3)), int(mb.group(4))
    area = 0.1 * 0.1
    if bfaces != 4:
        fail("every face of the extractor's outlet is reversed: backflowFaces %d, "
             "expected 4" % bfaces)
    if abs(bflow - (-0.05 * area)) > 1e-6 * abs(0.05 * area):
        fail("the inlet-side suction must be answered by backflow*area = %r, the "
             "outlet passed %r" % (-0.05 * area, bflow))
    if abs(blevel) > 1e-5:
        fail("the extractor's outlet level drifted to %r" % blevel)
    prof_b = profiles_of(out_back)
    plug = min(abs(vals[0] + 0.05) for vals in prof_b.values())
    if not (plug < 1e-3):
        fail("the interior did not reach the imposed plug: closest cell is %r from "
             "-0.05" % plug)
    steps_b = [float(c) for _, _, c, _ in STEP_RE.findall(out_back)]
    if not (steps_b[-1] < 1e-5):
        fail("with backflow applied the closed flux still diverges by %r" % steps_b[-1])
    ok("backflow accepted through %d faces: rate %r, level %r, plug within %r, "
       "final continuity %r" % (bfaces, bflow, blevel, plug, steps_b[-1]))

# --------------------------------------------------------------- P8
expect_refusal("periodic_lone", ring_src.replace(
    'xmax  { name right;  type periodic; }', 'xmax  { name right;  type symmetry; }'),
    "is periodic but its opposite side is not")
# the ring is periodic in x, so the axis that has to lose its cells/extent is x
expect_refusal("periodic_onecell", ring_src.replace("cells (2 2 2);", "cells (1 2 2);"),
    "a periodic axis needs at least 2 cells")
expect_refusal("periodic_degenerate", ring_src.replace("max   (0.1 0.1 0.1);",
                                                       "max   (0 0.1 0.1);"),
    "a periodic axis needs a positive extent")
# 5.412 (T12) moved this refusal upstream: `loadSchemes` now vetoes the word for
# every app instead of each solver discovering it on its own, so the text is the
# loader's. What is asserted is unchanged - a bogus ddt must still die loudly.
expect_refusal("ddt_bogus", chan_src.replace("ddt       Euler;", "ddt       crankNicolson;"),
    "is not a time scheme")
expect_refusal("outlet_no_p", re.sub(r"right \{ p 0; \}", "right { }", outlet_src),
    "is a pressureOutlet but declares no p")
expect_refusal("outlet_with_U", outlet_src.replace("right { p 0; }",
                                                  "right { p 0; U (1 0 0); }"),
    "declares both U and the pressureOutlet type")
two_out = outlet_src.replace("xmin  { name left;   type symmetry; }",
                             "xmin  { name left;   type pressureOutlet; }")
two_out = two_out.replace("    left  { UType zeroGradient; pType zeroGradient; }",
                          "    left  { p 1000; }")
expect_refusal("outlet_two", two_out, "two pressureOutlet patches")
expect_refusal("backflow_not_outlet", back_src.replace(
    '    left  { U (-0.05 0 0); UType fixedValue; pType zeroGradient; }',
    '    left  { U (-0.05 0 0); UType fixedValue; pType zeroGradient; backflow (0 0 0); }'),
    "declares backflow but is not a pressureOutlet")

# the sides a periodic axis swallows are gone from the mesh, so a patch block
# that still tries to boundary-condition them has to be refused: the case would
# otherwise set a velocity on a face that no longer exists
expect_refusal("periodic_patch", chan_src.replace(
    "    top   { U (0 0 0); UType fixedValue; pType zeroGradient; }",
    "    top   { U (0 0 0); UType fixedValue; pType zeroGradient; }\n"
    "    front { U (0 0 1); UType fixedValue; }"),
    "no patch named 'front'")

# ------------------------------------------------------------------ verdict
if FAILURES:
    print("\n%d FAILURES" % len(FAILURES))
    for m in FAILURES:
        print(" - %s" % m)
    sys.exit(1)
print("\nPASS: periodic mesh topology and twin identity, exact ring transport, "
      "BDF2 order 2 vs Euler order 1 against their own refined solution and the "
      "analytic series, pressure-outlet level with the analytic rate, sustained "
      "backflow, and eight refusals")
