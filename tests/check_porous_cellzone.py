#!/usr/bin/env python3
"""5.406 (T6) / 5.407 (T7): body sets and the Darcy-Forchheimer law.

Two increments, one checker, because the second is useless without the first:
the 3D kernel had no way to say "these cells" (§10 ③-a: `Zone` appeared nowhere,
and every region-dependent model -- melting, the VOF zone, the Lagrangian
source -- carried its own coordinate test that nothing could cross-check).

What is verified, in order:

  A. UNDECLARED MEANS SILENT. A case with no `porous` block prints no zone line
     and no pressure drop. A default path that changes when an optional feature
     is compiled in is a regression, not a refactor.

  B. DARCY IS THE CLOSED FORM. A duct one cell thick with `symmetry` on the
     large faces has plug flow and no wall shear, so the drop across a slab of
     thickness L is nu * L * u / K with nothing to subtract. At 80 cells the run
     gives 0.395881 against 0.4 -- 1.03% low, and the deficit is discretisation
     of the jump, not the model (see D).

  C. A ZONE IS A ZONE WHATEVER IT IS NAMED BY. The box, the explicit id list and
     the mesh's own volume group must select the same cells for the same
     geometry; the box and the id list give bit-identical pressure.

  D. THE DEFICIT GOES AWAY WITH RESOLUTION. 20 / 40 / 80 cells along the duct:
     the drop climbs monotonically toward the closed form and the gap shrinks by
     about half per halving of dx -- first order, which is what a sharp
     volumetric jump on a cell-centred scheme must be. Pinning the plateau
     instead would freeze an error in place.

  E. THE INERTIAL TERM IS QUADRATIC. inertialResistance alone, at u and at 2u:
     the drop ratio is 4.0 (3.983 measured), and with both terms the drop is the
     sum of the two single-term runs.

  F. THE MESH CAN NAME A BODY. prismChannel_22.msh carries `3 200 "fluid"` on
     its 20 prisms; the reader hands that to the mesh, and `region fluid` owns
     exactly the number of dim-3 elements the file says -- counted from the
     file, not hardcoded.

  G. THE STEADY PATH IS PINNED, NOT PRAISED. SIMPLE reaches a fixed point at
     84% of the closed form and no iteration count moves it; that is a property
     of the existing pressure-velocity coupling against a volumetric sink, it is
     recorded here so a future fix shows up, and T7's quantitative claim rests
     on the transient path.

  H. A ZONE THAT CANNOT BE INTERPRETED IS REFUSED: no selector, two selectors,
     an inverted or empty box, a repeated or out-of-range cell id, a non-integer
     id, a region on a mesh with no regions, an unknown region name, K = 0,
     a negative C, a zone with no resistance, two zones on one cell.

Usage: check_porous_cellzone.py <chflow-piso-foam> <chflow-simple-foam>
       <pisoDarcy case> <forchheimer case> <cells case> <region case>
       <simpleDarcy case> <prismChannel_22.msh>
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 9:
    sys.exit("usage: check_porous_cellzone.py <piso> <simple> <pisoDarcy> "
             "<forchheimer> <cells> <region> <simpleDarcy> <msh>")

PISO = os.path.abspath(sys.argv[1])
SIMPLE = os.path.abspath(sys.argv[2])
CASE_DARCY = os.path.abspath(sys.argv[3])
CASE_FORCH = os.path.abspath(sys.argv[4])
CASE_CELLS = os.path.abspath(sys.argv[5])
CASE_REGION = os.path.abspath(sys.argv[6])
CASE_SIMPLE = os.path.abspath(sys.argv[7])
MESH = os.path.abspath(sys.argv[8])

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


TMP = tempfile.mkdtemp(prefix="chflow-porous-")


def run(exe, text, tag, expect_zero=True):
    """Run a case variant from the temp dir, with the mesh path made absolute."""
    text = text.replace('../../meshes/', os.path.dirname(MESH) + '/')
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-900:]))
    return blob


def span(blob):
    """The pressure span the app prints, or None."""
    m = re.search(r"p range: (\S+) \.\. (\S+)", blob)
    if not m:
        return None
    return float(m.group(2)) - float(m.group(1))


def endpoints(blob):
    m = re.search(r"p range: (\S+) \.\. (\S+)", blob)
    return m.groups() if m else (None, None)


def zone_line(blob):
    m = re.search(r"porous (\S+) cells (\d+) permeability (\S+) inertialResistance (\S+)"
                  r"(?: volume (\S+))?", blob)
    return m.groups() if m else None


def mesh_volume(blob):
    """The volume the reader itself reports for the mesh, however it words it."""
    m = re.search(r"(?:volume|total volume) (\S+)", blob)
    return float(m.group(1)) if m else None


def refuse(exe, text, tag, needle):
    blob = run(exe, text, tag, expect_zero=False)
    if "porous zone" not in blob and "cellSet" not in blob and needle not in blob:
        last = blob.strip().splitlines()[-1] if blob.strip() else "<no output>"
        fail("%s: expected a refusal containing %r -- got %s" % (tag, needle, last[-200:]))
    elif needle not in blob:
        fail("%s: the refusal said something else than %r" % (tag, needle))
    else:
        ok("%s refused: %s" % (tag, needle))


def near(got, want, tol, what):
    if got is None:
        fail("%s: no reading" % what)
        return False
    if abs(got - want) > tol * abs(want):
        fail("%s: got %.10g, want %.10g within %.1f%%" % (what, got, want, 100 * tol))
        return False
    ok("%s: %.10g vs %.10g (%.2f%%)" % (what, got, want, 100 * abs(got - want) / abs(want)))
    return True


# The geometry every duct case shares: L = 0.2 m of slab in a plug-flow duct.
NU = 1.0e-5
U0 = 0.1
SLAB = 0.2


# ---------------------------------------------------------------- A. silence
plain = read(CASE_DARCY).replace("porous", "porousOff")
blob = run(PISO, plain, "piso-plain")
if zone_line(blob):
    fail("an undeclared case printed a porous zone line: %r" % (zone_line(blob),))
else:
    ok("A1 piso: no `porous` block, no zone line")
s_plain = span(blob)
if s_plain is None or s_plain > 1.0e-8:
    fail("A2: an undeclared duct must need no pressure, got %r" % s_plain)
else:
    ok("A2 piso: undeclared drop %.3e (plug flow needs no gradient)" % s_plain)

# The steady case exits non-zero because it reports NOT converged; that
# is the finding recorded in G3, not a harness accident.
blob_s_plain = run(SIMPLE, read(CASE_SIMPLE).replace("porous", "porousOff"),
                   "simple-plain", expect_zero=False)
if zone_line(blob_s_plain):
    fail("A3: SIMPLE printed a zone line for an undeclared case")
else:
    ok("A3 simple: no zone line")
s_s_plain = span(blob_s_plain)
if s_s_plain is None or s_s_plain > 1.0e-5:
    fail("A4: SIMPLE undeclared drop %r is not the no-resistance baseline" % s_s_plain)
else:
    ok("A4 simple: undeclared drop %.3e" % s_s_plain)

# ------------------------------------------------------------ B/C. Darcy law
blob = run(PISO, read(CASE_DARCY), "piso-darcy")
z = zone_line(blob)
if not z or z[0] != "bed" or int(z[1]) != 16:
    fail("B1: the 0.2 m slab of an 80-cell duct is 16 cells, got %r" % (z,))
else:
    ok("B1: box (0.4 0 0  0.6 0.1 0.1) owns 16 cells, named 'bed'")
s_darcy = span(blob)
near(s_darcy, NU * SLAB * U0 / 5.0e-7, 0.02, "B2 Darcy drop vs nu*L*u/K")
# A body set has to state the volume it owns, or nothing can be audited against
# it: 16 of 80 equal cells along the duct is one fifth of the duct, exactly.
mv = mesh_volume(blob)
zv = float(z[4]) if z and z[4] else None
if mv is None or zv is None:
    fail("B4: no mesh or zone volume reading (mesh %r zone %r)" % (mv, zv))
elif abs(zv - mv / 5.0) > 1e-12 * mv:
    fail("B4: the 0.2 m slab of a 1 m duct owns %.12g of %.12g, not one fifth"
         % (zv, mv))
else:
    ok("B4: zone volume %.6g = mesh volume %.6g / 5 -- the set is the geometry"
       % (zv, mv))
if endpoints(blob) != ('-0.00279440888281', '0.393086334528'):
    fail("B3: the pinned pressure endpoints moved: %r" % (endpoints(blob),))
else:
    ok("B3: endpoints -0.00279440888281 .. 0.393086334528 as pinned")

blob_c = run(PISO, read(CASE_CELLS), "piso-cells")
z_c = zone_line(blob_c)
if not z_c or int(z_c[1]) != 16:
    fail("C1: the id list (32..47) is 16 cells, got %r" % (z_c,))
else:
    ok("C1: cells (32..47) owns 16 cells")
if endpoints(blob_c) != endpoints(blob):
    fail("C2: box and id list selected the same 16 cells but solved to a "
         "different pressure: %r vs %r" % (endpoints(blob_c), endpoints(blob)))
else:
    ok("C2: box and id list agree to the last digit -- one zone, two names")

# ------------------------------------------------------- D. resolution trend
spans = []
for n in (20, 40, 80):
    b = run(PISO, read(CASE_DARCY).replace("cells (80 1 1);", "cells (%d 1 1);" % n),
            "refine-%d" % n)
    v = span(b)
    if v is None:
        fail("D%d: no reading on the %d-cell duct" % (n, n))
    spans.append(v)
analytic = NU * SLAB * U0 / 5.0e-7
if spans[0] is not None and spans[1] is not None and spans[2] is not None:
    if not (spans[0] < spans[1] < spans[2] < analytic):
        fail("D: the drop must climb toward the closed form with resolution, got "
             "%r against %.4g" % (spans, analytic))
    else:
        ok("D1: 20/40/80 cells: %.6f < %.6f < %.6f < %.1f (closed form)"
           % (spans[0], spans[1], spans[2], analytic))
        g1, g2 = analytic - spans[0], spans[0] and (analytic - spans[1])
        gap1, gap2 = analytic - spans[1], analytic - spans[2]
        if not (0.0 < gap2 < gap1 < spans[0] and spans[0]):
            fail("D2: the deficit must shrink, got gaps %.6f then %.6f" % (gap1, gap2))
        else:
            ok("D2: deficit %.6f -> %.6f -> %.6f, ratio %.2f per halving of dx"
               % (analytic - spans[0], gap1, gap2, gap1 / gap2))

# K ladder: 4x the resistance, 4x the drop (linearity of the Darcy term).
b_k4 = run(PISO, read(CASE_DARCY).replace("permeability 5.0e-7;", "permeability 1.25e-7;"),
           "piso-k4")
s_k4 = span(b_k4)
if s_darcy and s_k4:
    near(s_k4 / s_darcy, 4.0, 0.05, "D3 drop ratio for K/4")
    near(s_k4, NU * SLAB * U0 / 1.25e-7, 0.06, "D4 K/4 drop vs closed form")

# ------------------------------------------------------ E. the inertial term
blob_f = run(PISO, read(CASE_FORCH), "piso-forch")
z_f = zone_line(blob_f)
if not z_f or z_f[0] != "screen" or z_f[2] != "0":
    fail("E1: the inertial case should declare no permeability, got %r" % (z_f,))
else:
    ok("E1: zone 'screen', permeability 0 (absent), inertialResistance 20")
s_f = span(blob_f)
near(s_f, 20.0 * SLAB * U0 * U0, 0.02, "E2 Forchheimer drop vs C*L*u^2")
blob_f2 = run(PISO, read(CASE_FORCH).replace("U (0.1 0 0);", "U (0.2 0 0);"), "piso-forch2u")
s_f2 = span(blob_f2)
if s_f and s_f2:
    near(s_f2 / s_f, 4.0, 0.02, "E3 doubling u quadruples the inertial drop")
    near(s_f2, 20.0 * SLAB * 0.2 * 0.2, 0.02, "E4 u=0.2 drop vs C*L*u^2")

# Both terms at once: the drop is the sum of the two single-term runs.
both = read(CASE_FORCH).replace("inertialResistance 20;",
                               "permeability 5.0e-7;\n        inertialResistance 20;")
s_both = span(run(PISO, both, "piso-both"))
if s_both and s_darcy and s_f:
    near(s_both, s_darcy + s_f, 0.02, "E5 Darcy + Forchheimer is the sum of both")

# --------------------------------------------------------- F. mesh-named body
# Count the dim-3 elements of tag 200 in the fixture instead of hardcoding it:
# the anchor is "the reader found what the file says", whatever the file says.
tag_of = {}
in_el = False
for line in read(MESH).splitlines():
    if line.strip() == "$Elements":
        in_el = True
        continue
    if line.strip() == "$EndElements":
        in_el = False
        continue
    if in_el:
        f = line.split()
        if len(f) > 3 and f[1] in ("1", "4", "5", "6", "7", "10", "11", "12") and f[2] == "2":
            tag_of[f[3]] = tag_of.get(f[3], 0) + 1
want = tag_of.get("200", 0)
blob_r = run(PISO, read(CASE_REGION), "piso-region")
m = re.search(r"gmsh: cell region (\S+) cells (\d+)", blob_r)
if not m or m.group(1) != "fluid" or int(m.group(2)) != want:
    fail("F1: the fixture tags %d volume elements 200; the reader said %r"
         % (want, m.groups() if m else None))
else:
    ok("F1: `3 200 \"fluid\"` reaches the mesh as %d cell regions" % want)
z_r = zone_line(blob_r)
if not z_r or int(z_r[1]) != want:
    fail("F2: `region fluid` should own the whole body (%d cells), got %r"
         % (want, z_r))
else:
    ok("F2: the zone built from the region owns the same %d cells" % want)
# The region IS the body: its volume must equal what the reader says the whole
# mesh is, to the last digit -- that is the conservation claim 11-T6 asked for.
mv_r, zv_r = mesh_volume(blob_r), (float(z_r[4]) if z_r and z_r[4] else None)
if mv_r is None or zv_r is None:
    fail("F2b: no volume reading on the region case (%r / %r)" % (mv_r, zv_r))
elif abs(zv_r - mv_r) > 1e-12 * mv_r:
    fail("F2b: region zone volume %.12g != mesh total volume %.12g" % (zv_r, mv_r))
else:
    ok("F2b: the mesh-named body is the whole body: %.6g == %.6g" % (zv_r, mv_r))
s_reg = span(blob_r)
near(s_reg, NU * 1.0 * U0 / 1.0e-7, 0.12, "F3 region zone drop vs nu*L*u/K (20 prisms)")
s_reg4 = span(run(PISO, read(CASE_REGION).replace("permeability 1.0e-7;",
                                                 "permeability 4.0e-7;"), "piso-region-k4"))
if s_reg and s_reg4:
    near(s_reg / s_reg4, 4.0, 0.03, "F4 linearity on the mesh-named body")
s_regp = span(run(PISO, read(CASE_REGION).replace("porous", "porousOff"), "piso-region-plain"))
if s_regp is None or s_regp > 1.0e-9:
    fail("F5: the region duct without a zone must be resistance-free, got %r" % s_regp)
else:
    ok("F5: same mesh, no zone: %.3e" % s_regp)

# ------------------------------------------------------------- G. SIMPLE pin
blob_s = run(SIMPLE, read(CASE_SIMPLE), "simple-darcy", expect_zero=False)
z_s = zone_line(blob_s)
if not z_s or int(z_s[1]) != 16:
    fail("G1: SIMPLE should see the same 16-cell box, got %r" % (z_s,))
else:
    ok("G1: the same zone builder on the steady path (16 cells)")
s_s = span(blob_s)
if s_s is None or abs(s_s - 0.0336631) > 1.0e-5:
    fail("G2: the pinned SIMPLE fixed point moved: %r (want 0.0336631)" % s_s)
else:
    ok("G2: SIMPLE fixed point %.7g pinned" % s_s)
ratio = s_s / (NU * SLAB * U0 / 5.0e-6) if s_s else 0
if not (0.80 <= ratio <= 0.90):
    fail("G3: SIMPLE is expected to stall at ~84%% of the closed form, got %.3f "
         "-- either it now solves properly (delete this anchor and claim the "
         "closed form) or the coupling broke" % ratio)
else:
    ok("G3: SIMPLE reaches %.1f%% of the closed form and no further" % (100 * ratio))

# ------------------------------------------------- I. the diagnosed stall
# 5.417 (W4): G2/G3 pin the DEFAULT arm's stall at 84.2% of the closed form.
# The mechanism is exact and measurable: the deferred split solves momentum
# with -V grad(p^n) on its right-hand side, so the field the predictor flux is
# built from already carries the pressure response rAU (force - grad p^n), and
# correctFluxes then subtracts rAUf snGrad(p) Sf a second time. On a plug-flow
# Darcy slab that makes the flux (1 + rAUf pd) times the cell velocity, so
# continuity forces U = phi / (1 + rAUf pd) and the drop reads 1/(1+rAUf pd) of
# its closed form -- with pd = nu/K = 2 and rAUf = 0.1 that is 1/1.2 = 83.3%,
# against the 84.2% G2 pins.
#
# `pressureFreePredictor yes` takes the deferred response back out of the
# predictor (Hfree + relaxU rAU grad p^n). It is OPT-IN: the default arm is
# bit-for-bit the one G2 pins, which is what keeps every standing anchor in
# this suite meaning what it did.
CLOSED = NU * SLAB * U0 / 5.0e-6


def simple_pf(text):
    return text.replace("    relaxP        0.4;",
                        "    relaxP        0.4;\n    pressureFreePredictor yes;")


blob_pf = run(SIMPLE, simple_pf(read(CASE_SIMPLE)), "simple-darcy-pf", expect_zero=False)
s_pf = span(blob_pf)
if s_pf is None:
    fail("I1: the pressure-free-predictor arm printed no pressure span")
else:
    ratio_pf = s_pf / CLOSED
    if not (0.97 <= ratio_pf <= 1.02):
        fail("I1: pressureFreePredictor should close the closed form to within 3%%"
             " on this mesh, got %.4f (%.1f%%)" % (s_pf, 100 * ratio_pf))
    else:
        ok("I1: with the deferred response removed the same case reads %.7g = %.1f%%"
           " of the closed form %.4g (the default arm is pinned at 84.2%% by G2)"
           % (s_pf, 100 * ratio_pf, CLOSED))
    if s_pf <= s_s:
        fail("I2: the opt-in arm must beat the default arm's stall, got %r vs %r"
             % (s_pf, s_s))
    else:
        ok("I2: and it is strictly closer to the closed form than the default arm")

# the residual is a discretisation error at the porous interface, not a stall:
# doubling the mesh has to move the opt-in arm further toward the closed form
fine = read(CASE_SIMPLE).replace("cells (80 1 1);", "cells (160 1 1);")
s_fine = span(run(SIMPLE, simple_pf(fine), "simple-darcy-pf-fine", expect_zero=False))
if s_pf is not None and s_fine is not None:
    ratio_fine = s_fine / CLOSED
    if not (ratio_fine > ratio_pf and 0.985 <= ratio_fine <= 1.02):
        fail("I3: doubling the mesh should carry the opt-in arm closer to the closed"
             " form, got %.4f (%.2f%%) from %.4f (%.2f%%)"
             % (s_fine, 100 * ratio_fine, s_pf, 100 * ratio_pf))
    else:
        ok("I3: mesh doubling moves it to %.2f%% -- the residual is interface"
           " discretisation, not a fixed-point stall" % (100 * ratio_fine))

# -------------------------------------------------------------- H. refusals
d = read(CASE_DARCY)
SEL = "box (0.4 0 0  0.6 0.1 0.1);"


def with_sel(sel):
    """The Darcy duct with a different way of naming the same zone."""
    return d.replace(SEL, sel)


no_sel = with_sel("")
refuse(PISO, no_sel, "r-no-selector", "exactly one of box / cells /")
two_sel = d.replace("box (0.4 0 0  0.6 0.1 0.1);",
                    "box (0.4 0 0  0.6 0.1 0.1);\n        cells (8);")
refuse(PISO, two_sel, "r-two-selector", "exactly one of box / cells /")
bad_box = d.replace("box (0.4 0 0  0.6 0.1 0.1);", "box (0.4 0 0  0.6 0.1);")
refuse(PISO, bad_box, "r-box-5", "box needs six numbers")
inv_box = d.replace("box (0.4 0 0  0.6 0.1 0.1);", "box (0.6 0 0  0.4 0.1 0.1);")
refuse(PISO, inv_box, "r-box-inverted", "the box is inverted")
far_box = d.replace("box (0.4 0 0  0.6 0.1 0.1);", "box (2.0 0 0  2.2 0.1 0.1);")
refuse(PISO, far_box, "r-box-empty", "catches no cell centre")
refuse(PISO, with_sel("cells (32 32 33);"), "r-cells-dup", "repeats a cell")
refuse(PISO, with_sel("cells (32 80);"), "r-cells-range",
       "is outside the mesh of 80 cells")
# `cells ()` is not a numeric list to the dictionary, so the empty list is
# refused one layer before the builder's own "an empty cell list is not a zone".
refuse(PISO, with_sel("cells ();"), "r-cells-empty", "is not a numeric list")
refuse(PISO, with_sel("cells (32.5);"), "r-cells-fraction", "cell ids must be")
zero_k = d.replace("permeability 5.0e-7;", "permeability 0;")
refuse(PISO, zero_k, "r-k-zero", "permeability must be a")
neg_c = read(CASE_FORCH).replace("inertialResistance 20;", "inertialResistance -20;")
refuse(PISO, neg_c, "r-c-negative", "inertialResistance must")
no_res = d.replace("permeability 5.0e-7;", "")
refuse(PISO, no_res, "r-no-resistance", "needs at least one of")
overlap = d.replace("    }\n}", "    }\n\n    bed2\n    {\n"
                    "        box (0.5 0 0  0.7 0.1 0.1);\n"
                    "        permeability 5.0e-7;\n    }\n}")
refuse(PISO, overlap, "r-overlap", "is already in cellSet")
empty_block = re.sub(r"porous\n\{.*?\n\}\n", "porous\n{\n}\n", d, count=1, flags=re.S)
refuse(PISO, empty_block, "r-no-zone", "declares no zone")
region_on_block = d.replace("box (0.4 0 0  0.6 0.1 0.1);", "region fluid;")
refuse(PISO, region_on_block, "r-region-block", "the mesh carries no cell regions")
bad_region = read(CASE_REGION).replace("region fluid;", "region sand;")
refuse(PISO, bad_region, "r-region-unknown", "is in region")

print("")
if FAILURES:
    print("check_porous_cellzone: %d anchor(s) FAILED" % len(FAILURES))
    for f in FAILURES:
        print("  - %s" % f)
    sys.exit(1)
print("check_porous_cellzone: all anchors passed")
