#!/usr/bin/env python3
"""Verification of the opt-in independent water phase (5.402, P2-OLGA).

The increment: the two-fluid model carried water as a CUT -- a passive scalar
transported with the liquid, one liquid velocity. With a `waterPhase{}` block the
liquid is two liquids. The closure's liquid flux is untouched and is split by a
transported water volume fraction aw = alpha * water with its own velocity,

    vO = vL - water * sW,   vW = vL + (1 - water) * sW,

so alpha_o vO + alpha_w vW = alpha vL identically, while sW (oil to water) relaxes
on the same reduced two-momentum row and the same semi-implicit quadratic drag the
gas/liquid slip already uses. rhoWater != rhoOil also makes the cell's liquid
density composition-weighted, so the inertia and the gravity head follow the
separated profile.

Criterion makeup. Everything is graded against the runs' own published numbers, so
no assertion depends on a hard-coded kernel value:

  P1. THE DECLARATION IS HONOURED, AND AN ABSENT BLOCK IS THE OLD MODEL. The
      declared run echoes its closure and adds wA/vW/vO/wS columns; the twin with
      the block cut out prints none of them and still runs clean.

  P2. THE SPLIT IS ALGEBRAICALLY EXACT at every cell of every frame of both
      cases: wA == alpha * water, wA <= alpha, and the volume-flux identity
      (alpha - wA) vO + wA vW == vsl (the superficial liquid flux).

  P3. A SEALED COLUMN CONSERVES ITS WATER. sum(wA * dx) is the same value at
      every frame and equals the declared inventory alpha0 * water0 * L exactly.

  P4. THE SLIP SATURATES INSTEAD OF RUNNING AWAY. The frame series of max|sW|
      grows with a decreasing increment and plateaus; the drag-limited ceiling is
      far below what the same drive would produce without it (an undamped drive
      of the measured size over the same horizon is two orders of magnitude
      larger). Cells that hold only one of the two liquids carry no slip.

  P5. GRAVITY SEGREGATES THE TWO LIQUIDS. The water centroid moves down-dip
      monotonically, the toe floods (cut -> 1) and the crest dries out, while the
      passive-cut twin holds the cut at its declared value token for token: the
      old model cannot produce this profile at all.

  P6. A FLOWING LINE HOLDS BACK WATER. Horizontal, so no buoyancy component: the
      drive is the flow resistance and the denser liquid falls behind. The cut
      enriches at the inlet end, the delivered cut drops below the fed cut, sW is
      negative everywhere, and the passive twin is flat.

  P7. EQUAL DENSITIES IS THE OLD MODEL, EXACTLY. With rhoWater := rhoOil the
      drive vanishes, every wS prints exactly 0, and the shared keys
      (alpha/water/vsl/vsg/s) are token-identical to the block-cut twin -- the
      new machinery is inert, not merely close.

  P8. THE ANSWER IS NOT AN ARTIFACT OF THE STEP SIZE. The 50x coarser dt runs
      clean, conserves the same inventory, never breaches wA <= alpha (the drift
      flux is limited, so an overshot Courant number cannot create or destroy
      water) and lands on the same terminal slip and centroid.

  P9. THE GRAMMAR IS REFUSED. Eight malformed or self-contradictory declarations
      fail loudly, including the disabled block the parse refuses to read keys
      under and the coexistence with sixEquation, which owns the same velocity.

usage: check_water_phase.py <exe> <segregation-case.dict> <water-lag-case.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE_SEG, CASE_LAG = sys.argv[1], sys.argv[2], sys.argv[3]
if not os.path.isabs(EXE):
    EXE = os.path.abspath(EXE)
TMP = tempfile.mkdtemp(prefix="cf_water_phase_")

SHARED = ("alpha", "water", "vsl", "vsg", "s")
SPLIT = ("wA", "vW", "vO", "wS")


def fail(msg):
    shutil.rmtree(TMP, ignore_errors=True)
    raise SystemExit("FAIL: " + msg)


def run(text, tag, expect_ok=True):
    """Write a variant, run it, return stdout (fail on a nonzero exit)."""
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True)
    out = p.stdout + p.stderr
    if expect_ok and p.returncode != 0:
        fail("run %s exited %d: %s" % (tag, p.returncode, out[-500:]))
    return p.returncode, out


def refuse(tag, text, needle):
    code, out = run(text, tag, expect_ok=False)
    if code == 0:
        fail("%s was accepted (expected a refusal mentioning %r)" % (tag, needle))
    if needle not in out:
        fail("%s refused with the wrong words: %s" % (tag, out[-400:]))


def cut_block(text, name="waterPhase"):
    """The source with the top-level block removed (a comment may name it)."""
    m = re.search(r"^" + name + r"[ \t]*$", text, re.M)
    if not m:
        fail("no top-level %s{} block to cut" % name)
    i, depth = m.start(), 0
    k = text.index("{", m.end())
    for pos in range(k, len(text)):
        if text[pos] == "{":
            depth += 1
        elif text[pos] == "}":
            depth -= 1
            if depth == 0:
                break
    else:
        fail("%s{} braces do not balance" % name)
    end = pos + 1
    while end < len(text) and text[end] in " \n":
        end += 1
    out = text[:i] + text[end:]
    if re.search(r"^" + name + r"[ \t]*$", out, re.M):
        fail("%s block survived the cut" % name)
    return out


def cell_rows(out):
    """Frame-major list of per-cell dicts, from the `cell i ...` report rows."""
    rows = []
    for ln in out.splitlines():
        if ln.startswith("[chflow] cell "):
            body = ln.split("[chflow] ", 1)[1]
            m = re.match(r"cell (\d+) (.*)$", body)
            if not m:
                fail("unparsable cell row: " + body[:80])
            d = dict(re.findall(r"([a-zA-Z]\w*) (-?[\d.eE+-]+)", m.group(2)))
            d["_i"] = int(m.group(1))
            rows.append(d)
    if not rows:
        fail("no cell rows in the report")
    return rows


def frames(rows):
    """Split the row stream into frames of equal length (reportEvery cadence)."""
    n = max(r["_i"] for r in rows) + 1
    if len(rows) % n:
        fail("cell rows (%d) are not a whole number of frames of %d"
             % (len(rows), n))
    return [rows[i * n:(i + 1) * n] for i in range(len(rows) // n)]


def keyed(row, keys):
    return " ".join("%s %s" % (k, row[k]) for k in keys if k in row)


def fmax(fr, key):
    return max(abs(float(c[key])) for c in fr)


def rel(a, b, scale=1.0):
    return abs(a - b) / max(scale, 1e-300)


# ------------------------------------------------------------------ P1 runs
seg_src = open(CASE_SEG).read()
lag_src = open(CASE_LAG).read()
seg_dx = 2.0   # 60 m / 30 sections
lag_dx = 10.0  # 500 m / 50 sections

code, seg_out = run(seg_src, "seg")
code, seg_off_out = run(cut_block(seg_src), "seg_off")
code, lag_out = run(lag_src, "lag")
code, lag_off_out = run(cut_block(lag_src), "lag_off")

decl = [l for l in seg_out.splitlines() if "twoFluid waterPhase:" in l]
if len(decl) != 1 or "rhoWater 1000 drag 60" not in decl[0]:
    fail("closure echo missing or wrong: %r" % (decl[:1],))
for name, out in (("seg", seg_out), ("lag", lag_out)):
    if not cell_rows(out):
        fail(name + ": declared run has no cell rows")
    bad = [c for c in cell_rows(out) if any(k not in c for k in SPLIT)]
    if bad:
        fail("%s: %d cell rows lack the split columns (first: %s)"
             % (name, len(bad), keyed(bad[0], SHARED)))
for name, out in (("seg_off", seg_off_out), ("lag_off", lag_off_out)):
    if any("wA" in c for c in cell_rows(out)):
        fail(name + ": the block-free run still reports a separate water phase")
    if "twoFluid waterPhase:" in out:
        fail(name + ": the block-free run echoes a closure it never declared")
print("OK  P1 declaration honoured, block-free twin silent "
      "(%d + %d cell rows)" % (len(cell_rows(seg_out)), len(cell_rows(lag_out))))

# ------------------------------------------------------- P2 algebraic split
seg_fr = frames(cell_rows(seg_out))
lag_fr = frames(cell_rows(lag_out))
worst_id = worst_mom = worst_over = 0.0
for fr in seg_fr + lag_fr:
    for c in fr:
        a, w = float(c["alpha"]), float(c["water"])
        aw, vw, vo = float(c["wA"]), float(c["vW"]), float(c["vO"])
        worst_id = max(worst_id, rel(aw, a * w, max(a * w, 1e-6)))
        worst_over = max(worst_over, aw - a)
        vsl = float(c["vsl"])
        worst_mom = max(worst_mom, abs((a - aw) * vo + aw * vw - vsl))
# `water` prints to 12 significant digits and `wA` to 17, so the product of the
# rounded cut and the holdup can only be checked at the report's own precision.
if worst_id > 1e-10:
    fail("wA != alpha * water by %.3e" % worst_id)
if worst_over > 1e-12:
    fail("the water volume fraction exceeds the holdup by %.3e" % worst_over)
if worst_mom > 1e-9:
    fail("alpha_o vO + alpha_w vW != vsl by %.3e m2/s3" % worst_mom)
print("OK  P2 split exact: wA == alpha*water (%.1e), wA <= alpha (%.1e), "
      "alpha_o vO + alpha_w vW == vsl (%.1e) over %d rows"
      % (worst_id, worst_over, worst_mom, len(seg_fr) * 30 + len(lag_fr) * 50))

# --------------------------------------------------- P3 sealed conservation
inv = [sum(float(c["wA"]) * seg_dx for c in fr) for fr in seg_fr]
spread = max(inv) - min(inv)
declared = 60.0 * 0.6 * 0.5  # length * alpha0 * water0
if spread > 1e-9:
    fail("the sealed column's water volume moves by %.3e m3" % spread)
if rel(inv[0], declared, declared) > 1e-12:
    fail("the initial water volume is %.12f, the case declares %.1f"
         % (inv[0], declared))
print("OK  P3 sealed water volume invariant at %.6f m3 over %d frames "
      "(spread %.1e)" % (inv[0], len(inv), spread))

# ------------------------------------------------------- P4 slip saturation
series = [fmax(fr, "wS") for fr in seg_fr]
grown = [series[i + 1] - series[i] for i in range(len(series) - 1)]
if series[0] != 0.0:
    fail("the slip starts developed: %.6f" % series[0])
if series[-1] < 0.5:
    fail("the slip never developed: max |sW| %.6f" % series[-1])
if series[-1] > 1.5:
    fail("the slip ran past its drag ceiling: %.6f" % series[-1])
if min(grown) < 0 or grown[-1] > grown[0]:
    fail("the slip series is not a saturating growth: %s" % (series,))
# an undamped drive of the same size would have reached this instead: the
# terminal balance the closure documents, sW* = sqrt(|R| / (C_W D_W))
rhoW, rhoO, C = 1000.0, 850.0, 60.0
ao = aw_ = 0.6 * 0.5
drive = abs(1.0 / rhoW - 1.0 / rhoO) * (0.6 * 850.0 + 0.4 * 20.0) \
        * 9.81 * math.sin(math.radians(10.0))
dsum = 1.0 / (rhoO * ao) + 1.0 / (rhoW * aw_)
terminal = math.sqrt(drive / (C * dsum))
if not 0.4 * terminal < series[-1] < 2.5 * terminal:
    fail("terminal slip %.4f disagrees with the reported plateau %.4f"
         % (terminal, series[-1]))
single = [(c["water"], c["wS"]) for fr in seg_fr for c in fr
          if float(c["water"]) < 1e-6 or 1.0 - float(c["water"]) < 1e-6]
if any(abs(float(v)) > 1e-2 for _, v in single):
    fail("a single-liquid cell carries slip: %s" % (single[:2],))
print("OK  P4 slip saturates %s (terminal estimate %.4f, undamped would be "
      "%.1f) and dies with the interface"
      % (" ".join("%.4f" % s for s in series), terminal,
         drive * 120.0))

# ------------------------------------------------ P5 gravity segregation case
cent = [sum(float(c["wA"]) * c["_i"] for c in fr) / sum(float(c["wA"]) for c in fr)
        for fr in seg_fr]
if any(cent[i + 1] < cent[i] - 1e-9 for i in range(len(cent) - 1)):
    fail("the water centroid moved back up-dip: %s" % (cent,))
if cent[-1] - cent[0] < 5.0:
    fail("the water centroid only moved %.3f cells" % (cent[-1] - cent[0]))
toe, crest = seg_fr[-1][29], seg_fr[-1][0]
if float(toe["water"]) < 0.99:
    fail("the low point did not flood: cut %.6f" % float(toe["water"]))
if float(crest["water"]) > 0.35:
    fail("the high point did not drain: cut %.6f" % float(crest["water"]))
off_fr = frames(cell_rows(seg_off_out))
flat = all(keyed(c, ("water",)) == "water 0.5" for fr in off_fr for c in fr)
if not flat:
    fail("the passive-cut twin segregated without the block")
alpha_moved = any(c["alpha"] != o["alpha"]
                  for fr, o_ in zip(seg_fr, off_fr) for c, o in zip(fr, o_)
                  if float(c["water"]) != float(o["water"]))
if not alpha_moved:
    fail("segregating the liquids changed no holdup at all")
print("OK  P5 water runs down-dip: centroid %.3f -> %.3f, toe cut %.6f, "
      "crest cut %.6f, passive twin frozen at 0.5"
      % (cent[0], cent[-1], float(toe["water"]), float(crest["water"])))

# ------------------------------------------------------- P6 flowing water lag
lag_off_fr = frames(cell_rows(lag_off_out))
# the passive cut is uniform to the report's rounding (the largest excursion is
# the 12th digit), so flatness is graded numerically, not token-wise
flat_off = max(abs(float(c["water"]) - 0.6) for fr in lag_off_fr for c in fr)
if flat_off > 1e-11:
    fail("the passive-cut flowing twin developed a cut profile (%.3e)"
         % flat_off)
fin = lag_fr[-1]
cut_in, cut_out = float(fin[0]["water"]), float(fin[-1]["water"])
if not cut_in > 0.62:
    fail("the inlet end did not enrich: cut %.6f" % cut_in)
if not cut_out < 0.55:
    fail("the outlet end did not lean out: cut %.6f" % cut_out)
signs = [float(c["wS"]) for fr in lag_fr for c in fr]
if max(signs) > 0.0:
    fail("water ran ahead of oil in a resisting line (%d positive slips)"
         % sum(1 for v in signs if v > 0))
if -min(signs) > 0.2:
    fail("the flowing slip exceeded the drag-limited magnitude: %.4f"
         % min(signs))
if all(c["alpha"] == o["alpha"] for fr, o_ in zip(lag_fr, lag_off_fr)
       for c, o in zip(fr, o_)):
    fail("the separated profile changed no holdup: the density head is inert")
print("OK  P6 flowing line holds water back: cut %.6f -> %.6f, sW in [%.4f, "
      "%.4f], passive twin flat at 0.6 (%.1e)"
      % (cut_in, cut_out, min(signs), max(signs), flat_off))

# ------------------------------------------- P7 equal densities == old model
for tag, src, dx in (("segA", seg_src, "A"), ("lagB", lag_src, "B")):
    eq_src = re.sub(r"rhoWater 1000;", "rhoWater 850;", src, count=1)
    if "rhoWater 850;" not in eq_src:
        fail("could not set rhoWater to the oil density in " + tag)
    code, eq_out = run(eq_src, tag + "_eq")
    eq_fr = frames(cell_rows(eq_out))
    off_fr2 = frames(cell_rows(seg_off_out if tag == "segA" else lag_off_out))
    if any(c["wS"] != "0" for fr in eq_fr for c in fr):
        fail("%s_eq: an equal-density split still carries slip" % tag)
    if len(eq_fr) != len(off_fr2):
        fail("%s_eq: frame count differs from the block-free twin" % tag)
    for a, b in zip(eq_fr, off_fr2):
        for ca, cb in zip(a, b):
            if keyed(ca, SHARED) != keyed(cb, SHARED):
                fail("%s_eq: rhoWater == rhoOil did not reduce to the old "
                     "model (cell %d: %s vs %s)"
                     % (tag, ca["_i"], keyed(ca, SHARED), keyed(cb, SHARED)))
    inv_eq = sum(float(c["wA"]) * (seg_dx if tag == "segA" else lag_dx)
                 for c in eq_fr[-1])
    inv_off = sum(float(c["alpha"]) * float(c["water"])
                  * (seg_dx if tag == "segA" else lag_dx) for c in off_fr2[-1])
    if rel(inv_eq, inv_off, inv_off) > 1e-9:
        fail("%s_eq: inventory %.9f vs twin %.9f" % (tag, inv_eq, inv_off))
print("OK  P7 equal densities are inert: wS token 0 everywhere and every "
      "shared token equals the block-free twin, both cases")

# ------------------------------------------------------- P8 coarse time step
coarse = seg_src.replace("dt 0.01;", "dt 0.5;")
if coarse == seg_src:
    fail("coarse-dt variant unchanged")
code, co_out = run(coarse, "coarse")
co_fr = frames(cell_rows(co_out))
co_inv = [sum(float(c["wA"]) * seg_dx for c in fr) for fr in co_fr]
if max(co_inv) - min(co_inv) > 1e-9:
    fail("coarse dt loses water: %.6e" % (max(co_inv) - min(co_inv)))
if any(float(c["wA"]) > float(c["alpha"]) + 1e-12
       for fr in co_fr for c in fr):
    fail("coarse dt pushes the water volume past the holdup")
if abs(fmax(co_fr[-1], "wS") - series[-1]) > 0.01 * series[-1]:
    fail("the terminal slip depends on the step size: %.6f vs %.6f"
         % (fmax(co_fr[-1], "wS"), series[-1]))
co_cent = sum(float(c["wA"]) * c["_i"] for c in co_fr[-1]) \
          / sum(float(c["wA"]) for c in co_fr[-1])
if abs(co_cent - cent[-1]) > 0.5:
    fail("the segregated profile depends on the step size: %.3f vs %.3f"
         % (co_cent, cent[-1]))
print("OK  P8 50x coarser dt: inventory %.6f, wA <= alpha, |sW| %.4f "
      "(fine %.4f), centroid %.2f (fine %.2f)"
      % (co_inv[-1], fmax(co_fr[-1], "wS"), series[-1], co_cent, cent[-1]))

# ---------------------------------------------------------- P9 refusals
def sub1(text, a, b):
    if text.count(a) != 1:
        fail("anchor %r appears %d times" % (a, text.count(a)))
    return text.replace(a, b)

refuse("rf_word", sub1(seg_src, "enable true;", "enable yes;"),
       "waterPhase enable must be true or false")
refuse("rf_false", sub1(seg_src, "enable true;", "enable false;"),
       "declares enable false")
refuse("rf_nonpositive", sub1(seg_src, "rhoWater 1000;", "rhoWater -1;"),
       "rhoWater must be a positive density")
refuse("rf_missing", re.sub(r"\n\s*rhoWater 1000;", "", seg_src, count=1),
       "missing required key 'rhoWater'")
refuse("rf_drag", sub1(seg_src, "interfacialDrag 60;", "interfacialDrag 0;"),
       "interfacialDrag must be positive")
refuse("rf_six", sub1(seg_src, "closure\n{",
                      "sixEquation\n{\n    enable true;\n}\n\nclosure\n{"),
       "cannot be combined with sixEquation")
refuse("rf_nowater", sub1(seg_src, "water 0.5;", "water 0;"),
       "holds any water to separate")
# the feed composition lives in boundaries{inlet{...}}: a dry initial state is
# legal when the inflow carries water, and only dry on both sides is a refusal
lagdry = sub1(lag_src, "water 0.6;", "water 0;")
refuse("rf_dry_both", lagdry.replace("waterFraction 0.6;", "waterFraction 0;"),
       "holds any water to separate")
code, okfeed = run(lagdry, "lagdry_feed_ok")
if "wA" not in okfeed.splitlines()[-1] and not cell_rows(okfeed):
    fail("an inflow-fed water phase was refused")
print("OK  P9 eight malformed declarations refused, and a dry initial state "
      "fed by a wet inflow accepted")

shutil.rmtree(TMP, ignore_errors=True)
print("OK  water phase: split exact (%.1e), sealed inventory %.3f invariant, "
      "slip saturates at %.4f (terminal %.4f), centroid down-dip %.2f -> %.2f, "
      "flowing line delivers cut %.4f vs fed 0.6, equal densities inert, "
      "coarse dt unchanged"
      % (worst_mom, inv[0], series[-1], terminal, cent[0], cent[-1], cut_out))
