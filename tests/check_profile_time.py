#!/usr/bin/env python3
"""5.560 (PROFTIME): verifies the time-modulated profile inlet of the 3D
`patches{}` block (`UType profile` + `profile{ ... time{ t (...); factor (...); } }`):
U_face(t) = spatial(coord) * factor(t), factor piecewise linear in t with
constant extrapolation, re-written on the patch faces at every new time level
of the transient PISO solver.

  A. THE REGISTERED RAMP DECK. t = (0, 0.25, 0.5), factor = (1, 2, 1), dt = 0.1
     over 10 steps: the logged factor at each step equals the checker's own
     piecewise-linear interpolation to 1e-12, and the closed patch flux equals
     -factor * U0 * A to 1e-10 -- the boundary the solver carried, not just a
     number printed. The field answers the ramp (uMax rises on the up-leg,
     falls on the down-leg) and, after the hold at factor 1, settles within
     5% of the static-profile twin's final uMax.

  B. A UNIT FACTOR IS THE STATIC PROFILE, BIT FOR BIT. time{ t (0 1); factor
     (1 1); } reproduces the deck with no time{} block exactly (stdout minus
     the profile-time lines is identical).

  C. A FACTOR OF 2 IS A DOUBLED SPATIAL TABLE, BIT FOR BIT. time{ t (0 1);
     factor (2 2); } on u = 0.1 reproduces the static deck with u = 0.2
     exactly -- the factor multiplies the per-face values, not a lumped flux.

  D. AN ARBITRARY NON-UNIFORM TABLE ON FRACTIONAL STEPS. t = (0, 0.13, 0.37,
     0.5), factor = (0.75, 1.5, 0.6, 1.25), dt = 0.07: every step (including
     the clamped tail t > 0.5) matches the checker's own interpolation, under
     both Euler and BDF2 (`ddt backward`: 9 quadratic steps of 10).

  E. A NON-UNIFORM SPATIAL PROFILE TIMES THE RAMP. The Poiseuille parabola
     u = 3y - 15y^2 on the inlet faces with factor (1 2 1): the closed flux
     equals -factor * (mean 0.1) * A to 1e-10, i.e. each face carries
     spatial(y_f) * factor(t).

  F. REFUSALS. Unknown key in time{}, missing t or factor, one-entry t,
     mismatched table lengths, duplicate and descending t, non-finite t and
     factor, time{} not a block, time factor not numeric, the SAME time{}
     declared on the steady SIMPLE solver ("a steady solve has no time"), and
     time{} hidden under a non-profile UType -- each refused loudly.

Usage: check_profile_time.py <chflow-piso-foam> <chflow-simple-foam> <case.dict>
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    sys.exit("usage: check_profile_time.py <piso-foam> <simple-foam> <case.dict>")

PISO = os.path.abspath(sys.argv[1])
SIMPLE = os.path.abspath(sys.argv[2])
CASE = os.path.abspath(sys.argv[3])
BASE = open(CASE, encoding="utf-8").read()

TMP = tempfile.mkdtemp(prefix="chflow-profile-time-")
TOTAL = 0
FAILURES = []

# The base deck's inlet profile block (the exact text replaced by the variants).
RAMP_BLOCK = """            coord y;
            positions (0 0.2);
            u (0.1 0.1);
            time { t (0 0.25 0.5); factor (1 2 1); }"""


def check(cond, msg):
    global TOTAL
    TOTAL += 1
    if cond:
        print("  ok: %s" % msg)
    else:
        FAILURES.append(msg)
        print("FAIL: %s" % msg)


def deck(profile_body):
    """The registered deck with the inlet profile block body replaced."""
    if RAMP_BLOCK not in BASE:
        raise SystemExit("checker: ramp profile block not found in the registered deck")
    return BASE.replace(RAMP_BLOCK, profile_body, 1)


def run_arm(tag, exe, text):
    d = os.path.join(TMP, tag)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "case.dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], cwd=d, capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    return p.returncode, blob


def expect_refusal(tag, exe, text, needle):
    rc, blob = run_arm(tag, exe, text)
    ok = rc != 0 and needle in blob
    last = blob.strip().splitlines()[-1] if blob.strip() else "<no output>"
    check(ok, "refusal %s (rc=%d, %s)" % (tag, rc, needle if ok else last[-170:]))


def table(xs, ys, s):
    """The checker's own piecewise-linear table: linear inside, constant past ends."""
    if s <= xs[0]:
        return ys[0]
    if s >= xs[-1]:
        return ys[-1]
    hi = 1
    while hi + 1 < len(xs) and xs[hi] < s:
        hi += 1
    r = (s - xs[hi - 1]) / (xs[hi] - xs[hi - 1])
    return ys[hi - 1] + r * (ys[hi] - ys[hi - 1])


def strip_time(blob):
    return "\n".join(l for l in blob.splitlines() if "profile time" not in l)


def parse_steps(blob):
    return [(float(a), float(b), float(c)) for a, b, c in
            re.findall(r"profile time-step inlet t (\S+) factor (\S+) flux (\S+)", blob)]


def parse_umax(blob):
    return [(float(a), float(b)) for a, b in
            re.findall(r"t (\S+) uMax (\S+) cont ", blob)]


def rel(a, b):
    return abs(a - b) / max(1.0, abs(b))


U0, AREA = 0.1, 0.2 * 0.1
Q0 = U0 * AREA

# ------------------------------------------------- A: the registered ramp deck
rc, blob = run_arm("ramp", PISO, BASE)
check(rc == 0, "ramp: registered deck exits 0")
check("profile inlet inlet coord y points 2 faces 10" in blob,
      "ramp: spatial declaration unchanged (coord y, 2 points, 10 faces)")
check("profile time patches 1" in blob,
      "ramp: the app reports one time-modulated profile patch")
check(re.search(r"profile time inlet t 0 \.\. 0\.5 sample 3 factor0 1\b", blob) is not None,
      "ramp: parse-time report gives the table span and factor(0)")
steps = parse_steps(blob)
check(len(steps) == 10, "ramp: 10 steps logged (got %d)" % len(steps))
TT, TF = [0.0, 0.25, 0.5], [1.0, 2.0, 1.0]
ok_t = ok_f = ok_q = True
for k, (t, f, q) in enumerate(steps):
    te = 0.1 * (k + 1)
    fe = table(TT, TF, te)
    if rel(t, te) > 1e-11:
        ok_t = False
    if rel(f, fe) > 1e-11:
        ok_f = False
    if rel(q, -fe * Q0) > 1e-10:
        ok_q = False
check(ok_t, "ramp: step times are 0.1 .. 1.0")
check(ok_f, "ramp: every step's factor equals the checker's piecewise-linear table (1e-11)")
check(ok_q, "ramp: closed inlet flux equals -factor*U0*A at every step (1e-10)")
check("piso done: steps 10 endTime 1" in blob, "ramp: piso done reports 10 steps")

um = dict(parse_umax(blob))
check(um.get(0.2, 0.0) > um.get(0.1, 0.0) > 0.1,
      "ramp: uMax rises on the up-leg (%.6f -> %.6f)" % (um.get(0.1, 0), um.get(0.2, 0)))
check(um.get(0.5, 9.0) < um.get(0.4, 0.0),
      "ramp: uMax falls on the down-leg (%.6f -> %.6f)" % (um.get(0.4, 0), um.get(0.5, 0)))

# static twin (no time{} block) for the response and the bit gates
STATIC_BODY = """            coord y;
            positions (0 0.2);
            u (0.1 0.1);"""
rc_s, blob_s = run_arm("static", PISO, deck(STATIC_BODY))
check(rc_s == 0, "static twin: deck without time{} exits 0")
check("profile time patches" not in blob_s,
      "static twin: no time patch reported (the old path is untouched)")
check("profile time inlet" not in blob_s,
      "static twin: no profile-time line printed")
um_s = dict(parse_umax(blob_s))
u_ramp_end, u_static_end = um.get(1.0, 0.0), um_s.get(1.0, 0.0)
check(u_static_end > 0 and rel(u_ramp_end, u_static_end) < 0.05,
      "ramp: after the hold at factor 1, uMax(1) within 5%% of the static twin "
      "(%.6f vs %.6f)" % (u_ramp_end, u_static_end))

# ------------------------------- B: unit factor == static profile, bit for bit
rc, blob = run_arm("unit", PISO, deck("""            coord y;
            positions (0 0.2);
            u (0.1 0.1);
            time { t (0 1); factor (1 1); }"""))
check(rc == 0, "unit factor: exits 0")
check(strip_time(blob).splitlines() == strip_time(blob_s).splitlines(),
      "unit factor: stdout minus profile-time lines is identical to the static twin")

# ------------------------------ C: factor 2 == doubled spatial table, bit for bit
rc, blob = run_arm("factor2", PISO, deck("""            coord y;
            positions (0 0.2);
            u (0.1 0.1);
            time { t (0 1); factor (2 2); }"""))
check(rc == 0, "factor 2: exits 0")
rc_d, blob_d = run_arm("double", PISO, deck("""            coord y;
            positions (0 0.2);
            u (0.2 0.2);"""))
check(rc_d == 0, "doubled spatial twin: exits 0")
check(strip_time(blob).splitlines() == blob_d.splitlines(),
      "factor 2: equals the doubled spatial table (u 0.2) byte for byte")
check(parse_steps(blob) == [(0.1 * (k + 1), 2.0, -2.0 * Q0) for k in range(10)] or
      all(rel(f, 2.0) < 1e-12 and rel(q, -2.0 * Q0) < 1e-10 for _, f, q in parse_steps(blob)),
      "factor 2: every step logs factor 2 and flux -2*U0*A")

# ------------------------ D: arbitrary non-uniform table on fractional steps
NONUNI = """            coord y;
            positions (0 0.2);
            u (0.1 0.1);
            time { t (0 0.13 0.37 0.5); factor (0.75 1.5 0.6 1.25); }"""
TT2, TF2 = [0.0, 0.13, 0.37, 0.5], [0.75, 1.5, 0.6, 1.25]
for tag, scheme, extra in (("nonuniform_euler", "Euler", ""),
                           ("nonuniform_bdf2", "backward", "")):
    txt = deck(NONUNI).replace("dt            0.1;", "dt            0.07;", 1)
    txt = txt.replace("endTime       1.0;", "endTime       0.7;", 1)
    txt = txt.replace("ddt       Euler;", "ddt       %s;" % scheme, 1)
    rc, blob = run_arm(tag, PISO, txt)
    check(rc == 0, "%s: exits 0" % tag)
    st = parse_steps(blob)
    ok_t = ok_f = ok_q = len(st) == 10
    for k, (t, f, q) in enumerate(st):
        te = 0.7 * (k + 1) / 10.0
        fe = table(TT2, TF2, te)
        ok_t = ok_t and rel(t, te) <= 1e-11
        ok_f = ok_f and rel(f, fe) <= 1e-11
        ok_q = ok_q and rel(q, -fe * Q0) <= 1e-10
    check(ok_t, "%s: 10 fractional steps 0.07 .. 0.7" % tag)
    check(ok_f, "%s: factor matches the checker's table at every step (1e-11)" % tag)
    check(ok_q, "%s: flux matches -factor*U0*A at every step (1e-10)" % tag)
    if scheme == "backward":
        check("BDF2 steps 9 of 10" in blob,
              "nonuniform_bdf2: BDF2 ran 9 quadratic steps of 10")
    else:
        # the clamped tail past t = 0.5 keeps the last factor
        tail = [f for t, f, _ in st if t > 0.5 + 1e-9]
        check(len(tail) == 3 and all(rel(f, 1.25) <= 1e-11 for f in tail),
              "nonuniform_euler: the tail past the table end (3 steps) is clamped at 1.25")

# ------------------- E: non-uniform spatial profile times the ramp (per face)
PARA = """            coord y;
            positions (0 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09 0.1 0.11 0.12 0.13 0.14 0.15 0.16 0.17 0.18 0.19 0.2);
            u (0 0.0285 0.054 0.0765 0.096 0.1125 0.126 0.1365 0.144 0.1485 0.15 0.1485 0.144 0.1365 0.126 0.1125 0.096 0.0765 0.054 0.0285 0);
            time { t (0 0.25 0.5); factor (1 2 1); }"""
rc, blob = run_arm("parabola_ramp", PISO, deck(PARA))
check(rc == 0, "parabola ramp: exits 0")
# the 10 inlet faces sit at y = 0.01, 0.03, ..., 0.19, each 0.1 x 0.02:
# the checker re-derives the discrete area-weighted mean of u = 3y - 15y^2.
para_y = [0.01 + 0.02 * i for i in range(10)]
para_u = [3.0 * y - 15.0 * y * y for y in para_y]
QP = sum(u * 0.002 for u in para_u)
check(abs(QP - 0.00201) < 1e-12,
      "parabola ramp: discrete face flux of the parabola is 0.00201 (not the continuum 0.002)")
st = parse_steps(blob)
ok_q = len(st) == 10
for k, (t, f, q) in enumerate(st):
    fe = table(TT, TF, 0.1 * (k + 1))
    ok_q = ok_q and rel(f, fe) <= 1e-11 and rel(q, -fe * QP) <= 1e-10
check(ok_q, "parabola ramp: flux equals -factor * sum(spatial(y_f)*dA) (1e-10)")
check("profile inlet inlet coord y points 21 faces 10" in blob,
      "parabola ramp: 21 spatial stations on 10 faces")

# ------------------------------------------------------------------- F: refusals
HEAD = """            coord y;
            positions (0 0.2);
            u (0.1 0.1);"""
expect_refusal("time_unknown_key", PISO,
               deck(HEAD + "\n            time { t (0 1); factor (1 1); scale (1 1); }"),
               "time{} carries unknown key 'scale'")
expect_refusal("time_no_factor", PISO, deck(HEAD + "\n            time { t (0 1); }"),
               "time{} needs both t (...) and factor (...)")
expect_refusal("time_no_t", PISO, deck(HEAD + "\n            time { factor (1 1); }"),
               "time{} needs both t (...) and factor (...)")
expect_refusal("time_one_entry", PISO, deck(HEAD + "\n            time { t (0); factor (1); }"),
               "time.t needs at least two entries")
expect_refusal("time_length_mismatch", PISO,
               deck(HEAD + "\n            time { t (0 1); factor (1 1 1); }"),
               "time.t carries 2 entries for 3 factors")
expect_refusal("time_duplicate_t", PISO,
               deck(HEAD + "\n            time { t (0 0); factor (1 1); }"),
               "time.t must be strictly ascending")
expect_refusal("time_descending_t", PISO,
               deck(HEAD + "\n            time { t (0.5 0); factor (1 1); }"),
               "time.t must be strictly ascending")
expect_refusal("time_nan_factor", PISO,
               deck(HEAD + "\n            time { t (0 1); factor (1 nan); }"),
               "time table is not finite")
expect_refusal("time_inf_t", PISO,
               deck(HEAD + "\n            time { t (0 inf); factor (1 1); }"),
               "time table is not finite")
expect_refusal("time_not_block", PISO, deck(HEAD + "\n            time 0.5;"),
               "key 'time' is not a block")
expect_refusal("time_word_factor", PISO,
               deck(HEAD + "\n            time { t (0 1); factor (a b); }"),
               "key 'factor' is not a numeric list")
expect_refusal("simple_no_time", SIMPLE, BASE, "a steady solve has no time")
expect_refusal("simple_no_time_other_patch", SIMPLE,
               BASE.replace("outlet { UType zeroGradient; p 0; pType fixedValue; }",
                            "outlet { UType fixedValue; U (0 0 0); p 0; pType fixedValue; "
                            "profile { coord y; positions (0 0.2); u (0 0); "
                            "time { t (0 1); factor (1 1); } } }", 1),
               "declares profile but UType is 'fixedValue'")
expect_refusal("piso_time_on_fixed_patch", PISO,
               BASE.replace("outlet { UType zeroGradient; p 0; pType fixedValue; }",
                            "outlet { UType zeroGradient; p 0; pType fixedValue; "
                            "profile { coord y; positions (0 0.2); u (0 0); "
                            "time { t (0 1); factor (1 1); } } }", 1),
               "declares profile but UType is 'zeroGradient'")

# ------------------------------------------------------------------ verdict
if FAILURES:
    print("\n%d FAILURES" % len(FAILURES))
    for m in FAILURES:
        print(" - %s" % m)
    print("failed %d of %d checks" % (len(FAILURES), TOTAL))
    sys.exit(1)
print("\nPASS: %d checks -- the time-modulated profile inlet carries spatial*factor "
      "exactly on the patch flux every step, equals the static and doubled-spatial "
      "twins bit for bit when constant, survives arbitrary tables under Euler and "
      "BDF2, and every malformed time block (or steady declaration) is refused"
      % TOTAL)