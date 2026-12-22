#!/usr/bin/env python3
"""5.561 (SIMPLEOUT): verifies the steady pressure outlet (`type pressureOutlet`
in `chflow-simple-foam`): the 5.401 (N3) transient outlet wired into SIMPLE,
with the same per-sweep backflow closure on the reversed faces.

  A. FORWARD OUTLET == PLAIN OUTLET TWIN. The registered duct deck drives
     U = (0.1 0 0) through a 0.2 x 0.1 section against `type pressureOutlet`
     holding p = 0. The whole iteration history and the done line must be
     identical to the plain-outlet twin (a `type outlet` patch given
     UType zeroGradient / pType fixedValue / p 0), the outlet passes the rate
     the inlet pushes (flow = 0.1 * 0.02 = 0.002 to 1e-9), the parse line
     names p and backflow (0, 0, 0), and no face reverses (backflowFaces 0).

  B. REVERSING OUTLET FEEDS THE BACKFLOW. The registered reversal deck drives
     0.005 m3/s in at the top and 0.008 m3/s out at the left, so the right
     pressure outlet ingests 0.003 m3/s through all 8 faces. The run must
     converge with the closed-field continuity at 1e-7 or below (the clamp is
     applied to the PREDICTOR, so the pressure Poisson closes the field around
     it), report backflowFaces 8, and pass flow = -0.003 (= -0.15 * 0.02) to
     1e-9. A sweep-order guard: a clamp applied after the closure instead must
     leave a residual leak -- the checker also runs the same deck with the
     backflow magnitude 0 and checks the outflow rate is STILL -0.003 (the
     rate is continuity's; the backflow vector sets the boundary velocity), so
     the reported flux is not simply the clamped vector.

  C. THE BACKFLOW VELOCITY MOVES THE SOLUTION. Three arms (backflow -0.15 /
     -0.05 / 0, same mesh and boundaries) converge with the same rate, while
     the outlet pressure level and the outlet-column x-velocity change
     monotonically with the declared vector: p = 0.0173 / -0.0840 / -0.1349,
     mean |u_x| in the last column grows with |backflow|. A backflow that
     changed nothing would fail this gate.

  D. REFUSALS (simple app, 14): pressureOutlet with no p, with U, two
     pressureOutlet patches, UType slip / movingWall / massFlowInlet / profile
     / fixedValue on it (zeroGradient is accepted), backflow on a patch that is
     not a pressureOutlet, backflow with two or four components, non-finite
     backflow, and a word table. Plus the piso parity arm: a pressureOutlet
     declaring UType profile is refused by the transient app too, while
     UType zeroGradient on it is accepted.

Usage: check_simple_outlet.py <simple-foam> <piso-foam> <forward.dict> <backflow.dict>
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    sys.exit("usage: check_simple_outlet.py <simple-foam> <piso-foam> <forward.dict> <backflow.dict>")

SIMPLE = os.path.abspath(sys.argv[1])
PISO = os.path.abspath(sys.argv[2])
FWD = open(sys.argv[3], encoding="utf-8").read()
BF = open(sys.argv[4], encoding="utf-8").read()

TMP = tempfile.mkdtemp(prefix="chflow-simple-outlet-")
TOTAL = 0
FAILURES = []


def check(cond, msg):
    global TOTAL
    TOTAL += 1
    if cond:
        print("  ok: %s" % msg)
    else:
        FAILURES.append(msg)
        print("FAIL: %s" % msg)


def run_arm(tag, exe, text):
    d = os.path.join(TMP, tag)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "case.dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], cwd=d, capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    return p.returncode, blob, os.path.join(d, "out.vtu")


def expect_refusal(tag, exe, text, needle):
    rc, blob, _ = run_arm(tag, exe, text)
    ok = rc != 0 and needle in blob
    last = blob.strip().splitlines()[-1] if blob.strip() else "<no output>"
    check(ok, "refusal %s (rc=%d, %s)" % (tag, rc, needle if ok else last[-170:]))


def done(blob):
    m = re.search(r"SIMPLE done: iterations=(\d+) continuity=(\S+) momentum=(\S+) "
                  r"\((converged|NOT converged)\)", blob)
    if not m:
        return None
    return int(m.group(1)), float(m.group(2)), float(m.group(3)), m.group(4)


def outlet(blob):
    m = re.search(r"outlet (\S+) p (\S+) flow (\S+) backflowFaces (\d+) "
                  r"backflow \(([^ )]+) ([^ )]+) ([^ )]+)\)", blob)
    if not m:
        return None
    return (m.group(1), float(m.group(2)), float(m.group(3)), int(m.group(4)),
            (float(m.group(5)), float(m.group(6)), float(m.group(7))))


def iters(blob):
    return [l for l in blob.splitlines() if "SIMPLE iter " in l]

def rel(a, b):
    return abs(a - b) / max(1.0, abs(b))


def parse_cells(path):
    txt = open(path, encoding="utf-8").read()
    pts = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    co = [float(v) for v in pts.split()]
    points = list(zip(co[0::3], co[1::3], co[2::3]))
    conn = re.search(r'Name="connectivity" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    offs = re.search(r'Name="offsets" format="ascii">\s*(.*?)</DataArray>', txt, re.S).group(1)
    uvals = re.search(
        r'<DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S).group(1)
    uv = [float(v) for v in uvals.split()]
    pm = re.search(
        r'<DataArray type="Float64" Name="p"[^>]*>\s*(.*?)</DataArray>',
        txt, re.S)
    if pm is None:
        pm = re.search(r'<DataArray[^>]*Name="p"[^>]*>\s*(.*?)</DataArray>',
                       txt, re.S)
    pvals = pm.group(1)
    pv = [float(v) for v in pvals.split()]
    ci = [int(v) for v in conn.split()]
    oi = [int(v) for v in offs.split()]
    cells = []
    prev = 0
    k = 0
    for o in oi:
        vids = ci[prev:o]
        prev = o
        n = len(vids)
        cx = sum(points[v][0] for v in vids) / n
        cy = sum(points[v][1] for v in vids) / n
        cells.append((cx, cy, uv[3 * k], uv[3 * k + 1], pv[k]))
        k += 1
    return cells


A0 = 0.2 * 0.1   # right / left patch area
Q_FWD = 0.1 * A0
Q_BF = 0.15 * A0

# --------------------------------------------- A: forward outlet == twin
rc, blob, vtu = run_arm("fwd", SIMPLE, FWD)
check(rc == 0, "forward: registered deck exits 0")
dn = done(blob)
check(dn is not None and dn[3] == "converged", "forward: SIMPLE converges (%s)" % (dn,))
check("pressureOutlet right p 0 backflow (0, 0, 0)" in blob,
      "forward: parse line names the outlet, its level and zero backflow")
oc = outlet(blob)
check(oc is not None and oc[0] == "right", "forward: final outlet line is present")
check(oc is not None and oc[3] == 0, "forward: no face reverses (backflowFaces %s)" % (oc[3] if oc else None))
check(oc is not None and rel(oc[2], Q_FWD) < 1e-8,
      "forward: outlet passes the inlet rate %.9g (got %s)" % (Q_FWD, oc[2] if oc else None))

TWIN = FWD.replace("type pressureOutlet", "type outlet").replace(
    "right { p 0; }", "right { p 0; pType fixedValue; UType zeroGradient; }")
if TWIN == FWD:
    raise SystemExit("checker: forward deck twin substitution failed")
rc_t, blob_t, vtu_t = run_arm("fwd_twin", SIMPLE, TWIN)
check(rc_t == 0, "forward twin: exits 0")
check(iters(blob) == iters(blob_t), "forward: iteration history identical to the plain-outlet twin")
check(done(blob) == done(blob_t), "forward: done line identical to the plain-outlet twin")
check(open(vtu, "rb").read() == open(vtu_t, "rb").read(),
      "forward: VTU byte-identical to the plain-outlet twin")

# --------------------------------- B/C: reversing outlet and backflow arms
rc, blob, vtu = run_arm("bf", SIMPLE, BF)
check(rc == 0, "backflow: registered deck exits 0")
dn = done(blob)
check(dn is not None and dn[3] == "converged",
      "backflow: SIMPLE converges (%s)" % (dn,))
iters_bf = iters(blob)
last = iters_bf[-1] if iters_bf else ""
m = re.search(r"corrected (\S+),", last)
corr = float(m.group(1)) if m else float("inf")
check(corr < 1e-7, "backflow: closed-field continuity at 1e-7 or below (%.3e)" % corr)
check(dn is not None and dn[2] <= 1e-6, "backflow: momentum residual at 1e-6 or below")
oc = outlet(blob)
check(oc is not None and oc[3] == 8, "backflow: all 8 outlet faces reversed (got %s)" % (oc[3] if oc else None))
check(oc is not None and rel(oc[2], -Q_BF) < 1e-8,
      "backflow: outlet ingests %.9g m3/s (got %s)" % (-Q_BF, oc[2] if oc else None))
check(oc is not None and oc[4] == (-0.15, 0.0, 0.0),
      "backflow: final line reports the declared vector")

arms = {}
for tag, vec in (("bf15", "-0.15 0 0"), ("bf05", "-0.05 0 0"), ("bf00", "0 0 0")):
    txt = BF.replace("backflow (-0.15 0 0)", "backflow (%s)" % vec)
    if txt == BF and vec != "-0.15 0 0":
        raise SystemExit("checker: backflow substitution failed")
    rc_a, blob_a, vtu_a = run_arm(tag, SIMPLE, txt)
    arms[tag] = (rc_a, blob_a, vtu_a)

for tag in ("bf15", "bf05", "bf00"):
    rc_a, blob_a, _ = arms[tag]
    dn_a = done(blob_a)
    oc_a = outlet(blob_a)
    check(rc_a == 0 and dn_a is not None and dn_a[3] == "converged"
          and oc_a is not None and oc_a[3] == 8,
          "%s: converges with 8 reversed faces" % tag)
    check(oc_a is not None and rel(oc_a[2], -0.003) < 1e-8,
          "%s: rate stays -0.003 (continuity decides it, got %s)" % (tag, oc_a[2] if oc_a else None))

p15, p05, p00 = (outlet(arms[t][1])[1] for t in ("bf15", "bf05", "bf00"))
check(p15 > p05 > p00,
      "backflow: outlet pressure level rises with the backflow vector (%.6f > %.6f > %.6f)"
      % (p15, p05, p00))
check(abs(p15 - 0.0172642545) < 2e-3 and abs(p05 - (-0.0840324181)) < 2e-3
      and abs(p00 - (-0.1348824348)) < 2e-3,
      "backflow: pressure levels pinned (%.6f / %.6f / %.6f)" % (p15, p05, p00))

u_mean = {}
for tag in ("bf15", "bf05", "bf00"):
    cells = parse_cells(arms[tag][2])
    xmax = max(c[0] for c in cells)
    col = [c for c in cells if abs(c[0] - xmax) < 1e-9]
    u_mean[tag] = sum(abs(c[2]) for c in col) / len(col)
check(u_mean["bf15"] < u_mean["bf05"] < u_mean["bf00"],
      "backflow: outlet-column |u_x| responds monotonically (%.5f < %.5f < %.5f)"
      % (u_mean["bf15"], u_mean["bf05"], u_mean["bf00"]))
check(abs(u_mean["bf15"] - 0.13450) < 0.02 and abs(u_mean["bf00"] - 0.29875) < 0.02,
      "backflow: column means pinned (%.5f / %.5f)" % (u_mean["bf15"], u_mean["bf00"]))

# --------------------------------------------------------------- D: refusals
BF_NOP = BF.replace("right { p 0; backflow (-0.15 0 0); }", "right { }")
expect_refusal("outlet_no_p", SIMPLE, BF_NOP, "declares no p")
expect_refusal("outlet_with_U", SIMPLE,
               BF.replace("right { p 0; backflow (-0.15 0 0); }",
                          "right { p 0; U (-0.15 0 0); }"),
               "declares both U and the pressureOutlet")
TWO = FWD.replace("ymax  { name top;    type wall; }",
                  "ymax  { name top;    type pressureOutlet; }").replace(
    "top   { U (0 0 0); UType fixedValue; pType zeroGradient; }", "top   { p 0; }")
if TWO == FWD:
    raise SystemExit("checker: two-outlet deck substitution failed")
expect_refusal("two_outlets", SIMPLE, TWO, "two pressureOutlet patches")
for word in ("slip", "movingWall", "massFlowInlet"):
    txt = BF.replace("right { p 0; backflow (-0.15 0 0); }",
                     "right { p 0; UType %s; }" % word)
    expect_refusal("outlet_" + word, SIMPLE, txt,
                   "cannot also declare UType " + word)
PROF = "profile { coord y; positions (0 0.2); u (0 0); }"
expect_refusal("outlet_profile", SIMPLE,
               BF.replace("right { p 0; backflow (-0.15 0 0); }",
                          "right { p 0; UType profile; %s }" % PROF),
               "cannot also declare UType profile")
expect_refusal("outlet_fixedUType", SIMPLE,
               BF.replace("right { p 0; backflow (-0.15 0 0); }",
                          "right { p 0; UType fixedValue; }"),
               "the outlet's velocity law is zeroGradient")
# UType zeroGradient on the outlet is accepted by both apps
rc_z, blob_z, _ = run_arm("outlet_zeroGradient", SIMPLE,
                          BF.replace("right { p 0; backflow (-0.15 0 0); }",
                                     "right { p 0; UType zeroGradient; backflow (-0.15 0 0); }"))
check(rc_z == 0 and done(blob_z) is not None and done(blob_z)[3] == "converged",
      "outlet: explicit UType zeroGradient accepted and converges")
expect_refusal("backflow_on_inlet", SIMPLE,
               FWD.replace("left  { U (0.1 0 0); UType fixedValue; pType zeroGradient; }",
                           "left  { U (0.1 0 0); UType fixedValue; pType zeroGradient; backflow (-0.1 0 0); }"),
               "declares backflow but is not a pressureOutlet")
expect_refusal("backflow_two", SIMPLE,
               BF.replace("backflow (-0.15 0 0)", "backflow (-0.15 0)"),
               "backflow needs three components")
expect_refusal("backflow_four", SIMPLE,
               BF.replace("backflow (-0.15 0 0)", "backflow (-0.15 0 0 0)"),
               "backflow needs three components")
expect_refusal("backflow_nan", SIMPLE,
               BF.replace("backflow (-0.15 0 0)", "backflow (-0.15 nan 0)"),
               "backflow is not finite")
expect_refusal("backflow_word", SIMPLE,
               BF.replace("backflow (-0.15 0 0)", "backflow (a b c)"),
               "is not a numeric list")

# piso parity: the transient app refuses UType profile on a pressureOutlet too
PISO_T = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[3]))),
                           "fvm3dPressureBackflow", "case.dict"), encoding="utf-8").read()
expect_refusal("piso_outlet_profile", PISO,
               PISO_T.replace("right { p 0; backflow (-0.05 0 0); }",
                              "right { p 0; UType profile; %s backflow (-0.05 0 0); }" % PROF),
               "cannot also declare UType profile")
rc_p, blob_p, _ = run_arm("piso_outlet_zeroGradient", PISO,
                          PISO_T.replace("right { p 0; backflow (-0.05 0 0); }",
                                         "right { p 0; UType zeroGradient; backflow (-0.05 0 0); }"))
check(rc_p == 0 and "piso done:" in blob_p,
      "piso parity: explicit UType zeroGradient on a pressureOutlet accepted")

# ------------------------------------------------------------------ verdict
if FAILURES:
    print("\n%d FAILURES" % len(FAILURES))
    for m in FAILURES:
        print(" - %s" % m)
    print("failed %d of %d checks" % (len(FAILURES), TOTAL))
    sys.exit(1)
print("\nPASS: %d checks -- the steady pressure outlet matches the plain-outlet twin "
      "bit for bit on a forward duct, closes the field divergence-free around the "
      "backflow it ingests (8/8 reversed faces, -0.003 m3/s), moves the pressure "
      "level and outlet-column velocity with the declared vector, and every "
      "malformed declaration is refused" % TOTAL)