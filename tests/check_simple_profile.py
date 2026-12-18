#!/usr/bin/env python3
"""5.541 (PROFBC): verifies the general profile inlet boundary (`UType
profile`) of the 3D `patches{}` block against the analytic Poiseuille channel,
a uniform-profile fixedValue twin, piso parity, and loud refusals.

  A. SHAPED INLET HAS NO ENTRANCE LENGTH. The base deck prescribes the fully
     developed parabola u_x(y) = 3 y - 15 y^2 (Umax 0.15, mean 0.1) on 21
     stations along y; the field must match it in the FIRST cell column (the
     uniform-inlet twin misses that column by ~0.03 m/s) and downstream, with
     zero cross velocity and the mean-flux column conserved.

  B. A CONSTANT PROFILE IS THE FIXED-VALUE BOUNDARY. `positions (0 0.2); u
     (0.1 0.1)` with v and w omitted (default 0) must reproduce the fixedValue
     U=(0.1 0 0) VTU byte for byte.

  C. PISO CARRIES THE SAME TABLE. A 20x8 seeded slip channel with a constant
     profile inlet stays at the plug u=(0.1, 0, 0) through four transient
     steps to ~1e-17 continuity.

  D. REFUSALS. Both U and UType profile, profile on a wall, missing block,
     unknown key, missing/bad coord, missing/one/non-ascending positions,
     missing/mismatched u/v lengths, and profile{} on another UType are each
     refused with the sentence that explains why (also on the piso app).

Usage: check_simple_profile.py <chflow-simple-foam> <chflow-piso-foam> <case.dict>
"""

import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    sys.exit("usage: check_simple_profile.py <simple-foam> <piso-foam> <case.dict>")

SIMPLE = os.path.abspath(sys.argv[1])
PISO = os.path.abspath(sys.argv[2])
CASE = os.path.abspath(sys.argv[3])
BASE = open(CASE, encoding="utf-8").read()

TMP = tempfile.mkdtemp(prefix="chflow-simple-profile-")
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


def sub_entry(text, name, entry):
    # every patches{} entry in this checker's decks is one line
    new, n = re.subn(r"(?m)^[ \t]*" + name + r"[ \t]*\{.*\}$", entry, text, count=1)
    if n != 1:
        raise SystemExit("checker: entry '%s' not found" % name)
    return new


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
    check(ok, "refusal %s (rc=%d, %s)" % (tag, rc, needle if ok else last[-160:]))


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
        cells.append((cx, cy, uv[3 * k], uv[3 * k + 1], uv[3 * k + 2]))
        k += 1
    return cells


def done_match(blob):
    return re.search(
        r"SIMPLE done: iterations=(\d+) continuity=(\S+) momentum=(\S+) "
        r"\((converged|NOT converged)\)", blob)


def exact(y):
    return 3.0 * y - 15.0 * y * y


# ------------------------------------------------------- A: parabolic profile
rc, blob, vtu = run_arm("parabolic", SIMPLE, BASE)
check(rc == 0, "profile: parabolic-profile channel exits 0")
dm = done_match(blob)
check(dm is not None and dm.group(4) == "converged",
      "profile: SIMPLE converges (%s)" % (dm.group(0) if dm else "no done line"))
check(re.search(r"profile inlet inlet coord y points 21 faces 20", blob) is not None,
      "profile: declaration logs coord y, 21 points, 20 faces")
prof_cells = parse_cells(vtu) if rc == 0 and os.path.exists(vtu) else []
check(len(prof_cells) == 1200, "profile: VTU carries 1200 cell velocities")
first_prof = 1e9
dev_prof = 1e9
if prof_cells:
    err_all = max(abs(c[2] - exact(c[1])) for c in prof_cells)
    err_first = max(abs(c[2] - exact(c[1])) for c in prof_cells if c[0] < 0.05)
    err_dev = max(abs(c[2] - exact(c[1])) for c in prof_cells if c[0] > 2.5)
    uy_dev = max(abs(c[3]) for c in prof_cells if c[0] > 2.5)
    first_prof, dev_prof = err_first, err_dev
    check(err_all < 0.01, "profile: all cells within 0.01 m/s of parabola (max %.3e)"
          % err_all)
    check(err_first < 0.01, "profile: first column within 0.01 m/s (max %.3e)"
          % err_first)
    check(err_dev < 4e-3, "profile: developed profile error %.3e < 4e-3" % err_dev)
    check(uy_dev < 1e-3, "profile: developed cross velocity %.3e < 1e-3" % uy_dev)
    xs = sorted(set(round(c[0], 6) for c in prof_cells if c[0] > 2.5))
    worst = 0.0
    for x in xs:
        fl = sum(c[2] * 0.01 * 0.1 for c in prof_cells if abs(c[0] - x) < 1e-6)
        worst = max(worst, abs(fl / 0.002 - 1.0))
    check(worst < 0.03, "profile: developed column flux within 3%% (worst %.3e)"
          % worst)
    pr = re.search(r"p range:\s*(\S+)\s*\.\.\s*(\S+)", blob)
    check(pr is not None and float(pr.group(2)) > 0.5,
          "profile: driving pressure drop is present")

# ------------------------------------------- B: uniform inlet fixedValue twin
uniform_txt = sub_entry(BASE, "inlet",
                        "    inlet  { U (0.1 0 0); UType fixedValue; pType zeroGradient; }")
rc_f, blob_f, vtu_f = run_arm("fixed", SIMPLE, uniform_txt)
check(rc_f == 0 and done_match(blob_f) is not None
      and done_match(blob_f).group(4) == "converged",
      "fixed twin: uniform fixedValue inlet converges")
fixed_cells = parse_cells(vtu_f) if rc_f == 0 and os.path.exists(vtu_f) else []
check(len(fixed_cells) == 1200, "fixed twin: VTU carries 1200 cell velocities")
if fixed_cells and prof_cells:
    first_fix = max(abs(c[2] - exact(c[1])) for c in fixed_cells if c[0] < 0.05)
    dev_fix = max(abs(c[2] - exact(c[1])) for c in fixed_cells if c[0] > 2.5)
    check(first_fix > 0.02,
          "fixed twin: uniform inlet misses the first column by %.3e (> 0.02)"
          % first_fix)
    check(first_prof < 0.25 * first_fix,
          "profile: first column is %.1fx closer to the parabola than uniform"
          % (first_fix / max(first_prof, 1e-30)))
    check(dev_fix < 5e-3 and dev_prof < 5e-3,
          "profile: both inlets agree with the developed parabola (%.3e / %.3e)"
          % (dev_fix, dev_prof))

# ----------------------------------------- C: constant profile == fixedValue
const_txt = sub_entry(
    BASE, "inlet",
    "    inlet  { UType profile; profile { coord y; positions (0 0.2); u (0.1 0.1); } pType zeroGradient; }")
rc_u, blob_u, vtu_u = run_arm("constprofile", SIMPLE, const_txt)
check(rc_u == 0 and done_match(blob_u) is not None
      and done_match(blob_u).group(4) == "converged",
      "const profile: channel converges")
check(re.search(r"profile inlet inlet coord y points 2 faces 20", blob_u) is not None,
      "const profile: v/w omitted decode as zero (coord y, 2 points, 20 faces)")
if rc_u == 0 and rc_f == 0 and os.path.exists(vtu_u) and os.path.exists(vtu_f):
    same = open(vtu_u, "rb").read() == open(vtu_f, "rb").read()
else:
    same = False
check(same, "const profile: VTU is byte-identical to the fixedValue U=(0.1 0 0) twin")

# ---------------------------------------------------------------- D: piso arm
PISO_TMPL = """block
{
    min   (0 0 0);
    max   (1 0.2 0.1);
    cells (20 8 1);
    xmin  { name inlet;   type inlet;    }
    xmax  { name outlet;  type outlet;   }
    ymin  { name bottom;  type wall;     }
    ymax  { name top;     type wall;     }
    zmin  { name front;   type symmetry; }
    zmax  { name back;    type symmetry; }
}
nu 0.01;
patches
{
    inlet  { UType profile; profile { coord y; positions (0 0.2); u (0.1 0.1); } pType zeroGradient; }
    outlet { UType zeroGradient; p 0; pType fixedValue; }
    bottom { UType slip; pType zeroGradient; }
    top    { UType slip; pType zeroGradient; }
}
initial { U (0.1 0 0); }
schemes { ddt Euler; div upwind; laplacian corrected; grad corrected; }
piso { dt 0.01; endTime 0.04; correctors 2; continuityTol 1e-8; reportEvery 1; }
output { vtk out.vtu; }
"""
rc_p, blob_p, vtu_p = run_arm("piso", PISO, PISO_TMPL)
check(rc_p == 0, "piso: profile inlet transient exits 0")
check(re.search(r"profile inlet inlet coord y points 2 faces 8", blob_p) is not None,
      "piso: profile declaration logs 2 points, 8 faces")
pd = re.search(r"piso done: steps (\d+) endTime (\S+) maxCorrectors (\d+) "
               r"worstContinuity (\S+)", blob_p)
check(pd is not None and int(pd.group(1)) == 4 and float(pd.group(4)) < 1e-12,
      "piso: four steps close continuity to <1e-12 (%s)"
      % (pd.group(4) if pd else "none"))
prof = [(float(a), float(b)) for a, b in
        re.findall(r"profile y (\S+) u (\S+)", blob_p)]
check(len(prof) == 8 and max(abs(u - 0.1) for _, u in prof) < 1e-6,
      "piso: profile stays the plug")
piso_cells = parse_cells(vtu_p) if rc_p == 0 and os.path.exists(vtu_p) else []
if piso_cells:
    check(max(abs(c[2] - 0.1) for c in piso_cells) < 1e-6
          and max(abs(c[3]) for c in piso_cells) < 1e-8,
          "piso: VTU field is the uniform plug")

# ---------------------------------------------------------------- E: refusals
PROF = "profile { coord y; positions (0 0.2); u (0.1 0.1); }"
expect_refusal("profile_with_U", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { U (0.1 0 0); UType profile; " + PROF + " pType zeroGradient; }"),
               "declares both U and UType profile")
expect_refusal("profile_on_wall", SIMPLE,
               sub_entry(BASE, "top",
                         "    top    { UType profile; " + PROF + " pType zeroGradient; }"),
               "which is a wall face: a profile prescribes an open-patch velocity")
expect_refusal("profile_missing", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; pType zeroGradient; }"),
               "declares UType profile but no profile{} block")
expect_refusal("profile_unknown_key", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0.2); u (0.1 0.1); foo 1; } pType zeroGradient; }"),
               "unknown key 'foo'")
expect_refusal("profile_no_coord", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { positions (0 0.2); u (0.1 0.1); } pType zeroGradient; }"),
               "declares no coord (x, y or z)")
expect_refusal("profile_bad_coord", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord w; positions (0 0.2); u (0.1 0.1); } pType zeroGradient; }"),
               "coord must be x, y or z, got 'w'")
expect_refusal("profile_no_positions", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; u (0.1 0.1); } pType zeroGradient; }"),
               "declares no positions")
expect_refusal("profile_one_position", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0); u (0.1); } pType zeroGradient; }"),
               "positions needs at least two entries")
expect_refusal("profile_nonascending", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0.2 0.1); u (0 0 0); } pType zeroGradient; }"),
               "positions must be strictly ascending")
expect_refusal("profile_duplicate", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0 0.2); u (0 0 0); } pType zeroGradient; }"),
               "positions must be strictly ascending")
expect_refusal("profile_no_u", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0.2); } pType zeroGradient; }"),
               "declares no u values")
expect_refusal("profile_u_mismatch", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0.2); u (0.1 0.1 0.1); } pType zeroGradient; }"),
               "carries 3 values for 2 positions")
expect_refusal("profile_v_mismatch", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { UType profile; profile { coord y; positions (0 0.2); u (0.1 0.1); v (0); } pType zeroGradient; }"),
               "key 'v' carries 1 values for 2 positions")
expect_refusal("profile_stray", SIMPLE,
               sub_entry(BASE, "inlet",
                         "    inlet  { U (0.1 0 0); UType fixedValue; " + PROF + " }"),
               "declares profile but UType is 'fixedValue'")
expect_refusal("piso_profile_with_U", PISO,
               sub_entry(PISO_TMPL, "inlet",
                         "    inlet  { U (0.1 0 0); UType profile; " + PROF + " pType zeroGradient; }"),
               "declares both U and UType profile")
expect_refusal("piso_profile_on_wall", PISO,
               sub_entry(PISO_TMPL, "top",
                         "    top    { UType profile; " + PROF + " pType zeroGradient; }"),
               "which is a wall face: a profile prescribes an open-patch velocity")

# ------------------------------------------------------------------ verdict
if FAILURES:
    print("\n%d FAILURES" % len(FAILURES))
    for m in FAILURES:
        print(" - %s" % m)
    print("failed %d of %d checks" % (len(FAILURES), TOTAL))
    sys.exit(1)
print("\nPASS: %d checks -- profile inlet removes the entrance error, matches the "
      "analytic parabola, equals the fixedValue twin byte for byte when constant, "
      "carries piso, and every malformed table is refused" % TOTAL)
