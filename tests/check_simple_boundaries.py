#!/usr/bin/env python3
"""5.540 (BCFAM): verifies the opt-in 3D boundary families carried by the
`patches{}` block -- slip wall, moving wall and mass-flow inlet -- against
analytic channel solutions, a byte-identical fixedValue twin, and loud
refusals.  Pure stdlib; drives chflow-simple-foam and chflow-piso-foam.

  A. MASS-FLOW INLET. The base deck declares massFlow 1.7 kg/s at rho 850
     through the 0.2 x 0.1 m section: volumetric 0.002 m3/s, uniform speed
     0.1 m/s.  The developed profile is the Poiseuille parabola
     u(y) = 1.5 U (1 - ((y - H/2)/(H/2))^2), the developed column flux closes
     on 0.002 m3/s within the discrete tolerance, and the VTU is byte-for-byte
     the fixedValue inlet U = (0.1 0 0) twin (rho only converts mass to volume).

  B. SLIP WALL. Slip top/bottom walls carry no shear: with a uniform inlet the
     steady field is the exact plug u = (0.1, 0, 0), pressure flat at zero (the
     no-slip base is parabolic).  The zero normal velocity is carried on the
     flux, so the momentum diagonals stay isotropic (a per-component Dirichlet
     would be refused by the solver's rAU assumption).

  C. MOVING WALL. A top wall sliding at (0.1 0 0) over a no-slip floor drives
     the Couette field u_x = 0.1 y / H with |u_y| ~ 0 and flat pressure; a
     normal wall velocity is refused (an impermeable wall cannot push fluid).

  D. PISO CARRIES THE SAME LAW. A 20x8 transient plug with massFlowInlet and
     slip walls seeded at u = 0.1 stays exactly the plug through four steps
     (continuity to ~1e-17), and the variable-density / pressureOutlet
     combinations that cannot price a volumetric mass-flow inlet are refused.

  E. REFUSALS. Every malformed declaration (both U and UType, wrong patch
     kind, missing/normal/non-finite wallVelocity, missing/zero/negative
     massFlow, bad rho, family keys on another UType, mass flow on a wall)
     exits non-zero with the sentence that explains why.

Usage: check_simple_boundaries.py <chflow-simple-foam> <chflow-piso-foam> <case.dict>
"""

import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    sys.exit("usage: check_simple_boundaries.py <simple-foam> <piso-foam> <case.dict>")

SIMPLE = os.path.abspath(sys.argv[1])
PISO = os.path.abspath(sys.argv[2])
CASE = os.path.abspath(sys.argv[3])
BASE = open(CASE, encoding="utf-8").read()

TMP = tempfile.mkdtemp(prefix="chflow-simple-boundaries-")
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


def block_span(text, name):
    m = re.search(r"(?m)^" + name + r"\s*\{", text)
    if not m:
        raise SystemExit("checker: block '%s' not found" % name)
    i = m.end()
    depth = 1
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    if depth:
        raise SystemExit("checker: unbalanced block '%s'" % name)
    return m.start(), i


def with_patches(text, body):
    s, e = block_span(text, "patches")
    return text[:s] + "patches\n{\n" + body.rstrip() + "\n}\n" + text[e:].lstrip("\n")


def with_initial(text, vec):
    m = re.search(r"(?m)^output\s*\{", text)
    if not m:
        raise SystemExit("checker: output block not found")
    return text[:m.start()] + "initial { U (%s); }\n\n" % vec + text[m.start():]


def sub_patch(text, name, entry):
    new, n = re.subn(r"(?m)^[ \t]*" + name + r"\s*\{[^}]*\}", entry, text, count=1)
    if n != 1:
        raise SystemExit("checker: patch entry '%s' not found" % name)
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


def p_range(blob):
    m = re.search(r"p range:\s*(\S+)\s*\.\.\s*(\S+)", blob)
    if not m:
        return None
    return float(m.group(1)), float(m.group(2))


# ------------------------------------------------------------------ A: base
# massFlowInlet 1.7 kg/s at rho 850 => volumetric 0.002 m3/s, U = 0.1 m/s
# through the 0.2 x 0.1 m section; developed flow is the Poiseuille parabola.
rc, blob, vtu = run_arm("base", SIMPLE, BASE)
check(rc == 0, "base: massFlowInlet channel exits 0")
dm = done_match(blob)
check(dm is not None and dm.group(4) == "converged",
      "base: SIMPLE converges (%s)" % (dm.group(0) if dm else "no done line"))
mf = re.search(
    r"massFlowInlet\s+inlet\s+massFlow\s+(\S+)\s+rho\s+(\S+)\s+volumetric\s+(\S+)\s+area\s+(\S+)",
    blob)
check(mf is not None, "base: massFlowInlet declaration is logged")
if mf:
    check(abs(float(mf.group(1)) - 1.7) < 1e-6 and abs(float(mf.group(2)) - 850.0) < 1e-3,
          "base: massFlow 1.7 kg/s at rho 850")
    check(abs(float(mf.group(3)) - 0.002) < 1e-9,
          "base: volumetric rate is massFlow/rho = 0.002 m3/s")
    check(abs(float(mf.group(4)) - 0.02) < 1e-9,
          "base: patch area is 0.2 x 0.1 = 0.02 m2")

base_cells = []
if rc == 0 and os.path.exists(vtu):
    base_cells = parse_cells(vtu)
check(len(base_cells) == 1200, "base: VTU carries 1200 cell velocities")
U0, H, dy, Wz, q = 0.1, 0.2, 0.01, 0.1, 0.002
base_dev = [c for c in base_cells if c[0] > 2.5]
check(len(base_dev) == 200, "base: 200 developed cells (x > 2.5 m)")
if base_dev:
    def exact(y):
        return 1.5 * U0 * (1.0 - ((y - 0.1) / 0.1) ** 2)

    prof = max(abs(c[2] - exact(c[1])) for c in base_dev)
    vmax = max(abs(c[3]) for c in base_dev)
    umax = max(c[2] for c in base_dev)
    check(prof < 5e-3, "base: developed profile vs Poiseuille %.3e < 5e-3" % prof)
    check(vmax < 1e-3, "base: developed cross velocity %.3e < 1e-3" % vmax)
    check(abs(umax / 0.15 - 1.0) < 0.03,
          "base: centreline %.5f within 3%% of 1.5*U=0.15" % umax)
    xs = sorted(set(round(c[0], 6) for c in base_cells if c[0] > 2.5))
    worst = 0.0
    for x in xs:
        fl = sum(c[2] * dy * Wz for c in base_cells if abs(c[0] - x) < 1e-6)
        worst = max(worst, abs(fl / q - 1.0))
    check(worst < 0.03,
          "base: developed column flux within 3%% of 0.002 m3/s (worst %.3e)" % worst)
    p_rng = p_range(blob)
    check(p_rng is not None and p_rng[0] > 0.0 and p_rng[1] > 0.1,
          "base: positive driving pressure drop")

# ---------------------------------------------------------- A2: fixedValue twin
twin = sub_patch(BASE, "inlet",
                 "inlet  { U (0.1 0 0); UType fixedValue; pType zeroGradient; }")
rc_t, blob_t, vtu_t = run_arm("twin", SIMPLE, twin)
check(rc_t == 0 and done_match(blob_t) is not None
      and done_match(blob_t).group(4) == "converged",
      "twin: fixedValue inlet channel converges")
if rc == 0 and rc_t == 0 and os.path.exists(vtu) and os.path.exists(vtu_t):
    same = open(vtu, "rb").read() == open(vtu_t, "rb").read()
else:
    same = False
check(same, "twin: massFlowInlet (rho 850) VTU is byte-identical to fixedValue U=(0.1 0 0)")

# ---------------------------------------------------------------- B: slip wall
slip_body = """
    inlet  { U (0.1 0 0); UType fixedValue; pType zeroGradient; }
    outlet { UType zeroGradient; p 0; pType fixedValue; }
    bottom { UType slip; pType zeroGradient; }
    top    { UType slip; pType zeroGradient; }
"""
slip_text = with_initial(with_patches(BASE, slip_body), "0.1 0 0")
rc_s, blob_s, vtu_s = run_arm("slip", SIMPLE, slip_text)
check(rc_s == 0 and done_match(blob_s) is not None
      and done_match(blob_s).group(4) == "converged",
      "slip: seeded uniform channel converges")
if done_match(blob_s) is not None:
    check(int(done_match(blob_s).group(1)) <= 3,
          "slip: seeded plug is already the fixed point (%s iterations)"
          % done_match(blob_s).group(1))
slip_cells = parse_cells(vtu_s) if rc_s == 0 and os.path.exists(vtu_s) else []
check(len(slip_cells) == 1200, "slip: VTU carries 1200 cell velocities")
if slip_cells:
    dev_s = max(abs(c[2] - 0.1) for c in slip_cells)
    uy_s = max(abs(c[3]) for c in slip_cells)
    uz_s = max(abs(c[4]) for c in slip_cells)
    span_s = max(c[2] for c in slip_cells) - min(c[2] for c in slip_cells)
    check(dev_s < 1e-4, "slip: exact plug ux - 0.1 = %.3e < 1e-4" % dev_s)
    check(uy_s < 1e-7 and uz_s < 1e-7,
          "slip: zero normal/spanwise velocity (max %.3e, %.3e)" % (uy_s, uz_s))
    check(span_s < 1e-4, "slip: no wall shear, span %.3e < 1e-4" % span_s)
    pr = p_range(blob_s)
    check(pr is not None and max(abs(pr[0]), abs(pr[1])) < 1e-4,
          "slip: flat pressure (|p| < 1e-4)")
    if base_dev:
        base_span = max(c[2] for c in base_cells) - min(c[2] for c in base_cells)
        check(base_span > 0.1 and span_s < 1e-3 * base_span,
              "slip: plug is flat against the no-slip parabolic base (span %.3f)" % base_span)

# ------------------------------------------------------------- C: moving wall
couette_body = """
    inlet  { UType zeroGradient; pType zeroGradient; }
    outlet { UType zeroGradient; p 0; pType fixedValue; }
    bottom { U (0 0 0); UType fixedValue; pType zeroGradient; }
    top    { UType movingWall; wallVelocity (0.1 0 0); pType zeroGradient; }
"""
rc_c, blob_c, vtu_c = run_arm("couette", SIMPLE, with_patches(BASE, couette_body))
check(rc_c == 0 and done_match(blob_c) is not None
      and done_match(blob_c).group(4) == "converged",
      "couette: movingWall channel converges")
check(re.search(r"movingWall\s+top\s+wallVelocity\s+\(\s*0\.1,\s*0,\s*0\)", blob_c) is not None,
      "couette: movingWall declaration (0.1, 0, 0) is logged")
cou_cells = parse_cells(vtu_c) if rc_c == 0 and os.path.exists(vtu_c) else []
check(len(cou_cells) == 1200, "couette: VTU carries 1200 cell velocities")
if cou_cells:
    lin = max(abs(c[2] - 0.1 * c[1] / H) for c in cou_cells)
    uy_c = max(abs(c[3]) for c in cou_cells)
    span_c = max(c[2] for c in cou_cells) - min(c[2] for c in cou_cells)
    check(lin < 1e-4, "couette: ux = 0.1 y/H linear error %.3e < 1e-4" % lin)
    check(uy_c < 1e-6, "couette: zero cross velocity %.3e < 1e-6" % uy_c)
    check(span_c > 0.09, "couette: wall-driven shear is present (span %.4f)" % span_c)
    pr = p_range(blob_c)
    check(pr is not None and max(abs(pr[0]), abs(pr[1])) < 1e-3,
          "couette: zero-pressure-gradient shear flow (|p| < 1e-3)")

# ---------------------------------------------------------------- D: piso arms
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
    inlet  { UType massFlowInlet; massFlow 0.002; pType zeroGradient; }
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
check(rc_p == 0, "piso: massFlowInlet + slip transient exits 0")
check(re.search(r"massFlowInlet\s+inlet\s+massFlow\s+0\.002\s+rho\s+1\s+"
                r"volumetric\s+0\.002\s+area\s+0\.02", blob_p) is not None,
      "piso: massFlowInlet default rho 1 volumetric 0.002 over area 0.02")
pd = re.search(r"piso done: steps (\d+) endTime (\S+) maxCorrectors (\d+) "
               r"worstContinuity (\S+)", blob_p)
check(pd is not None and int(pd.group(1)) == 4 and abs(float(pd.group(2)) - 0.04) < 1e-12,
      "piso: four steps to endTime 0.04")
check(pd is not None and float(pd.group(4)) < 1e-12,
      "piso: worst continuity < 1e-12 (%s)" % (pd.group(4) if pd else "none"))
prof = [(float(a), float(b)) for a, b in
        re.findall(r"profile y (\S+) u (\S+)", blob_p)]
check(len(prof) == 8, "piso: 8 profile rows printed")
if prof:
    worst_prof = max(abs(u - 0.1) for _, u in prof)
    check(worst_prof < 1e-6, "piso: profile stays the plug (max dev %.3e)" % worst_prof)
piso_cells = parse_cells(vtu_p) if rc_p == 0 and os.path.exists(vtu_p) else []
if piso_cells:
    check(max(abs(c[2] - 0.1) for c in piso_cells) < 1e-6
          and max(abs(c[3]) for c in piso_cells) < 1e-8,
          "piso: VTU field is the uniform plug")

# ------------------------------------------------------------------ E: refusals
# simpleFoam refusals (parse-time, cheap: the mesh is built in memory)
expect_refusal("slip_with_U", SIMPLE,
               sub_patch(BASE, "bottom",
                         "bottom { U (0 0 0); UType slip; pType zeroGradient; }"),
               "declares both U and UType slip")
expect_refusal("slip_not_wall", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType slip; pType zeroGradient; }"),
               "which is not a wall patch")
expect_refusal("slip_with_wall_velocity", SIMPLE,
               sub_patch(BASE, "bottom",
                         "bottom { UType slip; wallVelocity (0.1 0 0); pType zeroGradient; }"),
               "an inviscid slip wall does not move")
expect_refusal("moving_no_velocity", SIMPLE,
               sub_patch(BASE, "top", "top { UType movingWall; pType zeroGradient; }"),
               "declares no wallVelocity")
expect_refusal("moving_with_U", SIMPLE,
               sub_patch(BASE, "top",
                         "top { U (0 0 0); UType movingWall; wallVelocity (0.1 0 0); }"),
               "declares both U and UType movingWall")
expect_refusal("moving_not_wall", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType movingWall; wallVelocity (0.1 0 0); }"),
               "which is not a wall patch")
expect_refusal("moving_two_components", SIMPLE,
               sub_patch(BASE, "top",
                         "top { UType movingWall; wallVelocity (0.1 0); }"),
               "wallVelocity needs three components")
expect_refusal("moving_normal_component", SIMPLE,
               sub_patch(BASE, "top",
                         "top { UType movingWall; wallVelocity (0 0.05 0); }"),
               "wallVelocity has a normal component")
expect_refusal("moving_bad_uType", SIMPLE,
               sub_patch(BASE, "top",
                         "top { U (0 0 0); UType fixedValue; wallVelocity (0.1 0 0); }"),
               "declares wallVelocity but UType is 'fixedValue'")
expect_refusal("massflow_with_U", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { U (0.1 0 0); UType massFlowInlet; massFlow 1.7; }"),
               "declares both U and UType massFlowInlet")
expect_refusal("massflow_missing", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType massFlowInlet; pType zeroGradient; }"),
               "declares UType massFlowInlet but no massFlow")
expect_refusal("massflow_zero", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType massFlowInlet; massFlow 0; pType zeroGradient; }"),
               "massFlow must be finite and positive")
expect_refusal("massflow_negative", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType massFlowInlet; massFlow -1.7; pType zeroGradient; }"),
               "massFlow must be finite and positive")
expect_refusal("massflow_rho_zero", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { UType massFlowInlet; massFlow 1.7; rho 0; pType zeroGradient; }"),
               "rho must be finite and positive")
expect_refusal("massflow_on_wall", SIMPLE,
               sub_patch(BASE, "bottom",
                         "bottom { UType massFlowInlet; massFlow 1.7; pType zeroGradient; }"),
               "is a wall face; a mass-flow inlet needs an open patch")
expect_refusal("massflow_bad_uType", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { U (0.1 0 0); UType fixedValue; massFlow 1.7; }"),
               "declares massFlow but UType is 'fixedValue'")
expect_refusal("rho_bad_uType", SIMPLE,
               sub_patch(BASE, "inlet",
                         "inlet { U (0.1 0 0); UType fixedValue; rho 850; }"),
               "declares rho but UType is 'fixedValue'")

# pisoFoam refusals: a pressureOutlet already prescribes its velocity law, and
# the variable-density momentum closes on mass flux (not a volumetric rate)
piso_out = PISO_TMPL.replace("xmax  { name outlet;  type outlet;   }",
                             "xmax  { name outlet;  type pressureOutlet; }")
piso_out = piso_out.replace(
    "outlet { UType zeroGradient; p 0; pType fixedValue; }",
    "outlet { UType massFlowInlet; massFlow 0.002; p 0; pType fixedValue; }")
expect_refusal("piso_outlet_massflow", PISO, piso_out,
               "cannot also declare UType massFlowInlet")
piso_var = PISO_TMPL.replace(
    "piso { dt 0.01;",
    "piso { variableDensity yes; dt 0.01;")
expect_refusal("piso_vardensity_massflow", PISO, piso_var,
               "variableDensity does not carry the massFlowInlet patch")
expect_refusal("piso_slip_not_wall", PISO,
               sub_patch(PISO_TMPL, "inlet", "inlet { UType slip; pType zeroGradient; }"),
               "which is not a wall patch")

# ------------------------------------------------------------------ verdict
if FAILURES:
    print("\n%d FAILURES" % len(FAILURES))
    for m in FAILURES:
        print(" - %s" % m)
    print("failed %d of %d checks" % (len(FAILURES), TOTAL))
    sys.exit(1)
print("\nPASS: %d checks -- mass-flow inlet equals the fixedValue twin and the "
      "Poiseuille profile/flux, slip gives the exact shear-free plug, movingWall "
      "gives the exact Couette line, piso carries the same law through four "
      "steps, and every malformed declaration is refused" % TOTAL)
