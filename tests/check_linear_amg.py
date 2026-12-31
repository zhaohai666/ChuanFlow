#!/usr/bin/env python3
"""5.418 (W4): independent verification of the opt-in aggregation AMG.

The pressure Poisson equation of the 3D FVM kernel can be preconditioned by a
self-contained aggregation AMG (unsmoothed prolongation, Galerkin coarse
operators, symmetric-Gauss-Seidel V-cycle) instead of the native inverse
diagonal. The switch is the declared word `linearSolver amg|diagonal` in the
simple{} / piso{} block; undeclared cases must stay bit-for-bit on the old
path. This checker never imports solver internals; it reads the case text,
runs the apps and grades the printed evidence and the written fields:

  A  default == main: the shipped Poiseuille channel's stdout hashes to the
     value recorded from main (1ee717b) before any AMG code existed;
  B  declared `diagonal` == undeclared: same case, same linearTol, the only
     difference is the per-pass report lines -- strip them and the stdout and
     the VTK bytes must be identical;
  C  PISO single projection, 15360 cells: both arms solve the SAME system to
     the same tol; the fields agree to 1e-8 relative and the AMG arm needs
     significantly fewer iterations (both numbers printed);
  D  SIMPLE steady channel, 15360 cells: both arms converge, the closed-flux
     continuity (the conservation statement) is at roundoff, the AMG arm's
     total linear iterations are <= half the diagonal arm's, and the fields
     agree to 1e-6 (the outer fixed-point tolerance, not the linear one, sets
     that floor -- the strict 1e-8 anchor is C);
  E  setup reuse: one hierarchy serves the non-orthogonal passes (setups 1,
     passes 3) and the run reports its total setups/reuses honestly;
  F  unknown words (`foo`, wrong-case `Amg`) are refused at parse time by
     both apps, loudly, before any assembly;
  G  fallback honesty: with linearMaxIter 1 the AMG arm cannot converge and
     the log prints `amg: iterations N (diagonal M) fallback` with both real
     counts rather than pretending success;
  H  5.469 (FL2) the setup-reuse ceiling. 5.418 registered a reuse rate of
     ZERO for an upwind run: the assembled pressure CSR moves bit for bit every
     sweep, so `matches` never fires and each sweep pays a fresh setup.
     `simple{ amgReuseTol t; }` / `piso{ ... }` says how far the entries may move
     (relative, infinity norm) while the SPARSITY stays identical: the cached
     hierarchy then re-derives its Galerkin values, smoother diagonals and
     coarsest factor from the CURRENT matrix. H1 pins that the ceiling is what
     admits a refresh -- t=1e-12 reproduces the no-reuse run byte for byte
     (stdout after its one report line, and the VTK file) with refreshes 0, while
     t=0.05 collapses D's 88 setups to 1. H2 runs the ceiling to convergence on
     D's mesh: the same outer fixed point, the conservation statement intact,
     the field within the linear tolerance of the fresh-setup arm, and the outlet
     profile against the analytic plane-Poiseuille parabola recomputed here in
     Python. H3 checks that a wider ceiling accepts the same sweeps (no hidden
     cap) -- and refuses a ceiling outside (0,1) or one declared without `amg`.
  I  5.469 (FL2) cross-step reuse: a transient run whose app-owned cache spans
     steps must set up ONCE and refresh per step, while the reported worst
     continuity of the run stays the same as the arm that re-set up every step.
  J  5.469 (FL2) the ceiling's refusals: outside (0,1), declared on the diagonal
     arm, or declared with no linearSolver at all -- all die at parse time.

usage: check_linear_amg.py <chflow-simple-foam> <chflow-piso-foam> <poiseuille case.dict>
"""
import hashlib
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

simple_exe, piso_exe, poiseuille_case = sys.argv[1], sys.argv[2], sys.argv[3]
simple_exe = os.path.abspath(simple_exe)
piso_exe = os.path.abspath(piso_exe)
poiseuille_case = os.path.abspath(poiseuille_case)
base_text = open(poiseuille_case).read()

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(exe, case, cwd):
    proc = subprocess.run([exe, case], capture_output=True, text=True, cwd=cwd)
    return proc.returncode, proc.stdout, proc.stderr


def write_case(root, name, text):
    d = os.path.join(root, name)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "case.dict")
    with open(path, "w") as f:
        f.write(text)
    return d, path


def vtk_fields(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r'<DataArray[^>]*Name="([^"]+)"[^>]*>(.*?)</DataArray>',
                         txt, re.S):
        out[m.group(1)] = [float(v) for v in m.group(2).split()]
    return out


def rel_diff(a, b):
    num = max(abs(x - y) for x, y in zip(a, b))
    den = max(max(abs(y) for y in b), 1e-300)
    return num / den


def pass_iters(out, word):
    return [int(m) for m in re.findall(
        word + r": pass \d+/\d+ comp 0 iterations (\d+)", out)]


def simple_case(arm, cells, maxline, linear_tol, outer_tol=None, reuse=None,
                sweeps=None):
    t = base_text.replace("max   (4 0.2 0.1);", maxline)
    t = t.replace("cells (100 20 1);", cells)
    if sweeps:
        t = t.replace("maxIterations 300;", "maxIterations %d;" % sweeps)
    extra = "    linearTol %s;\n" % linear_tol
    if arm:
        extra += "    linearSolver %s;\n" % arm
    if reuse:
        extra += "    amgReuseTol %s;\n" % reuse
    t = t.replace("simple\n{", "simple\n{\n" + extra)
    if outer_tol:
        t = t.replace("pcorrTol      1e-4;", "pcorrTol      %s;" % outer_tol)
        t = t.replace("momentumTol   1e-4;", "momentumTol   %s;" % outer_tol)
    return t


def coordinates_of(path):
    """The mesh point list of a VTU file, as (x, y, z) tuples. The kernel writes
    the <Points> array without a Name attribute, so the block is the anchor."""
    txt = open(path).read()
    m = re.search(r"<Points>\s*<DataArray[^>]*>(.*?)</DataArray>\s*</Points>", txt, re.S)
    v = [float(x) for x in m.group(1).split()]
    return [(v[i], v[i + 1], v[i + 2]) for i in range(0, len(v), 3)]


def cell_centroids(path):
    """Cell centres from the file's own connectivity/offsets, so the profile is
    located by geometry rather than by an assumed cell ordering."""
    f = vtk_fields(path)
    pts, con, off = coordinates_of(path), f["connectivity"], f["offsets"]
    out, start = [], 0
    for k in range(len(off)):
        end = int(off[k])
        nodes = [pts[int(con[i])] for i in range(start, end)]
        out.append(tuple(sum(n[c] for n in nodes) / len(nodes) for c in range(3)))
        start = end
    return out


PISO_TPL = """block
{
    min   (0 0 0);
    max   (4 0.4 0.4);
    cells (60 16 16);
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
    inlet  { U (0.1 0 0); UType fixedValue;  pType zeroGradient; }
    outlet { UType zeroGradient; p 0;        pType fixedValue;   }
    bottom { U (0 0 0);   UType fixedValue;  pType zeroGradient; }
    top    { U (0 0 0);   UType fixedValue;  pType zeroGradient; }
}
schemes { ddt Euler; div upwind; laplacian corrected; grad corrected; }
piso
{
    dt 0.01;
    endTime 0.01;
    correctors 2;
    continuityTol 1e-10;
    linearTol 1e-10;
    linearMaxIter %d;
    nonOrthCorrectors 2;
    linearSolver %s;
    reportEvery 1;
}
output { vtk out_piso.vtu; }
"""

root = tempfile.mkdtemp(prefix="cf_amg_")

# ---- A: default path is bit-identical to main -------------------------------
# sha256 of the shipped channel's stdout, recorded from the main binary at
# 1ee717b BEFORE the AMG hook existed. The default path must not move a byte.
GOLDEN = "0514a1df90771b62165e947381a110802099a65ca42ff38b812cfd0b620abbcf"
dA, cA = write_case(root, "A_default", base_text)
rc, out, err = run(simple_exe, cA, dA)
check("A: shipped channel runs", rc == 0, "rc=%d" % rc)
got = hashlib.sha256(out.encode()).hexdigest()
check("A: default stdout == main (sha256)", got == GOLDEN, got[:16])

# ---- B: declared diagonal == undeclared, byte for byte ----------------------
dB0, cB0 = write_case(root, "B_plain", simple_case(None, "cells (100 20 1);",
                                                   "max   (4 0.2 0.1);", "1e-9"))
dB1, cB1 = write_case(root, "B_diag", simple_case("diagonal", "cells (100 20 1);",
                                                  "max   (4 0.2 0.1);", "1e-9"))
rc0, out0, _ = run(simple_exe, cB0, dB0)
rc1, out1, _ = run(simple_exe, cB1, dB1)
check("B: both arms run", rc0 == 0 and rc1 == 0)
stripped = "".join(l for l in out1.splitlines(keepends=True)
                   if not l.startswith("[chflow] diagonal: "))
check("B: stdout identical once the report lines are stripped", stripped == out0)
v0 = os.path.join(dB0, "out_poiseuille.vtu")
v1 = os.path.join(dB1, "out_poiseuille.vtu")
check("B: VTK bytes identical", open(v0, "rb").read() == open(v1, "rb").read())
check("B: diagonal arm actually reported", "diagonal: pass 1/" in out1)

# ---- C: PISO single projection, same system, same solution ------------------
dC_amg, cC_amg = write_case(root, "C_amg", PISO_TPL % (2000, "amg"))
dC_dia, cC_dia = write_case(root, "C_diag", PISO_TPL % (2000, "diagonal"))
rcA, outA, _ = run(piso_exe, cC_amg, dC_amg)
rcD, outD, _ = run(piso_exe, cC_dia, dC_dia)
check("C: both arms run", rcA == 0 and rcD == 0)
fa = vtk_fields(os.path.join(dC_amg, "out_piso.vtu"))
fd = vtk_fields(os.path.join(dC_dia, "out_piso.vtu"))
dp = rel_diff(fa["p"], fd["p"])
du = rel_diff(fa["U"], fd["U"])
check("C: pressure fields agree to 1e-8", dp <= 1e-8, "rel %.3e" % dp)
check("C: velocity fields agree to 1e-8", du <= 1e-8, "rel %.3e" % du)
ia, idia = pass_iters(outA, "amg"), pass_iters(outD, "diagonal")
check("C: iteration reports present", ia and idia)
sa, sd = sum(ia), sum(idia)
print("     C iterations: amg %d, diagonal %d" % (sa, sd))
check("C: AMG iterations <= half of diagonal", sa <= 0.5 * sd and sd > 0,
      "%d vs %d" % (sa, sd))
check("C: one setup serves the three passes",
      re.search(r"amg: comp 0 setups 1 levels \d+ coarsest \d+ passes 3", outA)
      is not None)

# ---- D: SIMPLE steady channel, 15360 cells ----------------------------------
BIG_MAX = "max   (4 0.4 0.4);"
BIG_CELLS = "cells (60 16 16);"
dD_amg, cD_amg = write_case(root, "D_amg",
                            simple_case("amg", BIG_CELLS, BIG_MAX, "1e-10", "1e-5"))
dD_dia, cD_dia = write_case(root, "D_diag",
                            simple_case("diagonal", BIG_CELLS, BIG_MAX, "1e-10", "1e-5"))
rcA, outA, _ = run(simple_exe, cD_amg, dD_amg)
rcD, outD, _ = run(simple_exe, cD_dia, dD_dia)
check("D: both arms run", rcA == 0 and rcD == 0)


def done_line(out):
    m = re.search(r"SIMPLE done: iterations=(\d+) continuity=(\S+) momentum=(\S+)"
                  r" \((\w+)\)", out)
    return m


mA, mD = done_line(outA), done_line(outD)
check("D: both arms converged", mA and mD and mA.group(4) == "converged"
      and mD.group(4) == "converged")
# conservation: the closed-flux continuity of the last sweep is the divergence
# of the flux the pressure actually closed -- it must sit at roundoff.
corrA = re.findall(r"corrected (\S+),", outA)[-1]
corrD = re.findall(r"corrected (\S+),", outD)[-1]
check("D: closed-flux continuity at roundoff (amg)", float(corrA) <= 1e-8, corrA)
check("D: closed-flux continuity at roundoff (diagonal)", float(corrD) <= 1e-8, corrD)
ia, idia = pass_iters(outA, "amg"), pass_iters(outD, "diagonal")
sa, sd = sum(ia), sum(idia)
print("     D iterations: amg %d (max %d), diagonal %d (max %d)"
      % (sa, max(ia), sd, max(idia)))
check("D: AMG total iterations <= half of diagonal", sa <= 0.5 * sd and sd > 0,
      "%d vs %d" % (sa, sd))
check("D: AMG max iterations < diagonal max", max(ia) < max(idia))
fa = vtk_fields(os.path.join(dD_amg, "out_poiseuille.vtu"))
fd = vtk_fields(os.path.join(dD_dia, "out_poiseuille.vtu"))
dp = rel_diff(fa["p"], fd["p"])
du = rel_diff(fa["U"], fd["U"])
check("D: pressure fields agree to 1e-6", dp <= 1e-6, "rel %.3e" % dp)
check("D: velocity fields agree to 1e-6", du <= 1e-6, "rel %.3e" % du)

# ---- E: setup reuse evidence ------------------------------------------------
check("E: per-solve setups 1 / passes 3 present",
      re.search(r"amg: comp 0 setups 1 levels \d+ coarsest \d+ passes 3", outA)
      is not None)
mt = re.search(r"amg: setups total (\d+) reuses (\d+)", outA)
check("E: run-level setup/reuse totals reported", mt is not None)
if mt:
    print("     E setups total %s reuses %s" % (mt.group(1), mt.group(2)))
    check("E: at least one setup happened", int(mt.group(1)) >= 1)

# ---- F: unknown words refused at parse time ---------------------------------
for app, exe, block in (("simple", simple_exe, "simple"), ("piso", piso_exe, "piso")):
    for bad in ("foo", "Amg"):
        if block == "simple":
            text = simple_case(bad, "cells (100 20 1);", "max   (4 0.2 0.1);", "1e-9")
        else:
            text = PISO_TPL % (2000, bad)
        dF, cF = write_case(root, "F_%s_%s" % (app, bad), text)
        rc, out, err = run(exe, cF, dF)
        check("F: %s refuses linearSolver %s" % (app, bad),
              rc != 0 and "linearSolver" in err and bad in err,
              "rc=%d" % rc)

# ---- G: fallback honesty ----------------------------------------------------
dG, cG = write_case(root, "G_fallback", PISO_TPL % (1, "amg"))
rc, out, err = run(piso_exe, cG, dG)
fb = re.findall(r"amg: iterations (\d+) \(diagonal (\d+)\) fallback", out)
check("G: fallback line printed with both real counts", len(fb) > 0,
      "%d fallback solves" % len(fb))
if fb:
    check("G: fallback counts are the capped ones", fb[0] == ("1", "1"), str(fb[0]))

# ---- H: the setup-reuse ceiling (5.469 / FL2) -------------------------------
# 5.418's registered boundary was that reuse never fires for an upwind run
# ("setups total 88 reuses 0"): the assembled pressure CSR moves bit for bit
# every sweep. The ceiling is the answer, and the anchors below are all
# DETERMINISTIC counters and fields. The wall clock is deliberately NOT one of
# them: this machine is shared, and a timing assertion inside a checker is how
# a suite starts failing for reasons that have nothing to do with the code. The
# speedup measurement lives in the README entry, labelled as a same-machine
# ledger, and is reproduced by no anchor here.
RE = re.compile(r"amg: refreshes (\d+) tol (\S+) setupWall (\S+) solveWall (\S+) cgSolves (\d+)")
SET = re.compile(r"amg: setups total (\d+) reuses (\d+)")


def refreshes_of(out):
    m = RE.search(out)
    return m


def setups_of(out):
    m = SET.search(out)
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def strip_refresh(out):
    return "".join(l for l in out.splitlines(keepends=True) if "amg: refreshes" not in l)


# H1 gating: with a ceiling of 1e-12 the drift test must never pass (the upwind
# diagonal moves by O(1e-2) relative between sweeps), so this arm is the 5.418
# path with one extra report line -- stdout and VTK otherwise byte-identical.
# A cheap sweep count is enough: the anchor is about WHICH branch is taken.
dH0, cH0 = write_case(root, "H0_amg_short",
                      simple_case("amg", BIG_CELLS, BIG_MAX, "1e-10", "1e-5", None, 8))
dH1, cH1 = write_case(root, "H1_amg_1e-12",
                      simple_case("amg", BIG_CELLS, BIG_MAX, "1e-10", "1e-5", "1e-12", 8))
dH2, cH2 = write_case(root, "H2_amg_reuse",
                      simple_case("amg", BIG_CELLS, BIG_MAX, "1e-10", "1e-5", "0.05"))
dH3, cH3 = write_case(root, "H3_amg_wide",
                      simple_case("amg", BIG_CELLS, BIG_MAX, "1e-10", "1e-5", "0.9", 8))
rc0, outH0, _ = run(simple_exe, cH0, dH0)
rc1, outH1, _ = run(simple_exe, cH1, dH1)
rc2, outH2, _ = run(simple_exe, cH2, dH2)
rc3, outH3, _ = run(simple_exe, cH3, dH3)
check("H1: short arms ran to their pinned sweep cap", rc0 == rc1 == rc3 == 1
      and all(re.search(r"SIMPLE done: iterations=8 [^\n]*NOT converged", o)
              for o in (outH0, outH1, outH3)),
      "rc %d/%d/%d (8 sweeps is short of the 88 this case needs, so the app "
      "rightly reports NOT converged and exits non-zero)" % (rc0, rc1, rc3))
s0, s1, s3 = setups_of(outH0), setups_of(outH1), setups_of(outH3)
m1, m3 = refreshes_of(outH1), refreshes_of(outH3)
print("     H1 setups: no-key %s, tol 1e-12 %s (refreshes %s), tol 0.9 %s (refreshes %s)"
      % (s0, s1, m1 and m1.group(1), s3, m3 and m3.group(1)))
check("H1: the 5.418 arm re-set up every sweep", s0 and s0[0] == 8 and s0[1] == 0, str(s0))
check("H1: a 1e-12 ceiling refreshes nothing", m1 and int(m1.group(1)) == 0,
      m1.group(1) if m1 else "no report line")
check("H1: and re-set up exactly as often as the arm without the key", s1 == s0, "%s vs %s" % (s1, s0))
check("H1: stdout byte-identical once its report line is stripped",
      strip_refresh(outH1) == outH0)
vH0 = os.path.join(dH0, "out_poiseuille.vtu")
vH1 = os.path.join(dH1, "out_poiseuille.vtu")
check("H1: VTK byte-identical", open(vH0, "rb").read() == open(vH1, "rb").read())
# and the ceiling is not decoration: the same mesh, 0.9, one setup for eight
# sweeps -- i.e. seven of them refreshed rather than rebuilt
check("H1: a 0.9 ceiling collapses eight setups into one", s3 and s3[0] == 1, str(s3))
check("H1: and refreshes the other seven", m3 and int(m3.group(1)) == 7,
      m3.group(1) if m3 else "no report line")
check("H1: the wide ceiling still solves the moved operator (its field is not the 1e-12 field)",
      open(os.path.join(dH3, "out_poiseuille.vtu"), "rb").read() != open(vH1, "rb").read())

# H2 convergence: the ceiling run on D's mesh reaches D's outer fixed point.
check("H2: reuse arm converged", rc2 == 0)
mH2 = done_line(outH2)
check("H2: same outer stop line as the no-reuse arm",
      mH2 and mA and mH2.group(0) == mA.group(0),
      "%s vs %s" % (mH2 and mH2.group(1), mA and mA.group(1)))
s2 = setups_of(outH2)
m2 = refreshes_of(outH2)
print("     H2 setups/reuses %s, refreshes %s, setupWall %s, solveWall %s, cgSolves %s"
      % (s2, m2 and m2.group(1), m2 and m2.group(3), m2 and m2.group(4), m2 and m2.group(5)))
check("H2: D's 88 setups become one", s2 and s2[0] == 1, str(s2))
check("H2: every later matrix was refreshed, not rebuilt",
      m2 and int(m2.group(1)) >= int(mt.group(1)) - 2,
      "%s refreshes vs %s setups" % (m2 and m2.group(1), mt.group(1)))
corrH2 = re.findall(r"corrected (\S+),", outH2)[-1]
check("H2: closed-flux continuity still at roundoff", float(corrH2) <= 1e-8, corrH2)
iH2 = sum(pass_iters(outH2, "amg"))
print("     H2 iterations: reuse %d vs no-reuse %d vs diagonal %d" % (iH2, sa, sd))
check("H2: reuse costs no convergence (within 2% of the fresh-setup arm)",
      abs(iH2 - sa) <= 0.02 * sa, "%d vs %d" % (iH2, sa))
fH2 = vtk_fields(os.path.join(dH2, "out_poiseuille.vtu"))
dp2 = rel_diff(fH2["p"], fa["p"])
du2 = rel_diff(fH2["U"], fa["U"])
print("     H2 vs fresh-setup arm: p rel %.3e, U rel %.3e" % (dp2, du2))
check("H2: field agrees with the fresh-setup arm within the linear tolerance",
      dp2 <= 1e-8 and du2 <= 1e-8, "p %.2e U %.2e (linearTol 1e-10)" % (dp2, du2))
check("H2: and with the diagonal arm to the outer floor",
      rel_diff(fH2["p"], fd["p"]) <= 1e-6 and rel_diff(fH2["U"], fd["U"]) <= 1e-6)

# H3 the analytic law, recomputed here rather than read back from the kernel: a
# plane Poiseuille channel of height H driven by a uniform inlet velocity UM has
# the fully developed profile u(y) = 1.5 UM (1 - ((y-H/2)/(H/2))^2), so the
# outlet column of a converged run sits on that parabola to within the
# discretisation error. This is the reference the reuse arm is graded against --
# a preconditioner that closed the wrong system would drift off it.
HCH, UMI = 0.4, 0.1
exact = lambda y: 1.5 * UMI * (1.0 - ((y - HCH / 2.0) / (HCH / 2.0)) ** 2)


def outlet_shape(path):
    """(parabola error over u_max, centreline/mean ratio, outlet flux over the
    imposed inlet flux, z-spread, y of the maximum, rows, z-cells) for the last
    cell column of a written field -- all recomputed here from the file."""
    fields = vtk_fields(path)
    ctr = cell_centroids(path)
    ux = [fields["U"][3 * k] for k in range(len(ctr))]
    xmax = max(c[0] for c in ctr)
    band = [k for k, c in enumerate(ctr) if abs(c[0] - xmax) < 1e-9]
    byy, zsp = {}, 0.0
    for k in band:
        byy.setdefault(round(ctr[k][1], 9), []).append(ux[k])
    prof = sorted((y, sum(v) / len(v)) for y, v in byy.items())
    for v in byy.values():
        zsp = max(zsp, max(v) - min(v))
    err = max(abs(u - exact(y)) for y, u in prof) / (1.5 * UMI)
    ymid, umax = max(prof, key=lambda t: t[1])
    q = sum(u for _, u in prof) * (HCH / len(prof)) / (UMI * HCH)
    return err, umax / UMI, q, zsp, ymid, len(prof), len(band) // len(prof), prof


vtuD2 = os.path.join(dH2, "out_poiseuille.vtu")
# The same law applied to the two registered arms on the same mesh: the arm-to-arm
# part is the tight statement (it must follow the field agreement anchored in
# H2), the absolute band is the "right equation, right profile" part -- 16 cells
# across the gap cannot resolve a boundary layer to 0.1%, and the checker says so
# rather than pretending it can.
eA, rA, qA, zA, yA, ny, nz, _ = outlet_shape(os.path.join(dD_amg, "out_poiseuille.vtu"))
eD, rD, qD, zD, yD, _, _, _ = outlet_shape(os.path.join(dD_dia, "out_poiseuille.vtu"))
eH, rH, qH, zH, yH, _, _, profH = outlet_shape(vtuD2)
print("     H3 outlet column (%d y-rows x %d z-cells): err / ratio / flux" % (ny, nz))
print("       fresh-setup AMG  %.6f  %.6f  %.6f  z-spread %.2e" % (eA, rA, qA, zA))
print("       diagonal arm     %.6f  %.6f  %.6f  z-spread %.2e" % (eD, rD, qD, zD))
print("       reuse arm        %.6f  %.6f  %.6f  z-spread %.2e" % (eH, rH, qH, zH))
# 4.6e-6 is the OUTERMOST error still in the field (the run stops at momentum
# 9.6e-6, not at the linear tolerance), and it is the same number in every arm:
# the anchor here is that the ceiling arm adds none of its own.
check("H3: the outlet column is two-dimensional to the outer tolerance",
      max(zA, zD, zH) <= 1e-4 and abs(zH - zA) <= 1e-9,
      "spread amg %.2e diagonal %.2e reuse %.2e" % (zA, zD, zH))
check("H3: the ceiling arm reproduces the registered arms' shape to 1e-6",
      abs(eH - eA) <= 1e-6 and abs(qH - qA) <= 1e-6 and abs(rH - rA) <= 1e-6,
      "err %.2e flux %.2e ratio %.2e" % (abs(eH - eA), abs(qH - qA), abs(rH - rA)))
check("H3: profile shape is the analytic Poiseuille family (mesh-limited band)",
      eH <= 0.05 and 1.42 <= rH <= 1.58 and 0.97 <= qH <= 1.03,
      "err %.4f ratio %.4f flux %.4f" % (eH, rH, qH))
check("H3: the maximum sits on the centreline", abs(yH - HCH / 2.0) <= HCH / (2 * ny),
      "y %.4f of %.4f" % (yH, HCH / 2.0))
# monotone from each wall toward the centreline, with the near-wall row well
# below it (a plug or a kinked profile would pass the flux test and fail here)
left = [u for y, u in profH if y < HCH / 2.0]
right = [u for y, u in profH if y > HCH / 2.0]
check("H3: the profile rises from each wall to the centreline and falls again",
      all(a <= b for a, b in zip(left, left[1:]))
      and all(a >= b for a, b in zip(right, right[1:]))
      and left[0] < 0.6 * rH * UMI and abs(left[-1] - right[0]) <= 1e-7,
      "wall %.6f centre %.6f, half-profiles mirror to %.2e"
      % (left[0], rH * UMI, abs(left[-1] - right[0])))

# ---- I: cross-step reuse (PISO, 5.469 / FL2) --------------------------------
PI3 = (PISO_TPL % (2000, "amg")).replace("    endTime 0.01;", "    endTime 0.03;")
dI0, cI0 = write_case(root, "I0_piso_3steps", PI3)
dI1, cI1 = write_case(root, "I1_piso_reuse",
                      PI3.replace("    linearSolver amg;",
                                  "    linearSolver amg;\n    amgReuseTol 0.05;"))
rcI0, outI0, _ = run(piso_exe, cI0, dI0)
rcI1, outI1, _ = run(piso_exe, cI1, dI1)
check("I: both PISO arms run", rcI0 == 0 and rcI1 == 0)
si0, si1 = setups_of(outI0), setups_of(outI1)
mI1 = refreshes_of(outI1)
print("     I setups: no-key %s, tol 0.05 %s (refreshes %s)"
      % (si0, si1, mI1 and mI1.group(1)))
check("I: without a ceiling every step pays a setup", si0 and si0[0] == 3 and si0[1] == 0, str(si0))
check("I: with one, a single hierarchy serves all three steps", si1 and si1[0] == 1, str(si1))
check("I: and the two later steps refreshed", mI1 and int(mI1.group(1)) == 2,
      mI1.group(1) if mI1 else "no report line")
d0 = re.search(r"piso done: ([^\n]*)", outI0).group(1)
d1 = re.search(r"piso done: ([^\n]*)", outI1).group(1)
check("I: the run reports the same worst continuity", d0 == d1, "%s vs %s" % (d0, d1))
fi0 = vtk_fields(os.path.join(dI0, "out_piso.vtu"))
fi1 = vtk_fields(os.path.join(dI1, "out_piso.vtu"))
check("I: and the same field to the linear tolerance",
      rel_diff(fi1["p"], fi0["p"]) <= 1e-8 and rel_diff(fi1["U"], fi0["U"]) <= 1e-8,
      "p %.2e U %.2e" % (rel_diff(fi1["p"], fi0["p"]), rel_diff(fi1["U"], fi0["U"])))

# ---- J: the ceiling's refusals (both apps, parse time) ----------------------
for bad, why in (("1", "the interval is open at 1"),
                 ("1.5", "above 1 accepts any matrix"),
                 ("-0.5", "negative")):
    tJ = simple_case("amg", "cells (100 20 1);", "max   (4 0.2 0.1);", "1e-9", None, bad, 2)
    dJ, cJ = write_case(root, "J_simple_%s" % bad.replace("-", "m"), tJ)
    rc, out, err = run(simple_exe, cJ, dJ)
    check("J: simple refuses amgReuseTol %s (%s)" % (bad, why),
          rc != 0 and "amgReuseTol" in err, "rc=%d" % rc)
# 0 is not a fourth mode: it IS the 5.418 rule, so declaring it must be accepted
# and must produce the no-key arm's bytes, report line included (i.e. none).
dJ0, cJ0 = write_case(root, "J_zero", simple_case("amg", "cells (100 20 1);",
                                                  "max   (4 0.2 0.1);", "1e-9", None, "0", 2))
dJ1, cJ1 = write_case(root, "J_none", simple_case("amg", "cells (100 20 1);",
                                                  "max   (4 0.2 0.1);", "1e-9", None, None, 2))
rcZ, outZ, _ = run(simple_exe, cJ0, dJ0)
rcN, outN, _ = run(simple_exe, cJ1, dJ1)
check("J: amgReuseTol 0 is accepted and prints no report line",
      rcZ == rcN and "amg: refreshes" not in outZ, "rc=%d" % rcZ)
check("J: and is byte-identical to the arm without the key", outZ == outN)
for app, exe, mk in (("simple", simple_exe,
                      lambda arm, reuse: simple_case(arm, "cells (100 20 1);",
                                                     "max   (4 0.2 0.1);", "1e-9", None, reuse, 2)),
                     ("piso", piso_exe,
                      lambda arm, reuse: ((PISO_TPL % (2000, arm)).replace(
                          "    linearSolver %s;" % arm,
                          "    linearSolver %s;\n    amgReuseTol %s;" % (arm, reuse))))):
    for arm, reuse, why in (("diagonal", "0.05", "declared on the diagonal arm"),
                            ("", "0.05", "declared with no linearSolver")):
        if arm == "":
            # no linearSolver key at all: strip the line rather than add a second
            text = (PISO_TPL % (2000, "amg")).replace("    linearSolver amg;",
                                                      "    amgReuseTol 0.05;") if app == "piso" \
                else simple_case(None, "cells (100 20 1);", "max   (4 0.2 0.1);", "1e-9",
                                 None, "0.05", 2).replace("    linearSolver amg;\n", "")
        else:
            text = mk(arm, reuse)
        dJ, cJ = write_case(root, "J2_%s_%s" % (app, arm or "none"), text)
        rc, out, err = run(exe, cJ, dJ)
        check("J: %s refuses amgReuseTol while %s" % (app, why),
              rc != 0 and "amgReuseTol" in err and "linearSolver" in err, "rc=%d" % rc)

print()
if fails:
    print("FAILED %d anchors: %s" % (len(fails), ", ".join(fails)))
    sys.exit(1)
print("all linearAmg anchors passed")