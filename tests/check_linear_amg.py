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
     counts rather than pretending success.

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


def simple_case(arm, cells, maxline, linear_tol, outer_tol=None):
    t = base_text.replace("max   (4 0.2 0.1);", maxline)
    t = t.replace("cells (100 20 1);", cells)
    extra = "    linearTol %s;\n" % linear_tol
    if arm:
        extra += "    linearSolver %s;\n" % arm
    t = t.replace("simple\n{", "simple\n{\n" + extra)
    if outer_tol:
        t = t.replace("pcorrTol      1e-4;", "pcorrTol      %s;" % outer_tol)
        t = t.replace("momentumTol   1e-4;", "momentumTol   %s;" % outer_tol)
    return t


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

print()
if fails:
    print("FAILED %d anchors: %s" % (len(fails), ", ".join(fails)))
    sys.exit(1)
print("all linearAmg anchors passed")