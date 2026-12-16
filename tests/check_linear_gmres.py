#!/usr/bin/env python3
"""5.490 (NATGM): independent verification of the native GMRES(m) + ILU(0)
linear solver stack in cf_common, selected through the existing opt-in
`linearSolver` vocabulary (simple{} / piso{} block):

  A  default == main: the shipped Poiseuille channel's stdout hashes to the
     value recorded from main before the GMRES code existed (the default path
     must not move a byte);
  B  declared `diagonal` == undeclared: same case, the only difference is the
     per-pass report lines -- strip them and stdout and VTK bytes are
     identical;
  C  tiny PISO projection (108 cells, restart >= n so the diagonal arm is full
     GMRES): `gmres`, `gmresIlu` and `diagonal` all solve the SAME system;
     the fields agree to 1e-8 relative;
  D  PISO single projection, 15360 cells: `gmresIlu` vs `diagonal` fields
     agree to 1e-8 relative and the GMRES+ILU arm's total reported iterations
     are <= half the diagonal arm's (the GMRES+ILU total includes its
     momentum iterations while the diagonal arm reports only the pressure
     solve, so the bound is conservative); the solve reports `ILU(0)` and
     `restart 120`;
  E  SIMPLE steady channel (shipped 2000-cell mesh, linearTol 1e-9):
     `gmresIlu` and `diagonal` converge in the same number of sweeps with the
     same closed-flux continuity, the fields agree to 1e-6, the GMRES+ILU
     total reported iterations are <= half the diagonal arm's, and the
     summary line proves one ILU(0) factorisation per component per solve
     (4 summaries per sweep: 3 momentum components + pressure);
  F  the GMRES words also cover the non-symmetric momentum equation: comp 1
     and comp 2 report lines appear in the SIMPLE output (only the momentum
     equation has three components);
  G  unknown words (`ilu0`, wrong-case `Gmres`, `GMRES`) are refused at
     parse time by both apps;
  H  fallback honesty: with linearMaxIter 1 the ILU arm cannot converge and
     the log prints `gmresIlu: iterations N (diagonal M) fallback` with both
     real counts instead of pretending success.

usage: check_linear_gmres.py <chflow-simple-foam> <chflow-piso-foam> <poiseuille case.dict>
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
    t = base_text.replace("cells (100 20 1);", cells)
    if maxline:
        t = t.replace("max   (4 0.2 0.1);", maxline.replace("\\n", "\n"))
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

root = tempfile.mkdtemp(prefix="cf_gmres_")

# ---- A: default path is bit-identical to main -------------------------------
# sha256 of the shipped channel's stdout, recorded on main at a9e3553 BEFORE
# the GMRES/ILU code existed. The default path must not move a byte.
GOLDEN = "0514a1df90771b62165e947381a110802099a65ca42ff38b812cfd0b620abbcf"
dA, cA = write_case(root, "A_default", base_text)
rc, out, err = run(simple_exe, cA, dA)
check("A: shipped channel runs", rc == 0, "rc=%d" % rc)
got = hashlib.sha256(out.encode()).hexdigest()
check("A: default stdout == main (sha256)", got == GOLDEN, got[:16])

# ---- B: declared diagonal == undeclared, byte for byte ----------------------
dB0, cB0 = write_case(root, "B_plain",
                      simple_case(None, "cells (40 8 1);", None, "1e-7"))
dB1, cB1 = write_case(root, "B_diag",
                      simple_case("diagonal", "cells (40 8 1);", None, "1e-7"))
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

# ---- C: tiny PISO (108 cells): gmres / gmresIlu / diagonal all agree --------
TINY = (PISO_TPL.replace("max   (4 0.4 0.4);", "max   (4 0.2 0.2);")
        .replace("cells (60 16 16);", "cells (12 3 3);"))
tiny = {}
for arm in ("diagonal", "gmres", "gmresIlu"):
    dC, cC = write_case(root, "C_" + arm, TINY % (2000, arm))
    rc, out, err = run(piso_exe, cC, dC)
    check("C: %s arm runs" % arm, rc == 0, "rc=%d" % rc)
    tiny[arm] = (out, vtk_fields(os.path.join(dC, "out_piso.vtu")))
f0 = tiny["diagonal"][1]
for arm in ("gmres", "gmresIlu"):
    f = tiny[arm][1]
    dp = rel_diff(f["p"], f0["p"])
    du = rel_diff(f["U"], f0["U"])
    check("C: %s fields agree with diagonal to 1e-8" % arm,
          dp <= 1e-8 and du <= 1e-8, "dp %.3e du %.3e" % (dp, du))
    check("C: %s per-pass reports present" % arm,
          len(pass_iters(tiny[arm][0], arm)) >= 2)
ilu_tiny = pass_iters(tiny["gmresIlu"][0], "gmresIlu")
print("     C tiny iterations (gmresIlu): %s" % ilu_tiny)
check("C: gmresIlu reports ILU(0) summary",
      re.search(r"gmresIlu: comp 0 passes 3 restart \d+ preconditioner ILU\(0\)",
                tiny["gmresIlu"][0]) is not None)

# ---- D: PISO single projection, 15360 cells ---------------------------------
dD_i, cD_i = write_case(root, "D_ilu", PISO_TPL % (2000, "gmresIlu"))
dD_d, cD_d = write_case(root, "D_diag", PISO_TPL % (2000, "diagonal"))
rcI, outI, _ = run(piso_exe, cD_i, dD_i)
rcD, outD, _ = run(piso_exe, cD_d, dD_d)
check("D: both arms run", rcI == 0 and rcD == 0)
fi = vtk_fields(os.path.join(dD_i, "out_piso.vtu"))
fd = vtk_fields(os.path.join(dD_d, "out_piso.vtu"))
dp = rel_diff(fi["p"], fd["p"])
du = rel_diff(fi["U"], fd["U"])
check("D: pressure fields agree to 1e-8", dp <= 1e-8, "rel %.3e" % dp)
check("D: velocity fields agree to 1e-8", du <= 1e-8, "rel %.3e" % du)
ii, idia = pass_iters(outI, "gmresIlu"), pass_iters(outD, "diagonal")
check("D: iteration reports present", ii and idia)
si, sd = sum(ii), sum(idia)
print("     D iterations: gmresIlu %d (max %d), diagonal %d (max %d)"
      % (si, max(ii), sd, max(idia)))
check("D: gmresIlu iterations <= half of diagonal", si <= 0.5 * sd and sd > 0,
      "%d vs %d" % (si, sd))
check("D: ILU(0) preconditioner report present",
      "gmresIlu: comp 0 passes 3 restart 120 preconditioner ILU(0)" in outI)

# ---- E: SIMPLE steady channel, shipped 2000-cell mesh -----------------------
dE_i, cE_i = write_case(root, "E_ilu",
                        simple_case("gmresIlu", "cells (100 20 1);", None,
                                    "1e-9"))
dE_d, cE_d = write_case(root, "E_diag",
                        simple_case("diagonal", "cells (100 20 1);", None,
                                    "1e-9"))
rcI, outI, _ = run(simple_exe, cE_i, dE_i)
rcD, outD, _ = run(simple_exe, cE_d, dE_d)
check("E: both arms run", rcI == 0 and rcD == 0)


def done_line(out):
    return re.search(r"SIMPLE done: iterations=(\d+) continuity=(\S+) "
                     r"momentum=(\S+) \((\w+)\)", out)


mI, mD = done_line(outI), done_line(outD)
check("E: both arms converged", mI and mD and mI.group(4) == "converged"
      and mD.group(4) == "converged")
if mI and mD:
    check("E: same sweep count in both arms", mI.group(1) == mD.group(1),
          "%s vs %s" % (mI.group(1), mD.group(1)))
    check("E: same momentum stop metric", mI.group(3) == mD.group(3),
          "%s vs %s" % (mI.group(3), mD.group(3)))
corrI = re.findall(r"corrected (\S+),", outI)[-1]
corrD = re.findall(r"corrected (\S+),", outD)[-1]
check("E: closed-flux continuity at roundoff (gmresIlu)",
      float(corrI) <= 1e-8, corrI)
check("E: closed-flux continuity at roundoff (diagonal)",
      float(corrD) <= 1e-8, corrD)
fi = vtk_fields(os.path.join(dE_i, "out_poiseuille.vtu"))
fd = vtk_fields(os.path.join(dE_d, "out_poiseuille.vtu"))
dp = rel_diff(fi["p"], fd["p"])
du = rel_diff(fi["U"], fd["U"])
check("E: pressure fields agree to 1e-6", dp <= 1e-6, "rel %.3e" % dp)
check("E: velocity fields agree to 1e-6", du <= 1e-6, "rel %.3e" % du)
ii, idia = pass_iters(outI, "gmresIlu"), pass_iters(outD, "diagonal")
si, sd = sum(ii), sum(idia)
print("     E iterations: gmresIlu %d (max %d), diagonal %d (max %d)"
      % (si, max(ii), sd, max(idia)))
check("E: gmresIlu total iterations <= half of diagonal",
      si <= 0.5 * sd and sd > 0, "%d vs %d" % (si, sd))
check("E: gmresIlu max iterations <= half of diagonal max",
      max(ii) <= 0.5 * max(idia), "%d vs %d" % (max(ii), max(idia)))
# one ILU(0) factorisation per component per solve: 3 momentum components +
# 1 pressure solve per SIMPLE sweep, each printing its summary line
nsw = int(mI.group(1)) if mI else -1
nsum = len(re.findall(
    r"gmresIlu: comp \d+ passes 3 restart 120 preconditioner ILU\(0\)", outI))
print("     E ILU summaries: %d (sweeps %d)" % (nsum, nsw))
check("E: four ILU(0) summaries per sweep (3 momentum + pressure)",
      nsw > 0 and nsum == 4 * nsw, "%d vs %d" % (nsum, 4 * nsw))
# ---- F: the GMRES words also solve the non-symmetric momentum equation -----
check("F: momentum comp 1/2 reported by gmresIlu",
      re.search(r"gmresIlu: pass 1/3 comp 1 iterations \d+", outI) is not None
      and re.search(r"gmresIlu: pass 1/3 comp 2 iterations \d+", outI)
      is not None)
check("F: diagonal arm leaves the momentum solve silent",
      re.search(r"diagonal: pass \d+/\d+ comp [12] ", outD) is None)

# ---- G: unknown words refused at parse time ---------------------------------
for app, exe, block in (("simple", simple_exe, "simple"),
                        ("piso", piso_exe, "piso")):
    for bad in ("ilu0", "Gmres", "GMRES"):
        if block == "simple":
            text = simple_case(bad, "cells (40 8 1);", None, "1e-7")
        else:
            text = TINY % (2000, bad)
        dG, cG = write_case(root, "G_%s_%s" % (app, bad), text)
        rc, out, err = run(exe, cG, dG)
        check("G: %s refuses linearSolver %s" % (app, bad),
              rc != 0 and "linearSolver" in err and bad in err,
              "rc=%d" % rc)

# ---- H: fallback honesty ----------------------------------------------------
dH, cH = write_case(root, "H_fallback", TINY % (1, "gmresIlu"))
rc, out, err = run(piso_exe, cH, dH)
fb = re.findall(r"gmresIlu: iterations (\d+) \(diagonal (\d+)\) fallback", out)
check("H: fallback line printed with both real counts", len(fb) > 0,
      "%d fallback solves" % len(fb))
if fb:
    check("H: fallback counts are the capped ones", fb[0] == ("1", "1"),
          str(fb[0]))
check("H: capped run reports NOT-converged",
      re.search(r"gmresIlu: pass 1/\d+ comp 0 iterations 1 residual \S+ "
                r"NOT-converged", out) is not None)

print()
if fails:
    print("FAILED %d anchors: %s" % (len(fails), ", ".join(fails)))
    sys.exit(1)
print("all linearGmres anchors passed")
