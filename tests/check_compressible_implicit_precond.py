#!/usr/bin/env python3
"""5.488 (IMPPC): LU-SGS block preconditioner for the 3D implicit compressible
Newton-GMRES arm, opt-in via `implicit { preconditioner lusgs; }`.

The 5.479 implicit arm solves R(U) = U - U^n - dt * L(U) = 0 with Newton-GMRES
over the scaled unknown w (U = U^n + D w) and, by default, a diagonal Jacobi
preconditioner. The P0 gap was the 3D linear-solver stack: a point-diagonal
preconditioner decouples every cell's five conserved unknowns, so GMRES has to
spell out the inter-cell acoustic coupling itself at every step. This checker
grades the coupled option and the boundary around it:

  A. PARSE SURFACE. `preconditioner` is a word key inside implicit{}, accepted
     only as `diagonal` (default) or `lusgs`; any other word or a numeric token
     is refused with the named diagnostic. A too-small gmresMax still fails
     cleanly with the GMRES message and writes no VTK.
  B. DEFAULT IS UNTOUCHED. Without the key (and with the explicit `diagonal`
     spelling) the run prints no `implicit preconditioner:` line, and the
     explicit `diagonal` run is byte-identical in stdout and VTK to the
     key-absent run. The `implicit: scheme backwardEuler ...` control line is
     identical between the diagonal and lusgs arms.
  C. LUSGS IS SELECTED AND STABLE. With `preconditioner lusgs;` the run echoes
     exactly one `implicit preconditioner: lusgs` line, reaches endTime on the
     open-boundary Sod (dt 0.05, CFL ~5.9), the wall Sod (dt 0.02, CFL ~4.7)
     and the Peng-Robinson CO2 tube (dt 1e-4, CFL ~5.5); every frame keeps
     res <= newtonTol, pmin > 0, cfl in (1, maxCfl], Newton equal per frame to
     the diagonal arm, and mass/energy/momentum-wall-impulse conservation holds
     on the wall and PR decks to round-off.
  D. SAME FIXED POINT. The preconditioner only accelerates the linear solve:
     the converged VTK fields of the lusgs arm meet the diagonal arm to 1e-10
     absolute on every field, and the last-frame printed mass, momentum,
     energy, impulse, pmin, pmax, cfl agree to 1e-9 relative. Tightening
     newtonTol to 1e-12 still converges on the lusgs path.
  E. IT IS A STRONGER PRECONDITIONER. On all three decks the total GMRES
     iteration count (sum over reported frames) with lusgs is strictly lower
     than with diagonal, and at most 0.6x it (measured ~0.43 open Sod, ~0.40
     wall Sod, ~0.39 PR), while the Newton iteration counts are unchanged.

usage: check_compressible_implicit_precond.py <chflow-3d-compressible>
       <open-sod-case> <wall-sod-case> <pr-case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
OPEN_CASE = os.path.abspath(sys.argv[2])
WALL_CASE = os.path.abspath(sys.argv[3])
PR_CASE = os.path.abspath(sys.argv[4])
WORK = tempfile.mkdtemp(prefix="chflow-imppc-")

FAILS = []
PASSES = 0


def check(name, cond, detail=""):
    global PASSES
    if cond:
        PASSES += 1
        print("  ok: %s%s" % (name, (" (%s)" % detail) if detail else ""))
    else:
        FAILS.append(name)
        print("  FAIL: %s%s" % (name, (" (%s)" % detail) if detail else ""))


def strip_comments(txt):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in txt.splitlines())


def block_span(txt, name):
    m = re.search(r"(?m)^\s*%s\s*\{" % re.escape(name), txt)
    if not m:
        raise SystemExit("block %s not found" % name)
    i = txt.index("{", m.start())
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return m.start(), j + 1
    raise SystemExit("unbalanced block %s" % name)


def set_key(txt, block, key, val):
    a, b = block_span(txt, block)
    blk = txt[a:b]
    new, n = re.subn(r"(?m)(\b%s\s+)[^;]+;" % re.escape(key),
                     lambda m: m.group(1) + str(val) + ";", blk, count=1)
    if n != 1:
        raise SystemExit("key %s not found in %s" % (key, block))
    return txt[:a] + new + txt[b:]


def drop_key(txt, block, key):
    a, b = block_span(txt, block)
    blk = txt[a:b]
    new, n = re.subn(r"(?m)^\s*%s\s+[^;]+;\s*$" % re.escape(key), "", blk, count=1)
    if n != 1:
        raise SystemExit("key %s not found in %s" % (key, block))
    return txt[:a] + new + txt[b:]


def run(txt, tag):
    path = os.path.join(WORK, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr


def with_vtk(txt, tag):
    return set_key(txt, "output", "vtk", tag + ".vtu")


def frames(out):
    res = []
    for ln in out.splitlines():
        s = ln.replace("[chflow]", "").strip()
        if not s.startswith("euler t "):
            continue
        tok = s.split()
        d = {"t": float(tok[2])}
        i = 3
        while i + 1 < len(tok):
            d[tok[i]] = float(tok[i + 1])
            i += 2
        res.append(d)
    return res


def implicit_line(out):
    for ln in out.splitlines():
        if "implicit: scheme backwardEuler" in ln:
            return ln.replace("[chflow]", "").strip()
    return None


def start_values(out):
    m = re.search(r"euler start: cells (\d+) mass (\S+) mom (\S+) energy (\S+)", out)
    return (int(m.group(1)), float(m.group(2)), float(m.group(4))) if m else None


def vtu_fields(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        nm = re.search(r'Name="([^"]+)"', m.group(1))
        if nm:
            out[nm.group(1)] = [float(v) for v in m.group(2).split()]
    return out


def relerr(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def total_gmres(fr):
    return sum(f["gmres"] for f in fr)


def precond_echo_count(out):
    return sum(1 for ln in out.splitlines() if "implicit preconditioner:" in ln)


# ---------------------------------------------------------------- decks
open_txt = strip_comments(open(OPEN_CASE).read())
wall_txt = strip_comments(open(WALL_CASE).read())
pr_txt = strip_comments(open(PR_CASE).read())
for name, txt in (("open", open_txt), ("wall", wall_txt), ("pr", pr_txt)):
    if "preconditioner lusgs" not in txt:
        raise SystemExit("%s case must select preconditioner lusgs" % name)

# ---------------------------------------------------------------- A refusals
for tag, val in (("ilu0", "ilu0"), ("numeric", "1")):
    rc, out = run(set_key(wall_txt, "implicit", "preconditioner", val),
                  "refuse_" + tag)
    check("A: preconditioner %s refused" % val,
          rc != 0 and "implicit preconditioner must be diagonal or lusgs" in out,
          "rc=%d" % rc)
rc, out = run(with_vtk(set_key(wall_txt, "implicit", "gmresMax", "5"), "g5"), "g5")
check("A: lusgs with gmresMax 5 fails cleanly", rc != 0
      and "GMRES did not reach its tolerance" in out, "rc=%d" % rc)
check("A: failed lusgs step writes no VTK",
      not os.path.exists(os.path.join(WORK, "g5.vtu")))

# ---------------------------------------------------------------- B default
absent = drop_key(wall_txt, "implicit", "preconditioner")
diag_expl = set_key(wall_txt, "implicit", "preconditioner", "diagonal")
rc_a, out_a = run(absent, "default_absent")
vtk_a = open(os.path.join(WORK, "precondSodWall.vtu")).read()
rc_d, out_d = run(diag_expl, "default_diag")
vtk_d = open(os.path.join(WORK, "precondSodWall.vtu")).read()
check("B: key-absent default run exits 0", rc_a == 0, "rc=%d" % rc_a)
check("B: explicit diagonal run exits 0", rc_d == 0, "rc=%d" % rc_d)
check("B: key-absent run prints no preconditioner echo",
      precond_echo_count(out_a) == 0)
check("B: explicit diagonal run prints no preconditioner echo",
      precond_echo_count(out_d) == 0)
check("B: explicit diagonal is byte-identical to key-absent (stdout)",
      out_a == out_d)
check("B: explicit diagonal is byte-identical to key-absent (VTK)",
      vtk_a == vtk_d)

# ---------------------------------------------------------------- C/D/E arms
DECKS = (
    ("Open", open_txt, 4, False, "open_boundary"),
    ("Wall", wall_txt, 5, True, "wall"),
    ("Pr", pr_txt, 5, True, "peng_robinson"),
)

for name, txt, n_frames, conserve, kind in DECKS:
    lusgs = with_vtk(txt, name + "_lusgs")
    diag = with_vtk(drop_key(txt, "implicit", "preconditioner"), name + "_diag")
    rc_l, out_l = run(lusgs, name + "_lusgs")
    rc_g, out_g = run(diag, name + "_diag")
    check("C[%s]: lusgs run exits 0" % name, rc_l == 0, "rc=%d" % rc_l)
    check("C[%s]: diagonal run exits 0" % name, rc_g == 0, "rc=%d" % rc_g)
    if rc_l != 0 or rc_g != 0:
        continue
    check("C[%s]: exactly one preconditioner echo line" % name,
          precond_echo_count(out_l) == 1
          and "implicit preconditioner: lusgs" in out_l)
    check("B[%s]: implicit control line identical between arms" % name,
          implicit_line(out_l) is not None
          and implicit_line(out_l) == implicit_line(out_g))
    fl = frames(out_l)
    fg = frames(out_g)
    check("C[%s]: %d frames reported" % (name, n_frames),
          len(fl) == n_frames and len(fg) == n_frames,
          "lusgs %d diag %d" % (len(fl), len(fg)))
    if len(fl) != len(fg) or not fl:
        continue
    check("C[%s]: frame times match" % name,
          all(abs(a["t"] - b["t"]) < 1e-12 for a, b in zip(fl, fg)))
    check("C[%s]: every frame res <= newtonTol" % name,
          all(f["res"] <= 1e-10 for f in fl),
          "max res %.2e" % max(f["res"] for f in fl))
    check("C[%s]: every frame 1 <= newton <= maxNewton" % name,
          all(1 <= f["newton"] <= 25 for f in fl),
          "newtons %s" % [int(f["newton"]) for f in fl])
    check("C[%s]: every frame cfl in (1, maxCfl]" % name,
          all(1.0 < f["cfl"] <= 10.0 for f in fl),
          "cfl %.4f .. %.4f" % (min(f["cfl"] for f in fl),
                                max(f["cfl"] for f in fl)))
    check("C[%s]: pressure stays positive" % name,
          all(f["pmin"] > 0.0 and f["pmax"] > f["pmin"] for f in fl))
    st = start_values(out_l)
    if conserve and st:
        dm = max(abs(f["mass"] - st[1]) / st[1] for f in fl)
        de = max(abs(f["energy"] - st[2]) / st[2] for f in fl)
        check("C[%s]: mass conserved on every frame" % name, dm <= 1e-12,
              "max rel %.2e" % dm)
        check("C[%s]: energy conserved on every frame" % name, de <= 1e-12,
              "max rel %.2e" % de)
        bal = max(abs(f["mom"] + f["impulse"])
                  / max(abs(f["mom"]), abs(f["impulse"])) for f in fl)
        check("C[%s]: momentum equals minus the wall impulse" % name,
              bal <= 1e-10, "max rel %.2e" % bal)
    # same equation: Newton history identical frame by frame
    check("D[%s]: Newton counts identical between arms" % name,
          [int(a["newton"]) for a in fl] == [int(b["newton"]) for b in fg],
          "lusgs %s diag %s" % ([int(a["newton"]) for a in fl],
                                [int(b["newton"]) for b in fg]))
    keys = ("mass", "mom", "energy", "impulse", "pmin", "pmax", "cfl")
    drel = max(relerr(a[k], b[k]) for a, b in zip(fl, fg) for k in keys)
    check("D[%s]: last-frame printed state matches diagonal" % name,
          drel <= 1e-9, "max rel %.2e" % drel)
    # converged fields agree
    fields_l = vtu_fields(os.path.join(WORK, name + "_lusgs.vtu"))
    fields_g = vtu_fields(os.path.join(WORK, name + "_diag.vtu"))
    check("C[%s]: VTK carries rho, p and U" % name,
          all(k in fields_l for k in ("rho", "p", "U")))
    dmax = 0.0
    shared = [k for k in fields_g if k in fields_l
              and len(fields_g[k]) == len(fields_l[k])]
    for k in shared:
        dmax = max(dmax, max(abs(a - b) for a, b in zip(fields_l[k],
                                                       fields_g[k])))
    check("D[%s]: lusgs VTK fields meet diagonal to 1e-10" % name,
          bool(shared) and dmax <= 1e-10, "max |d| %.2e" % dmax)
    check("C[%s]: rho/p/T finite and positive" % name,
          all(math.isfinite(v) and v > 0 for k in ("rho", "p")
              for v in fields_l[k])
          and ("T" not in fields_l
               or all(math.isfinite(v) and v > 0 for v in fields_l["T"])))
    if kind == "peng_robinson":
        check("C[Pr]: VTK carries T and c", all(k in fields_l for k in ("T", "c")))
    # stronger preconditioner
    gl = total_gmres(fl)
    gg = total_gmres(fg)
    ratio = gl / gg if gg > 0 else float("nan")
    check("E[%s]: lusgs total GMRES strictly lower than diagonal" % name,
          gl < gg, "%d vs %d" % (gl, gg))
    check("E[%s]: lusgs total GMRES <= 0.6x diagonal" % name,
          math.isfinite(ratio) and ratio <= 0.6, "ratio %.3f" % ratio)
    if name == "Wall":
        # tightened Newton tolerance on the lusgs path
        tight = with_vtk(set_key(txt, "implicit", "newtonTol", "1e-12"),
                         "Wall_tight")
        rc_t, out_t = run(tight, "Wall_tight")
        ft = frames(out_t)
        check("D[Wall]: newtonTol 1e-12 lusgs run exits 0", rc_t == 0,
              "rc=%d" % rc_t)
        check("D[Wall]: newtonTol 1e-12 reaches 1e-12 residual",
              bool(ft) and all(f["res"] <= 1e-12 for f in ft),
              "max res %.2e" % max(f["res"] for f in ft) if ft else "")

# ---------------------------------------------------------------- summary
print("\n%d passed, %d failed" % (PASSES, len(FAILS)))
if FAILS:
    print("FAILED: " + "; ".join(FAILS))
    sys.exit(1)
