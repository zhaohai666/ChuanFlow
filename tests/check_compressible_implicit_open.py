#!/usr/bin/env python3
"""5.486 (IMPOPEN): characteristic open boundaries in the implicit
backward-Euler compressible arm.

5.479 delivered the implicit Newton-GMRES arm but refused every deck that
declared characteristic{} (the 5.445 Riemann-invariant open boundaries) because
the boundary flux had only been graded on the explicit arm. The implicit
residual already calls the SAME computeRHS operator, so this increment lifts
the wall-only restriction and freezes the discrete boundary branch per Newton
solve (supersonic in/out, subsonic in/out) with a branch-consistency re-solve:
the ghost still rides the live interior invariants inside a branch, so the FD
Jacobian stays smooth, and the converged state satisfies the exact
branch-consistent residual. Wall-only implicit decks are bit-identical.

Anchors:
  A. uniform subsonic fixed point (far field == interior, CFL ~5.9 > 1): mass,
     momentum and energy frozen to print precision, p uniform, impulse zero,
     residual at the Newton floor, VTK rho/p/U exact;
  B. uniform supersonic fixed point (M = 1.69, CFL ~6.4): exercises the
     supersonic INFLOW ghost (left) and supersonic OUTFLOW ghost (right) in
     the implicit residual, exact preservation;
  C. Sod shock tube with characteristic open ends at CFL 2.37..4.29 (dt 0.02
     refused by the explicit arm): converges every step (newton 3-4,
     res <= newtonTol), pmin > 0, finite, zero wall impulse, mass drains out
     through the open ends (end < 0.98 initial);
  D. same equation, first order in time: implicit dt 0.02/0.01/0.005 against
     an explicit dt=0.0005 reference converge monotonically with observed
     order in [0.5, 1.3] per doubling on rho/p/u L1;
  E. boundary is genuinely open: the wall twin (characteristic block dropped)
     conserves mass to print precision and its end density differs from the
     open run by L1 > 0.1;
  F. refusals: explicit arm of the same dt is refused by the CFL guard, and
     characteristic{} + Peng-Robinson real gas is still refused by the
     ideal-gas invariant gate.

usage: check_compressible_implicit_open.py <compressible-binary> <uniform.dict>
       <sod.dict> <supersonic.dict>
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
CASE_UNIFORM = os.path.abspath(sys.argv[2])
CASE_SOD = os.path.abspath(sys.argv[3])
CASE_SUPERSONIC = os.path.abspath(sys.argv[4])
WORK = tempfile.mkdtemp(prefix="chflow-impopen-")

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


def run(text, tag):
    path = os.path.join(WORK, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([EXE, tag + ".dict"], capture_output=True, text=True,
                       cwd=WORK)
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def drop_block(txt, name):
    m = re.search(r"(?m)^\s*%s\s*\{" % name, txt)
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
                return txt[:m.start()] + txt[j + 1:]
    raise SystemExit("unbalanced block %s" % name)


def set_key_in(txt, block, key, val):
    m = re.search(r"(?m)^\s*%s\s*\{" % block, txt)
    if not m:
        raise SystemExit("block %s not found" % block)
    i = txt.index("{", m.start())
    j = txt.index("}", i)
    blk = re.sub(r"(?m)(\b%s\s+)[^;]+;" % key,
                 lambda mm: mm.group(1) + str(val) + ";", txt[i:j], count=1)
    return txt[:i] + blk + txt[j:]


def set_vtk(txt, name):
    return re.sub(r"(?m)(vtk\s+)[^;]+;", lambda mm: mm.group(1) + name + ";",
                  txt, count=1)


def frames(blob):
    out = []
    pat = (r"euler t (\S+) mass (\S+) mom (\S+) energy (\S+) impulse (\S+) "
           r"pmin (\S+) pmax (\S+) cfl (\S+) newton (\S+) gmres (\S+) res (\S+)")
    for m in re.finditer(pat, blob):
        out.append({
            "t": float(m.group(1)), "mass": float(m.group(2)),
            "mom": float(m.group(3)), "energy": float(m.group(4)),
            "impulse": float(m.group(5)), "pmin": float(m.group(6)),
            "pmax": float(m.group(7)), "cfl": float(m.group(8)),
            "newton": int(m.group(9)), "gmres": int(m.group(10)),
            "res": float(m.group(11)),
        })
    return out


def initial(blob):
    m = re.search(r"euler start: cells (\d+) mass (\S+) mom (\S+) energy (\S+)",
                  blob)
    if not m:
        return None
    return {"cells": int(m.group(1)), "mass": float(m.group(2)),
            "mom": float(m.group(3)), "energy": float(m.group(4))}


def vtk(path, name):
    txt = open(path, encoding="utf-8").read()
    m = re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, txt, re.S)
    if not m:
        return None
    return [float(v) for v in m.group(1).split()]


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def l1(a, b):
    return sum(abs(x - y) for x, y in zip(a, b)) / len(a)


# ---------------------------------------------------------------- A uniform subsonic
u_text = open(CASE_UNIFORM, encoding="utf-8").read()
rc, blob = run(u_text, "uniform")
check("A: uniform characteristic implicit run exits 0", rc == 0,
      "rc=%d" % rc)
ini = initial(blob)
fr = frames(blob)
check("A: uniform run reports 10 steps", len(fr) == 10, str(len(fr)))
if ini and fr:
    cons = all(rel(f["mass"], ini["mass"]) < 1e-11
               and rel(f["mom"], ini["mom"]) < 1e-11
               and rel(f["energy"], ini["energy"]) < 1e-11 for f in fr)
    check("A: mass/momentum/energy frozen at the uniform fixed point", cons,
          "mass %.12g -> %.12g" % (ini["mass"], fr[-1]["mass"]))
    flat = all(f["pmin"] == 1.0 and f["pmax"] == 1.0 for f in fr)
    check("A: pressure uniform", flat,
          "pmin %.12g pmax %.12g" % (fr[-1]["pmin"], fr[-1]["pmax"]))
    check("A: wall impulse zero", all(f["impulse"] == 0.0 for f in fr))
    check("A: CFL past the explicit limit (> 1)",
          all(f["cfl"] > 1.0 for f in fr), "cfl %.6g" % fr[-1]["cfl"])
    check("A: residual at the Newton floor and budgets respected",
          all(f["res"] <= 1e-11 * (1 + 1e-6) and f["newton"] <= 20
              and f["gmres"] <= 400 for f in fr),
          "res %.3g newton %d gmres %d" % (fr[-1]["res"], fr[-1]["newton"],
                                           fr[-1]["gmres"]))
check("A: implicit header echoed",
      "implicit: scheme backwardEuler" in blob and "maxCfl 10" in blob)
rho = vtk(os.path.join(WORK, "uniform.vtu"), "rho")
pr = vtk(os.path.join(WORK, "uniform.vtu"), "p")
uu = vtk(os.path.join(WORK, "uniform.vtu"), "U")
if rho and pr and uu and len(uu) == 3 * len(rho):
    ux = uu[0::3]
    check("A: VTK preserves rho 1, p 1, u 0.3 exactly",
          all(abs(x - 1.0) <= 1e-12 for x in rho)
          and all(abs(x - 1.0) <= 1e-12 for x in pr)
          and all(abs(x - 0.3) <= 1e-12 for x in ux))
else:
    check("A: VTK fields readable", False)

# ---------------------------------------------------------------- B uniform supersonic
s_text = open(CASE_SUPERSONIC, encoding="utf-8").read()
rc, blob = run(s_text, "supersonic")
check("B: supersonic characteristic implicit run exits 0", rc == 0,
      "rc=%d" % rc)
ini = initial(blob)
fr = frames(blob)
check("B: supersonic run reports 10 steps", len(fr) == 10, str(len(fr)))
if ini and fr:
    cons = all(rel(f["mass"], ini["mass"]) < 1e-11
               and rel(f["mom"], ini["mom"]) < 1e-11
               and rel(f["energy"], ini["energy"]) < 1e-11 for f in fr)
    check("B: mass/momentum/energy frozen (supersonic in/out branches)",
          cons, "mass %.12g -> %.12g" % (ini["mass"], fr[-1]["mass"]))
    check("B: p uniform and impulse zero",
          all(f["pmin"] == 1.0 and f["pmax"] == 1.0 and f["impulse"] == 0.0
              for f in fr))
    check("B: CFL past the explicit limit (> 1)",
          all(f["cfl"] > 1.0 for f in fr), "cfl %.6g" % fr[-1]["cfl"])
    check("B: residual at the Newton floor",
          all(f["res"] <= 1e-11 * (1 + 1e-6) for f in fr),
          "res %.3g" % fr[-1]["res"])
rho = vtk(os.path.join(WORK, "supersonic.vtu"), "rho")
pr = vtk(os.path.join(WORK, "supersonic.vtu"), "p")
uu = vtk(os.path.join(WORK, "supersonic.vtu"), "U")
if rho and pr and uu and len(uu) == 3 * len(rho):
    ux = uu[0::3]
    check("B: VTK preserves rho 1, p 1, u 2 exactly",
          all(abs(x - 1.0) <= 1e-12 for x in rho)
          and all(abs(x - 1.0) <= 1e-12 for x in pr)
          and all(abs(x - 2.0) <= 1e-12 for x in ux))
else:
    check("B: VTK fields readable", False)

# ---------------------------------------------------------------- C Sod open ends
sod_text = open(CASE_SOD, encoding="utf-8").read()
sod_open = set_vtk(sod_text, "sod_open.vtu")
rc, blob = run(sod_open, "sod_open")
check("C: open Sod implicit run exits 0", rc == 0, "rc=%d" % rc)
ini = initial(blob)
fr = frames(blob)
check("C: open Sod reports 50 steps", len(fr) == 50, str(len(fr)))
if ini and fr:
    check("C: positive bounded pressure on every frame",
          all(f["pmin"] > 0.0 and math.isfinite(f["pmin"])
              and math.isfinite(f["pmax"]) and f["pmax"] < 10.0 for f in fr),
          "pmin %.6g pmax %.6g" % (fr[-1]["pmin"], fr[-1]["pmax"]))
    check("C: CFL inside (1, maxCfl] on every frame",
          all(1.0 < f["cfl"] <= 10.0 for f in fr),
          "cfl %.4f .. %.4f" % (min(f["cfl"] for f in fr),
                                max(f["cfl"] for f in fr)))
    check("C: every step converged (newton in [1, maxNewton], gmres <= max)",
          all(1 <= f["newton"] <= 25 and f["gmres"] <= 400
              and f["res"] <= 1e-10 * (1 + 1e-6) for f in fr),
          "newton %d..%d gmres max %d res max %.3g"
          % (min(f["newton"] for f in fr), max(f["newton"] for f in fr),
             max(f["gmres"] for f in fr), max(f["res"] for f in fr)))
    check("C: zero x-wall impulse (open ends carry the momentum)",
          all(f["impulse"] == 0.0 for f in fr))
    check("C: mass drains out through the open ends",
          fr[-1]["mass"] < 0.98 * ini["mass"],
          "mass %.12g -> %.12g" % (ini["mass"], fr[-1]["mass"]))

# ---------------------------------------------------------------- F explicit arm refused
expl = drop_block(set_key_in(set_vtk(sod_text, "sod_expl.vtu"), "time",
                             "scheme", "euler"), "implicit")
rc, blob = run(expl, "sod_expl")
check("F: explicit arm refuses the open Sod dt by CFL",
      rc != 0 and "CFL violated" in blob, "rc=%d" % rc)

# ---------------------------------------------------------------- D temporal order
ref_text = set_key_in(set_key_in(set_vtk(sod_text, "ref_expl.vtu"), "time",
                                 "dt", "0.0005"), "time", "scheme", "euler")
ref_text = drop_block(ref_text, "implicit")
rc, blob = run(ref_text, "ref_expl")
check("D: explicit dt=0.0005 reference exits 0", rc == 0, "rc=%d" % rc)
ref_rho = vtk(os.path.join(WORK, "ref_expl.vtu"), "rho")
ref_p = vtk(os.path.join(WORK, "ref_expl.vtu"), "p")
ref_u = vtk(os.path.join(WORK, "ref_expl.vtu"), "U")
if not (ref_rho and ref_p and ref_u):
    raise SystemExit("reference VTK unreadable")
ref_ux = ref_u[0::3]

open_rho = vtk(os.path.join(WORK, "sod_open.vtu"), "rho")
open_p = vtk(os.path.join(WORK, "sod_open.vtu"), "p")
open_u = vtk(os.path.join(WORK, "sod_open.vtu"), "U")
if not (open_rho and open_p and open_u):
    raise SystemExit("open Sod VTK unreadable")
errs = {"0.02": (l1(open_rho, ref_rho), l1(open_p, ref_p),
                 l1(open_u[0::3], ref_ux))}
for dt in ("0.01", "0.005"):
    txt = set_key_in(set_vtk(sod_text, "sod_" + dt + ".vtu"), "time", "dt", dt)
    rc, blob = run(txt, "sod_" + dt)
    frv = frames(blob)
    check("D: implicit dt=%s exits 0 and converges every step" % dt,
          rc == 0 and len(frv) == int(round(1.0 / float(dt)))
          and all(f["res"] <= 1e-10 * (1 + 1e-6) for f in frv),
          "rc=%d frames=%d" % (rc, len(frv)))
    r = vtk(os.path.join(WORK, "sod_%s.vtu" % dt), "rho")
    p = vtk(os.path.join(WORK, "sod_%s.vtu" % dt), "p")
    u = vtk(os.path.join(WORK, "sod_%s.vtu" % dt), "U")
    errs[dt] = (l1(r, ref_rho), l1(p, ref_p), l1(u[0::3], ref_ux))
print("  L1 errors vs explicit reference (rho, p, ux):")
for dt in ("0.02", "0.01", "0.005"):
    print("    dt=%-5s %.6e %.6e %.6e" % (dt, errs[dt][0], errs[dt][1],
                                          errs[dt][2]))
mono = all(errs["0.02"][k] > errs["0.01"][k] > errs["0.005"][k]
           for k in range(3))
check("D: rho/p/u errors shrink monotonically under dt/2", mono)
orders = [math.log(errs["0.02"][k] / errs["0.01"][k]) / math.log(2)
          for k in range(3)]
orders += [math.log(errs["0.01"][k] / errs["0.005"][k]) / math.log(2)
           for k in range(3)]
check("D: observed temporal order in [0.5, 1.3] per doubling",
      all(0.5 <= o <= 1.3 for o in orders),
      "orders %.3f %.3f %.3f / %.3f %.3f %.3f"
      % tuple(orders))
check("D: implicit dt=0.005 lands near the reference",
      errs["0.005"][0] < 4e-3 and errs["0.005"][1] < 5e-3,
      "rho %.3e p %.3e" % (errs["0.005"][0], errs["0.005"][1]))

# ---------------------------------------------------------------- E wall twin
wall_text = set_vtk(drop_block(sod_text, "characteristic"), "sod_wall.vtu")
rc, blob = run(wall_text, "sod_wall")
check("E: wall twin exits 0", rc == 0, "rc=%d" % rc)
ini = initial(blob)
fr = frames(blob)
if ini and fr:
    check("E: wall twin conserves mass to print precision",
          all(rel(f["mass"], ini["mass"]) < 1e-10 for f in fr),
          "mass %.12g -> %.12g" % (ini["mass"], fr[-1]["mass"]))
    check("E: wall twin momentum == -impulse",
          all(abs(f["mom"] + f["impulse"])
              <= 1e-9 * max(1.0, abs(f["mom"])) for f in fr),
          "mom %.6g impulse %.6g" % (fr[-1]["mom"], fr[-1]["impulse"]))
wall_rho = vtk(os.path.join(WORK, "sod_wall.vtu"), "rho")
if wall_rho:
    diff = l1(open_rho, wall_rho)
    check("E: open and wall end densities differ materially",
          diff > 0.1, "L1 %.6g" % diff)
else:
    check("E: wall VTK readable", False)

# ---------------------------------------------------------------- F real-gas gate
eos_block = """eos
{
    type pengRobinson;
    Tc 304.13;
    Pc 7.3773e6;
    omega 0.22394;
    M 0.0440098;
    cpA 22.26;
    cpB 5.981e-2;
}
"""
pr_text = sod_text.replace("fluid { gamma 1.4; }", eos_block)
rc, blob = run(pr_text, "sod_pr")
check("F: characteristic + Peng-Robinson still refused by the invariant gate",
      rc != 0 and "characteristic boundaries price the ideal-gas" in blob,
      "rc=%d" % rc)

print()
if FAILS:
    print("FAILED (%d): %s" % (len(FAILS), ", ".join(FAILS)))
    sys.exit(1)
print("compressible implicit open-boundary verify: all %d checks pass" % PASSES)
