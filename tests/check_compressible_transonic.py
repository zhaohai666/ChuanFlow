#!/usr/bin/env python3
"""5.553 (STEADY): pseudo-time steady acceleration and quasi-1D nozzle.

P0-3 first increment: the compressible density-based arm gains an opt-in
`steady{}` pseudo-time march (local or global time step, adaptive CFL schedule)
reusing the Newton-GMRES backward-Euler kernel, plus an opt-in `nozzle{}`
quasi-1D cross-section table that turns the conservative update into the
quasi-1D Euler system on a one-dimensional x mesh:
    d/dt (rho A) + d/dx (rho u A) = 0,
    d/dt (rho u A) + d/dx ((rho u^2 + p) A) = p dA/dx,
    d/dt (rho E A) + d/dx ((rho E + p) u A) = 0,
with axial faces carrying A(x_f), cell volumes A(x_c) dx and the pressure
source p (A_right - A_left). The page is written from the continuum equations
alone -- the analytic area-Mach inversion, mass flow and total pressure are
re-derived in Python here, independent of the C++ implementation.

Anchors:
  A. quasi-1D transonic nozzle (40 cells, cfl 1 -> 20 adaptive, local time
     step): the Newton-GMRES pseudo-time iterations converge to residualTol,
     the `steady:` and `nozzle:` declarations are echoed, the converged VTK
     field chokes at the throat (M crosses 1 at x = 0.5), follows the
     isentropic area-Mach profile on both branches, keeps the cell-centre
     mass flow near the analytic choked value with total-pressure drift at
     first-order size, and stays finite and positive;
  B. global time step (localTimeStep false): same controls converge to the
     same discrete steady state (fields agree to the residual level) but need
     more iterations than the local time step -- local time stepping is the
     acceleration, not a different equation;
  C. fixed CFL schedule (cflAdapt false, cfl0 = 1): within the same maxIter
     cap it stalls at cfl 1 with res far above residualTol and reports the
     maxIter warning, while the adaptive twin reaches residualTol well inside
     the cap -- the adaptive schedule is doing the work;
  D. mesh refinement (40 -> 80 cells): the area-Mach, mass-flow and
     total-pressure errors halve (first-order scheme), not merely shrink;
  E. LU-SGS preconditioner with steady{}: converges to the same fixed point
     as diagonal with fewer iterations, holding the effective-area geometry
     consumed by the LU-SGS blocks;
  F. legacy time path: the standing implicit Sod deck emits its five `euler t`
     frames, conserves mass/energy and never prints a steady/nozzle line --
     the default path is untouched;
  G. loud refusals: missing/unknown steady keys, bad booleans, cfl ordering
     and ceiling, growth/backoff bounds, steady+time, steady without implicit,
     steady+viscous, nozzle without steady, malformed nozzle tables, nozzle
     on a non-1D mesh, and nozzle with viscous transport.

usage: check_compressible_transonic.py <compressible-binary> <nozzle.dict>
       <legacy-implicit-sod.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE_NOZZLE = os.path.abspath(sys.argv[2])
CASE_LEGACY = os.path.abspath(sys.argv[3])
WORK = tempfile.mkdtemp(prefix="chflow-transonic-")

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


def run(text, tag, timeout=600):
    path = os.path.join(WORK, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    try:
        p = subprocess.run([EXE, tag + ".dict"], capture_output=True, text=True,
                           cwd=WORK, timeout=timeout)
    except subprocess.TimeoutExpired:
        return 124, "timeout after %ds" % timeout
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def find_block(txt, name):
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
                return m.start(), j + 1
    raise SystemExit("unbalanced block %s" % name)


def drop_block(txt, name):
    a, b = find_block(txt, name)
    return txt[:a] + txt[b:]


def replace_block(txt, name, newtext):
    a, b = find_block(txt, name)
    return txt[:a] + newtext + txt[b:]


def set_vtk(txt, name):
    return re.sub(r"(?m)(vtk\s+)[^;]+;", lambda mm: mm.group(1) + name + ";",
                  txt, count=1)


def set_area(txt, body):
    return re.sub(r"area\s*\([^)]*\)\s*;", lambda mm: "area ( %s );" % body,
                  txt, count=1)


def steady_frames(blob):
    out = []
    pat = (r"steady iter (\d+) res (\S+) cfl (\S+) newton (\d+) gmres (\d+) "
           r"pmin (\S+) pmax (\S+) mass (\S+)")
    for m in re.finditer(pat, blob):
        out.append({
            "iter": int(m.group(1)), "res": float(m.group(2)),
            "cfl": float(m.group(3)), "newton": int(m.group(4)),
            "gmres": int(m.group(5)), "pmin": float(m.group(6)),
            "pmax": float(m.group(7)), "mass": float(m.group(8)),
        })
    return out


def time_frames(blob):
    out = []
    pat = (r"euler t (\S+) mass (\S+) mom (\S+) energy (\S+) impulse (\S+) "
           r"pmin (\S+) pmax (\S+) cfl (\S+) newton (\d+) gmres (\d+) res (\S+)")
    for m in re.finditer(pat, blob):
        out.append({
            "t": float(m.group(1)), "mass": float(m.group(2)),
            "mom": float(m.group(3)), "energy": float(m.group(4)),
            "pmin": float(m.group(6)), "pmax": float(m.group(7)),
            "newton": int(m.group(9)), "gmres": int(m.group(10)),
            "res": float(m.group(11)),
        })
    return out


def steady_echo(blob):
    m = re.search(
        r"steady: maxIter (\d+) residualTol (\S+) cfl0 (\S+) cflMin (\S+) "
        r"cflMax (\S+) cflGrowth (\S+) cflBackoff (\S+) localTimeStep (\S+) "
        r"cflAdapt (\S+) reportEvery (\d+)", blob)
    if not m:
        return None
    return {
        "maxIter": int(m.group(1)), "residualTol": float(m.group(2)),
        "cfl0": float(m.group(3)), "cflMin": float(m.group(4)),
        "cflMax": float(m.group(5)), "cflGrowth": float(m.group(6)),
        "cflBackoff": float(m.group(7)), "localTimeStep": m.group(8),
        "cflAdapt": m.group(9), "reportEvery": int(m.group(10)),
    }


def nozzle_echo(blob):
    m = re.search(
        r"nozzle: quasi-1D area table points (\d+) x (\S+) to (\S+) "
        r"area (\S+) to (\S+)", blob)
    if not m:
        return None
    return {"points": int(m.group(1)), "x0": float(m.group(2)),
            "x1": float(m.group(3)), "aMin": float(m.group(4)),
            "aMax": float(m.group(5))}


def vtu(path, name):
    txt = open(path, encoding="utf-8").read()
    m = re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, txt, re.S)
    if not m:
        return None
    return [float(v) for v in m.group(1).split()]


def vtu_cells(path):
    txt = open(path, encoding="utf-8").read()
    m = re.search(r'NumberOfCells="(\d+)"', txt)
    return int(m.group(1)) if m else None


def field(path):
    rho = vtu(path, "rho")
    p = vtu(path, "p")
    u = vtu(path, "U")
    if rho is None or p is None or u is None:
        return None
    n = len(rho)
    if len(p) != n or len(u) != 3 * n:
        return None
    return {"rho": rho, "p": p,
            "u": [u[3 * i] for i in range(n)], "n": n}


def vtu_maxdiff(a, b):
    dr = max(abs(x - y) for x, y in zip(a["rho"], b["rho"]))
    dp = max(abs(x - y) for x, y in zip(a["p"], b["p"]))
    du = max(abs(x - y) for x, y in zip(a["u"], b["u"]))
    return dr, dp, du


# ---------------------------------------------------------------- analytic
GAMMA = 1.4
A_STAR = 0.01
MDOT_EXACT = A_STAR * math.sqrt(GAMMA) * (2.0 / (GAMMA + 1.0)) \
    ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def area(x):
    return A_STAR * (1.0 + (2.0 * x - 1.0) ** 2)


def area_mach(m):
    return (1.0 / m) * ((2.0 / (GAMMA + 1.0))
                        * (1.0 + 0.5 * (GAMMA - 1.0) * m * m)) \
        ** ((GAMMA + 1.0) / (2.0 * (GAMMA - 1.0)))


def mach_from_area(ratio, supersonic):
    lo, hi = (1.0, 50.0) if supersonic else (1e-10, 1.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        v = area_mach(mid)
        if supersonic:
            if v < ratio:
                lo = mid
            else:
                hi = mid
        else:
            if v > ratio:
                lo = mid
            else:
                hi = mid
    return 0.5 * (lo + hi)


def analyze_case(f):
    n = f["n"]
    ms, mexs, mdots, p0s = [], [], [], []
    for i in range(n):
        x = (i + 0.5) / n
        c = math.sqrt(GAMMA * f["p"][i] / f["rho"][i])
        mi = abs(f["u"][i]) / c
        me = mach_from_area(area(x) / A_STAR, x > 0.5)
        ms.append(mi)
        mexs.append(me)
        mdots.append(f["rho"][i] * f["u"][i] * area(x))
        p0s.append(f["p"][i] * (1.0 + 0.5 * (GAMMA - 1.0) * mi * mi)
                   ** (GAMMA / (GAMMA - 1.0)))
    dm = [abs(a - b) for a, b in zip(ms, mexs)]
    mdot_mean = sum(mdots) / n
    mdot_err = abs(mdot_mean / MDOT_EXACT - 1.0)
    return {
        "mach": ms, "mex": mexs,
        "x": [(i + 0.5) / n for i in range(n)],
        "mean_dM": sum(dm) / n, "max_dM": max(dm),
        "max_rel_dM": max(d / b for d, b in zip(dm, mexs)),
        "inlet_err": abs(ms[0] - mexs[0]), "exit_err": abs(ms[-1] - mexs[-1]),
        "mdot_ratio": mdot_mean / MDOT_EXACT, "mdot_err": mdot_err,
        "mdot_spread": max(mdots) / min(mdots),
        "p0_dev_mean": sum(abs(v - 1.0) for v in p0s) / n,
        "p0_dev_max": max(abs(v - 1.0) for v in p0s),
    }


def crossing_ok(a):
    x, m = a["x"], a["mach"]
    cross = any(x[i] < 0.5 < x[i + 1] and m[i] < 1.0 < m[i + 1]
                for i in range(len(x) - 1))
    near = min(abs(m[i] - 1.0) for i in range(len(x)) if abs(x[i] - 0.5) <= 1.5 / len(x))
    return cross, near


def monotone_ok(a):
    x, m = a["x"], a["mach"]
    sub = all(m[i] <= m[i + 1] + 1e-6
              for i in range(len(x) - 1) if x[i] < 0.5)
    sup = all(m[i] <= m[i + 1] + 1e-6
              for i in range(len(x) - 1) if x[i] > 0.5)
    return sub, sup


base = open(CASE_NOZZLE, encoding="utf-8").read()
max_iter = 300
res_tol = 1e-8
max_newton = 20
gmres_max = 300


def check_steady_blob(blob, tag, adapt=True, local=True):
    echo = steady_echo(blob)
    check("%s: steady{} echoed with every declared control" % tag,
          echo is not None)
    if echo:
        check("%s: echo values match the deck" % tag,
              echo["maxIter"] == max_iter and echo["residualTol"] == res_tol
              and abs(echo["cfl0"] - 1.0) < 1e-12
              and abs(echo["cflMin"] - 0.1) < 1e-12
              and abs(echo["cflMax"] - 20.0) < 1e-12
              and abs(echo["cflGrowth"] - 1.2) < 1e-12
              and abs(echo["cflBackoff"] - 0.5) < 1e-12
              and echo["localTimeStep"] == ("true" if local else "false")
              and echo["cflAdapt"] == ("true" if adapt else "false")
              and echo["reportEvery"] == 1)
    nz = nozzle_echo(blob)
    check("%s: nozzle{} table echoed (41 points, 0..1, area 0.01..0.02)" % tag,
          nz is not None and nz["points"] == 41
          and abs(nz["x0"]) < 1e-12 and abs(nz["x1"] - 1.0) < 1e-12
          and abs(nz["aMin"] - 0.01) < 1e-12
          and abs(nz["aMax"] - 0.02) < 1e-12)
    check("%s: steady arm never prints an `euler t` time frame" % tag,
          re.search(r"euler t ", blob) is None)
    return steady_frames(blob)


# ---------------------------------------------------------------- A main case
main_text = set_vtk(base, "main.vtu")
rc, blob = run(main_text, "main")
check("A: nozzle steady run exits 0", rc == 0, "rc=%d" % rc)
fr = check_steady_blob(blob, "A", adapt=True, local=True)
check("A: iterations reported consecutively with reportEvery 1",
      len(fr) > 0 and [f["iter"] for f in fr] == list(range(1, len(fr) + 1)),
      "%d iterations" % len(fr))
check("A: residualTol met before maxIter",
      len(fr) > 0 and len(fr) < max_iter and fr[-1]["res"] <= res_tol
      and "steady: converged residualTol" in blob,
      "iters=%d last_res=%.3g" % (len(fr) if fr else -1,
                                  fr[-1]["res"] if fr else -1))
if fr:
    check("A: residual falls from start to finish and the tail is monotone",
          fr[0]["res"] > 1e4 * res_tol
          and all(fr[i]["res"] >= fr[i + 1]["res"] - 1e-18
                  for i in range(max(0, len(fr) - 10), len(fr) - 1)),
          "first=%.3g last=%.3g" % (fr[0]["res"], fr[-1]["res"]))
    check("A: Newton and GMRES counts respect implicit{} bounds every iteration",
          all(1 <= f["newton"] <= max_newton for f in fr)
          and all(1 <= f["gmres"] <= 8 * gmres_max for f in fr))
    check("A: every iterate keeps pmin > 0 and finite mass/pressure",
          all(f["pmin"] > 0.0 and f["pmax"] > f["pmin"]
              and math.isfinite(f["mass"]) and f["mass"] > 0.0 for f in fr))
    check("A: CFL stays in [cflMin, cflMax] and adaptation reaches cflMax",
          min(f["cfl"] for f in fr) >= 0.1 * (1.0 - 1e-12)
          and max(f["cfl"] for f in fr) <= 20.0 * (1.0 + 1e-12)
          and abs(max(f["cfl"] for f in fr) - 20.0) <= 1e-9 * 20.0
          and fr[0]["cfl"] <= 1.0 * (1.0 + 1e-12),
          "cfl range %.4g..%.4g" % (min(f["cfl"] for f in fr),
                                    max(f["cfl"] for f in fr)))
    backoffs = [float(v) for v in re.findall(
        r"steady: iteration \d+ CFL backoff to (\S+)", blob)]
    check("A: any CFL backoff lands inside [cflMin, cflMax]",
          all(0.1 * (1.0 - 1e-12) <= v <= 20.0 * (1.0 + 1e-12)
              for v in backoffs), "%d backoffs" % len(backoffs))

main_field = field(os.path.join(WORK, "main.vtu"))
check("A: VTK written with 40 cells and finite positive rho/p",
      main_field is not None and vtu_cells(os.path.join(WORK, "main.vtu")) == 40
      and main_field["n"] == 40
      and all(math.isfinite(v) and v > 0.0 for v in main_field["rho"])
      and all(math.isfinite(v) and v > 0.0 for v in main_field["p"])
      and all(math.isfinite(v) for v in main_field["u"]))
if main_field:
    ana = analyze_case(main_field)
    cross, near = crossing_ok(ana)
    sub, sup = monotone_ok(ana)
    check("A: Mach profile matches isentropic area-Mach on both branches",
          ana["mean_dM"] <= 0.02 and ana["max_dM"] <= 0.04,
          "mean=%.4f max=%.4f" % (ana["mean_dM"], ana["max_dM"]))
    check("A: inlet and exit Mach match the area ratios",
          ana["inlet_err"] <= 0.03 and ana["exit_err"] <= 0.05,
          "inlet=%.4f exit=%.4f" % (ana["inlet_err"], ana["exit_err"]))
    check("A: transonic throat -- M crosses 1 at x = 0.5 with a near-sonic cell",
          cross and near <= 0.05, "near=%.4f" % near)
    check("A: flow accelerates monotonically through subsonic and supersonic halves",
          sub and sup)
    check("A: cell-centre mass flow matches the analytic choked value",
          ana["mdot_err"] <= 0.03,
          "ratio=%.4f spread=%.4f" % (ana["mdot_ratio"], ana["mdot_spread"]))
    check("A: cell-centre mass flow is uniform along the nozzle",
          ana["mdot_spread"] <= 1.04, "spread=%.4f" % ana["mdot_spread"])
    check("A: total pressure drift stays first-order small",
          ana["p0_dev_mean"] <= 0.025, "mean=%.4f max=%.4f"
          % (ana["p0_dev_mean"], ana["p0_dev_max"]))
else:
    ana = None

# ---------------------------------------------------------------- B global dt
global_text = set_vtk(base.replace("localTimeStep true;", "localTimeStep false;", 1),
                      "global.vtu")
rc, blob = run(global_text, "global")
check("B: global time-step twin exits 0", rc == 0, "rc=%d" % rc)
gfr = check_steady_blob(blob, "B", adapt=True, local=False)
g_ok = (len(gfr) > 0 and len(gfr) < max_iter and gfr[-1]["res"] <= res_tol
        and "steady: converged residualTol" in blob)
check("B: global time step converges to residualTol inside the cap", g_ok,
      "iters=%d" % len(gfr))
check("B: local time stepping needs fewer iterations than the global step",
      len(fr) > 0 and len(gfr) > 0 and len(fr) < len(gfr),
      "local=%d global=%d" % (len(fr), len(gfr)))
g_field = field(os.path.join(WORK, "global.vtu"))
check("B: global VTK written with 40 cells", g_field is not None
      and g_field["n"] == 40)
if main_field and g_field:
    dr, dp, du = vtu_maxdiff(main_field, g_field)
    check("B: local and global steps reach the same discrete steady state",
          dr <= 1e-5 and dp <= 1e-5 and du <= 1e-5,
          "drho=%.2g dp=%.2g dU=%.2g" % (dr, dp, du))

# ---------------------------------------------------------------- C fixed cfl
fixed_text = set_vtk(base.replace("cflAdapt true;", "cflAdapt false;", 1),
                     "fixed.vtu")
rc, blob = run(fixed_text, "fixed")
check("C: fixed-CFL run exits 0 (warn, not fatal)", rc == 0, "rc=%d" % rc)
ffr = check_steady_blob(blob, "C", adapt=False, local=True)
check("C: fixed schedule holds cfl = cfl0 = 1 every iteration",
      len(ffr) == max_iter and all(abs(f["cfl"] - 1.0) <= 1e-12 for f in ffr),
      "frames=%d" % len(ffr))
check("C: fixed schedule does not meet residualTol inside maxIter",
      len(ffr) > 0 and ffr[-1]["res"] > res_tol
      and "steady: converged residualTol" not in blob
      and re.search(r"warn: steady: stopped at maxIter %d" % max_iter, blob)
      is not None,
      "last_res=%.3g" % (ffr[-1]["res"] if ffr else -1))
check("C: adaptive schedule converges well before the fixed schedule stalls",
      len(fr) > 0 and len(ffr) > 0 and len(fr) < len(ffr) // 2,
      "adaptive=%d fixed=%d" % (len(fr), len(ffr)))
check("C: fixed-CFL run still writes its VTK", field(os.path.join(WORK, "fixed.vtu"))
      is not None)

# ---------------------------------------------------------------- D refinement
fine_text = set_vtk(base.replace("cells (40 1 1);", "cells (80 1 1);", 1),
                    "fine.vtu")
rc, blob = run(fine_text, "fine")
check("D: 80-cell refinement exits 0", rc == 0, "rc=%d" % rc)
dfr = check_steady_blob(blob, "D", adapt=True, local=True)
check("D: 80-cell run converges to residualTol inside maxIter",
      len(dfr) > 0 and len(dfr) < max_iter and dfr[-1]["res"] <= res_tol
      and "steady: converged residualTol" in blob, "iters=%d" % len(dfr))
fine_field = field(os.path.join(WORK, "fine.vtu"))
check("D: refined VTK has 80 cells and finite positive fields",
      fine_field is not None and fine_field["n"] == 80
      and all(math.isfinite(v) and v > 0.0 for v in fine_field["rho"])
      and all(math.isfinite(v) and v > 0.0 for v in fine_field["p"]))
if main_field and fine_field and ana is not None:
    fana = analyze_case(fine_field)
    fcross, fnear = crossing_ok(fana)
    fsub, fsup = monotone_ok(fana)
    check("D: refined Mach profile matches area-Mach tighter",
          fana["mean_dM"] <= 0.011 and fana["max_dM"] <= 0.025,
          "mean=%.4f max=%.4f" % (fana["mean_dM"], fana["max_dM"]))
    check("D: refined inlet/exit Mach and mass flow errors shrink",
          fana["inlet_err"] <= 0.02 and fana["exit_err"] <= 0.03
          and fana["mdot_err"] <= 0.02 and fana["mdot_spread"] <= 1.025
          and fana["p0_dev_mean"] <= 0.015,
          "inlet=%.4f exit=%.4f mdot_err=%.4f p0=%.4f"
          % (fana["inlet_err"], fana["exit_err"], fana["mdot_err"],
             fana["p0_dev_mean"]))
    check("D: refined throat still crosses 1 near x = 0.5",
          fcross and fnear <= 0.05 and fsub and fsup, "near=%.4f" % fnear)
    r_mean = fana["mean_dM"] / ana["mean_dM"]
    r_max = fana["max_dM"] / ana["max_dM"]
    r_mdot = fana["mdot_err"] / max(ana["mdot_err"], 1e-30)
    r_p0 = fana["p0_dev_mean"] / ana["p0_dev_mean"]
    check("D: errors halve under refinement (first-order scheme)",
          0.35 <= r_mean <= 0.70 and 0.35 <= r_max <= 0.72
          and 0.30 <= r_mdot <= 0.77 and 0.30 <= r_p0 <= 0.75,
          "ratios mean=%.2f max=%.2f mdot=%.2f p0=%.2f"
          % (r_mean, r_max, r_mdot, r_p0))

# ---------------------------------------------------------------- E lusgs
lu_text = set_vtk(base.replace("preconditioner diagonal;",
                               "preconditioner lusgs;", 1), "lusgs.vtu")
rc, blob = run(lu_text, "lusgs")
check("E: steady + lusgs exits 0", rc == 0, "rc=%d" % rc)
lfr = check_steady_blob(blob, "E", adapt=True, local=True)
check("E: steady + lusgs converges to residualTol and echoes its preconditioner",
      len(lfr) > 0 and len(lfr) < max_iter and lfr[-1]["res"] <= res_tol
      and "steady: converged residualTol" in blob
      and "implicit preconditioner: lusgs" in blob, "iters=%d" % len(lfr))
check("E: lusgs steady needs fewer iterations than diagonal",
      len(lfr) > 0 and len(fr) > 0 and len(lfr) < len(fr),
      "lusgs=%d diagonal=%d" % (len(lfr), len(fr)))
lu_field = field(os.path.join(WORK, "lusgs.vtu"))
if lu_field and main_field:
    dr, dp, du = vtu_maxdiff(lu_field, main_field)
    check("E: lusgs and diagonal converge to the same steady fixed point",
          dr <= 1e-5 and dp <= 1e-5 and du <= 1e-5,
          "drho=%.2g dp=%.2g dU=%.2g" % (dr, dp, du))
else:
    check("E: lusgs VTK written", False)

# ---------------------------------------------------------------- F legacy path
legacy = set_vtk(open(CASE_LEGACY, encoding="utf-8").read(), "legacy.vtu")
rc, blob = run(legacy, "legacy")
check("F: legacy implicit Sod deck exits 0", rc == 0, "rc=%d" % rc)
check("F: legacy output prints only time frames, no steady/nozzle lines",
      "steady" not in blob.lower() and "nozzle" not in blob.lower()
      and re.search(r"euler start: cells 80 ", blob) is not None)
tfr = time_frames(blob)
check("F: legacy deck still reports its five backward-Euler frames",
      len(tfr) == 5, "%d frames" % len(tfr))
if tfr:
    m0, e0 = tfr[0]["mass"], tfr[0]["energy"]
    check("F: legacy frames conserve mass/energy and stay positive",
          all(abs(f["mass"] - m0) <= 1e-8 * abs(m0)
              and abs(f["energy"] - e0) <= 1e-8 * abs(e0)
              and f["pmin"] > 0.0 and f["res"] <= 1e-9 for f in tfr))
lf = field(os.path.join(WORK, "legacy.vtu"))
check("F: legacy VTK has 80 finite positive cells", lf is not None
      and lf["n"] == 80
      and all(math.isfinite(v) and v > 0.0 for v in lf["rho"])
      and all(math.isfinite(v) and v > 0.0 for v in lf["p"]))

# ---------------------------------------------------------------- G refusals
def rejects(tag, txt, needle):
    rc, blob = run(txt, "rej_" + tag)
    ok = rc != 0 and needle in blob
    check("G: %s refused" % tag, ok,
          "" if ok else "rc=%d missing %r" % (rc, needle))


steady_src = base
rejects("steady missing key",
        set_vtk(steady_src.replace("    maxIter 300;\n", "", 1), "r.vtu"),
        "compressible: steady{} must declare 'maxIter'")
rejects("steady unknown key",
        set_vtk(steady_src.replace("    maxIter 300;\n",
                                   "    maxIter 300;\n    foo 1;\n", 1), "r.vtu"),
        "compressible: unknown key 'foo' in steady{}")
rejects("steady non-boolean word",
        set_vtk(steady_src.replace("localTimeStep true;",
                                   "localTimeStep maybe;", 1), "r.vtu"),
        "compressible: steady localTimeStep must be true or false, got 'maybe'")
rejects("steady cflMin above cfl0",
        set_vtk(steady_src.replace("cflMin 0.1;", "cflMin 2.0;", 1), "r.vtu"),
        "compressible: steady needs cflMin <= cfl0 <= cflMax")
rejects("steady cflMax above implicit maxCfl",
        set_vtk(steady_src.replace("cflMax 20.0;", "cflMax 30.0;", 1), "r.vtu"),
        "compressible: steady cflMax exceeds implicit maxCfl")
rejects("steady cflGrowth not above 1",
        set_vtk(steady_src.replace("cflGrowth 1.2;", "cflGrowth 1.0;", 1),
                "r.vtu"),
        "compressible: steady cflGrowth must exceed 1")
rejects("steady cflBackoff outside (0,1)",
        set_vtk(steady_src.replace("cflBackoff 0.5;", "cflBackoff 1.0;", 1),
                "r.vtu"),
        "compressible: steady cflBackoff must lie in (0, 1)")
rejects("steady together with time",
        set_vtk(steady_src.replace("steady\n{",
                                   "time { dt 0.01; endTime 0.1; reportEvery 1; "
                                   "scheme backwardEuler; }\n\nsteady\n{", 1),
                "r.vtu"),
        "compressible: steady{} replaces time{}")
rejects("steady without implicit",
        set_vtk(drop_block(steady_src, "implicit"), "r.vtu"),
        "steady without implicit{} has no tolerances to solve to")
rejects("steady together with viscous",
        set_vtk(steady_src.replace("steady\n{",
                                   "viscous { mu 0.01; }\n\nsteady\n{", 1),
                "r.vtu"),
        "compressible: steady{} conflicts with viscous/heatFlux")
rejects("nozzle without steady",
        set_vtk(replace_block(
            steady_src, "steady",
            "time { dt 0.01; endTime 0.1; reportEvery 1; "
            "scheme backwardEuler; }"), "r.vtu"),
        "compressible: nozzle{} requires steady{}")
rejects("nozzle unknown key",
        set_vtk(steady_src.replace("nozzle\n{", "nozzle\n{\n    foo 1;", 1),
                "r.vtu"),
        "compressible: unknown key 'foo' in nozzle{}")
# non-list area: rewrite the nozzle block
noz_bad_kind = replace_block(
    steady_src, "nozzle", "nozzle\n{\n    area 0.02;\n}\n")
rejects("nozzle area not a list", set_vtk(noz_bad_kind, "r.vtu"),
        "compressible: nozzle area must be a numeric list")
rejects("nozzle area odd pair count",
        set_vtk(set_area(steady_src, "0 0.02 1"), "r.vtu"),
        "compressible: nozzle area needs at least two (x A) pairs")
rejects("nozzle area x not ascending",
        set_vtk(set_area(steady_src, "0 0.02 0 0.01"), "r.vtu"),
        "compressible: nozzle area x values must strictly ascend")
rejects("nozzle area non-positive",
        set_vtk(set_area(steady_src, "0 0.02 1 -0.01"), "r.vtu"),
        "compressible: nozzle area values must be positive")
rejects("nozzle area table short of mesh range",
        set_vtk(set_area(steady_src, "0.2 0.02 0.8 0.01"), "r.vtu"),
        "compressible: nozzle area table must span the mesh x-range")
rejects("nozzle on non-1D mesh",
        set_vtk(steady_src.replace("cells (40 1 1);", "cells (40 2 1);", 1),
                "r.vtu"),
        "compressible: nozzle{} needs a one-dimensional mesh along x")

print("")
if FAILS:
    print("FAILED %d check(s): %s" % (len(FAILS), ", ".join(FAILS)))
    sys.exit(1)
print("all %d checks passed" % PASSES)
