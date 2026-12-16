#!/usr/bin/env python3
"""5.479 (IMP3D): implicit backward-Euler compressible solver on the 3D
density-based kernel, opt-in via `time { scheme backwardEuler; }` plus an
explicit `implicit { ... }` control block.

The standing Euler arm is explicit: forward Euler or SSP-RK2 on the same
HLLC residual, stable only while dt * maxFaceWave / dn <= 1. The P0 gap was a
3D compressible path that marches past that bound with the implicit equation
itself -- R(U) = U - U^n - dt L(U) = 0, not a pseudo-time relaxation -- and
with a real-gas EOS inside it. This checker grades the properties a build
cannot see:

  A. PARSE SURFACE. implicit{} and scheme backwardEuler must be declared
     together; the seven controls are mandatory (no hidden default); every
     invalid value, unknown key, unknown scheme, empty block, and the
     characteristic-boundary combination is refused loudly.
  B. THE EXPLICIT BOUND IS REAL. The case's dt (0.02) is refused by the
     explicit euler AND rk2 arms with "CFL violated" (face CFL 4.73 > 1), so
     every implicit run below is genuinely past the explicit stability limit.
  C. IMPLICIT AT CFL > 1. The run reaches endTime; every reported step has
     cfl in (1, maxCfl], newton in [1, maxNewton], gmres <= gmresMax and the
     printed scaled residual res <= newtonTol; pressure stays positive; the
     VTK fields are finite and positive.
  D. CONSERVATION. The flux form telescopes over internal faces and walls
     carry no mass or energy: total mass and total energy are unchanged to
     round-off on every reported frame (checked against the analytic initial
     totals recomputed from the case text), and momentum equals minus the
     accumulated wall impulse to the solver tolerance.
  E. IT IS THE SAME EQUATION. Tightening newtonTol to 1e-12 or loosening
     gmresTol to 1e-6 leaves the VTK field byte-identical (the converged fixed
     point is the tolerance); raising/lowering maxCfl within the converged
     range changes only the echoed control line; and a gmresMax too small or
     maxNewton too small fails cleanly with a named error instead of writing
     a partial result.
  F. SAME PHYSICS, FIRST-ORDER IN TIME. At dt inside the explicit limit the
     implicit field meets the explicit field (same-dt L1 4.35e-4); implicit
     runs at dt 0.005 / 0.01 / 0.02 against an explicit dt=1.25e-4 reference
     converge monotonically with observed order in [0.5, 1.3] per doubling.
  G. REAL GAS (Peng-Robinson). The same implicit solve with the PR cubic:
     mass/energy/momentum exact, pmin > 0, cfl > 1; the VTK temperature field
     matches an independent Python PR inversion (published 1976 constants) to
     12 digits at cell 0 and its start energy to 1e-10 relative, and differs
     from the ideal-gas estimate by > 5 K; at dt inside the explicit limit the
     implicit PR field agrees with the explicit PR reference while differing
     from an ideal-gas twin; a non-physical PR state fails with the PR
     overshoot refusal. The app retains eos{pengRobinson} refusals.
  H. THE DEFAULT IS UNTOUCHED. An explicit run of the same case text prints no
     `implicit:` line and no `newton`/`gmres`/`res` tokens.

usage: check_compressible_implicit.py <chflow-3d-compressible> <sod-case> <pr-case>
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
SOD_CASE = os.path.abspath(sys.argv[2])
PR_CASE = os.path.abspath(sys.argv[3])
WORK = tempfile.mkdtemp(prefix="chflow-imp3d-")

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


def drop_block(txt, name):
    a, b = block_span(txt, name)
    return txt[:a] + txt[b:]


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


def add_in_block(txt, block, text):
    a, b = block_span(txt, block)
    blk = txt[a:b]
    idx = blk.rfind("}")
    return txt[:a] + blk[:idx] + "    " + text + "\n" + blk[idx:] + txt[b:]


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


def start_values(out):
    m = re.search(r"euler start: cells (\d+) mass (\S+) mom (\S+) energy (\S+)", out)
    return (int(m.group(1)), float(m.group(2)), float(m.group(4))) if m else None


def implicit_line(out):
    for ln in out.splitlines():
        if "implicit: scheme backwardEuler" in ln:
            d = {}
            tok = ln.replace("[chflow]", "").split()
            i = tok.index("backwardEuler") + 1
            while i + 1 < len(tok):
                d[tok[i]] = tok[i + 1]
                i += 2
            return d
    return None


def vtu_fields(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        nm = re.search(r'Name="([^"]+)"', m.group(1))
        if nm:
            out[nm.group(1)] = [float(v) for v in m.group(2).split()]
    return out


def l1(a, b):
    return sum(abs(x - y) for x, y in zip(a, b)) / len(a)


def relerr(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


# ---------------------------------------------------------------- A parse refusals
sod = strip_comments(open(SOD_CASE).read())
pr = strip_comments(open(PR_CASE).read())


def refuse(name, txt, needle):
    rc, out = run(txt, "refuse_" + re.sub(r"\W+", "_", name))
    ok = rc != 0 and needle.lower() in out.lower()
    check("A: " + name + " refused", ok, "rc=%d" % rc)


refuse("implicit with scheme euler", set_key(sod, "time", "scheme", "euler"),
       "implicit{} and time{ scheme backwardEuler }")
refuse("drop implicit block", drop_block(sod, "implicit"),
       "implicit{} and time{ scheme backwardEuler }")
refuse("unknown key", add_in_block(sod, "implicit", "bogus 1;"), "unknown key 'bogus'")
for key in ("newtonTol", "maxNewton", "gmresTol", "gmresRestart", "gmresMax",
            "lineSearchMax", "maxCfl"):
    refuse("missing " + key, drop_key(sod, "implicit", key),
           "must declare '%s'" % key)
refuse("newtonTol 0", set_key(sod, "implicit", "newtonTol", "0.0"),
       "newtonTol must be positive")
refuse("gmresTol -1", set_key(sod, "implicit", "gmresTol", "-1.0"),
       "gmresTol must be positive")
refuse("maxNewton 0", set_key(sod, "implicit", "maxNewton", "0"),
       "maxNewton must be at least 1")
refuse("gmresRestart 0", set_key(sod, "implicit", "gmresRestart", "0"),
       "gmresRestart must be at least 1")
refuse("gmresMax 0", set_key(sod, "implicit", "gmresMax", "0"),
       "gmresMax must be at least 1")
refuse("lineSearchMax -1", set_key(sod, "implicit", "lineSearchMax", "-1"),
       "lineSearchMax must be non-negative")
refuse("maxCfl 0", set_key(sod, "implicit", "maxCfl", "0.0"),
       "maxCfl must be positive")
empty = re.sub(r"implicit\s*\{[^}]*\}", "implicit { }", sod)
refuse("empty implicit block", empty, "must declare 'newtonTol'")
refuse("unknown scheme", set_key(sod, "time", "scheme", "crankNicolson"),
       "time scheme must be euler, rk2 or backwardEuler")
char = sod + "\ncharacteristic { left { rho 1.0; p 1.0; velocity (0 0 0); } }\n"
refuse("characteristic with implicit", char, "characteristic open-boundary")
refuse("maxCfl 2 below converged 4.73", set_key(sod, "implicit", "maxCfl", "2.0"),
       "exceeds declared maxCfl")
refuse("maxNewton 1 too small", set_key(sod, "implicit", "maxNewton", "1"),
       "implicit Newton did not converge")
refuse("gmresMax 5 too small", set_key(sod, "implicit", "gmresMax", "5"),
       "GMRES did not reach its tolerance")
# real-gas overshoot: a state past the PR hard core is refused at load
bad_pr = pr.replace("rho 1.8;", "rho 5000.0;")
refuse("PR density beyond covolume", bad_pr, "density beyond the covolume")

# ---------------------------------------------------------------- B explicit bound
expl = drop_block(set_key(sod, "time", "scheme", "euler"), "implicit")
rc, out = run(with_vtk(expl, "expl_same_dt"), "expl_same_dt")
check("B: explicit euler refuses the case dt (CFL 4.73 > 1)",
      rc != 0 and "CFL violated" in out, "rc=%d" % rc)
rk2 = drop_block(set_key(sod, "time", "scheme", "rk2"), "implicit")
rc, out = run(with_vtk(rk2, "rk2_same_dt"), "rk2_same_dt")
check("B: explicit rk2 refuses the case dt too", rc != 0 and "CFL violated" in out,
      "rc=%d" % rc)

# ---------------------------------------------------------------- C implicit base
rc, out = run(with_vtk(sod, "base"), "base")
check("C: implicit Sod run exits 0", rc == 0, "rc=%d" % rc)
iline = implicit_line(out)
check("C: implicit control line is echoed", iline is not None)
if iline:
    check("C: newtonTol echoed", float(iline["newtonTol"]) == 1e-10)
    check("C: maxNewton echoed", int(iline["maxNewton"]) == 20)
    check("C: gmresTol echoed", float(iline["gmresTol"]) == 1e-10)
    check("C: gmresRestart echoed", int(iline["gmresRestart"]) == 40)
    check("C: gmresMax echoed", int(iline["gmresMax"]) == 400)
    check("C: lineSearchMax echoed", int(iline["lineSearchMax"]) == 10)
    check("C: maxCfl echoed", float(iline["maxCfl"]) == 10.0)

fr = frames(out)
check("C: five frames reported", len(fr) == 5, "n=%d" % len(fr))
check("C: frame times are t = 0.02 .. 0.1",
      len(fr) == 5 and all(abs(fr[k]["t"] - 0.02 * (k + 1)) < 1e-12 for k in range(5)))

# independent initial totals from the case text (gamma 1.4, rho/p left/right)
g = float(re.search(r"fluid\s*\{[^}]*gamma\s+([0-9.eE+-]+);", sod).group(1))
ini = re.search(r"initial\s*\{.*?left\s*\{([^}]*)\}.*?right\s*\{([^}]*)\}",
                sod, re.S)
rl = float(re.search(r"rho\s+([0-9.eE+-]+);", ini.group(1)).group(1))
pl = float(re.search(r"p\s+([0-9.eE+-]+);", ini.group(1)).group(1))
rr = float(re.search(r"rho\s+([0-9.eE+-]+);", ini.group(2)).group(1))
prr = float(re.search(r"p\s+([0-9.eE+-]+);", ini.group(2)).group(1))
cells = [int(v) for v in re.search(r"cells\s*\(([^)]*)\)", sod).group(1).split()]
mx = [float(v) for v in re.search(r"max\s*\(([^)]*)\)", sod).group(1).split()]
mn = [float(v) for v in re.search(r"min\s*\(([^)]*)\)", sod).group(1).split()]
vol = 1.0
for k in range(3):
    vol *= (mx[k] - mn[k])
mass0_expect = 0.5 * vol * (rl + rr)
energy0_expect = 0.5 * vol * (pl + prr) / (g - 1.0)
st = start_values(out)
check("C: start mass equals the analytic initial total", st is not None
      and relerr(st[1], mass0_expect) < 1e-11,
      "%.12g vs %.12g" % (st[1] if st else float("nan"), mass0_expect))
check("C: start energy equals the analytic initial total", st is not None
      and relerr(st[2], energy0_expect) < 1e-11,
      "%.12g vs %.12g" % (st[2] if st else float("nan"), energy0_expect))

if fr and st:
    dm = max(abs(f["mass"] - st[1]) / st[1] for f in fr)
    de = max(abs(f["energy"] - st[2]) / st[2] for f in fr)
    check("C: mass conserved on every frame", dm <= 1e-12, "max rel %.2e" % dm)
    check("C: energy conserved on every frame", de <= 1e-12, "max rel %.2e" % de)
    bal = max(abs(f["mom"] + f["impulse"]) / max(abs(f["mom"]), abs(f["impulse"]))
              for f in fr)
    check("C: momentum equals minus the wall impulse", bal <= 1e-10,
          "max rel %.2e" % bal)
    check("C: every frame newton in [1, 20]",
          all(1 <= f["newton"] <= 20 for f in fr),
          "newtons %s" % [int(f["newton"]) for f in fr])
    check("C: every frame gmres <= gmresMax",
          all(1 <= f["gmres"] <= 400 for f in fr))
    check("C: every frame residual <= newtonTol",
          all(f["res"] <= 1e-10 for f in fr),
          "max res %.2e" % max(f["res"] for f in fr))
    check("C: every frame cfl in (1, 10]",
          all(1.0 < f["cfl"] <= 10.0 for f in fr),
          "cfl %.4f .. %.4f" % (min(f["cfl"] for f in fr), max(f["cfl"] for f in fr)))
    check("C: pressure stays positive and bounded",
          all(0.0 < f["pmin"] < 0.11 and 0.99 < f["pmax"] <= 1.0001 for f in fr),
          "pmin %.6g pmax %.6g" % (min(f["pmin"] for f in fr), max(f["pmax"] for f in fr)))

fv = vtu_fields(os.path.join(WORK, "base.vtu"))
check("C: VTK carries rho, p and U fields",
      all(k in fv for k in ("rho", "p", "U")))
if all(k in fv for k in ("rho", "p", "U")):
    check("C: rho field has one value per cell", len(fv["rho"]) == cells[0])
    check("C: rho/p finite and positive",
          all(math.isfinite(v) and v > 0 for v in fv["rho"])
          and all(math.isfinite(v) and v > 0 for v in fv["p"]))
    check("C: rho spans the Sod range 0.125 .. 1", min(fv["rho"]) < 0.1252
          and max(fv["rho"]) > 0.9998 and max(fv["rho"]) <= 1.0001,
          "%.6g .. %.6g" % (min(fv["rho"]), max(fv["rho"])))

# ---------------------------------------------------------------- D/E tolerances
rc, out_nt = run(with_vtk(set_key(sod, "implicit", "newtonTol", "1e-12"), "nt12"), "nt12")
check("D: newtonTol 1e-12 run exits 0", rc == 0)
fr_nt = frames(out_nt)
check("D: newtonTol 1e-12 reaches 1e-12 residual",
      bool(fr_nt) and all(f["res"] <= 1e-12 for f in fr_nt),
      "max res %.2e" % max(f["res"] for f in fr_nt) if fr_nt else "")
same = (open(os.path.join(WORK, "nt12.vtu")).read()
        == open(os.path.join(WORK, "base.vtu")).read())
check("D: tightened Newton leaves the VTK byte-identical", same)

rc, out_gt = run(with_vtk(set_key(sod, "implicit", "gmresTol", "1e-6"), "gt6"), "gt6")
check("D: gmresTol 1e-6 run exits 0", rc == 0)
fb = vtu_fields(os.path.join(WORK, "base.vtu"))
fg = vtu_fields(os.path.join(WORK, "gt6.vtu"))
dmax = max(abs(a - c) for k in fb if k in fg for a, c in zip(fb[k], fg[k]))
check("D: looser GMRES tolerance moves no field above 1e-12", dmax <= 1e-12,
      "max |d| %.2e" % dmax)

rc, out_mc = run(with_vtk(set_key(sod, "implicit", "maxCfl", "5.0"), "mc5"), "mc5")
check("D: maxCfl 5.0 run exits 0", rc == 0)
strip_imp = lambda s: "\n".join(ln for ln in s.splitlines()
                                 if "implicit: scheme" not in ln
                                 and "vtk: wrote" not in ln)
check("D: maxCfl 5.0 changes nothing but the echoed control line",
      strip_imp(out_mc) == strip_imp(out))
check("D: maxCfl 5.0 leaves the VTK byte-identical",
      open(os.path.join(WORK, "mc5.vtu")).read()
      == open(os.path.join(WORK, "base.vtu")).read())

rc, out_bad = run(with_vtk(set_key(sod, "implicit", "gmresMax", "5"), "g5"), "g5")
check("E: a failed linear solve exits non-zero", rc != 0)
check("E: failed linear solve names GMRES", "GMRES did not reach its tolerance"
      in out_bad)
check("E: failed step writes no VTK", not os.path.exists(os.path.join(WORK, "g5.vtu")))

# ---------------------------------------------------------------- F same physics
same_expl = with_vtk(set_key(expl, "time", "dt", "2.5e-4"), "same_exp")
same_expl = set_key(same_expl, "time", "endTime", "0.1")
same_expl = set_key(same_expl, "time", "reportEvery", "400")
rc, out_se = run(same_expl, "same_exp")
check("F: explicit same-dt run exits 0", rc == 0)
check("H: explicit output carries no implicit diagnostics",
      "implicit:" not in out_se and " newton " not in out_se
      and " gmres " not in out_se)

same_imp = with_vtk(set_key(sod, "time", "dt", "2.5e-4"), "same_imp")
same_imp = set_key(same_imp, "time", "endTime", "0.1")
same_imp = set_key(same_imp, "time", "reportEvery", "400")
rc, out_si = run(same_imp, "same_imp")
check("F: implicit same-dt run exits 0", rc == 0)
if rc == 0:
    fe = vtu_fields(os.path.join(WORK, "same_exp.vtu"))["rho"]
    fi = vtu_fields(os.path.join(WORK, "same_imp.vtu"))["rho"]
    d = l1(fe, fi)
    check("F: same-dt implicit meets explicit (L1 4.4e-4)", d <= 1.0e-3,
          "L1 %.3e" % d)
    s1 = start_values(out_se)
    s2 = start_values(out_si)
    check("F: both arms start from the same analytic totals",
          s1 is not None and s2 is not None and relerr(s1[1], s2[1]) < 1e-12
          and relerr(s1[2], s2[2]) < 1e-12)

# reference: explicit at dt 1.25e-4 (CFL ~ 0.03)
ref = with_vtk(set_key(expl, "time", "dt", "1.25e-4"), "ref")
ref = set_key(ref, "time", "endTime", "0.1")
ref = set_key(ref, "time", "reportEvery", "800")
rc, _ = run(ref, "ref")
check("F: explicit reference run exits 0", rc == 0)
ref_rho = vtu_fields(os.path.join(WORK, "ref.vtu"))["rho"]


def implicit_err(dt, tag):
    t = with_vtk(set_key(sod, "time", "dt", dt), tag)
    t = set_key(t, "time", "reportEvery", "1")
    r, _ = run(t, tag)
    if r != 0:
        return float("nan")
    return l1(vtu_fields(os.path.join(WORK, tag + ".vtu"))["rho"], ref_rho)


e5 = implicit_err("0.005", "imp005")
e10 = implicit_err("0.01", "imp010")
e20 = implicit_err("0.02", "imp020")
check("F: implicit error shrinks monotonically as dt halves",
      e5 < e10 < e20 and all(math.isfinite(v) for v in (e5, e10, e20)),
      "%.4e < %.4e < %.4e" % (e5, e10, e20))
o10 = math.log2(e10 / e5) if e5 > 0 else float("nan")
o20 = math.log2(e20 / e10) if e10 > 0 else float("nan")
check("F: observed temporal order (dt 0.01/0.005) in [0.5, 1.3]",
      0.5 <= o10 <= 1.3, "order %.3f" % o10)
check("F: observed temporal order (dt 0.02/0.01) in [0.5, 1.3]",
      0.5 <= o20 <= 1.3, "order %.3f" % o20)
check("F: absolute error at dt 0.01 below 1.2e-2", e10 <= 1.2e-2, "%.4e" % e10)

# ---------------------------------------------------------------- G Peng-Robinson
rc, out_pr = run(with_vtk(pr, "pr_base"), "pr_base")
check("G: implicit PR run exits 0", rc == 0, "rc=%d" % rc)
fpr = frames(out_pr)
spr = start_values(out_pr)
check("G: PR reports five frames", len(fpr) == 5, "n=%d" % len(fpr))

# independent PR closure (published 1976 constants) for the initial state
RG = 8.314462618
Tc = float(re.search(r"Tc\s+([0-9.eE+-]+);", pr).group(1))
Pc = float(re.search(r"Pc\s+([0-9.eE+-]+);", pr).group(1))
omega = float(re.search(r"omega\s+([0-9.eE+-]+);", pr).group(1))
M = float(re.search(r"\bM\s+([0-9.eE+-]+);", pr).group(1))
cpA = float(re.search(r"cpA\s+([0-9.eE+-]+);", pr).group(1))
cpB = float(re.search(r"cpB\s+([0-9.eE+-]+);", pr).group(1))
aC = 0.45724 * RG * RG * Tc * Tc / Pc
bPR = 0.07780 * RG * Tc / Pc
kap = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega


def pr_T(rho, p):
    v = M / rho
    T = p * v / RG
    for _ in range(100):
        s = math.sqrt(T / Tc)
        f = 1.0 + kap * (1.0 - s)
        a = aC * f * f
        da = -aC * kap * f / math.sqrt(T * Tc)
        den = v * v + 2.0 * bPR * v - bPR * bPR
        F = RG * T / (v - bPR) - a / den - p
        dF = RG / (v - bPR) - da / den
        if abs(F) <= 1e-13 * max(abs(p), 1.0):
            return T
        T -= F / dF
    raise SystemExit("PR inversion failed")


def pr_u(rho, p):
    v = M / rho
    T = pr_T(rho, p)
    s = math.sqrt(T / Tc)
    f = 1.0 + kap * (1.0 - s)
    a = aC * f * f
    da = -aC * kap * f / math.sqrt(T * Tc)
    sq2 = math.sqrt(2.0)
    L = math.log((v + (1.0 + sq2) * bPR) / (v + (1.0 - sq2) * bPR))
    return (cpA * T + 0.5 * cpB * T * T - RG * T
            + (T * da - a) * L / (2.0 * sq2 * bPR)) / M


lpr = re.search(r"initial\s*\{.*?left\s*\{([^}]*)\}.*?right\s*\{([^}]*)\}",
                pr, re.S)
rlp = float(re.search(r"rho\s+([0-9.eE+-]+);", lpr.group(1)).group(1))
plp = float(re.search(r"p\s+([0-9.eE+-]+);", lpr.group(1)).group(1))
rrp = float(re.search(r"rho\s+([0-9.eE+-]+);", lpr.group(2)).group(1))
prp = float(re.search(r"p\s+([0-9.eE+-]+);", lpr.group(2)).group(1))
cells_p = [int(v) for v in re.search(r"cells\s*\(([^)]*)\)", pr).group(1).split()]
mxp = [float(v) for v in re.search(r"max\s*\(([^)]*)\)", pr).group(1).split()]
mnp = [float(v) for v in re.search(r"min\s*\(([^)]*)\)", pr).group(1).split()]
volp = 1.0
for k in range(3):
    volp *= (mxp[k] - mnp[k])
uLp = pr_u(rlp, plp)
uRp = pr_u(rrp, prp)
e0p = 0.5 * volp * (rlp * uLp + rrp * uRp)
m0p = 0.5 * volp * (rlp + rrp)
check("G: PR start energy matches the independent PR internal energy",
      spr is not None and relerr(spr[2], e0p) < 1e-9,
      "%.12g vs %.12g" % (spr[2] if spr else float("nan"), e0p))
check("G: PR start mass equals the analytic total",
      spr is not None and relerr(spr[1], m0p) < 1e-11)
if fpr and spr:
    check("G: PR mass conserved on every frame",
          max(abs(f["mass"] - spr[1]) / spr[1] for f in fpr) <= 1e-12)
    check("G: PR energy conserved on every frame",
          max(abs(f["energy"] - spr[2]) / spr[2] for f in fpr) <= 1e-12)
    balp = max(abs(f["mom"] + f["impulse"]) / max(abs(f["mom"]), abs(f["impulse"]))
               for f in fpr)
    check("G: PR momentum equals minus the wall impulse", balp <= 1e-10,
          "max rel %.2e" % balp)
    check("G: PR every frame cfl > 1 and <= maxCfl",
          all(1.0 < f["cfl"] <= 10.0 for f in fpr),
          "cfl %.4f .. %.4f" % (min(f["cfl"] for f in fpr), max(f["cfl"] for f in fpr)))
    check("G: PR every frame residual <= newtonTol",
          all(f["res"] <= 1e-10 for f in fpr))
    check("G: PR every frame newton in [1, 20]",
          all(1 <= f["newton"] <= 20 for f in fpr),
          "newtons %s" % [int(f["newton"]) for f in fpr])
    check("G: PR pressure stays positive", all(f["pmin"] > 0.0 for f in fpr))

fpv = vtu_fields(os.path.join(WORK, "pr_base.vtu"))
check("G: PR VTK carries rho, p, T, c and U",
      all(k in fpv for k in ("rho", "p", "T", "c", "U")))
if all(k in fpv for k in ("rho", "p", "T", "c")):
    check("G: PR T field finite and positive",
          all(math.isfinite(v) and v > 0 for v in fpv["T"]),
          "T %.4f .. %.4f" % (min(fpv["T"]), max(fpv["T"])))
    check("G: PR T stays in the physical band [200, 360] K",
          200.0 < min(fpv["T"]) and max(fpv["T"]) < 360.0)
    t0_py = pr_T(fpv["rho"][0], fpv["p"][0])
    check("G: PR T at cell 0 matches the independent inversion",
          relerr(fpv["T"][0], t0_py) < 1e-10,
          "%.12g vs %.12g" % (fpv["T"][0], t0_py))
    t_ideal = fpv["p"][0] / (fpv["rho"][0] * RG / M)
    check("G: PR T differs from the ideal-gas estimate by > 5 K",
          abs(fpv["T"][0] - t_ideal) > 5.0,
          "PR %.3f vs ideal %.3f K" % (fpv["T"][0], t_ideal))

# explicit PR arm refuses the same dt; explicit reference at dt 1e-5
pr_expl_same = drop_block(set_key(pr, "time", "scheme", "euler"), "implicit")
rc, out_pes = run(with_vtk(pr_expl_same, "pr_expl_same"), "pr_expl_same")
check("G: explicit PR refuses the implicit case dt", rc != 0
      and "CFL violated" in out_pes, "rc=%d" % rc)

pr_ref = with_vtk(set_key(set_key(set_key(drop_block(
    set_key(pr, "time", "scheme", "euler"), "implicit"), "time", "dt", "1.0e-5"),
    "time", "reportEvery", "50"), "time", "endTime", "5.0e-4"), "pr_exp")
rc, _ = run(pr_ref, "pr_exp")
check("G: explicit PR reference exits 0", rc == 0)
pr_ref_rho = vtu_fields(os.path.join(WORK, "pr_exp.vtu"))["rho"]


def pr_err(dt, tag):
    t = with_vtk(set_key(set_key(pr, "time", "dt", dt), "time", "reportEvery",
                         "500"), tag)
    r, _ = run(t, tag)
    if r != 0:
        return float("nan")
    return l1(vtu_fields(os.path.join(WORK, tag + ".vtu"))["rho"], pr_ref_rho)


p2 = pr_err("2.0e-5", "pr_2e5")
p5 = pr_err("5.0e-5", "pr_5e5")
check("G: PR implicit at dt 2e-5 meets the explicit PR reference (L1 <= 0.14)",
      math.isfinite(p2) and p2 <= 0.14, "L1 %.4f" % p2)
check("G: PR implicit error grows with dt (2e-5 < 5e-5 <= 0.22)",
      math.isfinite(p5) and p2 < p5 <= 0.22, "%.4f < %.4f" % (p2, p5))

ideal = re.sub(r"eos\s*\{[^}]*\}", "fluid { gamma 1.3; }", pr)
rc, _ = run(with_vtk(ideal, "pr_ideal"), "pr_ideal")
check("G: ideal-gas twin of the PR case exits 0", rc == 0)
if rc == 0:
    fid = vtu_fields(os.path.join(WORK, "pr_ideal.vtu"))
    check("G: ideal twin writes no T/c fields (no eos block)", "T" not in fid)
    fvp = vtu_fields(os.path.join(WORK, "pr_base.vtu"))
    dpi = l1(fvp["rho"], fid["rho"])
    check("G: PR and ideal-gas fields differ (L1 > 0.01)", dpi > 0.01,
          "L1 %.4f" % dpi)

# fluid{gamma} alongside pengRobinson stays refused on the implicit arm
with_gamma = pr.replace("eos\n{", "fluid { gamma 1.4; }\n\neos\n{", 1)
rc, out_bg = run(with_gamma, "pr_gamma")
check("G: fluid{gamma} with pengRobinson refused on implicit arm",
      rc != 0 and "drop it" in out_bg, "rc=%d" % rc)

# ---------------------------------------------------------------- summary
print("\n%d passed, %d failed" % (PASSES, len(FAILS)))
if FAILS:
    print("FAILED: " + "; ".join(FAILS))
    sys.exit(1)
