#!/usr/bin/env python3
"""5.493: verify the Euler-Euler Antal wall-lubrication closure.

The checker derives every arm from cases/3dEulerEulerWall/case.dict by
rewriting blocks in its tmp directory, runs the app, and re-derives the step
in closed form without trusting the solver:

  * uniform-slip equal-density column with a single west wall at x = min_x:
    the probe cell at the box-centre x sees the wall plane distance
    y_w = x_probe - min_x, wall-parallel slip = (0, slip_y, slip_z),
    Antal coefficient C_WL = max(0, Cw1 + Cw2 d / y_w) and the gas force
      F_x = C_WL alphaG rhoL |slip_par|^2 / d  (away from the wall),
    applied equal-and-opposite to the liquid through the drag pair:
      gR_G = UG0 + dt F / m_G,  gR_L = UL0 - dt F / m_L,
      UG' = ((1+b) gR_G + a gR_L)/D, UL' = (b gR_G + (1+a) gR_L)/D
    with a = K dt/m_G, b = K dt/m_L, D = 1+a+b. The probe velocities
    (including the z drag components) match to 1e-5 relative (implicit
    diffusion across the x-neighbour jumps is the O(1e-6) residual),
    the mixture momentum is conserved, p stays zero and alpha/masses do not
    move on the first step;
  * coefficient arm (Cw1 0, Cw2 0.1): force exactly 4x the base arm;
  * clamp arm (d = 0.005, y_w = 0.05 > 5 d): C_WL clamps to zero, transverse
    velocity stays zero while the z drag pair is unchanged;
  * distance arm (one x-cell, domain x in [0, 0.04]): y_w = 0.02 changes
    C_WL to 0.04 and the closed form follows the geometry rewrite;
  * defaults arm: omitting Cw1/Cw2 reproduces the base stdout byte-for-byte;
  * absent block vs model none: identical stdout without the lift suffix;
  * refusals: unknown model, missing / non-positive diameter, and antal with
    no declared wall patch.

usage: check_3d_euler_euler_wall.py <binary> <wall_case.dict> <tmpdir>
"""
import math
import os
import re
import subprocess
import sys

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
nchecks = [0]


def check(cond, msg):
    nchecks[0] += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel, abs_=0.0):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def scalar_in(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", text)
    if not m:
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))


def vec_in(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)\s*;", text)
    if not m:
        raise RuntimeError("no vector " + key)
    return [float(x) for x in m.group(1).split()]


def block_body(text, name):
    m = re.search(r"\b" + name + r"\s*\{", text)
    if not m:
        raise RuntimeError("missing block " + name)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i + 1:j]
    raise RuntimeError("unclosed block " + name)


def replace_block(text, name, body):
    m = re.search(r"\b" + name + r"\s*\{", text)
    if not m:
        raise RuntimeError("missing block " + name)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:m.start()] + name + "\n{\n" + body + "\n}" + text[j + 1:]
    raise RuntimeError("unclosed block " + name)


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz (" + NUM +
    r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM + r") massL (" +
    NUM + r") cont (" + NUM + r") alphaCent (" + NUM + r")")
SUF_RE = re.compile(
    r" UGx (" + NUM + r") UGy (" + NUM + r") ULx (" + NUM + r") ULy (" + NUM + r")")


def run(binary, text, tmpdir, tag):
    path = os.path.join(tmpdir, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([binary, path], capture_output=True, text=True, cwd=tmpdir)
    return r, path


def frames(stdout):
    out = []
    for line in stdout.splitlines():
        m = EE_RE.search(line)
        if m:
            f = {"t": float(m.group(1)), "amax": float(m.group(2)),
                 "ugz": float(m.group(3)), "ulz": float(m.group(4)),
                 "dpdz": float(m.group(5)), "amin": float(m.group(6)),
                 "massG": float(m.group(7)), "massL": float(m.group(8)),
                 "cont": float(m.group(9)), "suffix": False}
            s = SUF_RE.search(line)
            if s:
                f["ugx"] = float(s.group(1))
                f["ugy"] = float(s.group(2))
                f["ulx"] = float(s.group(3))
                f["uly"] = float(s.group(4))
                f["suffix"] = True
            out.append(f)
    return out


def parse_case(text):
    geo = block_body(text, "block")
    p = {"mn": vec_in(geo, "min"), "mx": vec_in(geo, "max"),
         "cells": [int(v) for v in vec_in(geo, "cells")]}
    fl = block_body(text, "fluid")
    p["rhoG"] = scalar_in(fl, "rhoG")
    p["rhoL"] = scalar_in(fl, "rhoL")
    fd = block_body(text, "fields")
    p["aG"] = scalar_in(fd, "alphaG0")
    p["UG0"] = vec_in(fd, "UG")
    p["UL0"] = vec_in(fd, "UL")
    p["beta"] = scalar_in(block_body(text, "drag"), "beta")
    rd = block_body(text, "run")
    p["dt"] = scalar_in(rd, "dt")
    p["steps"] = int(scalar_in(rd, "steps"))
    wl = block_body(text, "wallLubrication")
    p["model"] = re.search(r"\bmodel\s+([A-Za-z0-9_]+)\s*;", wl).group(1)
    p["diameter"] = scalar_in(wl, "diameter") if re.search(r"\bdiameter\b", wl) else 0.0
    p["Cw1"] = scalar_in(wl, "Cw1") if re.search(r"\bCw1\b", wl) else -0.01
    p["Cw2"] = scalar_in(wl, "Cw2") if re.search(r"\bCw2\b", wl) else 0.05
    return p


def predict(p, x_probe):
    """Closed-form step-1 probe state for the west-wall column."""
    rhoG, rhoL = p["rhoG"], p["rhoL"]
    aG = p["aG"]
    mG = aG * rhoG
    mL = (1.0 - aG) * rhoL
    minx = p["mn"][0]
    yw = x_probe - minx  # west wall plane at x = min_x
    slip = [p["UL0"][i] - p["UG0"][i] for i in range(3)]
    # wall-parallel slip removes the x (normal) component
    par2 = slip[1] * slip[1] + slip[2] * slip[2]
    cwl = max(0.0, p["Cw1"] + p["Cw2"] * p["diameter"] / yw)
    fx = cwl * aG * rhoL * par2 / p["diameter"]
    dt = p["dt"]
    Kdt = p["beta"] * dt
    gRG = [p["UG0"][0] + dt * fx / mG, p["UG0"][1], p["UG0"][2]]
    gRL = [p["UL0"][0] - dt * fx / mL, p["UL0"][1], p["UL0"][2]]
    a = Kdt / mG
    b = Kdt / mL
    D = 1.0 + a + b
    ug = [((1.0 + b) * gRG[i] + a * gRL[i]) / D for i in range(3)]
    ul = [(b * gRG[i] + (1.0 + a) * gRL[i]) / D for i in range(3)]
    return ug, ul, {"cwl": cwl, "fx": fx, "yw": yw, "par2": par2}


def common_checks(fr, tag):
    check(len(fr) >= 2, tag + ": no EE frames")
    if not fr:
        return
    m0, l0 = fr[0]["massG"], fr[0]["massL"]
    for i, f in enumerate(fr):
        check(-1e-13 <= f["amin"] and f["amax"] <= 1.0 + 1e-13,
              "%s frame %d: alphaG outside [0,1]: [%g, %g]"
              % (tag, i, f["amin"], f["amax"]))
        check(abs(f["massG"] - m0) <= 1e-10 * max(abs(m0), 1e-300)
              and abs(f["massL"] - l0) <= 1e-10 * max(abs(l0), 1e-300),
              "%s frame %d: phase mass moved" % (tag, i))


def check_arm(tag, text, tol=1e-5, abs_tol=1e-9):
    p = parse_case(text)
    check(p["cells"][0] % 2 == 1,
          "%s: probe requires an odd x cell count" % tag)
    x_probe = 0.5 * (p["mn"][0] + p["mx"][0])
    r, _ = run(BINARY, text, TMP, tag)
    check(r.returncode == 0, "%s returned %d: %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-300:]))
    fr = frames(r.stdout)
    common_checks(fr, tag)
    check(len(fr) == p["steps"] + 1, "%s: %d frames != steps+1" % (tag, len(fr)))
    for f in fr:
        check(f["suffix"], "%s: wall-active report lacks the probe suffix" % tag)
    if len(fr) != p["steps"] + 1 or not fr[-1]["suffix"]:
        return None
    f = fr[-1]
    check(abs(f["dpdz"]) <= 1e-12,
          "%s: equal-density wall arm must keep p=0 (dpdz %g)" % (tag, f["dpdz"]))
    check(abs(f["cont"]) <= 1e-6, "%s: continuity error %g" % (tag, f["cont"]))
    check(close(f["amax"], p["aG"], 1e-10, 1e-13)
          and close(f["amin"], p["aG"], 1e-10, 1e-13),
          "%s: alphaG moved on the first step" % tag)
    ug, ul, diag = predict(p, x_probe)
    got = {"ugx": f["ugx"], "ugy": f["ugy"], "ugz": f["ugz"],
           "ulx": f["ulx"], "uly": f["uly"], "ulz": f["ulz"]}
    want = {"ugx": ug[0], "ugy": ug[1], "ugz": ug[2],
            "ulx": ul[0], "uly": ul[1], "ulz": ul[2]}
    for key in got:
        check(close(got[key], want[key], tol, abs_tol),
              "%s: probe %s %g != closed form %g" % (tag, key, got[key], want[key]))
    # wall force direction: gas pushed away from the west wall (+x), liquid
    # opposite, equal-and-opposite mixture momentum when rhoG == rhoL
    if diag["fx"] > 0:
        check(f["ugx"] > 0.0 and f["ulx"] < 0.0,
              "%s: wall force direction wrong (UGx %g, ULx %g)"
              % (tag, f["ugx"], f["ulx"]))
        mG = p["aG"] * p["rhoG"]
        mL = (1.0 - p["aG"]) * p["rhoL"]
        res = abs(mG * f["ugx"] + mL * f["ulx"])
        scale = max(mG * abs(f["ugx"]) + mL * abs(f["ulx"]), 1e-12)
        check(res <= 1e-5 * scale,
              "%s: wall pair mixture momentum residual %g (scale %g)"
              % (tag, res, scale))
    return f, diag


if len(sys.argv) != 4:
    raise SystemExit("usage: check_3d_euler_euler_wall.py <binary> "
                     "<wall_case.dict> <tmpdir>")
BINARY, CASE, TMP = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(TMP, exist_ok=True)
BASE = open(CASE).read()

# ---- A: base Antal arm ----------------------------------------------------
res = check_arm("wallBase", BASE)
if res:
    f, diag = res
    check(diag["cwl"] > 0 and diag["fx"] > 0, "wallBase: expected a positive force")
    check(abs(diag["yw"] - 0.05) < 1e-12, "wallBase: probe wall distance %g" % diag["yw"])
    base_ugx = f["ugx"]

# ---- B: Cw coefficient override -> 4x force -------------------------------
txt = replace_block(BASE, "wallLubrication",
                    "model antal;\n    diameter 0.02;\n    Cw1 0.0;\n    Cw2 0.1;")
res_b = check_arm("wallCw", txt)
if res and res_b:
    fb, diag_b = res_b
    check(abs(diag_b["cwl"] - 0.04) < 1e-12,
          "wallCw: C_WL %g != 0.04" % diag_b["cwl"])
    check(close(fb["ugx"], 4.0 * base_ugx, 1e-4, 1e-9),
          "wallCw: UGx %g != 4x base %g" % (fb["ugx"], base_ugx))

# ---- C: clamp arm: y_w > 5 d -> C_WL = 0 -> no transverse velocity -------
txt = BASE.replace("diameter 0.02;", "diameter 0.005;")
r, _ = run(BINARY, txt, TMP, "wallClamp")
check(r.returncode == 0, "wallClamp returned %d" % r.returncode)
fr = frames(r.stdout)
common_checks(fr, "wallClamp")
if len(fr) == 2 and fr[-1]["suffix"]:
    f = fr[-1]
    check(abs(f["ugx"]) <= 1e-10 and abs(f["ulx"]) <= 1e-10,
          "wallClamp: transverse velocity appeared (%g, %g)" % (f["ugx"], f["ulx"]))
    p = parse_case(txt)
    # z drag pair must still be the classic pair
    mG = p["aG"] * p["rhoG"]
    mL = (1.0 - p["aG"]) * p["rhoL"]
    Kdt = p["beta"] * p["dt"]
    a, b = Kdt / mG, Kdt / mL
    D = 1.0 + a + b
    ugz = (a * p["UL0"][2]) / D
    ulz = ((1.0 + a) * p["UL0"][2]) / D
    check(close(f["ugz"], ugz, 1e-9, 1e-12)
          and close(f["ulz"], ulz, 1e-9, 1e-12),
          "wallClamp: z drag pair mismatch (%g,%g)" % (f["ugz"], f["ulz"]))

# ---- D: distance arm: one x-cell, west wall at 0, probe x = 0.02 ----------
geo = "    min   (0 0 0);\n    max   (0.04 0.1 0.2);\n    cells (1 2 5);\n"
txt = BASE
body = block_body(BASE, "block")
new_body = re.sub(
    r"\s*min\s*\([^)]*\);\s*max\s*\([^)]*\);\s*cells\s*\([^)]*\);", "\n" + geo, body, count=1)
txt = replace_block(BASE, "block", new_body)
res_d = check_arm("wallDistance", txt)
if res_d:
    fd, diag_d = res_d
    check(abs(diag_d["yw"] - 0.02) < 1e-12,
          "wallDistance: probe wall distance %g != 0.02" % diag_d["yw"])
    check(abs(diag_d["cwl"] - 0.04) < 1e-12,
          "wallDistance: C_WL %g != 0.04" % diag_d["cwl"])

# ---- E: defaults and absent/none byte identity ----------------------------
txt = replace_block(BASE, "wallLubrication",
                    "model antal;\n    diameter 0.02;")
r_def, _ = run(BINARY, txt, TMP, "wallDefaults")
r_base, _ = run(BINARY, BASE, TMP, "wallBaseAgain")
check(r_def.returncode == 0 and r_def.stdout == r_base.stdout,
      "wallDefaults: omitting Cw1/Cw2 must reproduce the base byte-for-byte")
none_txt = replace_block(BASE, "wallLubrication", "model none;")
r_none, _ = run(BINARY, none_txt, TMP, "wallNone")
absent = replace_block(BASE, "wallLubrication", "")
absent = re.sub(r"\nwallLubrication\s*\{\s*\}\s*", "\n", absent)
r_abs, _ = run(BINARY, absent, TMP, "wallAbsent")
check(r_none.returncode == 0 and r_abs.returncode == 0,
      "wallNone/wallAbsent failed")
check(r_none.stdout == r_abs.stdout,
      "wallNone vs absent block: default path is not byte-identical")
check("UGx" not in r_none.stdout,
      "wallNone: report carries the transverse suffix without a wall model")

# ---- F: refusals ----------------------------------------------------------
no_walls = replace_block(
    BASE, "bounds",
    "inlet  { patches (); }\n    outlet { patches (east south north bottom top west); p 0; }\n"
    "    walls  { patches (); }")
refusals = [
    (BASE.replace("model antal;", "model frank;"),
     "wallLubrication model 'frank' is unknown", "wall_unknown"),
    (BASE.replace("    diameter 0.02;\n", ""),
     "antal wall lubrication needs a declared positive dispersed diameter", "wall_nodiam"),
    (BASE.replace("diameter 0.02;", "diameter 0.0;"),
     "antal wall lubrication needs a declared positive dispersed diameter", "wall_zerodiam"),
    (no_walls, "needs at least one declared wall patch", "wall_nowalls"),
]
for text, needle, tag in refusals:
    r, _ = run(BINARY, text, TMP, "refuse_" + tag)
    check(r.returncode != 0 and needle in (r.stdout + r.stderr),
          "refusal '%s' not raised loudly (rc=%d): %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-200:]))

if fails:
    print("eulerEuler wall lubrication FAILED %d checks:" % len(fails))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)

print("eulerEuler wall lubrication OK (%d checks): Antal force closed form "
      "(-Cw1/Cw2 distance scoring, 4x coefficient arm, clamp arm, one-cell "
      "distance arm), drag-pair replay, p=0 and conserved mixture momentum, "
      "defaults/absent byte identity, 4 loud refusals" % nchecks[0])
