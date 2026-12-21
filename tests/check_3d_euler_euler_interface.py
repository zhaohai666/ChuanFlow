#!/usr/bin/env python3
"""5.558 (EESHARP + EGROUP): verify the 3D Euler-Euler interface compression
and the two bubble-size groups.

The checker derives every arm from the two declared cases in its tmp
directory, runs the app, and re-derives the physics in Python:

  * interface compression (cases/3dEulerEulerSharp/case.dict):
    - a tanh phase-fraction profile w = 0.012 m centred at z0 = 0.25 in a
      0.1 x 0.1 x 0.5 box (dz = 0.0125) translates at U = 0.05 m/s. At t = 0
      the band volume sum(alpha(1-alpha) V) reads w/2 * A (the closed form
      of the tanh), the band centroid sharpZ reads z0, and the gas mass
      reads rhoG * A * (zmax - z0);
    - cAlpha 0 leaves the standing kernel bit-identical: an absent block and
      `interfaceSharpening { cAlpha 0; }` give the same VTU cell values and
      the same EE report numbers (the suffix sharpVol/sharpZ is the only
      difference), and an absent block prints neither token;
    - both arms keep alpha in [0,1] and conserve the phase volume: the
      massG drop per frame equals rhoG U A t to 2e-4 relative (the tiny
      remainder is the velocity perturbation's own boundary flux),
      and the two arms agree with each other to 1e-4 relative;
    - the band centroid follows z0 + U t (within 0.5 dz) in both arms and
      the two arms' centroids agree within 1e-3 m (below 0.1 dz);
    - thickness evolution: the no-compression arm spreads sum(alpha(1-alpha)V)
      to more than 2x its t = 0 value, the cAlpha 1 arm holds it within 1.05x
      and ends below 0.5x the no-compression value; cAlpha 0.5 lies between;
      cAlpha 2 is capped to cAlpha 1 (Weller cap U_r <= max |U|) within 2%;
  * two size groups (cases/3dEulerEulerGroups/case.dict):
    - uniform zero-velocity column: every frame is the closed-form transfer
      ODE replay (breakup then coalescence, positivity limiters included) to
      1e-9 relative, volume conservation vS NG1 + vL NG2 = alphaG V to 1e-12,
      and the interfacial areas AI1 = 6 alpha1/dS V, AI2 = 6 alpha2/dL V;
    - breakup-only and coalescence-only arms move the group counts in
      opposite directions, both replayed;
    - limiter arms: dt*Kb > 1 consumes every large bubble in one step
      (NG2 = 0, NG1 += ratio NG2) and dt*ratio*Kc*n1 > 1 consumes every
      small bubble (NG1 ~ 0, NG2 += NG1/ratio), volume conserved, and the
      VTU number densities are all >= 0;
    - uniform-slip drag arm: the probe velocities replay the closed-form
      drag pair with the per-group Schiller-Naumann K to 1e-11;
    - reduction arm: dS = dL = 0.004 with the groups reproduces the
      single-diameter Schiller-Naumann drag (drag diameter 0.004, no
      sizeGroups) to 1e-12 while the singleton reports no NG suffix;
    - transport arm (alphaProfile + groups, zero transfer, constant drag):
      the VTU satisfies n1 vS = fS alphaG and n2 vL = (1-fS) alphaG to
      1e-9, n >= 0, and NG1 vS = fS massG / rhoG;
    - checkpoint arm: a write run perturbs no frame, the file carries
      meta sizeGroups "on" plus scalar nSmall/nLarge, a restart from step 30
      reproduces the uninterrupted frames 31..60, the groups-off checkpoint
      carries the off meta and no group arrays, a file whose meta entry is
      missing reads as off, restarting across on/off refuses loudly, and a
      groups VTU carries K alongside nSmall/nLarge;
  * refusals: negative / missing / unknown cAlpha, malformed alphaProfile
    (missing plane, zero normal, non-positive thickness, low >= high,
    unknown key), malformed sizeGroups (missing key, unknown key,
    non-positive smallDiameter, largeDiameter < smallDiameter, smallFraction
    outside [0,1], negative coalescence/breakup) and a Schiller-Naumann drag
    with no diameter and no sizeGroups.

usage: check_3d_euler_euler_interface.py <binary> <sharp_case.dict>
           <groups_case.dict> <tmpdir>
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


def remove_block(text, name):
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
                return text[:m.start()] + text[j + 1:]
    raise RuntimeError("unclosed block " + name)


def insert_after_block(text, anchor, new_text):
    m = re.search(r"\b" + anchor + r"\s*\{", text)
    if not m:
        raise RuntimeError("missing block " + anchor)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:j + 1] + "\n" + new_text + text[j + 1:]
    raise RuntimeError("unclosed block " + anchor)


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz (" + NUM +
    r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM + r") massL (" +
    NUM + r") cont (" + NUM + r") alphaCent (" + NUM + r")")
SHARP_RE = re.compile(r" sharpVol (" + NUM + r") sharpZ (" + NUM + r")")
GRP_RE = re.compile(
    r" NG1 (" + NUM + r") NG2 (" + NUM + r") AI1 (" + NUM + r") AI2 (" + NUM + r")")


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
                 "cont": float(m.group(9)), "acent": float(m.group(10))}
            s = SHARP_RE.search(line)
            if s:
                f["sv"] = float(s.group(1))
                f["sz"] = float(s.group(2))
            g = GRP_RE.search(line)
            if g:
                f["NG1"] = float(g.group(1))
                f["NG2"] = float(g.group(2))
                f["AI1"] = float(g.group(3))
                f["AI2"] = float(g.group(4))
            out.append(f)
    return out


def vtk_text(text, tmpdir, tag):
    path = os.path.join(tmpdir, tag + ".vtu")
    if 'vtk "";' in text:
        text = text.replace('vtk "";', 'vtk "%s";' % path)
    return text, path


def cell_arrays(path):
    t = open(path).read()
    cd = t[t.index("<CellData>"):t.index("</CellData>")]
    out = {}
    for m in re.finditer(
            r'<DataArray[^>]*Name="([^"]+)"[^>]*>(.*?)</DataArray>', cd, re.S):
        out[m.group(1)] = [float(x) for x in m.group(2).split()]
    return out


def parse_case(text):
    geo = block_body(text, "block")
    p = {"mn": vec_in(geo, "min"), "mx": vec_in(geo, "max"),
         "cells": [int(v) for v in vec_in(geo, "cells")]}
    p["vol"] = 1.0
    for i in range(3):
        p["vol"] *= p["mx"][i] - p["mn"][i]
    p["area"] = (p["mx"][0] - p["mn"][0]) * (p["mx"][1] - p["mn"][1])
    fl = block_body(text, "fluid")
    p["rhoG"] = scalar_in(fl, "rhoG")
    p["rhoL"] = scalar_in(fl, "rhoL")
    p["muG"] = scalar_in(fl, "muG")
    p["muL"] = scalar_in(fl, "muL")
    dr = block_body(text, "drag")
    p["drag_model"] = re.search(r"\bmodel\s+([A-Za-z0-9_]+)\s*;", dr).group(1)
    p["beta"] = scalar_in(dr, "beta") if "beta" in dr else 0.0
    p["drag_d"] = scalar_in(dr, "diameter") if "diameter" in dr else 0.0
    fd = block_body(text, "fields")
    p["aG0"] = scalar_in(fd, "alphaG0")
    p["UG0"] = vec_in(fd, "UG")
    p["UL0"] = vec_in(fd, "UL")
    rd = block_body(text, "run")
    p["dt"] = scalar_in(rd, "dt")
    p["steps"] = int(scalar_in(rd, "steps"))
    if "alphaProfile" in fd:
        ap = block_body(fd, "alphaProfile")
        pl = block_body(ap, "plane")
        p["ap_point"] = vec_in(pl, "point")
        p["ap_normal"] = vec_in(pl, "normal")
        p["ap_w"] = scalar_in(ap, "thickness")
    if "sizeGroups" in text:
        sg = block_body(text, "sizeGroups")
        p["dS"] = scalar_in(sg, "smallDiameter")
        p["dL"] = scalar_in(sg, "largeDiameter")
        p["fS"] = scalar_in(sg, "smallFraction")
        p["Kc"] = scalar_in(sg, "coalescence")
        p["Kb"] = scalar_in(sg, "breakup")
    return p


def sphere_cd(re):
    return (24.0 / re) * (1.0 + 0.15 * re ** 0.687) if re <= 1000.0 else 0.44


def transfer_step(n1, n2, ratio, Kc, Kb, dt):
    if Kb > 0.0 and n2 > 0.0:
        lb = min(1.0, 1.0 / (dt * Kb))
        rb = lb * dt * Kb * n2
        n1 += ratio * rb
        n2 -= rb
    if Kc > 0.0 and n1 > 0.0:
        lc = min(1.0, 1.0 / (dt * ratio * Kc * n1))
        rc = lc * dt * Kc * n1 * n1
        n1 -= ratio * rc
        n2 += rc
    return n1, n2


def replay_transfer(start, p):
    """Replay the uniform transfer ODE from the t=0 totals to one scalar per
    cell (V = domain volume)."""
    pi = math.pi
    vS = pi / 6.0 * p["dS"] ** 3
    vL = pi / 6.0 * p["dL"] ** 3
    ratio = vL / vS
    V = p["vol"]
    n1 = start["NG1"] / V
    n2 = start["NG2"] / V
    out = []
    for _ in range(p["steps"] + 1):
        out.append((n1 * V, n2 * V))
        n1, n2 = transfer_step(n1, n2, ratio, p["Kc"], p["Kb"], p["dt"])
    return out, vS, vL


# ===========================================================================
# A. interface compression
# ===========================================================================
BASE = open(sys.argv[2]).read()
BINARY = sys.argv[1]
TMP = sys.argv[4]
os.makedirs(TMP, exist_ok=True)
PS = parse_case(BASE)
A = PS["area"]
U = PS["UG0"][2]
z0 = PS["ap_point"][2]
w = PS["ap_w"]
dt = PS["dt"]
steps = PS["steps"]
rhoG = PS["rhoG"]

# ---- A1: the declared cAlpha 1 arm ---------------------------------------
r1, _ = run(BINARY, BASE, TMP, "sharp_c1")
check(r1.returncode == 0, "sharp cAlpha 1 arm failed: %s" % r1.stderr[-300:])
f1 = frames(r1.stdout)
check(len(f1) == steps + 1, "sharp c1: expected %d frames, got %d"
      % (steps + 1, len(f1)))
check("sv" in f1[0] and "sz" in f1[0], "sharp c1: missing sharpVol/sharpZ suffix")
analytic_sv0 = 0.5 * w * A
check(close(f1[0]["sv"], analytic_sv0, 0.01),
      "sharp c1: t=0 sharpVol %.6e vs tanh closed form w/2 A %.6e"
      % (f1[0]["sv"], analytic_sv0))
check(abs(f1[0]["sz"] - z0) < 1e-9,
      "sharp c1: t=0 sharpZ %.12f != %.12f" % (f1[0]["sz"], z0))
m_analytic0 = rhoG * A * (PS["mx"][2] - z0)
check(close(f1[0]["massG"], m_analytic0, 1e-6),
      "sharp c1: t=0 massG %.12f != rhoG A (zmax-z0) %.12f"
      % (f1[0]["massG"], m_analytic0))

# boundedness over every frame (the app itself aborts on a violation)
check(min(x["amin"] for x in f1) >= -1e-9 and max(x["amax"] for x in f1) <= 1.0 + 1e-9,
      "sharp c1: alpha left [0,1]: min %.3e max %.3e"
      % (min(x["amin"] for x in f1), max(x["amax"] for x in f1)))

# conservation: massG(t) = massG(0) - rhoG U A t to 2e-4 relative
max_c1 = 0.0
for x in f1:
    pred = f1[0]["massG"] - rhoG * U * A * x["t"]
    max_c1 = max(max_c1, abs(x["massG"] - pred) / f1[0]["massG"])
check(max_c1 <= 2e-4, "sharp c1: mass balance vs rhoG U A t off by %.3e" % max_c1)

# translation: sharpZ(t) = z0 + U t within 0.5 dz
dz = (PS["mx"][2] - PS["mn"][2]) / PS["cells"][2]
err_z1 = max(abs(x["sz"] - (z0 + U * x["t"])) for x in f1)
check(err_z1 <= 0.5 * dz,
      "sharp c1: interface centroid off the translation path by %.3e (> %.3e)"
      % (err_z1, 0.5 * dz))

# ---- A2: the cAlpha 0 twin and the absent block ---------------------------
t0, p0 = vtk_text(BASE, TMP, "sharp_c0")
t0 = replace_block(t0, "interfaceSharpening", "cAlpha 0.0;")
r0, _ = run(BINARY, t0, TMP, "sharp_c0")
check(r0.returncode == 0, "sharp cAlpha 0 arm failed: %s" % r0.stderr[-300:])
f0 = frames(r0.stdout)
check(len(f0) == steps + 1 and "sv" in f0[0],
      "sharp c0: expected frames with the sharp suffix")

absent, pabs = vtk_text(remove_block(BASE, "interfaceSharpening"), TMP, "sharp_absent")
ra, _ = run(BINARY, absent, TMP, "sharp_absent")
check(ra.returncode == 0, "sharp absent arm failed: %s" % ra.stderr[-300:])
fa = frames(ra.stdout)
check(len(fa) == steps + 1, "sharp absent: frame count %d" % len(fa))
check("interfaceSharpening" not in ra.stdout and "sharpVol" not in ra.stdout
      and "sharpZ" not in ra.stdout,
      "sharp absent: block-absent run printed a sharpening token")
check("interfaceSharpening" in r0.stdout or "sharpVol" in r0.stdout,
      "sharp c0: declared block did not log / report")
# the cAlpha 0 arm must not change any EE number vs the absent block
d0a = max(max(abs(x[k] - y[k]) for k in ("amax", "ugz", "ulz", "amin", "massG",
                                          "massL", "acent"))
          for x, y in zip(f0, fa))
check(d0a == 0.0, "sharp c0 vs absent: EE numbers differ by %.3e" % d0a)
v0 = cell_arrays(p0)
va = cell_arrays(pabs)
check(v0["alphaG"] == va["alphaG"],
      "sharp c0 vs absent: VTU alphaG differs")
check("nSmall" not in v0 and "nLarge" not in v0,
      "sharp: group fields present without sizeGroups")

# c0 bounded + conservation + translation
check(min(x["amin"] for x in f0) >= -1e-9 and max(x["amax"] for x in f0) <= 1.0 + 1e-9,
      "sharp c0: alpha left [0,1]")
max_c0 = 0.0
for x in f0:
    pred = f0[0]["massG"] - rhoG * U * A * x["t"]
    max_c0 = max(max_c0, abs(x["massG"] - pred) / f0[0]["massG"])
check(max_c0 <= 2e-4, "sharp c0: mass balance off by %.3e" % max_c0)
err_z0 = max(abs(x["sz"] - (z0 + U * x["t"])) for x in f0)
check(err_z0 <= 0.5 * dz, "sharp c0: interface centroid off by %.3e" % err_z0)
# the two arms agree on the total phase mass and on the interface location
max_dm = max(abs(x["massG"] - y["massG"]) / f0[0]["massG"] for x, y in zip(f1, f0))
check(max_dm <= 1e-4,
      "sharp c1 vs c0: mass drift between arms %.3e" % max_dm)
max_dzsz = max(abs(x["sz"] - y["sz"]) for x, y in zip(f1, f0))
check(max_dzsz <= 1e-3,
      "sharp c1 vs c0: centroid drift between arms %.3e m" % max_dzsz)

# ---- A3: thickness evolution ---------------------------------------------
sv1_0, sv1_end = f1[0]["sv"], f1[-1]["sv"]
sv0_0, sv0_end = f0[0]["sv"], f0[-1]["sv"]
sv1_max = max(x["sv"] for x in f1)
check(close(sv1_0, sv0_0, 1e-12), "sharp: t=0 sharpVol differs between arms")
check(sv0_end >= 2.0 * sv0_0,
      "sharp c0: no-compression band did not spread 2x (%.6e -> %.6e)"
      % (sv0_0, sv0_end))
check(sv1_max <= 1.05 * sv1_0,
      "sharp c1: band grew past 1.05x initial (max %.6e vs %.6e)" % (sv1_max, sv1_0))
check(sv1_end <= 0.5 * sv0_end,
      "sharp c1: final band %.6e not below half of c0 %.6e" % (sv1_end, sv0_end))

# cAlpha 0.5 between c0 and c1; cAlpha 2 capped to cAlpha 1
t05 = replace_block(BASE, "interfaceSharpening", "cAlpha 0.5;")
r05, _ = run(BINARY, t05, TMP, "sharp_c05")
f05 = frames(r05.stdout)
check(r05.returncode == 0 and len(f05) == steps + 1, "sharp c0.5 arm failed")
check(f0[-1]["sv"] > f05[-1]["sv"] > f1[-1]["sv"],
      "sharp: cAlpha ordering broken (c0 %.4e, c0.5 %.4e, c1 %.4e)"
      % (f0[-1]["sv"], f05[-1]["sv"], f1[-1]["sv"]))
t2 = replace_block(BASE, "interfaceSharpening", "cAlpha 2.0;")
r2, _ = run(BINARY, t2, TMP, "sharp_c2")
f2 = frames(r2.stdout)
check(r2.returncode == 0 and len(f2) == steps + 1, "sharp cAlpha 2 arm failed")
check(abs(f2[-1]["sv"] - sv1_end) <= 0.02 * sv1_end,
      "sharp: cAlpha 2 not capped to cAlpha 1 (%.6e vs %.6e)"
      % (f2[-1]["sv"], sv1_end))
check(f2[-1]["sv"] <= f05[-1]["sv"] + 1e-18,
      "sharp: cAlpha 2 thicker than cAlpha 0.5")

# ===========================================================================
# B. two bubble-size groups
# ===========================================================================
GBASE = open(sys.argv[3]).read()
PG = parse_case(GBASE)
pi = math.pi
V = PG["vol"]


def slip_fields(text):
    return text.replace("UG (0 0 0);\n    UL (0 0 0);",
                        "UG (0 0 0);\n    UL (0 0 0.2);")


def no_transfer(text):
    return text.replace("coalescence 1e-10;", "coalescence 0;").replace(
        "breakup     0.05;", "breakup     0;")


# ---- B1: base transfer arm (both terms) ------------------------------------
rb, _ = run(BINARY, GBASE, TMP, "grp_base")
check(rb.returncode == 0, "group base arm failed: %s" % rb.stderr[-300:])
fb = frames(rb.stdout)
check(len(fb) == PG["steps"] + 1 and "NG1" in fb[0],
      "group base: missing frames or NG suffix")
replay, vS, vL = replay_transfer(fb[0], PG)
ratio = vL / vS
max_e = 0.0
for x, (g1, g2) in zip(fb, replay):
    max_e = max(max_e, abs(x["NG1"] - g1) / max(g1, 1e-30),
                abs(x["NG2"] - g2) / max(g2, 1e-30))
check(max_e <= 1e-9, "group base: transfer replay off by %.3e" % max_e)
max_v = max(abs((vS * x["NG1"] + vL * x["NG2"]) - PG["aG0"] * V)
            / (PG["aG0"] * V) for x in fb)
check(max_v <= 1e-12, "group base: volume conservation off by %.3e" % max_v)
max_a1 = max(abs(x["AI1"] - 6.0 * (x["NG1"] * vS) / PG["dS"])
             for x in fb)
check(max_a1 <= 1e-12 * max(x["AI1"] for x in fb),
      "group base: AI1 != 6 alpha1/dS V (off %.3e)" % max_a1)
max_a2 = max(abs(x["AI2"] - 6.0 * (x["NG2"] * vL) / PG["dL"])
             for x in fb)
check(max_a2 <= 1e-12 * max(x["AI2"] for x in fb),
      "group base: AI2 != 6 alpha2/dL V (off %.3e)" % max_a2)
check(close(fb[0]["AI1"], 6.0 * 0.4 * PG["aG0"] / PG["dS"] * V, 1e-12)
      and close(fb[0]["AI2"], 6.0 * 0.6 * PG["aG0"] / PG["dL"] * V, 1e-12),
      "group base: t=0 interfacial areas differ from 6 alpha_k/d_k V")

# ---- B2: one-term arms -----------------------------------------------------
tkn = GBASE.replace("coalescence 1e-10;", "coalescence 0;")
rkn, _ = run(BINARY, tkn, TMP, "grp_breakup")
fkn = frames(rkn.stdout)
pkn = parse_case(tkn)
rep_kn, _, _ = replay_transfer(fkn[0], pkn)
check(rkn.returncode == 0 and max(
    abs(x["NG1"] - g[0]) / g[0] + abs(x["NG2"] - g[1]) / g[1]
    for x, g in zip(fkn, rep_kn)) <= 1e-9, "group breakup-only arm: replay failed")
check(fkn[-1]["NG1"] > fkn[0]["NG1"] and fkn[-1]["NG2"] < fkn[0]["NG2"],
      "group breakup-only: counts did not move small+ / large-")
tco = GBASE.replace("breakup     0.05;", "breakup     0;")
rco, _ = run(BINARY, tco, TMP, "grp_coal")
fco = frames(rco.stdout)
pco = parse_case(tco)
rep_co, _, _ = replay_transfer(fco[0], pco)
check(rco.returncode == 0 and max(
    abs(x["NG1"] - g[0]) / g[0] + abs(x["NG2"] - g[1]) / g[1]
    for x, g in zip(fco, rep_co)) <= 1e-9, "group coalescence-only arm: replay failed")
check(fco[-1]["NG1"] < fco[0]["NG1"] and fco[-1]["NG2"] > fco[0]["NG2"],
      "group coalescence-only: counts did not move small- / large+")

# ---- B3: positivity limiters ----------------------------------------------
# dt*Kb = 2.5 > 1: every large bubble breaks in the first step, none remain
tlB, pB = vtk_text(tkn.replace("breakup     0.05;", "breakup     500;"),
                   TMP, "grp_limB")
rlB, _ = run(BINARY, tlB, TMP, "grp_limB")
flB = frames(rlB.stdout)
check(rlB.returncode == 0 and flB[1]["NG2"] == 0.0,
      "group limiter B: NG2 after one step is %.3e (expected 0)" % flB[1]["NG2"])
g1_exp = flB[0]["NG1"] + ratio * flB[0]["NG2"]
check(abs(flB[1]["NG1"] - g1_exp) / g1_exp <= 1e-12,
      "group limiter B: NG1 %.6e != NG1_0 + ratio NG2_0 %.6e"
      % (flB[1]["NG1"], g1_exp))
check(all(x["NG1"] == flB[1]["NG1"] and x["NG2"] == 0.0 for x in flB[1:]),
      "group limiter B: state did not stay fixed after the break")
vb = cell_arrays(pB)
check(min(vb["nLarge"]) == 0.0 and min(vb["nSmall"]) >= 0.0,
      "group limiter B: VTU number density negative or large bubbles remain")
check(max(abs(x * vS - PG["aG0"]) for x in vb["nSmall"]) <= 1e-9,
      "group limiter B: VTU nSmall vS != alphaG")

# dt*ratio*Kc*n1 = 3.9e16 > 1: every small bubble coalesces in the first step
tco0 = GBASE.replace("breakup     0.05;", "breakup     0;")
tlC, pC = vtk_text(tco0.replace("coalescence 1e-10;", "coalescence 1e10;"),
                   TMP, "grp_limC")
rlC, _ = run(BINARY, tlC, TMP, "grp_limC")
flC = frames(rlC.stdout)
check(rlC.returncode == 0 and flC[1]["NG1"] <= 1e-6 * flC[0]["NG1"],
      "group limiter C: NG1 after one step is %.3e (expected ~0)" % flC[1]["NG1"])
g2_exp = flC[0]["NG2"] + flC[0]["NG1"] / ratio
check(abs(flC[1]["NG2"] - g2_exp) / g2_exp <= 1e-12,
      "group limiter C: NG2 %.6e != NG2_0 + NG1_0/ratio %.6e"
      % (flC[1]["NG2"], g2_exp))
vc = cell_arrays(pC)
check(min(vc["nSmall"]) <= 1e-6 and min(vc["nLarge"]) >= 0.0,
      "group limiter C: VTU small bubbles remain or nLarge negative")
check(max(abs(x * vL - PG["aG0"]) for x in vc["nLarge"]) <= 1e-9,
      "group limiter C: VTU nLarge vL != alphaG")

# ---- B4: uniform-slip drag arm and the equal-diameter reduction -----------
tdrag = no_transfer(slip_fields(GBASE))
pdrag = parse_case(tdrag)
rdrag, _ = run(BINARY, tdrag, TMP, "grp_drag")
fd = frames(rdrag.stdout)
check(rdrag.returncode == 0 and len(fd) == PG["steps"] + 1,
      "group drag arm failed: %s" % rdrag.stderr[-300:])
a1 = PG["fS"] * PG["aG0"]
a2 = (1.0 - PG["fS"]) * PG["aG0"]
ug, ul = pdrag["UG0"][2], pdrag["UL0"][2]
max_dr = 0.0
for x in fd[1:]:
    sl = abs(ul - ug)
    K = 0.0
    if sl > 0.0:
        reS = PG["rhoL"] * sl * PG["dS"] / PG["muL"]
        reL = PG["rhoL"] * sl * PG["dL"] / PG["muL"]
        K = (0.75 * sphere_cd(reS) * PG["rhoL"] * a1 * sl / PG["dS"]
             + 0.75 * sphere_cd(reL) * PG["rhoL"] * a2 * sl / PG["dL"])
    dG = K * PG["dt"] / (PG["aG0"] * PG["rhoG"])
    dL = K * PG["dt"] / ((1.0 - PG["aG0"]) * PG["rhoL"])
    den = 1.0 + dG + dL
    ug, ul = ((1.0 + dL) * ug + dG * ul) / den, (dL * ug + (1.0 + dG) * ul) / den
    max_dr = max(max_dr, abs(ug - x["ugz"]) / max(abs(x["ugz"]), 1e-30),
                 abs(ul - x["ulz"]) / max(abs(x["ulz"]), 1e-30))
check(max_dr <= 1e-11, "group drag: closed-form pair replay off by %.3e" % max_dr)
check(all(close(x["NG1"], fd[0]["NG1"], 1e-10)
          and close(x["NG2"], fd[0]["NG2"], 1e-10) for x in fd),
      "group drag: zero-transfer group counts moved")

# equal diameters reduce to single-diameter Schiller-Naumann
teq = no_transfer(slip_fields(GBASE)).replace(
    "smallDiameter 0.002;", "smallDiameter 0.004;").replace(
    "largeDiameter 0.006;", "largeDiameter 0.004;")
req, _ = run(BINARY, teq, TMP, "grp_equal")
feq = frames(req.stdout)
single = no_transfer(slip_fields(remove_block(GBASE, "sizeGroups")))
single = replace_block(single, "drag", "model schillerNaumann;\n    diameter 0.004;")
rsingle, _ = run(BINARY, single, TMP, "grp_single")
fsingle = frames(rsingle.stdout)
check(req.returncode == 0 and rsingle.returncode == 0,
      "group equal/single arms failed")
check(len(feq) == len(fsingle) == PG["steps"] + 1, "equal/single frame count")
max_eq = max(max(abs(x["ugz"] - y["ugz"]), abs(x["ulz"] - y["ulz"]))
             for x, y in zip(feq, fsingle))
check(max_eq <= 1e-12,
      "group equal-diameter drag differs from single-diameter by %.3e" % max_eq)
check(" NG1 " not in rsingle.stdout and "NG1" not in rsingle.stdout,
      "single-diameter twin printed a group token")

# ---- B5: group transport rides the gas flux (profile + groups) ------------
ttr = remove_block(BASE, "interfaceSharpening")
ttr = insert_after_block(
    ttr, "drag",
    "sizeGroups\n{\n    smallDiameter 0.002;\n    largeDiameter 0.006;"
    "\n    smallFraction 0.4;\n    coalescence 0;\n    breakup 0;\n}")
ttr, ptr = vtk_text(ttr.replace("steps 200;", "steps 40;"), TMP, "grp_transport")
rtr, _ = run(BINARY, ttr, TMP, "grp_transport")
check(rtr.returncode == 0, "group transport arm failed: %s" % rtr.stderr[-300:])
ftr = frames(rtr.stdout)
check(len(ftr) == 41 and "NG1" in ftr[0], "group transport: frames/suffix")
vt = cell_arrays(ptr)
pi_ = pi
vSt = pi_ / 6.0 * 0.002 ** 3
vLt = pi_ / 6.0 * 0.006 ** 3
aG_t = vt["alphaG"]
n1t = vt["nSmall"]
n2t = vt["nLarge"]
check(min(n1t) >= 0.0 and min(n2t) >= 0.0, "group transport: negative n")
max_i1 = max(abs(x * vSt - 0.4 * y) for x, y in zip(n1t, aG_t))
max_i2 = max(abs(x * vLt - 0.6 * y) for x, y in zip(n2t, aG_t))
check(max_i1 <= 1e-9 and max_i2 <= 1e-9,
      "group transport: alpha_k != f_k alphaG (%.3e / %.3e)" % (max_i1, max_i2))
check(max(aG_t) > 0.99 and min(aG_t) < 0.01,
      "group transport: profile did not keep a 0..1 interface")
# total small-group volume from stdout equals fS * massG / rhoG
pTr = parse_case(ttr)
vCell = pTr["vol"] / len(n1t)
sS = sum(n1t) * vCell * vSt
check(abs(sS - 0.4 * ftr[-1]["massG"] / PS["rhoG"])
      <= 1e-6 * sS + 1e-12, "group transport: sum n1 vS != fS massG/rhoG")

# ---- B6: groups VTU and checkpoint state ---------------------------------
tv, pv = vtk_text(GBASE.replace("steps 60;", "steps 2;"), TMP, "grp_base_vtu")
rv, _ = run(BINARY, tv, TMP, "grp_base_vtu")
vv = cell_arrays(pv) if rv.returncode == 0 and os.path.exists(pv) else {}
check(rv.returncode == 0 and all(k in vv for k in ("alphaG", "K", "nSmall",
                                                   "nLarge")),
      "group VTU: missing group arrays or K: %s" % rv.stderr[-200:])


def cp_block(body):
    return "\ncheckpoint\n{\n" + body + "\n}\n"


cpw = GBASE.rstrip() + cp_block('    prefix "%s";\n    every 30;'
                                % os.path.join(TMP, "gcp"))
rcpw, _ = run(BINARY, cpw, TMP, "grp_cp_write")
fcpw = frames(rcpw.stdout)
check(rcpw.returncode == 0 and len(fcpw) == PG["steps"] + 1,
      "group checkpoint write arm failed: %s" % rcpw.stderr[-300:])
max_cp = max(max(abs(x[k] - y[k]) / max(abs(y[k]), 1.0)
                 for k in ("NG1", "NG2", "massG", "amax"))
             for x, y in zip(fcpw, fb))
check(max_cp <= 1e-15,
      "group checkpoint: write arm perturbed frames by %.3e" % max_cp)
chk30 = os.path.join(TMP, "gcp_000030.chk")
chk60 = os.path.join(TMP, "gcp_000060.chk")
check(os.path.exists(chk30) and os.path.exists(chk60),
      "group checkpoint: missing gcp_000030/60.chk")
cpt = open(chk30).read()
check('meta sizeGroups "on"' in cpt and "scalar nSmall 40" in cpt
      and "scalar nLarge 40" in cpt and "scalar alphaPrevOld" not in cpt,
      "group checkpoint: file metadata / arrays wrong")

cpr = GBASE.rstrip() + cp_block('    restartFrom "%s";' % chk30)
rcpr, _ = run(BINARY, cpr, TMP, "grp_cp_restart")
frcp = frames(rcpr.stdout)
check(rcpr.returncode == 0 and len(frcp) == PG["steps"] - 30
      and abs(frcp[0]["t"] - 31 * PG["dt"]) < 1e-15,
      "group checkpoint restart: frames wrong (%d)" % len(frcp))
max_cr = max(max(abs(x[k] - y[k]) / max(abs(y[k]), 1.0)
                 for k in ("NG1", "NG2", "AI1", "AI2"))
             for x, y in zip(frcp, fb[31:]))
check(max_cr <= 1e-14,
      "group checkpoint restart: trajectory differs by %.3e" % max_cr)

GOFF = replace_block(remove_block(GBASE, "sizeGroups"),
                     "drag", "model constant;\n    beta  1000.0;")
gcpw = GOFF.rstrip() + cp_block('    prefix "%s";\n    every 30;'
                                % os.path.join(TMP, "gpoff"))
rgw, _ = run(BINARY, gcpw, TMP, "grp_off_cp_write")
goff30 = os.path.join(TMP, "gpoff_000030.chk")
check(rgw.returncode == 0 and os.path.exists(goff30),
      "groups-off checkpoint write arm failed: %s" % rgw.stderr[-200:])
gofftxt = open(goff30).read()
check('meta sizeGroups "off"' in gofftxt and "scalar nSmall" not in gofftxt,
      "groups-off checkpoint: metadata/arrays wrong")

m1 = GBASE.rstrip() + cp_block('    restartFrom "%s";' % goff30)
r1, _ = run(BINARY, m1, TMP, "grp_cp_mismatch_on")
check(r1.returncode != 0
      and "sizeGroups mismatch (file 'off', case 'on')" in (r1.stdout + r1.stderr),
      "group checkpoint mismatch (off file, on case) not refused")
m2 = GOFF.rstrip() + cp_block('    restartFrom "%s";' % chk30)
r2, _ = run(BINARY, m2, TMP, "grp_cp_mismatch_off")
check(r2.returncode != 0
      and "sizeGroups mismatch (file 'on', case 'off')" in (r2.stdout + r2.stderr),
      "group checkpoint mismatch (on file, off case) not refused")

oldpath = os.path.join(TMP, "grp_old.chk")
with open(oldpath, "w") as fh:
    fh.write(gofftxt.replace('meta sizeGroups "off"\n', ""))
m3 = GOFF.rstrip() + cp_block('    restartFrom "%s";' % oldpath)
r3, _ = run(BINARY, m3, TMP, "grp_cp_oldcompat")
check(r3.returncode == 0 and len(frames(r3.stdout)) == 30,
      "groups-off checkpoint without the meta entry not read as off: %s"
      % (r3.stdout + r3.stderr)[-200:])

# ===========================================================================
# C. refusals
# ===========================================================================
refusals = [
    (replace_block(BASE, "interfaceSharpening", "cAlpha -0.1;"),
     "interfaceSharpening cAlpha must be finite and non-negative", "sharp_neg"),
    (replace_block(BASE, "interfaceSharpening", "cAlpha 1.0;\n    extra 1;"),
     "interfaceSharpening: unknown key 'extra'", "sharp_key"),
    (replace_block(BASE, "interfaceSharpening", ""),
     "interfaceSharpening: missing required key 'cAlpha'", "sharp_missing"),
    (BASE.replace("thickness 0.012;", "thickness 0;"),
     "alphaProfile thickness must be finite and positive", "prof_thick"),
    (BASE.replace("normal (0 0 1)", "normal (0 0 0)"),
     "alphaProfile plane: normal must be non-zero", "prof_norm"),
    (BASE.replace("plane { point (0 0 0.25); normal (0 0 1); }\n", ""),
     "alphaProfile: missing required block 'plane'", "prof_noplane"),
    (BASE.replace("thickness 0.012;", "thickness 0.012;\n        low 0.6;\n        high 0.4;"),
     "alphaProfile low/high must satisfy 0 <= low < high <= 1", "prof_lh"),
    (BASE.replace("thickness 0.012;", "thickness 0.012;\n        junk 1;"),
     "alphaProfile: unknown key 'junk'", "prof_key"),
    (GBASE.replace("    smallFraction 0.4;\n", ""),
     "sizeGroups: needs smallDiameter, largeDiameter and smallFraction", "grp_missing"),
    (GBASE.replace("    smallFraction 0.4;\n", "    smallFraction 0.4;\n    foo 1;\n"),
     "sizeGroups: unknown key 'foo'", "grp_key"),
    (GBASE.replace("smallDiameter 0.002;", "smallDiameter -0.002;"),
     "sizeGroups smallDiameter must be finite and positive", "grp_dS"),
    (GBASE.replace("smallDiameter 0.002;", "smallDiameter 0.008;"),
     "sizeGroups largeDiameter must not be smaller than smallDiameter", "grp_order"),
    (GBASE.replace("smallFraction 0.4;", "smallFraction 1.4;"),
     "sizeGroups smallFraction must lie in [0, 1]", "grp_frac"),
    (GBASE.replace("coalescence 1e-10;", "coalescence -1e-3;"),
     "sizeGroups coalescence must be finite and non-negative", "grp_kc"),
    (GBASE.replace("breakup     0.05;", "breakup     -0.05;"),
     "sizeGroups breakup must be finite and non-negative", "grp_kb"),
    (remove_block(GBASE, "sizeGroups"),
     "schillerNaumann drag needs a declared positive particle diameter", "grp_nodiam"),
]
for text, needle, tag in refusals:
    r, _ = run(BINARY, text, TMP, "refuse_" + tag)
    check(r.returncode != 0 and needle in (r.stdout + r.stderr),
          "refusal '%s' not raised loudly (rc=%d): %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-200:]))

if fails:
    print("eulerEuler interface/groups FAILED %d checks:" % len(fails))
    for f in fails[:40]:
        print("  -", f)
    sys.exit(1)

print("eulerEuler interface/groups OK (%d checks): tanh band invariant, "
      "cAlpha 0/absent identity, conservation and translation, thickness "
      "evolution with the cAlpha cap, transfer ODE replay, positivity "
      "limiters, group drag replay with equal-diameter reduction, group "
      "transport invariant, checkpoint round-trip, 16 loud refusals" % nchecks[0])
