#!/usr/bin/env python3
"""5.552 (ZONEPVT): transient fluid zones with per-zone tabulated two-phase
PVT tables (chflow-1d-twofluid).

usage: check_two_fluid_zone_pvt_table.py <exe> <caseMixed> <caseClamp>
       <caseAllComp>

A fluidZones zone file may carry, besides the compositional{} block of 5.549,
a two-phase table `fluid pvt { pressure ( ... ); rhoL ( ... ); rhoG ( ... );
muL ( ... ); muG ( ... ); }`. Inside a tabulated zone's sections the table
owns the pressure closure and the phase properties of the default transient
path: p is inverted from the cell's gas inventory density rhoG =
mG/((1-alpha) dx) through the strictly ascending rhoG(p) table (piecewise
linear, end nodes clamped), rhoL/muL/muG are looked up at p, the boundary
ghost densities are rhoG(p_boundary), and the momentum friction, interfacial
drag, slip inertia, gas transport and thermal capacities read the tabulated
values. Nothing here calls the implementation: the table interpolation,
inversion, conservation recursions and Churchill friction are re-derived from
the published relations.

Part A (caseMixed.dict): t=0 assignment and table values. Two zones: Light
[0,50] m (table + own composition 0.8/0.15/0.05) and Heavy [50,100] m (table
+ inherited case compositionZ0). Both start from alpha 0.5 with the declared
gas density 20 kg/m3, so Light inverts to 2333333.3333333335 Pa (clamped
segment [2e6, 4e6]) and Heavy to exactly 2e6 Pa: the same inventory is priced
differently per zone; rLt/muLt/muGt match linear table interpolation at p,
rGt equals the inventory density, the 12-digit p column agrees with 17-digit
pPvt, and both fluidZone declaration lines carry ` tabulated true`.

Part B (caseMixed.dict): step-by-step replay over all 11 frames. The liquid
holdup recursion alpha_new = clamp(alpha_old + dt/dx (F_i - F_{i+1})) closes
to machine zero on the reported face fluxes F; the gas mass recursion
mG_new = max(mG_old - dt (g_{i+1} - g_i), 0) with g = rhoUp G closes to
1e-11 kg/m2 using upwind cell inventories and the table boundary densities
rhoG(4e6) = 40 (inlet) / rhoG(2e6) = 20 (outlet); the reported pressure is
the inverse of the reported inventory density; table properties follow p;
and the lumped momentum residual rhoBar L (vm - vm_old)/dt + sum Churchill
friction - dpDrive closes to 1e-5 Pa with the previous frame's tabulated
rhoL/muL/muG, while the same replay on the declared constant properties is
off by ~1e5 Pa (the table is really consumed). A counterfactual gas balance
with the declared rhoG at the boundaries misses the reported mG.

Part C (caseClamp.dict): table-end clamping on a sealed static line. The
fills seed gas inventory densities 5 (below rhoG(1e6) = 10 -> p clamps at
1e6, rGt reports 10), 20 (inside [16,40] -> 2333333.3333333335 Pa) and 200
(above rhoG(8e6) = 120 -> clamps at 8e6, rGt reports 120); every frame is
byte-identical to t=0 (vM = 0, no change).

Part D (caseAllComp.dict): the twin deck with the tables removed from both
zone files. No fluidZone line carries `tabulated`, no cell line carries
aPvt/mG/pPvt/rGt/rLt/muLt/muGt, t=0 pressure is the ideal-gas p = rhoG gasR T
= 3e6 Pa in every cell, and the trajectory differs materially from
caseMixed.

Part E: loud refusals - cross gates (missing gasR switch, sixEquation,
acoustics, slugTracking, terrain, purgeWave, composition flashFeedback true,
feed momentum/energy sources, case composition eos pengRobinson) and malformed
zone tables (partial table, unbalanced lengths, non-positive/non-increasing
pressures, non-positive rho/mu, non-increasing rhoG, rhoL <= rhoG, unknown
pvt key, non-list values, single node, single-phase rho/mu table, no
compositional block without a table, blackoil).
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
EXE, CASE_MIXED, CASE_CLAMP, CASE_ALLCOMP = [
    os.path.abspath(a) for a in sys.argv[1:5]]
CASE_DIR = os.path.dirname(CASE_MIXED)
TMP = tempfile.mkdtemp(prefix="chflow-zonepvt-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)
    return bool(cond)


def ok(msg):
    print("  ok: %s" % msg)


def near(a, b, rtol=0.0, atol=0.0):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


# --------------------------------------------------------- independent table --
# The zone tables copied from zoneLight.dict / zoneHeavy.dict / zoneClamp.dict
# (p [Pa], rhoL/rhoG [kg/m3], muL/muG [Pa s]). The checker embeds them so the
# executable is verified against an independent interpolation / inversion.
LIGHT = {
    "p": [1.0e6, 2.0e6, 4.0e6, 8.0e6],
    "rhoL": [820.0, 810.0, 795.0, 760.0],
    "rhoG": [10.0, 16.0, 40.0, 120.0],
    "muL": [0.006, 0.005, 0.004, 0.002],
    "muG": [1.0e-5, 1.1e-5, 1.3e-5, 1.9e-5],
}
HEAVY = {
    "p": [1.0e6, 2.0e6, 4.0e6, 8.0e6],
    "rhoL": [900.0, 880.0, 850.0, 800.0],
    "rhoG": [8.0, 20.0, 60.0, 140.0],
    "muL": [0.02, 0.015, 0.008, 0.003],
    "muG": [2.0e-5, 3.0e-5, 4.0e-5, 5.0e-5],
}
CLAMP = {
    "p": [1.0e6, 2.0e6, 4.0e6, 8.0e6],
    "rhoL": [820.0, 810.0, 795.0, 760.0],
    "rhoG": [10.0, 16.0, 40.0, 120.0],
    "muL": [0.006, 0.005, 0.004, 0.002],
    "muG": [1.0e-5, 1.1e-5, 1.3e-5, 1.9e-5],
}


def table_value(xs, ys, x):
    """Piecewise-linear lookup with the end nodes clamped."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for k in range(len(xs) - 1):
        if x <= xs[k + 1]:
            f = (x - xs[k]) / (xs[k + 1] - xs[k])
            return ys[k] + f * (ys[k + 1] - ys[k])
    return ys[-1]


def table_invert(tab, rho):
    """Invert the strictly ascending rhoG(p) table, ends clamped."""
    xs, ys = tab["p"], tab["rhoG"]
    if rho <= ys[0]:
        return xs[0]
    if rho >= ys[-1]:
        return xs[-1]
    for k in range(len(xs) - 1):
        if rho <= ys[k + 1]:
            f = (rho - ys[k]) / (ys[k + 1] - ys[k])
            return xs[k] + f * (xs[k + 1] - xs[k])
    return xs[-1]


def tab_values(tab, p):
    return (table_value(tab["p"], tab["rhoL"], p),
            table_value(tab["p"], tab["muL"], p),
            table_value(tab["p"], tab["muG"], p))


def churchill(re):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


# ---------------------------------------------------------------- case run --
def run_text(text, tag, expect_zero=False):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=CASE_DIR)
    blob, err = r.stdout or "", r.stderr or ""
    if expect_zero and r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (tag, r.returncode, blob[-800:], err[-800:]))
    return r.returncode, blob, err


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def parse(stdout):
    frames = []
    zones = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and len(tok) >= 11 \
                and tok[1] == "fluidZone":
            rest = tok[11:]
            tabulated = False
            if "tabulated" in rest:
                k = rest.index("tabulated")
                tabulated = (k + 1 < len(rest) and rest[k + 1] == "true")
                rest = rest[:k]
            # rest: <comp0> <frac0> <comp1> <frac1> ...
            z = [float(rest[k + 1]) for k in range(0, len(rest) - 1, 2)]
            zones.append(dict(name=tok[2], fr=float(tok[4]),
                              to=float(tok[6]), file=tok[8], route=tok[10],
                              z=z, tabulated=tabulated))
        elif tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "cells": {}, "faces": {}})
        elif tok[0] == "face" and frames:
            frames[-1]["faces"][int(tok[1])] = (float(tok[3]),
                                                float(tok[5]))
        elif tok[0] == "cell" and frames:
            c = {}
            body = tok[2:]
            k = 0
            while k + 1 < len(body):
                key, val = body[k], body[k + 1]
                try:
                    c[key] = float(val)
                except ValueError:
                    c[key] = val
                k += 2
            frames[-1]["cells"][int(tok[1])] = c
    return frames, zones


def replace_block(text, key, new_lines):
    lines = text.splitlines()
    out, i, done = [], 0, False
    while i < len(lines):
        st = lines[i].strip()
        if not done and re.match(r"^%s\b" % key, st):
            depth, seen = 0, False
            while i < len(lines):
                ln = lines[i]
                i += 1
                depth += ln.count("{") - ln.count("}")
                if "{" in ln:
                    seen = True
                if seen and depth <= 0:
                    break
            out.extend(new_lines)
            done = True
            continue
        out.append(lines[i])
        i += 1
    if not done:
        raise RuntimeError("block %r not found for replacement" % key)
    return "\n".join(out) + "\n"


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


def expect_fatal(name, text, needle):
    rc, blob, err = run_text(text, "rej_" + re.sub(r"\W+", "_", name))
    msg = blob + "\n" + err
    okc = rc != 0 and ("error" in msg or "fatal" in msg) \
        and (needle is None or needle.lower() in msg.lower())
    check(okc, "rejection '%s' expected %r, rc=%d msg=%s"
          % (name, needle, rc, msg.strip()[-220:]))


def zone_file(name, text):
    path = os.path.join(TMP, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path


N, DX, DT = 10, 10.0, 0.02
D_PIPE, ROUGH, DP_DRIVE = 0.05, 0.0, 2.0e6
RHO_L0, RHO_G0 = 800.0, 20.0
MUL0, MUG0 = 0.005, 1.0e-5
GAS_R, T0 = 500.0, 300.0
LIGHT_IDX = list(range(5))
HEAVY_IDX = list(range(5, 10))


def zone_of(i):
    return LIGHT if i < 5 else HEAVY


# =============================================================== Part A =====
print("Part A: t=0 zone assignment and tabulated PVT values (caseMixed)")
outM = run_file(CASE_MIXED)
framesM, zonesM = parse(outM)
textM = open(CASE_MIXED, encoding="utf-8").read()

check(len(zonesM) == 2, "two fluidZones expected, got %d" % len(zonesM))
if len(zonesM) == 2:
    zl, zh = zonesM
    check(zl["name"] == "Light" and near(zl["fr"], 0) and near(zl["to"], 50),
          "Light zone declaration range: %r" % (zl,))
    check(zh["name"] == "Heavy" and near(zh["fr"], 50) and near(zh["to"], 100),
          "Heavy zone declaration range: %r" % (zh,))
    check(zl["tabulated"] and zh["tabulated"],
          "both zone declarations must carry tabulated true")
    check(all(near(a, b, atol=1e-12) for a, b in
              zip(zl["z"], [0.80, 0.15, 0.05])),
          "Light zone z must be 0.80/0.15/0.05: %r" % zl["z"])
    check(all(near(a, b, atol=1e-12) for a, b in
              zip(zh["z"], [0.50, 0.30, 0.20])),
          "Heavy zone (no compositional block) must inherit case z0: %r"
          % zh["z"])
    for ln in outM.splitlines():
        if "fluidZone Light" in ln:
            check(ln.rstrip().endswith("tabulated true"),
                  "Light declaration must end with 'tabulated true': %r" % ln)
        if "fluidZone Heavy" in ln:
            check(ln.rstrip().endswith("tabulated true"),
                  "Heavy declaration must end with 'tabulated true': %r" % ln)
ok("declarations: Light and Heavy both tabulated true, compositions mapped")

check(len(framesM) == 11, "expected 11 frames (t=0..0.2), got %d"
      % len(framesM))
f0 = framesM[0]
check(near(f0["t"], 0.0) and near(f0["vm"], 0.0),
      "frame 0 must be t=0, vm=0: %r" % {k: f0[k] for k in ("t", "vm")})

P_L0 = table_invert(LIGHT, RHO_G0)
P_H0 = table_invert(HEAVY, RHO_G0)
check(near(P_L0, 2.3333333333333335e6, atol=1e-6),
      "independent Light inversion of rhoG 20: %.12g" % P_L0)
check(near(P_H0, 2.0e6, atol=1e-6),
      "independent Heavy inversion of rhoG 20: %.12g" % P_H0)

for i in range(N):
    c = f0["cells"][i]
    tab = zone_of(i)
    p_exp = table_invert(tab, RHO_G0)
    rl, mul, mug = tab_values(tab, p_exp)
    tag = "cell %d" % i
    check(near(c.get("alpha", -1), 0.5, atol=1e-12), tag + " alpha 0.5")
    check(near(c.get("aPvt", -1), 0.5, atol=1e-12), tag + " aPvt 0.5")
    check(near(c.get("mG", -1), 100.0, atol=1e-10), tag + " mG 100")
    check(near(c.get("pPvt", -1), p_exp, atol=1e-6),
          tag + " pPvt %.12g vs independent %.12g" % (c.get("pPvt"), p_exp))
    check(near(c.get("p", -1), c.get("pPvt", -2), rtol=1e-10),
          tag + " 12-digit p must match 17-digit pPvt: %r vs %r"
          % (c.get("p"), c.get("pPvt")))
    check(near(c.get("rGt", -1), RHO_G0, atol=1e-12),
          tag + " rGt must be inventory density 20: %r" % c.get("rGt"))
    check(near(c.get("rLt", -1), rl, rtol=1e-12),
          tag + " rLt %r vs table %.15g" % (c.get("rLt"), rl))
    check(near(c.get("muLt", -1), mul, rtol=1e-12),
          tag + " muLt %r vs table %.15g" % (c.get("muLt"), mul))
    check(near(c.get("muGt", -1), mug, rtol=1e-12),
          tag + " muGt %r vs table %.15g" % (c.get("muGt"), mug))
    z_exp = [0.80, 0.15, 0.05] if i < 5 else [0.50, 0.30, 0.20]
    check(all(near(c.get("z%d" % k, -1), z_exp[k], atol=1e-12)
              for k in range(3)),
          tag + " t=0 zone z mismatch: %r" % [c.get("z%d" % k)
                                             for k in range(3)])

check(near(f0["cells"][0]["pPvt"] - f0["cells"][5]["pPvt"],
           333333.3333333335, atol=1e-6),
      "same inventory must price 333333.33 Pa apart in the two zones: %r"
      % (f0["cells"][0]["pPvt"] - f0["cells"][5]["pPvt"]))
check(near(f0["cells"][0]["rLt"], 807.5, atol=1e-9)
      and near(f0["cells"][0]["muLt"], 0.004833333333333333, rtol=1e-12)
      and near(f0["cells"][0]["muGt"], 1.1333333333333334e-5, rtol=1e-12),
      "Light t=0 interpolation values: rLt %.12g muLt %.12g muGt %.12g"
      % (f0["cells"][0]["rLt"], f0["cells"][0]["muLt"],
         f0["cells"][0]["muGt"]))
check(near(f0["cells"][5]["rLt"], 880.0, atol=1e-9)
      and near(f0["cells"][5]["muLt"], 0.015, atol=1e-12)
      and near(f0["cells"][5]["muGt"], 3.0e-5, atol=1e-15),
      "Heavy t=0 exact node values: rLt %.12g muLt %.12g muGt %.12g"
      % (f0["cells"][5]["rLt"], f0["cells"][5]["muLt"],
         f0["cells"][5]["muGt"]))
ok("t=0 table inversion, interpolation, rGt and p column consistency")

# =============================================================== Part B =====
print("Part B: conservation and momentum replay from the reported frames")
max_da = max_dm = max_dp = 0.0
max_drl = max_dmul = max_dmug = max_drg = max_dpcol = 0.0
max_res = 0.0
min_res_decl = float("inf")
max_dm_decl = 0.0
for k in range(1, len(framesM)):
    cur, prev = framesM[k], framesM[k - 1]
    for i in range(N):
        c, pv = cur["cells"][i], prev["cells"][i]
        tab = zone_of(i)
        # liquid holdup: upwind finite-volume recursion on the reported F
        F0 = cur["faces"][i][0]
        F1 = cur["faces"][i + 1][0]
        a_new = min(max(pv["aPvt"] + DT / DX * (F0 - F1), 0.0), 1.0)
        max_da = max(max_da, abs(a_new - c["aPvt"]))
        # gas mass inventory: flux rhoUp*G with table boundary densities
        gm = []
        gm_decl = []
        for j in range(N + 1):
            G = cur["faces"][j][1]
            if j == 0:
                rho = table_value(LIGHT["p"], LIGHT["rhoG"], 4.0e6)
            elif j == N:
                rho = table_value(HEAVY["p"], HEAVY["rhoG"], 2.0e6)
            else:
                up = prev["cells"][j - 1]["aPvt"] if G >= 0 \
                    else prev["cells"][j]["aPvt"]
                uidx = j - 1 if G >= 0 else j
                rho = prev["cells"][uidx]["mG"] / ((1.0 - up) * DX)
            gm.append(rho * G)
            gm_decl.append((RHO_G0 if j in (0, N) else rho) * G)
        m_new = max(pv["mG"] - DT * (gm[i + 1] - gm[i]), 0.0)
        m_decl = max(pv["mG"] - DT * (gm_decl[i + 1] - gm_decl[i]), 0.0)
        max_dm = max(max_dm, abs(m_new - c["mG"]))
        max_dm_decl = max(max_dm_decl, abs(m_decl - c["mG"]))
        # pressure inversion from the reported inventory
        rho_inv = c["mG"] / ((1.0 - c["aPvt"]) * DX)
        p_new = table_invert(tab, rho_inv)
        max_dp = max(max_dp, abs(p_new - c["pPvt"]))
        # table properties at the reported p and inventory density
        rl, mul, mug = tab_values(tab, c["pPvt"])
        max_drl = max(max_drl, abs(rl - c["rLt"]) / max(abs(rl), 1e-300))
        max_dmul = max(max_dmul, abs(mul - c["muLt"]) / max(abs(mul), 1e-300))
        max_dmug = max(max_dmug, abs(mug - c["muGt"]) / max(abs(mug), 1e-300))
        max_drg = max(max_drg, abs(rho_inv - c["rGt"])
                      / max(abs(rho_inv), 1e-300))
        max_dpcol = max(max_dpcol, abs(c["p"] - c["pPvt"])
                        / max(abs(c["pPvt"]), 1e-300))
        check(near(c["alpha"], c["aPvt"], atol=1e-12),
              "frame %d cell %d alpha/aPvt diverged" % (k, i))
    # lumped momentum row with the previous frame's (frozen) table state
    u, uo = cur["vm"], prev["vm"]
    rho_arr, mu_arr, rho_decl = [], [], []
    for i in range(N):
        pv = prev["cells"][i]
        a = pv["aPvt"]
        rho_arr.append(a * pv["rLt"] + (1.0 - a) * pv["rGt"])
        mu_arr.append(a * pv["muLt"] + (1.0 - a) * pv["muGt"])
        rho_decl.append(a * RHO_L0 + (1.0 - a) * pv["rGt"])

    def friction(rhos, mus):
        fr = 0.0
        for i in range(N):
            re = rhos[i] * abs(u) * D_PIPE / mus[i]
            fr += churchill(re) * (DX / D_PIPE) \
                * 0.5 * rhos[i] * u * abs(u)
        return fr

    rho_bar = sum(rho_arr) / N
    res = rho_bar * (N * DX) * (u - uo) / DT \
        + friction(rho_arr, mu_arr) - DP_DRIVE
    res_decl = (sum(rho_decl) / N) * (N * DX) * (u - uo) / DT \
        + friction(rho_decl, [0.5 * MUL0 + 0.5 * MUG0] * N) - DP_DRIVE
    max_res = max(max_res, abs(res))
    min_res_decl = min(min_res_decl, abs(res_decl))
    check(abs(res) < 1e-3,
          "step %d momentum residual %.3e Pa (table state)" % (k, res))
    check(abs(res_decl) > 1e3,
          "step %d declared-constant residual %.3e Pa must stay large"
          % (k, res_decl))

check(max_da <= 1e-12, "alpha recursion max diff %.3e" % max_da)
check(max_dm <= 1e-8, "gas mass recursion max diff %.3e" % max_dm)
check(max_dp <= 1e-5, "pressure inversion max diff %.3e Pa" % max_dp)
check(max_drl <= 1e-12 and max_dmul <= 1e-12 and max_dmug <= 1e-12,
      "table lookup drift rhoL %.2e muL %.2e muG %.2e"
      % (max_drl, max_dmul, max_dmug))
check(max_drg <= 1e-12, "rGt/inventory mismatch %.2e" % max_drg)
check(max_dpcol <= 1e-10, "p/pPvt column mismatch %.2e" % max_dpcol)
check(max_dm_decl > 1e-3,
      "declared boundary density counterfactual should miss mG: %.3e"
      % max_dm_decl)
check(max_res < 1e-3 and min_res_decl > 1e3,
      "momentum replay: table max %.2e Pa, declared min %.2e Pa"
      % (max_res, min_res_decl))
ok("alpha %.2e, mG %.2e, p %.2e, momentum residual %.2e Pa (declared %.2e)"
   % (max_da, max_dm, max_dp, max_res, min_res_decl))

# table values must actually move with p over the run
fl = framesM[-1]
dp_last = abs(fl["cells"][0]["pPvt"] - f0["cells"][0]["pPvt"])
check(dp_last > 1e3, "cell 0 pressure must move with the flow: %.3f Pa"
      % dp_last)
check(abs(fl["cells"][0]["rLt"] - f0["cells"][0]["rLt"]) > 1e-3,
      "Light rLt must follow p over the run")
check(near(fl["t"], 0.2, atol=1e-12),
      "last frame time must be 0.2: %r" % fl["t"])
ok("pressure and table properties evolve and re-price on every frame")

# =============================================================== Part C =====
print("Part C: table-end clamping on a sealed static line (caseClamp)")
outC = run_file(CASE_CLAMP)
framesC, zonesC = parse(outC)
check(len(zonesC) == 1 and zonesC[0]["tabulated"],
      "caseClamp expects one tabulated zone")
check(len(framesC) == 6, "caseClamp expects 6 frames, got %d"
      % len(framesC))
for k, fr in enumerate(framesC):
    check(near(fr["vm"], 0.0, atol=1e-14) and near(fr["dp"], 0.0, atol=1e-12),
          "frame %d sealed state must be static: vm=%r dp=%r"
          % (k, fr["vm"], fr["dp"]))

# fills: lo section 0 gas 5, hi section 5 gas 200, default gas 20
CLAMP_EXPECT = {0: (25.0, 1.0e6, 10.0, 820.0, 0.006, 1.0e-5),
                5: (1000.0, 8.0e6, 120.0, 760.0, 0.002, 1.9e-5)}
for i in range(N):
    c = framesC[0]["cells"][i]
    if i in CLAMP_EXPECT:
        mg, p, rg, rl, mul, mug = CLAMP_EXPECT[i]
    else:
        mg = 100.0
        p = table_invert(CLAMP, 20.0)
        rg = 20.0
        rl, mul, mug = tab_values(CLAMP, p)
    tag = "clamp cell %d" % i
    check(near(c["aPvt"], 0.5, atol=1e-12), tag + " aPvt 0.5")
    check(near(c["mG"], mg, atol=1e-10), tag + " mG %.12g" % mg)
    check(near(c["pPvt"], p, atol=1e-6),
          tag + " pPvt %.12g vs %.12g" % (c["pPvt"], p))
    check(near(c["rGt"], rg, atol=1e-12),
          tag + " rGt %.12g vs %.12g" % (c["rGt"], rg))
    check(near(c["rLt"], rl, rtol=1e-12), tag + " rLt %r vs %.15g"
          % (c["rLt"], rl))
    check(near(c["muLt"], mul, rtol=1e-12), tag + " muLt %r vs %.15g"
          % (c["muLt"], mul))
    check(near(c["muGt"], mug, rtol=1e-12), tag + " muGt %r vs %.15g"
          % (c["muGt"], mug))
    check(near(c["p"], c["pPvt"], rtol=1e-10),
          tag + " p column vs pPvt")

check(near(framesC[0]["cells"][0]["pPvt"], 1.0e6, atol=1e-9)
      and near(framesC[0]["cells"][5]["pPvt"], 8.0e6, atol=1e-9),
      "clamped pressures must sit on the table ends 1e6 / 8e6")

# sealed static: every frame repeats the t=0 state exactly
for k in range(1, len(framesC)):
    for i in range(N):
        c, c0 = framesC[k]["cells"][i], framesC[0]["cells"][i]
        for key in ("aPvt", "mG", "pPvt", "rGt", "rLt", "muLt", "muGt"):
            check(near(c[key], c0[key], atol=1e-12),
                  "frame %d cell %d %s drifted: %r vs %r"
                  % (k, i, key, c[key], c0[key]))
ok("clamping at both table ends, interior exact, sealed state static")

# =============================================================== Part D =====
print("Part D: compositional-only twin without tables (caseAllComp)")
outT = run_file(CASE_ALLCOMP)
framesT, zonesT = parse(outT)
check(len(zonesT) == 2 and not any(z["tabulated"] for z in zonesT),
      "caseAllComp zones must not be tabulated: %r"
      % [z["tabulated"] for z in zonesT])
check("tabulated" not in outT,
      "caseAllComp output must not mention tabulated")
check("aPvt" not in outT and "pPvt" not in outT and "rLt" not in outT,
      "caseAllComp output must not carry table report columns")
check(len(framesT) == len(framesM),
      "twin frame count must match: %d vs %d"
      % (len(framesT), len(framesM)))
for i in range(N):
    c = framesT[0]["cells"][i]
    tag = "twin cell %d" % i
    check(near(c["p"], RHO_G0 * GAS_R * T0, atol=1e-3),
          tag + " t=0 ideal-gas p must be 3e6: %r" % c["p"])
    check(not any(k in c for k in ("aPvt", "mG", "pPvt", "rGt", "rLt",
                                   "muLt", "muGt")),
          tag + " must not carry table columns")
    z_exp = [0.80, 0.15, 0.05] if i < 5 else [0.50, 0.30, 0.20]
    check(all(near(c.get("z%d" % k, -1), z_exp[k], atol=1e-12)
              for k in range(3)),
          tag + " composition tracer mismatch")
check(abs(framesT[-1]["vm"] - framesM[-1]["vm"]) > 0.1,
      "twins must diverge: vm %.6g vs %.6g"
      % (framesT[-1]["vm"], framesM[-1]["vm"]))
check(abs(framesT[0]["cells"][0]["p"] - framesM[0]["cells"][0]["p"]) > 1e5,
      "twins must price t=0 pressure differently")
ok("tables removed: ideal-gas p=3e6, no table columns, diverging trajectory")

# =============================================================== Part E =====
print("Part E: loud refusals")
base = textM
ZLF = '"zoneLight.dict"'
ZHF = '"zoneHeavy.dict"'

# --- cross gates on a tabulated deck
expect_fatal("no gasR switch",
             must_replace(base, "gasR 500; ", "", "gasr"),
             "needs the gas EOS switch")
expect_fatal("sixEquation conflict",
             replace_block(
                 must_replace(
                     base,
                     "closure { stratified off; model wallis; slipVelocity 0; }",
                     "closure { stratified off; model dynamic; slipVelocity 0; }",
                     "dyn"),
                 "time",
                 ["sixEquation { uG0 3.0; uL0 1.0; implicitPV true; }", "",
                  "time { dt 0.02; endTime 0.2; reportEvery 1; }"]),
             "conflicts with sixEquation{}")
expect_fatal("acoustics conflict",
             must_replace(base, "boundaries\n{",
                          "acoustics { enable true; initialGauge 1e5; }\n\n"
                          "boundaries\n{", "acoust"),
             "conflicts with acoustics{}")
expect_fatal("slugTracking conflict",
             must_replace(base, "boundaries\n{",
                          "slugTracking { enable true; slugVelocity 1.5; }\n\n"
                          "boundaries\n{", "slug"),
             "conflicts with slugTracking{}")
expect_fatal("terrain conflict",
             must_replace(base, "boundaries\n{",
                          "terrain { minDepth 0; slugVelocity 0.5; }\n\n"
                          "boundaries\n{", "terrain"),
             "conflicts with terrain{}")
expect_fatal("purgeWave conflict",
             must_replace(base, "boundaries\n{",
                          "purgeWave { enable true; gasCapTime 20; }\n\n"
                          "boundaries\n{", "purge"),
             "conflicts with purgeWave{}")
expect_fatal("composition flashFeedback conflict",
             must_replace(base, "    nHexane 0.2;\n}",
                          "    nHexane 0.2;\n    flashFeedback true;\n}",
                          "fb"),
             "conflicts with composition flashFeedback true")
FEED_COMP = ("methane 0.5; propane 0.3; nHexane 0.2; ")
expect_fatal("feed momentum conflict",
             must_replace(base, "boundaries\n{",
                          "feed { inj { from 0; to 10; liquidRate 0.002;"
                          " gasRate 0.01; gasVelocity 20; " + FEED_COMP
                          + "} }\n\nboundaries\n{", "feedv"),
             "conflicts with a tabulated fluidZones")
expect_fatal("feed temperature conflict",
             must_replace(base, "boundaries\n{",
                          "feed { inj { from 0; to 10; liquidRate 0.002;"
                          " gasRate 0.01; temperature 350; " + FEED_COMP
                          + "} }\nthermal { wallHeatTransfer 5;"
                          " wallModel constant; wallTemperature 280; }\n\n"
                          "boundaries\n{", "feedt"),
             "conflicts with a tabulated fluidZones")
expect_fatal("case eos pengRobinson conflict",
             must_replace(base, "composition\n{",
                          "composition\n{\n    eos pengRobinson;", "eos"),
             "together with case composition eos pengRobinson")

# --- malformed zone tables
H = "fluid { pvt { "
PT = "pressure ( 1.0e6 2.0e6 4.0e6 8.0e6 ); "
RL = "rhoL ( 820 810 795 760 ); "
RG = "rhoG ( 10 16 40 120 ); "
ML = "muL ( 0.006 0.005 0.004 0.002 ); "
MG = "muG ( 1.0e-5 1.1e-5 1.3e-5 1.9e-5 ); "
TAIL = "temperature 300; } }"


def zreject(name, ztext, needle):
    expect_fatal(name,
                 must_replace(base, "file " + ZLF,
                              'file "%s"' % zone_file(
                                  re.sub(r"\W+", "_", name) + "_zone.dict",
                                  ztext),
                              name),
                 needle)


zreject("partial table", H + PT + RL + RG + ML + TAIL,
        "declares a partial two-phase PVT table")
zreject("rhoL length", H + PT + "rhoL ( 820 810 795 ); " + RG + ML + MG + TAIL,
        "rhoL needs one value per pressure node")
zreject("muG length", H + PT + RL + RG + ML
        + "muG ( 1.0e-5 1.1e-5 ); " + TAIL,
        "muG needs one value per pressure node")
zreject("non-ascending pressure",
        H + "pressure ( 1.0e6 4.0e6 2.0e6 8.0e6 ); " + RL + RG + ML + MG
        + TAIL, "pressures must strictly ascend")
zreject("zero pressure", H + "pressure ( 0 2.0e6 4.0e6 8.0e6 ); "
        + RL + RG + ML + MG + TAIL, "pressures must be positive and finite")
zreject("zero rhoL", H + PT + "rhoL ( 820 810 0 760 ); " + RG + ML + MG
        + TAIL, "rhoL values must be positive and finite")
zreject("negative muG", H + PT + RL + RG + ML
        + "muG ( 1.0e-5 -1.1e-5 1.3e-5 1.9e-5 ); " + TAIL,
        "muG values must be positive and finite")
zreject("non-ascending rhoG", H + PT + RL + "rhoG ( 10 16 16 120 ); "
        + ML + MG + TAIL, "rhoG must strictly ascend with pressure")
zreject("rhoL below rhoG", H + PT + "rhoL ( 8 810 795 760 ); " + RG + ML
        + MG + TAIL, "rhoL must exceed rhoG")
zreject("unknown pvt key", H + PT + RL + RG + ML + MG + "foo 1; " + TAIL,
        "fluid pvt declares key 'foo'")
zreject("non-list rhoL", H + PT + "rhoL 5; " + RG + ML + MG + TAIL,
        "rhoL must be a numeric list")
zreject("non-list pressure", H + "pressure 1e6; " + RL + RG + ML + MG
        + TAIL, "pressure must be a numeric list")
zreject("single pressure node", H + "pressure ( 1.0e6 ); rhoL ( 820 );"
        " rhoG ( 10 ); muL ( 0.006 ); muG ( 1.0e-5 ); " + TAIL,
        "at least two pressure nodes")
zreject("single-phase rho/mu table",
        "fluid { pvt { pressure ( 1.0e6 3.0e6 ); rho ( 1.0 2.0 );"
        " mu ( 1e-5 2e-5 ); temperature 300; } }",
        "tabulated rho/mu PVT")
zreject("no compositional and no table",
        "fluid { pvt { pressure ( 1.0e6 3.0e6 ); temperature 300; } }",
        "needs a fluid pvt compositional block")
zreject("zone blackoil", "fluid { blackoil { gasGravity 0.65; } }",
        "declares blackoil")

# a valid table without compositional still runs (Heavy is the witness)
check(all("tabulated true" in ln for ln in outM.splitlines()
          if "fluidZone" in ln), "both tabulated declarations accepted")
ok("all cross gates and malformed zone tables refused loudly")

print("")
print("checks: %d, failures: %d" % (NCHECK, len(FAILS)))
if FAILS:
    raise SystemExit(1)
print("ALL GREEN")
