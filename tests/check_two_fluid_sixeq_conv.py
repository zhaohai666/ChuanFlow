#!/usr/bin/env python3
"""5.522 (SIXEQCONV): phase self-advection in the explicit six-equation
phase momentum rows (chflow-1d-twofluid).

usage: check_two_fluid_sixeq_conv.py <exe> <caseConv>

With `sixEquation { ..., convection true; }` each explicit phase momentum
row gains the upwind conservative flux gradient of u^2/2:
  conv_p = (F_{i+1/2} - F_{i-1/2}) / dx_i,
  F = u_donor^2 / 2, donor chosen by the sign of the face-mean velocity,
  zero-gradient end ghosts (a uniform phase velocity convects nothing);
the cell acceleration carries -u_p du_p/dx next to the EOS pressure gradient,
gravity, Churchill wall friction and the K = C |uG-uL| interfacial drag (the
explicit form of the 1D two-fluid momentum balance; Patankar, Numerical Heat
Transfer and Fluid Flow, ch. 5; Ferziger & Peric, Computational Methods for
Fluid Dynamics, ch. 4). The same law is applied to the gas-only /
liquid-only degenerate branches and inside the coupled 2x2 phase solve.
Phase self-advection is assembled in both the explicit phase rows and the
implicitPV block-Newton residual/Jacobian (5.523: the combined arm is checked
by check_two_fluid_sixeq_conv_implicit.py); implicitPV true + convection true
now runs the coupled block solve. Undeclared (false), the phase rows stay
byte-identical (`convection false` equals the deleted key byte for byte).

Part A (caseConv.dict): holdup front (head alpha 0.7 vs 0.5) with both ends
at 3 MPa; every frame's (uG, uL) is replayed from the previous frame's
reported alpha, p and phase velocities under the convection=true branch.
Part B: the twin with convection false replays under its own branch, differs
from the key-deleted deck nowhere (byte identity) and moves the last-frame
phase velocities measurably.
Part C: the reverse-flow deck (uG0/uL0 negative) exercises the other donor
sign; the replay closes and the twin difference persists.
Part D: malformed or conflicting declarations are refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE_CONV = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-sixeqconv-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ---- independent closure laws / replay -------------------------------------
def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (1.0 / (a + b)) ** 1.5) ** (1.0 / 12.0)


# deck constants transcribed from tests/cases/twoFluidSixEqConv/caseConv.dict
D = 0.2
L = 10.0
N = 4
DX = L / N
DT = 0.005
RHOL = 900.0
MUL = 0.005
MUG = 1e-5
GASR = 500.0
T0 = 300.0
ROUGH = 1e-4
DRAG = 2.0
RR = ROUGH / D


def conv_gradient(u):
    """Upwind conservative flux gradient of u^2/2 with zero-gradient ends."""
    def flux(ul, ur):
        return 0.5 * ul * ul if 0.5 * (ul + ur) >= 0.0 else 0.5 * ur * ur

    g = []
    for i in range(len(u)):
        fl = 0.5 * u[0] * u[0] if i == 0 else flux(u[i - 1], u[i])
        fr = 0.5 * u[-1] * u[-1] if i == len(u) - 1 else flux(u[i], u[i + 1])
        g.append((fr - fl) / DX)
    return g


def phase_step(prev_cells, conv=True):
    a = [c["alpha"] for c in prev_cells]
    p = [c["p"] for c in prev_cells]
    oldG = [c["uG"] for c in prev_cells]
    oldL = [c["uL"] for c in prev_cells]
    rhoG = [p[i] / (GASR * T0) for i in range(N)]
    cg = conv_gradient(oldG) if conv else [0.0] * N
    cl = conv_gradient(oldL) if conv else [0.0] * N

    def wall(rho, mu, u):
        v = abs(u)
        if v == 0.0:
            return 0.0
        re = rho * v * D / mu
        return churchill(re, RR) * 0.5 * rho * v * u / D

    uG = [0.0] * N
    uL = [0.0] * N
    for i in range(N):
        pL = p[0] if i == 0 else 0.5 * (p[i - 1] + p[i])
        pR = p[N - 1] if i == N - 1 else 0.5 * (p[i] + p[i + 1])
        dpdx = (pR - pL) / DX
        rG = wall(rhoG[i], MUG, oldG[i])
        rL = wall(RHOL, MUL, oldL[i])
        ai = a[i]
        ag = 1.0 - ai
        if ai <= 1e-12:
            uG[i] = oldG[i] + DT * (-dpdx - rG - rhoG[i] * cg[i]) / rhoG[i]
            uL[i] = uG[i]
        elif ag <= 1e-12:
            uL[i] = oldL[i] + DT * (-dpdx - rL - RHOL * cl[i]) / RHOL
            uG[i] = uL[i]
        else:
            mG = ag * rhoG[i] / DT
            mL = ai * RHOL / DT
            K = DRAG * abs(oldG[i] - oldL[i])
            bG = mG * oldG[i] - ag * (dpdx + rG) - ag * rhoG[i] * cg[i]
            bL = mL * oldL[i] - ai * (dpdx + rL) - ai * RHOL * cl[i]
            det = mG * mL + K * (mG + mL)
            uG[i] = ((mL + K) * bG + K * bL) / det
            uL[i] = (K * bG + (mG + K) * bL) / det
    return uG, uL


def replay(frames, conv=True, first_only=False):
    eu, el = 0.0, 0.0
    rng = range(1, 2) if first_only else range(1, len(frames))
    for k in rng:
        uG, uL = phase_step(frames[k - 1]["cells"], conv)
        for i in range(N):
            c = frames[k]["cells"][i]
            eu = max(eu, rel(uG[i], c["uG"]))
            el = max(el, rel(uL[i], c["uL"]))
    return eu, el


# ---- runner / parser -------------------------------------------------------
def run(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s\n%s"
                         % (tag, r.returncode, r.stdout[-800:],
                            r.stderr[-800:]))
    return r.stdout, r.stderr, r.returncode


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def parse(stdout):
    frames = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "cells": []})
        elif not frames:
            continue
        elif tok[0] == "cell":
            c = {}
            it = iter(tok[2:])
            for key, val in zip(it, it):
                try:
                    c[key] = float(val)
                except ValueError:
                    c[key] = val
            c["_i"] = int(tok[1])
            frames[-1]["cells"].append(c)
    return frames


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


ON = "sixEquation { uG0 2.0; uL0 1.0; convection true; }"
OFF = "sixEquation { uG0 2.0; uL0 1.0; convection false; }"
BARE = "sixEquation { uG0 2.0; uL0 1.0; }"

# ---- Part A: forward-flow replay -------------------------------------------
print("Part A: forward convection replay (caseConv)")
TEXT = open(CASE_CONV, encoding="utf-8").read()
out = run_file(CASE_CONV)
fr = parse(out)
check(len(fr) == 21, "A: 21 frames expected (t=0..0.1), got %d" % len(fr))
check(all(abs(c["uG"] - 2.0) < 1e-12 and abs(c["uL"] - 1.0) < 1e-12
          for c in fr[0]["cells"]),
      "A: frame 0 seeds uG=2, uL=1")
check(abs(fr[0]["cells"][0]["alpha"] - 0.7) < 1e-12
      and abs(fr[0]["cells"][2]["alpha"] - 0.5) < 1e-12,
      "A: head-fill holdup front seeds alpha 0.7 / 0.5")
eu, el = replay(fr, True)
check(eu < 1e-8, "A: convection replay closes in uG (max rel %.3e)" % eu)
check(el < 1e-8, "A: convection replay closes in uL (max rel %.3e)" % el)
eu0, el0 = replay(fr, False, first_only=True)
check(eu0 < 1e-10 and el0 < 1e-10,
      "A: the uniform seed convects nothing on step 1 (max rel %.3e / %.3e)"
      % (eu0, el0))
spread = max(c["uG"] for c in fr[-1]["cells"]) \
    - min(c["uG"] for c in fr[-1]["cells"])
check(spread > 1e-4, "A: the velocity spread grows along the line (%.3e)"
      % spread)
ok("Part A complete")

# ---- Part B: disabled twin ------------------------------------------------
print("Part B: convection false twin and byte identity")
txt_off = must_replace(TEXT, ON, OFF, "off")
txt_bare = must_replace(TEXT, ON, BARE, "bare")
out_off, _, _ = run(txt_off, "convOff")
out_bare, _, _ = run(txt_bare, "convBare")
check(out_off == out_bare,
      "B: 'convection false' output is byte-identical to the deleted key")
fr_off = parse(out_off)
eu2, el2 = replay(fr_off, False)
check(eu2 < 1e-8 and el2 < 1e-8,
      "B: disabled twin replay closes under its own branch (%.3e / %.3e)"
      % (eu2, el2))
du = max(abs(a["uG"] - b["uG"]) for a, b in zip(fr[-1]["cells"],
                                                fr_off[-1]["cells"]))
dl = max(abs(a["uL"] - b["uL"]) for a, b in zip(fr[-1]["cells"],
                                                fr_off[-1]["cells"]))
da = max(abs(a["alpha"] - b["alpha"]) for a, b in
         zip(fr[-1]["cells"], fr_off[-1]["cells"]))
check(du > 1e-4, "B: convection moves the last-frame uG (delta %.3e)" % du)
check(dl > 1e-7, "B: convection moves the last-frame uL (delta %.3e)" % dl)
check(da > 1e-8, "B: the velocity change reaches the transported holdup"
      " (delta %.3e)" % da)
ok("Part B complete")

# ---- Part C: reverse-flow deck --------------------------------------------
print("Part C: reverse-flow donor branch")
txt_neg = must_replace(TEXT, "uG0 2.0; uL0 1.0;", "uG0 -2.0; uL0 -1.0;",
                       "neg")
txt_neg_off = must_replace(txt_neg, "convection true;", "convection false;",
                           "negOff")
out_neg, _, _ = run(txt_neg, "convNeg")
out_neg_off, _, _ = run(txt_neg_off, "convNegOff")
frn = parse(out_neg)
fro = parse(out_neg_off)
check(len(frn) == 21, "C: reverse deck has 21 frames, got %d" % len(frn))
check(all(c["uG"] < 0.0 and c["uL"] < 0.0
          for c in frn[-1]["cells"]),
      "C: reverse deck keeps both phases negative at the last frame")
eun, eln = replay(frn, True)
check(eun < 1e-8 and eln < 1e-8,
      "C: reverse convection replay closes (%.3e / %.3e)" % (eun, eln))
euo, elo = replay(fro, False)
check(euo < 1e-8 and elo < 1e-8,
      "C: reverse disabled twin replay closes (%.3e / %.3e)" % (euo, elo))
dun = max(abs(a["uG"] - b["uG"]) for a, b in zip(frn[-1]["cells"],
                                                 fro[-1]["cells"]))
dln = max(abs(a["uL"] - b["uL"]) for a, b in zip(frn[-1]["cells"],
                                                 fro[-1]["cells"]))
check(dun > 1e-4, "C: convection moves reverse uG (delta %.3e)" % dun)
check(dln > 1e-7, "C: convection moves reverse uL (delta %.3e)" % dln)
ok("Part C complete")

# ---- Part D: refusals ------------------------------------------------------
print("Part D: refusals")


def refuses(mutated, needle, tag):
    out2, err2, rc = run(mutated, tag, expect_zero=False)
    text = out2 + err2
    check(rc != 0 and needle in text,
          "D: %s refused loudly with %r" % (tag, needle))


refuses(must_replace(TEXT, "convection true;", "convection maybe;", "D_word"),
        "sixEquation convection must be true or false", "D_word")
refuses(must_replace(TEXT, "sixEquation { uG0",
                     "sixEquation { enable false; uG0", "D_disabled"),
        "sixEquation convection needs the six-equation rows", "D_disabled")
out2, err2, rc = run(must_replace(TEXT, "convection true;",
                                  "convection true; implicitPV true;",
                                  "D_pv"), "D_pv")
check(rc == 0, "D: convection true combines with implicitPV true (5.523)")
refuses(must_replace(TEXT, "convection true;",
                     "convection true; bogus 1;", "D_key"),
        "sixEquation declares unknown key 'bogus'", "D_key")
ok("Part D complete")

# ---- summary ----------------------------------------------------------------
if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nALL CHECKS PASSED (%d checks)" % NCHECK)
