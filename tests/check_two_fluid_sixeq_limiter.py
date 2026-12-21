#!/usr/bin/env python3
"""5.543 (P0-1): opt-in MUSCL/TVD limiter on the explicit six-equation
holdup faces and the phase-velocity self-advection flux
(chflow-1d-twofluid).

usage: check_two_fluid_sixeq_limiter.py <exe> <caseLimiter>

With `sixEquation { ..., limiter minmod|vanLeer|MC|superbee; }` the explicit
transport reconstructs the holdup faces with the limited slopes
  slope_i = phi(r_i) (a_i - a_{i-1}),  r_i = (a_{i+1} - a_i)/(a_i - a_{i-1}),
  phi: minmod min(r,1); vanLeer 2r/(1+r); MC min(2r,(1+r)/2,2);
       superbee max(min(2r,1), min(r,2));  phi = 0 for r <= 0,
and feeds the reconstructed states (clamped to [0,1]) into the same
godunovQuadratic flux. 5.547: the boundary cells use the linear-extrapolation
ghost (2 q_0 - q_1 / 2 q_{n-1} - q_{n-2}), whose limited slope is the
one-sided cell difference, so the boundary faces are reconstructed as well
(inlet: exterior stays the Dirichlet state, interior = a[0] - 0.5 s_0;
outlet: zero-gradient exterior = a[n-1] + 0.5 s_{n-1}). With convection true
the phase-velocity u^2/2 self-advection flux is reconstructed the same way
(the sign of the face mean selects the donor; boundary faces use the
extrapolated face velocity). Undeclared / `limiter none` leaves every frame
byte-identical to the key-deleted deck. 5.544 extends the limiter to the
implicitPV block-Newton arm (reconstructed faces in its Lax-Friedrichs
holdup flux and upwind u^2/2 convection flux, slopes frozen per Newton
solve and refreshed in an outer Picard loop); this checker stays on the
explicit arm and only asserts that the combination now runs.

Part A: base deck (smooth ten-cell bump) replays under the first-order branch
        and each of the four limiters replays under its own branch, frame by
        frame, in uG, uL and the transported holdup alpha.
Part B: key-deleted vs `limiter none` byte identity.
Part C: the limiters change the holdup/velocity measurably, keep holdup inside
        the initial bounds, and do not grow the total variation (TVD).
Part D: limiter with convection false still reconstructs the holdup faces
        while leaving the phase momentum rows untouched.
Part E: malformed or conflicting declarations are refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-sixeqlimiter-")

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


# deck constants transcribed from tests/cases/twoFluidSixEqLimiter/caseLimiter.dict
D = 0.2
L = 10.0
N = 10
DX = L / N
DT = 0.004
RHOL = 900.0
MUL = 0.005
MUG = 1e-5
GASR = 500.0
T0 = 300.0
ROUGH = 1e-4
DRAG = 2.0
RR = ROUGH / D
INLET_ALPHA = 0.5

LIMITERS = ["minmod", "vanLeer", "MC", "superbee"]


def tvd_phi(lim, r):
    if r <= 0.0:
        return 0.0
    if lim == "minmod":
        return min(r, 1.0)
    if lim == "vanLeer":
        return 2.0 * r / (1.0 + r)
    if lim == "MC":
        return min(min(2.0 * r, 0.5 * (1.0 + r)), 2.0)
    if lim == "superbee":
        return max(min(2.0 * r, 1.0), min(r, 2.0))
    raise ValueError(lim)


def limited_slopes(lim, a):
    if lim is None:
        return [0.0] * len(a)
    s = []
    n = len(a)
    for i in range(n):
        # 5.547: linear-extrapolation ghost at the boundary cells (r == 1 ->
        # phi(1) == 1, the one-sided cell difference), so the boundary faces
        # reconstruct like the interior ones.
        aL = (2.0 * a[0] - a[1]) if (i == 0 and n > 1) else \
            (a[0] if i == 0 else a[i - 1])
        aR = (2.0 * a[-1] - a[-2]) if (i == n - 1 and n > 1) else \
            (a[-1] if i == n - 1 else a[i + 1])
        s1 = a[i] - aL
        if s1 == 0.0:
            s.append(0.0)
        else:
            s2 = aR - a[i]
            s.append(tvd_phi(lim, s2 / s1) * s1)
    return s


def conv_gradient(u, lim=None):
    """Upwind conservative flux gradient of u^2/2.

    lim None: donor-cell / first-order (5.522). Otherwise MUSCL states;
    5.547: boundary faces use the extrapolated boundary-cell face velocity
    (u[0] - 0.5 s_0 at j=0, u[-1] + 0.5 s_{n-1} at j=n).
    """
    n = len(u)
    g = []
    if lim is None:
        def flux(ul, ur):
            return 0.5 * ul * ul if 0.5 * (ul + ur) >= 0.0 else 0.5 * ur * ur

        for i in range(n):
            fl = 0.5 * u[0] * u[0] if i == 0 else flux(u[i - 1], u[i])
            fr = 0.5 * u[-1] * u[-1] if i == n - 1 else flux(u[i], u[i + 1])
            g.append((fr - fl) / DX)
        return g
    slope = limited_slopes(lim, u)

    def face_flux(j):
        if j == 0:
            v0 = u[0] - 0.5 * slope[0]
            return 0.5 * v0 * v0
        if j == n:
            vn = u[-1] + 0.5 * slope[-1]
            return 0.5 * vn * vn
        uL = u[j - 1] + 0.5 * slope[j - 1]
        uR = u[j] - 0.5 * slope[j]
        donor = uL if 0.5 * (uL + uR) >= 0.0 else uR
        return 0.5 * donor * donor

    for i in range(n):
        g.append((face_flux(i + 1) - face_flux(i)) / DX)
    return g


def wall(rho, mu, u):
    v = abs(u)
    if v == 0.0:
        return 0.0
    re = rho * v * D / mu
    return churchill(re, RR) * 0.5 * rho * v * u / D


def phase_step(prev_cells, lim=None, conv=True):
    a = [c["alpha"] for c in prev_cells]
    p = [c["p"] for c in prev_cells]
    oldG = [c["uG"] for c in prev_cells]
    oldL = [c["uL"] for c in prev_cells]
    rhoG = [p[i] / (GASR * T0) for i in range(N)]
    cg = conv_gradient(oldG, lim) if conv else [0.0] * N
    cl = conv_gradient(oldL, lim) if conv else [0.0] * N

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

    # mixture velocity after the momentum rows (old holdup, new velocities);
    # cell gas density from the reported EOS pressure, as in the code.
    num, den = 0.0, 0.0
    for i in range(N):
        ag = 1.0 - a[i]
        num += DX * (ag * rhoG[i] * uG[i] + a[i] * RHOL * uL[i])
        den += DX * (ag * rhoG[i] + a[i] * RHOL)
    vm = num / den
    slip = [uG[i] - uL[i] for i in range(N)]
    return uG, uL, vm, slip


def godunov_quadratic(qa, qb, qc, aL, aR):
    """Exact copy of godunovQuadratic in twoFluid.cpp: convex/concave shock
    branch on the jump, sonic state clamped into the jump on a rarefaction,
    plain upwind for the linear flux."""
    fL = qc + aL * (qb + qa * aL)
    if aL == aR:
        return fL
    fR = qc + aR * (qb + qa * aR)
    shock = aL > aR if qa > 0.0 else aL < aR
    if shock:
        s = (fL - fR) / (aL - aR)
        return fL if s >= 0.0 else fR
    if qa == 0.0:
        return fL if qb >= 0.0 else fR
    sonic = -qb / (2.0 * qa)
    lo, hi = min(aL, aR), max(aL, aR)
    a = min(max(sonic, lo), hi)
    return qc + a * (qb + qa * a)


def holdup_step(prev_cells, lim=None, conv=True):
    a = [c["alpha"] for c in prev_cells]
    uG, uL, vm, slip = phase_step(prev_cells, lim, conv)
    slope = limited_slopes(lim, a)
    flux = [0.0] * (N + 1)
    if lim is None:
        aR0 = a[0]
        aN = a[-1]
    else:
        aR0 = min(max(a[0] - 0.5 * slope[0], 0.0), 1.0)
        aN = min(max(a[-1] + 0.5 * slope[-1], 0.0), 1.0)
    flux[0] = godunov_quadratic(slip[0], vm - slip[0], 0.0, INLET_ALPHA, aR0)
    for j in range(1, N):
        if lim is None:
            aL, aR = a[j - 1], a[j]
        else:
            aL = min(max(a[j - 1] + 0.5 * slope[j - 1], 0.0), 1.0)
            aR = min(max(a[j] - 0.5 * slope[j], 0.0), 1.0)
        s = 0.5 * (slip[j - 1] + slip[j])
        flux[j] = godunov_quadratic(s, vm - s, 0.0, aL, aR)
    sN = slip[N - 1]
    flux[N] = sN * aN * aN + (vm - sN) * aN
    anew = []
    for i in range(N):
        v = a[i] + DT / DX * (flux[i] - flux[i + 1])
        anew.append(min(max(v, 0.0), 1.0))
    return uG, uL, anew


def replay(frames, lim=None, conv=True):
    eu, el, ea = 0.0, 0.0, 0.0
    for k in range(1, len(frames)):
        uG, uL, anew = holdup_step(frames[k - 1]["cells"], lim, conv)
        for i in range(N):
            c = frames[k]["cells"][i]
            eu = max(eu, rel(uG[i], c["uG"]))
            el = max(el, rel(uL[i], c["uL"]))
            ea = max(ea, rel(anew[i], c["alpha"]))
    return eu, el, ea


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


def with_limiter(word="", conv=True):
    tail = "convection %s;" % ("true" if conv else "false")
    if word:
        tail += " limiter %s;" % word
    return ON.replace("convection true;", tail)


def tv(alpha):
    return sum(abs(alpha[i + 1] - alpha[i]) for i in range(len(alpha) - 1))


# ---- Part A: replay under every limiter ------------------------------------
print("Part A: per-frame replay (base + four limiters)")
TEXT = open(CASE, encoding="utf-8").read()
base_out = run_file(CASE)
base_fr = parse(base_out)
check(len(base_fr) == 26, "A: 26 frames expected (t=0..0.1), got %d"
      % len(base_fr))
check(len(base_fr[0]["cells"]) == N, "A: frame 0 has %d cells, got %d"
      % (N, len(base_fr[0]["cells"])))
eu, el, ea = replay(base_fr, None, True)
check(eu < 1e-8, "A: base first-order replay closes in uG (%.3e)" % eu)
check(el < 1e-8, "A: base first-order replay closes in uL (%.3e)" % el)
check(ea < 1e-8, "A: base first-order replay closes in alpha (%.3e)" % ea)

frames = {"base": base_fr}
outs = {"base": base_out}
for lim in LIMITERS:
    txt = must_replace(TEXT, ON, with_limiter(lim), lim)
    out, _, _ = run(txt, "lim" + lim)
    fr = parse(out)
    frames[lim] = fr
    outs[lim] = out
    check(len(fr) == 26, "A: %s has 26 frames, got %d" % (lim, len(fr)))
    eu, el, ea = replay(fr, lim, True)
    check(eu < 1e-8, "A: %s replay closes in uG (%.3e)" % (lim, eu))
    check(el < 1e-8, "A: %s replay closes in uL (%.3e)" % (lim, el))
    check(ea < 1e-8, "A: %s replay closes in alpha (%.3e)" % (lim, ea))
ok("Part A complete")

# ---- Part B: disabled twin byte identity -----------------------------------
print("Part B: limiter none / off twins")
for word in ["none", "off"]:
    txt = must_replace(TEXT, ON, with_limiter(word), "B_" + word)
    out, _, _ = run(txt, "lim" + word)
    check(out == base_out,
          "B: limiter %s output is byte-identical to the deleted key" % word)
ok("Part B complete")

# ---- Part C: measurable effect, bounds and TVD -----------------------------
print("Part C: limiter effect, holdup bounds and TVD")
a0 = [c["alpha"] for c in base_fr[0]["cells"]]
amin, amax = min(a0), max(a0)
tv0 = tv(a0)
base_final = [c["alpha"] for c in base_fr[-1]["cells"]]
for lim in LIMITERS:
    fr = frames[lim]
    af = [c["alpha"] for c in fr[-1]["cells"]]
    dmax = max(abs(x - y) for x, y in zip(af, base_final))
    check(dmax > 1e-6, "C: %s changes the final holdup (max delta %.3e)"
          % (lim, dmax))
    check(min(af) >= amin - 1e-9 and max(af) <= amax + 1e-9,
          "C: %s keeps holdup within the initial bounds (%.6f..%.6f)"
          % (lim, min(af), max(af)))
    tvf = tv(af)
    check(tvf <= tv0 + 1e-9,
          "C: %s does not grow the total variation (%.6f <= %.6f)"
          % (lim, tvf, tv0))
    # every frame stays bounded
    bframe = any(min(c["alpha"] for c in f["cells"]) < amin - 1e-9
                 or max(c["alpha"] for c in f["cells"]) > amax + 1e-9
                 for f in fr)
    check(not bframe, "C: %s stays within bounds on every frame" % lim)
# the four limiters are distinct discretisations
for i, a in enumerate(LIMITERS):
    for b in LIMITERS[i + 1:]:
        fa = [c["alpha"] for c in frames[a][-1]["cells"]]
        fb = [c["alpha"] for c in frames[b][-1]["cells"]]
        dd = max(abs(x - y) for x, y in zip(fa, fb))
        check(dd > 1e-9, "C: %s and %s differ (max delta %.3e)"
              % (a, b, dd))
ok("Part C complete")

# ---- Part D: holdup-only limiter with convection false ---------------------
print("Part D: limiter with convection false")
txt_off = must_replace(TEXT, ON, with_limiter("", conv=False), "D_off")
out_off, _, _ = run(txt_off, "convFalse")
fr_off = parse(out_off)
check(len(fr_off) == 26, "D: disabled-convection deck has 26 frames")
for lim in ["minmod", "superbee"]:
    txt = must_replace(TEXT, ON, with_limiter(lim, conv=False), "D_" + lim)
    out, _, _ = run(txt, "convFalse" + lim)
    fr = parse(out)
    eu, el, ea = replay(fr, lim, False)
    check(eu < 1e-8 and el < 1e-8 and ea < 1e-8,
          "D: %s/convection-false replay closes (%.3e / %.3e / %.3e)"
          % (lim, eu, el, ea))
    # On the first step the momentum rows see the same alpha and no
    # convection, so the reconstructed holdup flux cannot have touched the
    # phase velocities yet; from step 2 the changed holdup feeds the inertia
    # weights and the velocities legitimately follow the new holdup.
    du1 = max(abs(a["uG"] - b["uG"]) for a, b in
              zip(fr[1]["cells"], fr_off[1]["cells"]))
    dl1 = max(abs(a["uL"] - b["uL"]) for a, b in
              zip(fr[1]["cells"], fr_off[1]["cells"]))
    check(du1 < 1e-12 and dl1 < 1e-12,
          "D: %s leaves step-1 phase velocities untouched without convection"
          " (%.3e / %.3e)" % (lim, du1, dl1))
    da = max(abs(a["alpha"] - b["alpha"]) for a, b in
             zip(fr[-1]["cells"], fr_off[-1]["cells"]))
    check(da > 1e-6,
          "D: %s still moves the holdup faces (delta %.3e)" % (lim, da))
ok("Part D complete")

# ---- Part E: refusals ------------------------------------------------------
print("Part E: refusals")


def refuses(mutated, needle, tag):
    out2, err2, rc = run(mutated, tag, expect_zero=False)
    text = out2 + err2
    check(rc != 0 and needle in text,
          "E: %s refused loudly with %r" % (tag, needle))


refuses(must_replace(TEXT, ON, with_limiter("bogus"), "E_word"),
        "sixEquation limiter 'bogus' is not one of", "E_word")
refuses(must_replace(TEXT, ON, ON.replace(
            "sixEquation { ", "sixEquation { enable false; ").replace(
            "convection true;", "convection false; limiter minmod;"),
        "E_disabled"),
        "sixEquation limiter needs the six-equation rows", "E_disabled")
# 5.544: implicitPV true now accepts the limiter (frozen-slope block
# Newton + outer Picard refresh); the run must succeed and move the output
out_pv0, _, _ = run(must_replace(TEXT, ON, ON.replace(
            "convection true;", "convection true; implicitPV true;"),
        "E_pv0"), "limpv0")
out_pv1, _, _ = run(must_replace(TEXT, ON, ON.replace(
            "convection true;",
            "convection true; implicitPV true; limiter MC;"), "E_pv1"),
        "limpv1")
check(out_pv1 != out_pv0,
      "E: implicitPV true accepts limiter MC and changes the output")
# `mc` spelling is accepted and identical to `MC`
txt_mc = must_replace(TEXT, ON, with_limiter("mc"), "E_mc")
out_mc, _, _ = run(txt_mc, "limmc")
check(out_mc == outs["MC"], "E: lowercase 'mc' equals 'MC' byte for byte")
ok("Part E complete")

# ---- summary ----------------------------------------------------------------
if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nALL CHECKS PASSED (%d checks)" % NCHECK)
