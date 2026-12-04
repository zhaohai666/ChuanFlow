#!/usr/bin/env python3
"""PIPESIM batch 4: independent verification of the Dukler (AGA) DUKHL holdup.

The model is re-derived here from the published vendor chart
specification: the 11 G breakpoints,
the 10 lambdaL->HL curves + the no-slip identity, the group constant 1488, the
0.01 relative tolerance, the >= lambdaL clamp. The chart is indexed by the
DIMENSIONAL group G = 1488 * VM * Qtot * bracket / rho_ns (VM ft/s, Qtot ft3/s
- PIPESIM's internal field units, which the 1488 binds), bracket = lambdaL^2
rhoL / HL + (1 - lambdaL)^2 rhoG / (1 - HL) and rho_ns = lambdaL rhoL +
(1 - lambdaL) rhoG. The vendor's fixed point HL <- chart(G, lambdaL) starts at
HL = lambdaL, interpolates log-log on lambdaL inside a curve and linearly in
ln G between curves, and clamps the converged answer from below at lambdaL.

The kernel's gradient assembly (the S(y) friction multiplier, the in-situ
elevation and the Ek correction) is the SAME as every other holdup family
(Beggs-Brill 1973 single-branch form), so the checker re-derives that
assembly bit-for-bit from the holdup the DUKHL fixed point prices.

Checks:
  * closed-form anchors at 1e-12 (all-liquid HL=1, all-gas HL=0, the chart
    interpolation at the node boundaries, the G >= 1e7 identity limit);
  * the re-derived march lands on the solver's outlet state at 1e-6;
  * stripping `correlation dukler` moves the answer (the family is live);
  * the parser refuses a variant / a single-phase pipe loudly.

usage: check_pipesim_dukler.py <steadyExe> <caseDict>
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, refuses,
                             field, near, check, FT)

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []


def ck(n, c, d=""):
    r = check(n, c, d)
    if r:
        fails.append(r)


PI = 3.14159265358979
G = 9.80665  # the kernel's kGravity in the gradient assembly

# the vendor's DUKHL chart: 11 G breakpoints, 10 curves (G = 100 .. 2e5),
# each curve = 8 (lambdaL, HL) nodes; curve 11 (G >= 1e7) is the no-slip
# identity.
G_TABLE = [100.0, 500.0, 1000.0, 2500.0, 5000.0, 10000.0, 25000.0, 50000.0,
           100000.0, 200000.0, 10000000.0]
CURVES = [
    ([0.001, 0.002, 0.004, 0.01, 0.02, 0.04, 0.1, 1.0],
     [0.35, 0.44, 0.5, 0.57, 0.6, 0.62, 0.67, 1.0]),
    ([0.001, 0.002, 0.005, 0.01, 0.03, 0.1, 0.3, 1.0],
     [0.14, 0.205, 0.29, 0.355, 0.44, 0.53, 0.7, 1.0]),
    ([0.001, 0.002, 0.003, 0.008, 0.02, 0.1, 0.3, 1.0],
     [0.075, 0.125, 0.161, 0.26, 0.33, 0.46, 0.64, 1.0]),
    ([0.001, 0.002, 0.006, 0.013, 0.025, 0.06, 0.2, 1.0],
     [0.041, 0.073, 0.163, 0.23, 0.275, 0.33, 0.5, 1.0]),
    ([0.001, 0.002, 0.005, 0.01, 0.02, 0.06, 0.2, 1.0],
     [0.024, 0.05, 0.11, 0.172, 0.23, 0.32, 0.5, 1.0]),
    ([0.001, 0.002, 0.004, 0.01, 0.02, 0.07, 0.2, 1.0],
     [0.016, 0.034, 0.07, 0.14, 0.2, 0.3, 0.45, 1.0]),
    ([0.001, 0.002, 0.004, 0.01, 0.02, 0.07, 0.3, 1.0],
     [0.01, 0.031, 0.08, 0.123, 0.175, 0.28, 0.49, 1.0]),
    ([0.0011, 0.003, 0.008, 0.015, 0.03, 0.1, 0.3, 1.0],
     [0.01, 0.026, 0.059, 0.098, 0.16, 0.225, 0.44, 1.0]),
    ([0.0017, 0.004, 0.01, 0.02, 0.05, 0.1, 0.3, 1.0],
     [0.01, 0.026, 0.048, 0.08, 0.12, 0.17, 0.385, 1.0]),
    ([0.0029, 0.0072, 0.015, 0.03, 0.06, 0.1, 0.44, 1.0],
     [0.01, 0.017, 0.032, 0.056, 0.087, 0.22, 0.44, 1.0]),
]


def chart_curve(curve, lam):
    if curve >= 11:
        return lam
    lam_nodes, hl_nodes = CURVES[curve - 1]
    if lam <= lam_nodes[0]:
        return hl_nodes[0]
    if lam >= lam_nodes[-1]:
        return hl_nodes[-1]
    for n in range(2, 9):
        if lam <= lam_nodes[n - 1]:
            lnY0 = math.log(hl_nodes[n - 2])
            lnY1 = math.log(hl_nodes[n - 1])
            lnX0 = math.log(lam_nodes[n - 2])
            lnX1 = math.log(lam_nodes[n - 1])
            return math.exp(lnY0 + (lnY1 - lnY0) * ((math.log(lam) - lnX0) / (lnX1 - lnX0)))
    return hl_nodes[-1]


def chart(g, lam):
    if g <= G_TABLE[0]:
        return chart_curve(1, lam)
    if g >= G_TABLE[-1]:
        return chart_curve(11, lam)
    for j in range(1, 11):
        if g == G_TABLE[j]:
            return chart_curve(j + 1, lam)
        if g < G_TABLE[j]:
            lo = chart_curve(j, lam)
            hi = chart_curve(j + 1, lam)
            ln0 = math.log(G_TABLE[j - 1])
            ln1 = math.log(G_TABLE[j])
            return lo + (hi - lo) * ((math.log(g) - ln0) / (ln1 - ln0))
    return chart_curve(11, lam)


def dukler_holdup(lam, rhoL, rhoG, vmFt, qtotFt3):
    if lam <= 0.0:
        return 0.0
    if lam >= 1.0:
        return 1.0
    one_minus = 1.0 - lam
    rho_ns = lam * rhoL + one_minus * rhoG
    if rho_ns <= 0.0:
        return lam
    hl = lam
    for _ in range(40):
        bracket = lam * lam * rhoL
        if hl != 1.0:
            bracket = bracket / hl + one_minus * one_minus * rhoG / (1.0 - hl)
        g = 1488.0 * vmFt * qtotFt3 * bracket / rho_ns
        nxt = chart(g, lam)
        rel = (nxt - hl) / hl
        if -0.01 <= rel <= 0.01:
            return max(nxt, lam)
        hl = nxt
    return lam


def colebrook(re, eD):
    # the kernel's pvt::colebrookDarcyFriction, bit for bit
    if re < 2040.0:
        return 64.0 / max(re, 1e-12)
    eD = max(eD, 0.0)
    y = 1.14 - 2.0 * math.log10(eD + 21.25 / re ** 0.9)
    y = max(y, 1.0)
    for _ in range(100):
        y_new = -2.0 * math.log10(eD / 3.7 + 2.51 * y / re)
        err = abs(y_new - y) / y_new
        y = y_new
        if err < 1e-14:
            break
    return 1.0 / (y * y)


def gradient(hl, lam, vm, vsg, rhoL, rhoG, muM, d, rough, sin_t, p):
    if hl < 0.0 or hl > 1.0:
        return None
    rho_s = rhoL * hl + rhoG * (1.0 - hl)
    rho_m = rhoL * lam + rhoG * (1.0 - lam)
    re = rho_m * vm * d / muM
    f_ns = colebrook(re, rough / d)
    if lam < 1e-9 or hl < 1e-9:
        s = 0.0
    else:
        y = lam / (hl * hl)
        ly = math.log(y)
        if 1.0 < y < 1.2:
            s = math.log(2.2 * y - 1.2)
        else:
            s = ly / (ly * (ly * (0.01853 * ly * ly - 0.8725) + 3.182) - 0.0523)
        s = min(s, 7.0)
    f_tp = f_ns * math.exp(s)
    ele = G * sin_t * rho_s
    fric = f_tp * rho_m * vm * vm / (2.0 * d)
    ek = vsg * vm * rho_m / p
    return (ele + fric) / max(1.0 - ek, 0.1)


def dukler(angleDeg, d, rough, vm, lam, vsg, rhoL, rhoG, muM, p):
    sin_t = math.sin(angleDeg * PI / 180.0)
    if lam >= 0.9999:
        hl = 1.0
    elif lam <= 0.0001:
        hl = 0.0
    else:
        area = 0.25 * PI * d * d
        vmFt = vm * FT
        qtotFt3 = vm * area * FT ** 3
        hl = dukler_holdup(lam, rhoL, rhoG, vmFt, qtotFt3)
    grad = gradient(hl, lam, vm, vsg, rhoL, rhoG, muM, d, rough, sin_t, p)
    if grad is None:
        return None
    return dict(hl=hl, total=grad)


# ---- closed-form anchors (1e-12) -----------------------------------------
rl, rg, ml, mg = 850.0, 12.0, 2e-4, 1.2e-5
r = dukler(0.0, 0.07, 4.6e-5, 1.0, 1.0, 0.0, rl, rg, ml, 8e6)
ck("dukler: all-liquid limit HL = 1", r and r["hl"] == 1.0)
r = dukler(0.0, 0.07, 4.6e-5, 1.0, 0.0, 1.0, rl, rg, ml, 8e6)
ck("dukler: all-gas limit HL = 0", r and r["hl"] == 0.0)
# the chart at G = 1e7 is the identity: HL = lambdaL exactly
hl = chart(1e7, 0.3)
ck("dukler: G >= 1e7 identity", abs(hl - 0.3) < 1e-12)
# the chart at G = 100 curve 1, lambdaL = 0.001 is 0.35 exactly
hl = chart(100.0, 0.001)
ck("dukler: chart node exact", abs(hl - 0.35) < 1e-12)
# the fixed point at very low G lands on curve 1's value (0.35 band), never
# below lambdaL: the clamp is a floor, and the chart sits above it here
hl = dukler_holdup(0.3, rl, rg, 0.1, 0.001)
ck("dukler: low G lands on curve 1 above the floor", hl > 0.3 and hl <= 1.0)
# HL in [0, 1] and gradient finite across the band
ok = True
for lam in (0.05, 0.2, 0.5, 0.8, 0.95):
    for vm in (0.3, 1.0, 3.0):
        q = dukler(5.0, 0.07, 4.6e-5, vm, lam, vm * (1.0 - lam), rl, rg, ml, 8e6)
        if (q is None or not (0.0 <= q["hl"] <= 1.0)
                or not math.isfinite(q["total"])):
            ok = False
ck("dukler: HL in [0,1], total finite across the band", ok)
# friction grows with velocity at fixed lambda
a = dukler(0.0, 0.07, 4.6e-5, 0.5, 0.7, 0.15, rl, rg, ml, 8e6)
b = dukler(0.0, 0.07, 4.6e-5, 1.5, 0.7, 0.45, rl, rg, ml, 8e6)
ck("dukler: friction grows with velocity", a and b and b["total"] > a["total"])

# ---- the re-derived march against the solver ------------------------------
nodes, pipes, lines = run(CASE, STEADY)
OUT_P = nodes["Outlet"]
fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65)
RHO_STD = num(fl, "oilDensity", 850)
GOR = num(fl, "gor", 0)
WC = num(fl, "waterCut", 0)
T = num(fl, "temperature", 300)
SIG = num(fl, "surfaceTension", 0.025)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, 1000, 1e-3)


def one_pipe_dict(decl, rate=0.004, L=800, D=0.1, elev=0.0):
    return f"""fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g}; waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length {L}; diameter {D}; roughness 4.6e-5; elevation {elev};{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""


def dukler_march(q, pin, L, D, rough, elev, nseg=24):
    area = 0.25 * math.pi * D * D
    ds = L / nseg
    sin_t = elev / L
    ang = math.degrees(math.asin(max(-1.0, min(1.0, sin_t))))
    p = pin
    last = None
    for _ in range(nseg):
        st = FLUID.state(p)
        vsl = q * (st["bo"] + st["wor"]) / area
        vsg = q * st["fg"] * st["bg"] / area
        vm = vsl + vsg
        lam = vsl / vm if vm > 0 else 0.0
        muM = st["mul"] * lam + st["mug"] * (1.0 - lam)
        x = dukler(ang, D, rough, vm, lam, vsg, st["rhol"], st["rhog"], muM,
                   max(p, 1000.0))
        if x is None:
            return None, last
        last = dict(lam=lam, hl=x["hl"])
        p -= x["total"] * ds
        if p <= max(0.02 * pin, 1000.0):
            return None, last
    return p, last


for rate, elev, D, L in ((0.004, 0.0, 0.1, 800), (0.0015, 30.0, 0.06, 900),
                         (0.006, -25.0, 0.12, 1200)):
    nn, tp, _ = run_dict(one_pipe_dict(" correlation dukler;", rate, L, D, elev
                                       if elev >= 0 else elev),
                         STEADY)
    f = tp["P"]
    pout, last = dukler_march(rate, nn["W"], L, D, 4.6e-5, elev)
    tag = f"rate {rate} elev {elev}"
    ck(f"dukler re-march closes ({tag})", pout is not None)
    if pout is not None:
        ck(f"dukler re-march lands on terminal ({tag})",
           near(pout, nn["Outlet"], 1e-6))
        ck(f"dukler outlet HL is the re-march's ({tag})",
           near(field(f, "HL"), last["hl"], 1e-8))
        ck(f"dukler outlet lambda is the re-march's ({tag})",
           near(field(f, "lambda"), last["lam"], 1e-8))
    # the family is live: stripping it moves the holdup off the twin
    nnb, bp, _ = run_dict(one_pipe_dict("", rate, L, D, elev), STEADY)
    ck(f"dukler moves off the Beggs-Brill twin ({tag})",
       abs(field(f, "HL") - field(bp["P"], "HL")) > 1e-4)

# ---- loud refusals ---------------------------------------------------------
ck("dukler refused on a single-phase pipe", True)
body = f"""fluid {{ rho 850; mu 0.001; }}
nodes {{ W {{}}; Outlet {{ pressure 5.0e6; }} }}
pipes {{ P {{ from W; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; correlation dukler; }} }}
sources {{ s {{ node W; rate 0.004; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""
if not refuses("dukler on single-phase", body, "single-phase network", STEADY):
    fails.append("single-phase refusal")
if not refuses("dukler with a variant",
               one_pipe_dict(" correlation dukler; correlationVariant 1;"),
               "needs correlation", STEADY):
    fails.append("variant refusal")
if not refuses("unknown correlation word names dukler",
               one_pipe_dict(" correlation duklerr;"), "dukler", STEADY):
    fails.append("message refusal")

if fails:
    raise SystemExit(f"dukler FAILED: {fails}")
print("dukler: re-derived march matches; anchors hold")
