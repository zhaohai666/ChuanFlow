#!/usr/bin/env python3
"""5.271 (batch I3): Griffith-Wallis (1961) bubble / slug / mist composite."""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near, check, G, FT)
if len(sys.argv) < 3: raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []
def ck(n, c, d=""):
    r = check(n, c, d)
    if r: fails.append(r)

def gw_bubble(vsl, vsg, lam):
    vmFt = (vsl + vsg) * FT; vsgFt = vsg * FT
    r = 1 + vmFt / 0.8
    disc = r * r - 4 * vsgFt / 0.8
    if disc <= 0: return lam
    hg = 0.5 * (r - math.sqrt(disc))
    return min(max(1 - hg, lam), 1)

def hl_gw(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    if sin_t <= 0 or D <= 0 or st["rhol"] <= 0 or st["mug"] <= 0: return lam
    vm = vsl + vsg; gasContent = vsg / vm
    lb = max(1.071 - 0.2218 * vm * vm * FT / D, 0.13)
    if gasContent < lb: return gw_bubble(vsl, vsg, lam)
    drho = max(st["rhol"] - st["rhog"], 1e-9)
    sigma = 0.025  # SIG from the case
    vi = 5.99 * math.sqrt(sigma * drho / (0.441 * st["rhog"] ** 2))
    if vi > 0 and math.isfinite(vi) and vsg >= vi: return lam
    ub = 0.5 * math.sqrt(G * D * drho / st["rhol"]) + 1.2 * vm
    return min(max(1 - vsg / ub if ub > 0 else lam, lam), 1)

# closed-form: the bubble root at a known point
vsl, vsg = 0.3, 0.2; lam = vsl / (vsl + vsg)
vmFt = (vsl + vsg) * FT; r = 1 + vmFt / 0.8
disc = r * r - 4 * vsg * FT / 0.8
hg = 0.5 * (r - math.sqrt(disc))
ck("gw bubble: closed-form anchor", abs((1 - hg) - gw_bubble(vsl, vsg, lam)) < 1e-12, f"HL={1-hg:.12f}")

nodes, pipes, lines = run(CASE, STEADY)
OUT_P = nodes["Outlet"]
fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65); RHO_STD = num(fl, "oilDensity", 850)
GOR = num(fl, "gor", 0); WC = num(fl, "waterCut", 0)
T = num(fl, "temperature", 300); SIG = num(fl, "surfaceTension", 0.025)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, 1000, 1e-3)

def one_vert_dict(decl, rate=0.004):
    return f"""fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g}; waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length 20; diameter 0.1; roughness 4.6e-5; elevation 20;{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""

# the sigma the law reads is the case's surfaceTension; patch hl_gw to use it
def hl_gw_case(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    if sin_t <= 0 or D <= 0 or st["rhol"] <= 0: return lam
    vm = vsl + vsg; gasContent = vsg / vm
    lb = max(1.071 - 0.2218 * vm * vm * FT / D, 0.13)
    if gasContent < lb: return gw_bubble(vsl, vsg, lam)
    drho = max(st["rhol"] - st["rhog"], 1e-9)
    vi = 5.99 * math.sqrt(SIG * drho / (0.441 * st["rhog"] ** 2))
    if vi > 0 and math.isfinite(vi) and vsg >= vi: return lam
    ub = 0.5 * math.sqrt(G * D * drho / st["rhol"]) + 1.2 * vm
    return min(max(1 - vsg / ub if ub > 0 else lam, lam), 1)

nn, tp, _ = run_dict(one_vert_dict(" correlation griffithWallis;"), STEADY)
f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
pout, last, ok = FLUID.march(0.004, nn["W"], 20, 0.1, 4.6e-5, sintheta=1.0, hl_fn=hl_gw_case)
ck("griffithWallis: re-march does not choke", ok)
ck("griffithWallis: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
ck("griffithWallis: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
ck("griffithWallis: outlet lambda is the re-march's", near(lam, last["lam"], 1e-8))
ck("griffithWallis: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))
nnb, bv, _ = run_dict(one_vert_dict(""), STEADY)
ck("griffithWallis: the holdup moves off the Beggs-Brill twin", abs(hl - field(bv["P"], "HL")) > 1e-4)
if fails: raise SystemExit(f"griffithWallis FAILED: {fails}")
print("griffithWallis: re-derived march matches; the bubble anchor holds")
