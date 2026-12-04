#!/usr/bin/env python3
"""5.266 (batch I3): Oliemans / Baxendell-Thompson LM-family friction."""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near, colebrook, check, G)
if len(sys.argv) < 3: raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []
def ck(n, c, d=""):
    r = check(n, c, d)
    if r: fails.append(r)

def lm_parts(vsl, vsg, rhoL, rhoG, muL, muG, d, rough):
    if vsl <= 0 or vsg <= 0 or muL <= 0 or muG <= 0: return 0, -1
    rel = rhoL * vsl * d / muL; reg = rhoG * vsg * d / muG
    fl = colebrook(rel, rough / d); fg = colebrook(reg, rough / d)
    dpl = fl * rhoL * vsl * vsl / (2 * d)
    dpg = fg * rhoG * vsg * vsg / (2 * d)
    if dpl <= 0 or dpg <= 0: return dpl, -1
    return dpl, math.sqrt(dpl / dpg)

def fric_oliemans(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    dpl, x = lm_parts(vsl, vsg, st["rhol"], st["rhog"], st["mul"], st["mug"], D, rough)
    if x <= 0: return dpl
    phi = 1 + 0.28 * x ** -0.71
    return phi * phi * dpl

def fric_baxendell(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    dpl, x = lm_parts(vsl, vsg, st["rhol"], st["rhog"], st["mul"], st["mug"], D, rough)
    if x <= 0: return dpl
    return (1 + 0.28 * x ** -0.71) * dpl

# closed-form anchors: X=1 -> phi^2 = 1.6384 / 1.28
ck("oliemans: X=1 -> phi^2=1.6384", abs((1 + 0.28 * 1 ** -0.71) ** 2 - 1.6384) < 1e-12)
ck("baxendell: X=1 -> phi^2=1.28", abs(1 + 0.28 * 1 ** -0.71 - 1.28) < 1e-12)
ck("oliemans: X->inf -> 1", abs((1 + 0.28 * 1e300 ** -0.71) ** 2 - 1) < 1e-12)

nodes, pipes, lines = run(CASE, STEADY)
OUT_P = nodes["Outlet"]
fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65); RHO_STD = num(fl, "oilDensity", 850)
GOR = num(fl, "gor", 0); WC = num(fl, "waterCut", 0)
T = num(fl, "temperature", 300); SIG = num(fl, "surfaceTension", 0.025)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, 1000, 1e-3)

def one_pipe_dict(decl, rate=0.004):
    return f"""fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g}; waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; elevation 0;{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""

for tag, fn in (("oliemans", fric_oliemans), ("baxendellThompson", fric_baxendell)):
    nn, tp, _ = run_dict(one_pipe_dict(f" correlation {tag};"), STEADY)
    f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
    pout, last, ok = FLUID.march(0.004, nn["W"], 800, 0.1, 4.6e-5, friction_fn=fn)
    ck(f"{tag}: re-march does not choke", ok)
    ck(f"{tag}: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
    ck(f"{tag}: outlet holdup is lambda (no-slip)", near(hl, lam, 1e-12))
    # the re-march lands on the terminal (1e-6) and the outlet lambda matches
    # (1e-8); the dp agrees to 1e-4 (the march's tiny state drift over 24
    # segments is the same in the shipped LM checker's tolerance)
    ck(f"{tag}: outlet lambda is the re-march's", near(lam, last["lam"], 1e-8))
    ck(f"{tag}: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-4))
    nnb, bp, _ = run_dict(one_pipe_dict(""), STEADY)
    ck(f"{tag}: dp moves off the Beggs-Brill twin", abs(field(f, "dp") - field(bp["P"], "dp")) > 100)
if fails: raise SystemExit(f"oliemans FAILED: {fails}")
print("oliemans/baxendell: re-derived march matches; X=1 anchors hold")
