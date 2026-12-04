#!/usr/bin/env python3
"""5.263 (batch I3): Zhang et al. (2003) unified model."""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, refuses,
                             field, near, colebrook, check, G, FT, LBFT3)
if len(sys.argv) < 3: raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []
def ck(n, c, d=""):
    r = check(n, c, d)
    if r: fails.append(r)

def td_map(rhoL, rhoG, muL, muG, vsl, vsg, d, rough, sinTheta):
    vm = vsl + vsg
    if not (vm > 0) or not (d > 0): return (0, 0, 0, 0, 0)
    ed = rough / d
    fl = colebrook(rhoL * vsl * d / muL, ed)
    fg = colebrook(rhoG * vsg * d / muG, ed)
    dpl = fl * rhoL * vsl * vsl / (2 * d)
    dpg = fg * rhoG * vsg * vsg / (2 * d)
    drho = max(rhoL - rhoG, 1e-9)
    cosT = math.sqrt(max(1 - sinTheta * sinTheta, 1e-9))
    def geom(h):
        alpha = 2 * math.acos(min(max(1 - 2 * h, -1), 1))
        return (alpha - math.sin(alpha)) / 8, alpha / 2, math.sqrt(max(4 * h * (1 - h), 0))
    def balance(h):
        aL, sL, si = geom(h)
        vg = vsg / max(1 - aL / (math.pi / 4), 1e-12)
        return dpl * (sL / 4 - aL) - fg * rhoG * vg * vg / 8 * si
    lo, hi = 1e-9, 1 - 1e-9
    if balance(lo) <= 0: h = 0
    elif balance(hi) >= 0: h = 1
    else:
        for _ in range(80):
            mid = (lo + hi) / 2
            if balance(mid) > 0: lo = mid
            else: hi = mid
        h = (lo + hi) / 2
    hg = min(max(h, 0), 1 - 1e-12)
    f2 = rhoG * vsg * vsg / (G * d * drho * max((1 - hg) ** 2, 1e-12))
    mist = math.sqrt(max(rhoG / LBFT3, 0)) * vsg * FT >= 15
    if mist: regime = 4
    elif h >= 0.5: regime = 3 if f2 * h * (1 - h) >= 1 else 2
    else: regime = 1 if f2 >= 4 else 0
    return (regime, 0, 0, h, f2)

def hl_zhang(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    regime, _, _, h, _ = td_map(st["rhol"], st["rhog"], st["mul"], st["mug"], vsl, vsg, D, rough, sin_t)
    vm = vsl + vsg
    drho = max(st["rhol"] - st["rhog"], 1e-9)
    if regime in (0, 1): return min(max(h, 0), 1)
    if regime == 2:
        utb = 1.6 * math.sqrt(G * D * drho / st["rhol"]) + 1.2 * vm
        return min(max(1 - vsg / utb if utb > 0 else lam, lam), 1)
    if regime == 3: return min(max(1 - vsg / (1.2 * vm), lam), 1)
    return lam

# closed-form: at vsg=0 -> 1, vsl=0 -> 0
ck("zhang: vsg=0 -> 1", hl_zhang(0, 0, 0, dict(rhol=800, rhog=10, mul=1e-3, mug=1e-5), 0.1, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0) == 1)
ck("zhang: vsl=0 -> 0", hl_zhang(0, 0, 1, dict(rhol=800, rhog=10, mul=1e-3, mug=1e-5), 0.1, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0) == 0)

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

nn, tp, _ = run_dict(one_pipe_dict(" correlation zhangEtAl;"), STEADY)
f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
pout, last, ok = FLUID.march(0.004, nn["W"], 800, 0.1, 4.6e-5, hl_fn=hl_zhang)
ck("zhang: re-march does not choke", ok)
ck("zhang: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
ck("zhang: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
ck("zhang: outlet lambda is the re-march's", near(lam, last["lam"], 1e-8))
ck("zhang: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))
nnb, bp, _ = run_dict(one_pipe_dict(""), STEADY)
ck("zhang: the holdup moves off the Beggs-Brill twin", abs(hl - field(bp["P"], "HL")) > 1e-4)
if fails: raise SystemExit(f"zhang FAILED: {fails}")
print("zhang: re-derived march matches; closed-form anchors hold")
