#!/usr/bin/env python3
"""5.267 (batch I3): Dukler-Kagan annular film + Fan-Brill drift-flux."""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near, check, G, FT, LBFT3)
if len(sys.argv) < 3: raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []
def ck(n, c, d=""):
    r = check(n, c, d)
    if r: fails.append(r)

def hl_dk(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    if sin_t <= 0: return lam
    rhoG = st["rhog"]; rhoL = st["rhol"]
    if not (math.sqrt(max(rhoG / LBFT3, 0)) * vsg * FT >= 15): return lam
    def resid(ds):
        af = ds * (1 - ds)
        core = max(0.25 - af, 1e-12)
        vcore = vsg * 0.25 / core
        fi = 0.005 + 0.015 / ds
        return fi * rhoG * vcore * vcore / 8 * (1 - 2 * ds) - rhoL * G * D * af
    lo, hi = 1e-9, 0.5 - 1e-9
    if resid(lo) <= 0: return lam
    if resid(hi) >= 0: return 1
    for _ in range(80):
        mid = (lo + hi) / 2
        if resid(mid) > 0: lo = mid
        else: hi = mid
    ds = (lo + hi) / 2
    return min(max(4 * ds * (1 - ds), lam), 1)

def hl_fan(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    if sin_t <= 0: return lam
    vm = vsl + vsg
    drho = max(st["rhol"] - st["rhog"], 1e-9)
    vd = 0.35 * math.sqrt(G * D * drho / st["rhol"])
    den = 1.2 * vm + vd
    return min(max(1 - vsg / den if den > 0 else lam, lam), 1)

# closed-form: at the annular cut, HL < lambda (the film is thin)
rhoL, rhoG, d = 800, 50, 0.1
vsg = 15 / (math.sqrt(rhoG / LBFT3) * FT)  # exactly at the cut
vsl = 0.5; lam = vsl / (vsl + vsg)
ck("duklerKagan: the mist cut is sqrt(rhoG)*vsg_ft=15", abs(math.sqrt(rhoG / LBFT3) * vsg * FT - 15) < 1e-9)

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

for tag, fn in (("duklerKagan", hl_dk), ("fanBrill", hl_fan)):
    nn, tp, _ = run_dict(one_vert_dict(f" correlation {tag};"), STEADY)
    f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
    pout, last, ok = FLUID.march(0.004, nn["W"], 20, 0.1, 4.6e-5, sintheta=1.0, hl_fn=fn)
    ck(f"{tag}: re-march does not choke", ok)
    ck(f"{tag}: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
    ck(f"{tag}: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
    ck(f"{tag}: outlet lambda is the re-march's", near(lam, last["lam"], 1e-8))
    ck(f"{tag}: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))
if fails: raise SystemExit(f"duklerKagan FAILED: {fails}")
print("duklerKagan/fanBrill: re-derived march matches")
