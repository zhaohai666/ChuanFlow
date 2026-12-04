#!/usr/bin/env python3
"""5.268 (batch I3): Shippen / Salama / Eaton."""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near, colebrook, check, G, FT)
if len(sys.argv) < 3: raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []
def ck(n, c, d=""):
    r = check(n, c, d)
    if r: fails.append(r)

def fric_noslip(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    vm = vsl + vsg
    rhom = st["rhol"] * lam + st["rhog"] * (1 - lam)
    mum = st["mul"] * lam + st["mug"] * (1 - lam)
    re = rhom * vm * D / mum
    fns = colebrook(re, rough / D)
    return fns * rhom * vm * vm / (2 * D)

def hl_salama(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    vm = vsl + vsg
    drho = max(st["rhol"] - st["rhog"], 1e-9)
    cosT = math.sqrt(max(1 - sin_t * sin_t, 0))
    ub = 0.5 * math.sqrt(G * D * drho * cosT / st["rhol"]) + 1.2 * vm
    return min(max(1 - vsg / ub if ub > 0 else lam, lam), 1)

def hl_eaton(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map, l1, l2, l3, l4, w):
    if vsg <= 0: return 1
    if vsl <= 0: return 0
    vsgFt, vslFt = vsg * FT, vsl * FT
    if vsgFt >= 50 or vsgFt < 1: return lam
    vm = vsl + vsg
    r = 1 + vm * FT / 0.8
    disc = r * r - 4 * vsg * FT / 0.8
    if disc <= 0: return lam
    hg = 0.5 * (r - math.sqrt(disc))
    return min(max(1 - hg, lam), 1)

# closed-form: salama at theta=0 equals govierAziz
rhoL, rhoG, d = 800, 10, 0.1
vsl, vsg = 0.5, 1.0; vm = vsl + vsg; lam = vsl / vm
drho = rhoL - rhoG
ub = 0.5 * math.sqrt(G * d * drho / rhoL) + 1.2 * vm
ck("salama: theta=0 equals govierAziz", abs((1 - vsg / ub) - hl_salama(lam, vsl, vsg, dict(rhol=rhoL, rhog=rhoG, mul=1e-3, mug=1e-5), d, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0)) < 1e-12)
# eaton: vsg_ft=50 -> lambda (annular cut)
ck("eaton: vsg_ft=50 -> lambda", hl_eaton(0.3, 0.5, 50 / FT, dict(rhol=800, rhog=10, mul=1e-3, mug=1e-5), 0.1, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0) == 0.3)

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

for tag, fn in (("shippen", fric_noslip), ("salama", hl_salama), ("eaton", hl_eaton)):
    nn, tp, _ = run_dict(one_pipe_dict(f" correlation {tag};"), STEADY)
    f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
    kw = dict(friction_fn=fn) if tag == "shippen" else dict(hl_fn=fn)
    pout, last, ok = FLUID.march(0.004, nn["W"], 800, 0.1, 4.6e-5, **kw)
    ck(f"{tag}: re-march does not choke", ok)
    ck(f"{tag}: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
    ck(f"{tag}: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
    ck(f"{tag}: outlet lambda is the re-march's", near(lam, last["lam"], 1e-8))
    ck(f"{tag}: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))
if fails: raise SystemExit(f"shippen FAILED: {fails}")
print("shippen/salama/eaton: re-derived march matches; anchors hold")
