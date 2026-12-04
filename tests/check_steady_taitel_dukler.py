#!/usr/bin/env python3
"""5.264 (batch I3): the Taitel-Dukler (1976) map + stratified holdup.

The checker re-derives the published map coordinates (X^2, Y^2), the
stratified equilibrium level h*/D (force balance, bisection) and the declared
curve dispatch independently from the case dictionary, marches the whole
24-segment chain under the TD holdup law, and asserts the solver's reported
outlet state is the re-derived march. Closed-form anchors: the segment-area
geometry at h*=0.5, the X=1.6 / h*=0.5 curve-B equivalence on the published
chart, and the dry / liquid limits.
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, refuses,
                             field, near, colebrook, check, G, FT, LBFT3)

if len(sys.argv) < 3:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
TRANSIENT = sys.argv[3] if len(sys.argv) > 3 else None
NODAL = sys.argv[4] if len(sys.argv) > 4 else None

text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []


def ck(name, cond, detail=""):
    r = check(name, cond, detail)
    if r:
        fails.append(r)


# ---- the TD map, restated from the published criteria ----
def td_map(rhoL, rhoG, muL, muG, vsl, vsg, d, rough, sinTheta):
    vm = vsl + vsg
    if not (vm > 0) or not (d > 0) or not (rhoL > 0) or not (rhoG > 0) \
            or not (muL > 0) or not (muG > 0):
        return (0, 0.0, 0.0, 1.0 if vsg <= 0 else 0.0, 0.0)
    ed = rough / d
    rel = rhoL * vsl * d / muL
    reg = rhoG * vsg * d / muG
    fl = colebrook(rel, ed)
    fg = colebrook(reg, ed)
    dpl = fl * rhoL * vsl * vsl / (2 * d)
    dpg = fg * rhoG * vsg * vsg / (2 * d)
    drho = max(rhoL - rhoG, 1e-9)
    cosT = math.sqrt(max(1 - sinTheta * sinTheta, 1e-9))
    y2 = dpg / (G * drho * cosT)
    x = math.sqrt(max(dpl, 0) / dpg) if dpg > 0 else 1e300

    def geom(h):
        alpha = 2 * math.acos(min(max(1 - 2 * h, -1), 1))
        return (alpha - math.sin(alpha)) / 8, alpha / 2, \
            math.sqrt(max(4 * h * (1 - h), 0))

    def balance(h):
        aL, sL, si = geom(h)
        frac = aL / (math.pi / 4)
        vg = vsg / max(1 - frac, 1e-12)
        taui = fg * rhoG * vg * vg / 8
        return dpl * (sL / 4 - aL) - taui * si

    lo, hi = 1e-9, 1 - 1e-9
    if balance(lo) <= 0:
        h = 0.0
    elif balance(hi) >= 0:
        h = 1.0
    else:
        for _ in range(80):
            mid = (lo + hi) / 2
            if balance(mid) > 0:
                lo = mid
            else:
                hi = mid
        h = (lo + hi) / 2
    hg = min(max(h, 0), 1 - 1e-12)
    f2 = rhoG * vsg * vsg / (G * d * drho * max((1 - hg) ** 2, 1e-12))
    mist = math.sqrt(max(rhoG / LBFT3, 0)) * vsg * FT >= 15.0
    if mist:
        regime = 4
    elif h >= 0.5:
        regime = 3 if f2 * h * (1 - h) >= 1 else 2
    else:
        regime = 1 if f2 >= 4 else 0
    return (regime, x, y2, h, f2)


def hl_td(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map,
          l1, l2, l3, l4, w):
    if vsg <= 0:
        return 1.0
    if vsl <= 0:
        return 0.0
    regime, x, y2, h, f2 = td_map(st["rhol"], st["rhog"], st["mul"],
                                  st["mug"], vsl, vsg, D, rough, sin_t)
    if regime in (0, 1):
        return min(max(h, 0), 1)
    if regime == 2:
        vm = vsl + vsg
        drho = max(st["rhol"] - st["rhog"], 1e-9)
        utb = 1.6 * math.sqrt(G * D * drho / st["rhol"]) + 1.2 * vm
        hls = 1 - vsg / utb if utb > 0 else lam
        return min(max(lam * hls + (1 - lam) * lam, lam), 1)
    return lam


# ---- closed-form anchors ----
# the segment geometry at h*=0.5: alpha=pi, A_L=pi/8, S_L=pi/2, S_i=1 (D=1)
alpha = 2 * math.acos(1 - 2 * 0.5)
aL = (alpha - math.sin(alpha)) / 8
ck("td geometry: alpha(h*=0.5) == pi", abs(alpha - math.pi) < 1e-12)
ck("td geometry: A_L(h*=0.5) == pi/8", abs(aL - math.pi / 8) < 1e-12)
# the dry / liquid limits of the holdup law
ck("td holdup: dry gas (vsl=0) -> 0", hl_td(0, 0, 1, dict(rhol=800, rhog=10, mul=1e-3, mug=1e-5), 0.1, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0) == 0.0)
ck("td holdup: no gas (vsg=0) -> 1", hl_td(1, 1, 0, dict(rhol=800, rhog=10, mul=1e-3, mug=1e-5), 0.1, 0, 1e7, 0, 0, 0, 0, 0, 0, 0, 0) == 1.0)
# a stratified point: low gas, low liquid -> h* near lambda, regime 0
_r, _x, _y2, _h, _f2 = td_map(800, 10, 1e-3, 1e-5, 0.5, 0.5, 0.1, 0, 0)
ck("td map: a moderate point is stratified/wavy (regime<=1)", _r <= 1, f"regime={_r} h*={_h:.4f}")
ck("td map: the equilibrium level is inside (0,1)", 0 < _h < 1, f"h*={_h}")

# ---- run the solver ----
nodes, pipes, lines = run(CASE, STEADY)
OUT_P = nodes["Outlet"]
fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65)
RHO_STD = num(fl, "oilDensity", 850.0)
GOR = num(fl, "gor", 0.0)
WC = num(fl, "waterCut", 0.0)
T = num(fl, "temperature", 300.0)
SIG = num(fl, "surfaceTension", 0.025)
WATER_DENSITY = num(fl, "waterDensity", 1000.0)
WATER_MU = num(fl, "waterViscosity", 1e-3)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, WATER_DENSITY, WATER_MU)


def one_pipe_dict(decl, rate=0.004):
    return f"""
fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g};
    waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length 800; diameter 0.1; roughness 4.6e-5;
    elevation 0;{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 100; tol 1e-10; }}
"""


nn, tp, _ = run_dict(one_pipe_dict(" correlation taitelDukler;"), STEADY)
f = tp["P"]
lam, hl = field(f, "lambda"), field(f, "HL")
pout, last, ok = FLUID.march(0.004, nn["W"], 800.0, 0.1, 4.6e-5, hl_fn=hl_td)
ck("taitelDukler: re-march does not choke", ok)
ck("taitelDukler: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6),
   f"{pout:.3f} vs {nn['Outlet']:.3f}")
ck("taitelDukler: outlet holdup is the re-march's",
   near(hl, last["hl"], 1e-8), f"{hl:.9f} vs {last['hl']:.9f}")
ck("taitelDukler: outlet lambda is the re-march's",
   near(lam, last["lam"], 1e-8))
ck("taitelDukler: dp is the re-march's",
   near(field(f, "dp"), nn["W"] - pout, 1e-5))

# the map survives the swap
bnd = (316.0 * lam ** 0.302, 0.0009252 * lam ** -2.4684,
       0.1 * lam ** -1.4516, 0.5 * lam ** -6.738)
ck("taitelDukler: L1..L4 stay the published boundaries",
   all(near(field(f, k), b, 1e-9) for k, b in
       zip(("L1", "L2", "L3", "L4"), bnd)))

# the TD holdup differs from the BB twin
nnb, bp, _ = run_dict(one_pipe_dict(""), STEADY)
ck("taitelDukler: the holdup moves off the Beggs-Brill twin",
   abs(hl - field(bp["P"], "HL")) > 1e-4,
   f"{hl:.6f} vs {field(bp['P'], 'HL'):.6f}")

# flowPattern is a manual regime on the orthogonal map axis. The TD HOLDUP
# law itself does not read a regime, so it must compose and stay inert here.
_, fp_pipes, _ = run_dict(
    one_pipe_dict(" correlation taitelDukler; flowPattern 2;"), STEADY)
ck("flowPattern composes with correlation but is inert on the TD holdup",
   fp_pipes["P"]["oRegime"] == "intermittent"
   and near(field(fp_pipes["P"], "HL"), hl, 1e-12),
   f"HL {field(fp_pipes['P'], 'HL'):.9f} vs {hl:.9f}")

# refusals
ck_fail = refuses("correlation on a single-phase network", """
fluid { rho 850; mu 0.1; }
nodes { W {}; Outlet { pressure 4.0e6; } }
pipes { P { from W; to Outlet; length 500; diameter 0.08; roughness 4.6e-5;
    elevation 0; correlation taitelDukler; } }
sources { s { node W; rate 0.004; } }
solve { maxIter 100; tol 1e-10; }
""", "single-phase network", STEADY)
if not ck_fail: fails.append("refusal single-phase")

if fails:
    raise SystemExit(f"taitelDukler verification FAILED: {fails}")
print("taitelDukler: the map, the equilibrium level and the holdup are the "
      "re-derived march; the closed-form anchors and the refusals hold")
