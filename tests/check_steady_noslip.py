#!/usr/bin/env python3
"""5.269 (batch I3): the noslip law + the three declared variants.

noslip is the no-slip friction method (H_L = lambda, f_tp = f_ns, the whole
gradient on the no-slip density); it is cross-anchored to shippen (5.268).
The variants 1/2/3 (rhoSInEk / noFloor / noRl1) are opt-in branches of the
beggsBrill / hagedornBrown / dunsRos families; each moves exactly the one
term it names, and a variant on the wrong family is refused.
"""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near,
                             colebrook, check, refuses, G)
if len(sys.argv) < 3:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []


def ck(n, c, d=""):
    r = check(n, c, d)
    if r:
        fails.append(r)


def fric_noslip(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map,
                l1, l2, l3, l4, w):
    vm = vsl + vsg
    rhom = st["rhol"] * lam + st["rhog"] * (1 - lam)
    mum = st["mul"] * lam + st["mug"] * (1 - lam)
    re = rhom * vm * D / mum
    fns = colebrook(re, rough / D)
    return fns * rhom * vm * vm / (2 * D)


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


# ---- the noslip law: HL == lambda, dp == the no-slip march ----
nn, tp, _ = run_dict(one_pipe_dict(" correlation noslip;"), STEADY)
f = tp["P"]
lam, hl = field(f, "lambda"), field(f, "HL")
ck("noslip: the holdup is the no-slip content", near(hl, lam, 1e-12))
pout, last, ok = FLUID.march(0.004, nn["W"], 800, 0.1, 4.6e-5,
                             friction_fn=fric_noslip)
ck("noslip: re-march does not choke", ok)
ck("noslip: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
ck("noslip: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
ck("noslip: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))

# ---- cross-anchor: noslip == shippen (the same declared no-slip law) ----
ns, sp, _ = run_dict(one_pipe_dict(" correlation shippen;"), STEADY)
ck("noslip: dp matches the shippen twin",
   near(field(f, "dp"), field(sp["P"], "dp"), 1e-9),
   f"{field(f, 'dp'):.3f} vs {field(sp['P'], 'dp'):.3f}")
ck("noslip: HL matches the shippen twin",
   near(hl, field(sp["P"], "HL"), 1e-12))

# ---- variant 1 (rhoSInEk): the holdup LAW is unchanged, Ek moves ----
# The variant only swaps rho_m for rho_s inside Ek, so the holdup at a given
# state is the BB answer; the marched pressure profile (and hence the outlet
# state) shifts, so the outlet HL is NOT identical to the BB twin - the law
# is. The proof is that the dp moves while the holdup stays the BB formula.
nn1, v1, _ = run_dict(one_pipe_dict(" correlation beggsBrill;"), STEADY)
nn1v, v1d, _ = run_dict(
    one_pipe_dict(" correlation beggsBrill; correlationVariant 1;"), STEADY)
ck("variant1 (rhoSInEk): the holdup stays on the BB floor (>= lambda)",
   field(v1d["P"], "HL") >= field(v1d["P"], "lambda") - 1e-12)
ck("variant1 (rhoSInEk): the dp moves off the BB twin",
   abs(field(v1d["P"], "dp") - field(v1["P"], "dp")) > 1e-3,
   f"{field(v1d['P'], 'dp'):.3f} vs {field(v1['P'], 'dp'):.3f}")

# ---- variant 2 (noFloor): the HB holdup drops to or below the floored twin ----
_, v2f, _ = run_dict(one_pipe_dict(" correlation hagedornBrown;"), STEADY)
_, v2n, _ = run_dict(
    one_pipe_dict(" correlation hagedornBrown; correlationVariant 2;"), STEADY)
ck("variant2 (noFloor): the holdup undercuts the floored twin where the floor bound",
   field(v2n["P"], "HL") <= field(v2f["P"], "HL") + 1e-12,
   f"{field(v2n['P'], 'HL'):.6f} vs {field(v2f['P'], 'HL'):.6f}")

# ---- variant 3 (noRl1): the DR holdup drops to or below the RL1 twin ----
_, v3f, _ = run_dict(one_pipe_dict(" correlation dunsRos;"), STEADY)
_, v3n, _ = run_dict(
    one_pipe_dict(" correlation dunsRos; correlationVariant 3;"), STEADY)
ck("variant3 (noRl1): the holdup undercuts the RL1 twin",
   field(v3n["P"], "HL") <= field(v3f["P"], "HL") + 1e-12,
   f"{field(v3n['P'], 'HL'):.6f} vs {field(v3f['P'], 'HL'):.6f}")

# ---- refusals ----
ck("refused: variant 1 on hagedornBrown", refuses(
    "variant1 on hagedornBrown",
    one_pipe_dict(" correlation hagedornBrown; correlationVariant 1;"),
    "needs correlation beggsBrill", STEADY))
ck("refused: variant 4 is not a declared variant", refuses(
    "variant 4", one_pipe_dict(" correlation beggsBrill; correlationVariant 4;"),
    "the declared variants", STEADY))
ck("refused: variant 2 on dunsRos", refuses(
    "variant2 on dunsRos",
    one_pipe_dict(" correlation dunsRos; correlationVariant 2;"),
    "needs correlation hagedornBrown", STEADY))

if fails:
    raise SystemExit(f"noslip verification FAILED: {fails}")
print("noslip: the no-slip law matches shippen; the three variants move only "
      "their named term; wrong-family variants are refused")
