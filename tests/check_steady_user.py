#!/usr/bin/env python3
"""5.270 (batch I3): the USER correlation plug-in surface.

The kernel dlopen()s a declared shared object and calls its cfUserHoldup to
price the holdup block. The demo library exports
    H_L = clamp(1.05 * lambda, lambda, 1)
so the checker re-derives the march under that law and pins it. The broken
library (no cfUserHoldup symbol) and the scope rules (userN without a library,
a library on a non-user code, userN out of range) are refused at parse time.
"""
import math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, field, near,
                             check, refuses)
if len(sys.argv) < 5:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
DEMO, BROKEN = sys.argv[3], sys.argv[4]
# the case's correlationLibrary is the placeholder DEMO_PATH; substitute the
# real built demo library so the solver can load it.
case_src = open(CASE).read().replace("DEMO_PATH", DEMO)
text = re.sub(r"//[^\n]*", "", case_src)
fails = []


def ck(n, c, d=""):
    r = check(n, c, d)
    if r:
        fails.append(r)


def hl_user(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg, r_map,
            l1, l2, l3, l4, w):
    h = 1.05 * lam
    return min(max(h, lam), 1.0)


import tempfile
with tempfile.TemporaryDirectory() as tmp:
    cp = os.path.join(tmp, "case.dict")
    with open(cp, "w") as fh:
        fh.write(case_src)
    nodes, pipes, lines = run(cp, STEADY)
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


lib = f' correlationLibrary "{DEMO}";'
nn, tp, _ = run_dict(one_pipe_dict(" correlation user1;" + lib), STEADY)
f = tp["P"]; lam, hl = field(f, "lambda"), field(f, "HL")
ck("user1: the holdup is 1.05*lambda (clamped)",
   near(hl, min(max(1.05 * lam, lam), 1.0), 1e-9), f"HL={hl:.6f} lam={lam:.6f}")
pout, last, ok = FLUID.march(0.004, nn["W"], 800, 0.1, 4.6e-5, hl_fn=hl_user)
ck("user1: re-march does not choke", ok)
ck("user1: re-march lands on terminal", near(pout, nn["Outlet"], 1e-6))
ck("user1: outlet holdup is the re-march's", near(hl, last["hl"], 1e-8))
ck("user1: dp is the re-march's", near(field(f, "dp"), nn["W"] - pout, 1e-5))
nnb, bp, _ = run_dict(one_pipe_dict(""), STEADY)
ck("user1: the holdup moves off the Beggs-Brill twin",
   abs(hl - field(bp["P"], "HL")) > 1e-4)
# user40 loads too (the top of the range)
nn40, tp40, _ = run_dict(one_pipe_dict(" correlation user40;" + lib), STEADY)
ck("user40: the top of the range loads", "P" in tp40)

# ---- refusals ----
ck("refused: userN without a library", refuses(
    "user1 without library", one_pipe_dict(" correlation user1;"),
    "without correlationLibrary", STEADY))
ck("refused: user0 out of range", refuses(
    "user0", one_pipe_dict(" correlation user0;" + lib),
    "user1..user40", STEADY))
ck("refused: user41 out of range", refuses(
    "user41", one_pipe_dict(" correlation user41;" + lib),
    "user1..user40", STEADY))
ck("refused: a library on a non-user code", refuses(
    "library on hagedornBrown",
    one_pipe_dict(" correlation hagedornBrown;" + lib),
    "prices nothing else", STEADY))
ck("refused: a library that does not export cfUserHoldup", refuses(
    "broken library",
    one_pipe_dict(' correlation user2; correlationLibrary "' + BROKEN + '";'),
    "does not export cfUserHoldup", STEADY))

if fails:
    raise SystemExit(f"user correlation verification FAILED: {fails}")
print("user: the demo plug-in prices the march; the scope rules and the broken"
      " library are refused")
