#!/usr/bin/env python3
"""The USER device plug-in surface.

The steady network dlopen()s a declared shared object per pipe `device{}`
block, checks its C ABI version, creates the instance at parse time and
prices the row's series machine through cf_device_evaluate. The demo pump
lifts dp = a - b*q^2 on the in-situ volume rate and refuses any duty point
above qmax, so the checker can:

  * re-derive the lift curve independently at 1e-9 (black-oil and the
    compositional pvt-table path),
  * close the node-pressure account against a twin run: the same line
    WITHOUT the device, with the far node moved by exactly the published
    dpDevice, must land on the same inlet pressure and the same rate,
  * prove the pump lifts (the inlet pressure with the machine is lower
    than the twin without it),
  * refuse a foreign ABI version, an incomplete ABI, a gas-lock rejection
    (delivered with the plug-in's own message), an unknown device{} key,
    a device without a library, and a device on the constant-property
    fill whose row law has no absolute inlet state to hand the ABI,
  * prove an undeclared network gains no device token at all.
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, run_stdout,
                             field, near, check, refuses)
if len(sys.argv) < 6:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
DEMO, BADABI, BROKEN = sys.argv[3], sys.argv[4], sys.argv[5]

case_src = open(CASE).read().replace("DEMO_PATH", DEMO)
text = re.sub(r"//[^\n]*", "", case_src)
fails = []


def ck(n, c, d=""):
    r = check(n, c, d)
    if r:
        fails.append(r)


# the demo pump's own curve, read out of the case's init string
fl = block(text, "device")
m = re.search(r'init "([^"]*)"', fl)
if not m:
    raise SystemExit("case device{} has no quoted init string")
kv = m.group(1).split()
A = B = 0.0
QMAX = 1e30
for i in range(0, len(kv) - 1):
    if kv[i] == "a":
        A = float(kv[i + 1])
    elif kv[i] == "b":
        B = float(kv[i + 1])
    elif kv[i] == "qmax":
        QMAX = float(kv[i + 1])
OUT_P = num(block(text, "Outlet"), "pressure", 4.0e6)
flb = block(text, "blackoil")
GG = num(flb, "gasGravity", 0.65); RHO_STD = num(flb, "oilDensity", 850)
GOR = num(flb, "gor", 0); WC = num(flb, "waterCut", 0)
T = num(flb, "temperature", 300); SIG = num(flb, "surfaceTension", 0.025)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, 1000, 1e-3)


def bo_dict(outlet, decl=""):
    return f"""fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g}; waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {outlet!r}; }} }}
pipes {{ P {{ from W; to Outlet; length 1200; diameter 0.08; roughness 4.6e-5; elevation 60;{decl} }} }}
sources {{ well {{ node W; rate 0.003; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""


def device_decl(lib, init):
    return (' device { library "' + lib + '"; init "' + init + '"; };')


def pvt_dict(outlet, decl=""):
    return f"""fluid {{ pvt {{ pressure ( 2.0e6 5.0e6 1.0e7 2.0e7 ); compositional {{ composition {{ methane 1.0; }} temperature 260.0; phase stable; }} }} }}
nodes {{ W {{}}; T {{ pressure {outlet!r}; }} }}
pipes {{ Line {{ from W; to T; length 2000; diameter 0.03; roughness 4.6e-5; elevation 0;{decl} }} }}
sources {{ feed {{ node W; rate 0.004; }} }}
solve {{ maxIter 100; tol 1e-11; }}"""


# ---- the anchored case: black-oil row with the demo pump ----
import tempfile
with tempfile.TemporaryDirectory() as tmp:
    cp = os.path.join(tmp, "case.dict")
    with open(cp, "w") as fh:
        fh.write(case_src)
    nodes, pipes, lines = run(cp, STEADY)
pW = nodes["W"]
f = pipes["P"]
q, dp, dpDev, power = field(f, "Q"), field(f, "dp"), field(f, "dpDevice"), \
    field(f, "devPower")

# the pump curve, re-derived independently: the device sees the in-situ
# total volume at the inlet state (the march's own phase split at pW)
st = FLUID.state(pW)
qTot = q * (st["bo"] + st["wor"] + st["fg"] * st["bg"])
rise = A - B * qTot * qTot
ck("blackoil: dpDevice is the demo curve at the in-situ rate (1e-9)",
   near(dpDev, -rise, 1e-9), f"dpDevice={dpDev:.6g} rise={rise:.6g}")
ck("blackoil: devPower is dpRise * qTotal (1e-9)",
   near(power, rise * qTot, 1e-9), f"power={power:.6g}")
ck("blackoil: the pump lifts (dpDevice negative)", dpDev < 0.0)

# the node-pressure account closes: strip the device and move the far
# node by exactly the published dpDevice; the same march must then land
# on the same inlet pressure and the same rate
nnE, tpE, _ = run_dict(bo_dict(OUT_P + dpDev), STEADY)
ck("blackoil: the twin without the device closes the account (pW)",
   near(nnE["W"], pW, 1e-6), f"twin pW={nnE['W']:.6g} vs {pW:.6g}")
ck("blackoil: the twin without the device closes the account (q)",
   near(field(tpE["P"], "Q"), q, 1e-6))
ck("blackoil: the row closes dp = march share + dpDevice",
   near(dp - dpDev, nnE["W"] - (OUT_P + dpDev), 1e-6))

# direction: the same line without the machine needs a HIGHER inlet
# pressure for the same source rate
nnC, _, _ = run_dict(bo_dict(OUT_P), STEADY)
ck("blackoil: the pump lowers the inlet pressure the source must hold",
   pW < nnC["W"] - 1e4, f"with {pW:.6g} < without {nnC['W']:.6g}")

# ---- the compositional (pvt-table) path ----
decl = device_decl(DEMO, "a 2.0e5 b 1.0e9 qmax 0.5")
nnA, tpA, _ = run_dict(pvt_dict(3.0e6, decl), STEADY)
fA = tpA["Line"]
qA, dpDevA = field(fA, "Q"), field(fA, "dpDevice")
riseA = 2.0e5 - 1.0e9 * qA * qA
ck("compositional: dpDevice is the demo curve at the row rate (1e-9)",
   near(dpDevA, -riseA, 1e-9), f"dpDevice={dpDevA:.6g} rise={riseA:.6g}")
nnB, tpB, _ = run_dict(pvt_dict(3.0e6 + dpDevA), STEADY)
ck("compositional: the twin without the device closes the account",
   near(nnB["W"], nnA["W"], 1e-6)
   and near(field(tpB["Line"], "Q"), qA, 1e-6))

# ---- refusals ----
ck("refused: gas lock carries the plug-in's own message", refuses(
    "qmax below the operating rate",
    bo_dict(OUT_P, device_decl(DEMO, "a 1.0e6 b 5.0e9 qmax 0.0005")),
    "gas-locks", STEADY))
ck("refused: a foreign ABI version", refuses(
    "abi version 2", bo_dict(OUT_P, device_decl(BADABI, "a 1 b 1")),
    "ABI version", STEADY))
ck("refused: an incomplete ABI (no cf_device_evaluate)", refuses(
    "missing cf_device_evaluate",
    bo_dict(OUT_P, device_decl(BROKEN, "a 1 b 1")),
    "does not export the full user device ABI", STEADY))
ck("refused: unknown key inside device{}", refuses(
    "device{ boost 2 }",
    bo_dict(OUT_P, ' device { library "' + DEMO + '"; boost 2; };'),
    "unknown key", STEADY))
ck("refused: device without a library", refuses(
    "no library", bo_dict(OUT_P, ' device { init "a 1 b 1"; };'),
    "without a library", STEADY))
# no fluid block at all: the constant-property fill, whose row law has no
# absolute inlet state for the device ABI
plain = f"""nodes {{ W {{}}; Outlet {{ pressure {OUT_P!r}; }} }}
pipes {{ P {{ from W; to Outlet; length 1200; diameter 0.08; roughness 4.6e-5; elevation 60;{device_decl(DEMO, "a 1.0e6 b 5.0e9 qmax 0.02")} }} }}
sources {{ well {{ node W; rate 0.003; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""
ck("refused: a device on the constant-property fill", refuses(
    "device on plain fill", plain, "constant-property", STEADY))

# ---- an undeclared network gains no device token ----
out = run_stdout(bo_dict(OUT_P), STEADY)
ck("no device declared, no dpDevice token on any line",
   "dpDevice" not in out and "devPower" not in out)

if fails:
    raise SystemExit(f"user device verification FAILED: {fails}")
print("userDevice: the demo pump prices the row on both marched networks,"
      " the account closes against the device-free twin, and every broken"
      " declaration is refused")
