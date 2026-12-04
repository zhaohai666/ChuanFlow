#!/usr/bin/env python3
"""Increment 5c: the last six controllers (OVERRIDE / ASC / MANUAL / TABLE /
STD / LINEARCOMBINATION) on the 1D kernel.

The keyinfo sections (OverrideController / ASCController / ManualController /
TableController / STDController) name the law; LINEARCOMBINATION survives only
as a type in the ENDCONTROLLER / CONTROLLERLABEL reference lists, so its law is
the name's: a weighted sum. The steady march keeps IGNORING the block (a steady
case with the six declared is bit-identical to its twin), the transient march
runs the laws pinned below.

usage: check_kernel_ctrl6.py <chflow-1d-steady> <chflow-1d-transient>
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY = sys.argv[1]
TRANSIENT = sys.argv[2]

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(exe, body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "c.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return subprocess.run([exe, path], capture_output=True, text=True)


def kv_of(toks):
    d = {}
    for i in range(0, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            d[toks[i]] = toks[i + 1]
    return d


def parse(stdout):
    nodes, pipes = {}, {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "node":
            nodes[toks[1]] = float(toks[3])
        elif toks[0] == "pipe":
            pipes[toks[1]] = kv_of(toks[2:])
    return nodes, pipes


def parse_ctrls(stdout):
    ctrls = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "ctrl":
            kv = kv_of(toks[2:])
            ctrls.setdefault(toks[1], []).append(kv)
    return ctrls


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def steady_solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


HEAD = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
"""

# ---------------------------------------------------------------- override
# Y holds 0.7 (manual), Q holds 0.3 (manual). SELECTIONMODE low (default)
# takes the minimum of the two committed signals, high the maximum -- and it
# is the EXTREME, not a latched branch: swapping which name is highFrom and
# which is lowFrom must not move the answer (the selector's hysteresis is a
# different family's law).
OV = """
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  Q { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; } }
  Z { from A; to B; length 100; diameter 0.05;
      controllers { type override; %s } }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
"""
ov_lo = run(TRANSIENT, HEAD + OV % "highFrom Y; lowFrom Q;")
check("override: case converges", transient_solved(ov_lo), ov_lo.stdout[-160:])
zs = parse_ctrls(ov_lo.stdout).get("Z", [])
check("override: LOW (default) takes the minimum of the sub-signals",
      zs and len(zs) > 2 and all(near(r["opening"], 0.3, 1e-9)
                                 for r in zs[2:]),
      f"{zs[2]['opening']:.6f}" if len(zs) > 2 else str(zs))
ov_hi = run(TRANSIENT, HEAD + OV % "selectionMode high; highFrom Y; lowFrom Q;")
zh = parse_ctrls(ov_hi.stdout).get("Z", [])
check("override: HIGH takes the maximum",
      transient_solved(ov_hi) and zh and len(zh) > 2
      and all(near(r["opening"], 0.7, 1e-9) for r in zh[2:]),
      f"{zh[2]['opening']:.6f}" if len(zh) > 2 else str(zh))
ov_sw = run(TRANSIENT, HEAD + OV % "highFrom Q; lowFrom Y;")
zsw = parse_ctrls(ov_sw.stdout).get("Z", [])
check("override: swapping the wires does not move the answer (no latched "
      "branch -- pure extremum)",
      transient_solved(ov_sw) and zsw and len(zsw) > 2
      and all(near(r["opening"], 0.3, 1e-9) for r in zsw[2:]),
      f"{zsw[2]['opening']:.6f}" if len(zsw) > 2 else str(zsw))
badow = run(TRANSIENT, HEAD + OV % "highFrom Y;")
check("refused: override without lowFrom",
      badow.returncode != 0 and "highFrom and" in badow.stdout + badow.stderr,
      (badow.stdout + badow.stderr)[-140:])
badsel = run(TRANSIENT, HEAD + OV % "selectionMode middle; highFrom Y; lowFrom Q;")
check("refused: selectionMode outside low/high",
      badsel.returncode != 0 and "low or high" in badsel.stdout + badsel.stderr,
      (badsel.stdout + badsel.stderr)[-140:])

# --------------------------------------------------------------------- asc
# The dual-slope proportional: AMP1 acts on a negative deviation (measurement
# below the setpoint), AMP2 on a positive one, NORMRANGE divides the error.
# At the first solved step the rate is 0, so dev = 0 - sp < 0 -> gain AMP1:
# u = bias + amp1*sp/norm exactly (0.9 for sp 0.02, 0.6 for sp 0.005). The
# loop is purely proportional, so it settles with an offset: HIGH above the
# reachable rate keeps it on the AMP1 side (opening stays above the bias),
# LOW puts it on the AMP2 side (opening settles below the bias) -- the two
# runs together pin that the slope, not one gain, moves the output.
ASC = """
pipes { S { from A; to B; length 100; diameter 0.1; valve 5;
  controllers { type asc; amp1 2; amp2 0.5; bias 0.5; setpoint %s;
                normRange 0.1; minSignal 0; maxSignal 1; } } }
time { dt 0.1; endTime 4.0; reportEvery 1; }
"""
asc_hi = run(TRANSIENT, HEAD + ASC % "0.02")
as_h = parse_ctrls(asc_hi.stdout).get("S", [])
check("asc: first step is exactly bias + amp1*sp/norm = 0.9",
      transient_solved(asc_hi) and as_h and len(as_h) > 1
      and near(as_h[1]["opening"], 0.9, 1e-9),
      f"{as_h[1]['opening']:.6f}" if len(as_h) > 1 else str(as_h))
check("asc: a setpoint above the reachable rate settles on the AMP1 side "
      "(opening stays above the bias)",
      as_h and len(as_h) > 3
      and all(r["opening"] > 0.5 + 1e-9 for r in as_h[3:]),
      f"min {min(r['opening'] for r in as_h[3:]):.6f}" if len(as_h) > 3 else "")
asc_lo = run(TRANSIENT, HEAD + ASC % "0.005")
as_l = parse_ctrls(asc_lo.stdout).get("S", [])
check("asc: first step with sp 0.005 is bias + amp1*0.005/0.1 = 0.6",
      transient_solved(asc_lo) and as_l and len(as_l) > 1
      and near(as_l[1]["opening"], 0.6, 1e-9),
      f"{as_l[1]['opening']:.6f}" if len(as_l) > 1 else str(as_l))
check("asc: a setpoint below the rate settles on the AMP2 side (opening "
      "below the bias)",
      as_l and len(as_l) > 3
      and all(r["opening"] < 0.5 - 1e-9 for r in as_l[3:]),
      f"max {max(r['opening'] for r in as_l[3:]):.6f}" if len(as_l) > 3 else "")
badamp = run(TRANSIENT, (HEAD + ASC % "0.02").replace(" amp1 2; amp2 0.5;", ""))
check("refused: asc without an amplification",
      badamp.returncode != 0 and "amplification" in badamp.stdout + badamp.stderr,
      (badamp.stdout + badamp.stderr)[-140:])
badamp2 = run(TRANSIENT, (HEAD + ASC % "0.02").replace(" amp1 2;", " amp1 -2;"))
check("refused: negative AMP",
      badamp2.returncode != 0 and "negative asc" in badamp2.stdout + badamp2.stderr,
      (badamp2.stdout + badamp2.stderr)[-140:])

# ------------------------------------------------------------------ manual
# The given signal IS the law. RANGECHECK (default OFF) alone decides whether
# [minSignal,maxSignal] clamps it: -0.5 stays -0.5 with the check off, becomes
# 0 with the check on.
MAN = """
pipes { M { from A; to B; length 100; diameter 0.05;
  controllers { type manual; manualOutput -0.5; minSignal 0; maxSignal 1;%s } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
man_off = run(TRANSIENT, HEAD + MAN % "")
check("manual: case converges", transient_solved(man_off),
      man_off.stdout[-160:])
ms = parse_ctrls(man_off.stdout).get("M", [])
check("manual: RANGECHECK OFF leaves the output below minSignal",
      ms and len(ms) > 1 and all(near(r["opening"], -0.5, 1e-9)
                                 for r in ms[1:]),
      f"{ms[1]['opening']:.6f}" if len(ms) > 1 else str(ms))
man_on = run(TRANSIENT, HEAD + MAN % " rangeCheck on;")
mon = parse_ctrls(man_on.stdout).get("M", [])
check("manual: RANGECHECK ON clamps the output up to minSignal",
      transient_solved(man_on) and mon and len(mon) > 1
      and all(near(r["opening"], 0.0, 1e-9) for r in mon[1:]),
      f"{mon[1]['opening']:.6f}" if len(mon) > 1 else str(mon))
badman = run(TRANSIENT, HEAD + MAN.replace(" manualOutput -0.5;", "") % "")
check("refused: manual without manualOutput",
      badman.returncode != 0 and "declares no" in badman.stdout + badman.stderr,
      (badman.stdout + badman.stderr)[-140:])

# ------------------------------------------------------------------- table
# The measured pressure (5e6, a fixed node) reads the (x,y) table:
# [4e6,6e6]->[0.2,0.8] interpolates to 0.5, plus BIAS 0.1 = 0.6 exactly.
# A table starting above the measurement clamps to the first y.
TAB = """
pipes { T { from A; to B; length 100; diameter 0.05;
  controllers { type table; tableX ( %s ); tableY ( %s ); bias 0.1;
                minSignal 0; maxSignal 1; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
tab = run(TRANSIENT, HEAD + TAB % ("4e6 6e6", "0.2 0.8"))
check("table: case converges", transient_solved(tab), tab.stdout[-160:])
ts = parse_ctrls(tab.stdout).get("T", [])
check("table: interpolation of the measured pressure is 0.5 + bias = 0.6",
      ts and len(ts) > 1 and all(near(r["opening"], 0.6, 1e-9)
                                 for r in ts[1:]),
      f"{ts[1]['opening']:.6f}" if len(ts) > 1 else str(ts))
tab_cl = run(TRANSIENT, HEAD + TAB % ("5.5e6 6e6", "0.2 0.8"))
tcl = parse_ctrls(tab_cl.stdout).get("T", [])
check("table: below the first node clamps to the first y (+bias = 0.3)",
      transient_solved(tab_cl) and tcl and len(tcl) > 1
      and all(near(r["opening"], 0.3, 1e-9) for r in tcl[1:]),
      f"{tcl[1]['opening']:.6f}" if len(tcl) > 1 else str(tcl))
badtab = run(TRANSIENT, HEAD + TAB % ("6e6 4e6", "0.2 0.8"))
check("refused: tableX not ascending",
      badtab.returncode != 0 and "strictly ascending"
      in badtab.stdout + badtab.stderr,
      (badtab.stdout + badtab.stderr)[-140:])
badtab2 = run(TRANSIENT, HEAD + TAB % ("4e6 6e6", "0.2 0.8 0.9"))
check("refused: table columns of unequal length",
      badtab2.returncode != 0 and "equal length"
      in badtab2.stdout + badtab2.stderr,
      (badtab2.stdout + badtab2.stderr)[-140:])

# --------------------------------------------------------------------- std
# The setpoint is a STANDARD volumetric flow: qStd = q * rho/rhoSurface scaled
# by the output unit (Sm3/h: *3600). rho=1000, rhoSurface=100 -> factor 36000.
# The valve loss is quadratic in the rate, so the working point is chosen in
# the valve-dominated window (o ~ 0.4 holds q ~ 0.009 m3/s = 324 Sm3/h). The
# first step is an exact python anchor: qPrev = 0 -> opening = bias + kp*sp =
# 0.4 + 1e-5*324 = 0.40324 -- a wrong unit factor moves this number.
STD = """
pipes { D { from A; to B; length 100; diameter 0.1; valve 5;
  controllers { type std; setpoint 324; rhoSurface 100; outputUnit Sm3/h;
                kp 1e-5; bias 0.4; minSignal 0; maxSignal 1; } } }
time { dt 0.1; endTime 40; reportEvery 1; }
"""
std = run(TRANSIENT, HEAD + STD)
check("std: case converges", transient_solved(std), std.stdout[-160:])
ds = parse_ctrls(std.stdout).get("D", [])
_, dp_ = parse(std.stdout)
check("std: first step is bias + kp*setpoint (zero rate, Sm3/h gauge) = 0.40324",
      ds and len(ds) > 1 and near(ds[1]["opening"], 0.40324, 1e-9),
      f"{ds[1]['opening']:.6f}" if len(ds) > 1 else str(ds))
qf = dp_.get("D", {}).get("Q")
check("std: the loop holds the standard-condition target (q ~ 0.009 m3/s)",
      qf is not None and 0.0085 <= qf <= 0.0095, f"Q {qf}" if qf else "")
check("std: the committed opening sits inside (0,1) where the valve balances",
      ds and 0.0 < ds[-1]["opening"] < 1.0,
      f"{ds[-1]['opening']:.6f}" if ds else "")
# The same physical target stated in Sm3/d (x24) must land on the same rate:
# this is what pins the unit conversion, not just the density ratio.
std_d = run(TRANSIENT, HEAD + STD.replace("outputUnit Sm3/h;",
                                          "outputUnit Sm3/d;")
            .replace("setpoint 324;", "setpoint 7776;"))
_, dd_ = parse(std_d.stdout)
q2 = dd_.get("D", {}).get("Q")
check("std: Sm3/d at the equal target rate converges to the same flow",
      transient_solved(std_d) and q2 is not None and abs(q2 - qf) < 0.002,
      f"{q2} vs {qf}" if q2 else "")
badunit = run(TRANSIENT, HEAD + STD.replace("Sm3/h", "scf/d"))
check("refused: std outputUnit outside the Sm3 family",
      badunit.returncode != 0 and "Sm3/s, Sm3/h"
      in badunit.stdout + badunit.stderr,
      (badunit.stdout + badunit.stderr)[-140:])
badmeas = run(TRANSIENT, (HEAD + STD).replace("kp 1e-5;",
                                             "measure pressure; kp 1e-5;"))
check("refused: std with measure pressure",
      badmeas.returncode != 0 and "gauge is the flow"
      in badmeas.stdout + badmeas.stderr,
      (badmeas.stdout + badmeas.stderr)[-140:])

# ------------------------------------------------------- linearcombination
# Y holds 0.8, Q holds 0.4 (manual). coefficients { 0 0.5 0.5 } weights the
# own measure out and sums the two committed sub-signals: 0.5*0.8+0.5*0.4 =
# 0.6 exactly (one-step latch, so from the second solved step on).
LC = """
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.8; } }
  Q { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.4; } }
  C { from A; to B; length 100; diameter 0.05;
      controllers { type linearcombination; coefficients ( 0 0.5 0.5 );
                    highFrom Y; lowFrom Q; minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
"""
lc = run(TRANSIENT, HEAD + LC)
check("linearcombination: case converges", transient_solved(lc),
      lc.stdout[-160:])
cs = parse_ctrls(lc.stdout).get("C", [])
check("linearcombination: 0.5*0.8 + 0.5*0.4 = 0.6 (committed signals)",
      cs and len(cs) > 3 and all(near(r["opening"], 0.6, 1e-9)
                                 for r in cs[3:]),
      f"{cs[3]['opening']:.6f}" if len(cs) > 3 else str(cs))
badcoef = run(TRANSIENT, HEAD + LC.replace("coefficients ( 0 0.5 0.5 );",
                                           "coefficients ( 1 1 1 1 );"))
check("refused: coefficients beyond the three wired inputs",
      badcoef.returncode != 0 and "three inputs"
      in badcoef.stdout + badcoef.stderr,
      (badcoef.stdout + badcoef.stderr)[-140:])
badnone = run(TRANSIENT, HEAD + LC.replace("coefficients ( 0 0.5 0.5 );", ""))
check("refused: linearcombination without coefficients",
      badnone.returncode != 0 and "no coefficients"
      in badnone.stdout + badnone.stderr,
      (badnone.stdout + badnone.stderr)[-140:])

# ------------------------------------------------------ shared refusals
badtype = run(TRANSIENT, HEAD + """
pipes { P { from A; to B; length 100; diameter 0.05;
  controllers { type fuzzy; kp 1; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("refused: unknown controller type word",
      badtype.returncode != 0 and "linearcombination"
      in badtype.stdout + badtype.stderr,
      (badtype.stdout + badtype.stderr)[-140:])
badkey = run(TRANSIENT, HEAD + MAN.replace("manualOutput", "manualOutputX") % "")
check("refused: unknown controllers key",
      badkey.returncode != 0 and "unknown key"
      in badkey.stdout + badkey.stderr,
      (badkey.stdout + badkey.stderr)[-140:])

# ------------------------------------------------- steady ignores the six
SIX = """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } B {}; Outlet { pressure 1e6; } }
pipes {
  Y { from B; to Outlet; length 100; diameter 0.1;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  Q { from B; to Outlet; length 100; diameter 0.1;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; } }
  Z { from B; to Outlet; length 100; diameter 0.1;
      controllers { type override; highFrom Y; lowFrom Q; } }
  S { from B; to Outlet; length 100; diameter 0.1;
      controllers { type asc; amp1 2; amp2 0.5; setpoint 0.02; } }
  M { from B; to Outlet; length 100; diameter 0.1;
      controllers { type manual; manualOutput 0.5; rangeCheck on; } }
  T { from B; to Outlet; length 100; diameter 0.1;
      controllers { type table; tableX ( 4e6 6e6 ); tableY ( 0.2 0.8 ); } }
  D { from B; to Outlet; length 100; diameter 0.1;
      controllers { type std; setpoint 3.06e6; rhoSurface 100; kp 1e-6; } }
  C { from B; to Outlet; length 100; diameter 0.1;
      controllers { type linearcombination; coefficients ( 0 0.5 0.5 );
                    highFrom Y; lowFrom Q; } }
}
solve { maxIter 200; tol 1e-10; }
"""
six = run(STEADY, SIX)
check("steady accepts the six-controller grammar", steady_solved(six),
      six.stdout[-160:])
TWIN = SIX
for frag in ["\n      controllers { type override; highFrom Y; lowFrom Q; }",
             "\n      controllers { type asc; amp1 2; amp2 0.5; setpoint 0.02; }",
             "\n      controllers { type manual; manualOutput 0.5; rangeCheck on; }",
             "\n      controllers { type table; tableX ( 4e6 6e6 ); tableY ( 0.2 0.8 ); }",
             "\n      controllers { type std; setpoint 3.06e6; rhoSurface 100; kp 1e-6; }",
             "\n      controllers { type linearcombination; coefficients ( 0 0.5 0.5 );\n                    highFrom Y; lowFrom Q; }",
             "\n      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; }",
             "\n      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; }"]:
    TWIN = TWIN.replace(frag, "")
twin = run(STEADY, TWIN)
check("steady twin solves", steady_solved(twin), twin.stdout[-160:])
fn_, _ = parse(six.stdout)
tn_, _ = parse(twin.stdout)
check("steady IGNORES the six (B bit-identical to the twin)",
      near(fn_["B"], tn_["B"], 1e-12),
      f"{fn_['B']:.6f} vs {tn_['B']:.6f}")

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("CTRL6 VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
