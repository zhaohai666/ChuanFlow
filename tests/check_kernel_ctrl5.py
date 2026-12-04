#!/usr/bin/env python3
"""Increment 5b: the remaining five controllers (CASCADE / SELECTOR / SCALER /
SWITCH / ALGEBRAIC) on the 1D kernel.

The keyinfo sections (CascadeController / SelectorController /
ScalerController / SwitchController / AlgebraicController) name the other
controller by its pipe (OLGA draws the wire to the SETPOINT / SUBCON / INPSIG
terminal; the case grammar states it as a reference). The steady march keeps
IGNORING the whole block (a steady case with the five declared is bit-identical
to its twin), the transient march runs the laws pinned below.

usage: check_kernel_ctrl5.py <chflow-1d-steady> <chflow-1d-transient>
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
            lst = ctrls.setdefault(toks[1], [])
            # the kind-4/5 readouts print as a continuation line of the same
            # pipe's ctrl row: merge it into the record it follows.
            if lst and set(kv) <= {"sent", "selected"} and \
                    not (set(kv) & set(lst[-1])):
                lst[-1].update(kv)
            else:
                lst.append(kv)
    return ctrls


def parse_pipe_series(stdout, name):
    qs = []
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks[:2] == ["pipe", name] and toks[2] == "Q":
            qs.append(float(toks[3]))
    return qs


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def steady_solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ------------------------------------------------------------------ cascade
# C runs the PID law on its own rate and sends the result (clamped to
# [minSetpoint, maxSetpoint]) to P's setpoint terminal; P then drives its own
# rate onto the received setpoint.
CASCADE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  C { from A; to B; length 100; diameter 0.1;
      controllers { type cascade; kp 0.5; ki 0.2; setpoint 0.02;
                    secondary P; minSetpoint 0.0005; maxSetpoint 0.2; } }
  P { from A; to B; length 100; diameter 0.1; valve 5;
      controllers { type pid; kp 1; ki 0.5; setpoint 0.1; mode 1;
                    minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 4.0; reportEvery 1; }
"""
cas = run(TRANSIENT, CASCADE)
check("cascade: case converges", transient_solved(cas), cas.stdout[-160:])
cc = parse_ctrls(cas.stdout).get("C", [])
# the t=0 sample is the declared initial state, before any law ran
sents = [r["sent"] for r in cc[1:] if "sent" in r]
check("cascade: sent stays inside [minSetpoint, maxSetpoint]",
      sents and all(0.0005 - 1e-12 <= v <= 0.2 + 1e-12 for v in sents),
      f"min {min(sents):.6f} max {max(sents):.6f}" if sents else "no sent lines")
check("cascade: the clamp acts (sent reaches minSetpoint as the primary overshoots)",
      sents and min(sents) < 0.0005 + 1e-12, f"{min(sents):.6f}")
_, cp = parse(cas.stdout)
check("cascade: the secondary is not actuated by its own stale setpoint "
      "(P's valve moved: Q below the wide-open 0.1796)",
      cp and abs(cp["P"]["Q"]) < 0.1796, f"{cp['P']['Q']:.6f}" if cp else "")
check("cascade: opening readout mirrors the sent signal",
      cc and all(near(r["opening"], r["sent"], 1e-9)
                 for r in cc[1:] if "sent" in r),
      str(cc[1] if len(cc) > 1 else cc))

# ------------------------------------------------------- cascade refusals
bad = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1; valve 5;
  controllers { type cascade; kp 1; setpoint 0.01; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""")
check("refused: cascade without secondary",
      bad.returncode != 0 and "declares no" in bad.stdout + bad.stderr,
      (bad.stdout + bad.stderr)[-140:])

DOUBLE = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  C1 { from A; to B; length 100; diameter 0.05;
       controllers { type cascade; kp 1; setpoint 0.01; secondary P; } }
  C2 { from A; to B; length 100; diameter 0.05;
       controllers { type cascade; kp 1; setpoint 0.01; secondary P; } }
  P { from A; to B; length 100; diameter 0.1; valve 5;
      controllers { type pid; kp 1; setpoint 0.01; mode 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
dbl = run(TRANSIENT, DOUBLE)
check("refused: one PID, two cascades (the OLGA setpoint-terminal anchor)",
      dbl.returncode != 0 and "only" in dbl.stdout + dbl.stderr
      and "cascade" in dbl.stdout + dbl.stderr,
      (dbl.stdout + dbl.stderr)[-140:])

BADSEC = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  C { from A; to B; length 100; diameter 0.05;
      controllers { type cascade; kp 1; setpoint 0.01; secondary P; } }
  P { from A; to B; length 100; diameter 0.1;
      controllers { type esd; mode 2; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
bsec = run(TRANSIENT, BADSEC)
check("refused: cascade secondary carries no PID",
      bsec.returncode != 0 and "carries no pid" in bsec.stdout + bsec.stderr,
      (bsec.stdout + bsec.stderr)[-140:])

# ---------------------------------------------------------------- selector
# Y is the HIGH sub-controller (manual 0.7), P the LOW one (manual 0.3).
# With lowLimit above the measured pressure the selector drops to LOW on the
# first step; without limits it holds the declared initial branch.
SEL = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  Q { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; } }
  Z { from A; to B; length 100; diameter 0.05;
      controllers { type selector; highFrom Y; lowFrom Q;%s } }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
"""
sel_hi = run(TRANSIENT, SEL % "")
check("selector: case converges", transient_solved(sel_hi),
      sel_hi.stdout[-140:])
zs = parse_ctrls(sel_hi.stdout).get("Z", [])
check("selector: initial branch is HIGH",
      zs and all(r.get("selected") == "high" for r in zs[1:]),
      str(zs[1] if len(zs) > 1 else zs))
check("selector: HIGH follows the committed sub-controller signal",
      zs and len(zs) > 2 and near(zs[-1]["opening"], 0.7, 1e-9),
      f"{zs[-1]['opening']:.6f}" if zs else "")
sel_lo = run(TRANSIENT, SEL % " lowLimit 6e6;")
zl = parse_ctrls(sel_lo.stdout).get("Z", [])
check("selector: LOWLIMIT above the measurement switches to LOW",
      zl and any(r.get("selected") == "low" for r in zl[2:]),
      str(zl[2] if len(zl) > 2 else zl))
check("selector: LOW follows the other sub-controller signal",
      zl and len(zl) > 3 and near(zl[-1]["opening"], 0.3, 1e-9),
      f"{zl[-1]['opening']:.6f}" if zl else "")
badsel = run(TRANSIENT, SEL.replace(
    "type selector; highFrom Y; lowFrom Q;", "type selector; highFrom Y;")
    % "")
check("refused: selector without lowFrom",
      badsel.returncode != 0 and "highFrom and" in badsel.stdout + badsel.stderr,
      (badsel.stdout + badsel.stderr)[-140:])

# ----------------------------------------------------------------- scaler
# p_from = 5e6 maps linearly from [2e6, 6e6] onto [0.2, 0.8]: exactly 0.65.
SCALER = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { S { from A; to B; length 100; diameter 0.05;
  controllers { type scaler; lowLimit 2e6; highLimit 6e6;
                minSignal 0.2; maxSignal 0.8; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
sca = run(TRANSIENT, SCALER)
ss = parse_ctrls(sca.stdout).get("S", [])
check("scaler: linear map of the measured pressure is exactly 0.65",
      transient_solved(sca) and ss and len(ss) > 1
      and all(near(r["opening"], 0.65, 1e-9) for r in ss[1:]),
      f"{ss[1]['opening']:.6f}" if len(ss) > 1 else str(ss))
badsc = run(TRANSIENT, SCALER.replace(" lowLimit 2e6; highLimit 6e6;", ""))
check("refused: scaler without the measuring span",
      badsc.returncode != 0 and "input range" in badsc.stdout + badsc.stderr,
      (badsc.stdout + badsc.stderr)[-140:])

# ----------------------------------------------------------------- switch
SWITCH = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { W { from A; to B; length 100; diameter 0.05;
  controllers { type switch; setpoint 4e6; %s minSignal 0; maxSignal 1; } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
sw_hi = run(TRANSIENT, SWITCH % "openMode above;")
ws = parse_ctrls(sw_hi.stdout).get("W", [])
check("switch: p above the setpoint drives maxSignal",
      transient_solved(sw_hi) and ws and len(ws) > 1
      and all(near(r["opening"], 1.0, 1e-9) for r in ws[1:]),
      f"{ws[1]['opening']:.6f}" if len(ws) > 1 else str(ws))
sw_lo = run(TRANSIENT, SWITCH % "openMode below;")
wl = parse_ctrls(sw_lo.stdout).get("W", [])
check("switch: openMode below with p above the setpoint drives minSignal",
      transient_solved(sw_lo) and wl and len(wl) > 1
      and all(near(r["opening"], 0.0, 1e-9) for r in wl[1:]),
      f"{wl[1]['opening']:.6f}" if len(wl) > 1 else str(wl))
badsw = run(TRANSIENT, SWITCH.replace(
    "type switch; setpoint 4e6;", "type switch;") % "openMode above;")
check("refused: switch without a setpoint",
      badsw.returncode != 0 and "declares no" in badsw.stdout + badsw.stderr,
      (badsw.stdout + badsw.stderr)[-140:])

# --------------------------------------------------------------- algebraic
# Y holds 0.7 (manual). X multiplies its own rate by the committed signal, so
# opening_n == Q_{n-1} * 0.7 (the one-step latch), clamped into [0, 1].
ALG = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  X { from A; to B; length 100; diameter 0.05;
      controllers { type algebraic; function mul; input Y; measure flow;
                    minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
alg = run(TRANSIENT, ALG)
xs = parse_ctrls(alg.stdout).get("X", [])
xq = parse_pipe_series(alg.stdout, "X")
lag_ok = (len(xs) > 3 and len(xq) == len(xs)
          and all(near(xs[i]["opening"], xq[i - 1] * 0.7, 1e-6)
                  for i in range(2, len(xs))))
check("algebraic: mul of the own rate and the committed signal (one-step latch)",
      transient_solved(alg) and lag_ok,
      f"{xs[2]['opening']:.6f} vs {xq[1] * 0.7:.6f}" if len(xs) > 2 else "")
# comparison operators are 1/0: lt(5e6, 0.7) is false, gt true.
CMP = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  X { from A; to B; length 100; diameter 0.05;
      controllers { type algebraic; function %s; input Y; minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
lt = run(TRANSIENT, CMP % "lt")
ls = parse_ctrls(lt.stdout).get("X", [])
check("algebraic: lt of the pressure against 0.7 is 0",
      transient_solved(lt) and ls and len(ls) > 1
      and all(near(r["opening"], 0.0, 1e-9) for r in ls[1:]),
      f"{ls[1]['opening']:.6f}" if len(ls) > 1 else str(ls))
gt = run(TRANSIENT, CMP % "gt")
gs = parse_ctrls(gt.stdout).get("X", [])
check("algebraic: gt of the pressure against 0.7 is 1",
      transient_solved(gt) and gs and len(gs) > 1
      and all(near(r["opening"], 1.0, 1e-9) for r in gs[1:]),
      f"{gs[1]['opening']:.6f}" if len(gs) > 1 else str(gs))
badfn = run(TRANSIENT, CMP % "xor")
check("refused: unknown algebraic function word",
      badfn.returncode != 0 and "operator list" in badfn.stdout + badfn.stderr,
      (badfn.stdout + badfn.stderr)[-140:])
badmeas = run(TRANSIENT, ALG.replace("measure flow;", "measure sideways;"))
check("refused: measure outside pressure/flow",
      badmeas.returncode != 0 and "pressure or flow" in badmeas.stdout + badmeas.stderr,
      (badmeas.stdout + badmeas.stderr)[-140:])

# ------------------------------------------------- steady ignores the five
FIVE = """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } B {}; Outlet { pressure 1e6; } }
pipes {
  C { from A; to B; length 100; diameter 0.1;
      controllers { type cascade; kp 1; setpoint 0.01; secondary P;
                    minSetpoint 0; maxSetpoint 1; } }
  P { from A; to B; length 100; diameter 0.1; valve 5;
      controllers { type pid; kp 1; setpoint 0.01; mode 1; } }
  Y { from B; to Outlet; length 100; diameter 0.1;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  Q { from B; to Outlet; length 100; diameter 0.1;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; } }
  Z { from B; to Outlet; length 100; diameter 0.1;
      controllers { type selector; highFrom Y; lowFrom Q;
                    initialController low; lowLimit 0; highLimit 6e6; } }
  S { from B; to Outlet; length 100; diameter 0.1;
      controllers { type scaler; lowLimit 2e6; highLimit 6e6; } }
  W { from B; to Outlet; length 100; diameter 0.1;
      controllers { type switch; setpoint 4e6; } }
  X { from B; to Outlet; length 100; diameter 0.1;
      controllers { type algebraic; function mul; input Y; } }
}
solve { maxIter 200; tol 1e-10; }
"""
five = run(STEADY, FIVE)
check("steady accepts the full five-controller grammar", steady_solved(five),
      five.stdout[-140:])
TWIN = FIVE
for frag in ["\n      controllers { type cascade; kp 1; setpoint 0.01; secondary P;\n                    minSetpoint 0; maxSetpoint 1; }",
             "\n      controllers { type pid; kp 1; setpoint 0.01; mode 1; }",
             "\n      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; }",
             "\n      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; }",
             "\n      controllers { type selector; highFrom Y; lowFrom Q;\n                    initialController low; lowLimit 0; highLimit 6e6; }",
             "\n      controllers { type scaler; lowLimit 2e6; highLimit 6e6; }",
             "\n      controllers { type switch; setpoint 4e6; }",
             "\n      controllers { type algebraic; function mul; input Y; }"]:
    TWIN = TWIN.replace(frag, "")
twin = run(STEADY, TWIN)
check("steady twin solves", steady_solved(twin), twin.stdout[-140:])
fn_, fp_ = parse(five.stdout)
tn_, tp_ = parse(twin.stdout)
check("steady IGNORES the five (B bit-identical to the twin)",
      near(fn_["B"], tn_["B"], 1e-12),
      f"{fn_['B']:.6f} vs {tn_['B']:.6f}")

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("CTRL5 VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
