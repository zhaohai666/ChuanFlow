#!/usr/bin/env python3
"""Increment 5: the controller family (PID / ESD / PSV) on the 1D kernel.

The steady march IGNORES the controllers{} block (a steady case with a
controller is bit-identical to its valve-free twin), while the transient
march reads it every step and folds the actuator opening into the pipe's
local loss. This checker pins all three behaviours and the loader refusals.

usage: check_kernel_controllers.py <chflow-1d-steady> <chflow-1d-transient>
"""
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
    """The OLGA-extension readout: every `ctrl <pipe> opening <o> tripped <t>`
    line in report order, per pipe."""
    ctrls = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "ctrl":
            kv = kv_of(toks[2:])
            ctrls.setdefault(toks[1], []).append((kv["opening"], kv["tripped"]))
    return ctrls


def parse_times(stdout):
    ts = []
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "t":
            ts.append(float(toks[1]))
    return ts


def steady_solved(proc):
    return proc.returncode == 0 and "(converged)" in proc.stdout


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ------------------------------------------------ steady ignores the controller
STEADY_TWIN = """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5.0e6; } B {}; Outlet { pressure 1.0e6; } }
pipes {
  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; }
  P2 { from B; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; }
}
solve { maxIter 200; tol 1e-10; }
"""
twin = run(STEADY, STEADY_TWIN)
check("steady twin solves", steady_solved(twin), twin.stdout[-160:])
tn, tp = parse(twin.stdout)

withctrl = run(STEADY, STEADY_TWIN.replace(
    "  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5; }",
    "  P1 { from A; to B; length 800; diameter 0.1; roughness 4.6e-5;"
    " controllers { type pid; kp 0.5; ki 0.1; kd 0.01; setpoint 0.001; mode 1; } }"))
check("steady with controller parses and solves", steady_solved(withctrl),
      withctrl.stdout[-160:])
wn, wp = parse(withctrl.stdout)
check("steady IGNORES the controller (B bit-identical to the twin)",
      near(wn["B"], tn["B"], 1e-12), f"{wn['B']:.6f} vs {tn['B']:.6f}")

# ------------------------------------------------ transient controllers converge
TRANS = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes {
  P { from A; to B; length 100; diameter 0.1; valve 5; %s }
}
time { dt 0.1; endTime 2.0; reportEvery 1; }
"""
pid = run(TRANSIENT, TRANS % "controllers { type pid; kp 0.5; ki 0.1; kd 0.01; setpoint 0.001; mode 1; }")
check("transient PID converges", transient_solved(pid), pid.stdout[-160:])
esd = run(TRANSIENT, TRANS % "controllers { type esd; mode 1; }")
check("transient ESD (mode 1) converges", transient_solved(esd), esd.stdout[-160:])
esd_ok = run(TRANSIENT, TRANS % "controllers { type esd; mode 2; }")
check("transient ESD (mode 2, healthy) converges", transient_solved(esd_ok), esd_ok.stdout[-160:])
psv = run(TRANSIENT, TRANS % "controllers { type psv; setpoint 6e6; mode 1; }")
check("transient PSV converges", transient_solved(psv), psv.stdout[-160:])

# ESD mode 1 (trip) must carry less than the healthy loop (mode 2)
_, ep = parse(esd.stdout)
_, op = parse(esd_ok.stdout)
check("ESD trip closes the valve (Q < healthy-loop Q)",
      abs(ep["P"]["Q"]) < abs(op["P"]["Q"]),
      f"trip {ep['P']['Q']:.6f} vs healthy {op['P']['Q']:.6f}")

# ------------------------------------------------ loader refusals
bad = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
            controllers { type foo; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("refused: unknown controller type",
      bad.returncode != 0
      and "the family is pid, esd, psv, cascade" in bad.stdout + bad.stderr,
      (bad.stdout + bad.stderr)[-160:])

bad2 = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
            controllers { type pid; kp 1; mode 7; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("refused: controller mode outside 1..5",
      bad2.returncode != 0 and "outside 1..5" in bad2.stdout + bad2.stderr,
      (bad2.stdout + bad2.stderr)[-160:])

bad3 = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
            controllers { type pid; kp -1; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("refused: negative controller gain",
      bad3.returncode != 0 and "negative controller gain" in bad3.stdout + bad3.stderr,
      (bad3.stdout + bad3.stderr)[-160:])

# ================= OLGA keyinfo extension =================

# ---- 1. regression: default keys are byte-identical to the pre-upgrade
# kernel. The extension never prints a ctrl line, and the pinned numbers are
# the ones the pre-upgrade march left (verified against a HEAD build).
pin = run(TRANSIENT, TRANS % "controllers { type pid; kp 0.5; ki 0.1; kd 0.01; setpoint 0.001; mode 1; }")
check("regression: default-key PID prints no ctrl line",
      "ctrl " not in pin.stdout.replace("[chflow] ", ""), pin.stdout[-120:])
_, pp = parse(pin.stdout)
check("regression: default-key PID final Q is the pinned pre-upgrade value",
      abs(pp["P"]["Q"] - 0.00701664381705) < 1e-12 * max(1.0, abs(pp["P"]["Q"])),
      f"{pp['P']['Q']!r}")
pinesd = run(TRANSIENT, TRANS % "controllers { type esd; mode 2; }")
_, pe = parse(pinesd.stdout)
check("regression: default-key ESD mode 2 keeps the open-loop Q",
      abs(pe["P"]["Q"] - 0.179581921152) < 1e-12 * max(1.0, abs(pe["P"]["Q"])),
      f"{pe['P']['Q']!r}")

# ---- 2. saturation clamp: minSignal 0.2 / maxSignal 0.8 ----
sat = run(TRANSIENT, TRANS % ("controllers { type pid; kp 100; ki 10; kd 0; "
                              "setpoint 0.5; mode 1; minSignal 0.2; maxSignal 0.8; }"))
cs = parse_ctrls(sat.stdout).get("P", [])
# the t=0 sample is the declared initial fully-open state, before any law ran
cs = cs[1:]
check("clamp: opening stays in [0.2, 0.8]",
      cs and all(0.2 - 1e-9 <= o <= 0.8 + 1e-9 for o, _ in cs),
      f"min {min(o for o, _ in cs):.4f} max {max(o for o, _ in cs):.4f}")
check("clamp: the loop actually saturates at maxSignal",
      cs and max(o for o, _ in cs) > 0.79, f"{max(o for o, _ in cs):.4f}")

# ---- 3. actuator rate limit: openingTime 20, maxChange huge ----
rate = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1; valve 5;
  controllers { type pid; kp 1; setpoint 0.001; mode 2; manualOutput 0.0;
                openingTime 20; closingTime 20; maxChange 1e9; } } }
time { dt 0.1; endTime 2.0; reportEvery 1; }
""")
rs = parse_ctrls(rate.stdout).get("P", [])
dts = 0.1
worst = max((abs(rs[i][0] - rs[i - 1][0]) for i in range(1, len(rs))), default=0.0)
check("rate limit: |d opening| <= dt/openingTime per step",
      rs and worst <= dts / 20.0 * 1.001, f"worst step {worst:.6f} vs {dts/20:.6f}")
check("rate limit: the stroke is slow (opening still high at t=2)",
      rs and rs[-1][0] > 1.0 - 2.0 / 20.0 - 1e-9, f"final {rs[-1][0]:.6f}")

# ---- 4. anti-windup: a wound loop settles on the setpoint, no spike ----
wind = run(TRANSIENT, """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1; valve 5;
  controllers { type pid; kp 0.5; ki 5; kd 0; setpoint 0.1; mode 1;
                minSignal 0; maxSignal 1; } } }
time { dt 0.1; endTime 30; reportEvery 1; }
""")
ws = parse_ctrls(wind.stdout).get("P", [])
qs = []
for line in wind.stdout.splitlines():
    toks = line.replace("[chflow]", "").split()
    if toks[:3] == ["pipe", "P", "Q"]:
        qs.append(float(toks[3]))
check("windup: the loop saturates early (opening hits maxSignal)",
      ws and max(o for o, _ in ws[1:]) > 0.999, f"max {max(o for o, _ in ws[1:]):.4f}")
check("windup: no overshoot spike -- Q never runs past the setpoint to the "
      "wide-open rate (the integral did not wind up)",
      qs and max(qs) <= 0.1001, f"max Q {max(qs):.6f} (wide open would be 0.1796)")
check("windup: final Q sits on the setpoint, not pinned wide open",
      qs and abs(qs[-1] - 0.1) < 0.03, f"Q {qs[-1]:.6f}")

# ---- 5. mode 2 Manual: the opening is manualOutput ----
man = run(TRANSIENT, TRANS % ("controllers { type pid; kp 1; setpoint 0.001; "
                              "mode 2; manualOutput 0.35; }"))
ms = parse_ctrls(man.stdout).get("P", [])
check("manual: opening == manualOutput after the first step",
      ms and len(ms) > 1 and all(abs(o - 0.35) < 1e-9 for o, _ in ms[1:]),
      f"{ms[1][0] if len(ms) > 1 else ms}")

# ---- 6. ESD delay 3 s: no trip before, latched trip after, reset untrip ----
ESDDICT = """
fluid { rho 1000; mu 0.001; }
nodes {
  A { fixedPressure 5e6; volume 1.0; }
  B { pressure 5e6; volume 1.0; bulkModulus 1e8; }
  Outlet { fixedPressure 1e6; volume 1.0; }
}
pipes {
  P1 { from A; to B; length 100; diameter 0.1; valve 1000000; }
  P2 { from B; to Outlet; length 100; diameter 0.1; valve 100000;
       controllers { type esd; setpoint 3.5e6; mode 1; delay 3; reset 3e6; } }
  P3 { from B; to Outlet; length 100; diameter 0.05; valve 20000; }
}
time { dt 0.1; endTime 20; reportEvery 1; }
"""
esd2 = run(TRANSIENT, ESDDICT)
check("esd delay: case converges", transient_solved(esd2), esd2.stdout[-160:])
e2 = parse_ctrls(esd2.stdout).get("P2", [])
ts2 = parse_times(esd2.stdout)
pairs = list(zip(ts2, e2))
pre = [(t, o, tr) for t, (o, tr) in pairs if t < 2.95]
post = [(t, o, tr) for t, (o, tr) in pairs if 3.05 <= t <= 3.5]
check("esd delay: no trip before t=3 (tripped 0, opening 1)",
      pre and all(tr == 0 and o > 0.99 for _, o, tr in pre),
      f"{pre[-1] if pre else None}")
check("esd delay: trip latched at t>=3 (tripped 1, opening 0)",
      post and all(tr == 1 and o < 0.01 for _, o, tr in post),
      f"{post[0] if post else None}")
late = [(t, o, tr) for t, (o, tr) in pairs if t >= 15.0]
check("esd reset: the trip releases once p crosses reset",
      late and any(tr == 0 for _, _, tr in late),
      f"late {late[:3]}")

# ---- 7. PSV openMode below: opens when p < setpoint ----
psv_below = run(TRANSIENT, TRANS % ("controllers { type psv; setpoint 6e6; "
                                    "mode 1; openMode below; }"))
psv_above = run(TRANSIENT, TRANS % ("controllers { type psv; setpoint 6e6; "
                                    "mode 1; openMode above; }"))
pb = parse_ctrls(psv_below.stdout).get("P", [])
pa = parse_ctrls(psv_above.stdout).get("P", [])
check("psv below: p 5e6 < setpoint 6e6 opens (opening 1)",
      pb and len(pb) > 1 and all(o > 0.99 for o, _ in pb[1:]), f"{pb[1] if len(pb) > 1 else pb}")
check("psv above: p 5e6 < setpoint 6e6 stays closed (opening 0)",
      pa and len(pa) > 1 and all(o < 0.01 for o, _ in pa[1:]), f"{pa[1] if len(pa) > 1 else pa}")

# ---- 8. the new cfFatal refusals (steady and transient) ----
def ctrl_case(extra):
    return ("""
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
pipes { P { from A; to B; length 100; diameter 0.1;
  controllers { type pid; kp 1; setpoint 0.1; %s } } }
time { dt 0.1; endTime 1.0; reportEvery 1; }
""" % extra)

refusals = [
    ("maxSignal not above minSignal", "minSignal 0.9; maxSignal 0.3;", "minSignal"),
    ("non-positive openingTime", "openingTime 0;", "travel time"),
    ("negative closingTime", "closingTime -5;", "travel time"),
    ("non-positive maxChange", "maxChange 0;", "maxChange"),
    ("openMode not above/below", "openMode sideways;", "above or below"),
    ("negative delay", "delay -1;", "delay"),
]
for label_txt, extra, needle in refusals:
    bad_t = run(TRANSIENT, ctrl_case(extra))
    check("refused (transient): " + label_txt,
          bad_t.returncode != 0 and needle in bad_t.stdout + bad_t.stderr,
          (bad_t.stdout + bad_t.stderr)[-120:])
    bad_s = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
  controllers { type pid; kp 1; setpoint 0.1; %s } } }
solve { maxIter 50; tol 1e-9; }
""" % extra)
    check("refused (steady): " + label_txt,
          bad_s.returncode != 0 and needle in bad_s.stdout + bad_s.stderr,
          (bad_s.stdout + bad_s.stderr)[-120:])

# a modern case still parses in steady (semantics ignored, grammar owned)
mod_steady = run(STEADY, """
fluid { rho 1000; mu 0.001; }
nodes { A { pressure 5e6; } Outlet { pressure 1e6; } }
pipes { P { from A; to Outlet; length 100; diameter 0.1;
  controllers { type pid; kp 1; setpoint 0.1; bias 0.1; minSignal 0.1;
                maxSignal 0.9; maxChange 0.5; openingTime 5; closingTime 5;
                manualOutput 0.5; openMode below; delay 1; reset 0; } } }
solve { maxIter 50; tol 1e-9; }
""")
check("steady accepts the full extension grammar", steady_solved(mod_steady),
      mod_steady.stdout[-120:])

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("CONTROLLER VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
