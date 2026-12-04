#!/usr/bin/env python3
"""Increment 5c-2 (ctrlout): the controller OUTPUT surface on the 1D kernel.

The OLGA Controller group (output_variables.json, group=Controller) names
eleven readout variables: ACTIVATED, CONTR, ERRVAR, INTGVAR, MEASVAR, MODE,
PMCAS, RATELIMITED, SATURATED, SETPOINT, SETPVAR. The transient march now
latches the eight it does not already carry (the committed opening is CONTR,
the cascade's sent value is SETPOINT, the declared mode is MODE) and the app
prints them on one `ctrlOut <name> ...` line per modern controller per
sample -- a different first word, so every pre-existing `ctrl ...` line and
every existing parser is byte-identical.

usage: check_kernel_ctrlout.py <chflow-1d-steady> <chflow-1d-transient>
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


def parse_ctrls(stdout):
    """The pre-existing `ctrl <name> ...` lines only (the regression guard)."""
    ctrls = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "ctrl":
            ctrls.setdefault(toks[1], []).append(kv_of(toks[2:]))
    return ctrls


def parse_ctrlouts(stdout):
    outs = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "ctrlOut":
            outs.setdefault(toks[1], []).append(kv_of(toks[2:]))
    return outs


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


HEAD = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; volume 1.0; } B { fixedPressure 1e6; volume 1.0; } }
"""

# ---------------------------------------------------------------- PID Auto
# kp 2 / ki 0.5 on a 0.002 setpoint, actuator ramp 0.02/step (openingTime 5
# with dt 0.1 beats maxChange 0.5). Frame 0 is the pre-step state (all zeros);
# frame 1 runs the law on qPrev = 0: e = 0.002, int = 0.0002, u = 0.0041
# inside [0,1] (not saturated), the stroke cut (ratelimited). Once the flow
# overshoots, u leaves the range: saturated 1 and the integral freezes.
PID = HEAD + """
pipes {
  P { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 2; ki 0.5; setpoint 0.002; mode 1;
                    minSignal 0; maxSignal 1;
                    maxChange 0.5; openingTime 5; closingTime 5; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
pid = run(TRANSIENT, PID)
check("pid: case converges", transient_solved(pid), pid.stdout[-160:])
po = parse_ctrlouts(pid.stdout).get("P", [])
co = parse_ctrls(pid.stdout).get("P", [])
check("pid: one ctrlOut line per sample frame", len(po) == len(co) == 11,
      f"{len(po)} vs {len(co)}")
check("pid: frame 0 reports the pre-step state (all zeros, mode 1)",
      po and all(near(po[0][k], 0) for k in
                 ("measvar", "pmcas", "setpvar", "errvar", "intgvar"))
      and po[0]["saturated"] == 0 and po[0]["ratelimited"] == 0
      and po[0]["activated"] == 0 and po[0]["mode"] == 1,
      str(po[0]) if po else "missing")
f1 = po[1] if len(po) > 1 else {}
check("pid: frame 1 law values (e = sp - 0, int = e dt, stroke cut)",
      near(f1.get("measvar", 1), 0) and near(f1.get("setpvar", 0), 0.002)
      and near(f1.get("errvar", 0), 0.002)
      and near(f1.get("intgvar", 0), 0.0002)
      and f1.get("saturated") == 0 and f1.get("ratelimited") == 1
      and f1.get("activated") == 1,
      str(f1))
check("pid: errvar = setpvar - measvar on every solved frame",
      all(near(r["errvar"], r["setpvar"] - r["measvar"], 1e-9)
          for r in po[1:]))
sat = [r for r in po[2:] if r["saturated"] == 1]
check("pid: saturation witness appears once the loop overshoots", len(sat) >= 2)
check("pid: integral frozen across consecutive saturated frames",
      all(near(sat[i]["intgvar"], sat[i + 1]["intgvar"], 1e-12)
          for i in range(len(sat) - 1)))
check("pid: ratelimited frames move the opening within maxChange*dt",
      all(abs(co[i]["opening"] - co[i - 1]["opening"]) <= 0.05 + 1e-12
          for i, r in enumerate(po[1:], 1) if r["ratelimited"] == 1))
check("pid: the pre-existing opening line still parses unchanged",
      co and near(co[0]["opening"], 1.0) and "tripped" in co[0])

# ------------------------------------------------- minimal controller: silent
# No extension key -> not modern -> neither the old ctrl line nor the new
# ctrlOut line prints (the pre-upgrade byte contract).
MIN = HEAD + """
pipes {
  P { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.002; } }
}
time { dt 0.1; endTime 0.5; reportEvery 1; }
"""
mn = run(TRANSIENT, MIN)
check("minimal: case converges", transient_solved(mn), mn.stdout[-160:])
check("minimal: no ctrl line and no ctrlOut line printed",
      "ctrl " not in mn.stdout.replace("[chflow] ", "")
      and "ctrlOut" not in mn.stdout)

# ------------------------------------------------------------------- ESD
# pFrom 5e6 is above the 3e6 trip setpoint from the start: the delay 0.5
# trips at t = 0.5 (frame 5). ACTIVATED is the trip itself, so it must mirror
# the pre-existing `tripped` flag and stay 0 while the timer runs.
ESD = HEAD + """
pipes {
  E { from A; to B; length 100; diameter 0.05;
      controllers { type esd; setpoint 3e6; openMode above; delay 0.5;
                    reset 1e5; minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
esd = run(TRANSIENT, ESD)
eo = parse_ctrlouts(esd.stdout).get("E", [])
ec = parse_ctrls(esd.stdout).get("E", [])
check("esd: case converges", transient_solved(esd), esd.stdout[-160:])
check("esd: activated 0 while the delay timer runs",
      eo and all(r["activated"] == 0 for r in eo[1:5]), str([r["activated"] for r in eo[1:5]]))
check("esd: activated 1 once tripped, and it mirrors the trip line",
      eo and all(r["activated"] == 1 for r in eo[5:])
      and all((r["activated"] == 1) == (c["tripped"] == 1)
              for r, c in zip(eo[1:], ec[1:])),
      str([r["activated"] for r in eo[5:]]))
check("esd: setpvar holds the declared trip setpoint",
      eo and near(eo[1]["setpvar"], 3e6))
check("esd: errvar = setpoint - measured pressure",
      eo and near(eo[1]["errvar"], 3e6 - 5e6, 1e-6))

# ------------------------------------------------------------------- PSV
# setpoint 4e6 below pFrom 5e6: relief lifts after delay 0.3 (frame 3) and
# ACTIVATED tracks the lift, not a trip latch.
PSV = HEAD + """
pipes {
  V { from A; to B; length 100; diameter 0.05;
      controllers { type psv; setpoint 4e6; openMode above; delay 0.3;
                    minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
psv = run(TRANSIENT, PSV)
vo = parse_ctrlouts(psv.stdout).get("V", [])
check("psv: case converges", transient_solved(psv), psv.stdout[-160:])
check("psv: activated follows the lift condition after the delay",
      vo and vo[1]["activated"] == 0 and vo[2]["activated"] == 0
      and all(r["activated"] == 1 for r in vo[3:]),
      str([r["activated"] for r in vo[1:]]))

# ---------------------------------------------------------------- cascade
# The cascade sends a setpoint, not a valve signal: SETPOINT is the pre-
# existing sent line, SETPVAR its own declared setpoint, and the law's error
# is setpoint - measvar. No stroke witness (no valve on this pipe).
CAS = HEAD + """
pipes {
  C { from A; to B; length 100; diameter 0.05;
      controllers { type cascade; secondary S; kp 1; setpoint 0.01;
                    minSetpoint 0; maxSetpoint 1; } }
  S { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.002; minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
cas = run(TRANSIENT, CAS)
ca = parse_ctrlouts(cas.stdout).get("C", [])
cc = parse_ctrls(cas.stdout).get("C", [])
check("cascade: case converges", transient_solved(cas), cas.stdout[-160:])
check("cascade: sent line carries SETPOINT, unchanged",
      cc and any("sent" in r for r in cc))
check("cascade: setpvar is the declared setpoint, errvar the law error",
      ca and near(ca[1]["setpvar"], 0.01)
      and near(ca[1]["errvar"], 0.01 - ca[1]["measvar"], 1e-9))
check("cascade: no stroke witness (the loop drives no valve)",
      ca and all(r["ratelimited"] == 0 for r in ca))

# ------------------------------------------------------------ manual mode
# A PID parked in Manual computes nothing: ERRVAR/INTGVAR zero, ACTIVATED 0,
# but SETPVAR still reports the held setpoint variable and MODE reads 2.
MAN = HEAD + """
pipes {
  M { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.002; mode 2; manualOutput 0.5;
                    minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 0.5; reportEvery 1; }
"""
man = run(TRANSIENT, MAN)
mo = parse_ctrlouts(man.stdout).get("M", [])
check("manual: case converges", transient_solved(man), man.stdout[-160:])
check("manual: activated 0, errvar 0, intgvar 0, setpvar held, mode 2",
      mo and all(r["activated"] == 0 and r["errvar"] == 0
                 and r["intgvar"] == 0 and near(r["setpvar"], 0.002)
                 and r["mode"] == 2 for r in mo[1:]))

# ------------------------------------------------------------------ pmcas
# A window of 3 averages the trailing committed gauge samples: PMCAS is the
# mean of the last three MEASVARs (once the window is full) and differs from
# the raw gauge the moment the flow moves.
PMC = HEAD + """
pipes {
  G { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 2; ki 0.5; setpoint 0.002;
                    minSignal 0; maxSignal 1; pmcas 3; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
pmc = run(TRANSIENT, PMC)
go = parse_ctrlouts(pmc.stdout).get("G", [])
check("pmcas: case converges", transient_solved(pmc), pmc.stdout[-160:])
check("pmcas: window-3 average of the trailing raw samples",
      go and near(go[4]["pmcas"],
                  (go[2]["measvar"] + go[3]["measvar"] + go[4]["measvar"]) / 3.0,
                  1e-9)
      and not near(go[4]["pmcas"], go[4]["measvar"], 1e-12),
      str(go[4]) if len(go) > 4 else "missing")

# ------------------------------------------------------- signal family bits
# Selector / switch / table / linear combination: the output surface reports
# the setpoint variable only where the law holds one (switch), and the error
# only where a law computes one (switch: setpoint - measure).
SEL = HEAD + """
pipes {
  Y { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.7; } }
  Q { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.01; mode 2; manualOutput 0.3; } }
  Z { from A; to B; length 100; diameter 0.05;
      controllers { type selector; highFrom Y; lowFrom Q; } }
  W { from A; to B; length 100; diameter 0.05;
      controllers { type switch; setpoint 3e6; openMode above; } }
  T { from A; to B; length 100; diameter 0.05;
      controllers { type table; tableX ( 4e6 6e6 ); tableY ( 0.2 0.8 ); } }
  L { from A; to B; length 100; diameter 0.05;
      controllers { type linearcombination; coefficients ( 0 0.5 0.5 );
                    highFrom Y; lowFrom Q; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
sel = run(TRANSIENT, SEL)
check("signal family: case converges", transient_solved(sel), sel.stdout[-160:])
so = parse_ctrlouts(sel.stdout)
check("selector: no setpoint law -> setpvar 0, errvar 0, activated 1",
      "Z" in so and near(so["Z"][1]["setpvar"], 0)
      and near(so["Z"][1]["errvar"], 0) and so["Z"][1]["activated"] == 1)
check("switch: setpvar held, errvar = setpoint - measured pressure",
      "W" in so and near(so["W"][1]["setpvar"], 3e6)
      and near(so["W"][1]["errvar"], 3e6 - 5e6, 1e-6))
check("table: shape block reports the gauge only (setpvar 0, errvar 0)",
      "T" in so and near(so["T"][1]["setpvar"], 0)
      and near(so["T"][1]["errvar"], 0)
      and near(so["T"][1]["measvar"], 5e6, 1e-6))
check("linearcombination: weighted sum has no setpoint law",
      "L" in so and near(so["L"][1]["setpvar"], 0)
      and near(so["L"][1]["errvar"], 0))

# -------------------------------------------------------------------- STD
# The STD gauge is the converted standard flow, so ERRVAR = setpoint -
# qStd with qStd = meas * rho / rhoSurface (outputUnit default 1).
STD = HEAD + """
pipes {
  D { from A; to B; length 100; diameter 0.1;
      controllers { type std; setpoint 3.06e6; rhoSurface 100; kp 1e-7;
                    ki 1e-6; minSignal 0; maxSignal 1; } }
}
time { dt 0.1; endTime 1.0; reportEvery 1; }
"""
std = run(TRANSIENT, STD)
do = parse_ctrlouts(std.stdout).get("D", [])
check("std: case converges", transient_solved(std), std.stdout[-160:])
check("std: errvar = setpoint - converted standard flow",
      do and near(do[1]["errvar"],
                  3.06e6 - do[1]["measvar"] * 1000.0 / 100.0, 1e-6),
      str(do[1]) if do else "missing")
check("std: integral memory reported while the loop runs",
      do and do[1]["intgvar"] != 0)

# ------------------------------------------------- steady + no-controller
# The steady kernel never ran the laws and prints no ctrl line; the output
# surface must not leak there either. A controller-free transient case prints
# nothing new.
ST = HEAD + """
pipes {
  P { from A; to B; length 100; diameter 0.05;
      controllers { type pid; kp 1; setpoint 0.002; minSignal 0; maxSignal 1; } }
}
"""
st = run(STEADY, ST)
check("steady: no ctrlOut line leaks into the steady report",
      "ctrlOut" not in st.stdout)
NC = HEAD + """
pipes { P { from A; to B; length 100; diameter 0.05; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nc = run(TRANSIENT, NC)
check("no controller: nothing new printed",
      transient_solved(nc) and "ctrl" not in nc.stdout.replace("[chflow] ", ""))

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("CTRLOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
