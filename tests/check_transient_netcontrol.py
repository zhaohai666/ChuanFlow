#!/usr/bin/env python3
"""5.474 (F2): NETCONTROL -- network-level control preset on the transient
network (chflow-1d-transient).

usage: check_transient_netcontrol.py <solver> <case.dict>

A top-level `netControl { <loop> { measure nodePressure|pipeFlow; target
<name>; setpoint <value>; actuator <pipe>; kp; ki; kd; minSignal;
maxSignal; action direct|reverse; initial <opening>; } }` block binds a
NETWORK-level measured quantity to one actuator pipe's valve opening with
the same PID law the controllers{} family ships:
    e_n = action * (setpoint - measured_{n-1})     (state at step entry)
    I_cand = I_{n-1} + e_n dt,  D = (e_n - e_{n-1})/dt
    u_raw = kp e_n + ki I_cand + kd D
    u_n = clamp(minSignal, maxSignal, u_raw)
    I_n = I_{n-1} if u_raw saturated else I_cand  (conditional integration)
    kv[actuator] += (1 - u_n) * 1e4
The checker replays this recursion frame by frame from the printed
measurement and opening values alone, proves the setpoint is tracked in the
reverse-action valve loop (the unbounded network equilibrium sits at
150094 Pa, the declared setpoint at 170000 Pa), exercises the pipeFlow
measurement arm, proves the undeclared twin prints no netControl line, and
checks every loud refusal.
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
SOLVER, CASE = sys.argv[1:3]
BASE = open(CASE).read()
FAILS = []


def ok(name, cond, detail=""):
    print(("ok:   " if cond else "FAIL: ") + name
          + (f" ({detail})" if detail else ""))
    if not cond:
        FAILS.append(name)


def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as fh:
        fh.write(text)
    try:
        r = subprocess.run([SOLVER, path], capture_output=True, text=True,
                           timeout=120)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)


def parse(out):
    ts = []
    lines = []
    cur_t = None
    for line in out.splitlines():
        body = line.replace("[chflow] ", "")
        tok = body.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 2 and tok[1] != "netControl":
            try:
                cur_t = float(tok[1])
                ts.append(cur_t)
            except ValueError:
                pass
        elif tok[0] == "netControl":
            d = {"name": tok[1]}
            for key in ("t", "meas", "setpoint", "error", "opening"):
                d[key] = float(tok[tok.index(key) + 1])
            lines.append(d)
    return ts, lines


rc, out = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
ts, nc = parse(out)

# declared constants (read from the case text)
dt = float(re.search(r"\bdt\s+([-\d.eE+]+)\s*;", BASE).group(1))
sp = float(re.search(r"\bsetpoint\s+([-\d.eE+]+)\s*;", BASE).group(1))
kp = float(re.search(r"\bkp\s+([-\d.eE+]+)\s*;", BASE).group(1))
ki = float(re.search(r"\bki\s+([-\d.eE+]+)\s*;", BASE).group(1))
kd = float(re.search(r"\bkd\s+([-\d.eE+]+)\s*;", BASE).group(1))
umin = float(re.search(r"\bminSignal\s+([-\d.eE+]+)\s*;", BASE).group(1))
umax = float(re.search(r"\bmaxSignal\s+([-\d.eE+]+)\s*;", BASE).group(1))
uinit = float(re.search(r"\binitial\s+([-\d.eE+]+)\s*;", BASE).group(1))
act = -1.0 if re.search(r"\baction\s+reverse\s*;", BASE) else 1.0

ok("one netControl line per emitted frame", len(nc) == len(ts),
   f"{len(nc)} vs {len(ts)}")
ok("every line carries the loop name pLoop",
   all(d["name"] == "pLoop" for d in nc))
ok("t column agrees with the frame clock",
   all(abs(d["t"] - t) < 1e-12 for d, t in zip(nc, ts)))
ok("frame 0 reports the declared initial opening",
   abs(nc[0]["opening"] - uinit) < 1e-12 and abs(nc[0]["meas"] - 1.0e5) < 1e-9,
   f"open={nc[0]['opening']} meas={nc[0]['meas']}")

# ---- independent PID replay ------------------------------------------------
I = 0.0
e_prev = 0.0
worst = 0.0
worst_err = 0.0
for n in range(1, len(nc)):
    # the step that produced frame n read the state at frame n-1
    meas_prev = nc[n - 1]["meas"]
    e = act * (sp - meas_prev)
    I_cand = I + e * dt
    D = (e - e_prev) / dt
    raw = kp * e + ki * I_cand + kd * D
    sat = raw < umin or raw > umax
    u = min(max(raw, umin), umax)
    if not sat:
        I = I_cand
    e_prev = e
    worst = max(worst, abs(u - nc[n]["opening"]))
    # reported error is the current-state error at this frame's clock
    worst_err = max(worst_err,
                    abs(nc[n]["error"] - act * (sp - nc[n]["meas"])))
ok("PID recursion reproduced frame by frame (1e-9)", worst < 1e-9,
   f"worst {worst:.3e}")
ok("reported error = action*(setpoint - measured) (1e-9)", worst_err < 1e-9,
   f"worst {worst_err:.3e}")
ok("opening stays inside [minSignal, maxSignal]",
   all(umin - 1e-12 <= d["opening"] <= umax + 1e-12 for d in nc))

# the loop throttles the valve into the interior and tracks the setpoint
interior = [d for d in nc if umin + 1e-3 < d["opening"] < umax - 1e-3]
ok("loop drives the actuator into its interior", len(interior) > 50,
   f"{len(interior)} interior frames")
final = nc[-1]
ok("final pressure tracks the setpoint within 1%",
   abs(final["meas"] - sp) <= 0.01 * sp,
   f"meas={final['meas']:.3f} sp={sp}")
above = [d["opening"] for d in nc[100:] if d["error"] > 0]
below = [d["opening"] for d in nc[100:] if d["error"] < 0]
ok("reverse action: measured above setpoint opens the valve",
   above and below and sum(above) / len(above) > sum(below) / len(below),
   f"above={sum(above)/max(len(above),1):.6f} "
   f"below={sum(below)/max(len(below),1):.6f}")

# ---- pipeFlow measurement arm ---------------------------------------------
pf = BASE.replace("        measure nodePressure;\n        target M;\n",
                  "        measure pipeFlow;\n        target Fill;\n")
pf = re.sub(r"setpoint [-\d.eE+]+;", "setpoint 2.0e-5;", pf, count=1)
ok("pipeFlow variant differs from base", pf != BASE)
rcp, outp = run_text(pf)
ts_p, nc_p = parse(outp)
ok("pipeFlow case ran", rcp == 0, f"rc={rcp}")
ok("pipeFlow case emits one line per frame and replays the PID law",
   len(nc_p) == len(ts_p) and len(nc_p) > 10)
I = 0.0
e_prev = 0.0
worst_p = 0.0
for n in range(1, len(nc_p)):
    e = act * (2.0e-5 - nc_p[n - 1]["meas"])
    I_cand = I + e * dt
    raw = kp * e + ki * I_cand + kd * (e - e_prev) / dt
    sat = raw < umin or raw > umax
    u = min(max(raw, umin), umax)
    if not sat:
        I = I_cand
    e_prev = e
    worst_p = max(worst_p, abs(u - nc_p[n]["opening"]))
ok("pipeFlow PID replay matches (1e-9)", worst_p < 1e-9,
   f"worst {worst_p:.3e}")

# ---- undeclared twin -------------------------------------------------------
twin = re.sub(r"\nnetControl\s*\{.*?\n\}\n", "\n", BASE, count=1, flags=re.S)
ok("twin text drops the netControl block", twin != BASE
   and not re.search(r"(?m)^netControl\s*\{", twin))
rct, outt = run_text(twin)
ts_t, nc_t = parse(outt)
ok("undeclared twin ran", rct == 0, f"rc={rct}")
ok("undeclared twin prints no netControl line", len(nc_t) == 0)
m_last_m = None
cur = None
for line in outt.splitlines():
    body = line.replace("[chflow] ", "")
    tok = body.split()
    if tok and tok[0] == "node" and len(tok) > 1 and tok[1] == "M":
        m_last_m = float(tok[tok.index("p") + 1])
ok("undeclared twin settles on its own equilibrium (far from setpoint)",
   m_last_m is not None and abs(m_last_m - sp) > 0.05 * sp,
   f"base pM={m_last_m}")
# the declared run's non-netControl rows are changed only by the loop: a
# second declared run reproduces the output byte-for-byte (determinism)
rc2, out2 = run_text(BASE)
ok("declared run is deterministic", rc2 == 0 and out2 == out)

# ---- loud refusals ---------------------------------------------------------
def refused(text, needle, what):
    rc, o = run_text(text)
    ok("reject: " + what, rc != 0 and needle in o, f"rc={rc}")


refused(BASE.replace("        action reverse;\n",
                     "        action reverse;\n        bogus 1;\n"),
        "unknown key", "unknown loop key")
refused(BASE.replace("        actuator Drain;\n", ""),
        "needs measure, target, setpoint and actuator", "missing actuator")
refused(BASE.replace("measure nodePressure;", "measure nonsense;"),
        "nodePressure or pipeFlow", "bad measure word")
refused(BASE.replace("action reverse;", "action sideways;"),
        "direct or reverse", "bad action word")
refused(BASE.replace("kp 2.0e-5; ki 1.0e-3; kd 0;", "kp 0; ki 0; kd 0;"),
        "declares no gain", "zero gains")
refused(BASE.replace("kp 2.0e-5;", "kp -1;"), "negative gain",
        "negative gain")
refused(BASE.replace("maxSignal 1;", "maxSignal 0;"),
        "maxSignal is not above minSignal", "inverted clamp")
refused(BASE.replace("initial 1;", "initial 2;"),
        "initial opening outside", "initial outside clamp")
refused(BASE.replace("target M;", "target Nope;"),
        "names no node", "unknown node target")
refused(BASE.replace("        measure nodePressure;\n        target M;\n",
                     "        measure pipeFlow;\n        target Nope;\n"),
        "names no pipe", "unknown pipe target")
refused(BASE.replace("actuator Drain;", "actuator Nope;"),
        "names no pipe", "unknown actuator")
with_ctrl = BASE.replace(
    "Drain { from M; to B; length 5; diameter 0.015; }",
    "Drain { from M; to B; length 5; diameter 0.015;\n"
    "            controllers { type pid; kp 1; setpoint 1; } }")
refused(with_ctrl, "already carries a controllers{} loop",
        "actuator carries a pipe controller")
second = BASE.replace(
    "    pLoop\n", "    qLoop\n    {\n"
    "        measure nodePressure;\n        target M;\n"
    "        setpoint 1.6e5;\n        actuator Drain;\n"
    "        kp 1.0e-5; ki 0; kd 0;\n    }\n    pLoop\n", 1)
refused(second, "drive the same actuator", "two loops on one actuator")
refused(re.sub(r"\nnetControl\s*\{.*?\n\}\n", "\nnetControl\n{\n}\n", BASE,
               count=1, flags=re.S),
        "declares no control loop", "empty netControl block")

if FAILS:
    print(f"\n{len(FAILS)} netControl check(s) failed")
    raise SystemExit(1)
print(f"netControl: {len(ts)} frames, opening inside"
      f" {sum(d['opening'] for d in interior)/len(interior):.6f} average,"
      f" final meas {final['meas']:.3f} Pa vs setpoint {sp:.0f} Pa - all"
      f" checks passed")
