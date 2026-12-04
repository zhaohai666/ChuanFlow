#!/usr/bin/env python3
"""Increment 5c: PMCAS on the controller family (the OLGA "moving averaged of
primary controller variable" terminal).

The cascade controller is the honest open-loop probe: it reads its own pipe's
rate as the primary variable, runs the PID law, and SENDS the result to a
secondary's setpoint terminal WITHOUT actuating its own pipe (no kv term). On a
network whose two nodes are fixed-pressure, that rate is therefore independent
of every controller, so the sent signal is a pure function of the trailing
samples of the raw gauge. With bias 0, kp 1, ki 0, kd 0 and no setpoint clamp,
sent_j = S - pv_j, and PMCAS makes pv the moving average of the last N raw
samples ending at this one. Hence, against the identity run (window 1, which is
the raw gauge):

    sent^N_j = mean(sent^1_{max(1,j-N+1) .. j})

window 1 is the identity (the average of one sample is the sample), so a case
with `pmcas 1` must be byte-identical to the same modern case with no pmcas;
window N>1 lags the startup and converges to the same steady value.

usage: check_kernel_pmcas.py <chflow-1d-transient>
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    raise SystemExit(__doc__)

TRANSIENT = sys.argv[1]
fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def run(body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "c.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return subprocess.run([TRANSIENT, path], capture_output=True,
                              text=True, cwd=tmp)


def parse_sent(stdout, pipe):
    out = []
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks[:2] == ["ctrl", pipe]:
            d = {}
            for i in range(2, len(toks) - 1, 2):
                try:
                    d[toks[i]] = float(toks[i + 1])
                except ValueError:
                    d[toks[i]] = toks[i + 1]
            if "sent" in d:
                out.append(d["sent"])
    return out


S = 0.05


def case(pmcas):
    extra = f" pmcas {pmcas};" if pmcas is not None else ""
    return f"""
fluid {{ rho 1000; mu 0.001; }}
nodes {{ A {{ fixedPressure 5e6; volume 1.0; }}
         B {{ fixedPressure 1e6; volume 1.0; }} }}
pipes {{
  C {{ from A; to B; length 200; diameter 0.08;
       controllers {{ type cascade; kp 1; ki 0; kd 0; bias 0;
                     setpoint {S}; secondary P;{extra} }} }}
  P {{ from A; to B; length 200; diameter 0.05; valve 5;
       controllers {{ type pid; kp 1; setpoint 0.01; mode 2;
                     manualOutput 0.5; }} }}
}}
time {{ dt 0.1; endTime 40.0; reportEvery 1; }}
"""


a = run(case(None))
check("baseline case converges", a.returncode == 0
      and "transient solved" in a.stdout, a.stdout[-140:])
aS = parse_sent(a.stdout, "C")
w1 = run(case(1))
w1S = parse_sent(w1.stdout, "C")
check("pmcas 1 is the identity (byte-identical sent series)",
      aS and w1S and len(aS) == len(w1S)
      and all(near(x, y) for x, y in zip(aS, w1S)),
      f"len {len(aS)}/{len(w1S)}")

w3 = run(case(3))
bS = parse_sent(w3.stdout, "C")
check("pmcas 3 case converges", w3.returncode == 0
      and "transient solved" in w3.stdout, w3.stdout[-140:])
check("pmcas 3 has the same sample count",
      bS and len(bS) == len(aS), f"{len(bS)} vs {len(aS)}")

# the moving-average recurrence, against the identity series
ok = True
bad = None
for j in range(1, len(bS)):
    lo = max(1, j - 3 + 1)
    want = sum(aS[lo:j + 1]) / (j - lo + 1)
    if not near(bS[j], want, 1e-9):
        ok = False
        bad = (j, bS[j], want)
        break
check("pmcas 3: sent_j is the trailing mean of the identity sent",
      ok, f"first mismatch j={bad[0]} got {bad[1]:.6f} want {bad[2]:.6f}"
      if bad else "")

check("pmcas 3 smooths the startup (differs from the identity somewhere)",
      any(not near(x, y, 1e-9) for x, y in zip(aS[1:], bS[1:])),
      "")
check("pmcas 3 converges to the same steady value",
      near(bS[-1], aS[-1], 1e-9), f"{bS[-1]:.6f} vs {aS[-1]:.6f}")

w6 = run(case(6))
cS = parse_sent(w6.stdout, "C")
ok6 = True
for j in range(1, len(cS)):
    lo = max(1, j - 6 + 1)
    want = sum(aS[lo:j + 1]) / (j - lo + 1)
    if not near(cS[j], want, 1e-9):
        ok6 = False
        break
check("pmcas 6: the same recurrence holds for a longer window",
      cS and len(cS) == len(aS) and ok6, "")
check("pmcas 6 lags more than pmcas 3 at the startup",
      cS and len(cS) > 3 and abs(cS[2] - aS[2]) >= abs(bS[2] - aS[2]) - 1e-12,
      "")


def refuses(label, body, want):
    rr = run(body)
    out = (rr.stdout + rr.stderr).strip()
    check(f"refused: {label}", rr.returncode != 0 and want in out,
          out.splitlines()[-1][:130] if out else "no message")


refuses("a pmcas window of zero", case(0), "at least one sample")
refuses("a negative pmcas window", case(-2), "at least one sample")

if fails:
    raise SystemExit(f"PMCAS verification FAILED: {fails}")
print("PMCAS is the trailing moving average of the controller's primary "
      "variable: window 1 is the identity, window N reproduces the trailing "
      "mean of the identity signal exactly, it smooths the startup and "
      "converges to the same steady value, and a degenerate window is refused")
