#!/usr/bin/env python3
"""5.287 (H4): independent verification of the material-balance tank.

A closed slightly-compressible volume. The produced stock-tank volume times
Bo equals the underground depletion exactly:

    N_p(t) = sum_i rate_i * time_i            (cumulative surface, sm3)
    p(t)   = p_0 - N_p Bo / (V_0 c_t)         (tank material balance)
    produced = N_p Bo                          (underground volume removed)
    depletion = V_0 c_t (p_0 - p)              (the same, from the pressure)

The checker re-derives p, produced and depletion at every step from the case
text (pure Python) and asserts produced == depletion to 1e-12 -- that is the
"produced equals underground reduction" statement. The pressure decline is
monotone and the closure token is the same residual. Rejections: a
non-positive initialVolume / initialPressure / compressibility / Bo, a
negative rate, a non-positive step time, no production steps.

usage: check_network_mbal.py <steadyExe> <caseDict>
"""
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, atol=1e-12):
    return abs(got - want) <= 1e-12 * max(abs(want), 1.0) + atol


def run(exe, case, expect_fail=False):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    if expect_fail:
        return r.returncode != 0, r.stderr
    return r.returncode, r.stdout + r.stderr


def scalar(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", src)
    if m:
        return float(m.group(1))
    if default is None:
        raise SystemExit("case: missing " + key)
    return default


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit("unbalanced " + key)


def subdicts(body):
    out = []
    for m in re.finditer(r"(\w+)\s*\{", body):
        name = m.group(1)
        s = body.index("{", m.start())
        d = 0
        for j in range(s, len(body)):
            if body[j] == "{":
                d += 1
            elif body[j] == "}":
                d -= 1
                if d == 0:
                    out.append((name, body[s + 1:j]))
                    break
    return out


src = open(CASE).read()
mb = block_body(src, "mbal")
V0 = scalar(mb, "initialVolume")
p0 = scalar(mb, "initialPressure")
ct = scalar(mb, "compressibility")
bo = scalar(mb, "formationVolumeFactor", 1.0)
prod = block_body(mb, "production")
steps = []
for name, body in subdicts(prod):
    t = float(re.search(r"time\s+([-+0-9.eE]+)", body).group(1))
    q = float(re.search(r"rate\s+([-+0-9.eE]+)", body).group(1))
    steps.append((t, q))

rc, out = run(STEADY_EXE, CASE)
check("solve converged", rc == 0 and "converged" in out, out[-200:] if rc else "")

rep = {}
for m in re.finditer(r"mbal time ([-+0-9.eE]+) cumulative ([-+0-9.eE]+) pressure ([-+0-9.eE]+) produced ([-+0-9.eE]+) depletion ([-+0-9.eE]+) closure ([-+0-9.eE]+)", out):
    rep[float(m.group(1))] = tuple(float(g) for g in m.groups()[1:])
check("all steps reported", len(rep) == len(steps),
      f"{len(rep)} vs {len(steps)}")

cum = 0.0
prev_p = p0
for t, q in steps:
    cum += q * t
    p = p0 - cum * bo / (V0 * ct)
    produced = cum * bo
    depletion = V0 * ct * (p0 - p)
    key = t
    got = rep[key]
    check(f"step t={t:g} cumulative", near(got[0], cum), f"{got[0]!r} vs {cum!r}")
    check(f"step t={t:g} pressure", near(got[1], p), f"{got[1]!r} vs {p!r}")
    check(f"step t={t:g} produced", near(got[2], produced))
    check(f"step t={t:g} depletion", near(got[3], depletion))
    # the load-bearing identity: produced == underground depletion (1e-12)
    check(f"step t={t:g} produced == depletion", near(got[2], got[3], 1e-12),
          f"closure {got[4]!r}")
    check(f"step t={t:g} closure token is the residual",
          near(got[4], got[2] - got[3], 1e-12))
    # monotone decline (a producing tank never re-pressurises)
    check(f"step t={t:g} pressure declines", p <= prev_p + 1e-9)
    prev_p = p

# --- rejections ---
def refuse(name, repl):
    bad = src.replace(repl[0], repl[1])
    with open("/tmp/_cf_mbal_bad.dict", "w") as fh:
        fh.write(bad)
    failed, err = run(STEADY_EXE, "/tmp/_cf_mbal_bad.dict", True)
    check(name, failed, err[-120:])

refuse("reject non-positive initialVolume", ("initialVolume 1.0e6;", "initialVolume 0.0;"))
refuse("reject non-positive compressibility", ("compressibility 1.0e-9;", "compressibility -1.0;"))
refuse("reject non-positive initialPressure", ("initialPressure 3.0e7;", "initialPressure 0.0;"))
refuse("reject negative rate", ("rate 0.02;", "rate -0.02;"))
refuse("reject non-positive time", ("time 2000.0;", "time 0.0;"))

bad = src.replace("formationVolumeFactor 1.2;", "formationVolumeFactor -1.0;")
with open("/tmp/_cf_mbal_bo.dict", "w") as fh:
    fh.write(bad)
failed, err = run(STEADY_EXE, "/tmp/_cf_mbal_bo.dict", True)
check("reject non-positive Bo", failed and "formationVolumeFactor" in err, err[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
