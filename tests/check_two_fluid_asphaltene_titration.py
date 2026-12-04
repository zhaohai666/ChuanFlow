#!/usr/bin/env python3
"""5.274 verification: asphaltene AFT TITRATION DEPOSITION.

usage: check_two_fluid_asphaltene_titration.py <exe> <case.dict> <tmpdir>

The kernel integrates the declared titrant rate on its own clock and prices
the deposited fraction on the declared two-knee curve:

    V(t) = titrantRate * t
    w(V) = depositFraction * clamp((V - onsetVolume)/(completionVolume - onsetVolume), 0, 1)

Both knees are closed forms: deposition starts exactly at t0 = onsetVolume/
titrantRate and completes at t1 = completionVolume/titrantRate. The checker
re-derives V by replicating the kernel's accumulation (V += rate*dt per step,
the same IEEE 754 sequence as the kernel, bit-exact) and ties w to the
closed-form ramp at 1e-12. It also witnesses the knee positions: the first
frame with w > 0 is exactly the one whose step index equals ceil(onsetVolume
/(rate*dt)), and the first frame with w == depositFraction is the one whose
step index equals ceil(completionVolume/(rate*dt)). The passive twin (block
undeclared) prints no `titration` line, and the inert declaration (rate 0)
leaves V and w at zero. Loud refusals close the deck.
"""
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE, TMP = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
CASE_DIR = CASE.parent

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        msg = name + (" | " + detail if detail else "")
        print("FAIL:", msg)
        failures.append(msg)


def relerr(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(path):
    out = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(m.group(1)), "vm": float(m.group(2)),
                   "cells": {}}
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] titration V (\S+) w (\S+)", line)
        if m:
            cur["titr"] = (float(m.group(1)), float(m.group(2)))
    if cur is not None:
        frames.append(cur)
    return frames


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    at = re.search(r"asphalteneTitration\s*\{(.*?)\n\}", src, re.S).group(1)
    rate = scal(at, "titrantRate")
    V0 = scal(at, "onsetVolume")
    V1 = scal(at, "completionVolume")
    z = scal(at, "depositFraction")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")

    # ---- 1. the titration arm ---------------------------------------------
    rc, out = run(CASE)
    ok("titration arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("every frame reports a titration line",
       len(fr) > 2 and all("titr" in f for f in fr))

    # replicate the kernel's V accumulation (same IEEE sequence): frame 0 is
    # the initial state (V = 0), frame k carries k steps of rate*dt
    worstV = 0.0
    worstW = 0.0
    v = 0.0
    for k, f in enumerate(fr):
        if k > 0:
            v += rate * dt
        wantW = z * min(max((v - V0) / (V1 - V0), 0.0), 1.0)
        worstV = max(worstV, relerr(f["titr"][0], v))
        worstW = max(worstW, relerr(f["titr"][1], wantW))
    ok("V replicates the kernel accumulation (worst %.3g)" % worstV,
       worstV < 1e-14)
    ok("w == closed-form ramp (worst %.3g)" % worstW, worstW < 1e-12)

    # knee positions: the first frame with w > 0 is exactly the one whose
    # step index is the first accumulated V past the knee volume
    v = 0.0
    m0 = m1 = None
    for k in range(1, len(fr)):
        v += rate * dt
        if m0 is None and v > V0:
            m0 = k
        if m1 is None and v >= V1:
            m1 = k
    firstPositive = next(i for i, f in enumerate(fr) if f["titr"][1] > 0)
    firstPlateau = next(i for i, f in enumerate(fr)
                        if relerr(f["titr"][1], z) < 1e-12)
    ok("onset knee at step %d (t0 = V0/rate = %.3g s; got %d)"
       % (m0, V0 / rate, firstPositive), firstPositive == m0)
    ok("completion knee at step %d (t1 = V1/rate = %.3g s; got %d)"
       % (m1, V1 / rate, firstPlateau), firstPlateau == m1)

    # the ramp is monotonic
    ok("w is monotonic non-decreasing",
       all(fr[i]["titr"][1] <= fr[i + 1]["titr"][1] + 1e-18
           for i in range(len(fr) - 1)))

    # ---- 2. the passive twin and the inert declaration --------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared asphalteneTitration prints no titration line",
       "titration" not in outp)

    inert = re.sub(r"asphalteneTitration\s*\{.*?\n\}",
                   "asphalteneTitration { titrantRate 0.0; onsetVolume 0.2;"
                   " completionVolume 0.6; depositFraction 0.05; }",
                   src, flags=re.S)
    p = TMP / "case_inert.dict"
    TMP.mkdir(parents=True, exist_ok=True)
    p.write_text(inert)
    rc, outi = run(p)
    ok("inert-declared arm exits 0", rc == 0, f"rc={rc}")
    fri = parse(outi)
    ok("inert titration keeps V and w exactly zero",
       all(f["titr"][0] == 0.0 and f["titr"][1] == 0.0 for f in fri))
    ok("inert hydraulics are byte-identical to the passive twin",
       "\n".join(l for l in outi.splitlines() if "titration" not in l)
       == "\n".join(l for l in outp.splitlines() if "titration" not in l))

    # ---- 3. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("negativeRate", "titrantRate -0.02;", "titrantRate 0.02;")
    variant("invertedKnees", "completionVolume 0.1;", "completionVolume 0.6;")
    variant("equalKnees", "completionVolume 0.2;", "completionVolume 0.6;")
    variant("fractionOverOne", "depositFraction 1.5;", "depositFraction 0.05;")
    variant("negativeFraction", "depositFraction -0.1;",
            "depositFraction 0.05;")
    variant("unknownKey", "    packingX 1;\n", "    titrantRate 0.02;\n")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "asphalteneTitration { titrantRate 0.02; onsetVolume 0.2;"
                   " completionVolume 0.6; depositFraction 0.05; }\n")
    rc, out = run(net)
    ok("refuses asphalteneTitrationOnNetworkRow",
       rc != 0 and "serial-row feature" in out,
       out.splitlines()[-1] if out else "no output")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
