#!/usr/bin/env python3
"""5.278 verification: sand PRODUCTION RATE (the 1D productivity face).

usage: check_two_fluid_sand_production.py <exe> <case.dict> <tmpdir>

The declared sandProduction{} releases sand from the reservoir into the
line through the closed-form drawdown law, priced on each section's own
hydraulic pressure (the cell-centre average of the node profile, the 5.275
scaleDeposit precedent):

    drawdown_i = max(0, p_res - p_i - dp_crit)
    m''_i      = Js * drawdown_i          [kg/(s m), per unit arc]
    rate       = sum_i m''_i * dx_i       [kg/s, ascending]
    cum_n      = cum_{n-1} + rate_n * dt  [kg, explicit Euler]

The checker re-derives every frame exactly from the reported p column (17
digits, so the 12-digit node rounding sets no floor) and the case text,
ties rate/maxSeg/cum at 1e-12, witnesses the profile (the drawdown grows
downstream with the friction drop), the cumulative mass monotonic, and the
UNDECLARED twin byte-identical (pure readout: the block moves no field).
Coexistence with sand{} is a witness; loud refusals close the deck.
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
            cur = {"t": float(m.group(1)), "cells": {}, "nodes": {}}
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] node (\d+) p (\S+)", line)
        if m:
            cur["nodes"][int(m.group(1))] = float(m.group(2))
            continue
        m = re.match(r"\[chflow\] sandprod t (\S+) rate (\S+) maxSeg (\d+)"
                     r" cum (\S+) p (.*)", line)
        if m:
            cur["sp"] = {"t": float(m.group(1)),
                         "rate": float(m.group(2)),
                         "maxSeg": int(m.group(3)),
                         "cum": float(m.group(4)),
                         "p": [float(v) for v in m.group(5).split()]}
    if cur is not None:
        frames.append(cur)
    return frames


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def strip(text):
    return "\n".join(
        l for l in text.splitlines()
        if l.strip() and "twoFluid sandProduction:" not in l
        and not l.startswith("[chflow] sandprod "))


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    pipe = re.search(r"pipe\s*\{(.*?)\}", src, re.S).group(1)
    length = scal(pipe, "length")
    sections = int(scal(pipe, "sections"))
    dx = length / sections
    sp = re.search(r"sandProduction\s*\{(.*?)\n\}", src, re.S).group(1)
    pRes = scal(sp, "reservoirPressure")
    dpCrit = scal(sp, "drawdownCritical")
    Js = scal(sp, "productivity")
    tm = re.search(r"time\s*\{(.*?)\}", src, re.S).group(1)
    dt = scal(tm, "dt")
    ok("case reports every step (reportEvery 1, so cum re-derives per frame)",
       int(scal(tm, "reportEvery")) == 1)

    def derive(p):
        """m''_i per cell from the section pressure, the closed form."""
        m = []
        for pi in p:
            drawdown = max(0.0, (pRes - pi) - dpCrit)
            m.append(Js * drawdown)
        return m

    # ---- 1. the production arm ---------------------------------------------
    rc, out = run(CASE)
    ok("production arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("every frame carries a sandprod line with one p per cell",
       len(fr) > 2 and all("sp" in f and len(f["sp"]["p"]) == sections
                           for f in fr))
    ok("the announce line names the declared drawdown law",
       "twoFluid sandProduction: reservoirPressure 6000000 drawdownCritical"
       " 200000 productivity 1e-08" in out)

    # the reported section pressure is the cell-centre average of the node
    # profile (the 5.275 precedent); the node column's 12-digit rounding
    # sets the floor of THIS cross-check only, the law ties use the exact
    # 17-digit p column
    worstP = 0.0
    for f in fr:
        for i, pi in enumerate(f["sp"]["p"]):
            want = 0.5 * (f["nodes"][i] + f["nodes"][i + 1])
            worstP = max(worstP, relerr(pi, want))
    ok("p_i == 0.5 (node_i + node_i+1) (worst %.3g)" % worstP, worstP < 1e-9)

    # rate: the exact closed-form sum re-derived from the reported p
    worstR = 0.0
    for f in fr:
        m = derive(f["sp"]["p"])
        rate = 0.0
        for mi in m:
            rate += mi * dx
        worstR = max(worstR, relerr(f["sp"]["rate"], rate))
    ok("rate == sum Js max(0, p_res - p_i - dp_crit) dx (worst %.3g)"
       % worstR, worstR < 1e-12)

    # maxSeg: argmax of m'', ties to the lowest index (strict-greater scan)
    segOk = True
    for f in fr:
        m = derive(f["sp"]["p"])
        best, want = -1.0, 0
        for i, mi in enumerate(m):
            if mi > best:
                best, want = mi, i
        if f["sp"]["maxSeg"] != want:
            segOk = False
    ok("maxSeg is the section of largest m'' (ties: lowest index)", segOk)

    # cum: explicit Euler on the frame's own rate, re-derived frame by frame
    worstC = 0.0
    cum = 0.0
    ok("frame 0 reports cum exactly 0 (the seed records, it never charges)",
       fr[0]["sp"]["cum"] == 0.0)
    for n in range(1, len(fr)):
        m = derive(fr[n]["sp"]["p"])
        rate = 0.0
        for mi in m:
            rate += mi * dx
        cum += rate * dt
        worstC = max(worstC, relerr(fr[n]["sp"]["cum"], cum))
    ok("cum obeys cum += rate dt per frame (worst %.3g)" % worstC,
       worstC < 1e-12)

    # monotone accumulation and the profile shape (drawdown grows with the
    # friction drop downstream)
    ok("cum is monotonically non-decreasing",
       all(fr[n]["sp"]["cum"] <= fr[n + 1]["sp"]["cum"]
           for n in range(len(fr) - 1)))
    ok("the line really produced (final cum %.6g kg)" % fr[-1]["sp"]["cum"],
       fr[-1]["sp"]["cum"] > 0.0)
    prof = True
    for f in fr:
        m = derive(f["sp"]["p"])
        if any(m[i + 1] < m[i] - 1e-12 for i in range(len(m) - 1)):
            prof = False
    ok("the release profile is monotonic downstream (maxSeg is the last"
       " cell)", prof and fr[-1]["sp"]["maxSeg"] == sections - 1)
    ok("the drawdown stays positive everywhere (rate > 0 every frame)",
       all(f["sp"]["rate"] > 0.0 for f in fr))

    # ---- 2. the passive twin is byte-identical ------------------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared sandProduction prints no announce and no sandprod line",
       "twoFluid sandProduction:" not in outp and "sandprod" not in outp)
    ok("the declared arm minus the gated lines is byte-identical to the"
       " passive twin (pure readout)", strip(out) == strip(outp))

    # ---- 3. coexistence with sand{} ------------------------------------------
    both = base.replace(
        "sandProduction\n{",
        "sand { terminalVelocity 0.5; criticalVelocity 0.5; erodeRate"
        " 1.0e-4; initial 0.0; }\nsandProduction\n{")
    q = TMP / "case_coexist_sand.dict"
    q.write_text(both)
    rc, outc = run(q)
    ok("sandProduction coexists with sand{} (both faces print)",
       rc == 0 and "sandprod" in outc and "twoFluid sand: vt" in outc,
       outc.splitlines()[-1] if outc else "no output")

    # ---- 4. loud refusals -----------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("zeroReservoir", "reservoirPressure 0.0;",
            "reservoirPressure 6.0e6;")
    variant("negativeDrawdown", "drawdownCritical -1.0;",
            "drawdownCritical 0.2e6;")
    variant("zeroProductivity", "productivity 0.0;", "productivity 1.0e-8;")
    variant("unknownKey", "    packingX 1;\n", "    productivity 1.0e-8;\n")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "sandProduction { reservoirPressure 6.0e6;"
                   " productivity 1.0e-8; }\n")
    rc, out = run(net)
    ok("refuses sandProductionOnNetworkRow",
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
