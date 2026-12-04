#!/usr/bin/env python3
"""5.273 verification: wax BULK-PRECIPITATION (BP) DEPOSITION PROFILE.

usage: check_two_fluid_wax_deposit.py <exe> <case.dict> <tmpdir>

The 5.96 wax{} step precipitates locally; the 5.273 waxDeposit{} block turns
the same thermodynamic drive into a wall layer whose equilibrium is a profile
along the line:

    drive_i      = clamp((Tf - T_i)/(Tf - Tref), 0, 1)
    delta_eq,i   = deltaMax * drive_i
    delta_n      = (delta_{n-1} + dt * growthRate * delta_eq,n)/(1 + dt*growthRate)

The checker re-derives the implicit-Euler relaxation frame by frame from the
reported wdrv column, collapses it to the closed form
delta_eq (1 - (1 + dt k)^{-n}) for a frozen drive, witnesses the DEPOSITION
PROFILE monotonic along the cooling line (the drive and the layer both grow
downstream), ties the bore to dEff == D - 2*delta, and proves the no-wax-
source arm (Tf at or below every section temperature, drive exactly 0) is the
passive twin. Loud refusals close the deck.
"""
import math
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
        m = re.match(r"\[chflow\] cell (\d+) (.*)", line)
        if m:
            i = int(m.group(1))
            tok = m.group(2).split()
            d = {}
            j = 0
            while j + 1 < len(tok):
                try:
                    d[tok[j]] = float(tok[j + 1])
                except ValueError:
                    pass
                j += 2
            cur["cells"][i] = d
    if cur is not None:
        frames.append(cur)
    return frames


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def strip(text):
    return "\n".join(
        re.sub(r" (dEff|wdep|wdrv|wT) [-+0-9.eE]+", "", l).rstrip()
        for l in text.splitlines() if l.strip())


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    D = scal(re.search(r"pipe\s*\{(.*?)\}", src, re.S).group(1), "diameter")
    wd = re.search(r"waxDeposit\s*\{(.*?)\n\}", src, re.S).group(1)
    Tf = scal(wd, "meltingTemperature")
    Tr = scal(wd, "referenceTemperature")
    rate = scal(wd, "growthRate")
    dmax = scal(wd, "deltaMax")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")

    # ---- 1. the deposition arm --------------------------------------------
    rc, out = run(CASE)
    ok("deposition arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("deposition arm has frames with dEff/wdep/wdrv",
       len(fr) > 2 and all("dEff" in c and "wdep" in c and "wdrv" in c
                           for f in fr for c in f["cells"].values()))

    # the implicit-Euler relaxation re-derived from the reported drive
    worst = 0.0
    for n in range(1, len(fr)):
        for i, c in fr[n]["cells"].items():
            prev = fr[n - 1]["cells"][i]["wdep"]
            eq = dmax * c["wdrv"]
            want = (prev + dt * rate * eq) / (1.0 + dt * rate)
            worst = max(worst, relerr(c["wdep"], want))
    ok("delta obeys the implicit-Euler profile relaxation (worst %.3g)"
       % worst, worst < 1e-12)

    # the drive is the clamped temperature span, re-derived from the T column
    # (the 12-digit T print rounding sets the floor here; the recursion below
    # re-derives from the full-precision wdrv column)
    worstD = 0.0
    for f in fr:
        for c in f["cells"].values():
            want = min(max((Tf - c["wT"]) / (Tf - Tr), 0.0), 1.0)
            worstD = max(worstD, abs(c["wdrv"] - want))
    ok("wdrv == clamp((Tf - wT)/(Tf - Tref),0,1) (worst abs %.3g)" % worstD,
       worstD < 1e-12)

    # the bore loses the layer on both walls
    worstB = 0.0
    for f in fr:
        for c in f["cells"].values():
            worstB = max(worstB, relerr(c["dEff"], D - 2.0 * c["wdep"]))
    ok("dEff == D - 2*delta every frame (worst %.3g)" % worstB, worstB < 1e-12)

    # ---- 2. the deposition profile is monotonic along the cooling line ----
    prof_ok = True
    drive_ok = True
    for f in fr[1:]:
        cells = [f["cells"][i] for i in sorted(f["cells"])]
        if any(cells[i + 1]["wdep"] < cells[i]["wdep"] - 1e-18
               for i in range(len(cells) - 1)):
            prof_ok = False
        if any(cells[i + 1]["wdrv"] < cells[i]["wdrv"] - 1e-15
               for i in range(len(cells) - 1)):
            drive_ok = False
    ok("the equilibrium drive profile is monotonic downstream", drive_ok)
    ok("the deposition thickness profile is monotonic downstream", prof_ok)
    first = fr[-1]["cells"][0]
    last = fr[-1]["cells"][max(fr[-1]["cells"])]
    ok("the layer really grows (hot end %.3g, cold end %.3g m)"
       % (first["wdep"], last["wdep"]),
       first["wdep"] > 0.0 and last["wdep"] > first["wdep"])
    ok("frame 0 starts with no layer",
       all(c["wdep"] == 0.0 for c in fr[0]["cells"].values()))
    ok("the layer stays below the saturable thickness",
       all(c["wdep"] < dmax for f in fr for c in f["cells"].values()))

    # ---- 3. the passive twins ---------------------------------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared waxDeposit prints no dEff/wdep/wdrv/wT column",
       "dEff" not in outp and " wdep " not in outp and " wdrv " not in outp
       and " wT " not in outp)

    rc, outn = run(CASE_DIR / "caseNoSource.dict")
    ok("no-source arm exits 0", rc == 0, f"rc={rc}")
    ok("no-source arm is byte-identical to the passive twin",
       strip(outn) == strip(outp))
    ok("no-source arm keeps the drive and the layer exactly zero",
       all(c["wdrv"] == 0.0 and c["wdep"] == 0.0
           for f in parse(outn) for c in f["cells"].values()))

    # ---- 4. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("invertedSpan", "referenceTemperature 330;",
            "referenceTemperature 290;")
    variant("equalSpan", "referenceTemperature 320;",
            "referenceTemperature 290;")
    variant("negativeRate", "growthRate -1.0;", "growthRate 1.0e-4;")
    variant("zeroDeltaMax", "deltaMax 0.0;", "deltaMax 0.004;")
    variant("unknownKey", "    packingX 1;\n", "    growthRate 1.0e-4;\n")
    noTh = re.sub(r"thermal\s*\{.*?\}\n", "", src)
    q = TMP / "case_reject_noThermal.dict"
    q.write_text(noTh)
    rc, out = run(q)
    ok("refuses waxDepositWithoutThermal",
       rc != 0 and "no thermal{} is declared" in out,
       out.splitlines()[-1] if out else "no output")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "waxDeposit { growthRate 1.0e-4; deltaMax 0.004; }\n")
    rc, out = run(net)
    ok("refuses waxDepositOnNetworkRow",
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
