#!/usr/bin/env python3
"""5.276 verification: sand TRANSPORT CRITERION.

usage: check_two_fluid_sand_criterion.py <exe> <case.dict> <tmpdir>

The 5.158/G10 sand{} takes the deposition/erosion switch velocity as
DECLARED; the 5.276 sandTransport{} block computes it from the grain force
balance, the closed-form incipient-suspension velocity

    v_crit,i = sqrt(4 g d_p (rho_s - rho_m,i) / (3 C_D rho_m,i))

priced at the section's own mixture density rho_m = alpha rhoL + (1-alpha)
rhoG (re-derived from the reported alpha column). Below the threshold the
suspended fraction settles by the implicit-Euler decay

    S_n = S_0 (1 + dt settlingRate)^{-n}

and the bed takes exactly what the suspension loses (S + B conserved per
cell). The checker ties vcrit to the closed form at 1e-12, the suspension
decay to the closed form at 1e-12, conservation to machine precision, and
witnesses the TRANSPORTED arm (flow above the threshold, exchange silent) as
the passive twin. Loud refusals close the deck.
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

G = 9.80665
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
        re.sub(r" (vcrit|susp|sandbed) [-+0-9.eE]+", "", l).rstrip()
        for l in text.splitlines() if l.strip())


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    fl = re.search(r"fluid\s*\{(.*?)\}", src, re.S).group(1)
    rhoL = scal(fl, "rhoL")
    rhoG = scal(fl, "rhoG")
    st = re.search(r"sandTransport\s*\{(.*?)\n\}", src, re.S).group(1)
    d = scal(st, "grainDiameter")
    rhoS = scal(st, "particleDensity")
    Cd = scal(st, "dragCoefficient")
    k = scal(st, "settlingRate")
    S0 = scal(st, "suspendedFraction")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")

    # ---- 1. the settling arm ----------------------------------------------
    rc, out = run(CASE)
    ok("settling arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("settling arm has frames with vcrit/susp/sandbed",
       len(fr) > 2 and all("vcrit" in c and "susp" in c and "sandbed" in c
                           for f in fr for c in f["cells"].values()))

    # the closed-form critical velocity from the reported alpha
    worstV = 0.0
    for f in fr:
        for c in f["cells"].values():
            rhoM = c["alpha"] * rhoL + (1.0 - c["alpha"]) * rhoG
            want = math.sqrt(4.0 * G * d * (rhoS - rhoM) / (3.0 * Cd * rhoM))
            worstV = max(worstV, relerr(c["vcrit"], want))
    ok("vcrit == sqrt(4 g d (rho_s - rho_m)/(3 C_D rho_m)) (worst %.3g)"
       % worstV, worstV < 1e-12)

    # the closed-form settling decay below the threshold
    worstS = 0.0
    for n, f in enumerate(fr):
        want = S0 / (1.0 + dt * k) ** n
        for c in f["cells"].values():
            worstS = max(worstS, relerr(c["susp"], want))
    ok("S == S0 (1 + dt k)^{-n} closed form (worst %.3g)" % worstS,
       worstS < 1e-12)

    # conservation: S + B is exactly the initial suspended fraction
    worstC = 0.0
    for f in fr:
        for c in f["cells"].values():
            worstC = max(worstC, abs(c["susp"] + c["sandbed"] - S0))
    ok("S + B conserved per cell (worst abs %.3g)" % worstC, worstC < 1e-15)

    # the bed grows monotonically and the suspension decays
    ok("the bed grows monotonically",
       all(fr[n]["cells"][0]["sandbed"]
           <= fr[n + 1]["cells"][0]["sandbed"] + 1e-18
           for n in range(len(fr) - 1)))
    ok("the suspension decays monotonically",
       all(fr[n]["cells"][0]["susp"] >= fr[n + 1]["cells"][0]["susp"] - 1e-18
           for n in range(len(fr) - 1)))
    ok("the bed really accumulated (final %.3g)"
       % fr[-1]["cells"][0]["sandbed"], fr[-1]["cells"][0]["sandbed"] > 0.0)
    ok("the sealed line sits below the threshold (vM %.3g < vcrit %.3g)"
       % (fr[1]["vm"], fr[1]["cells"][0]["vcrit"]),
       abs(fr[1]["vm"]) < fr[1]["cells"][0]["vcrit"])

    # ---- 2. the transported arm is the passive twin ------------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared sandTransport prints no vcrit/susp/sandbed column",
       "vcrit" not in outp and " susp " not in outp
       and " sandbed " not in outp)

    rc, outt = run(CASE_DIR / "caseTransported.dict")
    ok("transported arm exits 0", rc == 0, f"rc={rc}")
    frt = parse(outt)
    ok("above the threshold the exchange is silent (S stays %.3g, B stays 0)",
       all(c["susp"] == S0 and c["sandbed"] == 0.0
           for f in frt for c in f["cells"].values()))
    ok("the transported line flows above the threshold",
       all(abs(f["vm"]) >= min(c["vcrit"] for c in f["cells"].values())
           for f in frt[1:]))

    # ---- 3. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("zeroDiameter", "grainDiameter 0.0;", "grainDiameter 2.0e-4;")
    variant("zeroDrag", "dragCoefficient 0.0;", "dragCoefficient 0.44;")
    variant("negativeRate", "settlingRate -1.0;", "settlingRate 1.0e-3;")
    variant("fractionOne", "suspendedFraction 1.0;",
            "suspendedFraction 0.02;")
    variant("unknownKey", "    packingX 1;\n", "    grainDiameter 2.0e-4;\n")
    both = base.replace("sandTransport\n{",
                        "sand { terminalVelocity 0.5; criticalVelocity 0.5;"
                        " erodeRate 1.0e-4; initial 0.0; }\nsandTransport\n{")
    q = TMP / "case_reject_bothSand.dict"
    q.write_text(both)
    rc, out = run(q)
    ok("refuses sandTransportWithSand",
       rc != 0 and "declare one" in out,
       out.splitlines()[-1] if out else "no output")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "sandTransport { grainDiameter 2.0e-4; particleDensity"
                   " 2650; dragCoefficient 0.44; }\n")
    rc, out = run(net)
    ok("refuses sandTransportOnNetworkRow",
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
