#!/usr/bin/env python3
"""5.275 verification: scale DEPOSITION PROFILE.

usage: check_two_fluid_scale_deposit.py <exe> <case.dict> <tmpdir>

The 5.99 scale{} step relaxes a uniform saturation ratio; the 5.275
scaleDeposit{} block makes it a PROFILE: the solubility product rides the
section's own hydraulic pressure through the declared Oddo-Tomson-type
exponential

    Ksp_i = Ksp * exp(pressureCoefficient * (p_i - referencePressure))
    Omega_i = (calciumActivity * carbonateActivity) / Ksp_i
    delta_eq,i = deltaMax * clamp(Omega_i - 1, 0, 1)
    delta_n = (delta_{n-1} + dt * growthRate * delta_eq,n)/(1 + dt*growthRate)

The checker re-derives the implicit-Euler relaxation frame by frame from the
reported somg column (the ratio the step used), ties the bore to
dEff == D - 2*delta, and witnesses the EQUILIBRIUM arm - IAP == Ksp with a
flat coefficient, every Omega exactly 1, zero net deposition - as byte-
identical to the passive twin. Loud refusals close the deck.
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
            continue
        m = re.match(r"\[chflow\] node (\d+) p (\S+)", line)
        if m:
            cur.setdefault("nodes", {})[int(m.group(1))] = float(m.group(2))
    if cur is not None:
        frames.append(cur)
    return frames


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def strip(text):
    return "\n".join(
        re.sub(r" (dEff|sdep|somg|sp) [-+0-9.eE]+", "", l).rstrip()
        for l in text.splitlines() if l.strip())


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    D = scal(re.search(r"pipe\s*\{(.*?)\}", src, re.S).group(1), "diameter")
    sd = re.search(r"scaleDeposit\s*\{(.*?)\n\}", src, re.S).group(1)
    rate = scal(sd, "growthRate")
    dmax = scal(sd, "deltaMax")
    kappa = scal(sd, "pressureCoefficient")
    pRef = scal(sd, "referencePressure")
    sc = re.search(r"scale\s*\{(.*?)\n\}", src, re.S).group(1)
    aCa = scal(sc, "calciumActivity")
    aCO3 = scal(sc, "carbonateActivity")
    ksp = scal(sc, "solubilityProduct")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")
    iap = aCa * aCO3

    # ---- 1. the deposition arm --------------------------------------------
    rc, out = run(CASE)
    ok("deposition arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("deposition arm has frames with dEff/sdep/somg/sp",
       len(fr) > 2 and all("dEff" in c and "sdep" in c and "somg" in c
                           and "sp" in c
                           for f in fr for c in f["cells"].values()))

    # the implicit-Euler relaxation re-derived from the reported ratio
    worst = 0.0
    for n in range(1, len(fr)):
        for i, c in fr[n]["cells"].items():
            prev = fr[n - 1]["cells"][i]["sdep"]
            eq = dmax * min(max(c["somg"] - 1.0, 0.0), 1.0)
            want = (prev + dt * rate * eq) / (1.0 + dt * rate)
            worst = max(worst, relerr(c["sdep"], want))
    ok("delta obeys the implicit-Euler profile relaxation (worst %.3g)"
       % worst, worst < 1e-12)

    # the ratio is IAP / Ksp exp(kappa (p - pRef)) on the section's
    # hydraulic pressure (the cell-centre average of the two adjacent node
    # pressures, the 5.99 asphaltene precedent); the node p column's 12-digit
    # rounding sets the floor here
    import math
    worstO = 0.0
    for f in fr:
        for c in f["cells"].values():
            want = iap / (ksp * math.exp(kappa * (c["sp"] - pRef)))
            worstO = max(worstO, relerr(c["somg"], want))
    ok("somg == IAP/(Ksp exp(kappa (sp - pRef))) (worst %.3g)" % worstO,
       worstO < 1e-12)

    # the bore loses the layer on both walls
    worstB = 0.0
    for f in fr:
        for c in f["cells"].values():
            worstB = max(worstB, relerr(c["dEff"], D - 2.0 * c["sdep"]))
    ok("dEff == D - 2*delta every frame (worst %.3g)" % worstB, worstB < 1e-12)

    # the profile: Omega rises downstream with the friction drop
    prof = True
    for f in fr[1:]:
        cells = [f["cells"][i] for i in sorted(f["cells"])]
        if any(cells[i + 1]["somg"] < cells[i]["somg"] - 1e-15
               for i in range(len(cells) - 1)):
            prof = False
    ok("the saturation-ratio profile is monotonic downstream", prof)
    final = max(c["sdep"] for c in fr[-1]["cells"].values())
    ok("the layer grows (final max %.3g m) and stays below deltaMax" % final,
       final > 0.0
       and all(c["sdep"] < dmax for f in fr for c in f["cells"].values()))
    ok("frame 0 starts with no layer",
       all(c["sdep"] == 0.0 for c in fr[0]["cells"].values()))

    # ---- 2. the equilibrium and passive twins -----------------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared scaleDeposit prints no dEff/sdep/somg/sp column",
       "dEff" not in outp and " sdep " not in outp and " somg " not in outp
       and " sp " not in outp)

    rc, oute = run(CASE_DIR / "caseEquilibrium.dict")
    ok("equilibrium arm exits 0", rc == 0, f"rc={rc}")
    ok("equilibrium arm is byte-identical to the passive twin",
       strip(oute) == strip(outp))
    ok("equilibrium arm keeps Omega == 1 and the layer exactly 0",
       all(c["somg"] == 1.0 and c["sdep"] == 0.0
           for f in parse(oute) for c in f["cells"].values()))

    # ---- 3. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("negativeRate", "growthRate -1.0;", "growthRate 1.0e-4;")
    variant("zeroDeltaMax", "deltaMax 0.0;", "deltaMax 0.003;")
    variant("coefficientNoAnchor", "referencePressure 0.0;",
            "referencePressure 5.25e6;")
    variant("unknownKey", "    packingX 1;\n", "    growthRate 1.0e-4;\n")
    noScale = re.sub(r"\nscale\n\{(.*?)\n\}\n", "\n", base, flags=re.S)
    q = TMP / "case_reject_noScale.dict"
    q.write_text(noScale)
    rc, out = run(q)
    ok("refuses scaleDepositWithoutScale",
       rc != 0 and "no scale{} is declared" in out,
       out.splitlines()[-1] if out else "no output")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "scaleDeposit { growthRate 1.0e-4; deltaMax 0.003; }\n")
    rc, out = run(net)
    ok("refuses scaleDepositOnNetworkRow",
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
