#!/usr/bin/env python3
"""5.272 verification: hydrate KINETICS DEPOSITION (subcooling-driven layer).

usage: check_two_fluid_hydrate_deposit.py <exe> <case.dict> <tmpdir>

The 5.227 blockage layer is driven by the transported hydrate fraction; the
5.272 hydrateDeposit{} layer is driven by the DEPOSITION KINETICS on the
subcooling the equilibrium line shows, with the saturating law

    d delta/dt = growthRate * max(T_eq(p) - T, 0) * (1 - delta/deltaMax)

advanced by its exact exponential solution

    delta_n = deltaMax - (deltaMax - delta_{n-1}) * exp(-k_n dt / deltaMax),
    k_n = growthRate * max(curveB/(ln p_n - curveA) - T_n, 0).

The checker re-derives that recursion frame by frame from the reported p/T
columns (independent Clausius-Clapeyron line), collapses it to the analytical
growth curve delta(t) = deltaMax (1 - exp(-k t/deltaMax)) for the constant
drive of this isothermal deck, ties the bore to dEff == D - 2*delta, and
witnesses the passive twin (block undeclared) and the inert declaration
(growthRate 0) as byte-identical. Loud refusals close the deck.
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


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    D = scal(re.search(r"pipe\s*\{(.*?)\}", src, re.S).group(1), "diameter")
    hd = re.search(r"hydrateDeposit\s*\{(.*?)\n\}", src, re.S).group(1)
    rate = scal(hd, "growthRate")
    dmax = scal(hd, "deltaMax")
    hyd = re.search(r"hydrate\s*\{(.*?)\n\}", src, re.S).group(1)
    cA = scal(hyd, "curveA")
    cB = scal(hyd, "curveB")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")

    # ---- 1. the deposition arm --------------------------------------------
    rc, out = run(CASE)
    ok("deposition arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("deposition arm has frames with dEff and hdep",
       len(fr) > 2 and all("dEff" in c and "hdep" in c
                           for f in fr for c in f["cells"].values()))

    # the exact exponential recursion, re-derived from the reported subcooling
    worst = 0.0
    for n in range(1, len(fr)):
        for i, c in fr[n]["cells"].items():
            prev = fr[n - 1]["cells"][i]["hdep"]
            k = rate * max(c["kdtsub"], 0.0)
            want = dmax - (dmax - prev) * math.exp(-k * dt / dmax) \
                if k > 0 else prev
            worst = max(worst, relerr(c["hdep"], want))
    ok("delta obeys the exact exponential kinetics (worst %.3g)" % worst,
       worst < 1e-12)
    # the reported subcooling is the declared Clausius-Clapeyron line on the
    # section's own EOS pressure and temperature (independent re-derivation)
    worstS = 0.0
    for f in fr:
        for c in f["cells"].values():
            want = cB / (math.log(c["p"]) - cA) - c["T"]
            worstS = max(worstS, abs(c["kdtsub"] - want))
    ok("kdtsub == curveB/(ln p - curveA) - T (worst abs %.3g K)" % worstS,
       worstS < 1e-9)

    # the analytical growth curve of the discrete recursion - the product of
    # the per-frame exponentials collapses to a single exp of the summed
    # drives, so the checker can re-derive it independently of the recursion
    # order and tie the kernel's delta to the closed form at 1e-12.
    worstA = 0.0
    for n, f in enumerate(fr):
        # sum the drives over every step the kernel took up to frame n
        # (reportEvery == 1, so every frame is one step)
        total = 0.0
        for m in range(1, n + 1):
            c = fr[m]["cells"][0]
            total += rate * max(c["kdtsub"], 0.0) * dt
        want = dmax * (1.0 - math.exp(-total / dmax))
        for c in f["cells"].values():
            worstA = max(worstA, relerr(c["hdep"], want))
    ok("delta == deltaMax(1 - exp(-sum(k dt)/deltaMax)) closed form"
       " (worst %.3g)" % worstA, worstA < 1e-12)

    # the bore loses the layer on both walls
    worstD = 0.0
    for f in fr:
        for c in f["cells"].values():
            worstD = max(worstD, relerr(c["dEff"], D - 2.0 * c["hdep"]))
    ok("dEff == D - 2*delta every frame (worst %.3g)" % worstD, worstD < 1e-12)

    ok("frame 0 starts with no layer",
       all(c["hdep"] == 0.0 for c in fr[0]["cells"].values()))
    ok("the layer grows monotonically (final %.4g m)"
       % fr[-1]["cells"][0]["hdep"],
       all(fr[n]["cells"][0]["hdep"] <= fr[n + 1]["cells"][0]["hdep"] + 1e-18
           for n in range(len(fr) - 1))
       and fr[-1]["cells"][0]["hdep"] > 0.0)
    ok("the layer stays below the saturation thickness",
       all(c["hdep"] < dmax for f in fr for c in f["cells"].values()))
    ok("the bore shrinks below D once the layer grows",
       all(c["dEff"] < D for f in fr[1:] for c in f["cells"].values()))

    # ---- 2. the passive twin and the inert declaration --------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared hydrateDeposit prints no dEff/hdep/kdtsub column",
       "dEff" not in outp and " hdep " not in outp and " kdtsub " not in outp)

    inert = re.sub(r"hydrateDeposit\s*\{.*?\n\}",
                   "hydrateDeposit { growthRate 0.0; deltaMax 0.01; }",
                   src, flags=re.S)
    p = TMP / "case_inert.dict"
    TMP.mkdir(parents=True, exist_ok=True)
    p.write_text(inert)
    rc, outi = run(p)
    ok("inert-declared arm exits 0", rc == 0, f"rc={rc}")

    def strip(text):
        return "\n".join(re.sub(r" (dEff|hdep|kdtsub) [-+0-9.eE]+", "", l).rstrip()
                         for l in text.splitlines() if l.strip())

    ok("inert hydrateDeposit is byte-identical to the undeclared twin",
       strip(outi) == strip(outp))
    ok("the inert layer stays exactly zero",
       all(c["hdep"] == 0.0 for f in parse(outi)
           for c in f["cells"].values()))

    # ---- 3. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("negativeRate", "growthRate -1.0;", "growthRate 2.0e-7;")
    variant("zeroDeltaMax", "deltaMax 0.0;", "deltaMax 0.01;")
    variant("negativeDeltaMax", "deltaMax -0.01;", "deltaMax 0.01;")
    variant("unknownKey", "    packingX 1;\n", "    growthRate 2.0e-7;\n")
    noHyd = re.sub(r"hydrate\s*\{.*?\n\}\n", "", src, flags=re.S)
    q = TMP / "case_reject_noHydrate.dict"
    q.write_text(noHyd)
    rc, out = run(q)
    ok("refuses hydrateDepositWithoutHydrate",
       rc != 0 and "no hydrate{} is declared" in out,
       out.splitlines()[-1] if out else "no output")
    noGasR = re.sub(r"gasR 470;", "", src)
    q = TMP / "case_reject_noGasR.dict"
    q.write_text(noGasR)
    rc, out = run(q)
    ok("refuses hydrateDepositWithoutGasEOS",
       rc != 0 and "gasR" in out,
       out.splitlines()[-1] if out else "no output")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "hydrateDeposit { growthRate 2.0e-7; deltaMax 0.01; }\n")
    rc, out = run(net)
    ok("refuses hydrateDepositOnNetworkRow",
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
