#!/usr/bin/env python3
"""5.451 (J3): the flash -> holdup / interphase mass transfer closure.

massTransfer{ relaxation tau; } (opt-in, needs composition{} + gasR, serial
row only) closes the loop the live flash never reached: every step each cell
PR-flashes its own (T, p, z) state, the equilibrium VAPOUR MASS FRACTION
prices mG_eq = wV * (gasMass + rhoL alpha dx), and the gas inventory relaxes
with an implicit Euler point update Gamma = (mG_eq - mG)/tau while the
transferred mass moves the holdup by its liquid volume. The new mG re-prices
the EOS pressure, which is the next flash's input.

Anchors:
  A. closed-form condensation: a sealed resting line with a heavy feed
     (bubble pressure far below the collapsing cell pressure) keeps wV = 0,
     so the transfer is the linear ODE dmG/dt = -mG/tau with the exact
     discrete solution mG_k = mG_0 (1 + dt/tau)^-k, alpha_k = alpha_0 +
     (mG_0 - mG_k)/(rhoL dx), p_k from the EOS - the run must match it at
     EVERY dt (dt = 0.5, tau = 3 here), cell-invariant mass to 1e-9, beta
     reported 0 throughout.
  B. bubble-point crossing and the closed-loop fixed point: a 5 % methane
     feed seeded at 500 Pa evaporates (the inventory grows by orders of
     magnitude), the EOS pressure rings back against the flash, and the
     coupled map lands on its fixed point: total mass invariant every step,
     the last step's inventory change negligible, a settled two-phase beta.
  C. undeclared twin: without the block the same sealed line never
     transfers - frames byte-identical (the parsing alone changes nothing).
  R. loud refusals: relaxation <= 0, unknown key, no composition feed, no
     gas EOS.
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
    print("ok:  ", name) if cond else failures.append(name)
    if not cond:
        print("FAIL:", name, "|", detail)


def run(text_or_path):
    p = TMP / "run.dict"
    src = (text_or_path.read_text() if isinstance(text_or_path, Path)
           else text_or_path)
    p.write_text(src)
    out = subprocess.run([EXE, str(p)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(m.group(1)), "cells": {}}
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] cell (\d+) (.*)", line)
        if m:
            tok = m.group(2).split()
            d = {}
            j = 0
            while j + 1 < len(tok):
                try:
                    d[tok[j]] = float(tok[j + 1])
                except ValueError:
                    pass
                j += 2
            cur["cells"][int(m.group(1))] = d
    if cur is not None:
        frames.append(cur)
    return frames


GASRT = 500.0 * 300.0   # gasR * T0
DX = 0.5
RHOL = 800.0


def gm(d):
    return d["p"] * (1.0 - d["alpha"]) * DX / GASRT


def main():
    TMP.mkdir(parents=True, exist_ok=True)

    # ---- A. closed-form condensation ---------------------------------------
    rc, out = run(CASE)
    ok("condense: runs", rc == 0, out.splitlines()[-1] if rc else "")
    fr = parse(out)
    tau, dt = 3.0, 0.5
    k = dt / tau
    d0 = fr[0]["cells"][0]
    mG0, a0 = gm(d0), d0["alpha"]
    mTotal = mG0 + RHOL * a0 * DX
    worstM = worstA = worstP = worstInv = 0.0
    allBeta0 = True
    uniform = True
    for kk, f in enumerate(fr):
        exp = mG0 / (1.0 + k) ** kk
        expA = a0 + (mG0 - exp) / (RHOL * DX)
        expP = exp * GASRT / ((1.0 - expA) * DX)
        for i, d in f["cells"].items():
            worstM = max(worstM, abs(gm(d) - exp) / exp)
            worstA = max(worstA, abs(d["alpha"] - expA))
            worstP = max(worstP, abs(d["p"] - expP) / expP)
            worstInv = max(worstInv,
                           abs(gm(d) + RHOL * d["alpha"] * DX - mTotal)
                           / mTotal)
            if d.get("comp", 0.0) != 0.0:
                allBeta0 = False
        if len({tuple(sorted(d.items())) for d in f["cells"].values()}) != 1:
            uniform = False
    ok("condense: mG follows the exact discrete geometric decay",
       worstM <= 1e-9, f"worst rel {worstM:.3e}")
    ok("condense: alpha follows the exact liquid-volume transfer",
       worstA <= 1e-12, f"worst abs {worstA:.3e}")
    ok("condense: the EOS pressure follows the closed form",
       worstP <= 1e-9, f"worst rel {worstP:.3e}")
    ok("condense: the cell total mass is invariant", worstInv <= 1e-9,
       f"worst rel {worstInv:.3e}")
    ok("condense: the heavy feed stays all-liquid (beta 0)", allBeta0)
    ok("condense: every cell shares the trajectory", uniform)

    # ---- B. bubble-point crossing and the fixed point ----------------------
    rc, out = run(CASE_DIR / "caseBubble.dict")
    ok("bubble: runs", rc == 0, out.splitlines()[-1] if rc else "")
    fr = parse(out)
    d0 = fr[0]["cells"][0]
    mTotal = gm(d0) + RHOL * d0["alpha"] * DX
    worstInv = 0.0
    grew = True
    for f in fr:
        for d in f["cells"].values():
            worstInv = max(worstInv,
                           abs(gm(d) + RHOL * d["alpha"] * DX - mTotal)
                           / mTotal)
    ok("bubble: the cell total mass is invariant on every frame",
       worstInv <= 1e-9, f"worst rel {worstInv:.3e}")
    mEnd = gm(fr[-1]["cells"][0])
    ok("bubble: the crossing grew the inventory by 100x",
       mEnd >= 100.0 * gm(fr[0]["cells"][0]), f"end {mEnd:.3e}")
    dL, dP = fr[-1]["cells"][0], fr[-2]["cells"][0]
    ok("bubble: the coupled map settled (last step's transfer negligible)",
       abs(gm(dL) - gm(dP)) <= 1e-3 * mEnd,
       f"d {abs(gm(dL)-gm(dP)):.3e} vs m {mEnd:.3e}")
    ok("bubble: the settled state is two-phase (0 < beta < 1)",
       0.0 < dL["comp"] < 1.0, f"beta {dL['comp']}")

    # ---- C. undeclared twin --------------------------------------------------
    twin = CASE.read_text().replace("massTransfer { relaxation 3.0; }\n", "")
    rc, out = run(twin)
    ok("twin: the undeclared line runs", rc == 0,
       out.splitlines()[-1] if rc else "")
    fr = parse(out)
    rows = [tuple(sorted(f["cells"].items())) for f in fr]
    ok("twin: without the block nothing transfers (byte-identical frames)",
       all(r == rows[0] for r in rows))

    # ---- R. loud refusals ---------------------------------------------------
    base = CASE.read_text()
    for tag, deck in (
        ("relaxation 0", base.replace("relaxation 3.0", "relaxation 0")),
        ("relaxation -2", base.replace("relaxation 3.0", "relaxation -2")),
        ("unknown key",
         base.replace("relaxation 3.0;", "relaxation 3.0; ramp 1;")),
        ("no composition",
         base.replace("composition { nPentane 0.5; nHexane 0.5; }\n", "")),
        ("no gasR",
         base.replace("gasR 500;", "").replace("boundaries { inlet { type"
                                               " sealed; } outlet { type"
                                               " sealed; } }",
                                               "boundaries { inlet { type"
                                               " fixedPressure; p 5e6; }"
                                               " outlet { type fixedPressure;"
                                               " p 5e6; } }")),
    ):
        rc, out = run(deck)
        ok(f"refusal: massTransfer {tag} is loud",
           rc != 0 and "massTransfer" in out,
           out.splitlines()[-1] if rc else "it ran")

    print(f"checks: {checks - len(failures)}/{checks}")
    if failures:
        print("failed:", ", ".join(failures))
        sys.exit(1)


main()
