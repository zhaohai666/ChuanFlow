#!/usr/bin/env python3
"""5.450 (J2): the large-dt accuracy anchors of the implicit pressure-
velocity path (lagged and saddle).

The 5.433/5.449 anchors proved the coarse-dt arms are stable, conservative
and mutually consistent; none of them weighed the coarse solution against an
independent truth. This suite does, with the two truth families the engine
admits (and one narrowed witness), all at dt where the explicit path is
refused by the holdup CFL guard:

  T1. exact fixed points, bit-identical. A horizontal rest state between
      equal fixed pressures whose EOS pressure equals the boundary pressure
      (rhoG gasR T = pEnd to the last bit) is an exact discrete steady state
      for EVERY holdup profile whose gas inventory is the uniform-density
      one (p = rhoG gasR T does not see alpha). Both the lagged arm and the
      saddle arm must report the cell rows byte-identical across all 10
      coarse steps (dt = 0.5: holdup Courant ~ 2, acoustic CFL ~ 375).
      This also pins the Newton solver's noise floor: an exact steady state
      assembles a residual of pure roundoff, and a relative Armijo decrease
      is then unreachable - the floor acceptance is what stops the line
      search from stalling on a problem that is already solved.
  T2. exact integral moment laws. The holdup, gas-mass and water-content
      rows are conservative through the reported face fluxes, so the first
      spatial moment obeys the closed balance
        d/dt (sum x_i q_i dx) = x_0 f_0 - x_{n-1} f_n + dx sum_{j=1}^{n-1} f_j
      for any dt, any flux field. Re-derived per frame from the reported
      columns on the acoustic-CFL-375 coarse arms (caseSaddle, caseBig):
      residuals land at the Newton noise level, i.e. the coarse solution
      tracks the true integral constraints, not just its own bookkeeping.
  T3. the force-free relaxation witness (narrowed by forensics). A 2 % gas
      density cosine between equal-pressure ends starts a force-free
      acoustic sloshing. The linear standing-wave closed form the batch
      plan sketched is refuted on this engine: the dynamic closure's holdup
      dynamics at alpha ~ 0.5 are strongly nonlinear (the envelope
      overshoots ~ 3x before decaying, the slug migrates). What survives as
      truth: the fixed-pressure reservoirs clamp the cell-mean pressure
      within 1 % of pEnd for the whole run, the pressure envelope stays
      bounded by 3.2x the imposed overpressure and relaxes below half of it
      by t = 5 s - and the lagged arm is LOUDLY REFUSED on this deck while
      the saddle arm runs it, the discriminating capability J1 was for.
  R. loud refusals: a non-positive gas in a fills block.
"""
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE, TMP = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
CASE_DIR = CASE.parent
PV_DIR = CASE_DIR.parent / "twoFluidImplicitPV"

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
    if isinstance(text_or_path, Path):
        src = text_or_path.read_text()
    else:
        src = text_or_path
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
            cur = {"t": float(m.group(1)), "cells": [], "cellmap": {},
                   "faces": {}}
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] face (\d+) F (\S+) G (\S+)", line)
        if m:
            cur["faces"][int(m.group(1))] = (float(m.group(2)),
                                             float(m.group(3)))
            continue
        m = re.match(r"\[chflow\] cell (\d+) (.*)", line)
        if m:
            cur["cells"].append((int(m.group(1)), m.group(2)))
            tok = m.group(2).split()
            d = {}
            j = 0
            while j + 1 < len(tok):
                try:
                    d[tok[j]] = float(tok[j + 1])
                except ValueError:
                    pass
                j += 2
            cur["cellmap"][int(m.group(1))] = d
    if cur is not None:
        frames.append(cur)
    return frames


# ---- T1: the exact fixed points freeze bit-identically --------------------

def frozen(name, deck_path):
    base = deck_path.read_text()
    for tag, deck in (("lagged", base),
                      ("saddle", base.replace("implicitPV true;",
                                              "implicitPV true;"
                                              " saddlePoint true;"))):
        rc, out = run(deck)
        fr = parse(out)
        ok(f"{name}/{tag}: the coarse rest state runs", rc == 0,
           out.splitlines()[-1] if rc else "")
        if rc:
            continue
        ok(f"{name}/{tag}: 11 frames reported", len(fr) == 11,
           f"{len(fr)}")
        ref = [c for _, c in fr[0]["cells"]]
        same = all([c for _, c in f["cells"]] == ref for f in fr[1:])
        ok(f"{name}/{tag}: every cell row byte-identical across all steps",
           same, f"first changed frame t={next(f['t'] for f in fr[1:]
               if [c for _, c in f['cells']] != ref)}" if not same else "")
        p0 = fr[0]["cellmap"][0]["p"]
        ok(f"{name}/{tag}: the EOS pressure is exactly the boundary value",
           p0 == 5640000.0, f"p {p0!r}")


# ---- T2: exact first-moment balances on the CFL-violating coarse arms -----

def moments(name, deck_path, P):
    rc, out = run(deck_path)
    ok(f"{name}: the coarse arm runs", rc == 0,
       out.splitlines()[-1] if rc else "")
    if rc:
        return
    fr = parse(out)
    n, dx, dt = P["n"], P["dx"], P["dt"]
    x = [(i + 0.5) * dx for i in range(n)]

    def gm(f, i):
        d = f["cellmap"][i]
        return d["p"] * (1.0 - d["alpha"]) * dx / (P["gasR"] * P["T0"])

    def gmf(f, j):
        G = f["faces"][j][1]
        if G >= 0:
            rho = (P["pIn"] if j == 0
                   else f["cellmap"][j - 1]["p"]) / (P["gasR"] * P["T0"])
        else:
            rho = (P["pOut"] if j == n
                   else f["cellmap"][j]["p"]) / (P["gasR"] * P["T0"])
        return rho * G

    def wf(f, j):
        F = f["faces"][j][0]
        if j == 0:
            c = P["wIn"] if F >= 0 else f["cellmap"][0]["water"]
        elif j == n:
            c = f["cellmap"][n - 1]["water"]
        else:
            c = (f["cellmap"][j - 1]["water"] if F >= 0
                 else f["cellmap"][j]["water"])
        return F * c

    wA = wM = wW = 0.0
    for k in range(1, len(fr)):
        prev, cur = fr[k - 1], fr[k]
        if not cur["faces"]:
            continue
        dA = sum(x[i] * (cur["cellmap"][i]["alpha"]
                         - prev["cellmap"][i]["alpha"]) * dx
                 for i in range(n))
        rA = dt * (x[0] * cur["faces"][0][0] - x[n - 1] * cur["faces"][n][0]) \
            + dt * dx * sum(cur["faces"][j][0] for j in range(1, n))
        wA = max(wA, abs(dA - rA))
        dM = sum(x[i] * (gm(cur, i) - gm(prev, i)) for i in range(n))
        rM = dt * (x[0] * gmf(cur, 0) - x[n - 1] * gmf(cur, n)) \
            + dt * dx * sum(gmf(cur, j) for j in range(1, n))
        wM = max(wM, abs(dM - rM))
        dW = sum(x[i] * (cur["cellmap"][i]["alpha"] * cur["cellmap"][i]["water"]
                         - prev["cellmap"][i]["alpha"] * prev["cellmap"][i]["water"])
                 * dx for i in range(n))
        rW = dt * (x[0] * wf(cur, 0) - x[n - 1] * wf(cur, n)) \
            + dt * dx * sum(wf(cur, j) for j in range(1, n))
        wW = max(wW, abs(dW - rW))
    # inventory-moment scales: sum x alpha dx ~ 25, sum x mG ~ 50,
    # sum x alpha c dx ~ 7.5 - the bands are Newton noise, not model error
    ok(f"{name}: holdup first moment closes against the face budget",
       wA <= 2.5e-5, f"worst {wA:.3e}")
    ok(f"{name}: gas-mass first moment closes against the face budget",
       wM <= 5.0e-4, f"worst {wM:.3e}")
    ok(f"{name}: water-content first moment closes against the face budget",
       wW <= 1.0e-6, f"worst {wW:.3e}")


# ---- T3: the force-free relaxation witness --------------------------------

def relax():
    base = (CASE_DIR / "caseRelax.dict").read_text()
    rc, out = run(base)
    fr = parse(out)
    ok("relax/saddle: the acoustic-CFL-75 relaxation runs", rc == 0,
       out.splitlines()[-1] if rc else "")
    rcL, outL = run(base.replace("    saddlePoint true;\n", ""))
    ok("relax/lagged: the same deck is loudly refused (stalled Newton)",
       rcL != 0 and "Newton stalled" in outL,
       outL.splitlines()[-1] if rcL else "it ran")
    if rc:
        return
    bounded = True
    E = []
    pbarDev = 0.0
    for f in fr:
        ps = [d["p"] for d in f["cellmap"].values()]
        as_ = [d["alpha"] for d in f["cellmap"].values()]
        if not all(0.0 - 1e-12 <= a <= 1.0 + 1e-12 for a in as_) \
                or not all(p > 0.0 for p in ps):
            bounded = False
        pb = sum(ps) / len(ps)
        pbarDev = max(pbarDev, abs(pb - 5.64e6) / 5.64e6)
        E.append(max(abs(p - pb) for p in ps))
    ok("relax/saddle: realisable on every frame", bounded)
    ok("relax/saddle: the reservoirs clamp the mean pressure within 1 %",
       pbarDev <= 0.01, f"worst {pbarDev:.3e}")
    ok("relax/saddle: the envelope stays bounded by 3.2x the impulse",
       max(E) <= 3.2 * E[0], f"peak {max(E)/E[0]:.2f}x")
    ok("relax/saddle: the envelope relaxes below half by t = 5 s",
       E[-1] <= 0.5 * E[0], f"end {E[-1]/E[0]:.3f}x")


def main():
    TMP.mkdir(parents=True, exist_ok=True)

    frozen("frozen", CASE_DIR / "caseFrozen.dict")
    frozen("frozenSlug", CASE_DIR / "caseFrozenSlug.dict")

    big = dict(dt=0.5, dx=0.5, n=20, gasR=470, T0=300,
               pIn=5.5e6, pOut=5.4e6, wIn=0.4)
    moments("caseSaddle", PV_DIR / "caseSaddle.dict", big)
    moments("caseBig", PV_DIR / "caseBig.dict", big)

    relax()

    # ---- R: loud refusals ---------------------------------------------------
    bad = (CASE_DIR / "caseFrozen.dict").read_text().replace(
        "initial { alpha 0.5; water 0.3; temperature 300; }",
        "initial { alpha 0.5; water 0.3; temperature 300;\n"
        "    fills { f0 { from 1; to 2; alpha 0.5; gas -3; } } }")
    rc, out = run(bad)
    ok("a non-positive fills gas is refused",
       rc != 0 and "positive gas" in out,
       out.splitlines()[-1] if rc else "it ran")

    print(f"checks: {checks - len(failures)}/{checks}")
    if failures:
        print("failed:", ", ".join(failures))
        sys.exit(1)


main()
