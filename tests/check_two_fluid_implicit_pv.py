#!/usr/bin/env python3
"""5.433 (T35 increment B): the implicit main pressure-velocity
(-holdup-mass) coupling on the six-equation two-fluid row.

sixEquation{ implicitPV true; } keeps the explicit momentum + transport as
the warm-up, then corrects the step to a damped block-Newton on the
[uG, uL, alpha, gasMass] block-tridiagonal system: the velocity responds to
the LAGGED ideal-gas pressure gradient (the pressure stays an old-time
closure, OLGA-style), the holdup and gas-mass rows transport implicitly
through the new velocity with the smooth LF flux and the upwind side frozen
per iteration.

Anchors:
  1. byte-identical default: implicitPV false == the key removed;
  2. CFL-free arm: the coarse-dt twin WITHOUT the flag is refused by the
     holdup Courant guard; WITH implicitPV the same dt runs to the end with
     alpha in [0,1], finite p, non-negative gas mass;
  3. same physics: at fine dt the implicit arm agrees with the explicit arm
     (O(dt) time-discretisation gap) and the gap shrinks under dt/2;
  4. conservation: per frame the gas-mass inventory change equals the face
     mass-flux budget and the holdup change the face liquid-flux budget,
     both re-derived from the reported columns alone; F + G = vM on faces;
  5. non-convergence is loud: an unreachable newtonTol with a tiny
     newtonMaxIter fatals with implicitPV in the message;
  6. realizability: the reported slip equals uG - uL on every frame.
  7. loud refusals: writeBack / enable-false combinations, non-boolean
     implicitPV, newtonTol <= 0, newtonMaxIter < 1.
  8. increment C: on the coarse arm the water cut stays in [0, 1] (content
     in [0, holdup]) and its budget closes per frame against the reported
     implicit face fluxes - the riders ride the Newton's fluxes, not the
     warm-up's.
  9. J1 (5.449) saddle point: saddlePoint false is byte-identical to the
     lagged arm; saddlePoint true runs the same acoustic-CFL-375 coarse deck
     to the end realisable with the conservation budgets closed; and at fine
     dt the saddle/lagged gap shrinks O(dt) under dt/2 (both discretise the
     same initial-boundary problem, the lagged one with an old-time pressure).
 10. J1 loud refusals: saddlePoint without implicitPV, non-boolean
     saddlePoint.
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
                   "dp": float(m.group(3)), "cells": {}, "faces": {}}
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


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def params(path):
    s = "\n".join(l.split("//")[0] for l in Path(path).read_text().splitlines())
    pipe = re.search(r"pipe\s*\{(.*?)\}", s, re.S).group(1)
    fl = re.search(r"fluid\s*\{(.*?)\}", s, re.S).group(1)
    ini = re.search(r"initial\s*\{(.*?)\}", s, re.S).group(1)
    bd = re.search(r"boundaries\s*\{(.*?)\}", s, re.S).group(1)
    tm = re.search(r"time\s*\{(.*?)\}", s, re.S).group(1)
    n = int(scal(pipe, "sections"))
    # the boundaries block nests inlet{}/outlet{} - read each from the whole
    # stripped text (a non-greedy boundaries match would stop at inlet's brace)
    inlet = re.search(r"inlet\s*\{(.*?)\}", s, re.S).group(1)
    outlet = re.search(r"outlet\s*\{(.*?)\}", s, re.S).group(1)
    return {
        "dt": scal(tm, "dt"),
        "dx": scal(pipe, "length") / n,
        "n": n,
        "gasR": scal(fl, "gasR"),
        "rhoG": scal(fl, "rhoG"),
        "T0": scal(ini, "temperature"),
        "pIn": scal(inlet, "p"),
        "pOut": scal(outlet, "p"),
        "wIn": (float(re.search(r"waterFraction\s+([-+0-9.eE]+)", inlet)
                      .group(1))
                if re.search(r"waterFraction\s+([-+0-9.eE]+)", inlet)
                else 0.0),
    }


def gasMass(fr, P):
    """the transported per-unit-area inventory from the reported p/alpha"""
    out = {}
    for i, d in fr["cells"].items():
        a, p = d["alpha"], d["p"]
        out[i] = p * (1.0 - a) * P["dx"] / (P["gasR"] * P["T0"])
    return out


def gmFace(fr, j, P):
    """the face gas MASS flux the transport priced: G upwinds the density"""
    F, G = fr["faces"][j]
    if G >= 0:
        if j == 0:
            rho = P["pIn"] / (P["gasR"] * P["T0"])
        else:
            rho = fr["cells"][j - 1]["p"] / (P["gasR"] * P["T0"])
    else:
        if j == P["n"]:
            rho = P["pOut"] / (P["gasR"] * P["T0"])
        else:
            rho = fr["cells"][j]["p"] / (P["gasR"] * P["T0"])
    return rho * G


def conservation(name, text, P):
    fr = parse(text)
    worstM = worstA = worstId = 0.0
    for k in range(1, len(fr)):
        prev, cur = fr[k - 1], fr[k]
        if not cur["faces"]:
            continue
        m0, m1 = gasMass(prev, P), gasMass(cur, P)
        dM = sum(m1[i] - m0[i] for i in m0)
        budget = P["dt"] * (gmFace(cur, P["n"], P) - gmFace(cur, 0, P))
        worstM = max(worstM, abs(dM + budget))
        dA = sum(cur["cells"][i]["alpha"] - prev["cells"][i]["alpha"]
                 for i in cur["cells"]) * P["dx"]
        F0 = cur["faces"][0][0]
        Fn = cur["faces"][P["n"]][0]
        worstA = max(worstA, abs(dA + P["dt"] * (Fn - F0)))
        for j, (F, G) in cur["faces"].items():
            worstId = max(worstId, abs(F + G - cur["vm"]))
    scale = P["dt"] * P["pIn"] / (P["gasR"] * P["T0"]) * 3.0 + 1e-12
    ok(name + ": gas-mass conservation closes per frame",
       worstM <= 1e-5 * scale, f"worst {worstM:.3e}")
    ok(name + ": holdup conservation closes per frame",
       worstA <= 1e-5 * P["dt"] * 3.0 * P["dx"] + 1e-12,
       f"worst {worstA:.3e}")
    ok(name + ": F + G = vM on every face", worstId < 1e-9,
       f"worst {worstId:.3e}")


def content(name, text, P):
    """5.433 (T35 increment C): the water cut transported implicitly on the
    committed fluxes - bounded by the holdup and its budget closed per frame
    from the reported columns alone (the implicit upwind side is the sign of
    the reported face F, the inlet carries waterFraction on inflow)."""
    fr = parse(text)
    bounded = True
    worst = 0.0
    for k in range(1, len(fr)):
        prev, cur = fr[k - 1], fr[k]
        if not cur["faces"]:
            continue
        dq = 0.0
        for i, d in cur["cells"].items():
            c = d["water"]
            if not (0.0 - 1e-12 <= c <= 1.0 + 1e-12):
                bounded = False
            p = prev["cells"][i]
            dq += (d["alpha"] * c - p["alpha"] * p["water"]) * P["dx"]

        def lflux(j):
            F = cur["faces"][j][0]
            if j == 0:
                return F * (P["wIn"] if F >= 0 else cur["cells"][0]["water"])
            if j == P["n"]:
                return F * cur["cells"][P["n"] - 1]["water"]
            return F * (cur["cells"][j - 1]["water"] if F >= 0
                        else cur["cells"][j]["water"])

        dq += P["dt"] * (lflux(P["n"]) - lflux(0))
        worst = max(worst, abs(dq))
    ok(name + ": water cut stays in [0, 1] at coarse dt", bounded)
    ok(name + ": water content budget closes per frame",
       worst <= 1e-8 * P["dt"] * 3.0 * P["dx"] + 1e-12,
       f"worst {worst:.3e}")


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    P = params(CASE)

    # ---- 1. byte-identical default ------------------------------------------
    rcT, outT = run(CASE_DIR / "caseTwin.dict")
    inert = base.replace("implicitPV true", "implicitPV false")
    pI = TMP / "case_inert.dict"
    pI.write_text(inert)
    rcI, outI = run(pI)
    ok("implicitPV false exits 0", rcI == 0, f"rc={rcI}")
    ok("implicitPV false is byte-identical to the undeclared twin",
       outI == outT)

    rcM, outM = run(CASE)
    ok("implicit arm exits 0", rcM == 0, f"rc={rcM}")

    # ---- 2. the CFL-free coarse arm -----------------------------------------
    big = CASE_DIR / "caseBig.dict"
    rcB, outB = run(big)
    ok("coarse implicit arm exits 0", rcB == 0,
       (outB.splitlines()[-1] if outB else "no output"))
    bigNo = big.read_text().replace("    implicitPV true;\n", "")
    pB0 = TMP / "case_big_explicit.dict"
    pB0.write_text(bigNo)
    rcX, outX = run(pB0)
    ok("coarse explicit twin is refused by the CFL guard",
       rcX != 0 and "CFL violated" in outX,
       outX.splitlines()[-1] if outX else "no output")

    fr = parse(outB)
    bounded = True
    for f in fr:
        for d in f["cells"].values():
            if not (0.0 - 1e-12 <= d["alpha"] <= 1.0 + 1e-12):
                bounded = False
            if not (d["p"] == d["p"] and abs(d["p"]) < 1e18):
                bounded = False
        mg = gasMass(f, params(big))
        if any(v < -1e-9 for v in mg.values()):
            bounded = False
    ok("coarse implicit arm stays realisable (alpha in [0,1], finite p, "
       "gas mass >= 0)", bounded)

    # ---- 3. same physics at fine dt -----------------------------------------
    def dtVariant(txt, dt):
        return re.sub(r"dt [0-9.eE+-]+;", f"dt {dt};", txt)

    diffs = {}
    for dt in (0.01, 0.005):
        pImp = TMP / f"case_fine_imp_{dt}.dict"
        pImp.write_text(dtVariant(base, dt))
        pExp = TMP / f"case_fine_exp_{dt}.dict"
        pExp.write_text(dtVariant(base.replace("    implicitPV true;\n", ""),
                                  dt))
        rci, outi = run(pImp)
        rce, oute = run(pExp)
        ok(f"fine arms exit 0 at dt={dt}", rci == 0 and rce == 0,
           f"rc={rci},{rce}")
        fi, fe = parse(outi)[-1], parse(oute)[-1]
        dp = max(abs(fi["cells"][i]["p"] - fe["cells"][i]["p"])
                 / abs(fe["cells"][i]["p"]) for i in fi["cells"])
        dv = abs(fi["vm"] - fe["vm"]) / abs(fe["vm"])
        diffs[dt] = max(dp, dv)
    ok("implicit agrees with explicit at fine dt (< 5%)",
       all(v < 0.05 for v in diffs.values()), str(diffs))
    ok("the implicit/explicit gap shrinks under dt/2 (same O(dt) physics)",
       diffs[0.005] < diffs[0.01], str(diffs))

    # ---- 4. conservation ------------------------------------------------------
    PB = params(big)
    conservation("main arm", outM, P)
    conservation("coarse arm", outB, PB)
    # increment C: the content riders ride the implicit fluxes too
    content("coarse arm", outB, PB)

    # ---- 5. non-convergence is loud -------------------------------------------
    # anchor to the block line (leading indent + newline) so the docstring
    # comment that also mentions "implicitPV true;" is not rewritten
    bad = base.replace("    implicitPV true;\n",
                       "    implicitPV true;\n    newtonTol 1e-30;\n"
                       "    newtonMaxIter 2;\n")
    pBad = TMP / "case_nonconv.dict"
    pBad.write_text(bad)
    rcN, outN = run(pBad)
    ok("unreachable Newton budget refuses loudly",
       rcN != 0 and "implicitPV" in outN,
       outN.splitlines()[-1] if outN else "no output")

    # ---- 6. realizability: the slip identity rides the corrected state --------
    slipId = True
    for f in parse(outM) + fr:
        for d in f["cells"].values():
            if "s" in d and "uG" in d and abs(d["s"] - (d["uG"] - d["uL"])) > 1e-9:
                slipId = False
    ok("reported slip equals uG - uL on every implicit frame", slipId)

    # ---- 7. loud refusals -------------------------------------------------------
    def refuse(tag, new, old):
        q = TMP / f"case_reject_{tag}.dict"
        q.write_text(base.replace(old, new))
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "sixEquation" in out,
           out.splitlines()[-1] if out else "no output")

    refuse("writeBack", "    implicitPV true;\n    writeBack true;",
           "    implicitPV true;")
    refuse("enableFalse", "    enable false;\n    implicitPV true;",
           "    implicitPV true;")
    refuse("nonBoolean", "implicitPV yes", "implicitPV true")
    refuse("tolZero", "implicitPV true;\n    newtonTol 0;",
           "    implicitPV true;")
    refuse("iterZero", "implicitPV true;\n    newtonMaxIter 0;",
           "    implicitPV true;")

    # ---- 9. J1 (5.449): the full pressure-velocity saddle point ----------
    saddle = CASE_DIR / "caseSaddle.dict"
    SB = saddle.read_text()
    # 9a. saddlePoint false is byte-identical to the lagged coarse arm (caseBig)
    pS0 = TMP / "case_saddle_off.dict"
    pS0.write_text(SB.replace("    saddlePoint true;\n",
                              "    saddlePoint false;\n"))
    rcS0, outS0 = run(pS0)
    ok("saddlePoint false exits 0", rcS0 == 0, f"rc={rcS0}")
    ok("saddlePoint false is byte-identical to the lagged coarse arm",
       outS0 == outB)

    # 9b. the saddle coarse arm (acoustic CFL ~375) runs to the end realisable
    rcS, outS = run(saddle)
    ok("saddle coarse arm exits 0", rcS == 0,
       (outS.splitlines()[-1] if outS else "no output"))
    frS = parse(outS)
    boundedS = True
    PS = params(saddle)
    for f in frS:
        for d in f["cells"].values():
            if not (0.0 - 1e-12 <= d["alpha"] <= 1.0 + 1e-12):
                boundedS = False
            if not (d["p"] == d["p"] and abs(d["p"]) < 1e18):
                boundedS = False
        mgS = gasMass(f, PS)
        if any(v < -1e-9 for v in mgS.values()):
            boundedS = False
    ok("saddle coarse arm stays realisable (alpha in [0,1], finite p, "
       "gas mass >= 0)", boundedS)
    conservation("saddle arm", outS, PS)

    # 9c. at fine dt the saddle/lagged gap shrinks O(dt) under dt/2
    def dtEnd(txt, dt, end):
        t = re.sub(r"dt [0-9.eE+-]+;", f"dt {dt};", txt)
        return re.sub(r"endTime [0-9.eE+-]+;", f"endTime {end};", t)

    gaps = {}
    for dt in (0.01, 0.005):
        pSf = TMP / f"case_saddle_fine_{dt}.dict"
        pSf.write_text(dtEnd(SB, dt, 2.0))
        pLf = TMP / f"case_lagged_fine_{dt}.dict"
        pLf.write_text(dtEnd(big.read_text(), dt, 2.0))
        rcs, outs = run(pSf)
        rcl, outl = run(pLf)
        ok(f"fine saddle/lagged arms exit 0 at dt={dt}",
           rcs == 0 and rcl == 0, f"rc={rcs},{rcl}")
        fs, fl = parse(outs)[-1], parse(outl)[-1]
        gaps[dt] = max(
            abs(fs["cells"][i]["alpha"] - fl["cells"][i]["alpha"])
            for i in fs["cells"])
    ok("saddle and lagged discretise the same problem (gap shrinks O(dt))",
       gaps[0.005] < gaps[0.01] < 0.05, str(gaps))

    # ---- 10. J1 loud refusals -------------------------------------------
    def refuseS(tag, new, old):
        q = TMP / f"case_saddlereject_{tag}.dict"
        q.write_text(SB.replace(old, new))
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "sixEquation" in out,
           out.splitlines()[-1] if out else "no output")

    refuseS("saddleNoImplicit",
            "    implicitPV false;\n    saddlePoint true;",
            "    implicitPV true;\n    saddlePoint true;")
    refuseS("saddleNonBoolean", "saddlePoint yes", "saddlePoint true")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
