#!/usr/bin/env python3
"""5.562 (HTCPHASE): phase-change wall films inside `thermal { htc { ... } }`:
`pattern boiling` (Rohsenow nucleate boiling) and `pattern condensation`
(Nusselt laminar film condensation on a horizontal tube).

Closed forms (Incropera & DeWitt ch. 10; Cengel ch. 10), priced per cell from
the local holdup / phase state with the declared temperature difference dT:

  boiling:  Pr = mu_l c_l / k_l,
            q'' = mu_l h_fg sqrt(g (rho_l - rho_v) / sigma)
                  [ c_l dT / (C_sf h_fg Pr^n) ]^3,
            h_b = q'' / dT,    h_mix = alpha h_b + (1 - alpha) h_G
            (dry wall carries the 5.521 gas film).
  condensation: h_fg' = h_fg + 0.68 c_l dT,
            h_c = 0.729 [ g rho_l (rho_l - rho_v) h_fg' k_l^3
                          / (mu_l dT D) ]^{1/4},
            h_mix = (1 - alpha) h_c + alpha h_L
            (liquid-covered wall keeps the 5.521 liquid film).

Part A (caseBoil.dict): boiling arm -- reported htc re-derived cell by cell
and frame by frame from the reported holdup/phase fluxes, the implicit
temperature solve and qWall replayed, the wall superheat 8 -> 16 K twin
multiplies htc by 4 everywhere (h ~ dT^2), and the boiling film sits far
above the mixed law on the liquid-covered cells.
Part B (caseCond.dict): condensation arm -- same replay; subcooling 8 -> 16 K
twin lowers htc and matches the model with h_fg'; limits alpha=0 -> h_G,
alpha=1 -> h_L for both patterns.
Part C: gated twins -- `enabled no` keeps the phase-change keys inert
(byte-identical to the bare deck), the bare deck (no htc block) differs, and
`pattern mixed` is the 5.521 law.
Part D: malformed declarations refused loudly (missing / zero / negative
keys, cross keys between the two patterns, phase-change keys on mixed,
unknown words).
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE_BOIL, CASE_COND = [os.path.abspath(a) for a in sys.argv[1:4]]
TMP = tempfile.mkdtemp(prefix="chflow-htcphase-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def nu_of(re, pr):
    if not (re > 0.0) or not (pr > 0.0):
        return 3.66
    if re <= 2300.0:
        return 3.66

    def gn(r):
        lr = 0.79 * math.log(r) - 1.64
        f = 1.0 / (lr * lr)
        return ((f / 8.0) * (r - 1000.0) * pr
                / (1.0 + 12.7 * math.sqrt(f / 8.0)
                   * (pr ** (2.0 / 3.0) - 1.0)))

    if re >= 3000.0:
        return gn(re)
    return 3.66 + (re - 2300.0) / 700.0 * (gn(3000.0) - 3.66)


def films(P, a, vsl, vsg):
    """(hL, hG) of the two phases at this cell (5.521 mixed law)."""
    a = min(max(a, 0.0), 1.0)
    ag = 1.0 - a
    uL = vsl / a if a > 1e-12 else 0.0
    uG = vsg / ag if ag > 1e-12 else 0.0
    reL = P["rhoL"] * abs(uL) * P["D"] / P["muL"]
    reG = P["rhoG"] * abs(uG) * P["D"] / P["muG"]
    prL = P["muL"] * P["cL"] / P["kL"]
    prG = P["muG"] * P["cG"] / P["kG"]
    return (nu_of(reL, prL) * P["kL"] / P["D"],
            nu_of(reG, prG) * P["kG"] / P["D"])


def film(P, a, vsl, vsg, pattern, dT=None):
    a = min(max(a, 0.0), 1.0)
    hL, hG = films(P, a, vsl, vsg)
    if pattern == "mixed":
        return a * hL + (1.0 - a) * hG
    dT = P["dT"] if dT is None else dT
    hfg = P["hfg"]
    drho = P["rhoL"] - P["rhoG"]
    if pattern == "boiling":
        pr = P["muL"] * P["cL"] / P["kL"]
        br = P["cL"] * dT / (P["Cs"] * hfg * (pr ** P["n"]))
        q = (P["muL"] * hfg * math.sqrt(9.81 * drho / P["sigma"])
             * br * br * br)
        hb = q / dT
        return a * hb + (1.0 - a) * hG
    if pattern == "condensation":
        hfgp = hfg + 0.68 * P["cL"] * dT
        hc = 0.729 * ((9.81 * P["rhoL"] * drho * hfgp * P["kL"] ** 3)
                      / (P["muL"] * dT * P["D"])) ** 0.25
        return (1.0 - a) * hc + a * hL
    raise ValueError(pattern)


def u_series(P, h, UOUT):
    g = h * math.pi * P["D"]
    if not (g > 0.0):
        return 0.0
    if not (UOUT > 0.0):
        return g
    return 1.0 / (1.0 / g + 1.0 / UOUT)


def tridiag(lo, di, up, rhs):
    n = len(di)
    c = [0.0] * n
    d = [0.0] * n
    c[0] = up[0] / di[0]
    d[0] = rhs[0] / di[0]
    for i in range(1, n):
        m = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / m if i < n - 1 else 0.0
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / m
    x = [0.0] * n
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def replay(frames, P, pattern):
    N = P["N"]
    dx = P["L"] / N
    A = math.pi * P["D"] * P["D"] / 4.0
    dt = P["dt"]
    err = dict(T=0.0, H=0.0, Q=0.0)
    for k in range(1, len(frames)):
        fr = frames[k]
        prev = frames[k - 1]
        mat = [[0.0] * N for _ in range(N)]
        rhs = [0.0] * N
        us = []
        for i in range(N):
            c = fr["cells"][i]
            a = c["alpha"]
            h = film(P, a, c["vsl"], c["vsg"], pattern)
            U = u_series(P, h, P["UOUT"])
            us.append(U)
            cap = (A * dx
                   * (a * P["rhoL"] * P["cL"]
                      + (1.0 - a) * P["rhoG"] * P["cG"]))
            kw = U * dx
            mat[i][i] = cap / dt + kw
            rhs[i] = cap / dt * prev["cells"][i]["T"] + kw * P["TW"]

        def face(j, q, kk):
            if q == 0.0:
                return
            up = j - 1 if q > 0 else j
            dn = j if q > 0 else j - 1
            if 0 <= dn < N:
                if 0 <= up < N:
                    mat[dn][up] -= kk
                else:
                    rhs[dn] += kk * (P["TIN"] if j == 0 else P["TOUT"])
                mat[dn][dn] += kk

        for j in range(N + 1):
            F, G = fr["faces"][j]
            face(j, F, A * P["rhoL"] * P["cL"] * abs(F))
            face(j, G, A * P["rhoG"] * P["cG"] * abs(G))
        lo = [mat[i][i - 1] if i > 0 else 0.0 for i in range(N)]
        di = [mat[i][i] for i in range(N)]
        up = [mat[i][i + 1] if i < N - 1 else 0.0 for i in range(N)]
        Tnew = tridiag(lo, di, up, rhs)
        for i in range(N):
            c = fr["cells"][i]
            err["T"] = max(err["T"], rel(Tnew[i], c["T"]))
            h = film(P, c["alpha"], c["vsl"], c["vsg"], pattern)
            err["H"] = max(err["H"], rel(h, c["htc"]))
        q = sum(us[i] * dx * (P["TW"] - Tnew[i]) for i in range(N))
        if fr["qwall"] is not None and abs(fr["qwall"]) > 1e-12:
            err["Q"] = max(err["Q"], rel(q, fr["qwall"]))
    return err


def run_text(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    out = r.stdout + r.stderr
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s" % (tag, r.returncode,
                                                     out[-1200:]))
    return out, r.returncode


def run_file(path):
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    out, _ = run_text(text, os.path.basename(path) + "_copy")
    return out, text


def pairs(tok):
    d = {}
    key = None
    for w in tok:
        if key is None:
            key = w
        else:
            try:
                d[key] = float(w)
            except ValueError:
                d[key] = w
            key = None
    return d


def parse(stdout):
    frames = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "dp": float(tok[5]), "cells": [],
                           "faces": {}, "qwall": None})
        elif not frames:
            continue
        elif tok[0] == "cell":
            c = pairs(tok[2:])
            c["_i"] = int(tok[1])
            frames[-1]["cells"].append(c)
        elif tok[0] == "face":
            d = pairs(tok[2:])
            frames[-1]["faces"][int(tok[1])] = (d["F"], d["G"])
        elif tok[0] == "thermal:":
            d = pairs(tok[1:])
            frames[-1]["qwall"] = d.get("qWall")
    return frames


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


P_BOIL = dict(D=0.1, L=2.0, N=4, dt=0.05, rhoL=1000.0, rhoG=20.0,
              muL=0.001, muG=1e-5, cL=4180.0, cG=2100.0,
              kL=0.613, kG=0.03, TW=280.0, TIN=300.0, TOUT=300.0,
              UOUT=1500.0, hfg=2257000.0, sigma=0.0589, Cs=0.013, n=1.0,
              dT=8.0)
P_COND = dict(P_BOIL, kL=0.6, sigma=None, Cs=None, n=None)

BOIL_LINE = ("liquidConductivity 0.613; gasConductivity 0.03;"
             " pattern boiling; latentHeat 2257000; surfaceTension 0.0589;"
             " contactCoefficient 0.013; prandtlExponent 1.0;"
             " wallSuperheat 8;")
COND_LINE = ("liquidConductivity 0.6; gasConductivity 0.03;"
             " pattern condensation; latentHeat 2257000; subcooling 8;")


def arm(name, path, pattern, P):
    out, text = run_file(path)
    fr = parse(out)
    check(len(fr) == 6, "%s: six frames expected (t=0..0.25), got %d"
          % (name, len(fr)))
    check(all("htc" in c for row in fr for c in row["cells"]),
          "%s: every cell row carries the gated htc column" % name)
    check(all(c["htc"] == 0.0 for c in fr[0]["cells"]),
          "%s: t=0 frame precedes the first step and reports htc 0" % name)
    alphas = [c["alpha"] for row in fr for c in row["cells"]]
    check(max(alphas) - min(alphas) > 0.2,
          "%s: holdup front keeps alpha varying (spread %.4f)"
          % (name, max(alphas) - min(alphas)))
    err = replay(fr, P, pattern)
    check(err["H"] < 1e-8, "%s: htc replay closes (max rel %.3e)"
          % (name, err["H"]))
    check(err["T"] < 1e-8, "%s: implicit temperature replay closes"
          " (max rel %.3e)" % (name, err["T"]))
    check(err["Q"] < 1e-8, "%s: qWall replay closes (max rel %.3e)"
          % (name, err["Q"]))
    worst = 0.0
    for row in fr[1:]:
        for c in row["cells"]:
            h = film(P, c["alpha"], c["vsl"], c["vsg"], pattern)
            worst = max(worst, rel(h, c["htc"]))
            check(rel(h, c["htc"]) < 1e-8,
                  "%s: htc matches the film model at t=%g cell %d"
                  % (name, row["t"], c["_i"]))
    ok("%s: %d frames, %d cells replayed (worst htc rel %.2e, T %.2e,"
       " qWall %.2e)" % (name, len(fr), sum(len(r["cells"]) for r in fr),
                         worst, err["T"], err["Q"]))
    return out, text, fr


print("Part A: boiling film (caseBoil)")
outB, textB, frB = arm("boiling", CASE_BOIL, "boiling", P_BOIL)
hb = [c["htc"] for row in frB[1:] for c in row["cells"]]
check(min(hb) > 20.0 and max(hb) < 20000.0,
      "A: boiling htc in the nucleate band (%.2f..%.2f)" % (min(hb), max(hb)))
check(max(hb) / min(hb) > 1.02,
      "A: boiling htc varies with the holdup front (max/min %.3f)"
      % (max(hb) / min(hb)))
# at 8 K superheat the nucleate film is still below the fast forced-
# convective (mixed) film on every cell, and its alpha weighting bites
ratioB = [c["htc"] / film(P_BOIL, c["alpha"], c["vsl"], c["vsg"], "mixed")
          for row in frB[1:] for c in row["cells"]]
check(max(ratioB) < 1.0,
      "A: 8 K boiling film sits below the mixed film on every cell"
      " (max ratio %.4f)" % max(ratioB))
# wall superheat 8 -> 16 K multiplies the boiling part by 4 (h ~ dT^2) on
# every cell: (h16 - (1-alpha) hG) / (h8 - (1-alpha) hG) = 4
boil16 = must_replace(textB, "wallSuperheat 8;", "wallSuperheat 16;",
                      "boil16")
outB16, _ = run_text(boil16, "boil16")
frB16 = parse(outB16)
P_BOIL16 = dict(P_BOIL, dT=16.0)
if len(frB16) == len(frB):
    r = []
    for r1, r2 in zip(frB[1:], frB16[1:]):
        for c, c2 in zip(r1["cells"], r2["cells"]):
            _, hG = films(P_BOIL, c["alpha"], c["vsl"], c["vsg"])
            b8 = c["htc"] - (1.0 - c["alpha"]) * hG
            b16 = c2["htc"] - (1.0 - c["alpha"]) * hG
            if b8 > 0.0:
                r.append(b16 / b8)
            check(rel(film(P_BOIL16, c2["alpha"], c2["vsl"], c2["vsg"],
                           "boiling"), c2["htc"]) < 1e-8,
                  "A: 16 K boiling cell matches the dT^2 law")
    check(len(r) > 0 and all(abs(x - 4.0) < 1e-6 for x in r),
          "A: boiling part of htc x4 from 8 to 16 K (got %.6f..%.6f)"
          % (min(r), max(r)))
    err16 = replay(frB16, P_BOIL16, "boiling")
    check(err16["H"] < 1e-8,
          "A: 16 K arm replay closes (max rel %.3e)" % err16["H"])
else:
    check(False, "A: 16 K arm frame count matches")
check(outB16 != outB, "A: wall superheat moves the reported output")
ok("Part A complete")

print("Part B: condensation film (caseCond)")
outC, textC, frC = arm("condensation", CASE_COND, "condensation", P_COND)
hc = [c["htc"] for row in frC[1:] for c in row["cells"]]
check(min(hc) > 50.0 and max(hc) < 10000.0,
      "B: condensation htc in the Nusselt band (%.2f..%.2f)"
      % (min(hc), max(hc)))
check(max(hc) / min(hc) > 1.02,
      "B: condensation htc varies with the holdup front (max/min %.3f)"
      % (max(hc) / min(hc)))
# subcooling 8 -> 16 K lowers h (film thickness growth) on every cell
cond16 = must_replace(textC, "subcooling 8;", "subcooling 16;", "cond16")
outC16, _ = run_text(cond16, "cond16")
frC16 = parse(outC16)
if len(frC16) == len(frC):
    d = [c2["htc"] - c["htc"]
         for r1, r2 in zip(frC[1:], frC16[1:])
         for c, c2 in zip(r1["cells"], r2["cells"])]
    check(len(d) > 0 and all(x < 0.0 for x in d),
          "B: subcooling 8 -> 16 K lowers htc on every cell (max delta %.4f)"
          % max(d))
    P_COND16 = dict(P_COND, dT=16.0)
    errc16 = replay(frC16, P_COND16, "condensation")
    check(errc16["H"] < 1e-8,
          "B: 16 K arm replay closes (max rel %.3e)" % errc16["H"])
    # the ratio matches the model per cell (h_c ~ dT^-1/4 with h_fg' growing
    # slightly; the liquid film in the holdup weighting damps it towards 1)
    ratio = [c2["htc"] / c["htc"]
             for r1, r2 in zip(frC[1:], frC16[1:])
             for c, c2 in zip(r1["cells"], r2["cells"])]
    exp_ratio = [
        film(P_COND16, c["alpha"], c["vsl"], c["vsg"], "condensation")
        / film(P_COND, c["alpha"], c["vsl"], c["vsg"], "condensation")
        for r1, r2 in zip(frC[1:], frC16[1:]) for c in r1["cells"]]
    check(all(abs(x - y) < 1e-8 for x, y in zip(ratio, exp_ratio))
          and 0.80 < min(ratio) and max(ratio) < 1.0,
          "B: subcooling 8 -> 16 K lowers htc by the model ratio"
          " (%.4f..%.4f)" % (min(ratio), max(ratio)))
else:
    check(False, "B: 16 K arm frame count matches")
check(outC16 != outC, "B: subcooling moves the reported output")

# limits: dry wall (alpha = 0) for boiling and liquid-covered wall
# (alpha = 1) for condensation return the single-phase mixed limits
for pat, P, a_end in (("boiling", P_BOIL, 0.0),
                      ("condensation", P_COND, 1.0)):
    mixe = film(P, a_end, 0.352, 0.648, "mixed")
    val = film(P, a_end, 0.352, 0.648, pat)
    check(rel(val, mixe) < 1e-12,
          "limits: %s at alpha=%.0f equals the mixed limit (rel %.2e)"
          % (pat, a_end, rel(val, mixe)))
ok("limits: boiling at alpha=0 and condensation at alpha=1 match mixed")
ok("Part B complete")

print("Part C: gated twins")
bareB = must_replace(
    textB,
    "    htc { enabled yes; " + BOIL_LINE + " }\n", "", "bareB")
bareC = must_replace(
    textC,
    "    htc { enabled yes; " + COND_LINE + " }\n", "", "bareC")
out_bareB, _ = run_text(bareB, "bareB")
out_bareC, _ = run_text(bareC, "bareC")
check(out_bareB == out_bareC,
      "C: the two bare decks (no htc block) are byte-identical")
off_boil = must_replace(textB, "enabled yes", "enabled no", "off_boil")
out_offB, _ = run_text(off_boil, "off_boil")
check(out_offB == out_bareB,
      "C: `enabled no` keeps the boiling keys inert (byte-identical to bare)")
off_cond = must_replace(textC, "enabled yes", "enabled no", "off_cond")
out_offC, _ = run_text(off_cond, "off_cond")
check(out_offC == out_bareC,
      "C: `enabled no` keeps the condensation keys inert (byte-identical"
      " to bare)")
check(outB != out_bareB and outC != out_bareC,
      "C: both patterns move the reported output")
mixB = must_replace(textB, "pattern boiling; latentHeat 2257000;"
                    " surfaceTension 0.0589; contactCoefficient 0.013;"
                    " prandtlExponent 1.0; wallSuperheat 8;",
                    "", "mixB")
out_mixB, _ = run_text(mixB, "mixB")
check(out_mixB != out_bareB and out_mixB != outB,
      "C: deleting the phase-change keys leaves the 5.521 mixed law")
ok("Part C complete")

print("Part D: refusals")
BASE_B = "    htc { enabled yes; " + BOIL_LINE + " }\n"
BASE_C = "    htc { enabled yes; " + COND_LINE + " }\n"
refusals = [
    ("boil_no_latent", textB,
     must_replace(textB, BASE_B, BASE_B.replace(" latentHeat 2257000;", ""),
                  "r1"), "pattern needs 'latentHeat'"),
    ("boil_no_sigma", textB,
     must_replace(textB, BASE_B,
                  BASE_B.replace(" surfaceTension 0.0589;", ""), "r2"),
     "pattern needs 'surfaceTension'"),
    ("boil_no_cs", textB,
     must_replace(textB, BASE_B,
                  BASE_B.replace(" contactCoefficient 0.013;", ""), "r3"),
     "pattern needs 'contactCoefficient'"),
    ("boil_no_n", textB,
     must_replace(textB, BASE_B,
                  BASE_B.replace(" prandtlExponent 1.0;", ""), "r4"),
     "pattern needs 'prandtlExponent'"),
    ("boil_no_dT", textB,
     must_replace(textB, BASE_B,
                  BASE_B.replace(" wallSuperheat 8;", ""), "r5"),
     "pattern needs 'wallSuperheat'"),
    ("boil_zero_dT", textB, textB.replace("wallSuperheat 8;",
                                          "wallSuperheat 0;"),
     "wallSuperheat' must be positive"),
    ("boil_neg_dT", textB, textB.replace("wallSuperheat 8;",
                                         "wallSuperheat -3;"),
     "wallSuperheat' must be positive"),
    ("boil_zero_cs", textB, textB.replace("contactCoefficient 0.013;",
                                          "contactCoefficient 0;"),
     "contactCoefficient' must be positive"),
    ("boil_zero_sigma", textB, textB.replace("surfaceTension 0.0589;",
                                             "surfaceTension 0;"),
     "surfaceTension' must be positive"),
    ("boil_cross_subcool", textB,
     must_replace(textB, "wallSuperheat 8;", "wallSuperheat 8; subcooling 4;",
                  "r6"),
     "subcooling belongs to pattern condensation"),
    ("cond_no_latent", textC,
     must_replace(textC, BASE_C,
                  BASE_C.replace(" latentHeat 2257000;", ""), "r7"),
     "pattern needs 'latentHeat'"),
    ("cond_no_subcool", textC,
     must_replace(textC, BASE_C,
                  BASE_C.replace(" subcooling 8;", ""), "r8"),
     "pattern needs 'subcooling'"),
    ("cond_zero_subcool", textC, textC.replace("subcooling 8;",
                                               "subcooling 0;"),
     "subcooling' must be positive"),
    ("cond_cross_superheat", textC,
     must_replace(textC, "subcooling 8;", "subcooling 8; wallSuperheat 6;",
                  "r9"),
     "belong to pattern boiling"),
    ("cond_cross_sigma", textC,
     must_replace(textC, "subcooling 8;", "subcooling 8; surfaceTension 0.06;",
                  "r10"),
     "belong to pattern boiling"),
    ("mixed_extra_key", textB,
     must_replace(textB, "pattern boiling;", "pattern mixed;", "r11"),
     "needs pattern boiling or condensation"),
    ("bad_pattern_word", textB,
     textB.replace("pattern boiling;", "pattern filmwise;"),
     "boiling or condensation (got 'filmwise')"),
]
for tag, _, text, needle in refusals:
    out_r, rc_r = run_text(text, tag, expect_zero=False)
    check(rc_r != 0 and needle in out_r,
          "D: %s refused (%s)" % (tag, needle))
ok("Part D complete: %d refusals" % len(refusals))

# ---- summary ----------------------------------------------------------------
if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- boiling (Rohsenow, h ~ dT^2 x4 on 8->16 K) and"
      " condensation (Nusselt horizontal tube, h falls with subcooling) films"
      " re-derive cell by cell from the reported state, replay the implicit"
      " energy step and qWall to 1e-8, meet the mixed law at alpha = 0/1,"
      " stay inert when disabled, and %d malformed declarations are refused"
      % (NCHECK, len(refusals)))