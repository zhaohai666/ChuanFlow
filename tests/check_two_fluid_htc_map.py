#!/usr/bin/env python3
"""5.567 (HTCREG): `pattern map` in `thermal { htc { ... } }` -- the
Mukherjee & Brill (1983) flow-pattern map evaluated per cell from the local
superficial fluxes (vsl, vsg), liquid density/viscosity and the declared
surfaceTension, dispatching to the standing film laws:

  MB regime 0 (stratified)     -> film pattern 1 (stratified layer)
  MB regime 1 (annular / mist) -> film pattern 2 (annular film)
  MB regime 2 (slug)           -> film pattern 0 (mixed)
  MB regime 3 (bubble)         -> film pattern 0 (mixed)

Three uniform-holdout arms (alpha = 0.5, wallis slip s = 2 (vsg - vsl)):
  Part A (caseStrat.dict): MB regime 0 -> pattern 1, htc = stratified film.
  Part B (caseSlug.dict):  MB regime 2 -> pattern 0, htc = mixed film.
  Part C (caseAnn.dict):   MB regime 1 -> pattern 2, htc = annular film.
  Part D (caseBubble.dict): MB regime 3 -> pattern 0, htc = mixed film.
The checker re-derives the MB regime/pattern cell by cell and frame by frame
from the reported vsl/vsg, replays the selected film law from the reported
holdup/fluxes (Nu laminar/Gnielinski, exact circular-segment geometry), and
weighs each map deck against its fixed-pattern twin token for token.
Part E: `enabled no` stays inert (byte-identical to the bare deck).
Part F: malformed declarations refused loudly.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASES = os.path.abspath(sys.argv[1]), [os.path.abspath(a) for a in sys.argv[2:]]
TMP = tempfile.mkdtemp(prefix="chflow-htcmap-")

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


# ---- Mukherjee & Brill (1983) map, constants from begssBrill.cpp --------
G = 9.80665
RHO_L = 1000.0
MU_L = 0.001
SIGMA = 0.01


def mb_regime(vsl, vsg, theta=0.0):
    lv = (RHO_L / (G * SIGMA)) ** 0.25
    nlv = vsl * lv
    ngv = vsg * lv
    nl = MU_L * (G / (RHO_L * SIGMA ** 3)) ** 0.25
    s = math.sin(theta)
    lgnlv = math.log10(nlv)
    lngnv = math.log10(ngv)
    ngv_sm = 10.0 ** (1.401 - 2.694 * nl + 0.521 * nlv ** 0.329)
    nlv_bs_up = 10.0 ** (lngnv + 0.940 + 0.074 * s - 0.855 * s * s
                         + 3.695 * nl)
    ngv_bs = 10.0 ** (0.431 - 3.003 * nl - 1.138 * lgnlv * s
                      - 0.429 * lgnlv * lgnlv * s + 1.132 * s)
    nlv_st = 10.0 ** (0.321 - 0.017 * ngv - 4.267 * s - 2.972 * nl
                      - 0.033 * lngnv * lngnv - 3.925 * s * s)
    if ngv > ngv_sm:
        return 1
    if theta > 0.0:
        return 3 if nlv > nlv_bs_up else 2
    if abs(theta) > 30.0 * math.pi / 180.0:
        return (2 if nlv > nlv_st else 0) if ngv > ngv_bs else 3
    return (2 if ngv > ngv_bs else 3) if nlv > nlv_st else 0


def film_of_regime(r):
    return 1 if r == 0 else (2 if r == 1 else 0)


# ---- film laws replayed from reported state ------------------------------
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


def film(P, a, vsl, vsg, pat):
    a = min(max(a, 0.0), 1.0)
    ag = 1.0 - a
    uL = vsl / a if a > 1e-12 else 0.0
    uG = vsg / ag if ag > 1e-12 else 0.0

    def h_of(rho, mu, cp, k, u):
        re = rho * abs(u) * P["D"] / mu
        pr = mu * cp / k
        return nu_of(re, pr) * k / P["D"]

    hL = h_of(P["rhoL"], P["muL"], P["cL"], P["kL"], uL)
    hG = h_of(P["rhoG"], P["muG"], P["cG"], P["kG"], uG)
    if pat == 0:
        return a * hL + ag * hG
    R = 0.5 * P["D"]
    if pat == 1:
        if not (a > 0.0):
            return hG
        if a >= 1.0:
            return hL
        lo, hi = 0.0, math.pi
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            frac = (mid - math.sin(mid) * math.cos(mid)) / math.pi
            if frac < a:
                lo = mid
            else:
                hi = mid
        ang = 0.5 * (lo + hi)
        depth = R * (1.0 - math.cos(ang))
        pL = 2.0 * R * ang
        pG = 2.0 * R * (math.pi - ang)
        width = 2.0 * R * math.sin(ang)
        gL = P["kL"] * pL / depth if depth > 0.0 else 0.0
        areaG = math.pi * R * R * ag
        perG = pG + width
        gG = 0.0
        if areaG > 0.0 and perG > 0.0:
            dh = 4.0 * areaG / perG
            re = P["rhoG"] * abs(uG) * dh / P["muG"]
            pr = P["muG"] * P["cG"] / P["kG"]
            gG = nu_of(re, pr) * P["kG"] / dh * pG
        return (gL + gG) / (math.pi * P["D"])
    # annular
    if not (a > 0.0):
        return hG
    if a >= 1.0:
        return hL
    ri = R * math.sqrt(ag)
    dc = 2.0 * ri
    gFilm = 2.0 * math.pi * P["kL"] / math.log(R / ri)
    re = P["rhoG"] * abs(uG) * dc / P["muG"]
    pr = P["muG"] * P["cG"] / P["kG"]
    gCore = nu_of(re, pr) * P["kG"] / dc * 2.0 * math.pi * ri
    gTot = 1.0 / (1.0 / gFilm + 1.0 / gCore)
    return gTot / (math.pi * P["D"])


P_BASE = dict(D=0.1, rhoL=1000.0, rhoG=20.0, muL=0.001, muG=1e-5,
              cL=4180.0, cG=2100.0, kL=0.6, kG=0.03)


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


def parse(stdout):
    frames = []
    headers = []
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and "htc" in tok:
            headers.append(line)
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "cells": {}, "map": {}})
        elif tok[0] == "cell" and frames:
            d = {"_raw": line}
            i = 2
            while i + 1 < len(tok):
                try:
                    d[tok[i]] = float(tok[i + 1])
                except ValueError:
                    pass
                i += 2
            frames[-1]["cells"][int(tok[1])] = d
        elif tok[0] == "htcMap" and frames:
            frames[-1]["map"][int(tok[1])] = (int(tok[3]), int(tok[5]))
    return frames, headers


def htc_tokens(stdout):
    out = {}
    cur = None
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            cur = tok[1]
            out[cur] = {}
        elif tok[0] == "cell" and cur is not None:
            m = re.search(r" htc ([^ ]+)", line)
            out[cur][int(tok[1])] = m.group(1) if m else None
    return out


# ---- Part A/B/C: three arms ----------------------------------------------
ARMS = [
    ("caseStrat", CASES[0], 0, 1, "stratified"),
    ("caseSlug", CASES[1], 2, 0, "mixed"),
    ("caseAnn", CASES[2], 1, 2, "annular"),
    ("caseBubble", CASES[3], 3, 0, "mixed"),
]
EXPECTED = {}
for nm, path, exp_reg, exp_pat, twin_pat in ARMS:
    out, text = run_file(path)
    frames, headers = parse(out)
    check(len(frames) == 4, "%s: 4 report frames (got %d)" % (nm, len(frames)))
    check(any("twoFluid thermal htc pattern: map (mukherjeeBrill)"
              " surfaceTension 0.01" in h for h in headers),
          "%s: setup echoes pattern map and surfaceTension" % nm)
    ncell = 4
    worst_h = 0.0
    worst_T = 0.0
    for fi, fr in enumerate(frames):
        if fi == 0:
            continue  # t = 0: no thermal step yet, htc/map still zero
        check(len(fr["cells"]) == ncell,
              "%s t=%g: %d cell rows" % (nm, fr["t"], len(fr["cells"])))
        check(len(fr["map"]) == ncell,
              "%s t=%g: %d htcMap rows" % (nm, fr["t"], len(fr["map"])))
        for i in range(ncell):
            c = fr["cells"][i]
            v = fr["map"].get(i)
            r = mb_regime(c["vsl"], c["vsg"])
            fp = film_of_regime(r)
            check(v == (r, fp),
                  "%s t=%g cell %d: htcMap %s vs MB(%g, %g)=(%d,%d)"
                  % (nm, fr["t"], i, v, c["vsl"], c["vsg"], r, fp))
            check((r, fp) == (exp_reg, exp_pat),
                  "%s t=%g cell %d: expected arm (%d,%d) got (%d,%d)"
                  % (nm, fr["t"], i, exp_reg, exp_pat, r, fp))
            h = film(P_BASE, c["alpha"], c["vsl"], c["vsg"], fp)
            worst_h = max(worst_h, rel(h, c["htc"]))
            worst_T = max(worst_T, rel(c["T"], 300.0))
    check(worst_h < 1e-8,
          "%s: film replay closes (worst htc rel %.3e)" % (nm, worst_h))
    check(worst_T < 1e-12,
          "%s: isothermal arm T = 300 (worst rel %.3e)" % (nm, worst_T))
    EXPECTED[nm] = frames[-1]["cells"][0]["htc"]
    # fixed-pattern twin: identical htc tokens every frame/cell
    twin = text.replace("pattern map; surfaceTension 0.01;",
                        "pattern %s;" % twin_pat)
    check(twin != text, "%s: twin rewrite applied" % nm)
    out_t, _ = run_text(twin, nm + "_twin")
    check(htc_tokens(out) == htc_tokens(out_t),
          "%s: map htc tokens equal the fixed `%s` twin every frame/cell"
          % (nm, twin_pat))
    check("htcMap" not in out_t and "pattern: map" not in out_t,
          "%s: fixed twin emits no map rows/log" % nm)

check(len(set(EXPECTED.values())) == 4,
      "three arms give three distinct htc values: %s"
      % ", ".join("%s=%.6g" % kv for kv in EXPECTED.items()))
check(EXPECTED["caseSlug"] > 10.0 * EXPECTED["caseStrat"]
      and EXPECTED["caseSlug"] > 10.0 * EXPECTED["caseAnn"]
      and EXPECTED["caseBubble"] > EXPECTED["caseStrat"],
      "mixed films far above both separated films (%.3g / %.3g vs %.3g / %.3g)"
      % (EXPECTED["caseSlug"], EXPECTED["caseBubble"],
         EXPECTED["caseStrat"], EXPECTED["caseAnn"]))
check(EXPECTED["caseAnn"] > EXPECTED["caseStrat"],
      "annular film above stratified at this holdup (%.4g > %.4g)"
      % (EXPECTED["caseAnn"], EXPECTED["caseStrat"]))
ok("four arms replay: strat=%.10g slug=%.10g ann=%.10g bubble=%.10g"
   % (EXPECTED["caseStrat"], EXPECTED["caseSlug"], EXPECTED["caseAnn"],
      EXPECTED["caseBubble"]))

# ---- Part E: `enabled no` stays inert ------------------------------------
with open(CASES[0], encoding="utf-8") as fh:
    strat_text = fh.read()
no_htc = re.sub(r"\s+htc \{ enabled yes;[^}]*\}\n", "\n", strat_text)
check("htc {" not in no_htc, "bare deck has no htc block")
out_bare, _ = run_text(no_htc, "bare")
off_text = strat_text.replace("enabled yes;", "enabled no;")
out_off, _ = run_text(off_text, "off")
check(out_off == out_bare,
      "enabled no with pattern map is byte-identical to the bare deck")
check("htcMap" not in out_off and not any(
    " htc " in l for l in out_off.splitlines() if l.startswith("[chflow] cell")),
      "enabled no emits neither htc nor htcMap columns")
ok("disabled map path stays inert")

# ---- Part E: refusals ----------------------------------------------------
refusals = [
    ("bad_word", "pattern flowMap;",
     "thermal htc pattern must be mixed, stratified, annular, boiling or"
     " condensation (got 'flowMap'); 'map' selects the per-cell"),
    ("map_no_sigma", "pattern map;", "needs 'surfaceTension'"),
    ("map_zero_sigma", "pattern map; surfaceTension 0;",
     "surfaceTension' must be positive and finite"),
    ("map_neg_sigma", "pattern map; surfaceTension -0.01;",
     "surfaceTension' must be positive and finite"),
    ("map_latent", "pattern map; surfaceTension 0.01; latentHeat 2e6;",
     "needs pattern boiling or condensation"),
    ("map_wallSuper", "pattern map; surfaceTension 0.01; wallSuperheat 8;",
     "needs pattern boiling or condensation"),
    ("map_subcool", "pattern map; surfaceTension 0.01; subcooling 8;",
     "needs pattern boiling or condensation"),
    ("map_contact", "pattern map; surfaceTension 0.01; contactCoefficient 0.013;",
     "needs pattern boiling or condensation"),
    ("map_prandtl", "pattern map; surfaceTension 0.01; prandtlExponent 1;",
     "needs pattern boiling or condensation"),
    ("mixed_sigma", "pattern mixed; surfaceTension 0.01;",
     "needs pattern boiling or condensation"),
]
for tag, repl, want in refusals:
    tx = strat_text.replace("pattern map; surfaceTension 0.01;", repl)
    check(tx != strat_text, "refusal %s: rewrite applied" % tag)
    out_r, rc_r = run_text(tx, tag, expect_zero=False)
    check(rc_r != 0 and want in out_r,
          "refusal %s: rc=%d contains %r" % (tag, rc_r, want))
ok("%d malformed map declarations refused" % len(refusals))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- MB flow-pattern map selects stratified/mixed/annular"
      " films per cell, htc replays from reported state, twins match token for"
      " token, disabled path inert, %d malformed declarations refused"
      % (NCHECK, len(refusals)))
