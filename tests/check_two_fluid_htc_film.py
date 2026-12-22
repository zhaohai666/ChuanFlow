#!/usr/bin/env python3
"""5.528 (HTFILM): flow-pattern wall film models (stratified / annular) in
the two-fluid thermal step (chflow-1d-twofluid).

usage: check_two_fluid_htc_film.py <exe> <caseStrat> <caseAnn> <caseMixed>

`thermal { htc { enabled yes; liquidConductivity kL; gasConductivity kG;
pattern stratified|annular; } }` replaces the 5.521 phase-weighted mixed law
with a separated-flow film model priced from the local holdup and velocities:

  stratified (smooth layers, liquid in the bottom circular segment):
      alpha = (theta - sin theta cos theta)/pi,  theta in [0,pi]
      h_L   = R (1 - cos theta),  P_L = 2 R theta,  P_G = 2 R (pi - theta),
      w_i   = 2 R sin theta,      A_G = pi R^2 (1 - alpha),
      D_hG  = 4 A_G / (P_G + w_i),
      g_L   = k_L P_L / h_L,      g_G = Nu(Re_G, Pr_G) k_G P_G / D_hG,
      h_mix = (g_L + g_G) / (pi D).
  annular (uniform liquid film around the wall, gas core inside):
      r_i = R sqrt(1 - alpha),  d_c = 2 r_i,
      g_film = 2 pi k_L / ln(R/r_i),  g_G = Nu(Re_G, Pr_G) k_G 2 pi r_i / d_c,
      h_mix  = (1 / (1/g_film + 1/g_G)) / (pi D).
Nu is the 5.521 Nusselt law (3.66 laminar, Gnielinski turbulent, linear
2300-3000 bridge). The outer wallHeatTransfer stays in series with h_mix pi D
and the implicit energy step is unchanged.

Part A (caseStrat.dict): stratified arm, reported htc re-derived cell by
cell and frame by frame; the implicit temperature solve and qWall replayed
from the reported state/faces; the mixed twin is byte-identical and the
stratified film sits far below the mixed coefficient.
Part B (caseAnn.dict): annular arm, same replay and comparison; annular and
stratified differ; both patterns are continuous with the mixed law at
alpha = 0 (all gas) and alpha = 1 (all liquid).
Part C: `pattern mixed` and the deleted key are byte-identical; the pattern
key is inert when `enabled no` (off twin byte-identical with and without it).
Part D: malformed pattern words / unknown keys are refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
EXE, CASE_STRAT, CASE_ANN, CASE_MIXED = [os.path.abspath(a)
                                         for a in sys.argv[1:5]]
TMP = tempfile.mkdtemp(prefix="chflow-htfilm-")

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


# ---- independent correlation set / replay ---------------------------------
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


def film(P, a, vsl, vsg, pattern):
    """Internal film coefficient h_mix (W/(m2 K)) for the declared pattern."""
    a = min(max(a, 0.0), 1.0)
    ag = 1.0 - a
    uL = vsl / a if a > 1e-12 else 0.0
    uG = vsg / ag if ag > 1e-12 else 0.0
    reL = P["rhoL"] * abs(uL) * P["D"] / P["muL"]
    reG = P["rhoG"] * abs(uG) * P["D"] / P["muG"]
    prL = P["muL"] * P["cL"] / P["kL"]
    prG = P["muG"] * P["cG"] / P["kG"]
    hL = nu_of(reL, prL) * P["kL"] / P["D"]
    hG = nu_of(reG, prG) * P["kG"] / P["D"]
    if pattern == "mixed":
        return a * hL + ag * hG
    D = P["D"]
    R = 0.5 * D
    kL = P["kL"]
    kG = P["kG"]
    if pattern == "stratified":
        if not (a > 0.0):
            return hG
        if a >= 1.0:
            return hL
        lo, hi = 0.0, math.pi
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if (mid - math.sin(mid) * math.cos(mid)) / math.pi < a:
                lo = mid
            else:
                hi = mid
        ang = 0.5 * (lo + hi)
        depth = R * (1.0 - math.cos(ang))
        pL = 2.0 * R * ang
        pG = 2.0 * R * (math.pi - ang)
        wi = 2.0 * R * math.sin(ang)
        gL = kL * pL / depth if depth > 0.0 else 0.0
        gG = 0.0
        aG = math.pi * R * R * ag
        perG = pG + wi
        if aG > 0.0 and perG > 0.0:
            dh = 4.0 * aG / perG
            re = P["rhoG"] * abs(uG) * dh / P["muG"]
            gG = nu_of(re, prG) * kG / dh * pG
        return (gL + gG) / (math.pi * D)
    if pattern == "annular":
        if not (a > 0.0):
            return hG
        if a >= 1.0:
            return hL
        ri = R * math.sqrt(ag)
        dc = 2.0 * ri
        gFilm = 2.0 * math.pi * kL / math.log(R / ri)
        re = P["rhoG"] * abs(uG) * dc / P["muG"]
        gCore = nu_of(re, prG) * kG / dc * 2.0 * math.pi * ri
        gTot = 1.0 / (1.0 / gFilm + 1.0 / gCore)
        return gTot / (math.pi * D)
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
    """Replay thermalStep from the reported state, faces and previous T."""
    N = P["N"]
    dx = P["L"] / N
    A = math.pi * P["D"] * P["D"] / 4.0
    dt = P["dt"]
    err = dict(T=0.0, H=0.0, Q=0.0, U=[])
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
        err["U"].append(us)
    return err


# ---- runner / parser -------------------------------------------------------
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
    out, rc = run_text(text, os.path.basename(path) + "_copy")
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


P = dict(D=0.1, L=2.0, N=4, dt=0.05, rhoL=1000.0, rhoG=20.0,
         muL=0.001, muG=1e-5, cL=4180.0, cG=2100.0,
         kL=0.6, kG=0.03, TW=280.0, TIN=300.0, TOUT=300.0, UOUT=1500.0)


def arm(name, path, pattern):
    """Run one arm and replay it against its own independent film model."""
    out, text = run_file(path)
    fr = parse(out)
    check(len(fr) == 6, "%s: six frames expected (t=0..0.25), got %d"
          % (name, len(fr)))
    check(all("htc" in c for row in fr for c in row["cells"]),
          "%s: every cell row carries the gated htc column" % name)
    check(all(c["htc"] == 0.0 for c in fr[0]["cells"]),
          "%s: t=0 frame precedes the first step and reports htc 0" % name)
    check(all(len(row["faces"]) == 5 for row in fr[1:]),
          "%s: face flux rows ride the htc report" % name)
    fid = 0.0
    for row in fr[1:]:
        for j, (F, G) in row["faces"].items():
            fid = max(fid, abs(F + G - row["vm"]))
    check(fid < 1e-8, "%s: F + G = vM on every face (max dev %.3e)"
          % (name, fid))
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
    # per-cell/per-frame explicit match listing the worst deviation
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


print("Part A: stratified film (caseStrat)")
outS, textS, frS = arm("stratified", CASE_STRAT, "stratified")
mix_of_S = [[film(P, c["alpha"], c["vsl"], c["vsg"], "mixed")
             for c in row["cells"]] for row in frS[1:]]
ratioS = [c["htc"] / m for row, mm in zip(frS[1:], mix_of_S)
          for c, m in zip(row["cells"], mm)]
check(max(ratioS) < 0.2,
      "A: stratified film far below the mixed law (max htc/mixed %.4f)"
      % max(ratioS))
hs = [c["htc"] for row in frS[1:] for c in row["cells"]]
check(min(hs) > 20.0 and max(hs) < 200.0,
      "A: stratified htc in the film-conduction band (%.2f..%.2f)"
      % (min(hs), max(hs)))
check(max(hs) / min(hs) > 1.1,
      "A: stratified htc varies with the holdup front (max/min %.3f)"
      % (max(hs) / min(hs)))
# deeper liquid layer -> lower wall coefficient in the same frame
row1 = frS[1]["cells"]
by_alpha = sorted(row1, key=lambda c: c["alpha"])
check(all(by_alpha[i]["htc"] >= by_alpha[i + 1]["htc"] - 1e-9
          for i in range(len(by_alpha) - 1)),
      "A: deeper liquid gives a lower stratified htc in one frame")
ok("Part A complete")

print("Part B: annular film (caseAnn)")
outA, textA, frA = arm("annular", CASE_ANN, "annular")
mix_of_A = [[film(P, c["alpha"], c["vsl"], c["vsg"], "mixed")
             for c in row["cells"]] for row in frA[1:]]
ratioA = [c["htc"] / m for row, mm in zip(frA[1:], mix_of_A)
          for c, m in zip(row["cells"], mm)]
check(max(ratioA) < 0.2,
      "B: annular film far below the mixed law (max htc/mixed %.4f)"
      % max(ratioA))
ha = [c["htc"] for row in frA[1:] for c in row["cells"]]
check(min(ha) > 5.0 and max(ha) < 200.0,
      "B: annular htc in the film-core band (%.2f..%.2f)"
      % (min(ha), max(ha)))
check(max(ha) / min(ha) > 1.1,
      "B: annular htc varies with the holdup front (max/min %.3f)"
      % (max(ha) / min(ha)))
check(all(a > 1.8 * b for a, b in zip(hs, ha)),
      "B: stratified and annular readings differ (min ratio %.3f)"
      % min(a / b for a, b in zip(hs, ha)))
ok("Part B complete")

# limit continuity at alpha = 0 (all gas) and alpha = 1 (all liquid)
for a_end in (0.0, 1.0):
    for pat in ("stratified", "annular"):
        mixe = film(P, a_end, 0.352, 0.648, "mixed")
        val = film(P, a_end, 0.352, 0.648, pat)
        check(rel(val, mixe) < 1e-12,
              "limits: %s at alpha=%.0f equals the mixed limit (rel %.2e)"
              % (pat, a_end, rel(val, mixe)))
ok("limits: both patterns match the mixed law at alpha = 0 and 1")

print("Part C: gated twins")
STRAT_LINE = "gasConductivity 0.03; pattern stratified;"
ANN_LINE = "gasConductivity 0.03; pattern annular;"
check(STRAT_LINE in textS and ANN_LINE in textA,
      "C: the htc lines carry the declared patterns")
no_pat = must_replace(textS, STRAT_LINE, "gasConductivity 0.03;", "no_pat")
mix_pat = must_replace(textS, STRAT_LINE,
                       "gasConductivity 0.03; pattern mixed;", "mix_pat")
out_np, _ = run_text(no_pat, "strat_nopat")
out_mp, _ = run_text(mix_pat, "strat_mixpat")
check(out_mp == out_np,
      "C: `pattern mixed` is byte-identical to the deleted pattern key")
check(outS != out_np,
      "C: `pattern stratified` moves the reported output")
off_pat = must_replace(textS, "enabled yes", "enabled no", "off_pat")
off_nopat = must_replace(no_pat, "enabled yes", "enabled no", "off_nopat")
out_op, _ = run_text(off_pat, "strat_offpat")
out_on, _ = run_text(off_nopat, "strat_offnopat")
check(out_op == out_on,
      "C: pattern is inert when htc enabled no (off twins byte-identical)")
no_pa = must_replace(textA, ANN_LINE, "gasConductivity 0.03;", "no_pa")
out_npa, _ = run_text(no_pa, "ann_nopat")
out_npam, _ = run_text(must_replace(textA, ANN_LINE,
                                    "gasConductivity 0.03; pattern mixed;",
                                    "mix_pa"),
                       "ann_mixpat")
check(out_npam == out_npa,
      "C: annular arm's `pattern mixed` twin is byte-identical too")
check(outA != out_npa, "C: `pattern annular` moves the reported output")
ok("Part C complete")

print("Part D: refusals")
refuse = must_replace(textS, STRAT_LINE,
                      "gasConductivity 0.03; pattern wavy;", "badword")
out_r, rc_r = run_text(refuse, "badword", expect_zero=False)
check(rc_r != 0 and "thermal htc pattern must be mixed, stratified,"
      " annular, boiling or condensation (got 'wavy')" in out_r,
      "D: unknown pattern word refused")
refuse2 = must_replace(textS, STRAT_LINE,
                       "gasConductivity 0.03; pattern 7;", "badnum")
out_r2, rc_r2 = run_text(refuse2, "badnum", expect_zero=False)
check(rc_r2 != 0 and "thermal htc pattern must be mixed, stratified,"
      " annular, boiling or condensation (got '7')" in out_r2,
      "D: numeric pattern token refused")
refuse3 = must_replace(textS, STRAT_LINE, STRAT_LINE + " flavour 1;",
                       "badkey")
out_r3, rc_r3 = run_text(refuse3, "badkey", expect_zero=False)
check(rc_r3 != 0 and "thermal htc declares unknown key 'flavour'"
      in out_r3, "D: unknown htc key refused")
refuse4 = must_replace(off_pat, "pattern stratified;", "pattern wavy;",
                       "offbad")
out_r4, rc_r4 = run_text(refuse4, "offbad", expect_zero=False)
check(rc_r4 != 0 and "got 'wavy'" in out_r4,
      "D: bad pattern refused even with enabled no")
ok("Part D complete")

# ---- summary ----------------------------------------------------------------
if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nALL CHECKS PASSED (%d checks)" % NCHECK)
