#!/usr/bin/env python3
"""5.521 (HTC): flow-regime wall film coefficient in the two-fluid thermal
step (chflow-1d-twofluid).

usage: check_two_fluid_htc.py <exe> <caseTurb> <caseLaminar> <caseBridge>
       <caseFormation>

With `thermal { htc { enabled yes; liquidConductivity kL; gasConductivity kG; } }`
the section's internal film coefficient is computed from its own two-phase
state instead of taking the declared overall wallHeatTransfer alone:
  h_mix = alpha hL + (1-alpha) hG,  h_p = Nu(Re_p, Pr_p) k_p / D,
  Re_p = rho_p |u_p| D / mu_p,     Pr_p = mu_p c_p / k_p,
with each phase's centre velocity u_p = vsl/alpha or vsg/(1-alpha) (the
superficial flux over the phase volume share), the cell's liquid/gas density
and the active viscosity closures. Nu is the fully developed laminar
constant-wall-temperature 3.66 for Re <= 2300 (Shah & London 1978;
Incropera & DeWitt ch. 8; Cengel ch. 8), the Gnielinski correlation for
Re >= 3000 (Gnielinski, Int. Chem. Eng. 16 (1976) 359; Incropera & DeWitt;
Cengel), and a linear bridge across 2300 < Re < 3000. The wall exchange per
unit length is the series resistance of the internal film g_film = h_mix pi D
and the declared outer conductance wallHeatTransfer (W/(m K)); with
wallHeatTransfer = 0 the film alone conducts (a text-book series resistance,
Incropera & DeWitt ch. 3). Absent the block - or with `enabled no` - every
standing thermal output stays byte-identical (the checker compares the
disabled twin against the block deleted, byte for byte).

Part A (caseTurb.dict): turbulent two-phase line with a holdup front and
Wallis slip. Every step's implicit Euler temperature solve, reported htc and
qWall are replayed from the reported state/face fluxes; the disabled and
bare twins are byte-identical and the constant-wall twin moves qWall by >50%.
Part B (caseLaminar.dict): both phases below Re = 2300; the reported htc
equals the closed-form 3.66 (alpha kL + (1-alpha) kG)/D, the replay closes,
and a wallHeatTransfer 0 twin prices the film alone with the same htc.
Part C (caseBridge.dict): liquid Re stays in the 2300-3000 bridge while the
gas is turbulent; htc matches the bridge formula, is separated from both the
pure laminar and pure Gnielinski readings, and varies with the migrating
holdup.
Part D (caseFormation.dict): the same film drives the radial formation step;
htc stays the laminar value, qIntake = -qWall and qIntake = qStore + qFar
close, and the disabled twin raises the intake more than 2x.
Part E: malformed or out-of-scope declarations are refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_TURB, CASE_LAM, CASE_BRIDGE, CASE_FORM = [
    os.path.abspath(a) for a in sys.argv[1:6]]
TMP = tempfile.mkdtemp(prefix="chflow-htc-")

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
def nu_lam():
    return 3.66


def nu_turb(re, pr):
    lr = 0.79 * math.log(re) - 1.64
    f = 1.0 / (lr * lr)
    return ((f / 8.0) * (re - 1000.0) * pr
            / (1.0 + 12.7 * math.sqrt(f / 8.0)
               * (pr ** (2.0 / 3.0) - 1.0)))


def nu_of(re, pr):
    if not (re > 0.0) or not (pr > 0.0):
        return nu_lam()
    if re <= 2300.0:
        return nu_lam()
    if re >= 3000.0:
        return nu_turb(re, pr)
    return nu_lam() + (re - 2300.0) / 700.0 * (nu_turb(3000.0, pr)
                                              - nu_lam())


def film(P, a, vsl, vsg):
    """Internal film coefficient and the diagnostics behind it."""
    a = min(max(a, 0.0), 1.0)
    uL = vsl / a if a > 1e-12 else 0.0
    ag = 1.0 - a
    uG = vsg / ag if ag > 1e-12 else 0.0
    reL = P["rhoL"] * abs(uL) * P["D"] / P["muL"]
    reG = P["rhoG"] * abs(uG) * P["D"] / P["muG"]
    prL = P["muL"] * P["cL"] / P["kL"]
    prG = P["muG"] * P["cG"] / P["kG"]
    hL = nu_of(reL, prL) * P["kL"] / P["D"]
    hG = nu_of(reG, prG) * P["kG"] / P["D"]
    return a * hL + (1.0 - a) * hG, reL, reG, prL, prG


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


def replay(frames, P, mode="series", state_frames=None):
    """Replay thermalStep from the reported state, faces and previous T.

    state_frames lets a twin that does not print face fluxes borrow the
    identical transport state (alpha / superficial velocities / faces) from
    its sibling; its own T and qWall are still the targets compared.
    """
    if state_frames is None:
        state_frames = frames
    N = P["N"]
    dx = P["L"] / N
    A = math.pi * P["D"] * P["D"] / 4.0
    dt = P["dt"]
    err = dict(T=0.0, H=0.0, Q=0.0, U=[])
    for k in range(1, len(frames)):
        fr = frames[k]
        st = state_frames[k]
        prev = frames[k - 1]
        mat = [[0.0] * N for _ in range(N)]
        rhs = [0.0] * N
        us = []
        for i in range(N):
            c = st["cells"][i]
            a = c["alpha"]
            h, _, _, _, _ = film(P, a, c["vsl"], c["vsg"])
            if mode == "constant":
                U = P["UOUT"]
            elif mode == "film":
                U = u_series(P, h, 0.0)
            else:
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
            F, G = st["faces"][j]
            face(j, F, A * P["rhoL"] * P["cL"] * abs(F))
            face(j, G, A * P["rhoG"] * P["cG"] * abs(G))
        lo = [mat[i][i - 1] if i > 0 else 0.0 for i in range(N)]
        di = [mat[i][i] for i in range(N)]
        up = [mat[i][i + 1] if i < N - 1 else 0.0 for i in range(N)]
        Tnew = tridiag(lo, di, up, rhs)
        for i in range(N):
            c = fr["cells"][i]
            err["T"] = max(err["T"], rel(Tnew[i], c["T"]))
            if "htc" in c:
                h, _, _, _, _ = film(P, c["alpha"], c["vsl"], c["vsg"])
                err["H"] = max(err["H"], rel(h, c["htc"]))
        q = sum(us[i] * dx * (P["TW"] - Tnew[i]) for i in range(N))
        if fr["qwall"] is not None and abs(fr["qwall"]) > 1e-12:
            err["Q"] = max(err["Q"], rel(q, fr["qwall"]))
        err["U"].append(us)
    return err


# ---- runner / parser -------------------------------------------------------
def run(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s\n%s"
                         % (tag, r.returncode, r.stdout[-800:],
                            r.stderr[-800:]))
    return r.stdout, r.stderr, r.returncode


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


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
                           "faces": {}, "qwall": None, "qinlet": None})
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
            frames[-1]["qinlet"] = d.get("qInlet")
        elif tok[0] == "formation:":
            frames[-1]["formation"] = pairs(tok[1:])
    return frames


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


HTC_LINE = ("    htc { enabled yes; liquidConductivity 0.6;"
            " gasConductivity 0.03; }\n")


def bare_of(text, tag):
    return must_replace(text, HTC_LINE, "", tag)


def off_of(text, tag):
    return must_replace(text, "enabled yes", "enabled no", tag)


# deck parameters transcribed from the four dicts
P_TURB = dict(D=0.1, L=2.0, N=4, dt=0.05, rhoL=1000.0, rhoG=20.0,
              muL=0.001, muG=1e-5, cL=4180.0, cG=2100.0,
              kL=0.6, kG=0.03, TW=280.0, TIN=300.0, TOUT=300.0, UOUT=1500.0)
P_LAM = dict(P_TURB, dt=5.0, UOUT=50.0)
P_BRIDGE = dict(P_TURB, dt=5.0, UOUT=50.0)
P_FORM = dict(P_TURB, dt=5.0, UOUT=50.0)

# ---- Part A: turbulent line with holdup front ------------------------------
print("Part A: turbulent two-phase film (caseTurb)")
TEXT_T = open(CASE_TURB, encoding="utf-8").read()
outT = run_file(CASE_TURB)
frT = parse(outT)
check(len(frT) == 6, "A: six frames expected (t=0..0.25), got %d" % len(frT))
check(all("htc" in c for fr in frT for c in fr["cells"]),
      "A: every cell row carries the gated htc column")
check(all(abs(c["htc"]) == 0.0 for c in frT[0]["cells"]),
      "A: t=0 frame precedes the first step and reports htc 0")
check(all(len(fr["faces"]) == 5 for fr in frT[1:]),
      "A: face flux rows ride the htc report")
fid = 0.0
for fr in frT[1:]:
    for j, (F, G) in fr["faces"].items():
        fid = max(fid, abs(F + G - fr["vm"]))
check(fid < 1e-8, "A: F + G = vM on every face (max dev %.3e)" % fid)
alphas = [c["alpha"] for fr in frT for c in fr["cells"]]
spread = max(alphas) - min(alphas)
check(spread > 0.2, "A: holdup front keeps alpha varying (spread %.4f)"
      % spread)
re_min = 1e30
htc_min = 1e30
for fr in frT[1:]:
    for c in fr["cells"]:
        h, reL, reG, _, _ = film(P_TURB, c["alpha"], c["vsl"], c["vsg"])
        re_min = min(re_min, reL, reG)
        htc_min = min(htc_min, c["htc"])
        check(rel(h, c["htc"]) < 1e-8,
              "A: reported htc matches the turbulent film at t=%g cell %d"
              % (fr["t"], c["_i"]))
check(re_min > 3000.0, "A: both phases in the turbulent branch (min Re %.1f)"
      % re_min)
check(htc_min > 1000.0, "A: turbulent film stays above 1000 W/(m2 K) (min"
      " %.3f)" % htc_min)
erT = replay(frT, P_TURB, "series")
check(erT["T"] < 1e-8, "A: implicit temperature replay closes (max rel %.3e)"
      % erT["T"])
check(erT["H"] < 1e-8, "A: htc replay closes (max rel %.3e)" % erT["H"])
check(erT["Q"] < 1e-8, "A: qWall replay closes (max rel %.3e)" % erT["Q"])
# the outer wallHeatTransfer really is in series: U' < min(g_film, UOUT)
U_series_ok = True
for k, us in enumerate(erT["U"], start=1):
    for i, U in enumerate(us):
        c = frT[k]["cells"][i]
        g = c["htc"] * math.pi * P_TURB["D"]
        if not (0.0 < U < min(g, P_TURB["UOUT"])):
            U_series_ok = False
check(U_series_ok, "A: series conductance sits below film and outer values")
# twins: enabled no equals the block deleted byte for byte
txt_off = off_of(TEXT_T, "T")
txt_bare = bare_of(TEXT_T, "T")
out_off_t, _, _ = run(txt_off, "turbOff")
out_bare_t, _, _ = run(txt_bare, "turbBare")
check(out_off_t == out_bare_t,
      "A: 'enabled no' output is byte-identical to the deleted block")
check(" htc " not in "".join(l for l in out_off_t.splitlines()
                            if "[chflow] cell " in l),
      "A: disabled twin emits no htc column")
frT_off = parse(out_off_t)
check(len(frT_off) == len(frT), "A: disabled twin has the same frame count")
nonT = 0.0
for fa, fb in zip(frT, frT_off):
    for ca, cb in zip(fa["cells"], fb["cells"]):
        for key in ("alpha", "vsl", "vsg"):
            nonT = max(nonT, abs(ca[key] - cb[key]))
check(nonT < 1e-12,
      "A: thermal twin leaves holdup/superficial state untouched (max %.3e)"
      % nonT)
dT = abs(frT[-1]["cells"][0]["T"] - frT_off[-1]["cells"][0]["T"])
check(dT > 0.1, "A: htc moves the outlet temperature (delta %.4f K)" % dT)
qrel = rel(frT[-1]["qwall"], frT_off[-1]["qwall"])
check(qrel > 0.5, "A: htc moves qWall by >50%% (rel %.4f)" % qrel)
erOff = replay(frT_off, P_TURB, "constant", state_frames=frT)
check(erOff["Q"] < 1e-8,
      "A: disabled twin prices the declared wallHeatTransfer verbatim"
      " (max rel %.3e)" % erOff["Q"])
ok("Part A complete")

# ---- Part B: laminar line ---------------------------------------------------
print("Part B: laminar film and pure-film twin (caseLaminar)")
TEXT_L = open(CASE_LAM, encoding="utf-8").read()
outL = run_file(CASE_LAM)
frL = parse(outL)
check(len(frL) == 11, "B: eleven frames expected, got %d" % len(frL))
h_lam = 3.66 * (0.5 * P_LAM["kL"] + 0.5 * P_LAM["kG"]) / P_LAM["D"]
htc_dev = 0.0
re_max = 0.0
for fr in frL[1:]:
    for c in fr["cells"]:
        h, reL, reG, _, _ = film(P_LAM, c["alpha"], c["vsl"], c["vsg"])
        re_max = max(re_max, reL, reG)
        htc_dev = max(htc_dev, rel(c["htc"], h_lam))
        check(abs(c["alpha"] - 0.5) < 1e-9,
              "B: laminar line keeps alpha 0.5 at t=%g" % fr["t"])
check(re_max < 2300.0, "B: both phase Reynolds numbers below 2300 (max %.1f)"
      % re_max)
check(htc_dev < 1e-10, "B: reported htc equals 3.66 (alpha kL + (1-alpha)"
      " kG)/D (max rel %.3e)" % htc_dev)
h_vals = [c["htc"] for fr in frL[1:] for c in fr["cells"]]
h_spread = max(h_vals) / max(min(h_vals), 1e-30)
check(h_spread < 1.0 + 1e-9,
      "B: laminar htc is constant across the run (ratio %.12f)" % h_spread)
# laminar reading is far from the turbulent branch at the bridge start
prL = P_LAM["muL"] * P_LAM["cL"] / P_LAM["kL"]
sep = abs(3.66 - nu_turb(3000.0, prL)) / nu_turb(3000.0, prL)
check(sep > 0.5, "B: laminar Nu is separated from a turbulent reading (>50%%)")
erL = replay(frL, P_LAM, "series")
check(erL["T"] < 1e-8, "B: laminar temperature replay closes (max rel %.3e)"
      % erL["T"])
check(erL["H"] < 1e-8, "B: laminar htc replay closes (max rel %.3e)"
      % erL["H"])
check(erL["Q"] < 1e-8, "B: laminar qWall replay closes (max rel %.3e)"
      % erL["Q"])
outL_off, _, _ = run(off_of(TEXT_L, "L"), "lamOff")
frL_off = parse(outL_off)
qrelL = rel(frL[-1]["qwall"], frL_off[-1]["qwall"])
check(qrelL > 0.5, "B: disabled twin moves laminar qWall by >50%% (rel %.4f)"
      % qrelL)
check(abs(frL[-1]["cells"][0]["T"] - frL_off[-1]["cells"][0]["T"]) > 0.2,
      "B: disabled twin leaves the laminar temperature clearly higher")
# pure-film variant: wallHeatTransfer 0 -> U' = h_mix pi D; same htc
txt_film = must_replace(TEXT_L, "wallHeatTransfer 50;", "wallHeatTransfer 0;",
                        "film")
out_film, _, _ = run(txt_film, "lamFilm")
fr_film = parse(out_film)
erF = replay(fr_film, P_LAM, "film")
check(erF["T"] < 1e-8, "B: pure-film temperature replay closes (max rel %.3e)"
      % erF["T"])
check(erF["Q"] < 1e-8, "B: pure-film qWall replay closes (max rel %.3e)"
      % erF["Q"])
same_h = 0.0
for fa, fb in zip(frL, fr_film):
    for ca, cb in zip(fa["cells"], fb["cells"]):
        same_h = max(same_h, rel(cb["htc"], ca["htc"]))
check(same_h < 1e-10,
      "B: wallHeatTransfer does not enter the film coefficient (max rel %.3e)"
      % same_h)
qratio = abs(fr_film[-1]["qwall"]) / abs(frL[-1]["qwall"])
check(qratio > 1.05, "B: the film alone conducts more than the series twin"
      " (ratio %.4f)" % qratio)
check(run(off_of(txt_film, "filmOff"), "lamFilmOff")[0]
      == run(bare_of(txt_film, "lamFilmBare"), "lamFilmBare")[0],
      "B: pure-film deck 'enabled no' equals its bare twin byte for byte")
ok("Part B complete")

# ---- Part C: transition bridge ---------------------------------------------
print("Part C: transition bridge film (caseBridge)")
TEXT_B = open(CASE_BRIDGE, encoding="utf-8").read()
outB = run_file(CASE_BRIDGE)
frB = parse(outB)
check(len(frB) == 11, "C: eleven frames expected, got %d" % len(frB))
reL_min, reL_max, reG_min = 1e30, 0.0, 1e30
dev_b = 0.0
sep_lam = 0.0
sep_turb = 0.0
htcs = []
alphas_b = []
for fr in frB[1:]:
    for c in fr["cells"]:
        h, reL, reG, prL, _ = film(P_BRIDGE, c["alpha"], c["vsl"],
                                   c["vsg"])
        reL_min = min(reL_min, reL)
        reL_max = max(reL_max, reL)
        reG_min = min(reG_min, reG)
        dev_b = max(dev_b, rel(c["htc"], h))
        htcs.append(c["htc"])
        alphas_b.append(c["alpha"])
        # pure-law readings at the same state for separation
        uL = c["vsl"] / c["alpha"] if c["alpha"] > 1e-12 else 0.0
        uG = c["vsg"] / (1.0 - c["alpha"]) \
            if (1.0 - c["alpha"]) > 1e-12 else 0.0
        hlam = (c["alpha"] * 3.66 * P_BRIDGE["kL"] / P_BRIDGE["D"]
                + (1.0 - c["alpha"]) * 3.66 * P_BRIDGE["kG"] / P_BRIDGE["D"])
        prG = P_BRIDGE["muG"] * P_BRIDGE["cG"] / P_BRIDGE["kG"]
        ht = (c["alpha"] * nu_turb(reL, prL) * P_BRIDGE["kL"]
              / P_BRIDGE["D"]
              + (1.0 - c["alpha"]) * nu_turb(reG, prG) * P_BRIDGE["kG"]
              / P_BRIDGE["D"])
        sep_lam = max(sep_lam, abs(c["htc"] - hlam) / hlam)
        sep_turb = max(sep_turb, abs(c["htc"] - ht) / ht)
check(reL_min > 2300.0 and reL_max < 3000.0,
      "C: liquid Re stays inside the bridge (%.1f..%.1f)" % (reL_min, reL_max))
check(reG_min > 3000.0, "C: gas Re stays turbulent (min %.1f)" % reG_min)
check(dev_b < 1e-8, "C: reported htc matches the bridge formula (max rel"
      " %.3e)" % dev_b)
check(sep_lam > 0.3, "C: bridge film is separated from the pure laminar"
      " reading (>30%%, max %.3f)" % sep_lam)
check(sep_turb > 0.3, "C: bridge film is separated from the pure Gnielinski"
      " reading (>30%%, max %.3f)" % sep_turb)
check(max(htcs) / min(htcs) > 1.2,
      "C: the migrating holdup moves the film (ratio %.3f)"
      % (max(htcs) / min(htcs)))
check(max(alphas_b) - min(alphas_b) > 0.2,
      "C: holdup migrates from 0.5 toward 0.8 (spread %.3f)"
      % (max(alphas_b) - min(alphas_b)))
erB = replay(frB, P_BRIDGE, "series")
check(erB["T"] < 1e-8, "C: bridge temperature replay closes (max rel %.3e)"
      % erB["T"])
check(erB["H"] < 1e-8, "C: bridge htc replay closes (max rel %.3e)"
      % erB["H"])
check(erB["Q"] < 1e-8, "C: bridge qWall replay closes (max rel %.3e)"
      % erB["Q"])
outB_off, _, _ = run(off_of(TEXT_B, "B"), "bridgeOff")
frB_off = parse(outB_off)
check(rel(frB[-1]["qwall"], frB_off[-1]["qwall"]) > 0.5,
      "C: disabled twin moves bridge qWall by >50%")
ok("Part C complete")

# ---- Part D: formation coupling --------------------------------------------
print("Part D: film driving the radial formation step (caseFormation)")
TEXT_F = open(CASE_FORM, encoding="utf-8").read()
outF = run_file(CASE_FORM)
frF = parse(outF)
check(len(frF) == 11, "D: eleven frames expected, got %d" % len(frF))
hdevF = 0.0
for fr in frF[1:]:
    for c in fr["cells"]:
        h, _, _, _, _ = film(P_FORM, c["alpha"], c["vsl"], c["vsg"])
        hdevF = max(hdevF, rel(h, c["htc"]))
check(hdevF < 1e-10, "D: formation case reports the laminar film (max rel"
      " %.3e)" % hdevF)
bal_dev = 0.0
rock_dev = 0.0
for fr in frF[1:]:
    fo = fr["formation"]
    qw, qi = fr["qwall"], fo["qIntake"]
    bal_dev = max(bal_dev, abs(qi + qw) / max(abs(qi), 1e-30))
    rock_dev = max(rock_dev,
                   abs(fo["qIntake"] - fo["qStore"] - fo["qFar"])
                   / max(abs(fo["qIntake"]), 1e-30))
check(bal_dev < 1e-8, "D: qIntake = -qWall on every frame (max rel %.3e)"
      % bal_dev)
check(rock_dev < 1e-8, "D: qIntake = qStore + qFar on every frame (max rel"
      " %.3e)" % rock_dev)
outF_off, _, _ = run(off_of(TEXT_F, "F"), "formOff")
frF_off = parse(outF_off)
qi_on = frF[-1]["formation"]["qIntake"]
qi_off = frF_off[-1]["formation"]["qIntake"]
check(abs(qi_off) > 2.0 * abs(qi_on),
      "D: disabled twin lifts the formation intake >2x (%.3f vs %.3f W)"
      % (qi_off, qi_on))
check(all(" htc " not in l for l in outF_off.splitlines()
          if "[chflow] cell " in l),
      "D: disabled formation twin emits no htc column")
ok("Part D complete")

# ---- Part E: refusals -------------------------------------------------------
print("Part E: refusals")


def refuses(mutated, needle, tag):
    out, err, rc = run(mutated, tag, expect_zero=False)
    text = out + err
    check(rc != 0 and needle in text,
          "E: %s refused loudly with %r" % (tag, needle))


refuses(must_replace(TEXT_T, " gasConductivity 0.03;", "", "E_missing"),
        "missing required key 'gasConductivity'", "E_missing")
refuses(must_replace(TEXT_T, "liquidConductivity 0.6",
                     "liquidConductivity -0.6", "E_neg"),
        "thermal htc needs positive liquidConductivity and gasConductivity",
        "E_neg")
refuses(must_replace(TEXT_T, "gasConductivity 0.03",
                     "gasConductivity 0", "E_zero"),
        "thermal htc needs positive liquidConductivity and gasConductivity",
        "E_zero")
refuses(must_replace(TEXT_T, "liquidConductivity 0.6;",
                     "liquidConductivity 0.6; foo 1;", "E_unknown"),
        "thermal htc declares unknown key 'foo'", "E_unknown")
refuses(must_replace(TEXT_T, "enabled yes", "enabled maybe", "E_word"),
        "thermal htc enabled must be yes or no", "E_word")
refuses(must_replace(TEXT_T, "wallHeatTransfer 1500;",
                     "wallHeatTransfer -1500;", "E_negU"),
        "negative wallHeatTransfer", "E_negU")
ok("Part E complete")

# ---- summary ----------------------------------------------------------------
if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nALL CHECKS PASSED (%d checks)" % NCHECK)
