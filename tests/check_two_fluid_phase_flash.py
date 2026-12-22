#!/usr/bin/env python3
"""5.568 (PHASEFLASH): multicomponent wall phase-change thresholds from the
5.517 flash route inside `thermal { phaseThermal { ... } }`.

`phaseThermal { saturationFlash true; }` requires `composition{ eos
pengRobinson; }` and a fixedPressure anchor. Per cell and step the checker
re-derives the Peng-Robinson TP flash (cf::pvt::tpFlash mirror, pure stdlib)
at the cell pressure of nodePressure() and bisects the single-phase labels:

  T_bubble: first T where the flash leaves the single-phase liquid region,
  T_dew:    first T where it enters the single-phase vapour region.

Wall 360 K (caseBoil.dict) boils above T_bubble; wall 120 K (caseCond.dict)
condenses below T_dew. The checker replays T_bubble/T_dew from the reported
composition/node pressures, replays gam/qpc/alpha cell by cell and frame by
frame from the reported alpha, phase density and thresholds, compares the
fixed `saturationTemperature 250` twin (different superheat), keeps
`saturationFlash false` byte-identical to that constant twin, and pins the
loud refusals.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE_BOIL, CASE_COND = [os.path.abspath(a) for a in sys.argv[1:4]]
TMP = tempfile.mkdtemp(prefix="chflow-phaseflash-")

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


# ---------------------------------------------------------------- PR kernel --
R = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
SQRT2 = 1.4142135623730951
COMP = {
    "methane": (16.043e-3, 190.564, 45.992e5, 0.0115),
    "propane": (44.097e-3, 369.834, 42.477e5, 0.1523),
    "nHexane": (86.178e-3, 507.600, 30.250e5, 0.3013),
}

FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def wilsonK(c, T, p):
    mw, tc, pc, w = c
    return pc / p * math.exp(5.373 * (1.0 + w) * (1.0 - tc / T))


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [math.cbrt(-q / 2.0 + s) + math.cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def normalize(v):
    s = sum(v)
    if s <= 0.0:
        raise RuntimeError("zero composition")
    return [q / s for q in v]


def pr_params(names, x, T):
    n = len(names)
    aI, bI = [], []
    aij = [[0.0] * n for _ in range(n)]
    RT = R * T
    for nm in names:
        mw, tc, pc, w = COMP[nm]
        k = pr76_kappa(w)
        alpha = (1.0 + k * (1.0 - math.sqrt(T / tc))) ** 2
        rtc = R * tc
        aI.append(OMEGA_A * rtc * rtc / pc * alpha)
        bI.append(OMEGA_B * rtc / pc)
    a_mix = b_mix = 0.0
    for i in range(n):
        b_mix += x[i] * bI[i]
        for j in range(n):
            aij[i][j] = math.sqrt(aI[i] * aI[j])
            a_mix += x[i] * x[j] * aij[i][j]
    return dict(a=a_mix, b=b_mix, aI=aI, bI=bI, aij=aij, RT=RT)


def pr_state(names, x, T, p, pref):
    prm = pr_params(names, x, T)
    n = len(names)
    RT, a_mix, b_mix = prm["RT"], prm["a"], prm["b"]
    A = a_mix * p / (RT * RT)
    B = b_mix * p / RT
    roots = [z for z in cubic_real_roots(
        -(1.0 - B), A - 3.0 * B * B - 2.0 * B, -(A * B - B * B - B ** 3))
        if z > B * (1.0 + 1e-12)]
    if not roots:
        raise RuntimeError("PR cubic has no physical root")
    distinct = []
    for z in roots:
        if z not in distinct:
            distinct.append(z)
    log_base = 2.0 * SQRT2 * B

    def build(Z):
        vm = Z * RT / p
        log_term = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        ln_phi, gibbs = [], 0.0
        for i in range(n):
            sum_a = sum(x[j] * prm["aij"][i][j] for j in range(n))
            bi_b = prm["bI"][i] / b_mix
            lp = (bi_b * (Z - 1.0) - math.log(Z - B)
                  - A / log_base * (2.0 * sum_a / a_mix - bi_b) * log_term)
            ln_phi.append(lp)
            gibbs += x[i] * lp
        mw = sum(x[k] * COMP[names[k]][0] for k in range(n))
        return dict(Z=Z, Vm=vm, M=mw, rho=mw / vm, lnPhi=ln_phi,
                    gibbs=gibbs, vOverB=vm / b_mix)

    if pref == "Liquid":
        pick = min(distinct)
    elif pref == "Vapor":
        pick = max(distinct)
    else:
        pick = distinct[0]
        for z in distinct:
            if build(z)["gibbs"] < build(pick)["gibbs"]:
                pick = z
    return build(pick)


def rr_residue(z, K, beta):
    return sum(zi * (ki - 1.0) / (1.0 + beta * (ki - 1.0))
               for zi, ki in zip(z, K))


def solve_rr(z, K):
    lo, hi, beta = 0.0, 1.0, 0.5
    for _ in range(100):
        f = rr_residue(z, K, beta)
        if f > 0.0:
            lo = beta
        else:
            hi = beta
        df = 0.0
        for zi, ki in zip(z, K):
            d = ki - 1.0
            w = 1.0 + beta * d
            df -= zi * d * d / (w * w)
        nxt = beta - f / df if df != 0.0 else 0.5 * (lo + hi)
        if not (lo < nxt < hi):
            nxt = 0.5 * (lo + hi)
        if abs(nxt - beta) < 1e-15:
            beta = nxt
            break
        beta = nxt
    return beta


def flash(names, feed, T, p):
    """Isothermal TP flash mirroring src/pvt/src/flash.cpp: Wilson K,
    Rachford-Rice, successive substitution on ln(phi_l/phi_v); single-phase
    feeds collapse to x = y = z with the PR root label (v/b < Zc/Bc = liquid)."""
    n = len(names)
    comps = [COMP[nm] for nm in names]
    z = normalize(list(feed))
    K = [wilsonK(c, T, p) for c in comps]
    for _ in range(1000):
        f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
        if f0 <= 0.0:
            x = list(z)
            ys = [K[i] * z[i] for i in range(n)]
            y = normalize(ys)
        elif f1 >= 0.0:
            y = list(z)
            xs = [z[i] / K[i] for i in range(n)]
            x = normalize(xs)
        else:
            beta = solve_rr(z, K)
            x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            y = [K[i] * x[i] for i in range(n)]
            x, y = normalize(x), normalize(y)
        sl = pr_state(names, x, T, p, "Liquid")
        sv = pr_state(names, y, T, p, "Vapor")
        change = 0.0
        for i in range(n):
            nk = math.exp(sl["lnPhi"][i] - sv["lnPhi"][i])
            change = max(change, abs(math.log(nk / K[i])))
            K[i] = nk
        if change < 1.0e-12:
            break
    f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
    spread = max(abs(k - 1.0) for k in K)
    two = False
    beta = 0.0
    if f0 > 0.0 and f1 < 0.0 and spread > 1e-6:
        beta = solve_rr(z, K)
        if 0.0 < beta < 1.0:
            xt = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            yt = [K[i] * xt[i] for i in range(n)]
            xt, yt = normalize(xt), normalize(yt)
            if max(abs(yt[i] - xt[i]) for i in range(n)) > 1e-8:
                two = True
    if not two:
        x = list(z)
        y = list(z)
        one = pr_state(names, z, T, p, "LowestGibbs")
        beta = 0.0 if one["vOverB"] < 0.30740 / OMEGA_B else 1.0
        rhoL = rhoG = one["rho"]
        ML = MV = one["M"]
        single = True
    else:
        x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
        y = [K[i] * x[i] for i in range(n)]
        x, y = normalize(x), normalize(y)
        sl = pr_state(names, x, T, p, "Liquid")
        sv = pr_state(names, y, T, p, "Vapor")
        rhoL, rhoG = sl["rho"], sv["rho"]
        ML, MV = sl["M"], sv["M"]
        single = False
    mtot = (1.0 - beta) * ML + beta * MV
    wV = beta * MV / mtot if mtot > 0.0 else 0.0
    return dict(beta=beta, x=x, y=y, rhoL=rhoL, rhoG=rhoG, ML=ML, MV=MV,
                wV=wV, single=single)


def pr_pressure(names, y, T, rho):
    """Density-driven PR state: the same EOS function the kernel prices."""
    prm = pr_params(names, y, T)
    mw = sum(y[k] * COMP[names[k]][0] for k in range(len(names)))
    v = mw / rho
    b, a, RT = prm["b"], prm["a"], prm["RT"]
    if not v > b:
        raise RuntimeError("molar volume below b")
    D = v * (v + b) + b * (v - b)
    p = RT / (v - b) - a / D
    dpdv = -RT / (v - b) ** 2 + a * (2.0 * v + 2.0 * b) / (D * D)
    dpdrho = -(v / rho) * dpdv
    return p, dpdrho


def pr_vapour_density(names, y, T, p):
    return pr_state(names, y, T, p, "Vapor")["rho"]



# ---------------------------------------------------------------- flash T ---
def bubble_dew(names, z, p):
    def isliq(T):
        f = flash(names, z, T, p)
        return f["single"] and f["beta"] < 0.5

    def isvap(T):
        f = flash(names, z, T, p)
        return f["single"] and f["beta"] > 0.5

    lo, hi = 100.0, 600.0
    for _ in range(30):
        if isliq(lo):
            break
        lo *= 0.7
    for _ in range(30):
        if not isliq(hi):
            break
        hi *= 1.3
    for _ in range(80):
        if hi - lo <= 1.0e-8:
            break
        mid = 0.5 * (lo + hi)
        if isliq(mid):
            lo = mid
        else:
            hi = mid
    bub = 0.5 * (lo + hi)
    lo, hi = 100.0, 600.0
    for _ in range(30):
        if not isvap(lo):
            break
        lo *= 0.7
    for _ in range(30):
        if isvap(hi):
            break
        hi *= 1.3
    for _ in range(80):
        if hi - lo <= 1.0e-8:
            break
        mid = 0.5 * (lo + hi)
        if isvap(mid):
            hi = mid
        else:
            lo = mid
    dew = 0.5 * (lo + hi)
    return bub, dew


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
    cur = None
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and "phaseThermal" in tok:
            headers.append(line)
        if tok[0] == "t" and len(tok) >= 6:
            cur = {"t": float(tok[1]), "cells": {}, "nodes": [],
                   "sat": {}}
            frames.append(cur)
        elif token_is(tok, "cell") and cur is not None:
            d = {}
            i = 2
            while i + 1 < len(tok):
                try:
                    d[tok[i]] = float(tok[i + 1])
                except ValueError:
                    pass
                i += 2
            cur["cells"][int(tok[1])] = d
        elif tok[0] == "satFlash" and cur is not None:
            cur["sat"][int(tok[1])] = (float(tok[3]), float(tok[5]))
        elif tok[0] == "node" and cur is not None:
            cur["nodes"].append((int(tok[1]), float(tok[3])))
    return frames, headers


def token_is(tok, word):
    return tok[0] == word


def flash_arm(name, path, wall, sign):
    out, text = run_file(path)
    frames, headers = parse(out)
    check(any("twoFluid phaseThermal saturationFlash: bubble/dew from the"
              " composition flash" in h for h in headers),
          "%s: setup echoes saturationFlash" % name)
    check(len(frames) == 4, "%s: 4 frames" % name)
    N = 4
    dx = 1.0
    D = 0.2
    area = math.pi * D * D / 4.0
    per = math.pi * D
    dt = 0.05
    L = 300000.0
    hb, hc = 3000.0, 2000.0
    worst_b = worst_d = worst_g = worst_q = worst_a = 0.0
    last_gam = None
    last_alpha = None
    for fi in range(1, len(frames)):
        fr = frames[fi]
        prev = frames[fi - 1]
        pn = [0.0] * (N + 1)
        for j, v in fr["nodes"]:
            if 0 <= j <= N:
                pn[j] = v
        check(len(fr["cells"]) == N and len(fr["sat"]) == N,
              "%s t=%g: %d cells / %d satFlash rows"
              % (name, fr["t"], len(fr["cells"]), len(fr["sat"])))
        for i in range(N):
            c = fr["cells"][i]
            z = [c["z0"], c["z1"]]
            p = 0.5 * (pn[i] + pn[i + 1])
            bub, dew = bubble_dew(["methane", "propane"], z, p)
            sb, sd = fr["sat"][i]
            worst_b = max(worst_b, abs(sb - bub))
            worst_d = max(worst_d, abs(sd - dew))
            check(abs(sb - bub) < 2e-6 and abs(sd - dew) < 2e-6,
                  "%s t=%g cell %d: satFlash (%g, %g) vs flash (%g, %g)"
                  % (name, fr["t"], i, sb, sd, bub, dew))
            check(bub < dew, "%s cell %d: T_bubble < T_dew" % (name, i))
            a0 = prev["cells"][i]["aPh"]
            rl = c["rL"]
            rg = prev["cells"][i]["rG"]
            gam = 0.0
            if wall > bub and a0 > 0.0:
                q = hb * per * dx * a0 * (wall - bub)
                gam = q / (L * area)
                cap = rl * a0 * dx / dt
                if gam > cap:
                    gam = cap
            elif wall < dew and a0 < 1.0:
                q = hc * per * dx * (1.0 - a0) * (dew - wall)
                gam = -q / (L * area)
                cap = rg * (1.0 - a0) * dx / dt
                if -gam > cap:
                    gam = -cap
            qpc = L * gam * area
            anew = min(max(a0 - gam * dt / (rl * dx), 0.0), 1.0)
            worst_g = max(worst_g, rel(gam, c["gam"]))
            worst_q = max(worst_q, rel(qpc, c["qpc"]))
            worst_a = max(worst_a, rel(anew, c["aPh"]))
            check(rel(gam, c["gam"]) < 1e-8,
                  "%s t=%g cell %d: gam %g vs replay %g"
                  % (name, fr["t"], i, c["gam"], gam))
            check(rel(qpc, c["qpc"]) < 1e-8,
                  "%s t=%g cell %d: qpc %g vs replay %g"
                  % (name, fr["t"], i, c["qpc"], qpc))
            check(rel(anew, c["aPh"]) < 1e-8,
                  "%s t=%g cell %d: alpha %g vs replay %g"
                  % (name, fr["t"], i, c["aPh"], anew))
            check((c["gam"] > 0.0) if sign > 0 else (c["gam"] < 0.0),
                  "%s t=%g cell %d: gam sign %+.3g" % (name, fr["t"], i, c["gam"]))
            last_gam = c["gam"]
            last_alpha = c["aPh"]
    check(worst_b < 2e-6 and worst_d < 2e-6,
          "%s: bubble/dew replay closes (max |dT| %.2e / %.2e K)"
          % (name, worst_b, worst_d))
    check(worst_g < 1e-8 and worst_q < 1e-8 and worst_a < 1e-8,
          "%s: gam/qpc/alpha replay closes (%.2e / %.2e / %.2e)"
          % (name, worst_g, worst_q, worst_a))
    # fixed constant-Tsat twin: the composition route is gone from the
    # incompressible constant phaseThermal path, so strip composition{} and
    # gasR and pin Tsat = 250 K on the same wall/alpha/rhoL.
    bare = re.sub(r"composition \{[^}]*\}\n", "", text)
    bare = bare.replace("gasR 500; ", "")
    twin = bare.replace("saturationFlash true;",
                        "saturationTemperature 250;")
    check(twin != text and "composition" not in twin.split("thermal")[0],
          "%s: constant twin rewrite applied" % name)
    out_t, _ = run_text(twin, name + "_twin")
    fr_t, _ = parse(out_t)
    check("saturationFlash" not in out_t and "satFlash" not in out_t,
          "%s: constant twin emits no saturationFlash rows/log" % name)
    a0 = 0.5
    if wall > 250.0:
        g250 = (hb * per * dx * a0 * (wall - 250.0)) / (L * area)
    else:
        g250 = -((hc * per * dx * (1.0 - a0) * (250.0 - wall))
                 / (L * area))
    check(rel(fr_t[1]["cells"][0]["gam"], g250) < 1e-8,
          "%s: constant twin gam %g vs closed form %g"
          % (name, fr_t[1]["cells"][0]["gam"], g250))
    check(abs(fr_t[1]["cells"][0]["gam"] - last_gam) > 1e-6,
          "%s: flash thresholds differ from constant Tsat=250 (gam %g vs %g)"
          % (name, fr_t[1]["cells"][0]["gam"], last_gam))
    # `saturationFlash false` is equivalent to the constant twin
    off = bare.replace("saturationFlash true;",
                       "saturationFlash false; saturationTemperature 250;")
    out_o, _ = run_text(off, name + "_off")
    check(out_o == out_t,
          "%s: saturationFlash false byte-identical to the constant twin"
          % name)
    ok("%s: 4 frames x 4 cells replayed (dT %.1e/%.1e K, last gam %+.4g,"
       " last alpha %.9g)" % (name, worst_b, worst_d, last_gam, last_alpha))
    return out, text


out_boil, text_boil = flash_arm("caseBoil", CASE_BOIL, 360.0, +1)
out_cond, text_cond = flash_arm("caseCond", CASE_COND, 120.0, -1)

# ---- refusals ------------------------------------------------------------
refusals = [
    ("with_const", lambda t: t.replace("saturationFlash true;",
                                       "saturationFlash true; saturationTemperature 250;"),
     "declares saturationFlash together"),
    ("with_curve", lambda t: t.replace("saturationFlash true;",
                                       "saturationFlash true; saturationCurve { pressure (1e6 3e6); temperature (200 300); }"),
     "declares saturationFlash together"),
    ("with_eos", lambda t: t.replace("saturationFlash true;",
                                     "saturationFlash true; saturationEos { criticalTemperature 400; criticalPressure 5e6; acentricFactor 0.1; }"),
     "declares saturationFlash together"),
    ("bad_num", lambda t: t.replace("saturationFlash true;", "saturationFlash 1;"),
     "saturationFlash must be true or false"),
    ("bad_word", lambda t: t.replace("saturationFlash true;", "saturationFlash maybe;"),
     "saturationFlash must be true or false, got 'maybe'"),
    ("no_composition", lambda t: re.sub(r"composition \{[^}]*\}\n", "", t),
     "saturationFlash needs composition{}"),
    ("eos_ideal", lambda t: t.replace("eos pengRobinson;", "eos ideal;"),
     "saturationFlash needs composition{ eos pengRobinson; }"),
    ("no_anchor", lambda t: t.replace(
        "inlet  { type fixedPressure; p 2e6; alpha 0.5; temperature 300; }",
        "inlet  { type sealed; }").replace(
        "outlet { type fixedPressure; p 2e6; temperature 300; }",
        "outlet { type sealed; }"),
     "saturationFlash reads the cell pressure profile"),
]
for tag, fn, want in refusals:
    tx = fn(text_boil)
    check(tx != text_boil, "refusal %s: rewrite applied" % tag)
    out_r, rc_r = run_text(tx, "r_" + tag, expect_zero=False)
    check(rc_r != 0 and want in out_r,
          "refusal %s: rc=%d contains %r" % (tag, rc_r, want))
ok("%d malformed saturationFlash declarations refused" % len(refusals))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- bubble/dew solved from the PR flash, boiling/"
      "condensation gam/qpc/alpha replay to 1e-8, constant twin differs,"
      " saturationFlash false inert, %d refusals"
      % (NCHECK, len(refusals)))
