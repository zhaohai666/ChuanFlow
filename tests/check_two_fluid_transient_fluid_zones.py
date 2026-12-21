#!/usr/bin/env python3
"""5.549 (TFLZONE): transient fluid zones mapped from PVT dictionary files
(chflow-1d-twofluid).

usage: check_two_fluid_transient_fluid_zones.py <exe> <caseZones>
       <caseTwin> <caseGlobal> <caseCompZones>

With a top-level `fluidZones { <name> { from m; to m; file "zone.dict";
coupledFlash?; } }` block every zone file (the steady fluidZones{} convention:
`fluid pvt { compositional { composition { <comp> frac ... } } }`) supplies a
complete normalised composition vector mapped onto the case's declared
component order; every section whose centre lies in [from, to] starts with
that zone's z, the existing upwind composition transport carries and mixes it
across the zone interface, and the zone may override the per-cell coupled or
lagged PR flash route. The checker never calls cf_pvt: the PR state, flash and
coupled fixed point are re-derived here from the published relations.

Part A (caseTwin.dict, no route override): t=0 zone assignment matches both
zone files cell by cell; the upwind alpha*z recursion and the global component
balance close on every step from the reported frames and face fluxes; every
cell follows the lagged PR relation y_j = flash(z, T, p_used).y with
p_used = PR(rG, T, y_{j-1}) (frame 0 seeds y_{-1} from the zone z); and the
state report is byte-identical to caseCompZones, which seeds the same two
compositions through composition{ zones{} } (5.516), after the declaration
lines are stripped.

Part B (caseZones.dict, Light zone coupledFlash true, Heavy inherits the
lagged closure): every frame resolves its route per section - Light cells are
the coupled fixed point (max |flash(z,T,p).y - y| < 1e-8 and beta/rL match the
flash at the reported p) while Heavy cells keep the one-step-lagged relation;
at t=0 the Heavy cells are identical to the twin and the Light pressures
differ from it by kilopascals; every cell still obeys p = PR(rG, T, y).

Part C (caseGlobal.dict, global coupledFlash true and Heavy overridden to
false): the per-section routes are the same pair as caseZones, so the state
report is byte-identical to caseZones after the declaration lines are
stripped.

Part D: loud refusals - fluidZones without composition{}, with blackOil{}, with
composition zones{}, empty/non-block/unknown-keyed zones, missing/non-scalar/
reversed/negative ranges, missing/non-word/empty/unreadable files, zone files
without fluid/pvt/compositional/composition, blackoil/tabulated/liveFlash/
unknown-keyed files, missing/extra/unknown/custom/negative/unnormalised
components, non-boolean coupledFlash, coupledFlash without eos pengRobinson,
overlapping zones, a zone covering no section and two zones claiming one
section centre.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_ZONES, CASE_TWIN, CASE_GLOBAL, CASE_COMPZONES = [
    os.path.abspath(a) for a in sys.argv[1:6]]
CASE_DIR = os.path.dirname(CASE_ZONES)
TMP = tempfile.mkdtemp(prefix="chflow-tflzone-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)
    return bool(cond)


def ok(msg):
    print("  ok: %s" % msg)


def near(a, b, rtol=0.0, atol=0.0):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


# ---------------------------------------------------------------- PR kernel --
# Component data (MW [kg/mol], Tc [K], Pc [Pa], acentric) from
# src/pvt/src/components.cpp; no call into chflow-pvt or cf_pvt.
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



def coupled_fixed(names, z, T, rho, y0, tol=1e-13, maxit=300):
    """Independent fixed point of p = PR(rho, T, y), y = flash(z, T, p).y."""
    y = list(y0)
    for _ in range(maxit):
        p, _ = pr_pressure(names, y, T, rho)
        fl = flash(names, z, T, p)
        diff = max(abs(fl["y"][k] - y[k]) for k in range(len(y)))
        y = fl["y"]
        if diff <= tol:
            break
    p, _ = pr_pressure(names, y, T, rho)
    fl = flash(names, z, T, p)
    return p, fl, y

# ------------------------------------------------------------- case parsing --
def run_text(text, tag, expect_zero=False):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=CASE_DIR)
    blob, err = r.stdout or "", r.stderr or ""
    if expect_zero and r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (tag, r.returncode, blob[-800:], err[-800:]))
    return r.returncode, blob, err


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    if r.returncode != 0:
        raise SystemExit("case %s failed rc=%d\n%s\n%s"
                         % (path, r.returncode, r.stdout, r.stderr))
    return r.stdout


def parse(stdout):
    frames = []
    zones = []
    decl = None
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "twoFluid" and len(tok) >= 11 \
                and tok[1] == "fluidZone":
            zones.append(dict(name=tok[2], fr=float(tok[4]),
                              to=float(tok[6]), file=tok[8],
                              route=tok[10],
                              z=[float(tok[k + 1])
                                 for k in range(11, len(tok) - 1, 2)]))
        elif tok[0] == "twoFluid" and len(tok) >= 3 \
                and tok[1] == "composition:":
            decl = line
        elif tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "cells": [], "faces": {}})
        elif tok[0] == "face" and frames:
            frames[-1]["faces"][int(tok[1])] = {
                "F": float(tok[3]), "G": float(tok[5])}
        elif tok[0] == "cell" and frames:
            c, key = {}, None
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    try:
                        c[key] = float(w)
                    except ValueError:
                        c[key] = w
                    key = None
            c["_i"] = int(tok[1])
            frames[-1]["cells"].append(c)
    for fr in frames:
        fr["cells"].sort(key=lambda c: c["_i"])
    return frames, zones, decl


def strip_decl(blob):
    return [ln for ln in blob.splitlines()
            if "twoFluid composition" not in ln
            and "twoFluid fluidZone" not in ln]


def replace_block(text, key, new_lines):
    lines = text.splitlines()
    out, i, done = [], 0, False
    while i < len(lines):
        st = lines[i].strip()
        if not done and re.match(r"^%s\b" % key, st):
            depth, seen = 0, False
            while i < len(lines):
                ln = lines[i]
                i += 1
                depth += ln.count("{") - ln.count("}")
                if "{" in ln:
                    seen = True
                if seen and depth <= 0:
                    break
            out.extend(new_lines)
            done = True
            continue
        out.append(lines[i])
        i += 1
    if not done:
        raise RuntimeError("block %r not found for replacement" % key)
    return "\n".join(out) + "\n"


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


def expect_fatal(name, text, needle):
    rc, blob, err = run_text(text, "rej_" + re.sub(r"\W+", "_", name))
    msg = blob + "\n" + err
    okc = rc != 0 and ("error" in msg or "fatal" in msg) \
        and (needle is None or needle.lower() in msg.lower())
    check(okc, "rejection '%s' expected %r, rc=%d msg=%s"
          % (name, needle, rc, msg.strip()[-220:]))


def zone_file(name, text):
    path = os.path.join(TMP, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path


names = ["methane", "propane", "nHexane"]
T = 300.0
Z0 = [0.5, 0.3, 0.2]
ZLIGHT = [0.80, 0.15, 0.05]
ZHEAVY = [0.10, 0.30, 0.60]
ZIN = [0.1, 0.3, 0.6]
N, DX, DT = 10, 10.0, 0.02
LIGHT_IDX = set(range(5))   # centres 5..45
HEAVY_IDX = set(range(5, 10))  # centres 55..95

# =============================================================== Part A =====
print("Part A: PVT-file zone mapping, upwind mixing and component balance")
textA = open(CASE_TWIN, encoding="utf-8").read()
outA = run_file(CASE_TWIN)
framesA, zonesA, declA = parse(outA)
check(declA is not None and "zones" not in declA,
      "caseTwin composition declaration must not carry a zones suffix: %r"
      % declA)
check(len(zonesA) == 2, "expected 2 fluidZone declarations, got %d"
      % len(zonesA))
if len(zonesA) == 2:
    check(zonesA[0]["name"] == "Light" and zonesA[0]["fr"] == 0.0
          and zonesA[0]["to"] == 50.0
          and zonesA[0]["file"] == "zoneLight.dict"
          and zonesA[0]["route"] == "inherit"
          and all(near(a, b, atol=1e-12)
                  for a, b in zip(zonesA[0]["z"], ZLIGHT)),
          "Light declaration mismatch: %r" % zonesA[0])
    check(zonesA[1]["name"] == "Heavy" and zonesA[1]["fr"] == 50.0
          and zonesA[1]["to"] == 100.0
          and zonesA[1]["file"] == "zoneHeavy.dict"
          and zonesA[1]["route"] == "inherit"
          and all(near(a, b, atol=1e-12)
                  for a, b in zip(zonesA[1]["z"], ZHEAVY)),
          "Heavy declaration mismatch (name-mapped, not file order): %r"
          % zonesA[1])
check(len(framesA) >= 3 and len(framesA[0]["cells"]) == N,
      "expected >=3 frames of %d cells" % N)

# t=0 zone assignment
zexp = [list(ZLIGHT if i < 5 else ZHEAVY) for i in range(N)]
for i, c in enumerate(framesA[0]["cells"]):
    for k in range(3):
        check(near(c["z%d" % k], zexp[i][k], atol=1e-12),
              "t=0 cell %d z%d: got %.12g want %.12g"
              % (i, k, c["z%d" % k], zexp[i][k]))
check(abs(sum(framesA[0]["cells"][0]["z%d" % k] for k in range(3)) - 1.0)
      < 1e-12, "t=0 z columns must sum to 1")
check(abs(framesA[0]["cells"][0]["comp"]
          - framesA[0]["cells"][5]["comp"]) > 0.1,
      "t=0 zone flashes must coexist with different beta")
ok("t=0 zone assignment Light[0..4]=0.80/0.15/0.05, "
   "Heavy[5..9]=0.10/0.30/0.60 from the two PVT dictionary files")

# upwind z recursion + holdup update + global component balance
okz = okalpha = okbal = okface = True
prev = None
n_two = n_liq = 0
for fi, fr in enumerate(framesA):
    cells = fr["cells"]
    if prev is not None:
        F = [fr["faces"][j]["F"] for j in range(N + 1)]
        G = [fr["faces"][j]["G"] for j in range(N + 1)]
        for j in range(N + 1):
            if not near(F[j] + G[j], fr["vm"], rtol=1e-7, atol=1e-9):
                okface = False
        for i, c in enumerate(cells):
            want = prev[i]["alpha"] + DT / DX * (F[i] - F[i + 1])
            if not near(c["alpha"], want, atol=1e-10):
                okalpha = False
                check(False, "alpha update t=%g cell %d: got %.12g want %.12g"
                      % (fr["t"], i, c["alpha"], want))
        for k in range(3):
            for i, c in enumerate(cells):
                aOld = prev[i]["alpha"]
                aCap = max(c["alpha"], 0.0)

                def zface(j):
                    if F[j] >= 0:
                        return ZIN[k] if j == 0 else prev[j - 1]["z%d" % k]
                    return (Z0[k] if j == N else prev[j]["z%d" % k])
                az = aOld * prev[i]["z%d" % k] \
                    + DT / DX * (F[i] * zface(i) - F[i + 1] * zface(i + 1))
                az = min(max(az, 0.0), aCap)
                newexp = az / aCap if aCap > 1e-9 else 0.0
                if not near(c["z%d" % k], newexp, atol=1e-9):
                    okz = False
                    check(False, "z recursion t=%g cell %d z%d: got %.12g "
                          "want %.12g" % (fr["t"], i, k,
                                          c["z%d" % k], newexp))
            tot_old = sum(prev[i]["alpha"] * prev[i]["z%d" % k]
                          for i in range(N))
            tot_new = sum(cells[i]["alpha"] * cells[i]["z%d" % k]
                          for i in range(N))
            zin = ZIN[k] if F[0] >= 0 else prev[0]["z%d" % k]
            zout = (prev[N - 1]["z%d" % k] if F[N] >= 0 else Z0[k])
            want = DT / DX * (F[0] * zin - F[N] * zout)
            if not near(tot_new - tot_old, want, atol=1e-9):
                okbal = False
                check(False, "component balance t=%g comp %d: d=%.12g want "
                      "%.12g" % (fr["t"], k, tot_new - tot_old, want))
    prev = cells
check(okz, "upwind alpha*z recursion replicated on every frame")
check(okalpha, "holdup update closes with the reported face flux")
check(okbal, "global component balance closes on every step")
check(okface, "face flux identity F + G = vM")
ok("upwind composition mixing across the 50 m zone seam and the global "
   "component ledger close on all %d frames" % len(framesA))

# lagged PR relation on every cell of every frame
max_y = max_b = max_p = max_rL = 0.0
prevY = None
for fi, fr in enumerate(framesA):
    curY = {}
    for c in fr["cells"]:
        i = c["_i"]
        z = [c["z%d" % k] for k in range(3)]
        y = [c["y%d" % k] for k in range(3)]
        yprev = z if prevY is None else prevY[i]
        pused, _ = pr_pressure(names, yprev, T, c["rG"])
        fl = flash(names, z, T, pused)
        max_y = max(max_y, max(abs(fl["y"][k] - y[k]) for k in range(3)))
        max_b = max(max_b, abs(fl["beta"] - c["comp"]))
        pnew, _ = pr_pressure(names, y, T, c["rG"])
        max_p = max(max_p, abs(c["p"] - pnew) / pnew)
        rL = (fl["rhoL"] if fl["beta"] < 1.0 - 1e-12
              else fl["rhoG"])
        max_rL = max(max_rL, abs(c["rL"] - rL) / rL)
        if fl["beta"] <= 1e-12:
            n_liq += 1
        elif fl["beta"] < 1.0 - 1e-12:
            n_two += 1
        curY[i] = y
    prevY = curY
check(max_y < 1e-8, "lagged relation y_j = flash(z,T,p_used).y: max %.2e"
      % max_y)
check(max_b < 1e-8, "lagged flash beta: max %.2e" % max_b)
check(max_p < 1e-8, "PR law p = PR(rG,T,y): max %.2e" % max_p)
check(max_rL < 1e-8, "lagged liquid density: max %.2e" % max_rL)
ok("every cell follows the lagged PR relation (max |dy| %.2e, |dbeta| %.2e, "
   "|dp|/p %.2e); %d liquid / %d two-phase cell frames"
   % (max_y, max_b, max_p, n_liq, n_two))

# twin: fluidZones{} default == composition.zones{} (5.516)
outC = run_file(CASE_COMPZONES)
framesC, zonesC, declC = parse(outC)
check(len(zonesC) == 0, "caseCompZones must print no fluidZone declaration")
check(declC is not None and "zones 2" in declC,
      "caseCompZones declaration must carry 'zones 2': %r" % declC)
check(strip_decl(outA) == strip_decl(outC),
      "caseTwin state report must be byte-identical to caseCompZones after "
      "stripping declaration lines")
ok("caseTwin is byte-identical to the composition{ zones{} } twin after "
   "stripping declaration lines")

# =============================================================== Part B =====
print("Part B: per-zone coupled/lagged flash routing")
outB = run_file(CASE_ZONES)
framesB, zonesB, declB = parse(outB)
check(len(zonesB) == 2, "caseZones expected 2 fluidZone declarations")
if len(zonesB) == 2:
    check(zonesB[0]["route"] == "true", "Light route must be true: %r"
          % zonesB[0])
    check(zonesB[1]["route"] == "inherit", "Heavy route must be inherit: %r"
          % zonesB[1])
max_law = 0.0
max_cres = 0.0
max_lres = 0.0
max_lbeta = 0.0
prevY = None
for fi, fr in enumerate(framesB):
    curY = {}
    for c in fr["cells"]:
        i = c["_i"]
        z = [c["z%d" % k] for k in range(3)]
        y = [c["y%d" % k] for k in range(3)]
        p_law, _ = pr_pressure(names, y, T, c["rG"])
        max_law = max(max_law, abs(c["p"] - p_law) / p_law)
        if i in LIGHT_IDX:
            # coupled fixed point at (z, T, rG)
            pfix, fl, yfix = coupled_fixed(names, z, T, c["rG"], y)
            max_cres = max(max_cres,
                           max(abs(fl["y"][k] - y[k]) for k in range(3)))
            check(near(c["p"], pfix, rtol=1e-7),
                  "coupled pressure mismatch t=%g cell %d: %.12g vs %.12g"
                  % (fr["t"], i, c["p"], pfix))
            check(abs(fl["beta"] - c["comp"]) < 1e-6,
                  "coupled beta mismatch t=%g cell %d" % (fr["t"], i))
            if fl["beta"] < 1.0 - 1e-12:
                check(near(c["rL"], fl["rhoL"], rtol=1e-6),
                      "coupled rL mismatch t=%g cell %d" % (fr["t"], i))
        else:
            yprev = z if prevY is None else prevY[i]
            pused, _ = pr_pressure(names, yprev, T, c["rG"])
            fl = flash(names, z, T, pused)
            max_lres = max(max_lres,
                           max(abs(fl["y"][k] - y[k]) for k in range(3)))
            max_lbeta = max(max_lbeta, abs(fl["beta"] - c["comp"]))
        curY[i] = y
    prevY = curY
check(max_law < 1e-8, "all cells satisfy p = PR(rG,T,y): max %.2e"
      % max_law)
check(max_cres < 1e-8, "coupled cell fixed-point residual: max %.2e"
      % max_cres)
check(max_lres < 1e-8, "lagged cell one-step relation residual: max %.2e"
      % max_lres)
check(max_lbeta < 1e-8, "lagged beta mismatch: max %.2e" % max_lbeta)
ok("Light cells are the coupled fixed point (max |dy| %.2e) while Heavy cells "
   "keep the lagged relation (max |dy| %.2e, |dbeta| %.2e)"
   % (max_cres, max_lres, max_lbeta))

# route difference against the twin at t=0
light_pdiff = 0.0
heavy_same = True
for i in range(N):
    cb = framesB[0]["cells"][i]
    ct = framesA[0]["cells"][i]
    if i in LIGHT_IDX:
        light_pdiff = max(light_pdiff, abs(cb["p"] - ct["p"]))
    else:
        for key in ("p", "comp", "rL", "rG", "y0", "y1", "y2",
                    "z0", "z1", "z2", "alpha"):
            if cb[key] != ct[key]:
                heavy_same = False
                check(False, "t=0 Heavy cell %d %s differs from twin: %r vs %r"
                      % (i, key, cb[key], ct[key]))
check(light_pdiff > 1e3,
      "t=0 Light coupled pressure must differ from the lagged twin by > 1e3 "
      "Pa (got %.3f)" % light_pdiff)
check(heavy_same,
      "t=0 Heavy inherited cells must be byte-identical to the lagged twin")
ok("t=0 Light coupled pressures differ from the twin by %.3f kPa while "
   "Heavy inherited cells are identical" % (light_pdiff / 1000.0))

# =============================================================== Part C =====
print("Part C: reverse override and per-section route equivalence")
outD = run_file(CASE_GLOBAL)
framesD, zonesD, declD = parse(outD)
check(len(zonesD) == 2, "caseGlobal expected 2 fluidZone declarations")
if len(zonesD) == 2:
    check(zonesD[0]["route"] == "inherit"
          and zonesD[1]["route"] == "false",
          "caseGlobal routes must be inherit/false: %r" % zonesD)
check(declD is not None and "coupledFlash" in declD,
      "caseGlobal composition declaration must carry coupledFlash: %r" % declD)
check(strip_decl(outB) == strip_decl(outD),
      "caseZones and caseGlobal (same per-section routes via opposite "
      "overrides) must be byte-identical after stripping declaration lines")
ok("caseGlobal (Light inherits global coupled true, Heavy overrides false) "
   "is byte-identical to caseZones after stripping declaration lines")

# =============================================================== Part D =====
print("Part D: loud refusals")
base = open(CASE_ZONES, encoding="utf-8").read()
ZLF = '"zoneLight.dict"'
ZHF = '"zoneHeavy.dict"'

expect_fatal("no composition",
             replace_block(base, "composition", []),
             "fluidZones needs composition{}")
expect_fatal("blackOil conflict",
             must_replace(base, "composition\n{",
                          "blackOil { gasGravity 0.65; }\n\ncomposition\n{",
                          "blackoil"),
             "fluidZones conflicts with blackOil{}")
expect_fatal("composition zones conflict",
             must_replace(base, "    eos pengRobinson;\n}",
                          "    eos pengRobinson;\n    zones\n    {\n"
                          "        Z { from 0; to 100; methane 0.5;"
                          " propane 0.3; nHexane 0.2; }\n    }\n}",
                          "compzones"),
             "fluidZones conflicts with composition zones")
expect_fatal("empty fluidZones",
             replace_block(base, "fluidZones", ["fluidZones", "{", "}"]),
             "fluidZones declares no zone")
expect_fatal("non-block zone",
             replace_block(base, "fluidZones",
                           ["fluidZones", "{", "    Light 5;", "}"]),
             "must be a block")
expect_fatal("unknown zone key",
             must_replace(base, "coupledFlash true; }",
                          "coupledFlash true; foo 1; }", "unkkey"),
             "declares unknown key 'foo'")
expect_fatal("missing from",
             must_replace(base, "Light { from 0;  to 50;",
                          "Light { to 50;", "nofrom"),
             "needs from and to")
expect_fatal("reversed range",
             must_replace(base, "Light { from 0;  to 50;",
                          "Light { from 60; to 50;", "rev"),
             "needs 0 <= from <= to")
expect_fatal("negative from",
             must_replace(base, "Light { from 0;  to 50;",
                          "Light { from -1; to 50;", "negfrom"),
             "needs 0 <= from <= to")
expect_fatal("non-scalar from",
             must_replace(base, "Light { from 0;  to 50;",
                          'Light { from "a";  to 50;', "strfrom"),
             "from/to must be numbers")
expect_fatal("missing file",
             replace_block(base, "fluidZones",
                           ["fluidZones", "{",
                            "    Light { from 0; to 50; coupledFlash true; }",
                            "}"]),
             "needs file")
expect_fatal("non-word file",
             must_replace(base, "file " + ZLF, "file 5", "numfile"),
             "file must be a quoted path")
expect_fatal("empty file path",
             must_replace(base, "file " + ZLF, 'file ""', "emptyfile"),
             "file must be a non-empty path")
expect_fatal("unreadable file",
             must_replace(base, "file " + ZLF, 'file "noSuchZoneFile.dict"',
                          "nofile"),
             "noSuchZoneFile.dict")
expect_fatal("zone file without fluid",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file("nofluid.dict",
                                                  "solve { maxIter 1; }\n"),
                          "nofluid"),
             "has no fluid block")
expect_fatal("zone file blackoil",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "blackzone.dict",
                              "fluid { blackoil { gasGravity 0.65; } }\n"),
                          "zoneblack"),
             "declares blackoil")
expect_fatal("zone file no pvt",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "nopvt.dict", "fluid { rhoL 800; }\n"),
                          "zonenopvt"),
             "needs a fluid pvt block")
expect_fatal("zone file tabulated pvt",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "tabzone.dict",
                              "fluid { pvt { pressure ( 1.0e6 3.0e6 );"
                              " rho ( 1.0 2.0 ); mu ( 1e-5 2e-5 );"
                              " temperature 300; } }\n"),
                          "zonetab"),
             "tabulated rho/mu PVT")
expect_fatal("zone file no compositional",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "nocomp.dict",
                              "fluid { pvt { pressure ( 1.0e6 3.0e6 );"
                              " temperature 300; } }\n"),
                          "zonenocomp"),
             "needs a fluid pvt compositional block")
expect_fatal("zone file liveFlash",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "live.dict",
                              "fluid { pvt { pressure ( 1.0e6 3.0e6 );"
                              " compositional { composition { methane 0.8;"
                              " propane 0.15; nHexane 0.05; } temperature"
                              " 300; liveFlash true; } } }\n"),
                          "zonelive"),
             "declares liveFlash")
expect_fatal("zone file unknown compositional key",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "unkcomp.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; propane 0.15; nHexane 0.05; }"
                              " foo 1; } } }\n"),
                          "zoneunk"),
             "compositional declares key 'foo'")
expect_fatal("zone file missing composition block",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "nocb.dict",
                              "fluid { pvt { compositional { temperature"
                              " 300; } } }\n"),
                          "zonenocb"),
             "compositional needs a composition block")
expect_fatal("zone file missing component",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "miss.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; propane 0.2; } } } }\n"),
                          "zonemiss"),
             "is missing component 'nHexane'")
expect_fatal("zone file extra component",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "extra.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; ethane 0.1; propane 0.05;"
                              " nHexane 0.05; } } } }\n"),
                          "zoneextra"),
             "is not one of the case composition components")
expect_fatal("zone file unknown component",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "unkname.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; foo 0.15; nHexane 0.05; } } }"
                              " }\n"),
                          "zoneunkname"),
             "unknown component")
expect_fatal("zone file negative fraction",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "neg.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; propane -0.1;"
                              " nHexane 0.3; } } } }\n"),
                          "zoneneg"),
             "negative or non-finite")
expect_fatal("zone file unnormalised",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "sum.dict",
                              "fluid { pvt { compositional { composition"
                              " { methane 0.8; propane 0.15;"
                              " nHexane 0.25; } } } }\n"),
                          "zonesum"),
             "must sum to 1 within 1e-8")
expect_fatal("zone file custom component block",
             must_replace(base, "file " + ZLF,
                          'file "%s"' % zone_file(
                              "custom.dict",
                              "fluid { pvt { compositional { composition {"
                              " methane { fraction 0.8; Tc 190.564;"
                              " Pc 4.5992e6; omega 0.0115;"
                              " molarMass 0.016043; } propane 0.15;"
                              " nHexane 0.05; } } } }\n"),
                          "zonecustom"),
             "must be a mole fraction number")
expect_fatal("coupledFlash non-word",
             must_replace(base, "coupledFlash true; }",
                          "coupledFlash 5; }", "cfnum"),
             "coupledFlash wants true or false")
expect_fatal("coupledFlash unknown word",
             must_replace(base, "coupledFlash true; }",
                          "coupledFlash maybe; }", "cfword"),
             "coupledFlash wants true or false")
expect_fatal("coupledFlash without real gas",
             must_replace(base, "    eos pengRobinson;\n", "", "noeos"),
             "coupledFlash true needs composition eos pengRobinson")
expect_fatal("overlapping zones",
             must_replace(base, "Heavy { from 50;", "Heavy { from 40;",
                          "overlap"),
             "overlap")
expect_fatal("zone covers no section",
             must_replace(base, "Light { from 0;  to 50;",
                          "Light { from 0; to 4;", "cover0"),
             "covers no section")
expect_fatal("two zones claim one section centre",
             must_replace(
                 must_replace(base, "sections 10;", "sections 5;", "sec5"),
                 "Light { from 0;  to 50;", "Light { from 0; to 50;",
                 "claim"),
             "both cover section 2")

print("")
print("checks: %d, failures: %d" % (NCHECK, len(FAILS)))
if FAILS:
    raise SystemExit(1)
print("ALL GREEN")
