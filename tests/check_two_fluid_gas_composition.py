#!/usr/bin/env python3
"""5.550 (GASCOMP): independent gas-phase composition tracer
(chflow-1d-twofluid).

usage: check_two_fluid_gas_composition.py <exe> <caseGas> <caseNoGas>
       <caseGasIdeal>

With `composition { gasComposition true; }` the gas phase carries its own
component MASS fractions gY_k (the last closing by 1 - sum). They are seeded
from the (zone-aware) initial overall composition at t=0, transported upwind
on the gas mass flux gmflux with the content rule
  mG_new * Y_new = clamp(mG_old * Y_old + dt * (gmy[i] - gmy[i+1]),
                         0, mG_new)
and, with `eos pengRobinson`, converted back to mole fractions to price the
PR pressure p = PR(rG, T, massToMole(gY)) instead of the last equilibrium
flash composition y. Without the PR EOS the tracer stays a passive reported
quantity. The checker never calls cf_pvt: the PR state, flash and pressure
are re-derived here from the published relations and the molar masses of the
three declared components.

Part A (caseGas.dict, zones Light/Heavy, inlet zInlet 0.1/0.3/0.6): the
declaration carries the gasComposition suffix and the two fluidZone lines;
t=0 gY columns equal the mole->mass conversion of both zone compositions and
reported y equals massToMole(gY); on every frame y = massToMole(gY),
p = PR(rG, T, y), beta and rL match flash(z, T, p), gY stays bounded with
sum 1, the upwind content recursion and the global gas component and gas
mass ledgers close from the reported frames and face fluxes; the t=0
pressures differ from the no-tracer twin by more than 10 kPa and cell 0's
tracer composition advects toward the inlet.

Part B (caseNoGas.dict, key removed): no gasComposition suffix, no gY
columns, and every cell follows the 5.549 lagged PR relation
y_j = flash(z, T, p_used).y with p_used = PR(rG, T, y_{j-1}); the state
report is byte-identical to the 5.549 fluidZones twin (caseTwin.dict) after
stripping declaration lines, and declaring gasComposition false reproduces
caseNoGas byte-for-byte while gasComposition false still accepts a zone
coupledFlash true override.

Part C (caseGasIdeal.dict, no eos pengRobinson): only the gY columns appear
(no y/rG/rL); t=0 gY equals the mole->mass conversion of the declared feed
0.5/0.3/0.2; the upwind content recursion, the global gas component and gas
mass ledgers close against the ideal gas density rho = p/(gasR T) and the
boundary ghost densities p/(gasR T); gY stays bounded, sums to 1 and cell 0
advects toward the inlet's mass fractions.

Part D: loud refusals - gasComposition with case-level coupledFlash true,
with a fluidZones zone coupledFlash true, with sixEquation, without the gas
EOS (fluid gasR > 0, tested on the ideal deck), and non-word / unknown-word
gasComposition values.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
EXE, CASE_GAS, CASE_NOGAS, CASE_IDEAL = [
    os.path.abspath(a) for a in sys.argv[1:5]]
CASE_DIR = os.path.dirname(CASE_GAS)
TMP = tempfile.mkdtemp(prefix="chflow-gascomp-")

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
NAMES = ["methane", "propane", "nHexane"]
MW = [COMP[nm][0] for nm in NAMES]


def mole_to_mass(y):
    """Mole fractions -> mass fractions (kernel twoFluidMoleToMass)."""
    s = sum(y)
    yn = [q / s for q in y]
    mbar = sum(yn[k] * MW[k] for k in range(len(y)))
    return [yn[k] * MW[k] / mbar for k in range(len(y))]


def mass_to_mole(Y):
    """Mass fractions -> mole fractions (kernel twoFluidMassToMole)."""
    s = sum(Y)
    Yn = [q / s for q in Y]
    inv = sum(Yn[k] / MW[k] for k in range(len(Y)))
    return [Yn[k] / MW[k] / inv for k in range(len(Y))]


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
    """Isothermal TP flash mirroring src/pvt/src/flash.cpp (Wilson K,
    Rachford-Rice, successive substitution on ln(phi_l/phi_v))."""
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


T = 300.0
GASR = 500.0
Z0 = [0.5, 0.3, 0.2]
ZLIGHT = [0.80, 0.15, 0.05]
ZHEAVY = [0.10, 0.30, 0.60]
ZIN = [0.1, 0.3, 0.6]
PIN, POUT = 4.0e6, 2.0e6
N, DX, DT = 10, 10.0, 0.02
LIGHT_IDX = set(range(5))
IN_GAS_YM = mole_to_mass(ZIN)

out_no = run_file(CASE_NOGAS)
frames_no, _, decl_no = parse(out_no)

# =============================================================== Part A =====
print("Part A: gas-phase mass-fraction tracer transport and EOS pricing")
textA = open(CASE_GAS, encoding="utf-8").read()
outA = run_file(CASE_GAS)
framesA, zonesA, declA = parse(outA)
check(declA is not None and "gasComposition" in declA,
      "caseGas composition declaration must carry gasComposition: %r" % declA)
check(len(zonesA) == 2, "expected 2 fluidZone declarations, got %d"
      % len(zonesA))
check(len(framesA) >= 3 and len(framesA[0]["cells"]) == N,
      "expected >=3 frames of %d cells" % N)
check(all("gY%d" % k in c for fr in framesA for c in fr["cells"]
          for k in range(3)),
      "every cell frame must report the three gY columns")

mlight = mole_to_mass(ZLIGHT)
mheavy = mole_to_mass(ZHEAVY)
for i, c in enumerate(framesA[0]["cells"]):
    zexp = ZLIGHT if i in LIGHT_IDX else ZHEAVY
    mexp = mlight if i in LIGHT_IDX else mheavy
    for k in range(3):
        check(near(c["z%d" % k], zexp[k], atol=1e-12),
              "t=0 cell %d z%d: got %.12g want %.12g"
              % (i, k, c["z%d" % k], zexp[k]))
        check(near(c["gY%d" % k], mexp[k], atol=1e-12),
              "t=0 cell %d gY%d: got %.12g want %.12g"
              % (i, k, c["gY%d" % k], mexp[k]))
    gY0 = [c["gY%d" % k] for k in range(3)]
    check(abs(sum(gY0) - 1.0) < 1e-12,
          "t=0 cell %d gY columns must sum to 1" % i)
    ym0 = mass_to_mole(gY0)
    for k in range(3):
        check(near(c["y%d" % k], ym0[k], atol=1e-12),
              "t=0 cell %d y%d != massToMole(gY): got %.12g want %.12g"
              % (i, k, c["y%d" % k], ym0[k]))
ok("t=0 gY is the mole->mass conversion of each zone composition "
   "(Light %.8f..., Heavy %.8f...) and y = massToMole(gY)"
   % (mlight[0], mheavy[0]))

# state laws on every cell of every frame
max_y = max_p = max_beta = max_rL = 0.0
okbound = True
for fr in framesA:
    for c in fr["cells"]:
        gY = [c["gY%d" % k] for k in range(3)]
        for k in range(3):
            if not (-1e-12 <= gY[k] <= 1.0 + 1e-12):
                okbound = False
                check(False, "gY%d out of [0,1] at t=%g cell %d: %.12g"
                      % (k, fr["t"], c["_i"], gY[k]))
        if abs(sum(gY) - 1.0) > 1e-12:
            okbound = False
            check(False, "gY sum != 1 at t=%g cell %d" % (fr["t"], c["_i"]))
        ym = mass_to_mole(gY)
        y = [c["y%d" % k] for k in range(3)]
        max_y = max(max_y, max(abs(y[k] - ym[k]) for k in range(3)))
        pnew, _ = pr_pressure(NAMES, y, T, c["rG"])
        max_p = max(max_p, abs(c["p"] - pnew) / pnew)
        z = [c["z%d" % k] for k in range(3)]
        fl = flash(NAMES, z, T, c["p"])
        max_beta = max(max_beta, abs(fl["beta"] - c["comp"]))
        rL = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else fl["rhoG"]
        max_rL = max(max_rL, abs(c["rL"] - rL) / rL)
check(okbound, "gas mass fractions stay bounded and sum to 1 on every frame")
check(max_y < 1e-12, "reported y equals massToMole(gY): max %.2e" % max_y)
check(max_p < 1e-8, "PR law p = PR(rG, T, y): max rel %.2e" % max_p)
check(max_beta < 1e-8, "flash beta at the reported p: max %.2e" % max_beta)
check(max_rL < 1e-8, "flash liquid density at the reported p: max %.2e"
      % max_rL)
ok("every cell frame satisfies y = massToMole(gY) (max %.2e), "
   "p = PR(rG, T, y) (max %.2e) and the equilibrium flash of z at that p "
   "(|dbeta| %.2e, |drL|/rL %.2e)"
   % (max_y, max_p, max_beta, max_rL))

# t=0 pressure difference against the no-tracer twin
min_pdiff = min(abs(framesA[0]["cells"][i]["p"]
                    - frames_no[0]["cells"][i]["p"]) for i in range(N))
check(min_pdiff > 1e4,
      "t=0 tracer pressures must differ from the equilibrium twin by > 10 "
      "kPa on every cell (min %.3f Pa)" % min_pdiff)
ok("t=0 tracer pressures differ from the no-tracer twin by at least "
   "%.1f kPa (Light %.1f kPa, Heavy %.1f kPa)"
   % (min_pdiff / 1000.0,
      abs(framesA[0]["cells"][0]["p"] - frames_no[0]["cells"][0]["p"]) / 1e3,
      abs(framesA[0]["cells"][5]["p"] - frames_no[0]["cells"][5]["p"]) / 1e3))


def step_checks(frames, rho_of, ghost, tag):
    """Re-derive the gas tracer recursion from reported frames: gmflux =
    rhoUpwind * G, gmyflux = YUpwind * gmflux, mG*Y content transport. Returns
    (max recursion err, max ledger err, max gas-mass err, clamp count)."""
    max_rec = max_led = max_gbal = 0.0
    nclamp = 0
    prev = None
    for fr in frames:
        cells = fr["cells"]
        if prev is not None:
            G = [fr["faces"][j]["G"] for j in range(N + 1)]
            gm = [0.0] * (N + 1)
            for j in range(N + 1):
                if j == 0:
                    rho = ghost("in", prev, G[j]) if G[j] >= 0.0 \
                        else rho_of(prev["cells"][0])
                elif j == N:
                    rho = rho_of(prev["cells"][N - 1]) if G[j] >= 0.0 \
                        else ghost("out", prev, G[j])
                else:
                    rho = rho_of(prev["cells"][j - 1]) if G[j] >= 0.0 \
                        else rho_of(prev["cells"][j])
                gm[j] = rho * G[j]
            gmy = [[0.0] * (N + 1) for _ in range(3)]
            for j in range(N + 1):
                if gm[j] == 0.0:
                    continue
                for k in range(3):
                    if j == 0:
                        Yf = IN_GAS_YM[k] if gm[0] >= 0.0 \
                            else prev["cells"][0]["gY%d" % k]
                    elif j == N:
                        Yf = prev["cells"][N - 1]["gY%d" % k]
                    else:
                        Yf = prev["cells"][j - 1]["gY%d" % k] \
                            if gm[j] >= 0.0 else prev["cells"][j]["gY%d" % k]
                    gmy[k][j] = Yf * gm[j]

            def mG(c):
                return rho_of(c) * (1.0 - c["alpha"]) * DX

            oldm = sum(mG(prev["cells"][i]) for i in range(N))
            newm = sum(mG(cells[i]) for i in range(N))
            max_gbal = max(max_gbal, abs((newm - oldm) - DT * (gm[0] - gm[N])))
            for k in range(3):
                oldtot = sum(mG(prev["cells"][i])
                             * prev["cells"][i]["gY%d" % k] for i in range(N))
                newtot = sum(mG(cells[i]) * cells[i]["gY%d" % k]
                             for i in range(N))
                max_led = max(max_led, abs((newtot - oldtot)
                                           - DT * (gmy[k][0] - gmy[k][N])))
                for i, c in enumerate(cells):
                    mGold, mGnew = mG(prev["cells"][i]), mG(c)
                    raw = mGold * prev["cells"][i]["gY%d" % k] \
                        + DT * (gmy[k][i] - gmy[k][i + 1])
                    if raw < -1e-6 or raw > mGnew + 1e-6:
                        nclamp += 1
                    cNew = min(max(raw, 0.0), mGnew)
                    want = cNew / mGnew if mGnew > 1e-9 \
                        else prev["cells"][i]["gY%d" % k]
                    max_rec = max(max_rec, abs(c["gY%d" % k] - want))
        prev = fr
    check(max_rec < 1e-9, "%s tracer recursion: max %.2e" % (tag, max_rec))
    check(max_led < 1e-8, "%s component ledger: max %.2e" % (tag, max_led))
    check(max_gbal < 1e-8, "%s gas mass ledger: max %.2e" % (tag, max_gbal))
    return max_rec, max_led, max_gbal, nclamp


def real_ghost(side, prev, g):
    y = [prev["cells"][0 if side == "in" else N - 1]["y%d" % k]
         for k in range(3)]
    return pr_vapour_density(NAMES, y, T, PIN if side == "in" else POUT)


max_rec, max_led, max_gbal, nclamp = step_checks(
    framesA, lambda c: c["rG"], real_ghost, "real-gas")
check(nclamp == 0, "real-gas content clamp must never trigger (got %d)"
      % nclamp)
ok("gas tracer recursion (max %.2e), gas component ledger (max %.2e) and gas "
   "mass ledger (max %.2e) close on all %d frames with upwind boundary "
   "ghost densities" % (max_rec, max_led, max_gbal, len(framesA)))

g0_first = framesA[0]["cells"][0]["gY0"]
g0_last = framesA[-1]["cells"][0]["gY0"]
check(g0_last < g0_first - 0.05,
      "cell 0 gY0 must advect toward the inlet mass fraction: %.6g -> %.6g"
      % (g0_first, g0_last))
ok("cell 0 gY0 advects from %.6f toward the inlet's %.6f (now %.6f)"
   % (g0_first, IN_GAS_YM[0], g0_last))

# =============================================================== Part B =====
print("Part B: key removed restores the 5.549 equilibrium flash path")
check(decl_no is not None and "gasComposition" not in decl_no,
      "caseNoGas declaration must not carry gasComposition: %r" % decl_no)
check(all("gY0" not in c for fr in frames_no for c in fr["cells"]),
      "caseNoGas must not report gY columns")
max_y = max_b = max_p = max_rL = 0.0
prevY = None
for fr in frames_no:
    curY = {}
    for c in fr["cells"]:
        i = c["_i"]
        z = [c["z%d" % k] for k in range(3)]
        y = [c["y%d" % k] for k in range(3)]
        yprev = z if prevY is None else prevY[i]
        pused, _ = pr_pressure(NAMES, yprev, T, c["rG"])
        fl = flash(NAMES, z, T, pused)
        max_y = max(max_y, max(abs(fl["y"][k] - y[k]) for k in range(3)))
        max_b = max(max_b, abs(fl["beta"] - c["comp"]))
        pnew, _ = pr_pressure(NAMES, y, T, c["rG"])
        max_p = max(max_p, abs(c["p"] - pnew) / pnew)
        rL = fl["rhoL"] if fl["beta"] < 1.0 - 1e-12 else fl["rhoG"]
        max_rL = max(max_rL, abs(c["rL"] - rL) / rL)
        curY[i] = y
    prevY = curY
check(max_y < 1e-8, "lagged relation y_j = flash(z,T,p_used).y: max %.2e"
      % max_y)
check(max_b < 1e-8, "lagged flash beta: max %.2e" % max_b)
check(max_p < 1e-8, "PR law p = PR(rG,T,y): max %.2e" % max_p)
check(max_rL < 1e-8, "lagged liquid density: max %.2e" % max_rL)
ok("caseNoGas keeps the lagged equilibrium flash relation (max |dy| %.2e, "
   "|dbeta| %.2e, |dp|/p %.2e)" % (max_y, max_b, max_p))

twin = os.path.normpath(os.path.join(
    CASE_DIR, "..", "twoFluidTransientFluidZones", "caseTwin.dict"))
if check(os.path.isfile(twin), "5.549 twin case not found: %s" % twin):
    out_twin = run_file(twin)
    check(strip_decl(out_no) == strip_decl(out_twin),
          "caseNoGas state report must be byte-identical to the 5.549 "
          "fluidZones twin after stripping declaration lines")
    ok("caseNoGas is byte-identical to the 5.549 caseTwin after stripping "
       "declaration lines")

rc_f, blob_f, err_f = run_text(
    must_replace(textA, "gasComposition true;", "gasComposition false;",
                 "gasfalse"),
    "gasfalse", expect_zero=True)
check(blob_f == out_no and err_f == "",
      "gasComposition false must reproduce caseNoGas byte-for-byte")
ok("declaring gasComposition false reproduces caseNoGas byte-for-byte")

rc_z, blob_z, _ = run_text(
    must_replace(
        must_replace(textA, "gasComposition true;", "gasComposition false;",
                     "gashf"),
        'file "zoneLight.dict"; }',
        'file "zoneLight.dict"; coupledFlash true; }', "gaszonecpl"),
    "gasfalse_zonecpl")
check(rc_z == 0 and " gY0 " not in blob_z,
      "gasComposition false must still accept a zone coupledFlash true "
      "override (rc=%d)" % rc_z)
ok("gasComposition false leaves the 5.549 zone coupledFlash route intact")

# =============================================================== Part C =====
print("Part C: ideal-gas line keeps the tracer as a passive reported field")
textC = open(CASE_IDEAL, encoding="utf-8").read()
outC = run_file(CASE_IDEAL)
framesC, zonesC, declC = parse(outC)
check(declC is not None and "gasComposition" in declC
      and "eos" not in declC,
      "caseGasIdeal declaration must carry gasComposition but no eos: %r"
      % declC)
check(len(framesC) >= 3 and len(framesC[0]["cells"]) == N,
      "expected >=3 ideal frames of %d cells" % N)
check(all("gY%d" % k in c for fr in framesC for c in fr["cells"]
          for k in range(3)), "ideal frames must report gY columns")
check(all("y0" not in c and "rG" not in c and "rL" not in c
          for fr in framesC for c in fr["cells"]),
      "ideal frames must not report y/rG/rL (no PR EOS)")

m0 = mole_to_mass(Z0)
for i, c in enumerate(framesC[0]["cells"]):
    for k in range(3):
        check(near(c["gY%d" % k], m0[k], atol=1e-12),
              "ideal t=0 cell %d gY%d: got %.12g want %.12g"
              % (i, k, c["gY%d" % k], m0[k]))
    check(near(c["p"], 3.0e6, rtol=1e-9),
          "ideal t=0 cell %d pressure must be 3 MPa (got %.12g)"
          % (i, c["p"]))
ok("ideal t=0 gY equals mole->mass of 0.5/0.3/0.2 (%.8f...) and p = 3 MPa"
   % m0[0])

okbound = True
for fr in framesC:
    for c in fr["cells"]:
        gY = [c["gY%d" % k] for k in range(3)]
        for k in range(3):
            if not (-1e-12 <= gY[k] <= 1.0 + 1e-12):
                okbound = False
        if abs(sum(gY) - 1.0) > 1e-12:
            okbound = False
check(okbound, "ideal gY stays bounded and sums to 1 on every frame")


def ideal_rho(c):
    return c["p"] / (GASR * T)


def ideal_ghost(side, prev, g):
    return (PIN if side == "in" else POUT) / (GASR * T)


max_rec, max_led, max_gbal, nclamp = step_checks(
    framesC, ideal_rho, ideal_ghost, "ideal")
check(nclamp == 0, "ideal content clamp must never trigger (got %d)" % nclamp)
ok("ideal tracer recursion (max %.2e), component ledger (max %.2e) and gas "
   "mass ledger (max %.2e) close on all %d frames"
   % (max_rec, max_led, max_gbal, len(framesC)))

c0_first = framesC[0]["cells"][0]["gY0"]
c0_last = framesC[-1]["cells"][0]["gY0"]
check(c0_last < c0_first - 1e-3,
      "ideal cell 0 gY0 must advect toward the inlet mass fraction: "
      "%.6g -> %.6g" % (c0_first, c0_last))
ok("ideal cell 0 gY0 advects from %.6f toward the inlet's %.6f (now %.6f)"
   % (c0_first, IN_GAS_YM[0], c0_last))

# =============================================================== Part D =====
print("Part D: loud refusals")
base = textA
expect_fatal("coupledFlash conflict",
             must_replace(base, "    gasComposition true;\n",
                          "    gasComposition true;\n    coupledFlash true;\n",
                          "cpl"),
             "conflicts with coupledFlash")
expect_fatal("zone coupledFlash conflict",
             must_replace(base, 'file "zoneLight.dict"; }',
                          'file "zoneLight.dict"; coupledFlash true; }',
                          "zonecpl"),
             "conflicts with fluidZones zone 'Light' coupledFlash true")
six = must_replace(
    base, "closure { stratified off; model wallis; slipVelocity 0; }",
    "closure { model dynamic; interfacialDrag 2.0; }", "sixclo")
six = must_replace(
    six, "time { dt 0.02; endTime 0.3; reportEvery 1; }",
    "sixEquation\n{\n    uG0 3.0;\n    uL0 1.0;\n}\n\n"
    "time { dt 0.02; endTime 0.3; reportEvery 1; }", "sixblock")
expect_fatal("sixEquation conflict", six, "conflicts with sixEquation")
expect_fatal("no gas EOS",
             must_replace(textC, "gasR 500; }", "}", "nogasr"),
             "needs the gas EOS")
expect_fatal("gasComposition non-word",
             must_replace(base, "gasComposition true;", "gasComposition 5;",
                          "gcnum"),
             "gasComposition wants true or false")
expect_fatal("gasComposition unknown word",
             must_replace(base, "gasComposition true;",
                          "gasComposition maybe;", "gcword"),
             "gasComposition wants true or false, got 'maybe'")

print("")
print("checks: %d, failures: %d" % (NCHECK, len(FAILS)))
if FAILS:
    raise SystemExit(1)
print("ALL GREEN")
