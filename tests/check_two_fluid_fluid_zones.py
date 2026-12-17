#!/usr/bin/env python3
"""5.516 (FLUIDZONE): initial fluid zones along a transient two-fluid line
(chflow-1d-twofluid).

usage: check_two_fluid_fluid_zones.py <exe> <case.dict> <caseStatic.dict>

The kernel change: `composition { zones { <name> { from m; to m; <comp>
frac; ... } } }` declares OPT-IN initial fluid zones along the pipe. Every
section whose centre lies in a zone's metric [from, to] range (the
initial.fills cell-centre convention) starts with that zone's own complete,
normalised mole-fraction vector over the declared component set; sections no
zone covers keep the declared feed z0. The zone only sets the INITIAL
transported liquid composition compZ_ (and the REALEOS gas-composition seed
compY_): the existing per-cell PR flash and the existing upwind composition
advection then carry it, and the inlet boundary's inflow composition is still
`zInlet` (defaults to the declared feed). Without zones every cell starts at
z0 and the report is byte-identical.

Part A (case.dict): the 10-section pressure-driven line of the 5.101
composition case (12 MPa fixed-pressure inlet, 2 MPa outlet, slip 0 -> uniform
stationary holdup 0.5). Declared feed is light 0.5/0.3/0.2; a heavy zone
0.1/0.3/0.6 fills [50,100] m while [0,50] m is declared light; the inlet
carries heavy zInlet (0.1 0.3 0.6). The checker

  * reproduces t=0 zone assignment cell by cell and then replicates the
    kernel's upwind z recursion from the reported vm on every frame, plus the
    global component balance of every step from the reported frames;
  * re-derives every cell's flash from the published Peng-Robinson relations
    (no cf_pvt call) at the reported (z, T, p) and compares beta;
  * applies the Wilson-K single-phase clamps independently on every cell of
    every frame and witnesses all-liquid and two-phase cells coexisting;
  * proves the degenerate twins: no zones == a zone equal to z0 over the
    whole pipe == a [0,50] m zone equal to z0, and a [50,100] m heavy-only
    zone == the two-zone deck (uncovered cells keep the declared feed),
    byte-identical after the zone declaration lines are removed;
  * proves the inlet default: with zInlet removed the recursion runs with the
    declared feed z0 on inflow and matches every frame;
  * pins the loud refusals (unknown key, missing/extra component, negative,
    sum != 1, from > to, negative from, non-scalar component, non-scalar
    from, missing from/to, emptying `zones`, scalar `zones`, overlapping
    zones, zone covering no section, section centre claimed by two zones).

Part B (caseStatic.dict): a sealed resting uniform line (p = rhoG gasR T =
3 MPa, holdup 0.5, no flux) with three zones at the SAME (T, p): light
(0.98/0.02/0) all vapour, middle (0.2/0.3/0.5) two-phase, heavy (0/0.1/0.9)
all liquid. Every frame keeps the three different flashes side by side,
the independent PR flash matches beta to 1e-9, and the Wilson clamps pin
beta == 1 / 0 < beta < 1 / beta == 0 from composition alone.

Part C: the same sealed deck with `eos pengRobinson` added. Zones seed the
gas-phase composition y per zone; each frame every cell's reported p is the
independent PR state at its reported (rhoG, y) and its reported flash
(comp, y, rL) is the independent flash of (z, T, p_prev), i.e. the zones
compose with the 5.483 real-gas closure and yield three distinct pressures
from the same uniform gas density.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE, CASE_STATIC = [os.path.abspath(a) for a in sys.argv[1:4]]
TMP = tempfile.mkdtemp(prefix="chflow-fluidzones-")

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)
    return bool(cond)


def near(a, b, rtol=0.0, atol=0.0):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


# ---------------------------------------------------------------- PR kernel --
# Published Peng-Robinson (1976/77) relations, mirrored from the component
# data in src/pvt/src/components.cpp (MW [kg/mol], Tc [K], Pc [Pa], omega);
# no call into chflow-pvt or cf_pvt.
R = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
SQRT2 = 1.4142135623730951
COMP = {
    "methane": (16.043e-3, 190.564, 45.992e5, 0.0115),
    "propane": (44.097e-3, 369.834, 42.477e5, 0.1523),
    "nHexane": (86.178e-3, 507.600, 30.250e5, 0.3013),
}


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
    """Isothermal TP flash mirroring src/pvt/src/flash.cpp."""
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
    return RT / (v - b) - a / D


# ------------------------------------------------------------- case parsing --
def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout or "", r.stderr or ""


def run_file(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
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
        if tok[0] == "twoFluid" and len(tok) >= 3 and tok[1] == "composition" \
                and tok[2] == "zone":
            name = tok[3]
            fr = float(tok[5])
            to = float(tok[7])
            z = []
            k = 8
            while k + 1 < len(tok):
                z.append(float(tok[k + 1]))
                k += 2
            zones.append(dict(name=name, fr=fr, to=to, z=z))
        elif tok[0] == "twoFluid" and len(tok) >= 3 \
                and tok[1] == "composition:":
            decl = line
        elif tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "vm": float(tok[3]),
                           "cells": []})
        elif tok[0] == "cell" and frames:
            c, key = {}, None
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    c[key] = float(w)
                    key = None
            frames[-1]["cells"].append(c)
    return frames, zones, decl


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


def norm_blob(blob):
    out = []
    for ln in blob.splitlines():
        if "twoFluid composition zone" in ln:
            continue
        out.append(re.sub(r" zones \d+$", "", ln))
    return out


def expect_fatal(name, text, needle):
    rc, blob, err = run_text(text, "rej_" + re.sub(r"\W+", "_", name))
    msg = (blob + "\n" + err).lower()
    okc = rc != 0 and ("error" in msg or "fatal" in msg) \
        and (needle is None or needle.lower() in msg)
    check(okc, "rejection '%s' expected %r, rc=%d msg=%s"
          % (name, needle, rc, msg.strip()[-200:]))


names = ["methane", "propane", "nHexane"]
T0 = 300.0

# =============================================================== Part A =====
textA = open(CASE, encoding="utf-8").read()
stdoutA = run_file(CASE)
frames, zones, decl = parse(stdoutA)
N, DX, A0, DT = 10, 10.0, 0.5, 0.1
Z0 = [0.5, 0.3, 0.2]
ZHEAVY = [0.1, 0.3, 0.6]
ZIN = [0.1, 0.3, 0.6]

# --- declarations ---
check(decl is not None and "zones 2" in decl,
      "composition declaration must carry 'zones 2': %r" % decl)
check(len(zones) == 2, "expected 2 zone declaration lines, got %d" % len(zones))
if len(zones) == 2:
    check(zones[0]["name"] == "light" and zones[0]["fr"] == 0.0
          and zones[0]["to"] == 50.0
          and all(near(a, b, atol=1e-12)
                  for a, b in zip(zones[0]["z"], Z0)),
          "light zone declaration mismatch: %r" % zones[0])
    check(zones[1]["name"] == "heavy" and zones[1]["fr"] == 50.0
          and zones[1]["to"] == 100.0
          and all(near(a, b, atol=1e-12)
                  for a, b in zip(zones[1]["z"], ZHEAVY)),
          "heavy zone declaration mismatch: %r" % zones[1])
check(len(frames) >= 2 and len(frames[0]["cells"]) == N,
      "expected >=2 frames of %d cells, got %d frames" % (N, len(frames)))

# --- t=0 zone assignment (centres 5,15,...,95) ---
zexp = [list(Z0 if i < 5 else ZHEAVY) for i in range(N)]
if frames and len(frames[0]["cells"]) == N:
    for i, c in enumerate(frames[0]["cells"]):
        for k in range(3):
            check(near(c["z%d" % k], zexp[i][k], atol=1e-12),
                  "t=0 cell %d z%d: got %.12g want %.12g"
                  % (i, k, c["z%d" % k], zexp[i][k]))
    check(all(abs(sum(c["z%d" % k] for k in range(3)) - 1.0) < 1e-12
              for c in frames[0]["cells"]),
          "t=0 z columns must sum to 1")
    # both zone flashes appear side by side at t=0 (same p, different z)
    bl = frames[0]["cells"][0]["comp"]
    bh = frames[0]["cells"][5]["comp"]
    check(abs(bl - bh) > 0.1,
          "t=0 zone flashes must differ: light %g vs heavy %g" % (bl, bh))
    print("ok:   t=0 zone assignment light[0..4]=0.5/0.3/0.2, "
          "heavy[5..9]=0.1/0.3/0.6; beta light %.9g vs heavy %.9g"
          % (bl, bh))

# --- z recursion + holdup stationary + step component balance ---
okz = True
n_liq = n_two = 0
okw = True
for k, fr in enumerate(frames):
    cells = fr["cells"]
    if k == 0:
        prev_cells = cells
        continue
    for c in cells:
        if abs(c["alpha"] - A0) > 1e-12:
            okz = False
            check(False, "holdup moved: t=%g alpha %.12g" % (fr["t"],
                                                             c["alpha"]))
            break
    F = A0 * fr["vm"]
    ns = [list(c) for c in zexp]
    for i in range(N):
        for kk in range(3):
            fin = F * (ZIN[kk] if i == 0 else zexp[i - 1][kk])
            fout = F * zexp[i][kk]
            content = A0 * zexp[i][kk] + DT / DX * (fin - fout)
            content = min(max(content, 0.0), A0)
            ns[i][kk] = content / A0
    for i in range(N):
        ns[i][2] = 1.0 - ns[i][0] - ns[i][1]
    zexp = ns
    for i, c in enumerate(cells):
        for kk in range(3):
            if not near(c["z%d" % kk], zexp[i][kk], rtol=1e-9, atol=1e-12):
                okz = False
                check(False, "z recursion t=%g cell %d z%d: got %.12g "
                      "want %.12g" % (fr["t"], i, kk, c["z%d" % kk],
                                      zexp[i][kk]))
    # global component balance from the reported frames only
    for kk in range(3):
        tot_prev = sum(A0 * prev_cells[i]["z%d" % kk] for i in range(N))
        tot_new = sum(A0 * cells[i]["z%d" % kk] for i in range(N))
        want = DT / DX * F * (ZIN[kk] - prev_cells[-1]["z%d" % kk])
        if not near(tot_new - tot_prev, want, atol=1e-9 * max(
                1.0, abs(tot_prev))):
            okw = False
            check(False, "component balance t=%g comp %d: d=%.12g want %.12g"
                  % (fr["t"], kk, tot_new - tot_prev, want))
    prev_cells = cells
if okz:
    check(True, "z recursion")
    print("ok:   upwind z recursion from the zoned t=0 state replicated "
          "on all %d frames, holdup stationary" % len(frames))
if okw:
    check(True, "component balance")
    print("ok:   global component balance closes on every step from the "
          "reported frames")

# --- independent PR flash + Wilson clamps on every cell of every frame ---
okf = True
max_beta_err = 0.0
two_liq_coexist = False
for fr in frames:
    cells = fr["cells"]
    has_liq = has_two = False
    for i, c in enumerate(cells):
        zz = [c["z%d" % kk] for kk in range(3)]
        p = c["p"]
        fl = flash(names, zz, T0, p)
        err = abs(fl["beta"] - c["comp"])
        max_beta_err = max(max_beta_err, err)
        if err > 1e-8:
            okf = False
            check(False, "PR flash mismatch t=%g cell %d: reported %.12g "
                  "independent %.12g" % (fr["t"], i, c["comp"], fl["beta"]))
        K = [wilsonK(COMP[nm], T0, p) for nm in names]
        f0 = sum(zz[j] * (K[j] - 1.0) for j in range(3))
        f1 = sum(zz[j] * (K[j] - 1.0) / K[j] for j in range(3))
        beta = c["comp"]
        if f0 < -1e-9 and beta > 1e-12:
            okf = False
            check(False, "Wilson f(0)<0 but beta>0 t=%g cell %d" % (fr["t"], i))
        if f1 > 1e-9 and beta < 1.0 - 1e-12:
            okf = False
            check(False, "Wilson f(1)>0 but beta<1 t=%g cell %d" % (fr["t"], i))
        check(-1e-12 <= beta <= 1.0 + 1e-12,
              "beta outside [0,1] t=%g cell %d: %g" % (fr["t"], i, beta))
        if beta <= 1e-12:
            n_liq += 1
            has_liq = True
        elif beta < 1.0 - 1e-12:
            n_two += 1
            has_two = True
    if has_liq and has_two:
        two_liq_coexist = True
if okf:
    check(True, "PR flash + Wilson")
    print("ok:   independent PR flash matches beta on every cell of every "
          "frame (max |d| %.2e); Wilson clamps hold (%d all-liquid, %d "
          "two-phase cell frames)" % (max_beta_err, n_liq, n_two))
check(two_liq_coexist,
      "all-liquid and two-phase cells must coexist in one frame")
if two_liq_coexist:
    print("ok:   all-liquid (high-p) and two-phase (flashing) cells coexist")

# --- degenerate twins ---
NOZ = replace_block(textA, "zones", [])
rc, dry, err = run_text(NOZ, "nozones")
check(rc == 0, "no-zones twin failed: %s" % err[-200:])
check(all("twoFluid composition zone" not in ln for ln in dry.splitlines())
      and "zones" not in [ln for ln in dry.splitlines()
                          if "twoFluid composition:" in ln][0],
      "no-zones twin must not print zone declarations")
check(norm_blob(stdoutA) != norm_blob(dry),
      "zoned run must differ from the no-zones run")

ONE_FULL = replace_block(textA, "zones", [
    "    zones",
    "    {",
    "        all { from 0; to 100; methane 0.5; propane 0.3; "
    "nHexane 0.2; }",
    "    }",
])
rc2, twin_full, _ = run_text(ONE_FULL, "twin_one_full")
check(rc2 == 0, "single full-pipe z0 zone failed")
check(norm_blob(twin_full) == norm_blob(dry),
      "a zone equal to z0 over the whole pipe must be byte-identical to "
      "no zones")

ONE_LEFT = replace_block(textA, "zones", [
    "    zones",
    "    {",
    "        light { from 0; to 50; methane 0.5; propane 0.3; "
    "nHexane 0.2; }",
    "    }",
])
rc3, twin_left, _ = run_text(ONE_LEFT, "twin_one_left")
check(rc3 == 0, "single [0,50] z0 zone failed")
check(norm_blob(twin_left) == norm_blob(dry),
      "a [0,50] m zone equal to z0 must be byte-identical to no zones "
      "(uncovered cells keep the declared feed)")

ONE_HEAVY = replace_block(textA, "zones", [
    "    zones",
    "    {",
    "        heavy { from 50; to 100; methane 0.1; propane 0.3; "
    "nHexane 0.6; }",
    "    }",
])
rc4, twin_heavy, _ = run_text(ONE_HEAVY, "twin_one_heavy")
check(rc4 == 0, "single [50,100] heavy zone failed")
check(norm_blob(twin_heavy) == norm_blob(stdoutA),
      "a [50,100] m heavy-only zone must equal the two-zone deck "
      "(uncovered cells keep the declared feed)")
if not FAILS:
    print("ok:   degenerate twins: no zones == full-pipe z0 zone == "
          "[0,50] z0 zone; [50,100] heavy == two-zone deck")

# --- inlet default: zInlet removed -> inflow uses the declared feed z0 ---
NOZIN = textA.replace("             zInlet (0.1 0.3 0.6); }", "    }")
rc5, out_nz, err5 = run_text(NOZIN, "no_zInlet")
check(rc5 == 0, "no-zInlet variant failed: %s" % err5[-200:])
frames_nz, _, _ = parse(out_nz)
oknz = True
zexp2 = [list(Z0 if i < 5 else ZHEAVY) for i in range(N)]
for k, fr in enumerate(frames_nz):
    if k == 0:
        continue
    F = A0 * fr["vm"]
    ns = [list(c) for c in zexp2]
    for i in range(N):
        for kk in range(3):
            fin = F * (Z0[kk] if i == 0 else zexp2[i - 1][kk])
            fout = F * zexp2[i][kk]
            content = A0 * zexp2[i][kk] + DT / DX * (fin - fout)
            content = min(max(content, 0.0), A0)
            ns[i][kk] = content / A0
    for i in range(N):
        ns[i][2] = 1.0 - ns[i][0] - ns[i][1]
    zexp2 = ns
    for i, c in enumerate(fr["cells"]):
        for kk in range(3):
            if not near(c["z%d" % kk], zexp2[i][kk], rtol=1e-9, atol=1e-12):
                oknz = False
                check(False, "no-zInlet recursion t=%g cell %d z%d"
                      % (fr["t"], i, kk))
check(oknz, "without zInlet the inlet must carry the declared feed z0")
check(out_nz != stdoutA, "removing zInlet must change the run")
if oknz:
    print("ok:   zInlet default: with zInlet removed inflow carries the "
          "declared feed z0 and the recursion matches every frame")

# --- loud refusals ---
LIGHT = ("        light { from 0;  to 50;  methane 0.5; propane 0.3; "
         "nHexane 0.2; }")
HEAVY = ("        heavy { from 50; to 100; methane 0.1; propane 0.3; "
         "nHexane 0.6; }")
check(LIGHT in textA and HEAVY in textA, "test case layout changed")


def with_heavy(line):
    return textA.replace(HEAVY, line)


expect_fatal("unknown zone key", with_heavy(
    "        heavy { from 50; to 100; methane 0.1; propane 0.3; "
    "nHexane 0.6; alpha 0.2; }"), "unknown key")
expect_fatal("zone missing component", with_heavy(
    "        heavy { from 50; to 100; methane 0.1; nHexane 0.6; }"),
    "missing component")
expect_fatal("zone negative fraction", with_heavy(
    "        heavy { from 50; to 100; methane -0.1; propane 0.3; "
    "nHexane 0.6; }"), "negative mole fraction")
expect_fatal("zone sum != 1", with_heavy(
    "        heavy { from 50; to 100; methane 0.5; propane 0.3; "
    "nHexane 0.6; }"), "sum to 1")
expect_fatal("zone from > to", with_heavy(
    "        heavy { from 100; to 50; methane 0.1; propane 0.3; "
    "nHexane 0.6; }"), "0 <= from <= to")
expect_fatal("zone negative from", with_heavy(
    "        heavy { from -1; to 50; methane 0.1; propane 0.3; "
    "nHexane 0.6; }"), "0 <= from <= to")
expect_fatal("zone overlapping", with_heavy(
    "        heavy { from 45; to 100; methane 0.1; propane 0.3; "
    "nHexane 0.6; }"), "overlap")
expect_fatal("zone covering no section", with_heavy(
    "        heavy { from 101; to 120; methane 0.1; propane 0.3; "
    "nHexane 0.6; }"), "covers no section")
expect_fatal("zone non-scalar component", with_heavy(
    "        heavy { from 50; to 100; methane 0.1; propane oops; "
    "nHexane 0.6; }"), "mole fraction number")
expect_fatal("zone missing to", with_heavy(
    "        heavy { from 50; methane 0.1; propane 0.3; nHexane 0.6; }"),
    "needs from and to")
expect_fatal("zone non-scalar from", with_heavy(
    "        heavy { from fifty; to 100; methane 0.1; propane 0.3; "
    "nHexane 0.6; }"), "from/to must be numbers")
expect_fatal("zone undeclared component", with_heavy(
    "        heavy { from 50; to 100; methane 0.1; propane 0.3; "
    "nHexane 0.6; ethane 0.0; }"), "unknown key")
expect_fatal("empty zones block",
             replace_block(textA, "zones", ["    zones { }"]),
             "declares no zone")
expect_fatal("scalar zones",
             replace_block(textA, "zones", ["    zones 3;"]), "block")
expect_fatal("boundary centre claimed by two zones",
             textA.replace("    sections 10;", "    sections 1;"),
             "both cover section")

# =============================================================== Part B =====
textB = open(CASE_STATIC, encoding="utf-8").read()
stdoutB = run_file(CASE_STATIC)
framesB, zonesB, declB = parse(stdoutB)
ZB = {
    "light": [0.98, 0.02, 0.0],
    "middle": [0.2, 0.3, 0.5],
    "heavy": [0.0, 0.1, 0.9],
}
check(declB is not None and "zones 3" in declB,
      "static declaration must carry 'zones 3': %r" % declB)
check(len(zonesB) == 3, "expected 3 zone decls in static case")
for z in zonesB:
    check(z["name"] in ZB
          and all(near(a, b, atol=1e-12) for a, b in zip(z["z"], ZB[z["name"]])),
          "static zone declaration mismatch: %r" % z)
check(len(framesB) == 11 and all(len(f["cells"]) == 6 for f in framesB),
      "static case expected 11 frames x 6 cells")
okb = True
maxb = 0.0
for fi, fr in enumerate(framesB):
    for i, c in enumerate(fr["cells"]):
        zone = "light" if i < 2 else ("middle" if i < 4 else "heavy")
        zz = ZB[zone]
        for kk in range(3):
            if not near(c["z%d" % kk], zz[kk], atol=1e-12):
                okb = False
                check(False, "static cell %d z%d mismatch at frame %d"
                      % (i, kk, fi))
        # state frozen: sealed uniform line keeps p, alpha, z, beta
        c0 = framesB[0]["cells"][i]
        if not (near(c["alpha"], 0.5, atol=1e-12)
                and near(c["p"], 3.0e6, atol=1e-6)
                and near(c["comp"], c0["comp"], atol=1e-12)):
            okb = False
            check(False, "static state moved at frame %d cell %d" % (fi, i))
        fl = flash(names, zz, T0, c["p"])
        err = abs(fl["beta"] - c["comp"])
        maxb = max(maxb, err)
        if err > 1e-9:
            okb = False
            check(False, "static PR flash mismatch cell %d frame %d: "
                  "reported %.12g independent %.12g"
                  % (i, fi, c["comp"], fl["beta"]))
        K = [wilsonK(COMP[nm], T0, c["p"]) for nm in names]
        f0 = sum(zz[j] * (K[j] - 1.0) for j in range(3))
        f1 = sum(zz[j] * (K[j] - 1.0) / K[j] for j in range(3))
        if zone == "light":
            check(f1 > 1e-9 and near(c["comp"], 1.0, atol=1e-12),
                  "light zone must clamp all-vapour")
        elif zone == "heavy":
            check(f0 < -1e-9 and near(c["comp"], 0.0, atol=1e-12),
                  "heavy zone must clamp all-liquid")
        else:
            check(f0 > 1e-9 and f1 < -1e-9
                  and 1e-6 < c["comp"] < 1.0 - 1e-6,
                  "middle zone must flash two-phase")
check(okb, "static three-zone state frozen and PR flash matches")
if not FAILS:
    c0 = framesB[0]["cells"]
    print("ok:   static three-zone line: p=3 MPa in every cell, beta "
          "light %.12g / middle %.12g / heavy %.12g (independent PR flash "
          "max |d| %.2e), state frozen over %d frames"
          % (c0[0]["comp"], c0[2]["comp"], c0[4]["comp"], maxb,
             len(framesB)))

# =============================================================== Part C =====
textC = textB.replace("    nHexane 0.2;\n    zones",
                      "    nHexane 0.2;\n    eos pengRobinson;\n    zones")
check(textC != textB, "Part C deck edit failed")
rcC, outC, errC = run_text(textC, "static_realeos_zones")
check(rcC == 0, "Part C realeos zones run failed: %s" % errC[-300:])
if rcC == 0:
    framesC, zonesC, declC = parse(outC)
    check(declC is not None and "eos pengRobinson" in declC
          and "zones 3" in declC,
          "Part C declaration must carry eos pengRobinson and zones 3")
    check(len(framesC) == 11, "Part C expected 11 frames")
    okc = True
    maxcp = maxcb = maxcrl = maxcy = 0.0
    p_t0 = []
    for i in range(6):
        zone = "light" if i < 2 else ("middle" if i < 4 else "heavy")
        zz = ZB[zone]
        y = list(zz)  # compY_ seed = per-zone initial compZ_
        for fi, fr in enumerate(framesC):
            c = fr["cells"][i]
            rG = c["rG"]
            if not near(rG, 20.0, atol=1e-9):
                okc = False
                check(False, "Part C rG moved at cell %d frame %d" % (i, fi))
            p_step = pr_pressure(names, y, T0, rG)
            fl = flash(names, zz, T0, p_step)
            y = fl["y"]
            p_rep = pr_pressure(names, y, T0, rG)
            # reported p is the PR state of the reported (rG, y_new)
            maxcp = max(maxcp, abs(c["p"] - p_rep) / p_rep)
            if not near(c["p"], p_rep, rtol=1e-8):
                okc = False
                check(False, "Part C p mismatch cell %d frame %d: "
                      "%.10g vs %.10g" % (i, fi, c["p"], p_rep))
            # reported flash is the flash at (z, T, p_step) of the last y
            maxcb = max(maxcb, abs(c["comp"] - fl["beta"]))
            if not near(c["comp"], fl["beta"], atol=1e-8):
                okc = False
                check(False, "Part C comp mismatch cell %d frame %d: "
                      "%.10g vs %.10g" % (i, fi, c["comp"], fl["beta"]))
            rL_expected = 800.0 if fl["beta"] >= 1.0 - 1e-12 else fl["rhoL"]
            maxcrl = max(maxcrl, abs(c["rL"] - rL_expected)
                         / max(rL_expected, 1.0))
            if not near(c["rL"], rL_expected, rtol=1e-8):
                okc = False
                check(False, "Part C rL mismatch cell %d frame %d: "
                      "%.10g vs %.10g" % (i, fi, c["rL"], rL_expected))
            for kk in range(3):
                maxcy = max(maxcy, abs(c["y%d" % kk] - y[kk]))
                if not near(c["y%d" % kk], y[kk], atol=1e-8):
                    okc = False
                    check(False, "Part C y%d mismatch cell %d frame %d"
                          % (kk, i, fi))
            if fi == 0:
                p_t0.append(c["p"])
    check(okc, "Part C real-gas zones replay failed")
    # the three zones price three distinct PR pressures at the same rhoG
    pl, pm, ph = p_t0[0], p_t0[2], p_t0[4]
    check(pl > 1.5 * pm and pm > 1.5 * ph,
          "Part C zone pressures must be distinct and ordered: %g %g %g"
          % (pl, pm, ph))
    if okc:
        print("ok:   REALEOS zones: per-cell PR p from (rG=20, y) matches "
              "to %.2e; flash replay to %.2e (comp) / %.2e (rL) / %.2e (y); "
              "t=0 pressures light %.6g, middle %.6g, heavy %.6g"
              % (maxcp, maxcb, maxcrl, maxcy, pl, pm, ph))

print()
if FAILS:
    print("FAILED (%d):" % len(FAILS))
    for f in FAILS:
        print("  -", f)
    raise SystemExit(1)
print("fluidZones: %d checks, %d A-frames x %d cells + %d static frames - "
      "all checks passed" % (NCHECK, len(frames), N, len(framesB)))
