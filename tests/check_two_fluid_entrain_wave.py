#!/usr/bin/env python3
"""5.564 (ENTRAINWAVE): Ishii-Mishima droplet entrainment with the
Kelvin-Helmholtz wave-inception gate in the `entrainment{}` block of the
1D two-fluid kernel (chflow-1d-twofluid).

  law ishiiMishima; surfaceTension sigma; waveInception yes|no;
    jG = (1-alpha) vG,   jL = F(alpha) = US alpha^2 + (VM - US) alpha,
    We = rhoG jG^2 D / sigma,  Re_L = rhoL jL D / muL,
    E_eq = tanh(7.25e-7 We^1.25 Re_L^0.25)   (Ishii & Mishima 1989);
    gate (waveInception yes): E_eq = 0 unless
    |vG - vL| > U_KH = (4 g sigma (rhoL - rhoG) / rhoG^2)^(1/4).
  law linear (default, or key absent): the pre-5.564 ramp law.

The checker replays the full Godunov film/droplet transport + relaxation
from the deck's initial state (alpha, water, droplet fraction d) cell by
cell and frame by frame, and pins:
  Part A (case.dict, slip 2.0 > U_KH 0.9902, gate open): every frame
    alpha/water/entr/vsl/vsg replayed to 1e-9; E_eq = 0.42670 on the closed
    form; holdup stays alpha* = 0.13278223089; droplet fraction rises from
    0.05 towards E_eq downstream (cell 4 > cell 0 > 0.05).
  Part B (gate shut: slip 0.3 < U_KH, waveInception yes): E_eq = 0 every
    cell, the droplet fraction decays below 0.05; replay closes.
  Part C (twin): `waveInception no` on the Part A deck is frame-for-frame
    identical (the gate was open there anyway).
  Part D (sigma 0.01 -> 0.02): We halves, E_eq drops, replay closes.
  Part E (default law): `law linear;` and deleting the law keys are
    byte-identical to each other and move the frames away from Part A.
  Part F: malformed declarations refused loudly.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-entw-")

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


N = 5
DX = 1.0
DT = 0.1
D = 0.1
VSL, VSG = 0.5, 5.0
VM = VSL + VSG
PHI_IN, PHI0 = 0.25, 0.25
E_IN, E0 = 0.05, 0.05
A0 = 0.132782230894
TAU = 8.0
RHOL, RHOG, MUL, MUG = 1000.0, 20.0, 0.001, 1e-5


def godunov(qa, qb, qc, aL, aR):
    fL = qc + aL * (qb + qa * aL)
    if aL == aR:
        return fL
    fR = qc + aR * (qb + qa * aR)
    shock = (aL > aR) if qa > 0 else (aL < aR)
    if shock:
        s = (fL - fR) / (aL - aR)
        return fL if s >= 0 else fR
    if qa == 0:
        return fL if qb >= 0 else fR
    sonic = -qb / (2.0 * qa)
    lo, hi = min(aL, aR), max(aL, aR)
    a = min(max(sonic, lo), hi)
    return qc + a * (qb + qa * a)


def u_kh(sigma):
    return (4.0 * 9.81 * sigma * (RHOL - RHOG) / (RHOG * RHOG)) ** 0.25


def e_eq_of(a, US, sigma, gate, law="ishiiMishima"):
    vg = VM + US * a
    jL = US * a * a + (VM - US) * a
    if law == "linear":
        return min(max((vg - 0.0) / 1.0, 0.0), 1.0)
    jG = (1.0 - a) * vg
    if gate:
        vL = jL / a if a > 1e-12 else 0.0
        if not (abs(vg - vL) > u_kh(sigma)):
            return 0.0
    if not (jG > 0.0 and jL > 0.0):
        return 0.0
    we = RHOG * jG * jG * D / sigma
    reL = RHOL * jL * D / MUL
    return min(max(math.tanh(7.25e-7 * we ** 1.25 * reL ** 0.25), 0.0),
               1.0)


def parse(out):
    frames = []
    cur = None
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(tok[1]), "vm": float(tok[3]),
                   "dp": float(tok[5]), "cells": []}
        elif cur is None:
            continue
        elif tok[0] == "cell":
            c = {"alpha": float(tok[3]), "water": float(tok[5]),
                 "vsl": float(tok[7]), "vsg": float(tok[9])}
            for k in range(10, len(tok), 2):
                c[tok[k]] = float(tok[k + 1])
            cur["cells"].append(c)
    if cur is not None:
        frames.append(cur)
    return frames


def replay(frames, US, sigma, gate, law="ishiiMishima"):
    qa, qb, qc = US, VM - US, 0.0
    ga, gb, gc = -US, US - VM, VM
    alpha = [A0] * N
    water = [PHI0] * N
    entr = [E0] * N
    err = dict(alpha=0.0, water=0.0, entr=0.0, vsl=0.0, vsg=0.0)
    steps = 0
    for fr in frames:
        want = int(round(fr["t"] / DT))
        while steps < want:
            flux = ([VSL]
                    + [godunov(qa, qb, qc, alpha[j - 1], alpha[j])
                       for j in range(1, N)]
                    + [qc + alpha[-1] * (qb + qa * alpha[-1])])
            gvol = ([VSG]
                    + [VM - f for f in flux[1:]]
                    + [gc + alpha[-1] * (gb + ga * alpha[-1])])
            wflux = [PHI_IN * flux[0]]
            for j in range(1, N):
                wflux.append((water[j - 1] if flux[j] >= 0 else water[j])
                             * flux[j])
            wflux.append(water[-1] * flux[N])
            dflux = [E_IN * flux[0]]
            for j in range(1, N):
                if gvol[j] > 0:
                    dflux.append(alpha[j - 1] * entr[j - 1]
                                 * (VM + US * alpha[j - 1]))
                elif gvol[j] < 0:
                    dflux.append(alpha[j] * entr[j]
                                 * (VM + US * alpha[j]))
                else:
                    dflux.append(0.0)
            dflux.append(alpha[-1] * entr[-1] * (VM + US * alpha[-1])
                         if gvol[N] > 0 else 0.0)
            new = []
            for i in range(N):
                na = alpha[i] + DT / DX * (flux[i] - flux[i + 1])
                naf = (alpha[i] * water[i]
                       + DT / DX * (wflux[i] - wflux[i + 1]))
                nqe = (alpha[i] * entr[i]
                       + DT / DX * (dflux[i] - dflux[i + 1]))
                cap = max(na, 0.0)
                na = min(max(na, 0.0), 1.0)
                naf = min(max(naf, 0.0), cap)
                nqe = min(max(nqe, 0.0), cap)
                new.append((na, naf / cap if cap > 1e-9 else 0.0,
                            nqe / cap if cap > 1e-9 else 0.0))
            alpha = [v[0] for v in new]
            water = [v[1] for v in new]
            entr = [v[2] for v in new]
            for i in range(N):
                if alpha[i] > 1e-9:
                    e_eq = e_eq_of(alpha[i], US, sigma, gate, law)
                    entr[i] += (e_eq - entr[i]) * DT / (TAU + DT)
            steps += 1
        for i in range(N):
            c = fr["cells"][i]
            err["alpha"] = max(err["alpha"],
                               abs(c["alpha"] - alpha[i])
                               / max(1.0, abs(alpha[i])))
            err["water"] = max(err["water"],
                               abs(c["water"] - water[i])
                               / max(1.0, abs(water[i])))
            err["entr"] = max(err["entr"],
                              abs(c["entr"] - entr[i])
                              / max(1.0, abs(entr[i])))
            err["vsl"] = max(err["vsl"], abs(c["vsl"] - flux_of(qa, qb, qc,
                                                                alpha[i])))
            err["vsg"] = max(err["vsg"], abs(c["vsg"] - (VM - flux_of(
                qa, qb, qc, alpha[i]))))
    return err


def flux_of(qa, qb, qc, a):
    return qc + a * (qb + qa * a)


def run_text(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    out = r.stdout + r.stderr
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s" % (tag, r.returncode,
                                                     out[-1500:]))
    return out, r.returncode


def body(out):
    lines = out.splitlines()
    for k, ln in enumerate(lines):
        tok = ln.replace("[chflow]", "").split()
        if tok[:2] == ["t", "0"]:
            return "\n".join(lines[k:])
    return out


with open(CASE, encoding="utf-8") as fh:
    TEXT = fh.read()

LAW_BLOCK = ("    law ishiiMishima;\n    surfaceTension 0.01;\n"
             "    waveInception yes;\n")
if LAW_BLOCK not in TEXT:
    raise SystemExit("checker: base deck law block not found")
SIGMA = 0.01
UKH = u_kh(SIGMA)

print("Part A: Ishii-Mishima with the KH gate open (slip 2.0 > U_KH %.4f)"
      % UKH)
outA, _ = run_text(TEXT, "A_ishii")
frA = parse(outA)
check(len(frA) == 21, "A: 21 frames expected (t=0..2), got %d" % len(frA))
wA = replay(frA, 2.0, SIGMA, True)
for k in ("alpha", "water", "entr", "vsl", "vsg"):
    check(wA[k] < 1e-9, "A: %s replay closes (max %.3e)" % (k, wA[k]))
e_closed = math.tanh(7.25e-7 * 5000.0 ** 1.25 * 50000.0 ** 0.25)
e_mod = e_eq_of(A0, 2.0, SIGMA, True)
check(abs(e_mod - e_closed) < 1e-12,
      "A: E_eq(alpha*) = tanh(7.25e-7 We^1.25 ReL^0.25) = %.8f" % e_mod)
check(abs(e_mod - 0.42670) < 1e-4,
      "A: E_eq matches the closed-form anchor 0.42670 (%.8f)" % e_mod)
vG = VM + 2.0 * A0
check(abs((1.0 - A0) * vG - 5.0) < 1e-6 and abs(2 * A0 * A0 + 3.5 * A0 - 0.5)
      < 1e-6, "A: steady holdup alpha* keeps jG = vsg = 5.0, jL = vsl = 0.5")
eA = [frA[-1]["cells"][i]["entr"] for i in range(N)]
check(eA[-1] > 0.05 and eA[4] > eA[3] > eA[2] > eA[1] and eA[-1] > eA[0],
      "A: droplet fraction rises above 0.05 and develops monotonically"
      " from cell 1 downstream (cell0 %.6f -> cell4 %.6f; inlet mixing"
      " cell %.6f)" % (eA[1], eA[-1], eA[0]))
check(all(x < e_mod for x in eA),
      "A: every cell still below E_eq %.5f at t=2 (max %.6f)"
      % (e_mod, max(eA)))
check(all(abs(frA[-1]["cells"][i]["alpha"] - A0) < 1e-7 for i in range(N)),
      "A: holdup holds alpha* across cells")
check(all(abs(c["vsl"] + c["vsg"] - VM) < 1e-9
          for fr in frA for c in fr["cells"]),
      "A: superficial fluxes sum to vm = 5.5 on every cell/frame")
ok("Part A complete")

print("Part B: gate shut (slip 0.3 < U_KH)")
B = TEXT.replace("slipVelocity 2.0;", "slipVelocity 0.3;")
outB, _ = run_text(B, "B_shut")
frB = parse(outB)
wB = replay(frB, 0.3, SIGMA, True)
for k in ("alpha", "water", "entr", "vsl", "vsg"):
    check(wB[k] < 1e-9, "B: %s replay closes (max %.3e)" % (k, wB[k]))
e_set = e_eq_of(0.09566, 0.3, SIGMA, True)
check(e_set == 0.0 and 0.3 < UKH,
      "B: relative speed 0.3 < U_KH %.4f -> E_eq = 0 (got %.3e)"
      % (UKH, e_set))
eB = [frB[-1]["cells"][i]["entr"] for i in range(N)]
check(max(eB) < E0 and sum(eB) / N < 0.8 * sum(eA) / N,
      "B: droplet fraction decays below its 0.05 start and stays under"
      " the open-gate arm (max %.5f vs %.5f, mean %.5f vs %.5f)"
      % (max(eB), max(eA), sum(eB) / N, sum(eA) / N))
check(eB[-1] < eB[0],
      "B: with E_eq = 0 the downstream cell decays fastest (%.5f < %.5f)"
      % (eB[-1], eB[0]))
ok("Part B complete")

print("Part C: twin -- waveInception no on the Part A deck")
C = TEXT.replace("waveInception yes;", "waveInception no;")
outC, _ = run_text(C, "C_nogate")
check(body(outC) == body(outA),
      "C: gate-open arm is frame-for-frame identical to waveInception no")
ok("Part C complete")

print("Part D: surface tension 0.01 -> 0.02")
Dk = TEXT.replace("surfaceTension 0.01;", "surfaceTension 0.02;")
outD, _ = run_text(Dk, "D_sigma")
frD = parse(outD)
wD = replay(frD, 2.0, 0.02, True)
for k in ("alpha", "water", "entr", "vsl", "vsg"):
    check(wD[k] < 1e-9, "D: %s replay closes (max %.3e)" % (k, wD[k]))
e_mod2 = e_eq_of(A0, 2.0, 0.02, True)
check(e_mod2 < e_mod,
      "D: doubling sigma halves We and lowers E_eq (%.8f < %.8f)"
      % (e_mod2, e_mod))
check(max(frD[-1]["cells"][i]["entr"] for i in range(N)) < max(eA),
      "D: less entrainment builds up with the higher surface tension")
ok("Part D complete")

print("Part E: default law twins")
lin = TEXT.replace(LAW_BLOCK, "    law linear;\n")
non = TEXT.replace(LAW_BLOCK, "")
outL, _ = run_text(lin, "E_lin")
outN, _ = run_text(non, "E_nolaw")
check(body(outL) == body(outN),
      "E: `law linear;` is byte-identical to the deleted law keys")
check(body(outL) != body(outA),
      "E: the linear law moves the frames away from Ishii-Mishima")
frL = parse(outL)
eL = [frL[-1]["cells"][i]["entr"] for i in range(N)]
check(max(eL) > 0.12 and max(eL) < 1.0 and eL[-1] > eL[0],
      "E: the linear ramp (vCrit 0, vRef 1, E_eq = 1 here) develops a"
      " transport-limited profile (cell0 %.4f .. cell4 %.4f)"
      % (eL[0], eL[-1]))
wL = replay(frL, 2.0, SIGMA, False, "linear")
for k in ("alpha", "water", "entr"):
    check(wL[k] < 1e-9, "E: linear-law %s replay closes (max %.3e)"
          % (k, wL[k]))
ok("Part E complete")

print("Part F: refusals")
refusals = [
    ("bad_law", TEXT.replace("law ishiiMishima;", "law filmwise;"),
     "entrainment law must be linear or ishiiMishima (got 'filmwise')"),
    ("num_law", TEXT.replace("law ishiiMishima;", "law 7;"),
     "entrainment law must be linear or ishiiMishima (got '7')"),
    ("no_sigma", TEXT.replace("    surfaceTension 0.01;\n", ""),
     "entrainment law ishiiMishima needs surfaceTension"),
    ("zero_sigma", TEXT.replace("surfaceTension 0.01;", "surfaceTension 0;"),
     "entrainment surfaceTension must be positive and finite"),
    ("neg_sigma", TEXT.replace("surfaceTension 0.01;",
                               "surfaceTension -0.01;"),
     "entrainment surfaceTension must be positive and finite"),
    ("sigma_linear", lin.replace("law linear;",
                                 "law linear; surfaceTension 0.01;"),
     "entrainment surfaceTension belongs to law ishiiMishima"),
    ("gate_linear", lin.replace("law linear;",
                                "law linear; waveInception yes;"),
     "entrainment waveInception belongs to law ishiiMishima"),
    ("gate_word", TEXT.replace("waveInception yes;", "waveInception maybe;"),
     "entrainment waveInception must be yes or no"),
    ("unknown_key", TEXT.replace("relaxTime 8;", "relaxTime 8; flavour 1;"),
     "entrainment declares unknown key 'flavour'"),
]
for tag, text, needle in refusals:
    out_r, rc_r = run_text(text, tag, expect_zero=False)
    check(rc_r != 0 and needle in out_r, "F: %s refused (%s)"
          % (tag, needle))
ok("Part F complete: %d refusals" % len(refusals))

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nPASS: %d checks -- Ishii-Mishima entrainment (E_eq = %.5f on the"
      " closed form) + K-H wave-inception gate replay the full Godunov"
      " film/droplet transport cell by cell to 1e-9 (gate open 2.0 > %.4f,"
      " gate shut 0.3), sigma scaling, the gate twin and the default-law"
      " twin hold, and %d malformed declarations are refused"
      % (NCHECK, e_mod, UKH, len(refusals)))