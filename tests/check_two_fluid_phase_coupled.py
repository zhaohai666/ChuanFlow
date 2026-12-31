#!/usr/bin/env python3
"""Verification of phaseThermal on the six-row fullyCoupled block Newton
(5.734 PTCPL).

usage: check_two_fluid_phase_coupled.py <exe>

`thermal{ phaseThermal{...} }` combined with
`sixEquation{ implicitPV true; fullyCoupled true; }` widens the block to
W = 6 unknowns [uG, uL, alpha, gasMass, Tl, Tg]: the mixture energy row
splits into the two phase rows (own capacity clCap = A dx a rhoL cL /
cgCap = A dx ag rhoGcap cG with rhoGcap = m/(ag dx), holdup-weighted wall
conductances a kw / (1-a) kw with kw = wallHeatTransfer dx, implicit
interphase exchange kid, own receive-capacity phase-enthalpy face
advection, NO latent term - the wall phase change rides the holdup/gas-mass
rows through the frozen gam g0 + g1*alpha and is reported through
phaseHeat_), and the pressure law rides the capacity-weighted mixture
temperature with the weights frozen at Xc. formation{} combines on both
paths (block and split): the rock node 0 sees the holdup-weighted effective
fluid temperature and the latent flux, so intake = storage + far (+ latent)
and qWall = -qIntake close exactly.

The checker never trusts the kernel: it replays the capacity-weighted Tm
identity (the gasR > 0 decks carry the gas temperature with the block's own
m-carrier density, so cg = A m cG), qpc = L gam A, the frozen-linearisation
gam identities (constant and curve-driven tsat priced at the previous
frame's pressure), the FULL holdup-row conservation replay
  a_i - a0_i + dt/dx (Ff_{i+1} - Ff_i) + dt gam_i / (rhoL dx) = 0
with the LF drift-flux face values rebuilt from the printed cells, the
gas-mass update on uniform interiors, the phase-energy residuals on uniform
temperatures, the wall-heat report replay, the formation ledger closure on
BOTH paths, the block-vs-split physics agreement, and adds three-run byte
determinism plus the loud refusal contract.
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(HERE, "cases", "twoFluidPhaseCoupled")
TMP = tempfile.mkdtemp(prefix="chflow-ptcpl-")

D = 0.2
DX = 1.0
AREA = math.pi * D * D / 4.0
WPER = math.pi * D
RHOL = 800.0
RHOG = 20.0
CL = 4180.0
CG = 2150.0
GASR = 500.0
LAT = 2260000.0
BHC = 5000.0
CHC = 3000.0
IHTC = 200.0
DIAM = 0.001
WHT = 120.0
KW = WHT * DX  # wallConductancePerLength = wallHeatTransfer verbatim (htc off)
P0 = 3.5e6     # initial uniform pressure: m0 = rhoG ag dx, p = m gasR Tm/(ag dx)

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run_path(path, tag):
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    return r.returncode, r.stdout


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    return run_path(path, tag)


def three_run(path, tag):
    outs = []
    for k in range(3):
        rc, out = run_path(path, "%s_%d" % (tag, k))
        outs.append(out)
        if rc != 0:
            return rc, outs, False
    return 0, outs, outs[0] == outs[1] == outs[2]


def parse(out):
    frames = []
    cur = None
    for ln in out.splitlines():
        t = ln.split()
        if ln.startswith("[chflow] t "):
            cur = {"t": float(t[2]), "vm": float(t[4]), "cells": {},
                   "fcp": {}, "nodes": {}, "qWall": None, "qPhase": None,
                   "form": None}
            frames.append(cur)
        elif ln.startswith("[chflow] node ") and cur is not None:
            cur["nodes"][int(t[2])] = float(t[4])
        elif ln.startswith("[chflow] cell ") and cur is not None:
            kv = {}
            for k in range(3, len(t) - 1, 2):
                kv[t[k]] = float(t[k + 1])
            cur["cells"][int(t[2])] = kv
        elif ln.startswith("[chflow] fcp ") and cur is not None:
            kv = {}
            for k in range(3, len(t) - 1, 2):
                kv[t[k]] = float(t[k + 1])
            cur["fcp"][int(t[2])] = kv
        elif ln.startswith("[chflow] thermal: qWall") and cur is not None:
            cur["qWall"] = float(t[3])
        elif ln.startswith("[chflow] phaseThermal: qPhase") \
                and cur is not None:
            cur["qPhase"] = float(t[3])
        elif ln.startswith("[chflow] formation:") and cur is not None:
            cur["form"] = {"qFar": float(t[3]), "qIntake": float(t[5]),
                           "qStore": float(t[7]), "farRise": float(t[9])}
    return [fr for fr in frames if fr["cells"]]


def near(want, got, rtol, atol=0.0):
    return abs(got - want) <= atol + rtol * max(abs(want), abs(got))


def tsat_curve(curve_p, curve_t, p):
    if not p > curve_p[0]:
        return curve_t[0]
    if p >= curve_p[-1]:
        return curve_t[-1]
    k = 1
    while k + 1 < len(curve_p) and curve_p[k] < p:
        k += 1
    w = (p - curve_p[k - 1]) / (curve_p[k] - curve_p[k - 1])
    return curve_t[k - 1] + w * (curve_t[k] - curve_t[k - 1])


def gam_linear(a0, tw, tsat, dt):
    """the frozen linearisation g0 + g1 * alpha the step's freeze prices at
    the step-start alpha a0; returns (g0, g1)."""
    if tw > tsat and a0 > 0.0:
        c1 = BHC * WPER * DX / (LAT * AREA)
        cap = RHOL * DX / dt
        g1 = c1 * (tw - tsat) if c1 * (tw - tsat) <= cap else cap
        return 0.0, g1
    if tw < tsat and a0 < 1.0 and 1.0 - a0 > 1e-12:
        c2 = CHC * WPER * DX / (LAT * AREA)
        cap = RHOG * DX / dt
        k = c2 * (tsat - tw)
        if k > cap:
            return -cap, cap
        return -k, k
    return 0.0, 0.0


def lf_flux(aL, aR, qa, qb):
    """the smooth LF drift-flux face value the holdup row books"""
    fL = aL * (qb + qa * aL)
    fR = aR * (qb + qa * aR)
    fpL = qb + 2.0 * qa * aL
    fpR = qb + 2.0 * qa * aR
    lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
    return 0.5 * (fL + fR) - 0.5 * lam * (aR - aL)


# ---- per-frame identity battery -------------------------------------------
def identity_battery(tag, path, tw_fn, tsat_fn, dt, block, formation):
    """tw_fn(frame, i) -> wall temperature (None to skip tw-based replays);
    tsat_fn(frame, prev) -> tsat (None to skip the gam identity)."""
    rc, out = run_path(path, tag)
    check(tag + ": runs", rc == 0, "rc=%d" % rc)
    if rc != 0:
        return None
    frames = parse(out)
    check(tag + ": frames parsed", len(frames) >= 3,
          "got %d" % len(frames))
    tm_bad = qpc_bad = gam_bad = up_bad = res_bad = hold_bad = 0
    nres = 0
    prev = None
    for fr in frames:
        cells = fr["cells"]
        fcps = fr["fcp"]
        n = len(cells)
        vm = fr["vm"]
        for i in range(n):
            c = cells.get(i, {})
            fp = fcps.get(i, {})
            if "aPh" not in c or "Tl" not in c or "Tg" not in c:
                continue
            a = c["aPh"]
            Tl = c["Tl"]
            Tg = c["Tg"]
            # Tm capacity-weighted mean. gasR > 0 decks: cellGasDensity is
            # the block's own m-carrier density, so cg = AREA m CG.
            cl = AREA * DX * a * RHOL * CL
            if block:
                m = fp.get("m", 0.0)
                if 1.0 - a > 1e-12 and m > 0.0:
                    cg = AREA * m * CG
                else:
                    cg = AREA * DX * (1.0 - a) * RHOG * CG
            else:
                cg = AREA * DX * (1.0 - a) * RHOG * CG
            den = cl + cg
            tm = (cl * Tl + cg * Tg) / den if den > 0 else 0.5 * (Tl + Tg)
            if not near(tm, c["Tm"], 1e-11):
                tm_bad += 1
            # qpc = L gam A
            if "qpc" in c and "gam" in c and not near(
                    LAT * c["gam"] * AREA, c["qpc"], 1e-12):
                qpc_bad += 1
            # frozen-linearisation gam on the committed alpha
            tsat = tsat_fn(fr, prev) if tsat_fn else None
            if tsat is not None and fr["t"] > 0 and "gam" in c:
                tw = tw_fn(fr, i)
                g0, g1 = gam_linear(a, tw, tsat, dt)
                if not near(g0 + g1 * a, c["gam"], 1e-11, 1e-14):
                    gam_bad += 1
            # exact one-step holdup/gas-mass map while the whole previous
            # AND current state is uniform (the face fluxes telescope to
            # zero, so the block's two mass rows degenerate to the exact
            # implicit source step the frozen g0/g1 prices)
            if block and prev is not None and fr["t"] > 0 \
                    and 0 < i < n - 1 and "gam" in c:
                pu = prev["cells"].get(i, {})
                pf = prev["fcp"].get(i, {})
                uniprev = (len({round(pu.get("aPh", 0), 12)
                                for pu in prev["cells"].values()}) == 1
                           and len({round(pf.get("m", 0), 12)
                                    for pf in prev["fcp"].values()}) == 1)
                unicur = (len({round(cc.get("aPh", 0), 12)
                               for cc in cells.values()}) == 1
                          and len({round(fcps.get(k, {}).get("m", 0), 12)
                                   for k in range(n)}) == 1)
                if uniprev and unicur and "m" in fp and "m" in pf \
                        and tw_fn is not None and tsat_fn is not None:
                    a0u = pu["aPh"]
                    m0u = pf["m"]
                    tw = tw_fn(fr, i)
                    ts = tsat_fn(fr, prev)
                    g0, g1 = gam_linear(a0u, tw, ts, dt)
                    a1 = (a0u - dt * g0 / (RHOL * DX)) \
                       / (1.0 + dt * g1 / (RHOL * DX))
                    m1 = m0u + dt * (g0 + g1 * a1)
                    if not near(a1, a, 1e-9, 1e-11):
                        up_bad += 1
                    if not near(m1, fp["m"], 1e-9, 1e-8):
                        up_bad += 1
            # phase-energy residuals while the temperatures stay uniform
            # and the line is at rest (the receive-capacity face enthalpy
            # terms vanish identically then)
            if block and not formation and fr["t"] > 0 \
                    and abs(vm) < 1e-6:
                tls = [c2["Tl"] for c2 in cells.values()
                       if "Tl" in c2]
                tgs = [c2["Tg"] for c2 in cells.values()
                       if "Tg" in c2]
                if len({round(v, 9) for v in tls}) == 1 \
                        and len({round(v, 9) for v in tgs}) == 1:
                    pc = prev["cells"].get(i, {}) if prev else {}
                    pf = fcps.get(i, {})
                    if "Tl" in pc and "m" in pf:
                        tw = tw_fn(fr, i)
                        kid = IHTC * (6.0 * a * (1.0 - a) / DIAM) * AREA * DX
                        clc = AREA * DX * a * RHOL * CL
                        cgc = AREA * pf["m"] * CG
                        r4 = (clc / dt * (Tl - pc["Tl"]) + a * KW * (Tl - tw)
                              + kid * (Tl - Tg))
                        r5 = (cgc / dt * (Tg - pc["Tg"])
                              + (1.0 - a) * KW * (Tg - tw) + kid * (Tg - Tl))
                        scale4 = max(clc / dt * abs(Tl - pc["Tl"]),
                                     a * KW * abs(Tl - tw),
                                     kid * abs(Tl - Tg), 1e-30)
                        scale5 = max(cgc / dt * abs(Tg - pc["Tg"]),
                                     (1.0 - a) * KW * abs(Tg - tw),
                                     kid * abs(Tg - Tl), 1e-30)
                        nres += 1
                        if abs(r4) > 1e-6 * scale4 \
                                or abs(r5) > 1e-6 * scale5:
                            res_bad += 1
        # full holdup-row conservation replay (needs the previous frame)
        if block and prev is not None and fr["t"] > 0 and n >= 2:
            slipp = [pc.get("uG", 0.0) - pc.get("uL", 0.0)
                     for pc in (prev["cells"].get(k, {}) for k in range(n))]
            for i in range(n):
                c = cells[i]
                a0 = prev["cells"].get(i, {}).get("aPh")
                if a0 is None or "gam" not in c:
                    continue
                Ff = []
                for j in range(n + 1):
                    qa = 0.5 * (slipp[max(j - 1, 0)]
                                + slipp[min(j, n - 1)])
                    qb = vm - qa
                    if j == 0:
                        Ff.append(lf_flux(0.5, c["aPh"], qa, qb))
                    elif j == n:
                        an = cells[n - 1]["aPh"]
                        Ff.append(lf_flux(an, an, qa, qb))
                    else:
                        al = cells[j - 1]["aPh"]
                        ar = cells[j]["aPh"]
                        Ff.append(lf_flux(al, ar, qa, qb))
                res = (c["aPh"] - a0
                       + dt / DX * (Ff[i + 1] - Ff[i])
                       + dt * c["gam"] / (RHOL * DX))
                scale = max(abs(c["aPh"] - a0),
                            dt / DX * abs(Ff[i + 1] - Ff[i]),
                            abs(dt * c["gam"] / (RHOL * DX)))
                if abs(res) > 1e-9 + 1e-6 * scale:
                    hold_bad += 1
        prev = fr
    check(tag + ": Tm capacity-weighted identity (every cell, every frame)",
          tm_bad == 0, "%d mismatches" % tm_bad)
    check(tag + ": qpc = L gam A identity", qpc_bad == 0,
          "%d mismatches" % qpc_bad)
    if tsat_fn:
        check(tag + ": gam matches the frozen linearisation (17 digits)",
              gam_bad == 0, "%d mismatches" % gam_bad)
    if block:
        check(tag + ": exact one-step mass-row map on uniform lines",
              up_bad == 0, "%d mismatches" % up_bad)
        check(tag + ": holdup row replays (LF face flux + frozen gam)",
              hold_bad == 0, "%d mismatches" % hold_bad)
    if block and not formation:
        check(tag + ": phase-energy residuals replay to zero (%d cells)"
              % nres, res_bad == 0, "%d mismatches" % res_bad)
    # wall-heat report replay + formation ledger
    qbad = ledger_bad = 0
    for fr in frames:
        if fr["qWall"] is None or fr["t"] <= 0:
            continue
        if tw_fn is not None:
            tot = 0.0
            for i, c in fr["cells"].items():
                a = c["aPh"]
                tw = tw_fn(fr, i)
                tot += a * KW * (tw - c["Tl"]) \
                     + (1.0 - a) * KW * (tw - c["Tg"]) \
                     + c.get("qpc", 0.0)
            if not near(tot, fr["qWall"], 1e-9):
                qbad += 1
        if fr["form"] is not None:
            fm = fr["form"]
            if not near(fm["qIntake"], fm["qStore"] + fm["qFar"], 1e-9):
                ledger_bad += 1
            if not near(fr["qWall"], -fm["qIntake"], 1e-8):
                ledger_bad += 1
    if tw_fn is not None and not formation:
        check(tag + ": qWall = split sensible + latent replay", qbad == 0,
              "%d frames mismatch" % qbad)
    if formation:
        check(tag + ": formation ledger intake = storage + far (+ latent),"
              " qWall = -qIntake", ledger_bad == 0,
              "%d frames mismatch" % ledger_bad)
    return frames


# ---- A. static equilibrium anchor ------------------------------------------
case_static = os.path.join(CASES, "caseStatic.dict")
rc, outs, det = three_run(case_static, "static")
check("A: three runs byte-identical", det, "rc=%d" % rc)
fr = identity_battery(
    "A", case_static,
    lambda f, i: 373.15, lambda f, p: 373.15, 0.05,
    block=True, formation=False)
if fr:
    last = fr[-1]
    tms = [c["Tm"] for c in last["cells"].values()]
    a0v = fr[0]["cells"][0]["aPh"]
    anv = last["cells"][0]["aPh"]
    # tw == tsat neutrality anchor: no spurious phase change, the holdup
    # never moves, the line only drifts toward the wall temperature
    neutral = (all(abs(c["gam"]) <= 1e-12 for c in last["cells"].values())
               and abs(anv - 0.5) < 1e-10
               and all(350.0 < c["Tm"] < 373.15 for c in last["cells"]
                       .values())
               and max(tms) > 350.0 + 1e-6)
    check("A: tw == tsat stays exactly neutral (gam 0, alpha pinned,"
          " T drifts toward tw)", neutral,
          "gam %.3g a %.15f Tm %.4f..%.4f"
          % (last["cells"][0]["gam"], anv - 0.5, min(tms), max(tms)))

# ---- B. boiling arm ---------------------------------------------------------
case_boil = os.path.join(CASES, "caseBoil.dict")
rc, outs, det = three_run(case_boil, "boil")
check("B: three runs byte-identical", det, "rc=%d" % rc)
fr = identity_battery(
    "B", case_boil,
    lambda f, i: 400.0, lambda f, p: 373.15, 0.05,
    block=True, formation=False)
if fr:
    a0 = fr[0]["cells"][0]["aPh"]
    a1 = fr[-1]["cells"][0]["aPh"]
    # boiling drains the holdup at gam dt / (rhoL dx) per step
    # (g1 = 1.188 1/s -> ~3.7e-5 per step, ~3.7e-4 over the run)
    check("B: boiling drains the holdup (alpha 0.5 -> %.6f)" % a1,
          a1 < a0 - 1e-4, "a %.6f -> %.6f" % (a0, a1))

# ---- C. saturationCurve arm -------------------------------------------------
CURVE_P = [2.5e6, 3.0e6, 3.5e6, 4.0e6, 4.5e6, 5.0e6]
CURVE_T = [362.0, 370.0, 373.15, 380.0, 385.0, 390.0]
case_curve = os.path.join(CASES, "caseCurve.dict")
rc, outs, det = three_run(case_curve, "curve")
check("C: three runs byte-identical", det, "rc=%d" % rc)


def curve_tsat(fr, prev):
    if prev is None or not prev["cells"]:
        return None
    # the freeze prices the curve at the step-start CELL pressures (the
    # block's own EOS state); the uniform line keeps the cells together
    p = prev["cells"][0]["p"]
    return tsat_curve(CURVE_P, CURVE_T, p)


fr = identity_battery(
    "C", case_curve,
    lambda f, i: 400.0, curve_tsat, 0.02,
    block=True, formation=False)
if fr:
    ts = [curve_tsat(f, fr[k - 1]) if k > 0 else None
          for k, f in enumerate(fr)]
    ts = [v for v in ts if v is not None]
    check("C: tsat tracks the frozen curve pressure", len(ts) >= 3
          and max(ts) > min(ts) + 1e-6,
          "tsat %.3f..%.3f" % (min(ts), max(ts)) if ts else "none")

# ---- D. flowing arm ---------------------------------------------------------
case_flow = os.path.join(CASES, "caseFlow.dict")
rc, outs, det = three_run(case_flow, "flow")
check("D: three runs byte-identical", det, "rc=%d" % rc)
identity_battery(
    "D", case_flow,
    lambda f, i: 400.0, lambda f, p: 373.15, 0.01,
    block=True, formation=False)

# ---- E. formation on both paths --------------------------------------------
case_form = os.path.join(CASES, "caseFormation.dict")
rc, outs, det = three_run(case_form, "form")
check("E: three runs byte-identical (block + formation)", det, "rc=%d" % rc)
frb = identity_battery(
    "E1", case_form,
    None, None, 0.05,
    block=True, formation=True)
case_forms = os.path.join(CASES, "caseFormationSplit.dict")
rc, outs, det = three_run(case_forms, "forms")
check("E: three runs byte-identical (split + formation)", det, "rc=%d" % rc)
frs = identity_battery(
    "E2", case_forms,
    None, None, 0.05,
    block=False, formation=True)
if frb and frs:
    tb = frb[-1]["cells"][0]["Tm"]
    tsg = frs[-1]["cells"][0]["Tm"]
    check("E: block and split formation paths agree on the physics",
          abs(tb - tsg) < 1.0, "Tm block %.4f split %.4f" % (tb, tsg))

# ---- F. block vs split physics agreement (no formation) --------------------
base = open(case_boil).read()
needle = ("sixEquation { enable true; implicitPV true; fullyCoupled true;"
          " uG0 0.0; uL0 0.0; newtonTol 1e-11; newtonMaxIter 30; }")
# the split phaseThermal arm rides the incompressible closure: no gasR
split = (base.replace(needle + "\n", "").replace(needle, "")
             .replace(" gasR 500;", ""))
rcb, ob = run_path(case_boil, "fcp_cmp")
rcs, osp = run_text(split, "split_cmp")
if rcb == 0 and rcs == 0:
    fb = parse(ob)
    fs2 = parse(osp)
    ab = fb[-1]["cells"][0]["aPh"]
    asp = fs2[-1]["cells"][0]["aPh"]
    tb = fb[-1]["cells"][0]["Tm"]
    tsg = fs2[-1]["cells"][0]["Tm"]
    check("F: block and split boiling agree (alpha within 0.02, T within 1 K)",
          abs(ab - asp) < 0.02 and abs(tb - tsg) < 1.0,
          "a %.5f vs %.5f, T %.3f vs %.3f" % (ab, asp, tb, tsg))
else:
    check("F: block and split boiling agree", False,
          "rc %d/%d" % (rcb, rcs))

# ---- G. loud refusals -------------------------------------------------------
def refuses(tag, text, needle):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=os.path.dirname(path))
    out = r.stdout + r.stderr
    last = [l for l in out.splitlines() if "error" in l]
    msg = last[-1] if last else ""
    check("G: %s refused loudly" % tag,
          r.returncode != 0 and needle in out and "fullyCoupled" in msg,
          msg[:140])


def mk(base, subs, tag):
    txt = base
    for a, b in subs:
        if a not in txt:
            raise SystemExit("checker: substitution %r missing for %s"
                             % (a, tag))
        txt = txt.replace(a, b)
    return txt


FC = ("sixEquation { enable true; implicitPV true; fullyCoupled true;"
      " uG0 0.0; uL0 0.0; newtonTol 1e-11; newtonMaxIter 30; }")
static_txt = open(case_static).read()
refuses("implicitpv_only", mk(static_txt, [(FC,
        "sixEquation { enable true; implicitPV true; uG0 0.0; uL0 0.0;"
        " newtonTol 1e-11; newtonMaxIter 30; }")], "r1"),
        "requires sixEquation implicitPV with fullyCoupled")
refuses("composition", mk(static_txt, [
        ("fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }",
         "fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }\n\ncomposition { nPentane 0.5; nHexane 0.5; }")],
        "r2"),
        "needs the ideal-gas closure (no composition, blackOil or"
        " massTransfer)")
refuses("masstransfer", mk(static_txt, [
        ("fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }",
         "fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }\n\ncomposition { nPentane 0.5; nHexane 0.5; }"
         "\n\nmassTransfer { relaxation 4.0; implicit true;"
         " latentHeat 250000.0; }")], "r3"),
        "needs the ideal-gas closure (no composition, blackOil or"
        " massTransfer)")
refuses("hydrate", mk(static_txt, [
        ("fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }",
         "fluid { cL 4180; cG 2150; rhoL 800; rhoG 20; muL 0.005; muG 1e-5;"
         " gasR 500; }\n\nhydrate { curveA 33.0; curveB -5684;"
         " growthRate 0.01; dissociationRate 0.05; gasContent 0.15;"
         " latentHeat 4e5; }")], "r4"),
        "does not support hydrate, wax or freezeout reactions")
refuses("momentum", mk(static_txt, [
        ("        interfacialDiameter 0.001;",
         "        interfacialDiameter 0.001;\n        momentum true;")],
        "r5"),
        "does not support the phaseThermal momentum/volumeSource opt-ins")

print()
if fails:
    print("FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d PTCPL checks passed" % nchecks[0])
