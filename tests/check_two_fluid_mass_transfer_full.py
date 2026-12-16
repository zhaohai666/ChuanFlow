#!/usr/bin/env python3
"""5.487 (MTFULL): the complete two-fluid interphase mass-transfer closure.

massTransfer{ relaxation tau; implicit true; [momentum true;]
              [latentHeat L;] } (opt-in keys; each default keeps every
standing deck byte-identical) lifts the 5.451 lagged fractional point update
into the six-equation implicitPV block-Newton rows and closes its energy and
momentum budgets:

  * implicit true: Gamma = (wV (m + rhoL alpha dx) - m) / tau (wV = the last
    flash's equilibrium vapour mass fraction, the same one 5.451 consumes)
    enters R3 (holdup, +dt Gamma/(rhoL dx)) and R4 (gas mass, -dt Gamma) at
    the Newton iterate with its exact alpha / gas-mass columns; the
    fractional massTransferStep does not run a second time.
  * momentum true (needs implicit): the transferred mass carries the donor's
    momentum - -dt Gamma u_donor into the gas row R1 and +dt Gamma u_donor
    into the liquid row R2 (condensation donor = gas, evaporation = liquid),
    so the mixture momentum is untouched and only the phase split responds.
  * latentHeat L > 0 (needs thermal{}): the step's transferred mass books
    L * delta * area in the section temperature equation (evaporation
    absorbs, condensation releases).

Anchors:
  1. opt-in default: the three keys removed / set false are byte-identical to
     each other (and to no-key decks), and the header echoes the keys only
     when set;
  2. latent-heat closed form: on the sealed condensation line (wV = 0, exact
     discrete decay mG_k = mG_0 (1+dt/tau)^-k) the temperature obeys
     T_k = T_{k-1} - L (mG_k - mG_{k-1}) / cap_k with cap_k the new-time
     section capacity (1e-9), rising as condensation releases heat;
  3. residual identity: every row R1-R4 and the section temperature equation
     are re-derived from the reported frames and face fluxes; the full
     re-derivation sits at the report's own roundoff while dropping the
     momentum, continuity or latent source from the re-derivation blows the
     corresponding residual up by orders of magnitude;
  4. mechanisms: the implicit arm differs from the 5.451 fractional arm, the
     momentum exchange changes the solution relative to implicit without
     momentum, and the latent heat lifts the section temperature;
  5. time accuracy: on the coupled deck the dt / dt/2 / dt/4 solutions
     converge at first order (successive differences shrink ~2x);
  6. loud refusals: non-boolean implicit/momentum, momentum without
     implicit, implicit without sixEquation implicitPV (or enable false),
     latentHeat <= 0, latentHeat without thermal{}, and the unknown-key
     message naming all four keys.
"""
import math
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE, TMP = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
CASE_DIR = CASE.parent
TMP.mkdir(parents=True, exist_ok=True)

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    print("ok:  ", name) if cond else failures.append(name)
    if not cond:
        print("FAIL:", name, "|", detail)


def run_text(text, tag):
    p = TMP / (tag + ".dict")
    p.write_text(text)
    out = subprocess.run([EXE, str(p)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def run_file(path, tag=None):
    p = TMP / ((tag or path.stem) + ".dict")
    p.write_text(Path(path).read_text())
    out = subprocess.run([EXE, str(p)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        if line.startswith("[chflow] t "):
            cur = {"t": float(line.split()[2]), "faces": {}, "cells": {}}
            frames.append(cur)
        elif line.startswith("[chflow] face ") and cur is not None:
            p = line.split()
            cur["faces"][int(p[2])] = (float(p[4]), float(p[6]))
        elif line.startswith("[chflow] cell ") and cur is not None:
            p = line.split()
            cur["cells"][int(p[2])] = {
                p[i]: float(p[i + 1]) for i in range(3, len(p) - 1, 2)}
    return frames


def block(text, name):
    m = re.search(name + r"\s*\{([^}]*)\}", text, re.S)
    return m.group(1) if m else ""


def scal(b, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", b)
    return float(m.group(1)) if m else default


def word(b, key, default=""):
    m = re.search(r"\b" + key + r"\s+([A-Za-z_]\w*)", b)
    return m.group(1) if m else default


def churchill(re, rr):
    re = max(re, 1e-12)
    r7 = (7.0 / re) ** 0.9
    a1 = r7 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (a + b) ** (-1.5)) ** (1.0 / 12.0)


def parse_case(path):
    s = "\n".join(l.split("//")[0]
                  for l in Path(path).read_text().splitlines())
    pipe = block(s, "pipe")
    fl = block(s, "fluid")
    ini = block(s, "initial")
    tm = block(s, "time")
    cl = block(s, "closure")
    mt = block(s, "massTransfer")
    th = block(s, "thermal")
    bi = block(s, "inlet")
    bo = block(s, "outlet")
    n = int(scal(pipe, "sections"))
    return {
        "n": n, "L": scal(pipe, "length"), "dx": scal(pipe, "length") / n,
        "D": scal(pipe, "diameter"), "rough": scal(pipe, "roughness"),
        "rhoL": scal(fl, "rhoL"), "rhoG": scal(fl, "rhoG"),
        "muL": scal(fl, "muL"), "muG": scal(fl, "muG"),
        "gasR": scal(fl, "gasR"), "cL": scal(fl, "cL"),
        "cG": scal(fl, "cG"),
        "T0": scal(ini, "temperature"), "alpha0": scal(ini, "alpha"),
        "dt": scal(tm, "dt"), "tau": scal(mt, "relaxation"),
        "C": scal(cl, "interfacialDrag", 0.0),
        "latent": scal(mt, "latentHeat", 0.0),
        "area": math.pi * scal(pipe, "diameter") ** 2 / 4.0,
        "pIn": scal(bi, "p"), "pOut": scal(bo, "p"),
        "aIn": scal(bi, "alpha", scal(ini, "alpha")),
        "aOut": scal(bo, "alpha", scal(ini, "alpha")),
        "TIn": scal(bi, "temperature", scal(ini, "temperature")),
        "TOut": scal(bo, "temperature", scal(ini, "temperature")),
        "thermal": bool(th.strip()),
        "wl": scal(th, "wallHeatTransfer", 0.0),
    }


def solve_dense(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f == 0.0:
                continue
            for k in range(c, n + 1):
                M[r][k] -= f * M[c][k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / M[r][r]
    return x


def residual_max(P, frames, momentum=True, continuity=True, latent=True):
    """Worst local-relative residual of R1-R4 and the thermal row, re-derived
    from the reported frames and face fluxes alone."""
    n, dx, dt, tau = P["n"], P["dx"], P["dt"], P["tau"]
    area = P["area"]
    worst = {"r1": 0.0, "r2": 0.0, "r3": 0.0, "r4": 0.0, "t": 0.0}

    def st(fr):
        out = []
        for i in range(n):
            c = fr["cells"][i]
            a, p, T = c["alpha"], c["p"], c["T"]
            m = p * (1.0 - a) * dx / (P["gasR"] * T)
            out.append({"a": a, "uG": c["uG"], "uL": c["uL"], "p": p,
                        "m": m, "T": T, "rhoG": m / ((1.0 - a) * dx)})
        return out

    def sec(rho, mu, u):
        v = abs(u)
        if v == 0.0:
            return 0.0
        re = rho * v * P["D"] / mu
        return (churchill(re, P["rough"] / P["D"])
                * 0.5 * rho * v / P["D"])

    for k in range(1, len(frames)):
        old, new = frames[k - 1], frames[k]
        so, sn = st(old), st(new)

        def vmx(s):
            mom = mass = 0.0
            for i in range(n):
                d = s[i]
                mom += (d["m"] * d["uG"]
                        + d["a"] * P["rhoL"] * dx * d["uL"]) * dx
                mass += (d["m"] + d["a"] * P["rhoL"] * dx) * dx
            return mom / mass

        vM, vMc = vmx(sn), vmx(so)
        slip = [so[i]["uG"] - so[i]["uL"] for i in range(n)]

        def face_slip(j):
            return slip[0] if j == 0 else (
                slip[n - 1] if j == n else 0.5 * (slip[j - 1] + slip[j]))

        def lf(j, s, vmv):
            qa = face_slip(j)
            qb = vmv - qa
            aL = P["aIn"] if j == 0 else s[j - 1]["a"]
            aR = s[n - 1]["a"] if j == n else s[j]["a"]
            fL = aL * (qb + qa * aL)
            fR = aR * (qb + qa * aR)
            fpL = qb + 2.0 * qa * aL
            fpR = qb + 2.0 * qa * aR
            lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
            return 0.5 * (fL + fR) - 0.5 * lam * (aR - aL)

        Ff = [lf(j, sn, vM) for j in range(n + 1)]
        gvolF = [vM - Ff[j] for j in range(n + 1)]
        rho_up = []
        for j in range(n + 1):
            gvolC = vMc - lf(j, so, vMc)
            if gvolC >= 0.0:
                rho_up.append(P["pIn"] / (P["gasR"] * P["TIn"])
                              if j == 0 else sn[j - 1]["rhoG"])
            else:
                rho_up.append(P["pOut"] / (P["gasR"] * P["TOut"])
                              if j == n else sn[j]["rhoG"])
        gmFace = [rho_up[j] * gvolF[j] for j in range(n + 1)]

        # the saddle pressure at the step's temperature (old T, new m / a)
        pS = [sn[i]["m"] * P["gasR"] * so[i]["T"]
              / ((1.0 - sn[i]["a"]) * dx) for i in range(n)]
        Pf = ([pS[0]]
              + [0.5 * (pS[j - 1] + pS[j]) for j in range(1, n)]
              + [pS[n - 1]])
        dpdx = [(Pf[i + 1] - Pf[i]) / dx for i in range(n)]

        for i in range(n):
            o, r = so[i], sn[i]
            ag = max(1.0 - r["a"], 1e-8)
            mEff = max(r["m"], 1e-12 * P["rhoG"] * dx)
            rg0 = o["m"] / (max(1.0 - o["a"], 1e-8) * dx)
            cG0 = sec(rg0, P["muG"], o["uG"])
            cL0 = sec(P["rhoL"], P["muL"], o["uL"])
            Kc = P["C"] * abs(o["uG"] - o["uL"])
            gam = -r["m"] / tau  # all-liquid feed, wV = 0
            sG = gam * r["uG"]   # condensation donor = gas
            t_in = mEff / dx * (r["uG"] - o["uG"])
            t_dp = dt * ag * dpdx[i]
            t_fg = dt * ag * cG0 * r["uG"]
            t_dr = dt * Kc * (r["uG"] - r["uL"])
            t_src = -dt * sG
            r1 = t_in + t_dp + t_fg + t_dr + (t_src if momentum else 0.0)
            s1 = max(abs(t_in), abs(t_dp), abs(t_fg), abs(t_dr),
                     abs(t_src) if momentum else 0.0, 1e-30)

            t2_in = r["a"] * P["rhoL"] * (r["uL"] - o["uL"])
            t2_dp = dt * r["a"] * dpdx[i]
            t2_fl = dt * r["a"] * cL0 * r["uL"]
            t2_dr = dt * Kc * (r["uL"] - r["uG"])
            t2_src = dt * sG
            r2 = t2_in + t2_dp + t2_fl + t2_dr + (t2_src if momentum else 0.0)
            s2 = max(abs(t2_in), abs(t2_dp), abs(t2_fl), abs(t2_dr),
                     abs(t2_src) if momentum else 0.0, 1e-30)

            flx3 = dt / dx * (Ff[i + 1] - Ff[i])
            src3 = dt * gam / (P["rhoL"] * dx)
            r3 = r["a"] - o["a"] + flx3 + (src3 if continuity else 0.0)
            s3 = max(abs(r["a"] - o["a"]), abs(flx3),
                     abs(src3) if continuity else 0.0, 1e-30)

            flx4 = dt * (gmFace[i + 1] - gmFace[i])
            src4 = -dt * gam
            r4 = r["m"] - o["m"] + flx4 + (src4 if continuity else 0.0)
            s4 = max(abs(r["m"] - o["m"]), abs(flx4),
                     abs(src4) if continuity else 0.0, 1e-30)

            worst["r1"] = max(worst["r1"], abs(r1) / s1)
            worst["r2"] = max(worst["r2"], abs(r2) / s2)
            worst["r3"] = max(worst["r3"], abs(r3) / s3)
            worst["r4"] = max(worst["r4"], abs(r4) / s4)

        # section temperature equation (thermalStep)
        mat = [[0.0] * n for _ in range(n)]
        rhs = [0.0] * n
        for i in range(n):
            r = sn[i]
            cap = area * dx * (r["a"] * P["rhoL"] * P["cL"]
                               + (1.0 - r["a"]) * r["rhoG"] * P["cG"])
            mat[i][i] = cap / dt
            rhs[i] = cap / dt * so[i]["T"]
            if latent:
                rhs[i] -= P["latent"] * (-sn[i]["m"] / tau) * area

        def gas_rho(j):
            q = new["faces"][j][1]
            if q > 0:
                if j == 0:
                    return P["pIn"] / (P["gasR"] * P["TIn"])
                return sn[n - 1]["rhoG"] if j == n else sn[j - 1]["rhoG"]
            if q < 0:
                if j == n:
                    return P["pOut"] / (P["gasR"] * P["TOut"])
                return sn[j]["rhoG"]
            return 0.0

        def face_term(j, q, kk):
            if q == 0.0:
                return
            up = j - 1 if q > 0 else j
            dn = j if q > 0 else j - 1
            if 0 <= dn < n:
                if 0 <= up < n:
                    mat[dn][up] -= kk
                else:
                    rhs[dn] += kk * (P["TIn"] if j == 0 else P["TOut"])
                mat[dn][dn] += kk

        for j in range(n + 1):
            F, G = new["faces"][j]
            face_term(j, F, area * P["rhoL"] * P["cL"] * abs(F))
            face_term(j, G, area * gas_rho(j) * P["cG"] * abs(G))
        Tk = solve_dense(mat, rhs)
        for i in range(n):
            worst["t"] = max(worst["t"],
                             abs(Tk[i] - sn[i]["T"]) / max(abs(Tk[i]), 1.0))
    return worst


def main():
    base = CASE.read_text()
    mt_line = "massTransfer { relaxation 200.0; implicit true; momentum true; latentHeat 250000.0; }"
    if mt_line not in base:
        raise SystemExit("checker: unexpected massTransfer line in caseImplicit")

    # ---- anchor 1: opt-in default byte-identical, header echo ---------------
    no_key = base.replace(mt_line, "massTransfer { relaxation 200.0; }")
    false_key = base.replace(
        mt_line, "massTransfer { relaxation 200.0; implicit false; }")
    rc_a, out_a = run_text(no_key, "mt_absent")
    rc_b, out_b = run_text(false_key, "mt_false")
    ok("key removed == implicit false (byte-identical default)",
       rc_a == 0 and rc_b == 0 and out_a == out_b,
       (out_a.splitlines()[-1] if rc_a else "") + " | "
       + (out_b.splitlines()[-1] if rc_b else ""))
    hdr_a = [l for l in out_a.splitlines() if "massTransfer:" in l]
    ok("default deck keeps the legacy header (tau only)",
       len(hdr_a) == 1 and hdr_a[0].endswith("twoFluid massTransfer: tau 200"),
       str(hdr_a))

    no_mom = base.replace(mt_line, "massTransfer { relaxation 200.0; implicit"
                                   " true; latentHeat 250000.0; }")
    mom_false = base.replace(
        mt_line, "massTransfer { relaxation 200.0; implicit true; momentum"
                 " false; latentHeat 250000.0; }")
    rc_c, out_c = run_text(no_mom, "mt_nomom")
    rc_d, out_d = run_text(mom_false, "mt_momfalse")
    ok("momentum false == momentum key absent (byte-identical)",
       rc_c == 0 and rc_d == 0 and out_c == out_d)
    hdr_c = [l for l in out_c.splitlines() if "massTransfer:" in l]
    ok("header echoes implicit and latentHeat but not momentum",
       len(hdr_c) == 1 and "implicit true" in hdr_c[0]
       and "latentHeat 250000" in hdr_c[0]
       and "momentum" not in hdr_c[0], str(hdr_c))

    rc_e, out_e = run_file(CASE, "mt_base")
    ok("base implicit deck runs to t=1", rc_e == 0)
    fr_base = parse(out_e)
    ok("base deck reports 51 frames x 20 cells with faces",
       len(fr_base) == 51 and len(fr_base[0]["cells"]) == 20
       and len(fr_base[-1]["faces"]) == 21,
       f"frames {len(fr_base)} faces {len(fr_base[-1]['faces'])}")
    hdr_e = [l for l in out_e.splitlines() if "massTransfer:" in l]
    ok("implicit deck echoes all three keys",
       len(hdr_e) == 1
       and "twoFluid massTransfer: tau 200 implicit true"
           " latentHeat 250000 momentum true" in hdr_e[0], str(hdr_e))
    all_beta0 = all(c.get("comp", 0.0) == 0.0
                    for f in fr_base for c in f["cells"].values())
    ok("heavy feed stays all-liquid (wV = 0 on every frame)", all_beta0)

    # ---- anchor 2: latent-heat closed form on the sealed line --------------
    rc_l, out_l = run_file(CASE_DIR / "caseLatent.dict", "mt_latent")
    ok("sealed latent deck runs", rc_l == 0,
       out_l.splitlines()[-1] if rc_l else "")
    fr_l = parse(out_l)
    P_l = parse_case(CASE_DIR / "caseLatent.dict")
    dx, tau, dt = P_l["dx"], P_l["tau"], P_l["dt"]
    rhoL, gasR, cL, cG, L = (P_l["rhoL"], P_l["gasR"], P_l["cL"],
                             P_l["cG"], P_l["latent"])

    def gm(c):
        return c["p"] * (1.0 - c["alpha"]) * dx / (gasR * c["T"])

    d0 = fr_l[0]["cells"][0]
    m0, a0 = gm(d0), d0["alpha"]
    worst_m = worst_a = worst_t = 0.0
    for k in range(1, len(fr_l)):
        old, new = fr_l[k - 1], fr_l[k]
        mexp = m0 / (1.0 + dt / tau) ** k
        aexp = a0 + (m0 - mexp) / (rhoL * dx)
        for i, c in new["cells"].items():
            o = old["cells"][i]
            m, a, T = gm(c), c["alpha"], c["T"]
            rhoG = c["p"] / (gasR * T)
            cap = dx * (a * rhoL * cL + (1.0 - a) * rhoG * cG)
            Texp = o["T"] - L * (m - gm(o)) / cap
            worst_m = max(worst_m, abs(m - mexp) / mexp)
            worst_a = max(worst_a, abs(a - aexp))
            worst_t = max(worst_t, abs(T - Texp) / Texp)
    ok("condensation keeps the exact discrete decay (mG, alpha)",
       worst_m <= 1e-9 and worst_a <= 1e-10,
       f"m {worst_m:.3e} alpha {worst_a:.3e}")
    ok("latent heat follows T_k = T_{k-1} - L dM / cap_k",
       worst_t <= 1e-9, f"worst rel {worst_t:.3e}")
    Tend = fr_l[-1]["cells"][10]["T"]
    ok("condensation releases latent heat (T rises)", Tend > 301.5,
       f"T end {Tend}")

    # ---- anchor 3: residual identity on the coupled deck -------------------
    P = parse_case(CASE)
    full = residual_max(P, fr_base)
    nomom = residual_max(P, fr_base, momentum=False)
    nocont = residual_max(P, fr_base, continuity=False)
    nolat = residual_max(P, fr_base, latent=False)
    print(f"  residual full:    r1 {full['r1']:.2e}  r2 {full['r2']:.2e}"
          f"  r3 {full['r3']:.2e}  r4 {full['r4']:.2e}  T {full['t']:.2e}")
    print(f"  residual nomom:   r1 {nomom['r1']:.2e}  r2 {nomom['r2']:.2e}")
    print(f"  residual nocont:  r3 {nocont['r3']:.2e}  r4 {nocont['r4']:.2e}")
    print(f"  residual nolat:   T {nolat['t']:.2e}")
    ok("R1/R2 satisfy the frozen momentum rows with the transfer source",
       full["r1"] <= 1e-4 and full["r2"] <= 1e-4,
       f"{full['r1']:.2e} {full['r2']:.2e}")
    ok("R3/R4 satisfy the continuity rows with the transfer source",
       full["r3"] <= 1e-5 and full["r4"] <= 1e-5,
       f"{full['r3']:.2e} {full['r4']:.2e}")
    ok("the thermal row satisfies the latent-heat source", full["t"] <= 1e-9,
       f"{full['t']:.2e}")
    ok("dropping the momentum source breaks R1/R2",
       nomom["r1"] > 5e-3 and nomom["r2"] > 5e-4,
       f"{nomom['r1']:.2e} {nomom['r2']:.2e}")
    ok("dropping the continuity source breaks R3/R4",
       nocont["r3"] > 0.1 and nocont["r4"] > 0.1,
       f"{nocont['r3']:.2e} {nocont['r4']:.2e}")
    ok("dropping the latent source breaks the thermal row",
       nolat["t"] > 1e-6, f"{nolat['t']:.2e}")
    ok("the deck stays realisable",
       all(0.0 < c["alpha"] < 1.0 and c["p"] > 0.0
           for f in fr_base for c in f["cells"].values()))

    # ---- anchor 4: mechanisms ----------------------------------------------
    frac = base.replace(mt_line, "massTransfer { relaxation 200.0; latentHeat"
                                 " 250000.0; }")
    rc_f, out_f = run_text(frac, "mt_frac")
    ok("fractional 5.451 arm with sixEquation runs", rc_f == 0,
       out_f.splitlines()[-1] if rc_f else "")
    fr_frac = parse(out_f)
    end_impl = fr_base[-1]["cells"][10]
    end_frac = fr_frac[-1]["cells"][10]
    ok("implicit transfer differs from the fractional lagged split",
       abs(end_impl["alpha"] - end_frac["alpha"]) > 1e-4
       and abs(end_impl["uG"] - end_frac["uG"]) > 1e-3,
       f"alpha {abs(end_impl['alpha'] - end_frac['alpha']):.3e}"
       f" uG {abs(end_impl['uG'] - end_frac['uG']):.3e}")
    end_nomom = parse(out_c)[-1]["cells"][10]
    ok("interphase momentum exchange changes the phase velocities",
       abs(end_impl["uG"] - end_nomom["uG"]) > 1e-5
       and abs(end_impl["alpha"] - end_nomom["alpha"]) > 1e-8,
       f"uG {abs(end_impl['uG'] - end_nomom['uG']):.3e}"
       f" alpha {abs(end_impl['alpha'] - end_nomom['alpha']):.3e}")
    nolat_deck = base.replace(" latentHeat 250000.0;", "")
    rc_nl, out_nl = run_text(nolat_deck, "mt_nolatent")
    ok("latent-heat deck run succeeds", rc_nl == 0)
    end_nl = parse(out_nl)[-1]["cells"][10]
    ok("latent heat lifts the section temperature above the isothermal run",
       end_impl["T"] > 300.01 and end_nl["T"] == 300.0,
       f"T latent {end_impl['T']} vs {end_nl['T']}")

    # ---- anchor 5: first-order time convergence ----------------------------
    conv = {}
    for dt_s in ("0.02", "0.01", "0.005"):
        txt = base.replace("endTime 1.0;", "endTime 0.2;")
        txt = txt.replace("dt 0.02;", "dt " + dt_s + ";")
        rc, out = run_text(txt, "mt_dt_" + dt_s.replace(".", ""))
        if rc != 0:
            raise SystemExit("checker: dt convergence run failed")
        fr = parse(out)
        conv[dt_s] = (len(fr), fr[-1]["cells"][10])
    ok("dt nodes reach t=0.2 (11 / 21 / 41 frames)",
       conv["0.02"][0] == 11 and conv["0.01"][0] == 21
       and conv["0.005"][0] == 41,
       str({k: v[0] for k, v in conv.items()}))

    def ratio(key):
        d1 = abs(conv["0.02"][1][key] - conv["0.01"][1][key])
        d2 = abs(conv["0.01"][1][key] - conv["0.005"][1][key])
        return (d1 / d2 if d2 > 0 else 0.0), d1, d2

    ra, d1a, d2a = ratio("alpha")
    rp, d1p, d2p = ratio("p")
    print(f"  convergence alpha {d1a:.2e} / {d2a:.2e} = {ra:.3f}"
          f"  p {d1p:.2e} / {d2p:.2e} = {rp:.3f}")
    ok("alpha converges first order under dt/2",
       1.7 < ra < 2.3 and d1a > 1e-10, f"ratio {ra:.3f} d {d1a:.2e}")
    ok("pressure converges first order under dt/2",
       1.7 < rp < 2.3 and d1p > 1e-2, f"ratio {rp:.3f} d {d1p:.2e}")

    # ---- anchor 6: loud refusals -------------------------------------------
    def replace_mt(new_mt):
        return base.replace(mt_line, new_mt)

    refusals = [
        ("non-boolean implicit",
         base.replace("implicit true;", "implicit maybe;"),
         "massTransfer implicit must be true or false"),
        ("non-boolean momentum",
         base.replace("momentum true;", "momentum maybe;"),
         "massTransfer momentum must be true or false"),
        ("momentum without implicit",
         replace_mt("massTransfer { relaxation 200.0; momentum true; }"),
         "massTransfer momentum needs implicit true"),
        ("implicit without implicitPV",
         base.replace("implicitPV true; ", "").replace("saddlePoint true; ", ""),
         "massTransfer implicit needs sixEquation implicitPV true"),
        ("implicit with sixEquation disabled",
         base.replace(
             "sixEquation { enable true; implicitPV true; saddlePoint true;"
             " uG0 0.25; uL0 0.05; newtonTol 1e-10; newtonMaxIter 20; }",
             "sixEquation { enable false; }"),
         "massTransfer implicit needs sixEquation implicitPV true"),
        ("latentHeat zero",
         base.replace("latentHeat 250000.0;", "latentHeat 0;"),
         "massTransfer latentHeat needs a positive specific enthalpy"),
        ("latentHeat negative",
         base.replace("latentHeat 250000.0;", "latentHeat -5;"),
         "massTransfer latentHeat needs a positive specific enthalpy"),
        ("latentHeat without thermal",
         base.replace("thermal { wallHeatTransfer 0; wallModel constant;"
                      " wallTemperature 300; }", ""),
         "massTransfer latentHeat needs thermal{}"),
        ("unknown key names all four keys",
         base.replace("relaxation 200.0;", "relaxation 200.0; ramp 1;"),
         "massTransfer declares unknown key 'ramp'"
         " (relaxation, implicit, latentHeat, momentum)"),
    ]
    for idx, (name, text, needle) in enumerate(refusals):
        rc, out = run_text(text, "mt_refuse_%d" % idx)
        ok("refused: " + name, rc != 0 and needle in out,
           out.strip().splitlines()[-1] if out.strip() else "no output")

    print()
    if failures:
        print("FAILED:", len(failures), "of", checks)
        for f in failures:
            print("  -", f)
        raise SystemExit(1)
    print(f"ALL CHECKS PASSED ({checks} checks)")


main()
