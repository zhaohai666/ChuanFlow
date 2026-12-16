#!/usr/bin/env python3
"""5.485 (LIVECL): live wall-friction and interfacial-drag closures inside the
six-equation implicit pressure-velocity Newton.

sixEquation{ implicitPV true; [saddlePoint true;] liveClosures true; } prices
both phases' Churchill wall friction (the gas phase on its live inventory
density rhoG = mG/((1-alpha) dx)) and the interfacial drag K = C |uG-uL|
(constant interfacialDrag or Schiller-Naumann) at the Newton iterate and
carries their exact columns d/duG, d/duL, d/dalpha, d/dmG into the
block-tridiagonal system. The flux branches (LF holdup flux, face slip,
upwind side) stay frozen at the old state.

Anchors:
  1. opt-in default: the key removed and liveClosures false are byte-identical
     on the same deck; the live deck echoes "liveClosures: true" and the
     frozen twin does not;
  2. convergence / realizability: the coarse saddle deck (constant drag) and
     the Schiller-Naumann deck run to the end with alpha in [0,1], positive
     pressure, non-negative gas mass and finite fields;
  3. residual identity: the momentum rows R1/R2 are re-derived per frame from
     the reported (alpha, p, uG, uL) columns alone using the live closures;
     the live run's live residual is at the Newton floor while its FROZEN
     residual recomputation is O(0.1-1) (and symmetrically on the frozen
     twin). A tight-newtonTol SN twin confirms the live residual can be
     driven to 1e-5;
  4. time accuracy: on the fine-dt deck the live/frozen gap shrinks O(dt)
     (dt and dt/2 ratio ~2) - both discretise the same continuous model;
  5. combined arm: saddlePoint false + liveClosures true also runs realisable
     and differs from the frozen-lagged and live-saddle arms;
  6. loud refusals: liveClosures without implicitPV, with enable false, and a
     non-boolean value.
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


def run(path):
    out = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse_frames(text):
    frames = []
    cur = None
    for line in text.splitlines():
        if line.startswith("[chflow] t "):
            cur = {"t": float(line.split()[2]), "cells": {}}
            frames.append(cur)
        elif line.startswith("[chflow] cell ") and cur is not None:
            p = line.split()
            cur["cells"][int(p[2])] = {
                p[i]: float(p[i + 1]) for i in range(3, len(p) - 1, 2)}
    return frames


def block(text, name):
    m = re.search(name + r"\s*\{(.*?)\}", text, re.S)
    return m.group(1) if m else ""


def scal(b, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", b)
    return float(m.group(1)) if m else default


def parse_case(path):
    s = "\n".join(l.split("//")[0]
                  for l in Path(path).read_text().splitlines())
    pipe = block(s, "pipe")
    fl = block(s, "fluid")
    ini = block(s, "initial")
    tm = block(s, "time")
    cl = block(s, "closure")
    n = int(scal(pipe, "sections"))
    law = {"model": 0, "db": 0.0, "disp": 0, "refRho": 0.0, "refMu": 0.0,
           "C": scal(cl, "interfacialDrag", 0.0)}
    dl = re.search(r"dragLaw\s+(\w+)", cl)
    if dl and dl.group(1) in ("schillerNaumann", "sn"):
        law["model"] = 1
        law["db"] = scal(cl, "dropletDiameter", 0.0)
        law["refRho"] = scal(cl, "dragRefDensity", 0.0)
        law["refMu"] = scal(cl, "dragRefViscosity", 0.0)
        dp = re.search(r"dragDispersePhase\s+(\w+)", cl)
        law["disp"] = 1 if (dp and dp.group(1) == "liquid") else 0
    return {
        "n": n, "dx": scal(pipe, "length") / n,
        "D": scal(pipe, "diameter"),
        "rough": scal(pipe, "roughness"),
        "rhoL": scal(fl, "rhoL"), "rhoG": scal(fl, "rhoG"),
        "muL": scal(fl, "muL"), "muG": scal(fl, "muG"),
        "gasR": scal(fl, "gasR"), "T": scal(ini, "temperature"),
        "dt": scal(tm, "dt"), "law": law,
    }


def churchill(re, rr):
    """Churchill (1977) friction factor, same intermediates as the C++."""
    re = max(re, 1e-12)
    r7 = (7.0 / re) ** 0.9
    a1 = r7 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (a + b) ** (-1.5)) ** (1.0 / 12.0)


def friction(P, rho, mu, u):
    v = abs(u)
    if v == 0.0 or rho <= 0.0 or mu <= 0.0:
        return 0.0
    re = rho * v * P["D"] / mu
    return (churchill(re, P["rough"] / P["D"])
            * 0.5 * rho * v * u / P["D"])


def drag_coeff(P, abs_slip, alpha_gas, rho_gas):
    law = P["law"]
    if law["model"] == 0:
        return law["C"]
    gas_disp = law["disp"] == 0
    rho_c = law["refRho"] if law["refRho"] > 0.0 else (
        P["rhoL"] if gas_disp else rho_gas)
    mu_c = law["refMu"] if law["refMu"] > 0.0 else (
        P["muL"] if gas_disp else P["muG"])
    alpha_d = alpha_gas if gas_disp else 1.0 - alpha_gas
    db = law["db"]
    if not (rho_c > 0.0 and mu_c > 0.0 and db > 0.0 and alpha_d > 0.0):
        return law["C"]
    re = rho_c * abs_slip * db / mu_c
    if law["model"] == 1:
        cd = 0.0 if re <= 0.0 else (
            24.0 / re * (1.0 + 0.15 * re ** 0.687) if re < 1000.0 else 0.44)
    else:
        cd = 0.44
    c = 0.375 * cd * rho_c * alpha_d / db
    return c if c > 0.0 else law["C"]


def state(P, cell):
    a, p = cell["alpha"], cell["p"]
    m = p * (1.0 - a) * P["dx"] / (P["gasR"] * P["T"])
    return a, cell["uG"], cell["uL"], p, m


def residual_max(P, frames, live):
    """Worst local-relative R1/R2 residual from the reported frames alone.

    live=True re-derives the live-closure row (resultants at the new state and
    its live gas density); live=False re-derives the frozen-secant row with
    the old-time coefficients and the new-time ag multiplier.
    """
    n, dx, dt = P["n"], P["dx"], P["dt"]
    worst = 0.0
    for k in range(1, len(frames)):
        old, new = frames[k - 1]["cells"], frames[k]["cells"]
        st_new = [state(P, new[i]) for i in range(n)]
        p_s = [s[3] for s in st_new]
        pf = [p_s[0]] + [0.5 * (p_s[j - 1] + p_s[j])
                         for j in range(1, n)] + [p_s[n - 1]]
        dpdx = [(pf[i + 1] - pf[i]) / dx for i in range(n)]
        for i in range(n):
            a0, uG0, uL0, _, m0 = state(P, old[i])
            a, uG, uL, _, m = st_new[i]
            ag = max(1.0 - a, 1e-8)
            rho_x = m / (ag * dx)
            s = uG - uL
            abs_s = abs(s)
            m_eff = max(m, 1e-12 * P["rhoG"] * dx)
            if live:
                fg = friction(P, rho_x, P["muG"], uG)
                fl = friction(P, P["rhoL"], P["muL"], uL)
                cn = drag_coeff(P, abs_s, ag, rho_x)
                drag = cn * abs_s * s
                t_in = m_eff / dx * (uG - uG0)
                t_dp = dt * ag * dpdx[i]
                t_fg = dt * ag * fg
                t_dr = dt * drag
                r1 = t_in + t_dp + t_fg + t_dr
                t_in2 = a * P["rhoL"] * (uL - uL0)
                t_dp2 = dt * a * dpdx[i]
                t_fl = dt * a * fl
                t_dr2 = -dt * drag
                r2 = t_in2 + t_dp2 + t_fl + t_dr2
                s1 = max(abs(t_in), abs(t_dp), abs(t_fg), abs(t_dr), 1e-30)
                s2 = max(abs(t_in2), abs(t_dp2), abs(t_fl), abs(t_dr2), 1e-30)
            else:
                ag0 = 1.0 - a0
                rg0 = m0 / (ag0 * dx) if ag0 > 1e-12 else P["rhoG"]
                def secant(rho, mu, u):
                    v = abs(u)
                    if v == 0.0:
                        return 0.0
                    re = rho * v * P["D"] / mu
                    return churchill(re, P["rough"] / P["D"]) \
                        * 0.5 * rho * v / P["D"]
                cg0 = secant(rg0, P["muG"], uG0)
                cl0 = secant(P["rhoL"], P["muL"], uL0)
                s0 = uG0 - uL0
                kc0 = drag_coeff(P, abs(s0), ag0, rg0) * abs(s0)
                t_in = m_eff / dx * (uG - uG0)
                t_dp = dt * ag * dpdx[i]
                t_fg = dt * ag * cg0 * uG
                t_dr = dt * kc0 * (uG - uL)
                r1 = t_in + t_dp + t_fg + t_dr
                t_in2 = a * P["rhoL"] * (uL - uL0)
                t_dp2 = dt * a * dpdx[i]
                t_fl = dt * a * cl0 * uL
                t_dr2 = dt * kc0 * (uL - uG)
                r2 = t_in2 + t_dp2 + t_fl + t_dr2
                s1 = max(abs(t_in), abs(t_dp), abs(t_fg), abs(t_dr), 1e-30)
                s2 = max(abs(t_in2), abs(t_dp2), abs(t_fl), abs(t_dr2), 1e-30)
            worst = max(worst, abs(r1) / s1, abs(r2) / s2)
    return worst


def realisable(frames):
    for fr in frames:
        for c in fr["cells"].values():
            for k, v in c.items():
                if not math.isfinite(v):
                    return False
            a = c["alpha"]
            if not (0.0 <= a <= 1.0):
                return False
            if not (c["p"] > 0.0):
                return False
    return True


def modify(text, old, new):
    if old not in text:
        raise SystemExit("checker: pattern not found: " + old)
    return text.replace(old, new)


def write_case(name, text):
    p = TMP / name
    p.write_text(text)
    return p


base_text = CASE.read_text()
write_case("saddle_live.dict", base_text)

# ---- anchor 1: opt-in default byte-identical, header echo --------------------
key_line = "    liveClosures true;\n"
no_key = modify(base_text, key_line, "")
false_key = modify(base_text, key_line, "    liveClosures false;\n")
write_case("saddle_nokey.dict", no_key)
write_case("saddle_false.dict", false_key)
rc1, out_nokey = run(TMP / "saddle_nokey.dict")
rc2, out_false = run(TMP / "saddle_false.dict")
rc3, out_live = run(CASE)
ok("key removed == liveClosures false (byte-identical default)",
   rc1 == 0 and rc2 == 0 and out_nokey == out_false)
ok("frozen deck keeps its header (no liveClosures echo)",
   "liveClosures" not in out_nokey)
ok("live deck echoes liveClosures: true",
   rc3 == 0 and "twoFluid sixEquation liveClosures: true" in out_live)
fr_live = parse_frames(out_live)
fr_frozen = parse_frames(out_nokey)
ok("live saddle deck runs to the end (11 frames)", len(fr_live) == 11)
ok("live saddle deck stays realisable", realisable(fr_live))
ok("frozen saddle deck stays realisable", realisable(fr_frozen))

# ---- anchor 2: the live and frozen solutions differ physically -------------
gap_alpha = max(abs(a["cells"][i]["alpha"] - b["cells"][i]["alpha"])
                for a, b in zip(fr_live, fr_frozen)
                for i in a["cells"])
gap_ug = max(abs(a["cells"][i]["uG"] - b["cells"][i]["uG"])
             for a, b in zip(fr_live, fr_frozen)
             for i in a["cells"])
ok("live closure changes the coarse-dt solution",
   gap_alpha > 1e-2 and gap_ug > 1e-1,
   f"gap alpha {gap_alpha:.6g} uG {gap_ug:.6g}")
print(f"  live/frozen coarse gap: alpha {gap_alpha:.6g} m/s uG {gap_ug:.6g}")

# ---- anchor 3: residual identity on the constant-drag saddle deck ----------
P_s = parse_case(CASE)
live_res_live = residual_max(P_s, fr_live, True)
frozen_res_live = residual_max(P_s, fr_live, False)
frozen_res_frozen = residual_max(P_s, fr_frozen, False)
live_res_frozen = residual_max(P_s, fr_frozen, True)
print(f"  saddle residual (live run):   live {live_res_live:.3e}"
      f"  frozen {frozen_res_live:.3e}")
print(f"  saddle residual (frozen run): live {live_res_frozen:.3e}"
      f"  frozen {frozen_res_frozen:.3e}")
ok("live run satisfies the live momentum rows to Newton precision",
   live_res_live < 1e-5, f"{live_res_live:.3e}")
ok("live run does NOT satisfy the frozen-secant rows",
   frozen_res_live > 1e-2, f"{frozen_res_live:.3e}")
ok("frozen run satisfies the frozen-secant rows to Newton precision",
   frozen_res_frozen < 1e-5, f"{frozen_res_frozen:.3e}")
ok("frozen run does NOT satisfy the live rows",
   live_res_frozen > 1e-2, f"{live_res_frozen:.3e}")

# ---- anchor 4: Schiller-Naumann drag deck -----------------------------------
sn_text = (CASE_DIR / "caseSN.dict").read_text()
write_case("sn_live.dict", sn_text)
sn_false = modify(sn_text, "    liveClosures true;\n",
                  "    liveClosures false;\n")
write_case("sn_false.dict", sn_false)
rc_sn, out_sn = run(TMP / "sn_live.dict")
rc_snf, out_snf = run(TMP / "sn_false.dict")
ok("SN live deck runs", rc_sn == 0 and "liveClosures: true" in out_sn)
ok("SN frozen deck runs", rc_snf == 0)
fr_sn = parse_frames(out_sn)
fr_snf = parse_frames(out_snf)
ok("SN live deck stays realisable", realisable(fr_sn))
P_sn = parse_case(CASE_DIR / "caseSN.dict")
sn_live_res = residual_max(P_sn, fr_sn, True)
sn_frozen_res_on_live = residual_max(P_sn, fr_sn, False)
sn_frozen_res = residual_max(P_sn, fr_snf, False)
sn_live_res_on_frozen = residual_max(P_sn, fr_snf, True)
print(f"  SN residual (live run):   live {sn_live_res:.3e}"
      f"  frozen {sn_frozen_res_on_live:.3e}")
print(f"  SN residual (frozen run): live {sn_live_res_on_frozen:.3e}"
      f"  frozen {sn_frozen_res:.3e}")
ok("SN live run satisfies the live (Schiller-Naumann) momentum rows",
   sn_live_res < 0.03, f"{sn_live_res:.3e}")
ok("SN live run does NOT satisfy the frozen rows",
   sn_frozen_res_on_live > 0.05, f"{sn_frozen_res_on_live:.3e}")
ok("SN frozen run satisfies the frozen rows",
   sn_frozen_res < 1e-5, f"{sn_frozen_res:.3e}")
ok("SN frozen run does NOT satisfy the live rows",
   sn_live_res_on_frozen > 0.05, f"{sn_live_res_on_frozen:.3e}")
# a tight-tolerance twin drives the live residual to the Newton floor: the
# 0.01-level default residual is the global-S stop tolerance, not a model gap
sn_tight_text = sn_text.replace(
    "    implicitPV true;\n",
    "    implicitPV true;\n    newtonTol 1e-12;\n    newtonMaxIter 50;\n")
if "newtonTol 1e-12" not in sn_tight_text:
    raise SystemExit("checker: could not inject newtonTol into caseSN")
write_case("sn_tight.dict", sn_tight_text)
rc_st, out_st = run(TMP / "sn_tight.dict")
fr_st = parse_frames(out_st)
sn_tight_res = residual_max(P_sn, fr_st, True)
print(f"  SN tight-tol live residual: {sn_tight_res:.3e}")
ok("SN live residual collapses under tight newtonTol",
   rc_st == 0 and sn_tight_res < 5e-5 and sn_tight_res < sn_live_res,
   f"{sn_tight_res:.3e}")

# ---- anchor 5: O(dt) consistency between the live and frozen arms ----------
fine_text = (CASE_DIR / "caseFine.dict").read_text()


def run_fine(tag, dt_str, live):
    txt = fine_text.replace("dt 0.01;", "dt " + dt_str + ";")
    if not live:
        txt = txt.replace("    liveClosures true;\n",
                          "    liveClosures false;\n")
    p = write_case(tag + ".dict", txt)
    rc, out = run(p)
    return rc, parse_frames(out)


gaps = {}
for tag, dt_str in (("fine_dt1", "0.01"), ("fine_dt2", "0.005")):
    rca, fa = run_fine(tag + "_live", dt_str, True)
    rcb, fb = run_fine(tag + "_frozen", dt_str, False)
    if rca != 0 or rcb != 0:
        raise SystemExit("checker: fine deck failed: " + tag)
    ga = max(abs(x["cells"][i]["alpha"] - y["cells"][i]["alpha"])
             for x, y in zip(fa, fb) for i in x["cells"])
    gu = max(abs(x["cells"][i]["uG"] - y["cells"][i]["uG"])
             for x, y in zip(fa, fb) for i in x["cells"])
    gaps[dt_str] = (ga, gu, len(fa))
print(f"  fine gap dt 0.01:  alpha {gaps['0.01'][0]:.6g}"
      f"  uG {gaps['0.01'][1]:.6g}")
print(f"  fine gap dt 0.005: alpha {gaps['0.005'][0]:.6g}"
      f"  uG {gaps['0.005'][1]:.6g}")
ok("fine decks reach the same end time",
   gaps["0.01"][2] == 21 and gaps["0.005"][2] == 41)
ratio_a = gaps["0.01"][0] / gaps["0.005"][0]
ratio_u = gaps["0.01"][1] / gaps["0.005"][1]
ok("live/frozen alpha gap shrinks O(dt) under dt/2",
   1.8 < ratio_a < 2.2 and gaps["0.01"][0] > 1e-5,
   f"ratio {ratio_a:.4f}")
ok("live/frozen uG gap shrinks O(dt) under dt/2",
   1.8 < ratio_u < 2.2 and gaps["0.01"][1] > 1e-4,
   f"ratio {ratio_u:.4f}")

# ---- anchor 6: live closures with saddlePoint false ------------------------
lag_text = modify(base_text, "    saddlePoint true;\n",
                  "    saddlePoint false;\n")
write_case("live_lagged.dict", lag_text)
rc_lag, out_lag = run(TMP / "live_lagged.dict")
fr_lag = parse_frames(out_lag)
ok("live closures without saddlePoint run and stay realisable",
   rc_lag == 0 and len(fr_lag) == 11 and realisable(fr_lag))
gap_lag_frozen = max(
    abs(a["cells"][i]["alpha"] - b["cells"][i]["alpha"])
    for a, b in zip(fr_lag, fr_frozen) for i in a["cells"])
ok("lagged live closure differs from the frozen-saddle solution",
   gap_lag_frozen > 1e-3, f"{gap_lag_frozen:.3e}")

# ---- anchor 7: loud refusals ------------------------------------------------
refusals = [
    ("liveClosures true without implicitPV",
     modify(modify(base_text, "    implicitPV true;\n", ""),
            "    saddlePoint true;\n", ""),
     "liveClosures needs implicitPV"),
    ("liveClosures true with enable false",
     modify(modify(base_text, "    uG0 3.0;\n",
                   "    enable false;\n    uG0 3.0;\n"),
            "    saddlePoint true;\n", ""),
     "leaves no phase momenta to carry the live closures"),
    ("non-boolean liveClosures",
     modify(base_text, "liveClosures true;", "liveClosures maybe;"),
     "liveClosures must be true or false"),
]
for idx, (name, text, needle) in enumerate(refusals):
    p = write_case("refuse_%d.dict" % idx, text)
    rc, out = run(p)
    ok("refused: " + name,
       rc != 0 and needle in out,
       out.strip().splitlines()[-1] if out.strip() else "no output")

print()
if failures:
    print("FAILED:", len(failures), "of", checks)
    for f in failures:
        print("  -", f)
    raise SystemExit(1)
print(f"ALL CHECKS PASSED ({checks} checks)")
