#!/usr/bin/env python3
"""5.503 (TEMARATE) / 5.511 (shellPasses): independent verification of the
TEMA E-shell shell-and-tube heat exchanger rating.

Every printed `tema` line is re-derived from the case declarations alone:

  * tube side: A_t = (N_t/n_p)(pi/4) di^2, G_t = m_t/A_t, Re_t, Pr_t,
    Colebrook-White Darcy friction (the pvt kernel's fixed point), Gnielinski
    Nu (3.66 below Re 2300), h_i = Nu k/di and the Kern tube pressure drop
    n_p (f L/di + 4) G_t^2/(2 rho);
  * shell side: B = L/(N_b+1), A_s = Ds (Pt-do) B/Pt, Kern equivalent
    diameter (triangular 4(sqrt(3)/2 Pt^2 - pi do^2/4)/(pi do), square /
    rotated square 4(Pt^2 - pi do^2/4)/(pi do)), Re_s, Pr_s,
    Nu_s = 0.36 Re_s^0.55 Pr_s^(1/3), h_o = Nu_s k/De, Kern
    f_s = exp(0.576 - 0.19 ln Re_s) and pressure drop;
  * overall U on outer area A_o = N_t pi do L with the tube, wall
    (do ln(do/di)/(2 k_w)), fouling (R_fi do/di + R_fo) and shell terms;
  * duty: TEMA F_T(P,R) for 1 shell pass / even tube passes (stable log1p
    form, F_T = 1 for one tube pass), counterflow LMTD(Q), and the root of
    Q = UA F_T LMTD(Q) by the same bracketed bisection; outlets from Q/C;
  * identities: energy balance on both streams, Q = UA F_T LMTD, P*R < 1,
    one-tube-pass duty equals the counterflow eps-NTU closed form, two-pass
    F_T in (0,1), hot-tube arm outlet direction, U and dP ordering;
  * 5.511 multi-shell series: ns = shellPasses, per-shell P_s from the
    series relation (1 - P R)/(1 - P) = [(1 - P_s R)/(1 - P_s)]^N (stable
    expm1 form, R = 1 limit), overall F_T = tema_ft(P_s, R) read on the
    single-shell chart, UA = N_s UA_shell, and an independent check of P_s
    by solving the counter-currently coupled cascade of N shell maps
    S' = (1 - R P_s) S + R P_s t, t' = P_s S + (1 - P_s) t by bisection.

Out-of-envelope declarations are refused loudly (diameter ordering, pitch,
layout, whole-number counts, odd tube passes > 1, bundle fit, fouling /
roughness sign, stream properties, hot/cold inversion, bad hotSide word).

usage: check_tema_exchanger.py <pointExe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

POINT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    if not cond:
        print(f"FAIL: {name} {detail}")
        fails.append(name)


def near(got, want, rtol=1e-9, atol=1e-9):
    return abs(got - want) <= rtol * abs(want) + atol


def cnum(name, got, want, rtol=1e-9, atol=1e-9):
    check(name, got is not None and near(got, want, rtol, atol),
          f"got {got} want {want}")


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit(f"case: unbalanced block '{key}'")


def top_names(src):
    names = []
    depth = 0
    for m in re.finditer(r"[{}]|([A-Za-z_][A-Za-z0-9_]*)\s*\{", src):
        tok = m.group(0)
        if tok == "{":
            depth += 1
        elif tok == "}":
            depth -= 1
        else:
            if depth == 0:
                names.append(m.group(1))
            depth += 1
    return names


def scalar(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", src)
    if m:
        return float(m.group(1))
    if default is None:
        raise SystemExit(f"case has no scalar '{key}'")
    return default


def word(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([A-Za-z]+)\s*;", src)
    if m:
        return m.group(1)
    if default is None:
        raise SystemExit(f"case has no word '{key}'")
    return default


text = re.sub(r"//[^\n]*", "", open(CASE).read())
body = block_body(text, "temaExchangers")
if body is None:
    raise SystemExit("case has no temaExchangers{} block")
arm_bodies = {n: block_body(body, n) for n in top_names(body)}

# ---------------------------------------------------------------- run exe
proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
if proc.returncode != 0:
    raise SystemExit(f"point exe failed rc={proc.returncode}\n"
                     f"{proc.stdout}\n{proc.stderr}")

got = {}
for line in proc.stdout.splitlines():
    tok = line.replace("[chflow]", "").split()
    if not tok or tok[0] != "tema":
        continue
    d = {"hot": tok[3]}
    rest = tok[4:]
    for a, b in zip(rest[0::2], rest[1::2]):
        try:
            d[a] = float(b)
        except ValueError:
            d[a] = b
    got[tok[1]] = d

check("all tema arms printed", len(got) == len(arm_bodies),
      f"got {len(got)} want {len(arm_bodies)}")


def colebrook(Re, eD):
    if Re < 2040.0:
        return 64.0 / max(Re, 1e-12)
    y = 1.14 - 2.0 * math.log10(eD + 21.25 / (Re ** 0.9))
    y = max(y, 1.0)
    for _ in range(100):
        y_new = -2.0 * math.log10(eD / 3.7 + 2.51 * y / Re)
        err = abs(y_new - y) / y_new
        y = y_new
        if err < 1e-14:
            break
    return 1.0 / (y * y)


def tema_ft(P, R):
    if not (P > 0.0 and R > 0.0):
        return 0.0
    if not (P * R < 1.0):
        return 0.0
    root = math.sqrt(R * R + 1.0)
    a = 2.0 / P - 1.0 - R
    if not (a - root > 0.0):
        return 0.0
    den = math.log1p(2.0 * root / (a - root))
    if not (den > 0.0):
        return 0.0
    x = P * (R - 1.0) / (1.0 - P * R)
    ratio = (1.0 - 0.5 * x + x * x / 3.0) if abs(x) < 1e-12 \
        else math.log1p(x) / x
    num = root * P / (1.0 - P * R) * ratio
    f = num / den
    if not (f > 0.0):
        return 0.0
    return min(1.0, f)


def per_shell_p(P, R, Ns):
    if Ns == 1:
        return P
    if not (0.0 < P < 1.0) or not (R > 0.0) or not (P * R < 1.0):
        return 0.0
    if abs(R - 1.0) < 1e-12:
        return P / (Ns - (Ns - 1.0) * P)
    A = (1.0 - P * R) / (1.0 - P)
    if not (A > 0.0):
        return 0.0
    a = A ** (1.0 / Ns)
    s = (a - 1.0) / (a - R)
    return s if s > 0.0 else 0.0


def solve_dense(A, b):
    n = len(b)
    A = [row[:] for row in A]
    b = b[:]
    for c in range(n):
        p = max(range(c, n), key=lambda k: abs(A[k][c]))
        A[c], A[p] = A[p], A[c]
        b[c], b[p] = b[p], b[c]
        for k in range(c + 1, n):
            f = A[k][c] / A[c][c]
            for j in range(c, n):
                A[k][j] -= f * A[c][j]
            b[k] -= f * b[c]
    x = [0.0] * n
    for k in range(n - 1, -1, -1):
        s = b[k] - sum(A[k][j] * x[j] for j in range(k + 1, n))
        x[k] = s / A[k][k]
    return x


def cascade_out(Ps, R, Ns):
    """Counter-current cascade of Ns identical shell maps; overall tube-out
    temperature (effectiveness P) for hot shell inlet 1 and cold tube inlet
    0. Unknowns S_1..S_N (shell stream), T_1..T_N (tube stream)."""
    n = 2 * Ns
    A = [[0.0] * n for _ in range(n)]
    b = [0.0] * n
    iS = lambda i: i - 1
    iT = lambda i: Ns + i - 1
    for i in range(Ns):
        # shell i: S[i+1] - (1 - R Ps) S[i] - R Ps T[Ns-1-i] = 0
        r = iS(i + 1)
        A[r][iS(i + 1)] += 1.0
        if i == 0:
            b[r] += (1.0 - R * Ps) * 1.0
        else:
            A[r][iS(i)] -= 1.0 - R * Ps
        if Ns - 1 - i != 0:
            A[r][iT(Ns - 1 - i)] -= R * Ps
        # tube i: T[Ns-i] - Ps S[i] - (1 - Ps) T[Ns-1-i] = 0
        r = iT(Ns - i)
        A[r][iT(Ns - i)] += 1.0
        if i == 0:
            b[r] += Ps * 1.0
        else:
            A[r][iS(i)] -= Ps
        if Ns - 1 - i != 0:
            A[r][iT(Ns - 1 - i)] -= 1.0 - Ps
    x = solve_dense(A, b)
    return x[iS(Ns)], x[iT(Ns)]


def cascade_p(P, R, Ns):
    pmax = 2.0 / (1.0 + R + math.sqrt(R * R + 1.0))
    lo, hi = 1e-12, pmax * (1.0 - 1e-12)
    if not (cascade_out(hi, R, Ns)[1] >= P):
        raise SystemExit(f"cascade bracket failed for P={P} R={R} N={Ns}")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if cascade_out(mid, R, Ns)[1] < P:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def log_mean(dT1, dT2):
    if not (dT1 > 0.0 and dT2 > 0.0):
        return 0.0
    if abs(dT1 - dT2) <= 1e-12 * (dT1 + dT2):
        return 0.5 * (dT1 + dT2)
    return (dT1 - dT2) / math.log(dT1 / dT2)


def rate(arm):
    do_ = scalar(arm, "tubeOuterDiameter")
    di = scalar(arm, "tubeInnerDiameter")
    L = scalar(arm, "tubeLength")
    Nt = scalar(arm, "tubeCount")
    n_p = int(scalar(arm, "tubePasses"))
    Ns = int(scalar(arm, "shellPasses", 1))
    Pt = scalar(arm, "tubePitch")
    angle = scalar(arm, "layoutAngle")
    Ds = scalar(arm, "shellDiameter")
    Nb = int(scalar(arm, "baffleCount"))
    kw = scalar(arm, "wallConductivity")
    Rfi = scalar(arm, "foulingTube", 0.0)
    Rfo = scalar(arm, "foulingShell", 0.0)
    rough = scalar(arm, "tubeRoughness", 0.0)
    hot_side = word(arm, "hotSide", "shell")
    ms = scalar(arm, "shellMassRate")
    rhos = scalar(arm, "shellDensity")
    cps = scalar(arm, "shellCp")
    mus = scalar(arm, "shellViscosity")
    ks = scalar(arm, "shellConductivity")
    Tsin = scalar(arm, "shellInletTemperature")
    mt = scalar(arm, "tubeMassRate")
    rhot = scalar(arm, "tubeDensity")
    cpt = scalar(arm, "tubeCp")
    mut = scalar(arm, "tubeViscosity")
    kt = scalar(arm, "tubeConductivity")
    Ttin = scalar(arm, "tubeInletTemperature")
    hot_shell = hot_side == "shell"

    # tube side
    At = (Nt / n_p) * 0.25 * math.pi * di * di
    Gt = mt / At
    ut = Gt / rhot
    Ret = Gt * di / mut
    Prt = cpt * mut / kt
    fric = colebrook(Ret, rough / di)
    if Ret <= 2300.0:
        Nut = 3.66
    else:
        f8 = fric / 8.0
        Nut = f8 * (Ret - 1000.0) * Prt \
            / (1.0 + 12.7 * math.sqrt(f8) * (Prt ** (2.0 / 3.0) - 1.0))
    ht = Nut * kt / di
    dpt = n_p * (fric * L / di + 4.0) * Gt * Gt / (2.0 * rhot)

    # shell side
    B = L / (Nb + 1.0)
    As = Ds * (Pt - do_) * B / Pt
    triangular = abs(angle - 30.0) < 1e-9
    De = (4.0 * (math.sqrt(3.0) * 0.5 * Pt * Pt
                 - math.pi * do_ * do_ / 4.0) / (math.pi * do_)
          if triangular else
          4.0 * (Pt * Pt - math.pi * do_ * do_ / 4.0) / (math.pi * do_))
    Gs = ms / As
    us = Gs / rhos
    Res = De * Gs / mus
    Prs = cps * mus / ks
    Nus = 0.36 * (Res ** 0.55) * (Prs ** (1.0 / 3.0))
    hs = Nus * ks / De
    fs = math.exp(0.576 - 0.19 * math.log(Res))
    dps = fs * Gs * Gs * Ds * (Nb + 1.0) / (2.0 * rhos * De)

    # overall (single shell geometry; the series carries Ns such shells)
    Ao1 = Nt * math.pi * do_ * L
    res = (do_ / (di * ht)
           + do_ * math.log(do_ / di) / (2.0 * kw)
           + Rfi * (do_ / di) + Rfo + 1.0 / hs)
    U = 1.0 / res
    Ao = Ns * Ao1
    UA = U * Ao

    Ch = ms * cps
    Ct = mt * cpt
    Cmin = min(Ch, Ct)
    Cmax = max(Ch, Ct)
    Cr = Cmin / Cmax
    Th_in = Tsin if hot_shell else Ttin
    Tc_in = Ttin if hot_shell else Tsin
    Qmax = Cmin * (Th_in - Tc_in)

    def ev(Q):
        if hot_shell:
            sh_out = Tsin - Q / Ch
            tb_out = Ttin + Q / Ct
        else:
            sh_out = Tsin + Q / Ch
            tb_out = Ttin - Q / Ct
        hot_out = sh_out if hot_shell else tb_out
        cold_out = tb_out if hot_shell else sh_out
        lm = log_mean(Th_in - cold_out, hot_out - Tc_in)
        if Q > 1e-14 * Qmax:
            P = (tb_out - Ttin) / (Tsin - Ttin)
            R = (Tsin - sh_out) / (tb_out - Ttin)
            ps = per_shell_p(P, R, Ns)
            if n_p == 1:
                fts = fss = ft = 1.0
            else:
                fts = tema_ft(P, R)
                fss = tema_ft(ps, R)
                ft = fss
        else:
            P = R = ps = 0.0
            fts = fss = ft = 1.0
        return sh_out, tb_out, lm, ft, P, R, fts, ps, fss

    lo, hi = 0.0, Qmax
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            break
        _s, _t, lm, ft, _p, _r, _f1, _ps, _f2 = ev(mid)
        if mid - UA * ft * lm < 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-15 * max(Qmax, 1.0):
            break
    Q = 0.5 * (lo + hi)
    sh_out, tb_out, lm, ft, P, R, fts, ps, fss = ev(Q)
    hot_out = sh_out if hot_shell else tb_out
    cold_out = tb_out if hot_shell else sh_out

    return {
        "hot": hot_side, "q": Q, "th1": Th_in, "th2": hot_out,
        "tc1": Tc_in, "tc2": cold_out, "sh1": Tsin, "sh2": sh_out,
        "tb1": Ttin, "tb2": tb_out, "Ch": Ch, "Ct": Ct, "Cmin": Cmin,
        "Cr": Cr, "eps": Q / Qmax, "lmtd": lm, "ft": ft, "P": P, "R": R,
        "u": U, "ua": UA, "ao": Ao, "hs": hs, "ht": ht, "Res": Res,
        "Ret": Ret, "Prs": Prs, "Prt": Prt, "Nus": Nus, "Nut": Nut,
        "us": us, "ut": ut, "gs": Gs, "gt": Gt, "dps": dps, "dpt": dpt,
        "de": De, "as": As, "b": B, "fs": fs, "fric": fric,
        "ns": float(Ns), "fts": fts, "Ps": ps, "fss": fss,
        "_Qmax": Qmax,
    }


# ----------------------------------------------------------- recompute all
want = {name: rate(b) for name, b in arm_bodies.items()}
keys = ("q", "th1", "th2", "tc1", "tc2", "sh1", "sh2", "tb1", "tb2",
        "Ch", "Ct", "Cmin", "Cr", "eps", "lmtd", "ft", "P", "R", "u",
        "ua", "ao", "hs", "ht", "Res", "Ret", "Prs", "Prt", "Nus", "Nut",
        "us", "ut", "gs", "gt", "dps", "dpt", "de", "as", "b", "fs",
        "fric", "ns", "fts", "Ps", "fss")

for name, w in want.items():
    if name not in got:
        check(f"tema {name} printed", False)
        continue
    g = got[name]
    check(f"tema {name} hot side", g.get("hot") == w["hot"],
          f"got {g.get('hot')} want {w['hot']}")
    for key in keys:
        cnum(f"tema {name} {key}", g.get(key), w[key])
    # Physical identities from the printed numbers.
    cnum(f"tema {name} shell energy balance",
         abs(g["Ch"] * (g["sh1"] - g["sh2"])), g["q"], rtol=1e-9)
    cnum(f"tema {name} tube energy balance",
         abs(g["Ct"] * (g["tb2"] - g["tb1"])), g["q"], rtol=1e-9)
    cnum(f"tema {name} Q = UA F_T LMTD",
         g["ua"] * g["ft"] * g["lmtd"], g["q"], rtol=1e-8)
    check(f"tema {name} P*R < 1", g["P"] * g["R"] < 1.0)
    check(f"tema {name} 0 < F_T <= 1", 0.0 < g["ft"] <= 1.0 + 1e-12)
    check(f"tema {name} effectiveness between 0 and 1",
          0.0 < g["eps"] < 1.0)
    check(f"tema {name} overall F_T is the per-shell chart value",
          near(g["fss"], g["ft"], 1e-12, 1e-12))
    # 5.511: per-shell P_s from the independent counter-current cascade.
    if g["P"] > 0.0:
        ps_c = cascade_p(g["P"], g["R"], int(g["ns"]))
        check(f"tema {name} per-shell P_s equals the cascade solve",
              near(g["Ps"], ps_c, 1e-8, 1e-10),
              f"got {g['Ps']} cascade {ps_c}")

# ----------------------------------------------------------- arm contrasts
if "T1" in want and "T2" in want:
    check("T1 one tube pass has F_T = 1",
          abs(want["T1"]["ft"] - 1.0) < 1e-12)
    check("T2 two tube passes F_T < 1",
          want["T2"]["ft"] < 1.0 - 1e-6)
    # Counterflow eps-NTU closed form for the one-pass arm.
    ntu = want["T1"]["ua"] / want["T1"]["Cmin"]
    cr = want["T1"]["Cr"]
    e = (1.0 - math.exp(-ntu * (1.0 - cr))) \
        / (1.0 - cr * math.exp(-ntu * (1.0 - cr)))
    q_cf = e * want["T1"]["Cmin"] * (want["T1"]["th1"] - want["T1"]["tc1"])
    cnum("T1 duty equals counterflow eps-NTU", want["T1"]["q"], q_cf,
         rtol=1e-8, atol=1e-6)
    check("T2 half flow area doubles tube velocity",
          near(want["T2"]["ut"], 2.0 * want["T1"]["ut"]))
    check("T2 tube Re doubles", near(want["T2"]["Ret"], 2.0 * want["T1"]["Ret"]))
    check("T2 tube side pressure drop exceeds T1",
          want["T2"]["dpt"] > 5.0 * want["T1"]["dpt"])
    check("T2 shell side identical to T1 (same shell geometry)",
          near(want["T2"]["hs"], want["T1"]["hs"])
          and near(want["T2"]["dps"], want["T1"]["dps"]))
    check("T2 tube side h above T1", want["T2"]["ht"] > want["T1"]["ht"])
    check("T2 overall U above T1", want["T2"]["u"] > want["T1"]["u"])
if "T2Square" in want:
    w = want["T2Square"]
    check("T2Square hot stream is the tube side", w["hot"] == "tube")
    check("T2Square shell (cold) heats up",
          w["sh2"] > w["sh1"] and w["tb2"] < w["tb1"])
    check("T2Square square layout equivalent diameter",
          near(w["de"], 4.0 * (0.025 * 0.025
                               - math.pi * 0.01905 ** 2 / 4.0)
               / (math.pi * 0.01905)))
    check("T2Square F_T below unity and above 0.5",
          0.5 < w["ft"] < 1.0)
    check("T2Square P*R < 1", w["P"] * w["R"] < 1.0)

# --------------------------------------------------- 5.511 multi-shell arms
multi = ("T2Multi1", "T2Multi2", "T2Multi4", "T1Multi2", "SqMulti2",
         "SymMulti2")
if all(n in want for n in ("T2", "T2Square", "T1") + multi):
    # T2Multi1 declares shellPasses 1 and must reproduce T2 on every field.
    for key in keys:
        cnum(f"T2Multi1 shellPasses 1 twin {key}",
             got["T2Multi1"].get(key), got["T2"].get(key), rtol=1e-12,
             atol=1e-12)
    check("T2Multi1 ns is 1", int(round(want["T2Multi1"]["ns"])) == 1)
    check("T2Multi2 ns is 2", int(round(want["T2Multi2"]["ns"])) == 2)
    check("T2Multi4 ns is 4", int(round(want["T2Multi4"]["ns"])) == 4)
    check("T1Multi2 ns is 2", int(round(want["T1Multi2"]["ns"])) == 2)
    check("SqMulti2 ns is 2", int(round(want["SqMulti2"]["ns"])) == 2)

    # Same per-shell hardware and streams -> same per-shell P_s, F_T, U.
    for arm, base_arm in (("T2Multi2", "T2"), ("T2Multi4", "T2"),
                          ("T1Multi2", "T1"), ("SqMulti2", "T2Square")):
        w = want[arm]
        wb = want[base_arm]
        check(f"{arm} per-shell P_s equals single-shell {base_arm} P",
              near(w["Ps"], wb["P"], 1e-8, 1e-10),
              f"got {w['Ps']} want {wb['P']}")
        check(f"{arm} per-shell F_T equals single-shell {base_arm} F_T",
              near(w["fss"], wb["ft"], 1e-8, 1e-10),
              f"got {w['fss']} want {wb['ft']}")
        check(f"{arm} per-shell U equals {base_arm} U",
              near(w["u"], wb["u"]))
        check(f"{arm} UA is ns times single-shell UA",
              near(w["ua"], w["ns"] * wb["ua"], 1e-9))
        check(f"{arm} area is ns times single-shell area",
              near(w["ao"], w["ns"] * wb["ao"], 1e-9))

    # Series shells raise the duty monotonically.
    check("T2Multi2 duty above T2",
          want["T2Multi2"]["q"] > want["T2"]["q"])
    check("T2Multi4 duty above T2Multi2",
          want["T2Multi4"]["q"] > want["T2Multi2"]["q"])
    check("T2Multi4 effectiveness above T2Multi2 above T2",
          want["T2Multi4"]["eps"] > want["T2Multi2"]["eps"]
          > want["T2"]["eps"])
    check("SqMulti2 duty above T2Square",
          want["SqMulti2"]["q"] > want["T2Square"]["q"])
    # Single-shell F_T at the overall P,R is off the TEMA chart for these
    # series duties, while the per-shell chart value stays valid.
    for arm in ("T2Multi2", "T2Multi4", "SqMulti2"):
        check(f"{arm} single-shell chart F_T is out of domain",
              want[arm]["fts"] == 0.0)
        check(f"{arm} series F_T is in (0, 1]",
              0.0 < want[arm]["ft"] <= 1.0 + 1e-12)
    check("T2Multi2 series F_T in (0.8, 1)",
          0.8 < want["T2Multi2"]["ft"] < 1.0)
    check("SqMulti2 series F_T in (0.8, 1)",
          0.8 < want["SqMulti2"]["ft"] < 1.0)
    # Equal capacities (R = 1): the R = 1 limit P_s = P/(N - (N-1) P).
    w = want["SymMulti2"]
    check("SymMulti2 has R = 1", abs(w["R"] - 1.0) < 1e-12,
          f"R={w['R']}")
    cnum("SymMulti2 per-shell P_s equals P/(N-(N-1)P)",
         w["Ps"], w["P"] / (2.0 - w["P"]))
    check("SymMulti2 series F_T in (0.8, 1)",
          0.8 < w["ft"] < 1.0)
    # Pure counterflow series: F_T stays 1 and the duty is the counterflow
    # eps-NTU value at the doubled UA.
    w = want["T1Multi2"]
    check("T1Multi2 F_T is 1", w["ft"] == 1.0 and w["fss"] == 1.0
          and w["fts"] == 1.0)
    ntu = w["ua"] / w["Cmin"]
    cr = w["Cr"]
    e = (1.0 - math.exp(-ntu * (1.0 - cr))) \
        / (1.0 - cr * math.exp(-ntu * (1.0 - cr)))
    q_cf = e * w["Cmin"] * (w["th1"] - w["tc1"])
    cnum("T1Multi2 duty equals counterflow eps-NTU at double UA",
         w["q"], q_cf, rtol=1e-8, atol=1e-6)

# ------------------------------------------------------------- rejections
base = text
rejections = [
    ("inner diameter above outer",
     re.sub(r"tubeInnerDiameter 0\.01575;", "tubeInnerDiameter 0.02;",
            base, count=1),
     "tubeInnerDiameter must sit strictly below"),
    ("zero tube length",
     re.sub(r"tubeLength 6\.0;", "tubeLength 0;", base, count=1),
     "tubeLength must be positive"),
    ("non-whole tube count",
     re.sub(r"tubeCount 300;", "tubeCount 300.5;", base, count=1),
     "tubeCount must be a whole number"),
    ("odd tube passes above one",
     re.sub(r"tubePasses 2;", "tubePasses 3;", base, count=1),
     "tubePasses must be 1 or an even number"),
    ("non-whole tube passes",
     re.sub(r"tubePasses 2;", "tubePasses 2.5;", base, count=1),
     "tubePasses must be a whole number"),
    ("zero shell passes",
     re.sub(r"shellPasses 2;", "shellPasses 0;", base, count=1),
     "shellPasses must be a whole number in [1, 1000]"),
    ("non-whole shell passes",
     re.sub(r"shellPasses 2;", "shellPasses 1.5;", base, count=1),
     "shellPasses must be a whole number in [1, 1000]"),
    ("shell passes above the series cap",
     re.sub(r"shellPasses 4;", "shellPasses 1001;", base, count=1),
     "shellPasses must be a whole number in [1, 1000]"),
    ("pitch not above tube diameter",
     re.sub(r"tubePitch 0\.02381;", "tubePitch 0.015;", base, count=1),
     "tubePitch must exceed tubeOuterDiameter"),
    ("unknown layout angle",
     re.sub(r"layoutAngle 30;", "layoutAngle 60;", base, count=1),
     "layoutAngle must be 30, 45 or 90"),
    ("zero baffles",
     re.sub(r"baffleCount 10;", "baffleCount 0;", base, count=1),
     "baffleCount must be a whole number >= 1"),
    ("bundle does not fit the shell",
     re.sub(r"shellDiameter 0\.8;", "shellDiameter 0.4;", base, count=1),
     "tube bundle does not fit inside the declared shell"),
    ("zero wall conductivity",
     re.sub(r"wallConductivity 45;", "wallConductivity 0;", base, count=1),
     "wallConductivity must be positive"),
    ("negative tube fouling",
     re.sub(r"foulingTube 1\.7e-4;", "foulingTube -1e-4;", base, count=1),
     "foulingTube must be non-negative"),
    ("negative tube roughness",
     re.sub(r"tubeRoughness 4\.5e-5;", "tubeRoughness -1;", base, count=1),
     "tubeRoughness must be non-negative"),
    ("zero shell mass rate",
     re.sub(r"shellMassRate 25;", "shellMassRate 0;", base, count=1),
     "shellMassRate must be positive"),
    ("zero tube heat capacity",
     re.sub(r"tubeCp 4180;", "tubeCp 0;", base, count=1),
     "tubeCp must be positive"),
    ("zero shell viscosity",
     re.sub(r"shellViscosity 3\.0e-4;", "shellViscosity 0;", base, count=1),
     "shellViscosity must be positive"),
    ("hot inlet below cold inlet",
     re.sub(r"shellInletTemperature 420;", "shellInletTemperature 290;",
            base, count=1),
     "hot inlet temperature must sit above the cold inlet"),
    ("unknown hotSide word",
     re.sub(r"hotSide shell;", "hotSide mid;", base, count=1),
     "hotSide must be shell or tube"),
    ("zero tube outer diameter",
     re.sub(r"tubeOuterDiameter 0\.01905;", "tubeOuterDiameter 0;",
            base, count=1),
     "tubeOuterDiameter must be positive"),
]

with tempfile.TemporaryDirectory() as tmp:
    path = os.path.join(tmp, "probe.dict")
    for what, mutated, needle in rejections:
        if mutated == base:
            raise SystemExit(f"probe '{what}' did not mutate the case")
        open(path, "w").write(mutated)
        rr = subprocess.run([POINT_EXE, path], capture_output=True, text=True)
        ok = rr.returncode != 0 and needle in (rr.stdout + rr.stderr)
        check(f"rejecting {what}", ok,
              f"rc={rr.returncode} needle='{needle}'")

if fails:
    raise SystemExit(f"temaExchanger FAILED ({len(fails)}): {fails[:12]}")
print(f"temaExchanger OK: {NCHECK[0]} checks passed")
