#!/usr/bin/env python3
"""Verification of a live-flash zone file inside static PVT zones (5.557 PVTZONELF).

usage: check_network_fluid_zone_live_flash.py <exe> <case.dict>

`fluidZones{}` (5.525 PVTZONE) historically accepted tabulated or generated
rho(p)/mu(p) zone files and refused a zone file declaring `liveFlash true`.
5.557 lets such a zone carry a compositional live-flash fluid: every pipe the
zone owns is priced at each march station by the zone file's OWN PR76 tpFlash
+ LBC (+ optional Weinaug-Katz surface tension from its declared parachors)
instead of reading a rho/mu table. The unzoned rows keep the case's tabulated
fluid, and the report announces `fluidZoneLiveFlash <zone> path tpFlash` (no
`fluidZoneTable` rows for that zone) plus the pipe's per-station `flashStation`
readout and `sigmaOutlet`, exactly as an unzoned live-flash pipe does.

This checker never trusts the kernel. It:
  flash    re-derives every printed flashStation of the zoned row (rho, mu,
           sigma at all 24 stations) with an independent Python PR76 TP flash
           + LBC + Weinaug-Katz and requires agreement to <1e-8 relative; the
           two-phase stations (sigma > 0) and single-phase stations (sigma == 0)
           are both present and independently predicted;
  endpoints checks the fluidZone row: pFrom/pTo equal the solved node
           pressures, q equals the pipe-line rate, rhoFrom/muFrom/rhoTo/muTo
           match the independent flash at those pressures, and differ sharply
           from the case's base tabulated fluid (the zone is not reading it);
  flow     checks volumetric conservation Q_R1 = Q_R2, p_G - p_J = dp_R1,
           p_J - p_E = dp_R2, the held pressures, and that R1 (unzoned) has no
           fluidZone / flashStation / sigmaOutlet token;
  table    removes liveFlash/sigmaFromP/parachors from the same zone file: the
           generated-table path still prints 5 fluidZoneTable rows (re-derived
           independently from the stable PR root + LBC at every grid point),
           no fluidZoneLiveFlash / flashStation / sigmaOutlet, and prices the
           row differently (interpolated table vs per-station flash), while
           the single-phase endpoint at pTo agrees;
  twin     removes fluidZones{} altogether: no fluidZone token at all, both
           rows read the base table, and the solved state moves substantially;
  refuse   14 malformed declarations (liveFlash zone validation included) fail
           loudly at load time.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe, case = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
case_dir = os.path.dirname(os.path.abspath(case))
TMP = tempfile.mkdtemp(prefix="chflow-pvtzlf-")

# ---------------------------------------------------------------------------
# Independent PR76 + TP flash + LBC + Weinaug-Katz constants and equations
# (published defining equations; component constants from components.cpp).
# ---------------------------------------------------------------------------
R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
ZC = 0.3074
ATM = 101325.0
K_CRIT_OVER_B = ZC / OMEGA_B
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115),
    "nButane": (58.123, 425.125, 37.962e5, 0.2002),
}
NAMES = ["methane", "nButane"]
PARA_CGS = {"methane": 77.0, "nButane": 189.9}
PARACHORS = [PARA_CGS[c] * (10.0 ** -6.75) for c in NAMES]
ZONE_Z = [0.80, 0.20]
T_CASE = 320.0
GRID = [1.5e6, 3.0e6, 4.0e6, 6.0e6, 9.0e6]
BASE_RHO = [80.0, 110.0, 130.0, 160.0, 200.0]
BASE_MU = [1.3e-5, 1.4e-5, 1.5e-5, 1.7e-5, 2.0e-5]
P_G = 5.0e6
P_E = 3.0e6


def cbrt(x):
    return math.copysign(abs(x) ** (1.0 / 3.0), x)


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 * c2 * c2 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p * p * p / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [cbrt(-q / 2.0 + s) + cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p * p * p / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    theta = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((theta + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def wilson_k(c, T, p):
    _, Tc, Pc, w = CT[c]
    return Pc / p * math.exp(5.373 * (1.0 + w) * (1.0 - Tc / T))


def rr(z, K, beta):
    return sum(zi * (ki - 1.0) / (1.0 + beta * (ki - 1.0))
               for zi, ki in zip(z, K))


def solve_rr(z, K):
    lo, hi, beta = 0.0, 1.0, 0.5
    for _ in range(100):
        f = rr(z, K, beta)
        df = sum(-zi * (ki - 1.0) ** 2 / (1.0 + beta * (ki - 1.0)) ** 2
                 for zi, ki in zip(z, K))
        if f > 0.0:
            lo = beta
        else:
            hi = beta
        nxt = beta - f / df if df != 0.0 else 0.5 * (lo + hi)
        if not (lo < nxt < hi):
            nxt = 0.5 * (lo + hi)
        if abs(nxt - beta) < 1e-15:
            return nxt
        beta = nxt
    return beta


def normalise(v):
    s = sum(v)
    return [x / s for x in v]


def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def pr_state(names, zs, T, p, pref):
    n = len(names)
    MW = [CT[c][0] * 1.0e-3 for c in names]
    M = sum(z * m for z, m in zip(zs, MW))
    RT = R * T
    aI, bI = [], []
    for c in names:
        _, Tc, Pc, w = CT[c]
        alpha = (1.0 + pr76_kappa(w) * (1.0 - math.sqrt(T / Tc))) ** 2
        aI.append(OMEGA_A * (R * Tc) ** 2 / Pc * alpha)
        bI.append(OMEGA_B * R * Tc / Pc)
    bMix = sum(zs[i] * bI[i] for i in range(n))
    aMix = sum(zs[i] * zs[j] * math.sqrt(aI[i] * aI[j])
               for i in range(n) for j in range(n))
    A = aMix * p / (RT * RT)
    B = bMix * p / RT
    roots = sorted(set(z for z in cubic_real_roots(
        -(1.0 - B), A - 3.0 * B * B - 2.0 * B, -(A * B - B * B - B ** 3))
        if z > B * (1.0 + 1e-12)))
    if not roots:
        raise SystemExit("PR cubic has no physical root")

    def build(Z):
        Vm = Z * RT / p
        logTerm = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        lnphi, gibbs = [], 0.0
        for i in range(n):
            sumA = sum(zs[j] * math.sqrt(aI[i] * aI[j]) for j in range(n))
            biB = bI[i] / bMix
            lp = (biB * (Z - 1.0) - math.log(Z - B)
                  - A / (2.0 * SQRT2 * B) * (2.0 * sumA / aMix - biB) * logTerm)
            lnphi.append(lp)
            gibbs += zs[i] * lp
        return {"Z": Z, "Vm": Vm, "rho": M / Vm, "overB": Vm / bMix,
                "lnphi": lnphi, "gibbs": gibbs, "M": M}

    if pref == "liquid":
        pick = min(roots)
    elif pref == "vapour":
        pick = max(roots)
    else:
        pick = min(roots, key=lambda Z: build(Z)["gibbs"])
    return build(pick)


def tp_flash(names, zs, T, p, tol=1e-12, max_iter=1000):
    """Independent PR76 successive-substitution TP flash."""
    n = len(names)
    K = [wilson_k(c, T, p) for c in names]
    for _ in range(max_iter):
        f0, f1 = rr(zs, K, 0.0), rr(zs, K, 1.0)
        if f0 <= 0.0:
            beta = 0.0
            x = list(zs)
            y = normalise([K[i] * zs[i] for i in range(n)])
        elif f1 >= 0.0:
            beta = 1.0
            y = list(zs)
            x = normalise([zs[i] / K[i] for i in range(n)])
        else:
            beta = solve_rr(zs, K)
            x = normalise([zs[i] / (1.0 + beta * (K[i] - 1.0))
                           for i in range(n)])
            y = normalise([K[i] * x[i] for i in range(n)])
        sl = pr_state(names, x, T, p, "liquid")
        sv = pr_state(names, y, T, p, "vapour")
        newK = [math.exp(sl["lnphi"][i] - sv["lnphi"][i]) for i in range(n)]
        change = max(abs(math.log(a / b)) for a, b in zip(newK, K))
        K = newK
        if change < tol:
            break
    f0, f1 = rr(zs, K, 0.0), rr(zs, K, 1.0)
    spread = max(abs(k - 1.0) for k in K)
    two = f0 > 0.0 and f1 < 0.0 and spread > 1e-6
    if two:
        beta = solve_rr(zs, K)
        if 0.0 < beta < 1.0:
            x = normalise([zs[i] / (1.0 + beta * (K[i] - 1.0))
                           for i in range(n)])
            y = normalise([K[i] * x[i] for i in range(n)])
            two = max(abs(y[i] - x[i]) for i in range(n)) > 1e-8
    if not two:
        x = list(zs)
        y = list(zs)
        one = pr_state(names, zs, T, p, "stable")
        beta = 0.0 if one["overB"] < K_CRIT_OVER_B else 1.0
        liq = vap = one
    else:
        liq = pr_state(names, x, T, p, "liquid")
        vap = pr_state(names, y, T, p, "vapour")
    ML = sum(x[i] * CT[names[i]][0] * 1.0e-3 for i in range(n))
    MV = sum(y[i] * CT[names[i]][0] * 1.0e-3 for i in range(n))
    return {"single": not two, "beta": beta, "x": x, "y": y,
            "rhoL": liq["rho"], "rhoV": vap["rho"],
            "Vml": liq["Vm"], "Vmg": vap["Vm"], "ML": ML, "MV": MV}


def xi(Tc, Pc, MW):
    return Tc ** (1.0 / 6.0) / (math.sqrt(MW) * (Pc / ATM) ** (2.0 / 3.0))


def stiel_thodos(T, Tc, Pc, MW):
    Tr = T / Tc
    x = xi(Tc, Pc, MW)
    cp = (17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / x if Tr > 1.5
          else 34.0e-5 * Tr ** 0.94 / x)
    return cp * 1.0e-3


def lbc(T, Vm, zs):
    MWs = [CT[c][0] for c in NAMES]
    Tcs = [CT[c][1] for c in NAMES]
    Pcs = [CT[c][2] for c in NAMES]
    Vcs = [ZC * R * tc / pc for tc, pc in zip(Tcs, Pcs)]
    Tc = sum(z * t for z, t in zip(zs, Tcs))
    MW = sum(z * m for z, m in zip(zs, MWs))
    Pc = sum(z * p for z, p in zip(zs, Pcs))
    Vc = sum(z * v for z, v in zip(zs, Vcs))
    rr_ = Vc / Vm
    num = sum(z * stiel_thodos(T, t, p, m) * math.sqrt(m)
              for z, t, p, m in zip(zs, Tcs, Pcs, MWs))
    den = sum(z * math.sqrt(m) for z, m in zip(zs, MWs))
    mu0_cp = num / den * 1.0e3
    poly = (0.1023 + 0.023364 * rr_ + 0.058533 * rr_ ** 2
            - 0.040758 * rr_ ** 3 + 0.0093324 * rr_ ** 4)
    return (mu0_cp + (poly ** 4 - 1.0e-4) / xi(Tc, Pc, MW)) * 1.0e-3


def weinaug_katz(parachors, Vml, Vmg, xs, ys):
    return sum(P * (x / Vml - y / Vmg)
               for P, x, y in zip(parachors, xs, ys)) ** 4


def fluid_props(z, T, p):
    """Independent per-station rho/mu/sigma from one PR76 TP flash."""
    z = normalise(z)
    r = tp_flash(NAMES, z, T, p)
    beta = r["beta"]
    mL = (1.0 - beta) * r["ML"]
    mV = beta * r["MV"]
    mt = mL + mV
    wL, wV = mL / mt, mV / mt
    rho = 1.0 / (wL / r["rhoL"] + wV / r["rhoV"])
    muL = lbc(T, r["Vml"], r["x"])
    muV = lbc(T, r["Vmg"], r["y"])
    mu = wL * muL + wV * muV
    sigma = 0.0 if r["single"] else weinaug_katz(
        PARACHORS, r["Vml"], r["Vmg"], r["x"], r["y"])
    return {"rho": rho, "mu": mu, "sigma": sigma,
            "beta": beta, "single": r["single"]}


def zone_table_point(p):
    """Independent generated-table point: stable PR root + LBC at p."""
    st = pr_state(NAMES, normalise(ZONE_Z), T_CASE, p, "stable")
    return st["rho"], lbc(T_CASE, st["Vm"], normalise(ZONE_Z))


def interp(vals, p):
    if p <= GRID[0]:
        return vals[0]
    if p >= GRID[-1]:
        return vals[-1]
    for i in range(len(GRID) - 1):
        if GRID[i] <= p <= GRID[i + 1]:
            t = (p - GRID[i]) / (GRID[i + 1] - GRID[i])
            return vals[i] + (vals[i + 1] - vals[i]) * t
    return vals[-1]


# ---------------------------------------------------------------------------
# Harness
# ---------------------------------------------------------------------------
fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    if not ok:
        fails.append(name + (f"  [{detail}]" if detail else ""))


def close(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def close_vec(name, got, want, rtol, atol=1e-12):
    worst = max(abs(a - b) for a, b in zip(got, want))
    scale = max(abs(b) for b in want)
    check(name, worst <= atol + rtol * scale,
          f"got {['%.12g' % v for v in got]} want {['%.12g' % v for v in want]}")


PREFIX = "[chflow] "


def text_lines(out):
    return [l[len(PREFIX):] if l.startswith(PREFIX) else l
            for l in out.splitlines() if l.strip()]


def run(path, cwd=None):
    p = subprocess.run([exe, path], capture_output=True, text=True, cwd=cwd)
    return p.returncode, p.stdout + p.stderr


def run_text(tag, text):
    p = os.path.join(TMP, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    return run(p)


def parse(lines):
    d = {"liveflash": [], "ztab": {}, "summary": None, "zrows": {},
         "stations": {}, "pipes": {}, "np": {}, "steady": None,
         "pvt_rows": 0}
    for l in lines:
        m = re.match(r"fluidZoneLiveFlash zone (\S+) path (\S+)$", l)
        if m:
            d["liveflash"].append((m.group(1), m.group(2)))
            continue
        m = re.match(r"fluidZoneTable (\S+) p (\S+) rho (\S+) mu (\S+)$", l)
        if m:
            d["ztab"].setdefault(m.group(1), []).append(
                tuple(float(m.group(k)) for k in (2, 3, 4)))
            continue
        m = re.match(r"fluidZoneSummary zones (\d+) pipes (\d+) names ?(.*)$", l)
        if m:
            d["summary"] = (int(m.group(1)), int(m.group(2)),
                            m.group(3).split())
            continue
        m = re.match(r"fluidZone (\S+) zone (\S+) q (\S+) pFrom (\S+) "
                     r"rhoFrom (\S+) muFrom (\S+) pTo (\S+) rhoTo (\S+) "
                     r"muTo (\S+)$", l)
        if m:
            d["zrows"][m.group(1)] = {
                "zone": m.group(2), "q": float(m.group(3)),
                "pFrom": float(m.group(4)), "rhoFrom": float(m.group(5)),
                "muFrom": float(m.group(6)), "pTo": float(m.group(7)),
                "rhoTo": float(m.group(8)), "muTo": float(m.group(9))}
            continue
        m = re.match(r"flashStation (\S+) i (\d+) p (\S+) rho (\S+) mu (\S+) "
                     r"sigma (\S+)$", l)
        if m:
            d["stations"].setdefault(m.group(1), []).append({
                "i": int(m.group(2)), "p": float(m.group(3)),
                "rho": float(m.group(4)), "mu": float(m.group(5)),
                "sigma": float(m.group(6))})
            continue
        m = re.match(r"pipe (\S+) Q (\S+) v (\S+) Re (\S+) f (\S+) dp (\S+)"
                     r"(?: sigmaOutlet (\S+))?$", l)
        if m:
            d["pipes"][m.group(1)] = {
                "Q": float(m.group(2)), "v": float(m.group(3)),
                "Re": float(m.group(4)), "f": float(m.group(5)),
                "dp": float(m.group(6)),
                "sigmaOutlet": float(m.group(7)) if m.group(7) else None}
            continue
        m = re.match(r"node (\S+) p (\S+)$", l)
        if m:
            d["np"][m.group(1)] = float(m.group(2))
            continue
        if l.startswith("pvtTable "):
            d["pvt_rows"] += 1
            continue
        m = re.match(r"steady solved: iterations=(\d+) residual=(\S+) \((.*)\)$", l)
        if m:
            d["steady"] = {"iterations": int(m.group(1)),
                           "residual": float(m.group(2)), "status": m.group(3)}
    return d


def no_comments(t):
    return "\n".join(l.split("//")[0] for l in t.splitlines())


# ---------------------------------------------------------------------------
# 1. main run: live-flash zone row
# ---------------------------------------------------------------------------
src = open(case).read()
zone_src = open(os.path.join(case_dir, "zoneLive.dict")).read()
rc, out = run(case, cwd=case_dir)
check("live-flash zone case returns 0", rc == 0, out[-300:])
lines = text_lines(out)
d = parse(lines)

check("fluidZoneLiveFlash announced for Flash on tpFlash path",
      d["liveflash"] == [("Flash", "tpFlash")], str(d["liveflash"]))
check("no fluidZoneTable echoed for the live-flash zone", d["ztab"] == {},
      str(sorted(d["ztab"])))
check("no pvtTable echoed (base fluid is a tabulated table)", d["pvt_rows"] == 0,
      f"{d['pvt_rows']}")
check("zone summary: 1 zone, 1 zoned pipe, names Flash",
      d["summary"] == (1, 1, ["Flash"]), str(d["summary"]))
check("fluidZone row exists only for zoned R2",
      set(d["zrows"]) == {"R2"}, str(sorted(d["zrows"])))
check("all 3 node pressures parsed", set(d["np"]) == {"G", "J", "E"},
      str(sorted(d["np"])))
check("both pipe lines parsed", set(d["pipes"]) == {"R1", "R2"},
      str(sorted(d["pipes"])))
check("steady solved converged", d["steady"] is not None
      and d["steady"]["status"] == "converged"
      and d["steady"]["residual"] < 1e-9, str(d["steady"]))

for k in ("R1", "R2"):
    st = d["stations"].get(k, [])
    if k == "R1":
        check("unzoned R1 emits no flashStation rows", st == [], f"{len(st)}")
    else:
        check("zoned R2 prints 24 flash stations", len(st) == 24, f"{len(st)}")
        check("R2 station indices 0..23", [s["i"] for s in st] == list(range(24)))
        check("R2 station pressures positive and descending",
              all(s["p"] > 0.0 for s in st)
              and all(st[j]["p"] >= st[j + 1]["p"] for j in range(23)),
              f"p0={st[0]['p'] if st else None}")

# ---- 2. independent flash at every station and both endpoints ----
row = d["zrows"].get("R2")
check("R2 fluidZone row parsed", row is not None)
if row and len(d["stations"].get("R2", [])) == 24:
    check("R2 row carries zone Flash", row["zone"] == "Flash", row["zone"])
    check("held node G pressure", abs(d["np"]["G"] - P_G) <= 1e-6, str(d["np"]["G"]))
    check("held node E pressure", abs(d["np"]["E"] - P_E) <= 1e-6, str(d["np"]["E"]))
    check("junction pressure sits between G and E",
          d["np"]["E"] < d["np"]["J"] < d["np"]["G"],
          f"J={d['np']['J']}")
    close("R2 q equals its pipe-line Q", row["q"], d["pipes"]["R2"]["Q"], 1e-9)
    close("R2 pFrom equals node J pressure", row["pFrom"], d["np"]["J"], 1e-10)
    close("R2 pTo equals node E pressure", row["pTo"], d["np"]["E"], 1e-12)

    st_r2 = d["stations"]["R2"]
    check("station 0 pressure equals pFrom", abs(st_r2[0]["p"] - row["pFrom"]) < 1e-6,
          f"{st_r2[0]['p']} vs {row['pFrom']}")
    check("last station lies upstream of pTo", st_r2[-1]["p"] > row["pTo"],
          f"{st_r2[-1]['p']} vs {row['pTo']}")

    w_from = fluid_props(ZONE_Z, T_CASE, row["pFrom"])
    w_to = fluid_props(ZONE_Z, T_CASE, row["pTo"])
    check("zone is two-phase at pFrom (independent flash)",
          not w_from["single"] and 0.0 < w_from["beta"] < 1.0,
          f"beta={w_from['beta']} single={w_from['single']}")
    check("zone is single-phase vapour by pTo (independent flash)",
          w_to["single"], f"beta={w_to['beta']} single={w_to['single']}")
    close("R2 rhoFrom == independent flash at pFrom", row["rhoFrom"],
          w_from["rho"], 1e-8)
    close("R2 muFrom == independent LBC at pFrom", row["muFrom"],
          w_from["mu"], 1e-8)
    close("R2 rhoTo == independent flash at pTo", row["rhoTo"],
          w_to["rho"], 1e-8)
    close("R2 muTo == independent LBC at pTo", row["muTo"], w_to["mu"], 1e-8)

    base_rho_from = interp(BASE_RHO, row["pFrom"])
    base_mu_from = interp(BASE_MU, row["pFrom"])
    check("zone rhoFrom differs from the base tabulated fluid",
          abs(row["rhoFrom"] - base_rho_from) > 10.0,
          f"{row['rhoFrom']} vs {base_rho_from}")
    check("zone muFrom differs from the base tabulated fluid",
          abs(row["muFrom"] / base_mu_from - 1.0) > 0.005,
          f"{row['muFrom']} vs {base_mu_from}")

    n_two = sum(1 for w_beta in (
        fluid_props(ZONE_Z, T_CASE, s["p"]) for s in st_r2)
        if not w_beta["single"])
    n_single = 24 - n_two
    check("independent flash predicts both regimes along R2 (9 two-phase, 15 single)",
          n_two == 9 and n_single == 15, f"two={n_two} single={n_single}")
    for s in st_r2:
        w = fluid_props(ZONE_Z, T_CASE, s["p"])
        close(f"R2 station {s['i']} rho vs independent flash",
              s["rho"], w["rho"], 1e-8)
        close(f"R2 station {s['i']} mu vs independent LBC",
              s["mu"], w["mu"], 1e-8)
        close(f"R2 station {s['i']} sigma vs independent WK",
              s["sigma"], w["sigma"], 1e-8, 1e-12)
        if w["single"]:
            check(f"R2 station {s['i']} single-phase has zero sigma",
                  s["sigma"] == 0.0, f"sigma={s['sigma']}")
        else:
            check(f"R2 station {s['i']} two-phase has positive sigma",
                  s["sigma"] > 0.0, f"sigma={s['sigma']}")
    close("R2 sigmaOutlet equals last station sigma",
          d["pipes"]["R2"]["sigmaOutlet"], st_r2[-1]["sigma"], 1e-11, 1e-12)
    check("R2 sigmaOutlet is the single-phase zero",
          d["pipes"]["R2"]["sigmaOutlet"] == 0.0,
          str(d["pipes"]["R2"]["sigmaOutlet"]))
    check("unzoned R1 pipe line has no sigmaOutlet token",
          d["pipes"]["R1"]["sigmaOutlet"] is None)

# ---- 3. volumetric conservation and pressure continuity ----
q1, q2 = d["pipes"]["R1"]["Q"], d["pipes"]["R2"]["Q"]
check("both rows flow G/J -> E (positive Q)", q1 > 0.0 and q2 > 0.0,
      f"{q1} {q2}")
close("volumetric conservation Q_R1 = Q_R2", q1, q2, 1e-9)
close("p_G - p_J equals R1 dp", P_G - d["np"]["J"],
      d["pipes"]["R1"]["dp"], 1e-8)
close("p_J - p_E equals R2 dp", d["np"]["J"] - P_E,
      d["pipes"]["R2"]["dp"], 1e-8)

# ---- 4. generated-table twin: same zone file without liveFlash ----
zone_clean = no_comments(zone_src)
zone_tbl = zone_clean.replace("            liveFlash true;\n", "")
zone_tbl = zone_tbl.replace("            sigmaFromP true;\n", "")
zone_tbl = zone_tbl.replace("            parachors fromTable;\n", "")
check("zone table twin removes liveFlash/sigmaFromP/parachors lines",
      "liveFlash" not in zone_tbl and "sigmaFromP" not in zone_tbl
      and "parachors" not in zone_tbl)
zt_path = os.path.join(TMP, "zoneTable.dict")
with open(zt_path, "w") as fh:
    fh.write(zone_tbl)
clean_src = no_comments(src)
abs_src = clean_src.replace('"zoneLive.dict"', '"%s"' % zt_path)
check("table twin deck references its absolute zone file",
      zt_path in abs_src)
rct, outt = run_text("tabletwin", abs_src)
check("generated-table twin returns 0", rct == 0, outt[-300:])
dt = parse(text_lines(outt))
check("table twin announces no fluidZoneLiveFlash", dt["liveflash"] == [],
      str(dt["liveflash"]))
check("table twin echoes 5 fluidZoneTable rows for Flash",
      len(dt["ztab"].get("Flash", [])) == len(GRID)
      and len(dt["ztab"]) == 1, str(sorted(dt["ztab"])))
check("table twin prints no flashStation rows",
      all(len(v) == 0 for v in dt["stations"].values())
      and not dt["stations"], str(list(dt["stations"])))
check("table twin pipe lines carry no sigmaOutlet token",
      all(p["sigmaOutlet"] is None for p in dt["pipes"].values()))
check("table twin summary still 1 zone / 1 pipe / Flash",
      dt["summary"] == (1, 1, ["Flash"]), str(dt["summary"]))
check("table twin converged", dt["steady"] is not None
      and dt["steady"]["status"] == "converged"
      and dt["steady"]["residual"] < 1e-9)

ind_tab = [zone_table_point(p) for p in GRID]
for i, (p, rho, mu) in enumerate(dt["ztab"].get("Flash", [])):
    if i >= len(ind_tab):
        break
    close(f"zone table p[{i}]", p, GRID[i], 1e-12)
    close(f"zone table rho[{i}] independent stable PR", rho,
          ind_tab[i][0], 1e-9)
    close(f"zone table mu[{i}] independent LBC", mu, ind_tab[i][1], 1e-9)
zt_row = dt["zrows"].get("R2")
if zt_row and len(dt["ztab"].get("Flash", [])) == len(GRID):
    t_rho = [v[1] for v in dt["ztab"]["Flash"]]
    t_mu = [v[2] for v in dt["ztab"]["Flash"]]
    close("table twin R2 rhoFrom interpolates its zone table",
          zt_row["rhoFrom"], interp(t_rho, zt_row["pFrom"]), 1e-9)
    close("table twin R2 muFrom interpolates its zone table",
          zt_row["muFrom"], interp(t_mu, zt_row["pFrom"]), 1e-9)
    close("table twin R2 rhoTo interpolates its zone table",
          zt_row["rhoTo"], interp(t_rho, zt_row["pTo"]), 1e-9)
    close("table twin R2 muTo interpolates its zone table",
          zt_row["muTo"], interp(t_mu, zt_row["pTo"]), 1e-9)
    check("live-flash pricing moves the solved state (pJ)",
          abs(d["np"]["J"] - dt["np"]["J"]) > 100.0,
          f"{d['np']['J']} vs {dt['np']['J']}")
    check("live-flash pricing moves the row rate (Q)",
          abs(d["pipes"]["R2"]["Q"] / dt["pipes"]["R2"]["Q"] - 1.0) > 1e-5,
          f"{d['pipes']['R2']['Q']} vs {dt['pipes']['R2']['Q']}")
    check("live-flash pricing moves R2 dp",
          abs(d["pipes"]["R2"]["dp"] - dt["pipes"]["R2"]["dp"]) > 100.0,
          f"{d['pipes']['R2']['dp']} vs {dt['pipes']['R2']['dp']}")
    check("live-flash rhoFrom differs from the table interpolation",
          abs(row["rhoFrom"] - zt_row["rhoFrom"]) > 0.01,
          f"{row['rhoFrom']} vs {zt_row['rhoFrom']}")
    check("live-flash muFrom differs sharply from the table interpolation",
          abs(row["muFrom"] / zt_row["muFrom"] - 1.0) > 0.1,
          f"{row['muFrom']} vs {zt_row['muFrom']}")
    close("single-phase endpoint rhoTo agrees with the table twin",
          row["rhoTo"], zt_row["rhoTo"], 1e-9)
    close("single-phase endpoint muTo agrees with the table twin",
          row["muTo"], zt_row["muTo"], 1e-9)

# ---- 5. no-fluidZones twin: both rows read the base table ----
mblock = re.search(r"fluidZones\s*\{.*?\n\}\n", clean_src, re.S)
check("cleaned deck still declares the fluidZones block", mblock is not None)
if mblock:
    nozone_txt = clean_src.replace(mblock.group(0), "")
    rcn, outn = run_text("nozone", nozone_txt)
    check("no-zone twin returns 0", rcn == 0, outn[-300:])
    check("no-zone twin prints no fluidZone token at all",
          "fluidZone" not in outn)
    check("no-zone twin prints no data flashStation token",
          "flashStation" not in outn)
    check("no-zone twin prints no sigmaOutlet token",
          "sigmaOutlet" not in outn)
    dn = parse(text_lines(outn))
    check("no-zone twin still has 3 nodes, 2 pipes, converged solve",
          set(dn["np"]) == {"G", "J", "E"}
          and set(dn["pipes"]) == {"R1", "R2"}
          and dn["steady"] is not None
          and dn["steady"]["status"] == "converged")
    check("no-zone twin moves the junction pressure relative to the zoned deck",
          abs(d["np"]["J"] - dn["np"]["J"]) > 1000.0,
          f"{d['np']['J']} vs {dn['np']['J']}")
    check("no-zone twin moves the row rate relative to the zoned deck",
          abs(d["pipes"]["R2"]["Q"] / dn["pipes"]["R2"]["Q"] - 1.0) > 0.05,
          f"{d['pipes']['R2']['Q']} vs {dn['pipes']['R2']['Q']}")

# ---------------------------------------------------------------------------
# 6. loud refusals (all fail at load time, before any solve)
# ---------------------------------------------------------------------------
zone_abs = os.path.join(case_dir, "zoneLive.dict")
base_abs = clean_src.replace('"zoneLive.dict"', '"%s"' % zone_abs)


def refuse(label, text, needle):
    rc_, out_ = run_text("ref_" + label, text)
    check(f"refused: {label}", rc_ != 0 and needle in out_,
          (out_.strip().splitlines()[-1] if out_.strip() else "no output")[:180])


def with_zone(label, ztext, base_text=None):
    zp = os.path.join(TMP, "z_" + label + ".dict")
    with open(zp, "w") as fh:
        fh.write(ztext)
    b = base_text if base_text is not None else base_abs
    return b.replace('"%s"' % zone_abs, '"%s"' % zp)


refuse("unknown_key",
       base_abs.replace('        file "%s";' % zone_abs,
                        '        file "%s";\n        bogus 1;' % zone_abs),
       "declares unknown key 'bogus'")
refuse("missing_file",
       base_abs.replace('        file "%s";\n' % zone_abs, ""),
       "needs file")
refuse("missing_pipes",
       base_abs.replace("        pipes ( R2 );\n", ""),
       "needs pipes")
refuse("unknown_pipe",
       base_abs.replace("pipes ( R2 );", "pipes ( R9 );"),
       "names unknown pipe 'R9'")
refuse("duplicate_pipe",
       base_abs.replace("fluidZones\n{",
                        'fluidZones\n{\n    Again\n    {\n'
                        '        file "%s";\n        pipes ( R2 );\n    }'
                        % zone_abs),
       "is assigned to zones")
refuse("file_without_fluid",
       with_zone("nofluid", "nodes\n{\n    A { pressure 1e6; }\n}\n"),
       "zone file has no fluid block")
refuse("constant_fluid_zone_file",
       with_zone("const", "fluid\n{\n    rho 800;\n    mu 1e-3;\n}\n"),
       "must declare fluid pvt")
refuse("sigma_from_p_without_parachors",
       with_zone("noparachors", zone_clean.replace(
           "            parachors fromTable;\n", "")),
       "sigmaFromP needs parachors")
refuse("parachors_wrong_count",
       with_zone("badparachors", zone_clean.replace(
           "parachors fromTable;", "parachors ( 77.0 );")),
       "parachors must give one value per component")
refuse("zone_without_temperature",
       with_zone("notemp", zone_clean.replace(
           "            temperature 320.0;\n", "")),
       "compositional needs temperature")
refuse("zone_unknown_phase",
       with_zone("badphase", zone_clean.replace(
           "phase stable;", "phase plasma;")),
       "unknown compositional phase 'plasma'")
refuse("zone_descending_pressures",
       with_zone("descending", zone_clean.replace(
           "pressure ( 1.5e6 3.0e6 4.0e6 6.0e6 9.0e6 );",
           "pressure ( 3.0e6 1.5e6 4.0e6 6.0e6 9.0e6 );")),
       "compositional pressures must ascend")
refuse("zone_single_pressure_point",
       with_zone("singlep", zone_clean.replace(
           "pressure ( 1.5e6 3.0e6 4.0e6 6.0e6 9.0e6 );",
           "pressure ( 3.0e6 );")),
       "compositional needs a pressure grid")
refuse("composition_tracking_nesting",
       base_abs + "\ncompositionTracking\n{\n    maxPasses 3;\n"
                  "    tolerance 1e-12;\n}\n",
       "fluidZones composes with compositionTracking")

print()
if fails:
    print(f"FAIL {len(fails)} checks (of {nchecks[0]}):")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"PASS {nchecks[0]} checks: liveFlash fluidZone station flash/LBC/WK, "
      "endpoint zone properties, conservation, table twin (independent grid), "
      "no-zone twin, 14 refusals")
