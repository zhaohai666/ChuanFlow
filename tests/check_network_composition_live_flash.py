#!/usr/bin/env python3
"""Verification of composition tracking on a live-flash steady network (5.556).

usage: check_network_composition_live_flash.py <exe> <case.dict>

`compositionTracking{}` on a compositional network whose fluid declares
`liveFlash true` (with per-station WK surface tension) keeps the per-station
tpFlash march: every pipe priced at a node's mixed composition carries its own
live-flash state instead of a regenerated rho/mu table.

The checker never trusts the kernel. It:
  flash    re-derives every printed flashStation (rho, mu, sigma) of both zoned
           rows with an independent Python PR76 TP flash + LBC + Weinaug-Katz
           and requires agreement to <1e-8 relative;
  zones    pins R1 to its declared G1 feed and R2 to the junction mix, checks
           M, rhoIn and nDot = |Q| rhoIn / M against the independent flash;
  mixing   re-derives compositionNode J1 from the reported row molar rate and
           the base-composition injection (pinned wrong readings included);
  budget   3 passes end before the 1e-12 fixed point: honest converged no with
           the closing maxMove > tolerance, and R2 is within the one-pass lag
           of the final J1 mix;
  twin     removes liveFlash/sigmaFromP/parachors from the same deck: the
           generated-table path still prints pvtTable + compositionTable, no
           flashStation / compositionLiveFlash lines, and prices the same
           mixture differently (phase density, not table interpolation);
  refuse   10 malformed declarations fail loudly at load time.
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

R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
ZC = 0.3074
ATM = 101325.0
K_CRIT_OVER_B = ZC / OMEGA_B

# Published component constants (src/pvt/src/components.cpp):
# name -> (MW g/mol, Tc K, Pc Pa, acentric).
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115),
    "nButane": (58.123, 425.125, 37.962e5, 0.2002),
}
NAMES = ["methane", "nButane"]
PARA_CGS = {"methane": 77.0, "nButane": 189.9}
PARACHORS = [PARA_CGS[c] * (10.0 ** -6.75) for c in NAMES]
BASE_Z = [0.50, 0.50]
FEED_G1 = [0.80, 0.20]
T_CASE = 320.0
P_SINK = 4.0e6
S1 = 0.004
S2 = 0.002
GRID = [1.5e6, 3.0e6, 4.0e6, 6.0e6, 9.0e6]

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    if not ok:
        fails.append(f"{name} {detail}".strip())


def close(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def close_vec(name, got, want, rtol, atol=1e-12):
    worst = max(abs(a - b) for a, b in zip(got, want))
    scale = max(abs(b) for b in want)
    check(name, worst <= atol + rtol * scale,
          f"got {['%.12g' % v for v in got]} want {['%.12g' % v for v in want]}")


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


def molar_mass(z):
    return sum(zi * CT[c][0] * 1.0e-3 for zi, c in zip(z, NAMES))


PREFIX = "[chflow] "


def text_lines(out):
    return [l[len(PREFIX):] if l.startswith(PREFIX) else l
            for l in out.splitlines() if l.strip()]


def parse(lines_):
    d = {"summary": None, "liveflash": None, "rows": {}, "nodes": {},
         "stations": {}, "pipes": {}, "np": {}, "steady": None,
         "pvt_table": 0, "zone_table": {}, "has_flash_sigma": 0,
         "flashStations": 0}
    for l in lines_:
        if l.startswith("flashStation "):
            d["flashStations"] += 1
        m = re.match(r"compositionTracking passes (\d+) maxMove (\S+) tolerance (\S+) "
                     r"converged (yes|no) repriced (yes|no) components (\d+) names ?(.*)$", l)
        if m:
            d["summary"] = {
                "passes": int(m.group(1)), "maxMove": float(m.group(2)),
                "tolerance": float(m.group(3)), "converged": m.group(4) == "yes",
                "repriced": m.group(5) == "yes", "components": int(m.group(6)),
                "names": m.group(7).split()}
            continue
        m = re.match(r"compositionLiveFlash path (\S+) sigmaFromP (yes|no)$", l)
        if m:
            d["liveflash"] = {"path": m.group(1), "sigma": m.group(2)}
            continue
        m = re.match(r"compositionRow (\S+) up (\S+) q (\S+) rhoIn (\S+) M (\S+) "
                     r"nDot (\S+) pvt (zone|base) mole (.*)$", l)
        if m:
            d["rows"][m.group(1)] = {
                "up": m.group(2), "q": float(m.group(3)),
                "qStr": m.group(3), "rhoIn": float(m.group(4)),
                "M": float(m.group(5)), "nDot": float(m.group(6)),
                "pvt": m.group(7),
                "mole": [float(v) for v in m.group(8).split()]}
            continue
        m = re.match(r"compositionNode (\S+) feed (yes|no) mole (.*)$", l)
        if m:
            d["nodes"][m.group(1)] = {
                "feed": m.group(2) == "yes",
                "mole": [float(v) for v in m.group(3).split()]}
            continue
        m = re.match(r"compositionTable (\S+) p (\S+) rho (\S+) mu (\S+)$", l)
        if m:
            d["zone_table"].setdefault(m.group(1), []).append(
                (float(m.group(2)), float(m.group(3)), float(m.group(4))))
            continue
        m = re.match(r"pvtTable p (\S+) rho (\S+) mu (\S+)$", l)
        if m:
            d["pvt_table"] += 1
            continue
        m = re.match(r"flashStation (\S+) i (\d+) p (\S+) rho (\S+) mu (\S+) sigma (\S+)$", l)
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
                "sigmaOutlet": float(m.group(7)) if m.group(7) else None,
                "line": l}
            continue
        m = re.match(r"node (\S+) p (\S+)$", l)
        if m:
            d["np"][m.group(1)] = float(m.group(2))
            continue
        m = re.match(r"steady solved: iterations=(\d+) residual=(\S+) \((.*)\)$", l)
        if m:
            d["steady"] = {"iterations": int(m.group(1)),
                           "residual": float(m.group(2)), "status": m.group(3)}
            continue
    return d


def run(raw_path):
    p = subprocess.run([exe, raw_path], capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def run_text(text):
    with tempfile.TemporaryDirectory(prefix="cf_netlf_") as d:
        p = os.path.join(d, "case.dict")
        with open(p, "w") as fh:
            fh.write(text)
        return run(p)


# ---------------------------------------------------------------------------
# main run
# ---------------------------------------------------------------------------
rc, out, err = run(case)
check("original liveFlash tracking case returns 0", rc == 0,
      f"rc={rc} err={err[:240]}")
lines = text_lines(out)
d = parse(lines)

check("summary parsed", d["summary"] is not None)
check("compositionLiveFlash line present",
      d["liveflash"] == {"path": "tpFlash", "sigma": "yes"},
      str(d["liveflash"]))
check("all 3 node pressures parsed", set(d["np"]) == {"G1", "J1", "E"},
      str(sorted(d["np"])))
check("both pipe lines parsed", set(d["pipes"]) == {"R1", "R2"},
      str(sorted(d["pipes"])))
check("both compositionRow lines parsed", set(d["rows"]) == {"R1", "R2"},
      str(sorted(d["rows"])))
check("no pvtTable rows on the live-flash path", d["pvt_table"] == 0,
      f"{d['pvt_table']}")
check("no compositionTable rows on the live-flash path",
      d["zone_table"] == {}, str(sorted(d["zone_table"])))
check("steady solved converged", d["steady"] is not None
      and d["steady"]["status"] == "converged"
      and d["steady"]["residual"] < 1e-9, str(d["steady"]))

for k in ("R1", "R2"):
    st = d["stations"].get(k, [])
    check(f"{k} prints 24 flash stations", len(st) == 24, f"{len(st)}")
    check(f"{k} station indices 0..23",
          [s["i"] for s in st] == list(range(24)))
    check(f"{k} station pressures positive and descending",
          all(s["p"] > 0.0 for s in st)
          and all(st[j]["p"] >= st[j + 1]["p"] for j in range(23)),
          f"p0={st[0]['p'] if st else None}")

# ---- every flash station vs independent PR flash / LBC / WK ----
if len(d["stations"].get("R1", [])) == 24 and len(d["stations"].get("R2", [])) == 24:
    for k in ("R1", "R2"):
        z = normalise(d["rows"][k]["mole"])
        for s in d["stations"][k]:
            w = fluid_props(z, T_CASE, s["p"])
            close(f"{k} station {s['i']} rho vs independent flash",
                  s["rho"], w["rho"], 1e-8)
            close(f"{k} station {s['i']} mu vs independent LBC",
                  s["mu"], w["mu"], 1e-8)
            close(f"{k} station {s['i']} sigma vs independent WK",
                  s["sigma"], w["sigma"], 1e-8, 1e-12)
            check(f"{k} station {s['i']} is a two-phase split",
                  not w["single"] and 0.1 < w["beta"] < 0.999,
                  f"beta={w['beta']} single={w['single']}")
        last = d["stations"][k][-1]
        close(f"{k} sigmaOutlet == last station sigma",
              d["pipes"][k]["sigmaOutlet"], last["sigma"], 1e-11)

# ---- per-row bookkeeping: M, rhoIn, nDot at the row's own composition ----
for name in ("R1", "R2"):
    row = d["rows"][name]
    z = normalise(row["mole"])
    check(f"{name} row priced as a zone", row["pvt"] == "zone", row["pvt"])
    close(f"{name} mole sums to 1", sum(row["mole"]), 1.0, 1e-12, 1e-12)
    close(f"{name} M == sum(z MW)", row["M"], molar_mass(z), 1e-12)
    rhoIn_want = fluid_props(z, T_CASE, d["np"][row["up"]])["rho"]
    close(f"{name} rhoIn == independent flash at upstream node p",
          row["rhoIn"], rhoIn_want, 1e-8)
    close(f"{name} nDot == |Q| rhoIn / M", row["nDot"],
          abs(row["q"]) * row["rhoIn"] / row["M"], 1e-9)
    up_name = row["up"]
    frm, to = ("G1", "J1") if name == "R1" else ("J1", "E")
    check(f"{name} upstream node matches flow polarity",
          up_name == (frm if row["q"] >= 0 else to), f"up={up_name}")

# ---- feeds and exact composition identities ----
close_vec("R1 mole == G1 feed", d["rows"]["R1"]["mole"], FEED_G1, 0.0, 1e-12)
check("G1 is a declared feed", d["nodes"]["G1"]["feed"])
check("J1 is a mixed node", not d["nodes"]["J1"]["feed"])
close_vec("node G1 mole == G1 feed", d["nodes"]["G1"]["mole"], FEED_G1, 0.0, 1e-12)
close_vec("node E carries R2 exactly (one arriving stream)",
          d["nodes"]["E"]["mole"], d["rows"]["R2"]["mole"], 0.0, 1e-12)
check("R2 moved off the base composition",
      max(abs(a - b) for a, b in zip(d["rows"]["R2"]["mole"], BASE_Z)) > 0.05,
      str(d["rows"]["R2"]["mole"]))

# ---- junction mixing by molar flow conservation ----
rho_base_J1 = fluid_props(BASE_Z, T_CASE, d["np"]["J1"])["rho"]
M_base = molar_mass(BASE_Z)
n_dot_inj = S2 * rho_base_J1 / M_base
row1 = d["rows"]["R1"]
num = [row1["nDot"] * row1["mole"][c] + n_dot_inj * BASE_Z[c]
       for c in range(2)]
den = row1["nDot"] + n_dot_inj
expected = [v / den for v in num]
close_vec("compositionNode J1 == independent molar mixing",
          d["nodes"]["J1"]["mole"], expected, 0.0, 1e-10)
# pinned wrong readings: volumetric-weighted and mass-weighted means
vol_num = [abs(row1["q"]) * row1["mole"][c] + S2 * BASE_Z[c]
           for c in range(2)]
vol_den = abs(row1["q"]) + S2
mass_num = [abs(row1["q"]) * row1["rhoIn"] * row1["mole"][c]
            + S2 * rho_base_J1 * BASE_Z[c] for c in range(2)]
mass_den = abs(row1["q"]) * row1["rhoIn"] + S2 * rho_base_J1
wrong_vol = [v / vol_den for v in vol_num]
wrong_mass = [v / mass_den for v in mass_num]
d_vol = max(abs(a - b) for a, b in zip(wrong_vol, d["nodes"]["J1"]["mole"]))
d_mass = max(abs(a - b) for a, b in zip(wrong_mass, d["nodes"]["J1"]["mole"]))
check("volumetric-weighted mean is a different reading (pinned wrong)",
      d_vol > 1e-3, f"diff={d_vol:.6g}")
check("mass-flow-weighted mean is a different reading (pinned wrong)",
      d_mass > 1e-3, f"diff={d_mass:.6g}")
# R2 was priced at the previous pass's J1 mix: one-pass lag, close but not equal
lag = max(abs(a - b) for a, b in zip(d["rows"]["R2"]["mole"],
                                     d["nodes"]["J1"]["mole"]))
check("R2 zone is within the one-pass lag of the final J1 mix",
      0.0 < lag < 1e-4, f"lag={lag:.6g}")

# ---- conservation and fixed pressures ----
close("R1 rate equals its declared source", abs(d["rows"]["R1"]["q"]), S1, 0.0, 1e-9)
close("Q_R2 = Q_R1 + S2", d["pipes"]["R2"]["Q"],
      d["pipes"]["R1"]["Q"] + S2, 0.0, 1e-9)
close("sink E held at declared pressure", d["np"]["E"], P_SINK, 0.0, 1e-6)
check("feed and junction pressures above sink",
      d["np"]["G1"] > d["np"]["J1"] > d["np"]["E"],
      f"G1={d['np']['G1']} J1={d['np']['J1']} E={d['np']['E']}")

# ---- budget honesty ----
s = d["summary"]
check("3 passes stop before the 1e-12 fixed point (converged no)",
      s["converged"] is False and s["passes"] == 3,
      f"converged={s['converged']} passes={s['passes']}")
check("repricing reported yes", s["repriced"])
check("closing maxMove above tolerance",
      s["maxMove"] > s["tolerance"] and s["maxMove"] < 1.0,
      f"maxMove={s['maxMove']} tol={s['tolerance']}")
check("tolerance echo", abs(s["tolerance"] - 1e-12) <= 1e-24)
check("component count and names",
      s["components"] == 2 and s["names"] == NAMES, str(s["names"]))

# ---- generated-table twin: the old path is untouched and prices it differently ----
with open(case) as fh:
    src = fh.read()


def no_comments(t):
    return "\n".join(l.split("//")[0] for l in t.splitlines())


twin = no_comments(src).replace("            liveFlash true;\n", "")
twin = twin.replace("            sigmaFromP true;\n", "")
twin = twin.replace("            parachors fromTable;\n", "")
check("twin built without liveFlash lines",
      "liveFlash" not in twin and "sigmaFromP" not in twin)
rc_t, out_t, err_t = run_text(twin)
check("generated-table twin returns 0", rc_t == 0, f"rc={rc_t} err={err_t[:200]}")
td = parse(text_lines(out_t))
check("twin emits pvtTable rows", td["pvt_table"] == len(GRID),
      f"{td['pvt_table']}")
check("twin emits zone tables for both rows",
      set(td["zone_table"]) == {"R1", "R2"}
      and all(len(v) == len(GRID) for v in td["zone_table"].values()))
check("twin emits no compositionLiveFlash line", td["liveflash"] is None)
check("twin emits no flashStation lines", td["flashStations"] == 0)
check("twin is also budget-limited", td["summary"] is not None
      and td["summary"]["passes"] == 3 and not td["summary"]["converged"])
check("twin R2 composition differs from the live-flash split",
      max(abs(a - b) for a, b in zip(td["rows"]["R2"]["mole"],
                                     d["rows"]["R2"]["mole"])) > 0.01,
      str(td["rows"]["R2"]["mole"]))
# the live-flash station rho at p=4e6 is not a table interpolation
tbl_r2 = [r for p, r, _ in td["zone_table"]["R2"] if abs(p - 4.0e6) < 1.0][0]
st_r2 = min(d["stations"]["R2"], key=lambda q: abs(q["p"] - 4.0e6))
check("live-flash R2 density differs from its generated table entry",
      abs(st_r2["rho"] - tbl_r2) > 5.0, f"{st_r2['rho']} vs {tbl_r2}")
check("live-flash R2 dp differs from the table twin",
      abs(d["pipes"]["R2"]["dp"] - td["pipes"]["R2"]["dp"]) > 50.0,
      f"{d['pipes']['R2']['dp']} vs {td['pipes']['R2']['dp']}")

# ---- refusals (all fail at load time) ----
def remove_block(text, key):
    i = text.index(key)
    b = text.index("{", i)
    depth = 0
    for j in range(b, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
    raise SystemExit(f"unbalanced block {key}")


def strip_node_compositions(text):
    return re.sub(r"\{\s*composition\s*\{[^}]*\}\s*\}", "{ }", text)


def replace_block(text, key, replacement):
    i = text.index(key)
    b = text.index("{", i)
    depth = 0
    for j in range(b, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + replacement + text[j + 1:]
    raise SystemExit(f"unbalanced block {key}")


def refuse(label, text, needle):
    rc_, out_, err_ = run_text(text)
    check(f"refuse {label}", rc_ != 0 and needle in (out_ + err_),
          f"rc={rc_} out={out_[:120]} err={err_[:200]}")


clean = no_comments(src)
const_fluid = replace_block(clean, "fluid", "fluid\n{\n    rho 800;\n    mu 1e-3;\n}")
refuse("compositionTracking on a constant fluid",
       strip_node_compositions(const_fluid), "needs a compositional fluid")
refuse("node composition without the tracking block",
       remove_block(clean, "compositionTracking"), "no compositionTracking block")
refuse("unknown key in compositionTracking",
       clean.replace("maxPasses 3;", "maxPasses 3;\n    bogus 1;"),
       "is not one of maxPasses")
refuse("maxPasses 0", clean.replace("maxPasses 3;", "maxPasses 0;"),
       "maxPasses must be at least 1")
refuse("tolerance 0", clean.replace("tolerance 1e-12;", "tolerance 0.0;"),
       "mole-fraction move")
refuse("underRelaxation > 1",
       clean.replace("underRelaxation 1.0;", "underRelaxation 1.5;"),
       "underRelaxation outside (0, 1]")
refuse("node composition unknown component",
       clean.replace("nButane 0.20; }", "propane 0.20; }"),
       "not a component of the fluid's base composition")
refuse("node composition omits a component",
       clean.replace("methane 0.80; nButane 0.20;", "methane 1.0;"),
       "omits component 'nButane'")
refuse("compositionTracking nested with thermalCoupling",
       clean.replace("compositionTracking\n{",
                     "thermalCoupling { enabled true; }\ncompositionTracking\n{"),
       "composes with thermalCoupling")
refuse("sigmaFromP without parachors",
       clean.replace("            parachors fromTable;\n", ""),
       "sigmaFromP needs parachors")

if fails:
    print(f"FAIL {len(fails)} checks:")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"PASS {nchecks[0]} checks: liveFlash composition tracking station flash/LBC/WK, "
      "per-row zones, molar junction mix, budget honesty, table twin gate, 10 refusals")
