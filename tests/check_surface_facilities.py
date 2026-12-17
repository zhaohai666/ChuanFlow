#!/usr/bin/env python3
"""5.502 (SURFDEEP): independent verification of the surface-facility point
elements -- staged compression with interstage cooling, anti-surge recycle
control, turboexpander, fired heater, UA-rated cooler and three-phase
separator rating.

Every printed line is re-derived from the case dictionary alone:

  * multiCmp / multiCmpStage: equal stage split r_s = PR^(1/N), the stage
    polytropic head and discharge temperature, the intercooler effectiveness
    law T_next = T_out - eps (T_out - T_cool), mass rate from suction, head
    and power sums; plus the cooling inequalities (cooled train cheaper than
    a single stage, dry train dearer, ideal cooler cheapest);
  * surgeCtl: the quadratic ratio curve, the recycle decision q_process
    against q_s = surgeFraction * ratedRate, machine flow / recycle rate /
    margin / pressure / head / power at the machine flow;
  * expander: T2s, T2 = T1 - eta_s (T1 - T2s), cp = k R/(k-1), specific
    works, powers, and the isentropic limit;
  * heater: m = p q/(Z R T1), Q = m cp (T2 - T1), Q_f = Q / eta;
  * cooler: NTU = UA / (m cp), eps = 1 - exp(-NTU), duty and outlet, plus
    the UA = 0 identity and cooler-cannot-heat ordering;
  * threePhaseSep: Standing / Vazquez-Beggs / Dranchuk-Abou-Kassem black-oil
    flash at (p, T), operating oil/water/gas rates, circular-segment areas
    for the liquid level and weir, Souders-Brown gas limit, holdups from
    effective length, utilizations, governing phase and status, mass closure.

Out-of-envelope declarations are refused loudly (staged count / ratio /
cooler guards, curve and surge guards, expander / heater / cooler guards,
three-phase geometry / fluid guards).

usage: check_surface_facilities.py <pointExe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys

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


text = re.sub(r"//[^\n]*", "", open(CASE).read())


def arms_of(block_name):
    body = block_body(text, block_name)
    if body is None:
        raise SystemExit(f"case has no {block_name}{{}} block")
    return {n: block_body(body, n) for n in top_names(body)}


# ---------------------------------------------------------------- run exe
proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
if proc.returncode != 0:
    raise SystemExit(f"point exe failed rc={proc.returncode}\n"
                     f"{proc.stdout}\n{proc.stderr}")


def parse_kv(tokens):
    d = {}
    for a, b in zip(tokens[0::2], tokens[1::2]):
        if a in ("status", "governing"):
            d[a] = b
        else:
            try:
                d[a] = float(b)
            except ValueError:
                d[a] = b
    return d


lines = [ln.replace("[chflow]", "").split() for ln in proc.stdout.splitlines()]
lines = [t for t in lines if t]

multi, multi_stages = {}, {}
surge, expander, heater, cooler, tpsep = {}, {}, {}, {}, {}

for tok in lines:
    if tok[0] == "multiCmp":
        multi[tok[1]] = parse_kv(tok[2:])
    elif tok[0] == "multiCmpStage":
        multi_stages[(tok[1], int(tok[2]))] = parse_kv(tok[3:])
    elif tok[0] == "surgeCtl":
        surge[tok[1]] = parse_kv(tok[2:])
    elif tok[0] == "expander":
        expander[tok[1]] = parse_kv(tok[2:])
    elif tok[0] == "heater":
        heater[tok[1]] = parse_kv(tok[2:])
    elif tok[0] == "cooler":
        cooler[tok[1]] = parse_kv(tok[2:])
    elif tok[0] == "threePhaseSep":
        tpsep[tok[1]] = parse_kv(tok[2:])

# ------------------------------------------------------- multi-stage arms
mc_arms = arms_of("multiCompressors")
check("all multiCmp arms printed", len(multi) == len(mc_arms),
      f"got {len(multi)} want {len(mc_arms)}")

for name, body in mc_arms.items():
    n = int(scalar(body, "stages"))
    p1 = scalar(body, "suctionPressure")
    T1 = scalar(body, "suctionTemperature")
    q = scalar(body, "rate")
    PR = scalar(body, "pressureRatio")
    eta = scalar(body, "polytropicEfficiency", 1.0)
    k = scalar(body, "kappa")
    R = scalar(body, "specificGasConstant")
    Z = scalar(body, "compressibility", 1.0)
    Tcool = scalar(body, "coolerTemperature", 0.0)
    ec = scalar(body, "coolerEffectiveness", 1.0)
    if name not in multi:
        check(f"multiCmp {name} printed", False)
        continue
    g = multi[name]
    ex = (k - 1.0) / k
    rs = PR ** (1.0 / n)
    m = p1 * q / (Z * R * T1)
    p, T = p1, T1
    stages = []
    for i in range(n):
        h = Z * R * T / ex * (rs ** ex - 1.0)
        Tout = T * rs ** (ex / eta)
        w0 = m * h
        w = w0 / eta
        stages.append((p, p * rs, T, Tout, h, w0, w))
        p *= rs
        if i + 1 < n:
            T = Tout - ec * (Tout - Tcool)
    tot_h = sum(s[4] for s in stages)
    tot_w0 = sum(s[5] for s in stages)
    tot_w = sum(s[6] for s in stages)

    check(f"multiCmp {name} stages count", int(g["stages"]) == n,
          f"got {g['stages']} want {n}")
    for key, want in (("pr", PR), ("prStage", rs), ("p1", p1),
                      ("t1", T1), ("q", q), ("p2", p1 * PR),
                      ("t2", stages[-1][3]), ("m", m), ("h", tot_h),
                      ("w0", tot_w0), ("w", tot_w), ("eta", eta)):
        cnum(f"multiCmp {name} {key}", g.get(key), want)
    check(f"multiCmp {name} shaft power >= ideal power",
          g["w"] >= g["w0"] - 1e-9 * abs(g["w0"]))
    check(f"multiCmp {name} stage lines count",
          sum(1 for (nm, _i) in multi_stages if nm == name) == n)
    for i, (pin, pout, tin, tout, h, w0, w) in enumerate(stages):
        sg = multi_stages.get((name, i))
        if sg is None:
            check(f"multiCmpStage {name} {i} printed", False)
            continue
        for key, want in (("pin", pin), ("pout", pout), ("tin", tin),
                          ("tout", tout), ("h", h), ("w0", w0), ("w", w)):
            cnum(f"multiCmpStage {name}[{i}] {key}", sg.get(key), want)
        check(f"multiCmpStage {name}[{i}] pressure ratio is r_s",
              near(sg["pout"] / sg["pin"], rs, 1e-9))

if "M3" in multi and "M1" in multi:
    check("M3 intercooled shaft power below single-stage M1",
          multi["M3"]["w"] < multi["M1"]["w"],
          f"{multi['M3']['w']} vs {multi['M1']['w']}")
if "M3Dry" in multi and "M1" in multi:
    check("M3Dry uncooled staged power above single-stage M1",
          multi["M3Dry"]["w"] > multi["M1"]["w"],
          f"{multi['M3Dry']['w']} vs {multi['M1']['w']}")
    cnum("M3Dry discharge temperature equals single-stage M1",
         multi["M3Dry"]["t2"], multi["M1"]["t2"])
if "M3Ideal" in multi and "M3" in multi:
    check("M3Ideal ideal cooler cheaper than M3 partial cooler",
          multi["M3Ideal"]["w"] < multi["M3"]["w"],
          f"{multi['M3Ideal']['w']} vs {multi['M3']['w']}")

# ---------------------------------------------------------------- surge
sg_arms = arms_of("surgeControls")
check("all surgeCtl arms printed", len(surge) == len(sg_arms),
      f"got {len(surge)} want {len(sg_arms)}")

for name, body in sg_arms.items():
    Qr = scalar(body, "ratedRate")
    PRr = scalar(body, "pressureRatio")
    PRsh = scalar(body, "shutoffRatio", PRr)
    sf = scalar(body, "surgeFraction")
    qproc = scalar(body, "processRate")
    p1 = scalar(body, "suctionPressure")
    T1 = scalar(body, "suctionTemperature")
    eta = scalar(body, "polytropicEfficiency", 1.0)
    k = scalar(body, "kappa")
    R = scalar(body, "specificGasConstant")
    Z = scalar(body, "compressibility", 1.0)
    if name not in surge:
        check(f"surgeCtl {name} printed", False)
        continue
    g = surge[name]
    qs = sf * Qr
    rec = qproc < qs
    qm = qs if rec else qproc
    qrec = qm - qproc
    pr = PRsh - (PRsh - PRr) * (qm / Qr) ** 2
    ex = (k - 1.0) / k
    m = p1 * qm / (Z * R * T1)
    h = Z * R * T1 / ex * (pr ** ex - 1.0)
    w0 = m * h
    w = w0 / eta
    t2 = T1 * pr ** (ex / eta)
    margin = (qm - qs) / qs
    check(f"surgeCtl {name} status",
          g["status"] == ("RECYCLE" if rec else "STABLE"),
          f"got {g['status']} want {'RECYCLE' if rec else 'STABLE'}")
    for key, want in (("qproc", qproc), ("qmach", qm), ("qrec", qrec),
                      ("qsurge", qs), ("margin", margin), ("pr", pr),
                      ("p1", p1), ("p2", p1 * pr), ("t1", T1), ("t2", t2),
                      ("m", m), ("h", h), ("w0", w0), ("w", w)):
        cnum(f"surgeCtl {name} {key}", g.get(key), want)
    check(f"surgeCtl {name} margin non-negative", margin >= -1e-12)
    check(f"surgeCtl {name} machine flow >= surge flow",
          qm >= qs - 1e-12)

if "SStable" in surge and "SRecycle" in surge:
    check("SStable recycle zero", abs(surge["SStable"]["qrec"]) < 1e-12)
    check("SRecycle controls at surge flow",
          near(surge["SRecycle"]["qmach"], surge["SRecycle"]["qsurge"]))
    check("SRecycle margin zero",
          abs(surge["SRecycle"]["margin"]) < 1e-12)
    check("SRecycle lower ratio than SStable (curve falls with flow)",
          surge["SRecycle"]["pr"] > surge["SStable"]["pr"])
if "SZero" in surge and "SRecycle" in surge:
    check("SZero recycles full surge flow",
          near(surge["SZero"]["qrec"], surge["SZero"]["qsurge"]))
    for key in ("qmach", "pr", "p2", "t2", "w", "h"):
        cnum(f"SZero machine state {key} equals SRecycle",
             surge["SZero"][key], surge["SRecycle"][key])
if "SAtSurge" in surge:
    check("SAtSurge is stable (not recycling)",
          surge["SAtSurge"]["status"] == "STABLE")
    check("SAtSurge recycle zero", abs(surge["SAtSurge"]["qrec"]) < 1e-12)
    check("SAtSurge margin zero",
          abs(surge["SAtSurge"]["margin"]) < 1e-12)

# -------------------------------------------------------------- expander
ex_arms = arms_of("expanders")
check("all expander arms printed", len(expander) == len(ex_arms))
for name, body in ex_arms.items():
    p1 = scalar(body, "suctionPressure")
    p2 = scalar(body, "dischargePressure")
    T1 = scalar(body, "suctionTemperature")
    q = scalar(body, "rate")
    eta = scalar(body, "isentropicEfficiency", 1.0)
    k = scalar(body, "kappa")
    R = scalar(body, "specificGasConstant")
    Z = scalar(body, "compressibility", 1.0)
    if name not in expander:
        check(f"expander {name} printed", False)
        continue
    g = expander[name]
    ratio = p2 / p1
    ex = (k - 1.0) / k
    cp = k * R / (k - 1.0)
    T2s = T1 * ratio ** ex
    T2 = T1 - eta * (T1 - T2s)
    ws = cp * (T1 - T2s)
    w = cp * (T1 - T2)
    m = p1 * q / (Z * R * T1)
    check(f"expander {name} temperature ordering",
          T2s <= T2 + 1e-9 and T2 < T1)
    for key, want in (("pr", ratio), ("p1", p1), ("p2", p2),
                      ("t1", T1), ("t2s", T2s), ("t2", T2), ("q", q),
                      ("m", m), ("ws", ws), ("w", w), ("w0", m * ws),
                      ("pw", m * w)):
        cnum(f"expander {name} {key}", g.get(key), want)
    check(f"expander {name} w = eta_s ws",
          near(g["w"], eta * g["ws"], 1e-9))
if "E1" in expander and "EIsen" in expander:
    cnum("EIsen outlet equals isentropic endpoint",
         expander["EIsen"]["t2"], expander["EIsen"]["t2s"])
    check("E1 outlet warmer than isentropic endpoint",
          expander["E1"]["t2"] > expander["E1"]["t2s"])
    check("E1 recovered power below isentropic EIsen",
          expander["E1"]["pw"] < expander["EIsen"]["pw"])

# ---------------------------------------------------------------- heater
ht_arms = arms_of("heaters")
check("all heater arms printed", len(heater) == len(ht_arms))
for name, body in ht_arms.items():
    p = scalar(body, "pressure")
    T1 = scalar(body, "temperatureIn")
    T2 = scalar(body, "temperatureOut")
    q = scalar(body, "rate")
    cp = scalar(body, "heatCapacity")
    eta = scalar(body, "efficiency")
    R = scalar(body, "specificGasConstant")
    Z = scalar(body, "compressibility", 1.0)
    if name not in heater:
        check(f"heater {name} printed", False)
        continue
    g = heater[name]
    m = p * q / (Z * R * T1)
    duty = m * cp * (T2 - T1)
    qfuel = duty / eta
    for key, want in (("p", p), ("t1", T1), ("t2", T2), ("q", q),
                      ("m", m), ("duty", duty), ("qfuel", qfuel),
                      ("eff", eta)):
        cnum(f"heater {name} {key}", g.get(key), want)
    check(f"heater {name} fired duty exceeds process duty",
          qfuel > duty)

# ---------------------------------------------------------------- cooler
cl_arms = arms_of("coolers")
check("all cooler arms printed", len(cooler) == len(cl_arms))
for name, body in cl_arms.items():
    p = scalar(body, "pressure")
    T1 = scalar(body, "temperatureIn")
    q = scalar(body, "rate")
    cp = scalar(body, "heatCapacity")
    ua = scalar(body, "ua")
    Tc = scalar(body, "coolantTemperature")
    R = scalar(body, "specificGasConstant")
    Z = scalar(body, "compressibility", 1.0)
    if name not in cooler:
        check(f"cooler {name} printed", False)
        continue
    g = cooler[name]
    m = p * q / (Z * R * T1)
    C = m * cp
    ntu = ua / C
    eps = 1.0 - math.exp(-ntu)
    duty = eps * C * (T1 - Tc)
    T2 = T1 - duty / C
    for key, want in (("p", p), ("t1", T1), ("t2", T2), ("q", q),
                      ("m", m), ("C", C), ("ntu", ntu), ("eps", eps),
                      ("duty", duty), ("ua", ua), ("tc", Tc)):
        cnum(f"cooler {name} {key}", g.get(key), want)
    check(f"cooler {name} outlet between coolant and inlet",
          Tc - 1e-9 <= g["t2"] <= T1 + 1e-9)
if "C0" in cooler:
    check("C0 zero-UA identity outlet temperature",
          near(cooler["C0"]["t2"], cooler["C0"]["t1"]))
    check("C0 zero-UA identity zero duty",
          abs(cooler["C0"]["duty"]) < 1e-12
          and abs(cooler["C0"]["eps"]) < 1e-12)
if "C1" in cooler:
    check("C1 rated cooler 0 < eps < 1",
          0.0 < cooler["C1"]["eps"] < 1.0)
    check("C1 duty = eps C (T1 - Tc)",
          near(cooler["C1"]["duty"],
               cooler["C1"]["eps"] * cooler["C1"]["C"]
               * (cooler["C1"]["t1"] - cooler["C1"]["tc"])))

# ------------------------------------------- independent black-oil flash
PSI = 6894.757293168361
SCF_STB = 5.614583333333333
RHO_WATER_GAMMA = 999.014
P_STD, T_STD = 101325.0, 288.15
R_GAS = 8.314462618
M_AIR = 28.9647e-3
LBFT3_TO_SI = 16.0184634


def standing_pb(gg, api, tf, rs_scf):
    a = 0.00091 * tf - 0.0125 * api
    return max(18.2 * ((rs_scf / gg) ** 0.83 * 10.0 ** a - 1.4), 0.0)


def vb_rs(p_psia, gg, api, tf):
    if api <= 30.0:
        c1, c2, c3 = 0.0362, 1.0937, 25.724
    else:
        c1, c2, c3 = 0.0178, 1.187, 23.931
    tr = tf + 459.67
    return c1 * gg * max(p_psia, 0.0) ** c2 * math.exp(c3 * api / tr)


def vb_bo(p_psia, rs_scf, pb_psia, gg, api, tf):
    heavy = api > 30.0
    c1 = 4.670e-4 if heavy else 4.677e-4
    c2 = 1.100e-5 if heavy else 1.751e-5
    c3 = 1.337e-9 if heavy else -1.811e-8
    t_term = (tf - 60.0) * api / gg
    bob = 1.0 + c1 * rs_scf + c2 * t_term + c3 * rs_scf * t_term
    if p_psia <= pb_psia:
        return bob
    co = (-1433.0 + 5.0 * rs_scf + 17.2 * tf - 1180.0 * gg
          + 12.61 * api) / (1.0e5 * p_psia)
    return bob * math.exp(co * (pb_psia - p_psia))


def standing_pc(gg):
    if gg < 0.75:
        return (677.0 + 15.0 * gg - 37.5 * gg * gg,
                168.0 + 325.0 * gg - 12.5 * gg * gg)
    return (706.0 + 51.0 * gg - 11.1 * gg * gg,
            187.0 + 330.0 * gg - 71.5 * gg * gg)


def dak_z(p_psia, tr_rankine, ppc, tpc):
    A = (0.3265, -1.0700, -0.5339, 0.01569, -0.05165,
         0.5475, -0.7361, 0.1844, 0.1056, 0.6134, 0.7210)
    pr = max(p_psia, 1e-6) / ppc
    tr = tr_rankine / tpc
    t1 = A[0] + A[1] / tr + A[2] / tr ** 3 + A[3] / tr ** 4 + A[4] / tr ** 5
    t2 = A[5] + A[6] / tr + A[7] / (tr * tr)

    def z_of_rho(rho):
        r2 = rho * rho
        return (1.0 + t1 * rho + t2 * r2
                - A[8] * (A[6] / tr + A[7] / (tr * tr)) * rho ** 5
                + A[9] * (1.0 + A[10] * r2) * (r2 / tr ** 3)
                * math.exp(-A[10] * r2))

    def residual(z):
        return z_of_rho(0.27 * pr / (z * tr)) - z

    lo, hi = 0.05, 3.0
    if residual(lo) <= 0.0:
        return lo
    if residual(hi) >= 0.0:
        return hi
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-13 * hi:
            break
    return 0.5 * (lo + hi)


def black_oil(gg, oil_density, gor, T, p_pa):
    gamma_o = oil_density / RHO_WATER_GAMMA
    api = 141.5 / gamma_o - 131.5
    p_psia = max(p_pa, 1.0) / PSI
    tf = T * 1.8 - 459.67
    tr = T * 1.8
    gor_scf = gor * SCF_STB
    pb_psia = standing_pb(gg, api, tf, gor_scf)
    if p_pa <= pb_psia * PSI:
        rs = min(vb_rs(p_psia, gg, api, tf) / SCF_STB, gor)
        bo = vb_bo(p_psia, rs * SCF_STB, pb_psia, gg, api, tf)
    else:
        rs = gor
        bo = vb_bo(p_psia, gor_scf, pb_psia, gg, api, tf)
    ppc, tpc = standing_pc(gg)
    z = dak_z(p_psia, tr, ppc, tpc)
    bg = (P_STD / p_pa) * (T / T_STD) * z
    rho_oil = (350.0 * gamma_o + 0.0764 * gg * rs * SCF_STB) \
        / (SCF_STB * bo) * LBFT3_TO_SI
    return rs, bo, bg, z, rho_oil


# ----------------------------------------------------- three-phase rating
def segment_area(radius, height_fraction):
    depth = height_fraction * 2.0 * radius
    c = max(-1.0, min(1.0, (radius - depth) / radius))
    chord = math.sqrt(max(0.0, 2.0 * radius * depth - depth * depth))
    return radius * radius * math.acos(c) - (radius - depth) * chord


tp_arms = arms_of("threePhaseSeparators")
check("all threePhaseSep arms printed", len(tpsep) == len(tp_arms),
      f"got {len(tpsep)} want {len(tp_arms)}")
for name, arm in tp_arms.items():
    fl = block_body(arm, "blackoil")
    gg = scalar(fl, "gasGravity", 0.65)
    rho_o_std = scalar(fl, "oilDensity", 850.0)
    gor = scalar(fl, "gor", 0.0)
    wc = scalar(fl, "waterCut", 0.0)
    rho_w = scalar(fl, "waterDensity", 1000.0)
    feed = scalar(arm, "feedRate")
    p = scalar(arm, "pressure")
    T = scalar(arm, "temperature")
    D = scalar(arm, "diameter")
    L = scalar(arm, "length")
    elf = scalar(arm, "effectiveLengthFraction", 1.0)
    level = scalar(arm, "liquidLevelFraction")
    weir = scalar(arm, "weirHeightFraction")
    K = scalar(arm, "kFactor")
    to = scalar(arm, "oilRetentionTime")
    tw = scalar(arm, "waterRetentionTime")
    if name not in tpsep:
        check(f"threePhaseSep {name} printed", False)
        continue
    g = tpsep[name]
    rs, bo, bg, z, rho_oil = black_oil(gg, rho_o_std, gor, T, p)
    rho_gas_std = P_STD * gg * M_AIR / (R_GAS * T_STD)
    rho_gas = p * gg * M_AIR / (z * R_GAS * T)
    wor = wc / (1.0 - wc)
    qo = feed * bo
    qw = feed * wor
    qg = feed * (gor - rs) * bg
    rho_l = (rho_oil * qo + rho_w * qw) / (qo + qw)
    R = 0.5 * D
    total = math.pi * R * R
    a_water = segment_area(R, weir)
    a_liq = segment_area(R, level)
    a_oil = a_liq - a_water
    a_gas = total - a_liq
    leff = L * elf
    v_oil = a_oil * leff
    v_water = a_water * leff
    mf = feed * (rho_o_std + gor * rho_gas_std + wor * rho_w)
    mg = feed * (gor - rs) * rho_gas_std
    ml = feed * (rho_o_std + rs * rho_gas_std + wor * rho_w)
    closure = ml + mg - mf
    vmax = K * math.sqrt((rho_l - rho_gas) / rho_gas)
    vgas = qg / a_gas
    qgcap = a_gas * vmax
    ug = qg / qgcap
    uo = qo * to / v_oil
    uw = qw * tw / v_water
    to_res = v_oil / qo
    tw_res = v_water / qw
    gov, umax = "gas", ug
    if uo > umax:
        gov, umax = "oil", uo
    if uw > umax:
        gov, umax = "water", uw
    ok = umax <= 1.0

    check(f"threePhaseSep {name} status",
          g["status"] == ("OK" if ok else "OVER"),
          f"got {g['status']} want {'OK' if ok else 'OVER'}")
    check(f"threePhaseSep {name} governing", g["governing"] == gov,
          f"got {g['governing']} want {gov}")
    for key, want in (("p", p), ("T", T), ("rs", rs), ("bo", bo),
                      ("bg", bg), ("z", z), ("rhoG", rho_gas),
                      ("rhoL", rho_l), ("qo", qo), ("qw", qw), ("qg", qg),
                      ("Agas", a_gas), ("Aoil", a_oil),
                      ("Awater", a_water), ("vGas", vgas),
                      ("vMax", vmax), ("ug", ug), ("uo", uo), ("uw", uw),
                      ("umax", umax), ("toRes", to_res),
                      ("twRes", tw_res), ("leff", leff),
                      ("qgcap", qgcap), ("Voil", v_oil),
                      ("Vwater", v_water), ("mf", mf), ("ml", ml),
                      ("mg", mg)):
        cnum(f"threePhaseSep {name} {key}", g.get(key), want)
    cnum(f"threePhaseSep {name} closure", g.get("closure"), closure,
         rtol=1e-9, atol=1e-9)
    check(f"threePhaseSep {name} mass closure zero",
          abs(closure) <= 1e-9 * max(1.0, abs(mf)))
    check(f"threePhaseSep {name} area sum",
          near(a_gas + a_oil + a_water, total, 1e-12))
    check(f"threePhaseSep {name} water rate = feed * wor",
          near(qw, feed * wor, 1e-12))
    check(f"threePhaseSep {name} gas capacity / vapor limit",
          near(qgcap, a_gas * vmax, 1e-12)
          and near(vgas, qg / a_gas, 1e-12))

if "TP1" in tpsep and "TP2" in tpsep and "TP3" in tpsep:
    check("TP1 rated OK governed by oil",
          tpsep["TP1"]["status"] == "OK"
          and tpsep["TP1"]["governing"] == "oil")
    check("TP2 small vessel OVER governed by water",
          tpsep["TP2"]["status"] == "OVER"
          and tpsep["TP2"]["governing"] == "water")
    check("TP3 low K governed by gas",
          tpsep["TP3"]["governing"] == "gas")
    check("TP3 lower K raises gas utilization",
          tpsep["TP3"]["ug"] > tpsep["TP1"]["ug"])
    cnum("TP1/TP2/TP3 share the same flash GOR",
         tpsep["TP3"]["rs"], tpsep["TP1"]["rs"])
    check("TP2 smaller diameter raises every utilization",
          tpsep["TP2"]["uo"] > tpsep["TP1"]["uo"]
          and tpsep["TP2"]["uw"] > tpsep["TP1"]["uw"])

# ------------------------------------------------------------- rejections
base = text
rejections = [
    ("non-whole stage count",
     re.sub(r"\bstages 3;", "stages 2.5;", base, count=1),
     "stage count must be a whole number"),
    ("zero stage count",
     re.sub(r"\bstages 1;", "stages 0;", base, count=1),
     "stage count must be a whole number"),
    ("overall ratio <= 1",
     re.sub(r"\bpressureRatio 8\.0;", "pressureRatio 0.8;", base, count=1),
     "overall pressure ratio must exceed 1"),
    ("zero polytropic efficiency",
     re.sub(r"\bpolytropicEfficiency 0\.78;",
            "polytropicEfficiency 0.0;", base, count=1),
     "polytropic efficiency must lie in (0,1]"),
    ("staged train without cooler temperature",
     re.sub(r"\bcoolerTemperature 310;\s*", "", base, count=1),
     "positive coolerTemperature"),
    ("cooler effectiveness out of range",
     re.sub(r"\bcoolerEffectiveness 0\.85;",
            "coolerEffectiveness 1.2;", base, count=1),
     "cooler effectiveness must lie in [0,1]"),
    ("zero rated rate",
     re.sub(r"\bratedRate 3\.0;", "ratedRate 0;", base, count=1),
     "ratedRate must be positive"),
    ("shutoff below rated ratio",
     re.sub(r"\bshutoffRatio 4\.2;", "shutoffRatio 2.5;", base, count=1),
     "shutoffRatio must be at least pressureRatio"),
    ("zero surge fraction",
     re.sub(r"\bsurgeFraction 0\.35;", "surgeFraction 0;", base, count=1),
     "surgeFraction must lie in (0,1]"),
    ("negative process rate",
     re.sub(r"\bprocessRate 2\.0;", "processRate -0.1;", base, count=1),
     "processRate must be non-negative"),
    ("expander discharge above suction",
     re.sub(r"\bdischargePressure 2\.0e6;",
            "dischargePressure 7.0e6;", base, count=1),
     "strictly below the suction pressure"),
    ("zero expander efficiency",
     re.sub(r"\bdischargePressure 2\.0e6;", "dischargePressure 2.0e6;", base)
     .replace("isentropicEfficiency 0.85;", "isentropicEfficiency 0;", 1),
     "isentropic efficiency must lie in (0,1]"),
    ("heater outlet below inlet",
     re.sub(r"\btemperatureOut 360;", "temperatureOut 290;", base, count=1),
     "outlet temperature must sit above"),
    ("zero heater efficiency",
     re.sub(r"\befficiency 0\.85;", "efficiency 0;", base, count=1),
     "thermal efficiency must lie in (0,1]"),
    ("cooler hotter than inlet",
     re.sub(r"\bcoolantTemperature 300;",
            "coolantTemperature 380;", base, count=1),
     "a cooler cannot heat"),
    ("negative cooler UA",
     re.sub(r"\bua 5000;", "ua -1;", base, count=1),
     "ua must be finite and non-negative"),
    ("three-phase zero water cut",
     re.sub(r"\bwaterCut 0\.25;", "waterCut 0;", base, count=1),
     "waterCut must lie in (0,1)"),
    ("weir at the liquid level",
     re.sub(r"\bweirHeightFraction 0\.25;",
            "weirHeightFraction 0.5;", base, count=1),
     "weirHeightFraction must lie in"),
    ("liquid level fills the vessel",
     re.sub(r"\bliquidLevelFraction 0\.5;",
            "liquidLevelFraction 1.0;", base, count=1),
     "liquidLevelFraction must lie in (0,1)"),
    ("zero vessel diameter",
     re.sub(r"\bdiameter 2\.2;", "diameter 0;", base, count=1),
     "diameter must be positive"),
    ("zero separator K factor",
     re.sub(r"\bkFactor 0\.07;", "kFactor 0;", base, count=1),
     "kFactor must be positive"),
]

import tempfile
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
    raise SystemExit(f"surfaceFacilities FAILED ({len(fails)}): {fails[:12]}")
print(f"surfaceFacilities OK: {NCHECK[0]} checks passed")
