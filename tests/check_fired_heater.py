#!/usr/bin/env python3
"""5.512 (FIREDHEAT): independent verification of the fired-heater combustion
stoichiometry, enthalpy bookkeeping and tube-side wall temperature.

Every printed `firedHeater` line is re-derived from the case declarations
alone:

  * combustion stoichiometry per kg fuel with atomic masses C=12, H=1,
    S=32, O=16, N=28:
      O2_stoich = C/12 + H/4 + S/32 - O/32      [kmol O2/kg],
    with the kerosene-grade air split 0.232 O2 / 0.768 N2 by mass:
      air_stoich = O2_stoich * 32 / 0.232,
      air_actual = (1 + e) * air_stoich,
      CO2 = C/12, H2O = H/2, SO2 = S/32, O2 = e * O2_stoich,
      N2 = air_actual * 0.768 / 28 + N/28,
    wet/dry flue gas totals and dry mole fractions (sum = 1);
  * sensible enthalpies from the NIST WebBook Shomate polynomials
    (Chase 1998, kJ/mol, t = T/1000):
      Cp = A + B t + C t^2 + D t^3 + E/t^2,
      H(T) - H(298.15) = A t + B t^2/2 + C t^3/3 + D t^4/4 - E/t + F - H
                         -(same at 298.15),
    pinned here against published Cp(300 K) and JANAF enthalpy increments
    (H2O 26.001 / 72.791 kJ/mol at 1000 / 2000 K, N2 21.463 at 1000 K,
    O2 22.703 at 1000 K, CO2 33.397 at 1000 K);
    air credit = q_air/LHV, stack loss = q_stack/LHV,
    efficiency = 1 + air credit - stack loss - radiation,
    absorbed duty = fuelRate * LHV * efficiency;
  * adiabatic flame temperature as the root of
      sum_i n_i H_i(T) = LHV + q_air,
    solved independently here by Newton iteration on the analytic Cp
    (the kernel bisects), residual verified to 1e-11 of the target;
  * tube side: N_t parallel tubes,
      Ao = N_t pi do L, At = N_t pi di^2/4, G = m/At, u = G/rho,
      Re = G di/mu, Pr = cp mu/k, flux = Q_abs/Ao,
    Darcy friction satisfies the Colebrook equation directly (residual
    checked, plus independent fixed-point value), Gnielinski Nu from the
    printed friction factor (Nu = 3.66 on the laminar branch),
      h_i = Nu k/di,
      film drop = flux do/(di h_i),
      wall drop = flux do ln(do/di)/(2 kw),
      T_wi = T_bulk + film drop, T_wo = T_wi + wall drop;
  * arm contrasts: NGDefaults strips airTemperature/radiationLoss/
    tubeRoughness, so air credit is exactly zero, T_ad and flux drop and
    the default 298.15 K air inlet / 0.02 radiation / smooth tube are
    echoed; NG and FO bracket the physical ranges (eff in (0,1),
    T_ad > T_stack > T_air, T_wo > T_wi > T_bulk, FO has sulfur species
    and a richer dry CO2);
  * stripping the firedHeaters block leaves every other output line
    byte-identical (gated twin);
  * twenty-nine loud refusals (every reachable kernel guard plus the
    unknown-entry and missing-key app guards; the stack-below-T_ad guard is
    an invariant implied by the positive-duty check and is left as a
    defensive kernel assertion).

usage: check_fired_heater.py <pointExe> <case.dict>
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


def near(got, want, rtol=1e-9, atol=1e-12):
    return abs(got - want) <= rtol * abs(want) + atol


def cnum(name, got, want, rtol=1e-9, atol=1e-12):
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


def block_span(src, key):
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
                return (m.start(), j + 1)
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


def strip_comments(src):
    return re.sub(r"//[^\n]*|#[^\n]*", "", src)


text = strip_comments(open(CASE).read())
body = block_body(text, "firedHeaters")
if body is None:
    raise SystemExit("case has no firedHeaters{} block")
arm_bodies = {n: block_body(body, n) for n in top_names(body)}

# ---------------------------------------------------------------- Shomate
# (tMin, tMax, A, B, C, D, E, F, G, H) from NIST WebBook, Chase 1998.
SHOMATE = {
    "CO2": [
        (298.0, 1200.0, 24.99735, 55.18696, -33.69137, 7.948387, -0.136638,
         -403.6075, 228.2431, -393.5224),
        (1200.0, 6000.0, 58.16639, 2.720074, -0.492289, 0.038844, -6.447293,
         -425.9186, 263.6125, -393.5224),
    ],
    "H2O": [
        (298.0, 1700.0, 30.09200, 6.832514, 6.793435, -2.534480, 0.082139,
         -250.8810, 223.3967, -241.8264),
        (1700.0, 6000.0, 41.96426, 8.622053, -1.499780, 0.098119, -11.15764,
         -272.1797, 219.7809, -241.8264),
    ],
    "O2": [
        (298.0, 700.0, 31.32234, -20.23531, 57.86644, -36.50624, -0.007374,
         -8.903471, 246.7945, 0.0),
        (700.0, 2000.0, 30.03235, 8.772972, -3.988133, 0.788313, -0.741599,
         -11.32468, 236.1663, 0.0),
        (2000.0, 6000.0, 20.91111, 10.72071, -2.020498, 0.146449, 9.245722,
         5.337651, 237.6185, 0.0),
    ],
    "N2": [
        (298.0, 500.0, 28.98641, 1.853978, -9.647459, 16.63537, 0.000117,
         -8.671914, 226.4168, 0.0),
        (500.0, 2000.0, 19.50583, 19.88705, -8.598535, 1.369784, 0.527601,
         -4.935202, 212.3900, 0.0),
        (2000.0, 6000.0, 35.51872, 1.128728, -0.196103, 0.014662, -4.553760,
         -18.97091, 224.9810, 0.0),
    ],
    "SO2": [
        (298.0, 1200.0, 21.43049, 74.35094, -57.75217, 16.35534, 0.086731,
         -305.7688, 254.8872, -296.8422),
        (1200.0, 6000.0, 57.48188, 1.009328, -0.076290, 0.005174, -4.045401,
         -324.4140, 302.7798, -296.8422),
    ],
}


def shomate_row(sp, T):
    rows = SHOMATE[sp]
    i = 0
    while i + 1 < len(rows) and T > rows[i][1]:
        i += 1
    return rows[i]


def s_cp(sp, T):
    r = shomate_row(sp, T)
    t = T / 1000.0
    return r[2] + r[3] * t + r[4] * t * t + r[5] * t ** 3 + r[6] / (t * t)


def s_raw_h(sp, T):
    r = shomate_row(sp, T)
    t = T / 1000.0
    t2 = t * t
    return (r[2] * t + r[3] * t2 / 2.0 + r[4] * t2 * t / 3.0
            + r[5] * t2 * t2 / 4.0 - r[6] / t + r[7] - r[9])


def s_sensible_h(sp, T):
    return s_raw_h(sp, T) - s_raw_h(sp, 298.15)


# published anchors for the embedded Shomate tables (NIST WebBook / JANAF)
cp_anchors = [("CO2", 300.0, 37.22), ("H2O", 300.0, 33.60),
              ("N2", 300.0, 29.12), ("O2", 300.0, 29.38),
              ("SO2", 300.0, 39.94)]
for sp, T, cp_ref in cp_anchors:
    cnum(f"Shomate Cp({sp},{T}) vs NIST", s_cp(sp, T), cp_ref, 3e-3)
h_anchors = [("H2O", 1000.0, 26.001), ("H2O", 2000.0, 72.791),
             ("CO2", 1000.0, 33.397), ("N2", 1000.0, 21.463),
             ("O2", 1000.0, 22.703)]
for sp, T, h_ref in h_anchors:
    cnum(f"Shomate dH({sp},{T})-298 vs JANAF", s_sensible_h(sp, T), h_ref,
         2e-3)

# ---------------------------------------------------------------- run exe
proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
if proc.returncode != 0:
    raise SystemExit(f"point exe failed rc={proc.returncode}\n"
                     f"{proc.stdout}\n{proc.stderr}")

got = {}
for line in proc.stdout.splitlines():
    tok = line.replace("[chflow]", "").split()
    if not tok:
        continue
    if tok[0] == "firedHeater":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        got[name] = d

check("all firedHeater arms printed", len(got) == len(arm_bodies),
      f"got {len(got)} want {len(arm_bodies)}")


# ------------------------------------------------------- independent model
def parse_arm(arm):
    return dict(
        carbon=scalar(arm, "carbon"),
        hydrogen=scalar(arm, "hydrogen"),
        sulfur=scalar(arm, "sulfur"),
        oxygen=scalar(arm, "oxygen"),
        nitrogen=scalar(arm, "nitrogen"),
        lhv=scalar(arm, "lhv"),
        excessAir=scalar(arm, "excessAir"),
        fuelRate=scalar(arm, "fuelRate"),
        airT=scalar(arm, "airTemperature", 298.15),
        stackT=scalar(arm, "stackTemperature"),
        rad=scalar(arm, "radiationLoss", 0.02),
        do=scalar(arm, "tubeOuterDiameter"),
        di=scalar(arm, "tubeInnerDiameter"),
        L=scalar(arm, "tubeLength"),
        Nt=scalar(arm, "tubeCount"),
        kw=scalar(arm, "wallConductivity"),
        rough=scalar(arm, "tubeRoughness", 0.0),
        m=scalar(arm, "processMassRate"),
        rho=scalar(arm, "processDensity"),
        cp=scalar(arm, "processCp"),
        mu=scalar(arm, "processViscosity"),
        k=scalar(arm, "processConductivity"),
        Tbulk=scalar(arm, "processBulkTemperature"),
    )


def mix_h(species, T):
    """Sensible enthalpy of a per-kg-fuel species vector, kJ/kg fuel.
    species: dict name -> kmol/kg."""
    tot = 0.0
    for sp, n in species.items():
        tot += n * 1000.0 * s_sensible_h(sp, T)
    return tot


def mix_cp(species, T):
    """Cp of the mixture, kJ/kg fuel/K."""
    tot = 0.0
    for sp, n in species.items():
        tot += n * 1000.0 * s_cp(sp, T) / 1000.0
    return tot


def colebrook_fixed(re_, ed):
    if re_ < 2040.0:
        return 64.0 / max(re_, 1e-12)
    ed = max(ed, 0.0)
    y = max(1.14 - 2.0 * math.log10(ed + 21.25 / re_ ** 0.9), 1.0)
    for _ in range(100):
        yn = -2.0 * math.log10(ed / 3.7 + 2.51 * y / re_)
        err = abs(yn - y) / yn
        y = yn
        if err < 1e-14:
            break
    return 1.0 / (y * y)


def model(c):
    m = {}
    nC = c["carbon"] / 12.0
    nH = c["hydrogen"] / 1.0
    nS = c["sulfur"] / 32.0
    nO = c["oxygen"] / 16.0
    nN = c["nitrogen"] / 28.0
    o2s = nC + nH / 4.0 + nS - nO / 2.0
    e = c["excessAir"]
    o2a = o2s * (1.0 + e)
    air = o2a * 32.0 / 0.232
    nN2air = air * 0.768 / 28.0
    m["stoichAir"] = o2s * 32.0 / 0.232
    m["actualAir"] = air
    m["o2Stoich"] = o2s
    m["o2Excess"] = e * o2s
    m["nCO2"] = nC
    m["nH2O"] = nH / 2.0
    m["nSO2"] = nS
    m["nO2"] = e * o2s
    m["nN2"] = nN2air + nN
    m["wet"] = (m["nCO2"] + m["nH2O"] + m["nSO2"] + m["nO2"]
                + m["nN2"])
    m["dry"] = m["wet"] - m["nH2O"]
    m["yCO2"] = m["nCO2"] / m["dry"]
    m["yO2"] = m["nO2"] / m["dry"]
    m["ySO2"] = m["nSO2"] / m["dry"]
    airsp = {"O2": o2a, "N2": nN2air}
    prodsp = {"CO2": m["nCO2"], "H2O": m["nH2O"], "O2": m["nO2"],
              "N2": m["nN2"], "SO2": m["nSO2"]}
    m["airSens"] = mix_h(airsp, c["airT"])
    m["stackSens"] = mix_h(prodsp, c["stackT"])
    m["airCredit"] = m["airSens"] / c["lhv"]
    m["stackLoss"] = m["stackSens"] / c["lhv"]
    m["eff"] = 1.0 + m["airCredit"] - m["stackLoss"] - c["rad"]
    m["qin"] = c["fuelRate"] * c["lhv"] * 1000.0
    m["qabs"] = m["qin"] * m["eff"]
    # adiabatic flame temperature: Newton on the analytic mixture Cp
    target = c["lhv"] + m["airSens"]
    T = 1800.0
    for _ in range(80):
        f = mix_h(prodsp, T) - target
        df = mix_cp(prodsp, T)
        step = f / df
        Tn = T - step
        if Tn <= 200.0:
            Tn = 0.5 * T
        if abs(Tn - T) < 1e-12 * Tn:
            T = Tn
            break
        T = Tn
    m["tad"] = T
    m["tadResidual"] = abs(mix_h(prodsp, T) - target) / target
    m["target"] = target
    # tube side
    do_, di = c["do"], c["di"]
    Nt = int(c["Nt"])
    m["ao"] = Nt * math.pi * do_ * c["L"]
    m["at"] = Nt * 0.25 * math.pi * di * di
    m["g"] = c["m"] / m["at"]
    m["u"] = m["g"] / c["rho"]
    m["re"] = m["g"] * di / c["mu"]
    m["pr"] = c["cp"] * c["mu"] / c["k"]
    m["fric"] = colebrook_fixed(m["re"], c["rough"] / di)
    if m["re"] <= 2300.0:
        m["nu"] = 3.66
    else:
        f8 = m["fric"] / 8.0
        m["nu"] = (f8 * (m["re"] - 1000.0) * m["pr"]
                   / (1.0 + 12.7 * math.sqrt(f8)
                             * (m["pr"] ** (2.0 / 3.0) - 1.0)))
    m["hIn"] = m["nu"] * c["k"] / di
    m["flux"] = m["qabs"] / m["ao"]
    m["filmDrop"] = m["flux"] * do_ / (di * m["hIn"])
    m["wallDrop"] = (m["flux"] * do_ * math.log(do_ / di)
                     / (2.0 * c["kw"]))
    m["twi"] = c["Tbulk"] + m["filmDrop"]
    m["two"] = m["twi"] + m["wallDrop"]
    return m


models = {}
for name in top_names(body):
    arm = arm_bodies[name]
    c = parse_arm(arm)
    m = model(c)
    models[name] = (c, m)
    g = got.get(name)
    check(f"{name}: main line printed", g is not None)
    if g is None:
        continue

    # ---- combustion stoichiometry ----
    cnum(f"{name}: qin", g["qin"], m["qin"], 1e-10)
    cnum(f"{name}: stoichiometric air", g["stoichAir"], m["stoichAir"], 1e-9)
    cnum(f"{name}: actual air", g["actualAir"], m["actualAir"], 1e-9)
    cnum(f"{name}: actualAir = (1+e) stoichAir", g["actualAir"],
         g["stoichAir"] * (1.0 + c["excessAir"]), 1e-10)
    cnum(f"{name}: stoich O2", g["o2Stoich"], m["o2Stoich"], 1e-9)
    cnum(f"{name}: excess O2", g["o2Excess"], m["o2Excess"], 1e-9)
    cnum(f"{name}: excessO2 = e stoichO2", g["o2Excess"],
         c["excessAir"] * g["o2Stoich"], 1e-10)
    cnum(f"{name}: nCO2", g["nCO2"], m["nCO2"], 1e-9, 1e-14)
    cnum(f"{name}: nH2O", g["nH2O"], m["nH2O"], 1e-9, 1e-14)
    cnum(f"{name}: nSO2", g["nSO2"], m["nSO2"], 1e-9, 1e-14)
    cnum(f"{name}: nO2", g["nO2"], m["nO2"], 1e-9, 1e-14)
    cnum(f"{name}: nN2", g["nN2"], m["nN2"], 1e-9, 1e-14)
    cnum(f"{name}: wet", g["wet"], m["wet"], 1e-9, 1e-14)
    cnum(f"{name}: wet = sum species", g["wet"],
         g["nCO2"] + g["nH2O"] + g["nSO2"] + g["nO2"] + g["nN2"],
         1e-9, 1e-14)
    cnum(f"{name}: dry", g["dry"], m["dry"], 1e-9, 1e-14)
    cnum(f"{name}: dry = wet - H2O", g["dry"], g["wet"] - g["nH2O"],
         1e-9, 1e-14)
    cnum(f"{name}: yCO2", g["yCO2"], m["yCO2"], 1e-9)
    cnum(f"{name}: yO2", g["yO2"], m["yO2"], 1e-9)
    cnum(f"{name}: ySO2", g["ySO2"], m["ySO2"], 1e-9, 1e-14)
    cnum(f"{name}: dry mole fractions sum to 1",
         g["yCO2"] + g["yO2"] + g["ySO2"] + g["nN2"] / g["dry"], 1.0,
         1e-9)

    # ---- enthalpy bookkeeping and efficiency ----
    cnum(f"{name}: air credit", g["airCredit"], m["airCredit"], 1e-9, 1e-14)
    cnum(f"{name}: stack loss", g["stackLoss"], m["stackLoss"], 1e-9)
    cnum(f"{name}: radiation loss echo", g["radLoss"], c["rad"], 1e-15)
    cnum(f"{name}: stackT echo", g["tStack"], c["stackT"], 1e-15)
    cnum(f"{name}: airT echo", g["airT"], c["airT"], 1e-15)
    cnum(f"{name}: efficiency", g["eff"], m["eff"], 1e-9)
    cnum(f"{name}: eff = 1 + airCredit - stackLoss - radLoss", g["eff"],
         1.0 + g["airCredit"] - g["stackLoss"] - g["radLoss"], 1e-12)
    cnum(f"{name}: qabs", g["qabs"], m["qabs"], 1e-9)
    cnum(f"{name}: qabs = qin eff", g["qabs"], g["qin"] * g["eff"], 1e-10)
    check(f"{name}: efficiency in (0,1)", 0.0 < g["eff"] < 1.0,
          f"eff {g['eff']}")
    check(f"{name}: stackLoss positive", g["stackLoss"] > 0.0)
    check(f"{name}: airCredit non-negative", g["airCredit"] >= 0.0)
    if c["airT"] == 298.15:
        cnum(f"{name}: zero air credit at 298.15 K", g["airCredit"], 0.0,
             1e-15, 1e-15)
    else:
        check(f"{name}: positive air credit above 298.15 K",
              g["airCredit"] > 0.0, f"airCredit {g['airCredit']}")

    # ---- adiabatic flame temperature ----
    cnum(f"{name}: T_ad (independent Newton)", g["tad"], m["tad"], 1e-8)
    check(f"{name}: T_ad residual below 1e-11",
          m["tadResidual"] < 1e-11, f"residual {m['tadResidual']}")
    check(f"{name}: T_ad above stack temperature", g["tad"] > g["tStack"])
    check(f"{name}: T_ad above air temperature", g["tad"] > g["airT"])
    check(f"{name}: T_ad inside the 6000 K envelope",
          298.15 < g["tad"] < 6000.0)

    # ---- tube side ----
    cnum(f"{name}: outer area", g["ao"], m["ao"], 1e-10)
    cnum(f"{name}: flow area", g["at"], m["at"], 1e-10)
    cnum(f"{name}: mass flux", g["g"], m["g"], 1e-10)
    cnum(f"{name}: velocity", g["u"], m["u"], 1e-10)
    cnum(f"{name}: Reynolds", g["re"], m["re"], 1e-10)
    cnum(f"{name}: Prandtl", g["pr"], m["pr"], 1e-10)
    cnum(f"{name}: friction factor", g["fric"], m["fric"], 1e-9)
    # direct Colebrook residual on the printed friction factor
    if g["re"] >= 2040.0:
        ed = c["rough"] / c["di"]
        res = (1.0 / math.sqrt(g["fric"])
               + 2.0 * math.log10(ed / 3.7
                                  + 2.51 / (g["re"] * math.sqrt(g["fric"]))))
        check(f"{name}: printed friction solves Colebrook",
              abs(res) < 1e-8, f"residual {res}")
    cnum(f"{name}: Nusselt", g["nu"], m["nu"], 1e-9)
    cnum(f"{name}: inside film coefficient", g["hIn"], m["hIn"], 1e-9)
    cnum(f"{name}: heat flux", g["flux"], m["flux"], 1e-10)
    cnum(f"{name}: flux = qabs / Ao", g["flux"], g["qabs"] / g["ao"], 1e-11)
    cnum(f"{name}: film drop", g["filmDrop"], m["filmDrop"], 1e-9)
    cnum(f"{name}: film drop = flux do/(di hIn)", g["filmDrop"],
         g["flux"] * c["do"] / (c["di"] * g["hIn"]), 1e-10)
    cnum(f"{name}: wall drop", g["wallDrop"], m["wallDrop"], 1e-9)
    cnum(f"{name}: wall drop = flux do ln(do/di)/(2 kw)", g["wallDrop"],
         g["flux"] * c["do"] * math.log(c["do"] / c["di"])
         / (2.0 * c["kw"]), 1e-10)
    cnum(f"{name}: inner wall temperature", g["twi"], m["twi"], 1e-9)
    cnum(f"{name}: outer wall temperature", g["two"], m["two"], 1e-9)
    cnum(f"{name}: T_wi = T_bulk + filmDrop", g["twi"],
         c["Tbulk"] + g["filmDrop"], 1e-10)
    cnum(f"{name}: T_wo = T_wi + wallDrop", g["two"],
         g["twi"] + g["wallDrop"], 1e-10)
    check(f"{name}: T_wo > T_wi > T_bulk",
          g["two"] > g["twi"] > c["Tbulk"])
    check(f"{name}: filmDrop > wallDrop > 0",
          g["filmDrop"] > g["wallDrop"] > 0.0)

# --------------------------------------------------- cross-arm contrasts
check("arms NG / NGDefaults / FO present",
      {"NG", "NGDefaults", "FO"} <= set(models))
if {"NG", "NGDefaults", "FO"} <= set(models):
    ng = got["NG"]
    ngd = got["NGDefaults"]
    fo = got["FO"]
    cnum("NGDefaults default air temperature 298.15 K", ngd["airT"],
         298.15, 1e-15)
    cnum("NGDefaults default radiation loss 0.02", ngd["radLoss"], 0.02,
         1e-15)
    cnum("NGDefaults zero air credit", ngd["airCredit"], 0.0, 1e-15, 1e-15)
    cnum("NGDefaults default smooth tube friction (no roughness)",
         ngd["fric"], colebrook_fixed(ngd["re"], 0.0), 1e-9)
    check("NG air preheat lifts T_ad above default",
          ng["tad"] > ngd["tad"] + 50.0,
          f"{ng['tad']} vs {ngd['tad']}")
    check("NG air preheat lifts efficiency above default",
          ng["eff"] > ngd["eff"],
          f"{ng['eff']} vs {ngd['eff']}")
    check("NG air preheat raises absorbed duty above default",
          ng["qabs"] > ngd["qabs"])
    check("NG air preheat raises inner wall temperature above default",
          ng["twi"] > ngd["twi"])
    check("NG roughness increases friction factor",
          ng["fric"] > ngd["fric"],
          f"{ng['fric']} vs {ngd['fric']}")
    check("FO flue gas carries SO2", fo["nSO2"] > 0.0 and fo["ySO2"] > 0.0)
    check("NG flue gas has no SO2", ng["nSO2"] == 0.0 and ng["ySO2"] == 0.0)
    check("FO dry CO2 richer than NG", fo["yCO2"] > ng["yCO2"],
          f"{fo['yCO2']} vs {ng['yCO2']}")
    check("NG adiabatic flame temperature in 2000-2400 K",
          2000.0 < ng["tad"] < 2400.0, f"{ng['tad']}")
    check("FO adiabatic flame temperature in 2000-2400 K",
          2000.0 < fo["tad"] < 2400.0, f"{fo['tad']}")
    check("NG reference efficiency in 0.80-0.90",
          0.80 < ng["eff"] < 0.90, f"{ng['eff']}")
    check("FO reference efficiency in 0.80-0.90",
          0.80 < fo["eff"] < 0.90, f"{fo['eff']}")

# ------------------------------------------------------- gated twin
span = block_span(text, "firedHeaters")
stripped = text[:span[0]] + text[span[1]:]
with tempfile.TemporaryDirectory() as tmp:
    twin_path = os.path.join(tmp, "twin.dict")
    open(twin_path, "w").write(stripped)
    tw = subprocess.run([POINT_EXE, twin_path], capture_output=True, text=True)
    check("twin runs", tw.returncode == 0)
    orig_other = [ln for ln in proc.stdout.splitlines()
                  if ln.replace("[chflow]", "").split()[:1] != ["firedHeater"]]
    check("gated twin byte-identical",
          orig_other == tw.stdout.splitlines(),
          f"orig {len(orig_other)} lines, twin {len(tw.stdout.splitlines())}")

# ------------------------------------------------------- refusals
base = """firedHeaters
{
    A
    {
        carbon 0.705; hydrogen 0.235; sulfur 0; oxygen 0; nitrogen 0.06;
        lhv 47000; excessAir 0.15; fuelRate 0.8;
        airTemperature 400; stackTemperature 650; radiationLoss 0.02;
        tubeOuterDiameter 0.1143; tubeInnerDiameter 0.1016;
        tubeLength 12.0; tubeCount 240; wallConductivity 40;
        tubeRoughness 4.5e-5;
        processMassRate 120; processDensity 750; processCp 2400;
        processViscosity 8.0e-4; processConductivity 0.12;
        processBulkTemperature 600;
    }
}
"""
rejections = [
    ("negative carbon", base.replace("carbon 0.705;", "carbon -0.705;", 1),
     "firedHeater: fuel carbon mass fraction must be non-negative and finite"),
    ("fractions do not sum to 1",
     base.replace("nitrogen 0.06;", "nitrogen 0.07;", 1),
     "firedHeater: fuel ultimate analysis fractions (carbon, hydrogen, "
     "sulfur, oxygen, nitrogen) must sum to 1"),
    ("zero lhv", base.replace("lhv 47000;", "lhv 0.0;", 1),
     "firedHeater: lhv must be positive"),
    ("negative excessAir", base.replace("excessAir 0.15;",
                                        "excessAir -0.15;", 1),
     "firedHeater: excessAir must be non-negative"),
    ("zero fuelRate", base.replace("fuelRate 0.8;", "fuelRate 0.0;", 1),
     "firedHeater: fuelRate must be positive"),
    ("air below 298.15 K", base.replace("airTemperature 400;",
                                        "airTemperature 250;", 1),
     "firedHeater: airTemperature must be at least 298.15 K"),
    ("stack at 298.15 K", base.replace("stackTemperature 650;",
                                       "stackTemperature 298.15;", 1),
     "firedHeater: stackTemperature must be above 298.15 K"),
    ("stack below air", base.replace("stackTemperature 650;",
                                     "stackTemperature 390;", 1),
     "firedHeater: stackTemperature must exceed airTemperature"),
    ("radiation loss unity", base.replace("radiationLoss 0.02;",
                                          "radiationLoss 1.0;", 1),
     "firedHeater: radiationLoss must lie in [0, 1)"),
    ("negative radiation loss", base.replace("radiationLoss 0.02;",
                                             "radiationLoss -0.02;", 1),
     "firedHeater: radiationLoss must lie in [0, 1)"),
    ("zero tubeOuterDiameter", base.replace("tubeOuterDiameter 0.1143;",
                                            "tubeOuterDiameter 0.0;", 1),
     "firedHeater: tubeOuterDiameter must be positive"),
    ("zero tubeInnerDiameter", base.replace("tubeInnerDiameter 0.1016;",
                                            "tubeInnerDiameter 0.0;", 1),
     "firedHeater: tubeInnerDiameter must be positive"),
    ("inner diameter not below outer",
     base.replace("tubeInnerDiameter 0.1016;", "tubeInnerDiameter 0.12;", 1),
     "firedHeater: tubeInnerDiameter must sit strictly below "
     "tubeOuterDiameter"),
    ("zero tubeLength", base.replace("tubeLength 12.0;", "tubeLength 0.0;",
                                     1),
     "firedHeater: tubeLength must be positive"),
    ("fractional tubeCount", base.replace("tubeCount 240;",
                                          "tubeCount 240.5;", 1),
     "firedHeater: tubeCount must be a whole number >= 1"),
    ("zero tubeCount", base.replace("tubeCount 240;", "tubeCount 0;", 1),
     "firedHeater: tubeCount must be a whole number >= 1"),
    ("zero wallConductivity", base.replace("wallConductivity 40;",
                                           "wallConductivity 0.0;", 1),
     "firedHeater: wallConductivity must be positive"),
    ("negative tubeRoughness", base.replace("tubeRoughness 4.5e-5;",
                                            "tubeRoughness -1e-5;", 1),
     "firedHeater: tubeRoughness must be non-negative"),
    ("zero processMassRate", base.replace("processMassRate 120;",
                                          "processMassRate 0.0;", 1),
     "firedHeater: processMassRate must be positive"),
    ("zero processDensity", base.replace("processDensity 750;",
                                         "processDensity 0.0;", 1),
     "firedHeater: processDensity must be positive"),
    ("zero processCp", base.replace("processCp 2400;",
                                    "processCp 0.0;", 1),
     "firedHeater: processCp must be positive"),
    ("zero processViscosity", base.replace("processViscosity 8.0e-4;",
                                           "processViscosity 0.0;", 1),
     "firedHeater: processViscosity must be positive"),
    ("zero processConductivity", base.replace("processConductivity 0.12;",
                                              "processConductivity 0.0;", 1),
     "firedHeater: processConductivity must be positive"),
    ("zero processBulkTemperature",
     base.replace("processBulkTemperature 600;",
                  "processBulkTemperature 0.0;", 1),
     "firedHeater: processBulkTemperature must be positive"),
    ("incombustible fuel",
     base.replace("carbon 0.705; hydrogen 0.235; sulfur 0; oxygen 0;",
                  "carbon 0; hydrogen 0; sulfur 0; oxygen 1.0;", 1)
         .replace("nitrogen 0.06;", "nitrogen 0;", 1),
     "firedHeater: fuel ultimate analysis has no combustible matter "
     "(stoichiometric oxygen demand is non-positive)"),
    ("losses exceed heat release",
     base.replace("stackTemperature 650;", "stackTemperature 6000;", 1),
     "firedHeater: absorbed duty must be positive (stack and radiation "
     "losses exceed the fuel heat release)"),
    ("adiabatic flame beyond 6000 K envelope",
     base.replace("lhv 47000;", "lhv 1000000;", 1),
     "firedHeater: adiabatic flame temperature exceeds the 6000 K "
     "Shomate envelope"),
    ("unknown arm entry",
     base.replace("lhv 47000;", "lhv 47000; foobar 1.0;", 1),
     "pointElements: firedHeater 'A' has an unknown entry 'foobar'"),
    ("missing required key",
     base.replace("        lhv 47000; excessAir 0.15; fuelRate 0.8;\n",
                  "        excessAir 0.15; fuelRate 0.8;\n", 1),
     "dictionary: missing required key 'lhv'"),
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
    raise SystemExit(f"firedHeater FAILED ({len(fails)}): {fails[:12]}")
print(f"firedHeater OK: {NCHECK[0]} checks passed")
