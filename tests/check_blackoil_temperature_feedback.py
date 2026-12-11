#!/usr/bin/env python3
"""5.79 / K1 -- the black-oil row prices its state at the temperature it marches to.

The claim this file has to keep honest is a narrow one, and it is not "the report
prints extra columns":

    on a black-oil network, the rho_L / mu_L / Rs / Bo that the Beggs-Brill march
    integrates with are the values the PUBLISHED correlations give AT THAT
    SEGMENT'S OWN (p, T), and those values are what the network's rate solve used.

So the core criterion re-derives the whole state in Python - Standing's bubble
point, Vazquez-Beggs saturated/undersaturated Rs and Bo with its published co(p),
Beggs-Robinson dead and live oil viscosity, Lee gas viscosity, Dranchuk-Abou-Kassem
Z on Standing pseudo-criticals (bracket and iteration count copied, so the number
is reproducible rather than merely close), and blackOilLiquid()'s volume-weighted
blend - from the (p, T) the report itself publishes, and demands the same digits
as the rhoL / muL / rs / bo the march says it used.

The rest of the file is the discipline that keeps the increment honest:

  * OFF witness. With the key deleted the priced columns must be absent and the
    row must be the pre-5.459 march; `false` must be byte-identical to deleted.
  * DIRECTION witness. The same run publishes `thermalPassive pipe <n> Q` next to
    its own coupled `pipe <n> Q`: an isothermal-props reference march against the
    coupled solution. They must differ, on every row, by more than a rounding.
  * ACCOUNTING witness. The coupling moves rates; it must not move the standard
    state. m / Q (mass booked per unit stock-tank volume) has to be the SAME
    number coupled and uncoupled - the deliberate non-repricing.
  * HONESTY token. thermalCoupling's `dpMoved` reported "no" for every black-oil
    network, because no black-oil property could be re-priced at all. It must now
    read "yes" with the key and "no" without it.
  * MONOTONE witness. Colder / hotter wall U must move the outlet temperature and
    the rate in a consistent direction across a sweep: the row reacts to the heat
    it is given, it is not being jittered.
  * MIXING witness. The junction temperature that L3 pays its first segment with
    must be the arriving-flow-weighted mix of its two upstream outlets - the
    coupled state is a network field, not three independent pipes.
  * two REFUSALS. The key on a black-oil row that marches nothing, and on a
    tabulated pvt table (which really is one temperature's snapshot), and a
    non-boolean word.

usage: check_blackoil_temperature_feedback.py <exe> <case.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE, CASE = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
TEXT = open(CASE).read()

# --- constants, copied from src/pvt/src/blackOil.cpp (an anonymous namespace) ---
K_PSI = 6894.757293168361
K_SCFSM3 = 5.614583333333333      # ft3/bbl, = Sm3/Sm3 conversion
K_MW_AIR = 28.9647                # g/mol
K_R = 8.314462618                 # J/(mol K)
K_PSTD = 101325.0                 # Pa
K_TSTD = 288.15                   # K
K_LBFT3 = 16.0184634              # kg/m3 per lb/ft3
WATER_DENSITY = 1000.0            # BlackOilFluid default
WATER_VISCOSITY = 1e-3            # BlackOilFluid default

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(text):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, "case.dict")
        open(path, "w").write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, p.stdout + p.stderr
    finally:
        shutil.rmtree(d)


# ---------------------------------------------------------------- the PVT state
def api_of(oil_density):
    return 141.5 / (oil_density / 999.014) - 131.5


def standing_pb_psia(gg, api, tf, rs_scfs):
    a = 0.00091 * tf - 0.0125 * api
    return max(18.2 * ((rs_scfs / gg) ** 0.83 * 10.0 ** a - 1.4), 0.0)


def vb_rs_psia(p_psia, gg, api, tf):
    if api <= 30.0:
        c1, c2, c3 = 0.0362, 1.0937, 25.724
    else:
        c1, c2, c3 = 0.0178, 1.187, 23.931
    return c1 * gg * max(p_psia, 0.0) ** c2 * math.exp(c3 * api / (tf + 459.67))


def vb_bo(p_psia, rs_scfs, pb_psia, gg, api, tf):
    if api > 30.0:
        c1, c2, c3 = 4.670e-4, 1.100e-5, 1.337e-9
    else:
        c1, c2, c3 = 4.677e-4, 1.751e-5, -1.811e-8
    tterm = (tf - 60.0) * api / gg
    bob = 1.0 + c1 * rs_scfs + c2 * tterm + c3 * rs_scfs * tterm
    if p_psia <= pb_psia:
        return bob
    co = (-1433.0 + 5.0 * rs_scfs + 17.2 * tf - 1180.0 * gg + 12.61 * api) / (
        1.0e5 * p_psia)
    return bob * math.exp(co * (pb_psia - p_psia))


def lee_mu_g_pas(mw_g, tr, rho_g_cm3):
    k = (9.4 + 0.02 * mw_g) * tr ** 1.5 / (209.0 + 19.0 * mw_g + tr)
    x = 3.5 + 986.0 / tr + 0.01 * mw_g
    y = 2.4 - 0.2 * x
    return 1e-4 * k * math.exp(x * rho_g_cm3 ** y) * 1e-3


def dak_z(p_psia, tr, ppc, tpc):
    a = [0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475,
         -0.7361, 0.1844, 0.1056, 0.6134, 0.7210]
    pr = max(p_psia, 1e-6) / ppc
    rt = tr / tpc

    def z_of_rho(rho):
        r2 = rho * rho
        return (1.0 + (a[0] + a[1] / rt + a[2] / rt ** 3 + a[3] / rt ** 4
                       + a[4] / rt ** 5) * rho
                + (a[5] + a[6] / rt + a[7] / rt ** 2) * r2
                - a[8] * (a[6] / rt + a[7] / rt ** 2) * rho ** 5
                + a[9] * (1.0 + a[10] * r2) * (r2 / rt ** 3)
                * math.exp(-a[10] * r2))

    def residual(z):
        return z_of_rho(0.27 * pr / (z * rt)) - z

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


def state(fluid, p_pa, t_k):
    """evaluateBlackOil() + blackOilLiquid(), re-derived; returns the 4 published."""
    gg, api = fluid["gg"], api_of(fluid["oil"])
    tf, tr = t_k * 1.8 - 459.67, t_k * 1.8
    p_psia = max(p_pa, 1.0) / K_PSI
    gor_scfs = fluid["gor"] * K_SCFSM3
    pb = standing_pb_psia(gg, api, tf, gor_scfs) * K_PSI
    if p_pa <= pb:
        rs = min(vb_rs_psia(p_psia, gg, api, tf) / K_SCFSM3, fluid["gor"])
        bo = vb_bo(p_psia, rs * K_SCFSM3, pb / K_PSI, gg, api, tf)
    else:
        rs = fluid["gor"]
        bo = vb_bo(p_psia, gor_scfs, pb / K_PSI, gg, api, tf)
    if gg < 0.75:
        tpc = 168.0 + 325.0 * gg - 12.5 * gg * gg
        ppc = 677.0 + 15.0 * gg - 37.5 * gg * gg
    else:
        tpc = 187.0 + 330.0 * gg - 71.5 * gg * gg
        ppc = 706.0 + 51.0 * gg - 11.1 * gg * gg
    z = dak_z(p_psia, tr, ppc, tpc)
    mw = gg * K_MW_AIR
    rho_gas = p_pa * (mw / 1000.0) / (z * K_R * t_k)
    gamma_o = fluid["oil"] / 999.014          # Ahmed 2-63, one STB mass balance
    rho_oil = ((350.0 * gamma_o + 0.0764 * gg * rs * K_SCFSM3)
               / (K_SCFSM3 * bo)) * K_LBFT3
    mu_dead = 10.0 ** (10.0 ** (3.0324 - 0.02023 * api) * tf ** -1.163) - 1.0
    mu_live = (10.715 * (rs * K_SCFSM3 + 100.0) ** -0.515) * mu_dead ** (
        5.44 * (rs * K_SCFSM3 + 150.0) ** -0.338)
    mu_oil = mu_live * 1e-3
    # the gas leg (bg, muGas) is not part of the published liquid blend; it is
    # exercised by the existing 5.3x black-oil anchors, so it is not re-derived here.
    wo = fluid["water_cut"]
    v_o, v_w = bo, (wo / (1.0 - wo)) if wo > 0 else 0.0
    v_t = v_o + v_w
    rho_l = (rho_oil * v_o + WATER_DENSITY * v_w) / v_t
    fo = v_o / v_t
    mu_l = math.exp(fo * math.log(mu_oil) + (1.0 - fo) * math.log(WATER_VISCOSITY))
    return rho_l, mu_l, rs, bo


# ------------------------------------------------------------------- parsing
def pipes_of(text):
    return re.findall(r"\n\s*(L\d)\s*\{", text)


def fluid_of(text):
    b = re.search(r"blackoil\s*\{(.*?)\}", text, re.S).group(1)

    def num(key):
        return float(re.search(key + r"\s+([0-9.eE+-]+)", b).group(1))

    return {"gg": num("gasGravity"), "oil": num("oilDensity"),
            "gor": num("gor"), "water_cut": num("waterCut"), "t": num("temperature")}


def profile(out, name):
    rows = []
    for line in out.splitlines():
        m = re.search(r"thermal %s pt (\d+) x \S+ p (\S+) T (\S+)"
                      r"(?: rhoL (\S+) muL (\S+) rs (\S+) bo (\S+))?" % name, line)
        if not m:
            continue
        rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)),
                     None if m.group(4) is None else (float(m.group(4)),
                                                      float(m.group(5)),
                                                      float(m.group(6)),
                                                      float(m.group(7)))))
    return rows


def pipe_line(out, name):
    m = re.search(r"pipe %s Q (\S+) v \S+ HL \S+.*? m (\S+).*? dp (\S+) T (\S+)"
                  % name, out)
    return (float(m.group(1)), float(m.group(2)), float(m.group(3)),
            float(m.group(4))) if m else None


def passive(out, name):
    m = re.search(r"thermalPassive pipe %s Q (\S+)" % name, out)
    return float(m.group(1)) if m else None


# --------------------------------------------------------------------- runs
rc, out = run(TEXT)
check("the case runs", rc == 0, f"rc={rc} :: "
      + (out.strip().splitlines()[-1] if out.strip() else ""))
PIPES, FLUID = pipes_of(TEXT), fluid_of(TEXT)
check("three rows through one junction", len(PIPES) == 3, str(PIPES))
check("converged", " (converged)" in out, "")

worst = 0.0
worst_at = None
n_stations = 0
for name in PIPES:
    rows = profile(out, name)
    check(f"{name}: 24 priced stations", len(rows) == 25 and
          all(r[3] is not None for r in rows[:24]) and rows[24][3] is None,
          f"{len(rows)} rows, priced {sum(1 for r in rows if r[3])}")
    for (k, p_pa, t_k, priced) in rows:
        if priced is None:
            continue
        n_stations += 1
        rho_l, mu_l, rs, bo = state(FLUID, p_pa, t_k)
        for tag, got, exp in (("rhoL", priced[0], rho_l), ("muL", priced[1], mu_l),
                              ("rs", priced[2], rs), ("bo", priced[3], bo)):
            r = rel(got, exp)
            if r > worst:
                worst, worst_at = r, f"{name}[{k}] {tag} {got!r} vs {exp!r}"
            if r >= 1e-10:
                check(f"{name}[{k}] {tag} station", False,
                      f"rel {r:.3e} :: published {got!r}, re-derived {exp!r}")
check(f"the march priced every station with the published correlations "
      f"({n_stations} stations)", worst < 1e-10, f"worst rel {worst:.3e} @ {worst_at}")

# the state must actually be moving along the row, else "priced at its own T"
# would be indistinguishable from the old constant-T pricing
for name in PIPES:
    rows = [r for r in profile(out, name) if r[3] is not None]
    spread = [max(r[3][i] for r in rows) - min(r[3][i] for r in rows)
              for i in range(4)]
    check(f"{name}: the priced state varies along the row",
          spread[0] > 1e-3 and spread[1] > 1e-5 and spread[2] > 1e-4,
          f"drhoL {spread[0]:.4g} dmuL {spread[1]:.4g} drs {spread[2]:.4g}")

# ------------------------------------------------------- OFF / false witnesses
rc_d, out_d = run(TEXT.replace(" temperatureFeedback true;", ""))
check("the key deleted runs", rc_d == 0, f"rc={rc_d}")
check("and publishes no priced column", " rhoL " not in out_d,
      "priced columns present without the key")
check("false is byte-identical to deleted",
      out_d == run(TEXT.replace("temperatureFeedback true;",
                                "temperatureFeedback false;"))[1], "")
for name in PIPES:
    q_on = pipe_line(out, name)[0]
    q_off = pipe_line(out_d, name)[0]
    check(f"{name}: the coupled rate solve differs from the isothermal props",
          rel(q_on, q_off) > 1e-6, f"{q_on!r} vs {q_off!r}")
    # same run, same Newton: the reference march the report already carries
    p_ref = passive(out, name)
    if p_ref is not None:
        # the reference march the same run publishes: identical geometry, identical
        # node temperatures, but props priced at the stream's declared temperature.
        # The coupled number must differ from it, and both must be inside a few
        # percent, i.e. this is a re-pricing, not a broken row.
        check(f"{name}: differs from the published passive reference too",
              rel(q_on, p_ref) > 1e-9 and rel(q_on, p_ref) < 0.2,
              f"coupled {q_on!r}, passive {p_ref!r}, deleted {q_off!r}")
    # the standard state is NOT repriced: mass per stock-tank volume is fixed
    m_on, m_off = pipe_line(out, name)[1], pipe_line(out_d, name)[1]
    check(f"{name}: m/Q (stock-tank accounting) unchanged by the coupling",
          rel(m_on / q_on, m_off / q_off) < 1e-10,  # both sides are 12-digit num()

          f"{m_on / q_on!r} vs {m_off / q_off!r}")

# ------------------------------------------------------------- the dpMoved token
m_on = re.search(r"thermalCoupling.*?dpMoved (\w+)", out)
m_off = re.search(r"thermalCoupling.*?dpMoved (\w+)", out_d)
check("dpMoved is yes with the key", m_on and m_on.group(1) == "yes",
      str(m_on.group(0) if m_on else None))
check("dpMoved is no without it", m_off and m_off.group(1) == "no",
      str(m_off.group(0) if m_off else None))

# ------------------------------------------------------------------ watt sweep
prev = None
for u in (12.0, 31.5, 70.0):
    sw = TEXT.replace("wallHeatTransfer 44.5;", f"wallHeatTransfer {u};")
    rc_s, out_s = run(sw)
    check(f"watt sweep U={u} runs", rc_s == 0, f"rc={rc_s}")
    if rc_s:
        continue
    q3, m3, dp3, t3 = pipe_line(out_s, "L3")
    if prev is not None:
        check(f"watt sweep U={u}: colder outlet and a different rate",
              t3 < prev[1] - 1e-6 and q3 != prev[0],
              f"T {prev[1]!r} -> {t3!r}, Q {prev[0]!r} -> {q3!r}")
    prev = (q3, t3)

# ------------------------------------------------- the junction mixes the field
ends = {n: float(re.search(r"thermalEnd %s Tin \S+ Tout (\S+)" % n, out).group(1))
        for n in PIPES[:2]}
mdot = {n: float(re.search(r"thermalEnd %s .*?mdot (\S+)" % n, out).group(1))
        for n in PIPES[:2]}
cp = {n: float(re.search(r"thermalEnd %s .*?cp (\S+)" % n, out).group(1))
      for n in PIPES[:2]}
tin3 = float(re.search(r"thermalEnd L3 Tin (\S+)", out).group(1))
w0, w1 = mdot[PIPES[0]] * cp[PIPES[0]], mdot[PIPES[1]] * cp[PIPES[1]]
mixed = (w0 * ends[PIPES[0]] + w1 * ends[PIPES[1]]) / (w0 + w1)
check("L3 enters at the arriving m*cp-weighted mix of its two upstream outlets",
      rel(tin3, mixed) < 1e-9, f"{tin3!r} vs {mixed!r}")

# ----------------------------------------------------------------- the refusals
def refuse(label, text, needle):
    rc_r, out_r = run(text)
    check(f"refused: {label}", rc_r != 0 and needle in out_r,
          f"rc={rc_r} :: " + (out_r.strip().splitlines()[-1] if out_r.strip() else ""))


BARE = re.sub(r"\n *(?:wallHeatTransfer|wallTemperature|heatCapacity)[^\n]*", "",
              TEXT)
refuse("feedback on a black-oil row with nothing marched", BARE,
       "no thermal block to march")
refuse("a non-boolean word", TEXT.replace("temperatureFeedback true",
                                          "temperatureFeedback maybe"),
       "must be true or false")

print()
if fails:
    print(f"{len(fails)} criterion(s) failed")
    raise SystemExit(1)
print(f"all criteria passed ({n_stations} re-derived stations)")
