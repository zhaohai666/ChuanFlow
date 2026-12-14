#!/usr/bin/env python3
"""5.465 (SC): the slug-catcher volume design.

A post-solve design layer on the converged steady network: the block reads the
pipe's own solved in-situ rates and densities and the march's pooled dip
inventory (slugReadoutOf, 5.158), then prices three criteria together:

  (a) residence / degassing  V_ret = Q_L . t_res
  (b) surge inventory        JPT 2014 Eq.(1) recurrence, peak x f_s, with the
                             simplified inventory V_slug - q_drain.t_slug
                             + V_buffer reported beside it
  (c) Souders-Brown gas cap. v_max = K sqrt((rhoL-rhoG)/rhoG), A_G = Q_G/v_max

This checker re-derives the black-oil outlet state and the whole design law in
Python (it does not read the kernel numbers back to prove itself), then
asserts:

  * the base run's qL/qG/rhoL/rhoG, V_ret, recurrence peak, V_surge,
    simplified inventory and its delta, v_max, A_gas, vessel D and the
    governing verdict all match the independent recomputation;
  * three scenarios each put a different criterion in control (surge,
    residence, gas);
  * the recurrence peak and the simplified inventory are reported side by
    side and their difference is reproduced;
  * monotonicity: Q_L up raises V_ret; rhoG up raises the required gas area;
  * byte identity: stripping the slugCatcher{} block leaves every other line
    exact, the undeclared control pipe prints no catcher line, and the
    standing multiphase case carries no slugCatcher token;
  * seventeen declaration / state refusals fire, each on its own message.

Usage: check_slug_catcher.py <steady-exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 3:
    raise SystemExit(__doc__)

STEADY = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
HERE = os.path.dirname(os.path.abspath(__file__))

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def near(got, want, rtol=1e-6):
    return rel(got, want) <= rtol


# ---- black-oil restatement (same model the march prices) -------------------
PSI = 6894.757293168361
SCF = 5.614583333333333
M_AIR = 28.9647e-3
R_GAS = 8.314462618
P_STD, T_STD = 101325.0, 288.15
G = 9.80665
RHO_WATER_STD = 999.014
LBFT3 = 16.0184634


class BlackOil:
    """evaluateBlackOil restated: outlet state bo/bg/fg/rhoL/rhoG/wor."""

    def __init__(self, gg, rho_std, gor, wc, temp, water_density, water_mu):
        self.gg, self.rho_std, self.gor, self.wc = gg, rho_std, gor, wc
        self.T, self.wd, self.wmu = temp, water_density, water_mu
        self.api = 141.5 / (rho_std / RHO_WATER_STD) - 131.5
        self.tf = temp * 1.8 - 459.67
        self.tr = temp * 1.8
        self.gor_scf = gor * SCF
        self.wor = wc / (1.0 - wc) if 0.0 < wc < 0.999 else 0.0
        rho_g_std = P_STD * gg * M_AIR / (R_GAS * T_STD)
        self.mass_per_sm3 = rho_std + gor * rho_g_std + self.wor * water_density

    def pb_psia(self):
        a = 0.00091 * self.tf - 0.0125 * self.api
        return max(18.2 * ((self.gor_scf / self.gg) ** 0.83 * 10 ** a - 1.4), 0.0)

    def rs_scf(self, p_psia):
        c1, c2, c3 = ((0.0362, 1.0937, 25.724) if self.api <= 30
                      else (0.0178, 1.187, 23.931))
        return (c1 * self.gg * max(p_psia, 0.0) ** c2
                * math.exp(c3 * self.api / (self.tf + 459.67)))

    def bo_of(self, p_psia, rs, pb):
        api, gg, tf = self.api, self.gg, self.tf
        c1, c2, c3 = ((4.670e-4, 1.100e-5, 1.337e-9) if api > 30
                      else (4.677e-4, 1.751e-5, -1.811e-8))
        tt = (tf - 60.0) * api / gg
        bob = 1 + c1 * rs + c2 * tt + c3 * rs * tt
        if p_psia <= pb:
            return bob
        co = ((-1433 + 5 * rs + 17.2 * tf - 1180 * gg + 12.61 * api)
              / (1e5 * p_psia))
        return bob * math.exp(co * (pb - p_psia))

    def z_dak(self, p_psia):
        gg, tr = self.gg, self.tr
        if gg < 0.75:
            tpc = 168 + 325 * gg - 12.5 * gg * gg
            ppc = 677 + 15 * gg - 37.5 * gg * gg
        else:
            tpc = 187 + 330 * gg - 71.5 * gg * gg
            ppc = 706 + 51 * gg - 11.1 * gg * gg
        A = [0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475, -0.7361,
             0.1844, 0.1056, 0.6134, 0.7210]
        pr, trr = max(p_psia, 1e-6) / ppc, tr / tpc
        t1 = A[0] + A[1] / trr + A[2] / trr ** 3 + A[3] / trr ** 4 + A[4] / trr ** 5
        t2 = A[5] + A[6] / trr + A[7] / trr ** 2

        def zofrho(rho):
            r2 = rho * rho
            return (1 + t1 * rho + t2 * r2
                    - A[8] * (A[6] / trr + A[7] / trr ** 2) * rho ** 5
                    + A[9] * (1 + A[10] * r2) * r2 / trr ** 3
                    * math.exp(-A[10] * r2))

        def res(z):
            return zofrho(0.27 * pr / (z * trr)) - z

        lo, hi = 0.05, 3.0
        if res(lo) <= 0:
            return lo
        if res(hi) >= 0:
            return hi
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if res(mid) > 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-13 * hi:
                break
        return 0.5 * (lo + hi)

    def state(self, p_pa):
        ppsia = max(p_pa, 1.0) / PSI
        pb = self.pb_psia()
        if p_pa <= pb * PSI:
            rs = min(self.rs_scf(ppsia) / SCF, self.gor)
            b = self.bo_of(ppsia, rs * SCF, pb)
            fg = self.gor - rs
        else:
            rs, fg = self.gor, 0.0
            b = self.bo_of(ppsia, self.gor_scf, pb)
        z = self.z_dak(ppsia)
        bg = (P_STD / p_pa) * (self.T / T_STD) * z
        rhog = p_pa * self.gg * M_AIR / (z * R_GAS * self.T)
        rho_oil = ((350 * (self.rho_std / RHO_WATER_STD)
                    + 0.0764 * self.gg * rs * SCF) / (SCF * b)) * LBFT3
        v_t = b + self.wor
        fo = b / v_t
        rho_l = (rho_oil * b + self.wd * self.wor) / v_t
        return dict(bo=b, bg=bg, fg=fg, rhog=rhog, rhol=rho_l, wor=self.wor)


# ---- dict helpers ---------------------------------------------------------
def block(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        raise SystemExit(f"case has no {key}{{}} block")
    start = m.end() - 1
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit(f"unterminated {key}{{}} block")


def entries(src):
    out = {}
    for m in re.finditer(r"(\w+)\s*\{", src):
        start = m.end() - 1
        depth = 0
        for j in range(start, len(src)):
            if src[j] == "{":
                depth += 1
            elif src[j] == "}":
                depth -= 1
                if depth == 0:
                    out[m.group(1)] = src[start + 1:j]
                    break
    return out


def num(src, key, default=0.0):
    m = re.search(r"\b" + re.escape(key) + r"\s+([0-9.eE+-]+)\s*;", src)
    return float(m.group(1)) if m else default


def strip_comments(src):
    return re.sub(r"//[^\n]*", "", src)


def run_full(body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        proc = subprocess.run([STEADY, path], capture_output=True,
                              text=True, cwd=tmp)
    if proc.returncode != 0:
        raise SystemExit(f"solver failed rc={proc.returncode}\n{proc.stdout}\n"
                         f"{proc.stderr}")
    if "steady solved" not in proc.stdout or "(converged)" not in proc.stdout:
        raise SystemExit("solver did not report convergence")
    nodes, pipes, catcher, lines = {}, {}, [], []
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        lines.append(" ".join(toks))
        if toks[0] == "node":
            nodes[toks[1]] = float(toks[3])
        elif toks[0] == "pipe":
            pipes[toks[1]] = toks
        elif toks[0] == "slugCatcher":
            catcher.append(toks)
    return dict(nodes=nodes, pipes=pipes, catcher=catcher, lines=lines,
                raw=proc.stdout)


def catcher_kv(toks):
    d, i = {}, 2  # toks[0] = slugCatcher, toks[1] = pipe name
    while i + 1 < len(toks):
        d[toks[i]] = toks[i + 1]
        i += 2
    return d


# ---- independent design law ------------------------------------------------
def design(qL, qG, rhoL, rhoG, tres, K, fs, drain, buf, train, slugV,
           tslug, typ, vL, fill, fingerN=0, fL=0.0, fD=0.0):
    r = {}
    r["vRet"] = qL * tres if tres > 0 else 0.0
    peak = 0.0
    inv = 0.0
    prev = 0.0
    for j, (t, v) in enumerate(train):
        dt = 0.0 if j == 0 else t - train[j - 1][0]
        inv = max(0.0, inv + v - prev - drain * dt)
        peak = max(peak, inv)
        prev = v
    r["peak"] = peak
    r["vSurge"] = fs * peak if train else 0.0
    if tslug > 0 and slugV > 0:
        r["simpleOn"] = True
        r["vSimple"] = max(0.0, slugV - drain * tslug + buf)
        r["delta"] = r["vSurge"] - r["vSimple"]
    else:
        r["simpleOn"] = False
        r["vSimple"] = 0.0
        r["delta"] = 0.0
    r["vMax"] = K * math.sqrt((rhoL - rhoG) / rhoG)
    r["aGas"] = qG / r["vMax"]
    r["drainOk"] = drain >= qL
    r["vLiq"] = max(r["vRet"], r["vSurge"])
    if typ == "vessel":
        dLiq = math.sqrt(4.0 * r["vLiq"] / (math.pi * fill * vL))
        dGas = math.sqrt(4.0 * r["aGas"] / math.pi)
        r["D"] = max(dLiq, dGas)
        r["gov"] = ("gas" if dGas >= dLiq else
                    "surge" if r["vSurge"] >= r["vRet"] else "residence")
    else:
        Af = math.pi * fD * fD / 4.0
        nGas = math.ceil(r["aGas"] / Af)
        nLiq = math.ceil(r["vLiq"] / (fill * Af * fL))
        nReq = max(nGas, nLiq)
        r["n"] = fingerN if fingerN > 0 else nReq
        r["cap"] = fill * Af * fL * r["n"]
        r["gov"] = ("gas" if nGas >= nLiq else
                    "surge" if r["vSurge"] >= r["vRet"] else "residence")
    return r


text = strip_comments(open(CASE).read())
fl = block(text, "fluid")
GG = num(fl, "gasGravity", 0.75)
RHO_STD = num(fl, "oilDensity", 850.0)
GOR = num(fl, "gor", 0.0)
WC = num(fl, "waterCut", 0.0)
T_FLUID = num(fl, "temperature", 300.0)
WATER_DENSITY = num(fl, "waterDensity", 1000.0)
WATER_MU = num(fl, "waterViscosity", 1e-3)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T_FLUID, WATER_DENSITY, WATER_MU)

base = run_full(text)
check("the declared case prints a catcher line", bool(base["catcher"]))
bt = catcher_kv(base["catcher"][0])

# ---- re-derive the arriving stream at the downstream node -----------------
p1 = entries(block(text, "pipes"))["P1"]
p1_name = "P1"
out_node = re.search(r"to\s+(\w+)\s*;", p1).group(1)
p_out = base["nodes"][out_node]
q = float(base["pipes"][p1_name][3])
st = FLUID.state(p_out)
wor = st["wor"]
qL = q * (st["bo"] + wor)
qG = q * st["fg"] * st["bg"]
rhoL = st["rhol"]
rhoG = st["rhog"]

cb = block(text, "slugCatcher")
tres = num(cb, "residenceTimeMin") * 60.0
K = num(cb, "separationK")
fs = num(cb, "surgeFactorFs")
drain = num(cb, "drainRate")
buf = num(cb, "bufferVolume")
period = num(cb, "slugPeriodS")
slugV = num(cb, "slugVolume")
tslug = num(cb, "slugDurationS")
typ = re.search(r"\btype\s+(\w+)\s*;", cb).group(1)
vL = num(cb, "vesselLength")
fill = num(cb, "maxFillFraction")

# network dip train (the conservative terrain proxy)
dips = [l for l in base["lines"]
        if l.startswith("slug ") and l.split()[2] == "dip"]
train = []
t = 0.0
for dl in dips:
    parts = dl.split()
    train.append((t, float(parts[7])))
    t += period

exp = design(qL, qG, rhoL, rhoG, tres, K, fs, drain, buf, train, slugV,
             tslug, typ, vL, fill)

check("qL matches the re-derived outlet state", near(float(bt["qL"]), qL),
      f"{bt['qL']} vs {qL:.12g}")
check("qG matches the re-derived outlet state", near(float(bt["qG"]), qG),
      f"{bt['qG']} vs {qG:.12g}")
check("rhoL matches the re-derived outlet state", near(float(bt["rhoL"]), rhoL))
check("rhoG matches the re-derived outlet state", near(float(bt["rhoG"]), rhoG))
check("V_ret matches Q_L . t_res", near(float(bt["vRet"]), exp["vRet"]))
check("recurrence peak matches the JPT 2014 balance",
      near(float(bt["surgePeak"]), exp["peak"]))
check("V_surge matches f_s . peak", near(float(bt["vSurge"]), exp["vSurge"]))
check("simplified inventory is reported", bt["vSimple"] != "na")
check("V_simple matches V_slug - q_drain.t_slug + V_buffer",
      near(float(bt["vSimple"]), exp["vSimple"]))
check("simple-delta matches V_surge - V_simple",
      near(float(bt["simpleDelta"]), exp["delta"]))
check("v_max matches the Souders-Brown law", near(float(bt["vMax"]), exp["vMax"]))
check("A_gas matches Q_G / v_max", near(float(bt["aGas"]), exp["aGas"]))
check("drain check is OK", bt["drain"] == "OK")
check("vLiquid matches max(V_ret, V_surge)",
      near(float(bt["vLiquid"]), exp["vLiq"]))
check("vessel diameter matches the liquid/gas envelope",
      near(float(bt["D"]), exp["D"]))
check("base governing verdict", bt["governing"] == exp["gov"],
      f"{bt['governing']} vs {exp['gov']}")

# ---- three scenarios: each criterion in control ---------------------------
def variant_block(train_txt, tres_min, Kx, typ="vessel", vLx=10.0, fillx=0.75,
                  finger_n=0, fL=0.0, fD=0.0, slug_v=0.02, t_slug=60.0):
    lines = ["slugCatcher {", "    pipe P1;",
             f"    residenceTimeMin {tres_min};",
             f"    separationK {Kx};",
             f"    surgeFactorFs {fs};",
             f"    drainRate {drain};",
             f"    bufferVolume {buf};",
             f"    slugVolume {slug_v};",
             f"    slugDurationS {t_slug};",
             f"    type {typ};"]
    if typ == "vessel":
        lines.append(f"    vesselLength {vLx};")
    else:
        lines.append(f"    fingerLength {fL};")
        lines.append(f"    fingerDiameter {fD};")
        if finger_n > 0:
            lines.append(f"    fingerCount {finger_n};")
    lines.append(f"    maxFillFraction {fillx};")
    if train_txt:
        lines.append("    slugs { " + train_txt + " }")
    lines.append("}")
    return "\n".join(lines)


def replace_block(src, block_name, new_block):
    m = re.search(r"\b" + re.escape(block_name) + r"\s*\{", src)
    start = m.start()
    depth = 0
    j = m.end() - 1
    while j < len(src):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                break
        j += 1
    return src[:start] + new_block + src[j + 1:]


# Residence governs: a long residence time, a tiny declared train.
res_block = variant_block(
    "S1 { time 0; volume 0.02; } S2 { time 60; volume 0.02; }",
    tres_min=10.0, Kx=0.10)
res_src = replace_block(text, "slugCatcher", res_block)
res_run = run_full(res_src)
rt = catcher_kv(res_run["catcher"][0])
res_exp = design(qL, qG, rhoL, rhoG, 600.0, 0.10, fs, drain, buf,
                 [(0, 0.02), (60, 0.02)], 0.02, 60.0, "vessel", 10.0, fill)
check("residence scenario: governing = residence", rt["governing"] == "residence",
      rt["governing"])
check("residence scenario: V_ret beats V_surge",
      near(float(rt["vRet"]), res_exp["vRet"])
      and float(rt["vSurge"]) < float(rt["vRet"]))

# Gas governs: low K, tiny train -> the S-B gas area sets the diameter.
gas_block = variant_block(
    "S1 { time 0; volume 0.02; } S2 { time 60; volume 0.02; }",
    tres_min=1.0, Kx=0.02)
gas_src = replace_block(text, "slugCatcher", gas_block)
gas_run = run_full(gas_src)
gt = catcher_kv(gas_run["catcher"][0])
gas_exp = design(qL, qG, rhoL, rhoG, 60.0, 0.02, fs, drain, buf,
                 [(0, 0.02), (60, 0.02)], 0.02, 60.0, "vessel", 10.0, fill)
check("gas scenario: governing = gas", gt["governing"] == "gas", gt["governing"])
check("gas scenario: A_gas matches", near(float(gt["aGas"]), gas_exp["aGas"]))
check("gas scenario: D_gas sets the diameter",
      near(float(gt["D"]), gas_exp["D"]))

# Surge governs (base already); assert the recurrence peak beats residence.
check("surge scenario: V_surge beats V_ret",
      float(bt["vSurge"]) > float(bt["vRet"]))

# ---- monotonicity (law level, independent of the network) ------------------
m1 = design(qL, qG, rhoL, rhoG, 60.0, K, fs, drain, buf, train, slugV,
            tslug, "vessel", vL, fill)
m2 = design(2.0 * qL, qG, rhoL, rhoG, 60.0, K, fs, drain, buf, train, slugV,
             tslug, "vessel", vL, fill)
check("monotonicity: Q_L up raises V_ret", m2["vRet"] > m1["vRet"])
g1 = design(qL, qG, rhoL, rhoG, 60.0, K, fs, drain, buf, train, slugV,
            tslug, "vessel", vL, fill)
rhoG2 = rhoL - 0.5 * (rhoL - rhoG)
g2 = design(qL, qG, rhoL, rhoG2, 60.0, K, fs, drain, buf, train, slugV,
            tslug, "vessel", vL, fill)
check("monotonicity: rhoG up raises the required gas area", g2["aGas"] > g1["aGas"])

# ---- byte identity ----------------------------------------------------------
stripped = replace_block(text, "slugCatcher", "")
st_run = run_full(stripped)
kept = [l for l in base["lines"] if not l.startswith("slugCatcher ")]
check("stripping the block leaves every other line exact",
      kept == st_run["lines"], f"{len(kept)} vs {len(st_run['lines'])}")
check("the undeclared control pipe prints no catcher line",
      not any(t[1] == "P2" for t in base["catcher"]))
mp = open(os.path.join(HERE, "cases", "steadyNetworkMultiphase",
                       "case.dict")).read()
mp_out = run_full(strip_comments(mp))
check("the standing multiphase case carries no slugCatcher token",
      "slugCatcher" not in mp_out["raw"])

# ---- refusals --------------------------------------------------------------
def refuse(label, body, want):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "r.dict")
        with open(path, "w") as fh:
            fh.write(body)
        proc = subprocess.run([STEADY, path], capture_output=True,
                              text=True, cwd=tmp)
    out = proc.stdout + proc.stderr
    ok = proc.returncode != 0 and want in out
    check(f"refused: {label}", ok,
          out.strip().splitlines()[-1][:130] if out else "no message")


BASE = text
CONST = """
fluid { rho 850; mu 0.001; }
nodes { W {}; Outlet { pressure 4.0e6; } }
pipes { P { from W; to Outlet; length 500; diameter 0.1; roughness 4.6e-5;
    elevation 0; } }
sources { s { node W; rate 0.001; } }
solve { maxIter 100; tol 1e-10; }
"""

def sc_block(body):
    return "slugCatcher { " + body + " }"

# 1 unknown block key
refuse("unknown slugCatcher key",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; bogus 1;")),
       "unknown key")
# 2 missing pipe
refuse("no pipe key",
       replace_block(BASE, "slugCatcher",
                     sc_block("residenceTimeMin 1;")),
       "has no pipe")
# 3 pipe not in the network
refuse("pipe name absent from network",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe ZZZ;")),
       "not in the network")
# 4 constant-property network
refuse("slugCatcher on a constant-property network",
       CONST + "\nslugCatcher { pipe P; }",
       "needs a black-oil network")
# 5 pipe without a slugPrediction readout, no declared train
refuse("pipe with no dip readout and no slugs{}",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P2; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006;")),
       "no slugPrediction readout")
# 6 zero slug period on the network path
refuse("zero slugPeriodS",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; "
                              "slugPeriodS 0;")),
       "slugPeriodS must be positive")
# 7 unknown catcher type
refuse("unknown catcher type",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100; "
                              "type rocket; vesselLength 10; maxFillFraction 0.75;")),
       "unknown catcher type")
# 8 vessel length non-positive
refuse("vesselLength zero",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100; "
                              "type vessel; vesselLength 0; maxFillFraction 0.75;")),
       "vesselLength must be declared positive")
# 9 fill fraction above 1
refuse("maxFillFraction above 1",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100; "
                              "type vessel; vesselLength 10; maxFillFraction 1.5;")),
       "maxFillFraction must lie in (0,1]")
# 10 finger diameter non-positive
refuse("fingerDiameter zero",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100; "
                              "type finger; fingerLength 6; fingerDiameter 0; "
                              "maxFillFraction 0.75;")),
       "fingerDiameter must be declared positive")
# 11 separation K non-positive
refuse("separationK zero",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100;")),
       "separation factor K must be declared positive")
# 12 drain rate non-positive
refuse("drainRate zero",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0; slugPeriodS 100;")),
       "q_drain must be declared positive")
# 13 surge factor non-positive
refuse("surgeFactorFs zero",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 0; drainRate 0.006; slugPeriodS 100;")),
       "f_s must be declared positive")
# 14 negative arrival volume
refuse("negative train arrival volume",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; "
                              "slugs { S1 { time 0; volume -0.2; } }")),
       "arrival volume must be positive")
# 15 declared finger count below requirement
refuse("finger count below the required number",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.02; "
                              "surgeFactorFs 1.25; drainRate 0.006; slugPeriodS 100; "
                              "type finger; fingerLength 6; fingerDiameter 0.1; "
                              "fingerCount 1; maxFillFraction 0.75;")),
       "declared finger count")
# 16 empty slugs block
refuse("empty slugs{} block",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; "
                              "slugs { }")),
       "declares no arrivals")
# 17 unknown arrival key
refuse("unknown arrival key",
       replace_block(BASE, "slugCatcher",
                     sc_block("pipe P1; residenceTimeMin 1; separationK 0.1; "
                              "surgeFactorFs 1.25; drainRate 0.006; "
                              "slugs { S1 { volume 0.1; bogus 2; } }")),
       "unknown key")

if fails:
    raise SystemExit(f"slug catcher design verification FAILED: {fails}")
print("the slug-catcher design prices residence, surge and Souders-Brown gas "
      "capacity together, pins the governing criterion and geometry to the "
      "independent recomputation, keeps the undeclared byte stream exact, and "
      "refuses every inert or impossible declaration shape")
