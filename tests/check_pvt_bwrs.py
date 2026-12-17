#!/usr/bin/env python3
"""5.506 (EoS): independent verification of the BWRS (Starling 1973)
eleven-constant EOS and Starling mixing rules (src/pvt/src/bwrs.cpp).

The Python re-derivation keeps the Starling table in its original imperial
units (psi, ft3/lbmol, degR), applies the documented conversion constants
(v = 0.028316846592/0.45359237, p = 6.894757293, T = 1.8), re-derives the
Starling mixing rules with and without kij, solves p(rho) = p with the same
damped Newton + backtracking recipe in the kernel unit system (p kPa, rho
kmol/m3, T K), and never reads the kernel's own steps.

Judgements:
  * every pure row echoed in SI matches the converted Starling table (1e-10);
  * mixture coefficients match the independent mixing-rule computation
    (1e-10) for the kij = 0 feed;
  * per-component and mixture densities/Z match the independent Newton solve
    (rho 1e-9, Z 1e-10), converged arms have |residual| <= 1e-7 Pa and
    iterations <= 100;
  * the RECORDED non-convergence boundary arms (n-butane at 5.05/10 MPa,
    carbon dioxide at 10 MPa, propane at 10 MPa at 300 K) stay loud:
    converged == 0, residual > 1 kPa, iterations match the independent run;
  * GOLDEN NIST anchors (webbook, 300 K): methane 0.1/5.05/10 MPa ->
    40.1585/2203.49/4685.93 mol/m3 within 0.7 %; nitrogen 5.05/10 MPa ->
    2031.40/3988.27 mol/m3 within 0.8 %;
  * GOLDEN mixed-rule anchor: Wu & Chen (2003) CH4 0.755 / CO2 0.245 at
    370.8 K / 17.48 MPa gives 143.2 kg/m3; BWRS with kij = 0.05 gives
    143.28 kg/m3 (within 0.5 %), while kij = 0 gives 145.19 kg/m3; declaring
    the pair in the reverse order is byte-identical (symmetric mirror);
  * in-case `coefficients` override with the built-in SI row is byte-identical
    to the built-in path; declaring a row for a non-table fluid (water)
    rescues the run and reproduces the methane row numbers/mixture;
  * Z -> 1 at 1e2 Pa and |Z-1| monotone toward the ideal limit; mixture rho
    strictly increasing with p;
  * gated twin: stripping the bwrs block leaves every other line byte-identical;
  * loud rejections: negative temperature, zero pressure, component without a
    table row, 10-value coefficient entry, coefficient name outside the feed,
    unknown bwrs entry, kij self-pair, kij out of (-1,1), kij unknown component,
    conflicting double declaration, non-scalar kij value, non-block kij entry.

usage: check_pvt_bwrs.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PVT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)
src = open(CASE).read()

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-10, atol=1e-14):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_text(text, tag):
    path = f"/tmp/_cf_bwrs_{tag}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return run(path)


RU = 8.314462618  # kPa m3 / (kmol K)

# Starling (1973) table in the original imperial units, source order
# Bo, Ao, Co, gamma, b, a, alpha, c, Do, d, Eo.
ENG = {
    "methane":       dict(Bo=0.723251, Ao=7520.29, Co=2.71092e8,
                          gamma=1.48640, b=0.925404, a=2574.89,
                          alpha=0.468828, c=4.37222e8, Do=1.07737e10,
                          d=4.74891e4, Eo=3.01122e10),
    "ethane":        dict(Bo=0.826059, Ao=13439.3, Co=29.5195e8,
                          gamma=2.99656, b=3.11206, a=22404.5,
                          alpha=0.909681, c=68.1826e8, Do=25.747e10,
                          d=70.2189e4, Eo=1468.19e10),
    "propane":       dict(Bo=0.964762, Ao=18634.7, Co=79.6178e8,
                          gamma=4.56182, b=5.46248, a=40066.4,
                          alpha=2.01402, c=274.461e8, Do=45.3708e10,
                          d=1505.20e4, Eo=2560.53e10),
    "nButane":       dict(Bo=1.56588, Ao=32544.7, Co=137.436e8,
                          gamma=7.54122, b=9.14066, a=71181.8,
                          alpha=4.00985, c=700.044e8, Do=33.3159e10,
                          d=3642.38e4, Eo=230.902e10),
    "nitrogen":      dict(Bo=0.677022, Ao=4185.05, Co=1.37936e8,
                          gamma=1.10011, b=0.833470, a=1404.59,
                          alpha=0.302696, c=0.844317e8, Do=1.95183e10,
                          d=3.11894e4, Eo=121.648e10),
    "carbonDioxide": dict(Bo=0.394117, Ao=6592.03, Co=29.5902e8,
                          gamma=1.64916, b=0.97443, a=5632.85,
                          alpha=0.395525, c=27.4668e8, Do=40.9151e10,
                          d=5.99297e4, Eo=1.02898e10),
}

KV = 0.028316846592 / 0.45359237
KP = 6.894757293
KT = 1.8
V2 = KV * KV
V3 = V2 * KV
KET = KT * KT
KET3 = KET * KT
KET4 = KET3 * KT


def convert(r):
    return dict(
        B0=r["Bo"] * KV,
        A0=r["Ao"] * KP * V2,
        C0=r["Co"] * KP * V2 / KET,
        D0=r["Do"] * KP * V2 / KET3,
        E0=r["Eo"] * KP * V2 / KET4,
        b=r["b"] * V2,
        a=r["a"] * KP * V3,
        c=r["c"] * KP * V3 / KET,
        d=r["d"] * KP * V3 / KT,
        alpha=r["alpha"] * V3,
        gamma=r["gamma"] * V2,
    )


TAB = {k: convert(v) for k, v in ENG.items()}
KEYS = ["B0", "A0", "C0", "D0", "E0", "b", "a", "c", "d", "alpha", "gamma"]


def bwrs_p(k, T, rho):
    t2 = T * T
    t3 = t2 * T
    t4 = t3 * T
    r2 = rho * rho
    r3 = r2 * rho
    return (RU * T * rho
            + (k["B0"] * RU * T - k["A0"] - k["C0"] / t2
               + k["D0"] / t3 - k["E0"] / t4) * r2
            + (k["b"] * RU * T - k["a"] - k["d"] / T) * r3
            + k["alpha"] * (k["a"] + k["d"] / T) * r3 * r3
            + (k["c"] * r3 / t2) * (1.0 + k["gamma"] * r2)
            * math.exp(-k["gamma"] * r2))


def bwrs_solve(k, T, pKPa, maxIter=100, tol=1e-10):
    rho = pKPa / (RU * T)
    res = bwrs_p(k, T, rho) - pKPa
    it = 0
    while it < maxIter and abs(res) > tol:
        h = 1e-6 * rho
        slope = (bwrs_p(k, T, rho + h) - bwrs_p(k, T, rho - h)) / (2.0 * h)
        if not math.isfinite(slope) or slope == 0.0:
            break
        step = -res / slope
        accepted = False
        rho_new, res_new = rho, res
        lam = 1.0
        for _ in range(40):
            rho_new = max(rho + lam * step, 1e-9)
            res_new = bwrs_p(k, T, rho_new) - pKPa
            if abs(res_new) < abs(res):
                accepted = True
                break
            lam *= 0.5
        if not accepted:
            break
        rho, res = rho_new, res_new
        it += 1
    return rho, res, it, abs(res) <= tol


def bwrs_mix(pure, x, kij=None):
    n = len(x)
    B0 = 0.0
    a3 = b3 = c3 = d3 = al3 = g2 = 0.0
    A0 = C0 = D0 = E0 = 0.0
    for i in range(n):
        B0 += x[i] * pure[i]["B0"]
        a3 += x[i] * math.cbrt(pure[i]["a"])
        b3 += x[i] * math.cbrt(pure[i]["b"])
        c3 += x[i] * math.cbrt(pure[i]["c"])
        d3 += x[i] * math.cbrt(pure[i]["d"])
        al3 += x[i] * math.cbrt(pure[i]["alpha"])
        g2 += x[i] * math.sqrt(pure[i]["gamma"])
        for j in range(n):
            k = 0.0 if kij is None else kij[i][j]
            w = x[i] * x[j]
            base = 1.0 - k
            base3 = base * base * base
            A0 += w * math.sqrt(pure[i]["A0"] * pure[j]["A0"]) * base
            C0 += w * math.sqrt(pure[i]["C0"] * pure[j]["C0"]) * base3
            D0 += w * math.sqrt(pure[i]["D0"] * pure[j]["D0"]) * base3 * base
            E0 += w * math.sqrt(pure[i]["E0"] * pure[j]["E0"]) * base3 * base * base
    return dict(B0=B0, A0=A0, C0=C0, D0=D0, E0=E0, b=b3 * b3 * b3,
                a=a3 * a3 * a3, c=c3 * c3 * c3, d=d3 * d3 * d3,
                alpha=al3 * al3 * al3, gamma=g2 * g2)


# ---- parse the case ------------------------------------------------------
def block_body(text, key):
    i = text.index(key + " {")
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i + len(key) + 1:j + 1]
        j += 1
    raise SystemExit("unbalanced block: " + key)


def strip_block(text, key):
    marker = key + " {"
    i = text.index(marker)
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
        j += 1
    raise SystemExit("unbalanced block: " + key)


compblock = block_body(src, "composition")
comp_names = re.findall(r"^\s*(\w+)\s+(?:\d|\.)", compblock, re.M)
comps = {}
for m in re.finditer(r"^\s*(\w+)\s+([-+0-9.eE]+)\s*;", compblock, re.M):
    comps[m.group(1)] = float(m.group(2))
check("parse composition", len(comps) == len(comp_names) and comps,
      f"{len(comps)} components")
check("composition sums to 1", abs(sum(comps.values()) - 1.0) < 1e-9)
xfeed = [comps[n] for n in comp_names]

body = block_body(src, "bwrs")
Tb = float(re.search(r"temperature\s+([-+0-9.eE]+)\s*;", body).group(1))
pb = [float(x) for x in
      re.search(r"pressures\s*\(([-+0-9.eE ]+)\)\s*;", body).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

pure = {}
for m in re.finditer(
        r"pvt bwrs pure (\w+) " + " ".join(
            f"{k} ({NUM})" for k in KEYS), out):
    vals = dict(zip(KEYS, [float(m.group(i + 2)) for i in range(11)]))
    pure[m.group(1)] = vals

check("pure row count", len(pure) == len(comp_names),
      f"{len(pure)} vs {len(comp_names)}")

mixcoef = {}
m = re.search(r"pvt bwrs coef " + " ".join(
    f"{k} ({NUM})" for k in KEYS), out)
if m:
    mixcoef = dict(zip(KEYS, [float(m.group(i + 1)) for i in range(11)]))
check("mix coef line echoed", bool(mixcoef))

comp_states = {}
for m in re.finditer(
        r"pvt bwrs comp (\w+) T (" + NUM + r") p (" + NUM + r") rho (" + NUM
        + r") Z (" + NUM + r") residual (" + NUM
        + r") iterations (\d+) converged (\d+)", out):
    comp_states[(m.group(1), float(m.group(3)))] = dict(
        T=float(m.group(2)), p=float(m.group(3)), rho=float(m.group(4)),
        Z=float(m.group(5)), res=float(m.group(6)), it=int(m.group(7)),
        converged=int(m.group(8)))

mix_states = {}
for m in re.finditer(
        r"pvt bwrs mix T (" + NUM + r") p (" + NUM + r") rho (" + NUM
        + r") Z (" + NUM + r") residual (" + NUM
        + r") iterations (\d+) converged (\d+)", out):
    mix_states[float(m.group(2))] = dict(
        T=float(m.group(1)), p=float(m.group(2)), rho=float(m.group(3)),
        Z=float(m.group(4)), res=float(m.group(5)), it=int(m.group(6)),
        converged=int(m.group(7)))

check("comp state count", len(comp_states) == len(comp_names) * len(pb),
      f"{len(comp_states)} vs {len(comp_names) * len(pb)}")
check("mix state count", len(mix_states) == len(pb),
      f"{len(mix_states)} vs {len(pb)}")

# ---- pure rows vs converted Starling table -------------------------------
for name in comp_names:
    p = pure.get(name)
    if p is None:
        check(f"pure row {name} echoed", False)
        continue
    want = TAB[name]
    for k in KEYS:
        check(f"pure {name} {k} (1e-10)",
              near(p[k], want[k], rtol=1e-10, atol=1e-13),
              f"{p[k]!r} vs {want[k]!r}")

# ---- kij = 0 mixing rules -------------------------------------------------
want_mix = bwrs_mix([TAB[n] for n in comp_names], xfeed)
for k in KEYS:
    check(f"mix {k} (1e-10)",
          near(mixcoef.get(k, float("nan")), want_mix[k],
               rtol=1e-10, atol=1e-13),
          f"{mixcoef.get(k)!r} vs {want_mix[k]!r}")

# ---- per-component states vs independent Newton ---------------------------
# Function signatures at 300 K: compressed-liquid pure states whose vapor
# branch sits behind the van der Waals loop stall the line search and must
# stay loud (converged == 0).
BOUNDARY = {("nButane", 5.05e6), ("nButane", 1.0e7),
            ("propane", 1.0e7), ("carbonDioxide", 1.0e7)}

for name in comp_names:
    for pval in pb:
        e = comp_states.get((name, pval))
        if e is None:
            check(f"{name}@{pval} state echoed", False)
            continue
        check(f"{name}@{pval} T/p echoed",
              e["T"] == Tb and e["p"] == pval)
        rho, res, it, conv = bwrs_solve(TAB[name], Tb, pval / 1000.0)
        if (name, pval) in BOUNDARY:
            check(f"{name}@{pval} boundary stays loud (converged==0)",
                  e["converged"] == 0, f"{e['converged']}")
            check(f"{name}@{pval} boundary residual > 1 kPa",
                  abs(e["res"]) > 1e3, f"{e['res']!r} Pa")
            check(f"{name}@{pval} boundary iterations match",
                  e["it"] == it, f"{e['it']} vs {it}")
            check(f"{name}@{pval} boundary rho matches independent run",
                  near(e["rho"], rho * 1000.0, rtol=1e-6),
                  f"{e['rho']!r} vs {rho * 1000.0!r}")
            continue
        check(f"{name}@{pval} converged", e["converged"] == 1)
        check(f"{name}@{pval} independent solve converged", conv)
        check(f"{name}@{pval} iterations <= 100", e["it"] <= 100,
              f"it={e['it']}")
        check(f"{name}@{pval} iterations match", e["it"] == it,
              f"{e['it']} vs {it}")
        check(f"{name}@{pval} residual <= 1e-7 Pa", abs(e["res"]) <= 1e-7,
              f"{e['res']!r} Pa")
        check(f"{name}@{pval} rho (1e-9)",
              near(e["rho"], rho * 1000.0, rtol=1e-9),
              f"{e['rho']!r} vs {rho * 1000.0!r}")
        check(f"{name}@{pval} Z (1e-10)",
              near(e["Z"], (pval / 1000.0) / (RU * Tb * rho), rtol=1e-10),
              f"{e['Z']!r}")

# ---- mixture states vs independent Newton ---------------------------------
mix_rhos = []
for pval in pb:
    e = mix_states.get(pval)
    if e is None:
        check(f"mix@{pval} state echoed", False)
        continue
    check(f"mix@{pval} T/p echoed", e["T"] == Tb and e["p"] == pval)
    rho, res, it, conv = bwrs_solve(want_mix, Tb, pval / 1000.0)
    check(f"mix@{pval} converged", e["converged"] == 1 and conv)
    check(f"mix@{pval} iterations match", e["it"] == it,
          f"{e['it']} vs {it}")
    check(f"mix@{pval} residual <= 1e-7 Pa", abs(e["res"]) <= 1e-7,
          f"{e['res']!r} Pa")
    check(f"mix@{pval} rho (1e-9)",
          near(e["rho"], rho * 1000.0, rtol=1e-9),
          f"{e['rho']!r} vs {rho * 1000.0!r}")
    check(f"mix@{pval} Z (1e-10)",
          near(e["Z"], (pval / 1000.0) / (RU * Tb * rho), rtol=1e-10))
    mix_rhos.append(e["rho"])
check("mix rho strictly increasing with p",
      all(b > a for a, b in zip(mix_rhos, mix_rhos[1:])), f"{mix_rhos}")

# ---- GOLDEN NIST anchors (webbook, 300 K) ---------------------------------
METHANE_NIST = {1.0e5: 40.1585, 5.05e6: 2203.49, 1.0e7: 4685.93}
NITROGEN_NIST = {5.05e6: 2031.40, 1.0e7: 3988.27}
for pval, want in METHANE_NIST.items():
    e = comp_states.get(("methane", pval))
    if e is None:
        check(f"methane@{pval} echoed for NIST anchor", False)
        continue
    dev = abs(e["rho"] / want - 1.0)
    check(f"methane@{pval:.0f} Pa vs NIST webbook (within 0.7 %)",
          dev < 0.007, f"dev {dev * 100:.4f} % got {e['rho']!r} want {want}")
for pval, want in NITROGEN_NIST.items():
    e = comp_states.get(("nitrogen", pval))
    if e is None:
        check(f"nitrogen@{pval} echoed for NIST anchor", False)
        continue
    dev = abs(e["rho"] / want - 1.0)
    check(f"nitrogen@{pval:.0f} Pa vs NIST webbook (within 0.8 %)",
          dev < 0.008, f"dev {dev * 100:.4f} % got {e['rho']!r} want {want}")

# ---- directionality --------------------------------------------------------
for name in comp_names:
    e2 = comp_states.get((name, 1.0e2))
    e5 = comp_states.get((name, 1.0e5))
    if e2 is None or e5 is None:
        continue
    check(f"{name} Z -> 1 at p = 1e2", abs(e2["Z"] - 1.0) < 1e-4,
          f"{e2['Z']!r}")
    check(f"{name} |Z-1| shrinks from 1e5 to 1e2",
          abs(e2["Z"] - 1.0) < abs(e5["Z"] - 1.0))

# ---- GOLDEN mixed-rule anchor: Wu & Chen (2003) CH4/CO2 ------------------
CH4_CO2_CASE = """composition {
    methane 0.755;
    carbonDioxide 0.245;
}
temperature 370.8;
pressures (1.748e7);
bwrs {
    temperature 370.8;
    pressures (1.748e7);
%s
}
"""


def parse_mix_line(text):
    m = re.search(r"pvt bwrs mix T " + NUM + r" p " + NUM + r" rho (" + NUM
                  + r") Z (" + NUM + r") residual " + NUM
                  + r" iterations (\d+) converged (\d+)", text)
    if not m:
        return None
    return float(m.group(1)), int(m.group(4))


def parse_coef_line(text):
    m = re.search(r"pvt bwrs coef " + " ".join(
        f"{k} ({NUM})" for k in KEYS), text)
    if not m:
        return None
    return dict(zip(KEYS, [float(m.group(i + 1)) for i in range(11)]))


MW_MIX = 0.755 * 0.016043 + 0.245 * 0.04401
x_pair = [0.755, 0.245]
pure_pair = [TAB["methane"], TAB["carbonDioxide"]]
kij_pair = [[0.0, 0.05], [0.05, 0.0]]
mix_kij = bwrs_mix(pure_pair, x_pair, kij_pair)
rho_kij, res_kij, it_kij, conv_kij = bwrs_solve(mix_kij, 370.8, 17480.0)
mass_kij = rho_kij * 1000.0 * MW_MIX

rc_m, out_m = run_text(
    CH4_CO2_CASE % "kij { methane { carbonDioxide 0.05; } }", "mix_kij")
check("CH4/CO2 kij arm ran", rc_m == 0)
mm = parse_mix_line(out_m)
check("CH4/CO2 kij arm mix line echoed", mm is not None)
if mm:
    check("CH4/CO2 kij arm rho (1e-9)",
          near(mm[0], rho_kij * 1000.0, rtol=1e-9),
          f"{mm[0]!r} vs {rho_kij * 1000.0!r}")
    check("CH4/CO2 kij arm converged", mm[1] == 1)
    check("CH4/CO2 published 143.2 kg/m3 (within 0.5 %)",
          abs(mass_kij / 143.2 - 1.0) < 0.005,
          f"{mass_kij:.4f} kg/m3 (dev {(mass_kij / 143.2 - 1) * 100:.4f} %)")
cm = parse_coef_line(out_m)
check("CH4/CO2 kij coef echoed", cm is not None)
if cm:
    for k in KEYS:
        check(f"CH4/CO2 kij mix {k} (1e-10)",
              near(cm[k], mix_kij[k], rtol=1e-10, atol=1e-13),
              f"{cm[k]!r} vs {mix_kij[k]!r}")

# kij = 0 twin: higher density; independent re-derivation agrees.
mix_kij0 = bwrs_mix(pure_pair, x_pair, None)
rho_kij0, _, _, _ = bwrs_solve(mix_kij0, 370.8, 17480.0)
rc_0, out_0 = run_text(
    CH4_CO2_CASE % "", "mix_kij0")
check("CH4/CO2 kij=0 arm ran", rc_0 == 0)
m0 = parse_mix_line(out_0)
check("CH4/CO2 kij=0 mix line echoed", m0 is not None)
if m0:
    check("CH4/CO2 kij=0 rho (1e-9)",
          near(m0[0], rho_kij0 * 1000.0, rtol=1e-9),
          f"{m0[0]!r} vs {rho_kij0 * 1000.0!r}")
    check("CH4/CO2 kij=0 rho > kij=0.05 rho", m0[0] > rho_kij * 1000.0)
c0 = parse_coef_line(out_0)
check("CH4/CO2 kij changes mixture coefficients",
      c0 is not None and any(c0[k] != cm[k] for k in KEYS))

# reverse declaration order must be byte-identical (symmetric mirror)
rc_r, out_r = run_text(
    CH4_CO2_CASE % "kij { carbonDioxide { methane 0.05; } }", "mix_rev")
check("CH4/CO2 reverse kij declaration ran", rc_r == 0)
check("CH4/CO2 reverse kij declaration byte-identical",
      out_r == out_m)

# ---- in-case coefficients override / non-table rescue ---------------------
row_si = " ".join(repr(TAB["methane"][k]) for k in KEYS)
nbut_si = " ".join(repr(TAB["nButane"][k]) for k in KEYS)
ov_src = src.replace(
    "bwrs {\n", "bwrs {\n    coefficients {\n        nButane (" + nbut_si
    + ");\n    }\n", 1)
rc_ov, out_ov = run_text(ov_src, "override")
check("nButane coefficients override ran", rc_ov == 0)
ref_bwrs_lines = [ln for ln in out.splitlines() if "pvt bwrs " in ln]
ov_bwrs_lines = [ln for ln in out_ov.splitlines() if "pvt bwrs " in ln]
check("nButane override reproduces built-in row byte-identically",
      ov_bwrs_lines == ref_bwrs_lines,
      f"{len(ov_bwrs_lines)} vs {len(ref_bwrs_lines)} lines")

water_src = src.replace("    nButane 0.03;\n", "    water 0.03;\n")
water_src = water_src.replace(
    "bwrs {\n", "bwrs {\n    coefficients {\n        water (" + row_si
    + ");\n    }\n", 1)
rc_w, out_w = run_text(water_src, "water")
check("water rescue via coefficients ran", rc_w == 0)
lum = re.search(r"pvt bwrs pure water " + " ".join(
    f"{k} ({NUM})" for k in KEYS), out_w)
check("water pure row echoed", lum is not None)
if lum:
    for i, k in enumerate(KEYS):
        check(f"water declared row equals methane SI row ({k})",
              near(float(lum.group(i + 1)), TAB["methane"][k],
                   rtol=1e-12, atol=1e-15))
cw = parse_coef_line(out_w)
# the rescued component replaces n-butane's row with the methane row, so the
# expected mixture is the SAME mixing-rule computation with that substitution
water_names = [n if n != "nButane" else "water" for n in comp_names]
water_pure = [TAB["methane"] if n == "water" else TAB[n]
              for n in water_names]
want_water = bwrs_mix(water_pure, xfeed)
check("water rescue mixture differs from main mixture (n-butane swapped)",
      any(want_water[k] != want_mix[k] for k in KEYS))
check("water rescue mixture coefficient equals independent substitution mix",
      cw is not None and all(
          near(cw[k], want_water[k], rtol=1e-10, atol=1e-13) for k in KEYS))
# compare water comp states against methane comp states numerically
wstates = {}
for m in re.finditer(
        r"pvt bwrs comp water T (" + NUM + r") p (" + NUM + r") rho (" + NUM
        + r") Z (" + NUM + r") residual (" + NUM
        + r") iterations (\d+) converged (\d+)", out_w):
    wstates[float(m.group(2))] = m.groups()
for pval in pb:
    ms = comp_states.get(("methane", pval))
    ws = wstates.get(pval)
    check(f"water(methane-row) density equals methane @ {pval:.0e}",
          ms is not None and ws is not None
          and near(float(ws[2]), ms["rho"], rtol=1e-12),
          f"{ws[2] if ws else None} vs {ms['rho'] if ms else None}")

# ---- gated twin: strip the bwrs block, everything else byte-identical ----
twin = strip_block(src, "bwrs")
rc_t, out_t = run_text(twin, "twin")
check("twin ran", rc_t == 0)
check("twin byte-identical (bwrs lines removed from the reference run)",
      out_t == "".join(line for line in out.splitlines(keepends=True)
                       if "pvt bwrs " not in line))

# ---- loud rejections ------------------------------------------------------
def expect_refusal(tag, text, needle):
    rc_b, out_b = run_text(text, tag)
    check(f"reject {tag}", rc_b != 0 and needle in out_b, out_b[-160:])


bad = src.replace("bwrs {\n    temperature 300.0;",
                  "bwrs {\n    temperature -1.0;")
expect_refusal("negative bwrs temperature", bad, "bwrs temperature")

bad = src.replace("pressures (1.0e2 1.0e5 5.05e6 1.0e7);",
                  "pressures (0.0 1.0e5);")
expect_refusal("zero bwrs pressure", bad, "bwrs pressures")

bad = src.replace("    nButane 0.03;\n", "    water 0.03;\n")
expect_refusal("component without Starling row (water)", bad,
               "bwrs has no Starling coefficient row")

ten_vals = " ".join(repr(TAB["nButane"][k]) for k in KEYS[:-1])
bad = src.replace("bwrs {\n", "bwrs {\n    coefficients {\n        nButane ("
                  + ten_vals + ");\n    }\n", 1)
expect_refusal("coefficients entry with 10 values", bad, "11 values")

bad = src.replace("bwrs {\n", "bwrs {\n    coefficients {\n        ghostC2 ("
                  + nbut_si + ");\n    }\n", 1)
expect_refusal("coefficients name outside composition", bad, "ghostC2")

bad = src.replace("bwrs {\n", "bwrs {\n    pressure 300;\n", 1)
expect_refusal("unknown bwrs entry", bad, "unknown entry")

bad = src.replace("bwrs {\n",
                  "bwrs {\n    kij { methane { methane 0.1; } }\n", 1)
expect_refusal("kij self-pair", bad, "self-pair")

bad = src.replace(
    "bwrs {\n", "bwrs {\n    kij { methane { carbonDioxide 1.0; } }\n", 1)
expect_refusal("kij outside (-1,1)", bad, "strictly between")

bad = src.replace(
    "bwrs {\n", "bwrs {\n    kij { methane { water 0.1; } }\n", 1)
expect_refusal("kij unknown component", bad, "not in this mixture")

bad = src.replace(
    "bwrs {\n",
    "bwrs {\n    kij { methane { carbonDioxide 0.05; }"
    " carbonDioxide { methane 0.07; } }\n", 1)
expect_refusal("conflicting double kij declaration", bad, "declared twice")

bad = src.replace(
    "bwrs {\n",
    "bwrs {\n    kij { methane { carbonDioxide { value 0.05; } } }\n", 1)
expect_refusal("non-scalar kij value", bad, "must be a scalar")

bad = src.replace("bwrs {\n", "bwrs {\n    kij { methane 0.05; }\n", 1)
expect_refusal("non-block kij entry", bad, "must be a block")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
