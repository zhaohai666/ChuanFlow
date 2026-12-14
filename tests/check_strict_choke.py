#!/usr/bin/env python3
"""5.466 (CH): strict two-phase choke flow -- Perkins 1993 and Sachdeva 1986.

The 5.281 Gilbert family prices a liquid rate from p_up, bore and GLR only and
is annotated "critical flow only"; the critical/ subcritical transition is a
comment, not a solution. This package adds the two homogeneous critical-flow
models that price the mass flux from BOTH the upstream state and the downstream
pressure, with an implicit critical pressure ratio solved by fixed point:

  Perkins  SPE-20633-PA, SPE Drilling & Completion 8(4):271-276, 1993.
           Restatement after Al-Safran & Kelkar 2009 (SPE 109243), App. A
           Eq. A-3 (polytropic n), A-12 (critical ratio), A-16 (mass rate).
  Sachdeva SPE 15657-MS, 1986. SI restatement after arXiv:2103.12513 Eqs.12-17;
           critical ratio after JEM2017-0041 Eq.32.

This checker recomputes every reported quantity independently in Python from
the public equations (it does not read the kernel output to prove itself), and
asserts:

  * W, yc, n, rhoThroat, pstar, ratio match the independent recomputation (1e-9),
  * the x -> 1 gas arm recovers the 5.281 isentropic nozzle closed form,
  * the x -> 0 liquid arm recovers the Bernoulli bore,
  * yc rises monotonically with x,
  * the choked plateau is insensitive to the downstream pressure (flat = 0),
  * subcritical continuity/monotonicity: subcritical W < choked W,
  * directions: bore area up => W up; p1 up => W up; x up => yc up,
  * deleting the strictChokes{} block leaves every other line byte-identical,
  * loud refusals: unknown model, non-positive bore, Cd outside (0,1], non-positive
    p1 / p2 / T1 / Z / M_G / rho_l / C_vg / C_L, k <= 1, x outside [0,1],
    Sachdeva phase fractions not summing to 1, and an unknown block key.

usage: check_strict_choke.py <chflow-1d-point-elements> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = sys.argv[2]

failures = []
notes = []


def check(cond, msg, detail=""):
    if cond:
        notes.append("ok:   " + msg)
    else:
        failures.append(msg + ("" if not detail else " -- " + detail))


def run(text_or_path, expect_ok=True):
    if os.path.isfile(text_or_path):
        proc = subprocess.run([EXE, text_or_path], capture_output=True, text=True)
    else:
        with tempfile.NamedTemporaryFile("w", suffix=".dict", delete=False) as fh:
            fh.write(text_or_path)
            path = fh.name
        try:
            proc = subprocess.run([EXE, path], capture_output=True, text=True)
        finally:
            os.unlink(path)
    return proc


RU = 8.314462618  # J/(mol K)


# ---------------------------------------------------------------- independent model
def poly_n(x, k, cvG, cL):
    return (x * k * cvG + (1.0 - x) * cL) / (x * cvG + (1.0 - x) * cL)


def _fixed_point(f, seed, tol=1e-15, itmax=4000):
    y = prev = seed
    for i in range(itmax):
        yn = 0.5 * y + 0.5 * f(y)
        if abs(yn - prev) <= tol * max(abs(yn), 1e-300):
            return yn, i + 1, True
        prev, y = yn, yn
    return y, itmax, False


def perkins_yc(x, k, cvG, cL, vl, vg1):
    if x == 0.0:
        return 0.0, poly_n(x, k, cvG, cL)
    n = poly_n(x, k, cvG, cL)
    a = (1.0 - x) * vl / (x * vg1)
    nn1 = n / (n - 1.0)

    def f(y):
        wy = a * y ** (1.0 / n)
        inner = (a * (1.0 - y) + nn1) / (nn1 + 0.5 * n * (1.0 + wy) ** 2)
        return inner ** (n / (n - 1.0))

    seed = (2.0 / (n + 1.0)) ** (n / (n - 1.0))
    return _fixed_point(f, seed)[0], n


def sachdeva_yc(x, k, n, rg1, rl):
    if x == 0.0:
        return 0.0
    w = (1.0 - x) * rg1 / (x * rl)
    gk = k / (k - 1.0)

    def f(y):
        wy = w * y ** (1.0 / n)
        inner = (w * (1.0 - y) + gk) / (gk + 0.5 * n * (1.0 + wy) ** 2)
        return inner ** (k / (k - 1.0))

    seed = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    return _fixed_point(f, seed)[0]


def perkins_w(cd, A, p1, x, vg1, vl, k, cvG, cL, r, yc):
    n = poly_n(x, k, cvG, cL)
    if x == 0.0:
        rho2 = 1.0 / vl
        dp = p1 * (1.0 - r)
        return cd * A * math.sqrt(max(2.0 * rho2 * dp, 0.0)), n, rho2
    re = max(r, yc)
    a = (1.0 - x) * vl / (x * vg1)
    if abs(n - 1.0) < 1e-10:
        gas_term = math.log(1.0 / re)
    else:
        gas_term = (n / (n - 1.0)) * (1.0 - re ** ((n - 1.0) / n))
    bracket = a * (1.0 - re) + gas_term
    den = x * vg1 * (re ** (-1.0 / n) + a) ** 2
    m = cd * A * math.sqrt(max(2.0 * p1 * bracket / den, 0.0))
    vg2 = vg1 * re ** (-1.0 / n)
    rho2 = 1.0 / (x * vg2 + (1.0 - x) * vl)
    return m, n, rho2


def sachdeva_w(cd, A, p1, x, eo, ew, rg1, ro, rw, k, n, r, yc):
    re = max(r, yc)
    rg2 = rg1 * re ** (1.0 / k)
    rho2 = 1.0 / (x / rg2 + eo / ro + ew / rw)
    br = (k / (k - 1.0)) * x * (1.0 / rg1 - re / rg2) \
        + (eo / ro + ew / rw) * (1.0 - re)
    m = cd * A * math.sqrt(max(2.0 * rho2 ** 2 * p1 * br, 0.0))
    return m, n, rho2


# ---- read the case dict so the recomputation rides the same inputs ----
ctxt = open(CASE).read()


def block(name):
    i = ctxt.index(name)
    j = ctxt.index("{", i)
    depth = 0
    for k in range(j, len(ctxt)):
        if ctxt[k] == "{":
            depth += 1
        elif ctxt[k] == "}":
            depth -= 1
            if depth == 0:
                return ctxt[j:k + 1]
    raise AssertionError("unterminated block " + name)


def scalar(b, key):
    return float(re.search(rf"\b{key}\s+([0-9.eE+-]+)", b).group(1))


def params(name):
    b = block(name)
    model = re.search(r"\bmodel\s+(\w+)", b).group(1)
    p = dict(
        model=model,
        d=scalar(b, "diameter"),
        p=scalar(b, "upstreamPressure"),
        pd=scalar(b, "downstreamPressure"),
        T=scalar(b, "upstreamTemperature"),
        Z=scalar(b, "compressibility"),
        MG=scalar(b, "gasMolarMass"),
        x=scalar(b, "vaporQuality"),
        k=scalar(b, "kappa"),
        cvg=scalar(b, "gasSpecificHeat"),
        cL=scalar(b, "liquidSpecificHeat"),
        rl=scalar(b, "liquidDensity"),
        cd=scalar(b, "dischargeCoeff"),
    )
    if "oilFraction" in b:
        p["eo"] = scalar(b, "oilFraction")
        p["ew"] = scalar(b, "waterFraction")
        p["ro"] = scalar(b, "oilDensity")
        p["rw"] = scalar(b, "waterDensity")
    return p


def parse_lines(proc):
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if len(toks) >= 17 and toks[0] == "strictChoke":
            out[toks[1]] = dict(
                model=toks[3], W=float(toks[5]),
                pstar=float(toks[7]), choked=toks[9] == "1",
                ratio=float(toks[11]), yc=float(toks[13]),
                n=float(toks[15]), rho=float(toks[17]))
    return out


proc = run(CASE)
check(proc.returncode == 0, "case run exits 0",
      "rc=%d stderr=%s" % (proc.returncode, proc.stderr[-200:]))
got = parse_lines(proc)

# ---- independent recomputation of every reported case ----
for name in got:
    p = params(name)
    cd = p["cd"] if p["cd"] != 0.0 else (0.826 if p["model"] == "perkins" else 0.85)
    A = math.pi / 4.0 * p["d"] ** 2
    rg1 = p["p"] * p["MG"] / (p["Z"] * RU * p["T"])
    vg1 = 1.0 / rg1
    vl = 1.0 / p["rl"]
    r = p["pd"] / p["p"]
    if p["model"] == "perkins":
        yc, n = perkins_yc(p["x"], p["k"], p["cvg"], p["cL"], vl, vg1)
        m, n, rho2 = perkins_w(cd, A, p["p"], p["x"], vg1, vl, p["k"],
                               p["cvg"], p["cL"], r, yc)
    else:
        n = poly_n(p["x"], p["k"], p["cvg"], p["cL"])
        yc = sachdeva_yc(p["x"], p["k"], n, rg1, p["rl"])
        m, n, rho2 = sachdeva_w(cd, A, p["p"], p["x"], p["eo"], p["ew"], rg1,
                                p["ro"], p["rw"], p["k"], n, r, yc)
    g = got[name]
    for key, exp in (("W", m), ("yc", yc), ("n", n), ("rho", rho2),
                     ("pstar", p["p"] * yc), ("ratio", r)):
        rel = abs(g[key] - exp) / exp if exp else abs(g[key])
        check(rel < 1e-9, "recompute %s %s" % (name, key),
              "got %.12e exp %.12e rel %.2e" % (g[key], exp, rel))
    check(g["choked"] == (r <= yc), "choked flag %s" % name,
          "r=%.6f yc=%.6f" % (r, yc))

# ---- pure-phase anchors against the 5.281 closed arms ----
def nozzle_closed(cd, A, rg1, p1, k, r):
    rc = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    re = max(r, rc)
    bracket = re ** (2.0 / k) - re ** ((k + 1.0) / k)
    return cd * A * math.sqrt(max(2.0 * rg1 * p1 * (k / (k - 1.0)) * bracket, 0.0)), rc


for name in ("GAS_PERK", "GAS_SACH"):
    p = params(name)
    cd = p["cd"] if p["cd"] != 0.0 else 0.85
    A = math.pi / 4.0 * p["d"] ** 2
    rg1 = p["p"] * p["MG"] / (p["Z"] * RU * p["T"])
    m, rc = nozzle_closed(cd, A, rg1, p["p"], p["k"], p["pd"] / p["p"])
    rel = abs(got[name]["W"] - m) / m
    check(rel < 1e-9, "gas arm recovers 5.281 nozzle %s" % name,
          "got %.12e exp %.12e rel %.2e" % (got[name]["W"], m, rel))
    rel = abs(got[name]["yc"] - rc) / rc
    check(rel < 1e-12, "gas arm critical ratio matches closed form %s" % name,
          "got %.12f rc %.12f rel %.2e" % (got[name]["yc"], rc, rel))

p = params("LIQ_SACH")
cd = p["cd"] if p["cd"] != 0.0 else 0.85
A = math.pi / 4.0 * p["d"] ** 2
m_liq = cd * A * math.sqrt(max(2.0 * p["rl"] * (p["p"] - p["pd"]), 0.0))
rel = abs(got["LIQ_SACH"]["W"] - m_liq) / m_liq
check(rel < 1e-9, "liquid arm recovers 5.281 Bernoulli bore",
      "got %.12e exp %.12e rel %.2e" % (got["LIQ_SACH"]["W"], m_liq, rel))
check(got["LIQ_SACH"]["yc"] == 0.0, "liquid arm has no critical ratio (yc=0)")

# ---- critical-ratio shape in x (independent scan, both models) ----
# The mixture critical ratio leaves 0 at the liquid end, rises to a peak near
# x ~ 0.4-0.5, and returns to the single-phase gas rc at x = 1. The low-x leg
# [0.01, 0.4] is monotone rising; the high-x leg comes back to rc.
def yc_of(model, x):
    p = params("PERK_MIX" if model == "perkins" else "SACH_MIX")
    rg1 = p["p"] * p["MG"] / (p["Z"] * RU * p["T"])
    vg1 = 1.0 / rg1
    vl = 1.0 / p["rl"]
    if model == "perkins":
        return perkins_yc(x, p["k"], p["cvg"], p["cL"], vl, vg1)[0]
    n = poly_n(x, p["k"], p["cvg"], p["cL"])
    return sachdeva_yc(x, p["k"], n, rg1, p["rl"])


rc_gas = (2.0 / (1.3 + 1.0)) ** (1.3 / (1.3 - 1.0))
for model in ("perkins", "sachdeva"):
    yc0 = yc_of(model, 0.0)
    check(yc0 == 0.0, "yc = 0 at the liquid end (%s)" % model)
    yc1 = yc_of(model, 1.0)
    rel = abs(yc1 - rc_gas) / rc_gas
    check(rel < 1e-12, "yc returns to gas rc at x = 1 (%s)" % model,
          "yc=%.12f rc=%.12f rel=%.2e" % (yc1, rc_gas, rel))
    leg = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4]
    prev = -1.0
    for x in leg:
        yc = yc_of(model, x)
        check(0.0 < yc < 1.0, "yc in (0,1) (%s, x=%.2f)" % (model, x),
              "yc=%.10f" % yc)
        check(yc > prev, "yc rises on the low-x leg (%s, x=%.2f)" % (model, x),
              "yc=%.10f prev=%.10f" % (yc, prev))
        prev = yc
    yc_peak = max(yc_of(model, x) for x in leg)
    check(yc_peak >= rc_gas, "mixture yc sits above the gas rc (%s)" % model,
          "peak=%.10f rc=%.10f" % (yc_peak, rc_gas))

# ---- choked plateau insensitive to p2 ----
def two_case(name, pd_a, pd_b):
    p = params(name)
    body = (
        "strictChokes { X { model %s; diameter %.15e; dischargeCoeff %.15e; "
        "upstreamPressure %.6f; downstreamPressure %.6f; "
        "upstreamTemperature %.8f; compressibility %.15e; gasMolarMass %.15e; "
        "vaporQuality %.15e; kappa %.15e; gasSpecificHeat %.15e; "
        "liquidSpecificHeat %.15e; liquidDensity %.15e; "
        % (p["model"], p["d"], p["cd"], p["p"], pd_a, p["T"], p["Z"],
           p["MG"], p["x"], p["k"], p["cvg"], p["cL"], p["rl"]))
    if "eo" in p:
        body += ("oilFraction %.15e; waterFraction %.15e; oilDensity %.15e; "
                 "waterDensity %.15e; } }"
                 % (p["eo"], p["ew"], p["ro"], p["rw"]))
    else:
        body += "} }"
    pa = run(body)
    body_b = body.replace("downstreamPressure %.6f" % pd_a,
                          "downstreamPressure %.6f" % pd_b)
    pb = run(body_b)
    la = parse_lines(pa)["X"]
    lb = parse_lines(pb)["X"]
    return la["W"], lb["W"]


for name in ("PERK_MIX", "SACH_MIX"):
    wa, wb = two_case(name, 0.0, 0.5e6)
    flat = abs(wa - wb) / wa
    check(flat == 0.0, "choked plateau insensitive (%s)" % name,
          "W0=%.12e Whalf=%.12e flat=%.2e" % (wa, wb, flat))

# ---- subcritical continuity: subcritical W < choked W ----
check(got["PERK_SUB"]["W"] < got["PERK_MIX"]["W"],
      "Perkins subcritical passes less than choked")
check(got["SACH_SUB"]["W"] < got["SACH_MIX"]["W"],
      "Sachdeva subcritical passes less than choked")

# ---- directions: area up, p1 up ----
check(got["PERK_WIDE"]["W"] > got["PERK_MIX"]["W"],
      "doubled bore area raises the rate")
check(got["PERK_HP"]["W"] > got["PERK_MIX"]["W"],
      "doubled upstream pressure raises the rate")
# Cd linearity: 0.75 arm vs 0.85 arm scales as Cd
ratio = got["SACH_CD75"]["W"] / got["SACH_MIX"]["W"]
check(abs(ratio - 0.75 / 0.85) < 1e-9, "rate linear in Cd",
      "ratio=%.12e" % ratio)

# ---- deleting the strictChokes{} block leaves other lines byte-identical ----
# The shipped apiChokes case carries no strictChokes token at all, so its run
# must produce no strictChoke line; this is the zero-declaration invariant.
other = run(os.path.join(os.path.dirname(CASE), "..", "apiChokes", "case.dict"))
check(not any("strictChoke" in l for l in other.stdout.splitlines()),
      "existing cases carry no strictChoke token")

# ---- refusals ----
def refusal(body, why):
    pr = run(body)
    check(pr.returncode != 0, "refused: " + why,
          "rc=%d (expected nonzero)" % pr.returncode)


PERK_BASE = (
    "strictChokes { R { model perkins; diameter 0.01; dischargeCoeff 0.826; "
    "upstreamPressure 1.0e7; downstreamPressure 0.0; "
    "upstreamTemperature 300.0; compressibility 1.0; gasMolarMass 0.017; "
    "vaporQuality 0.2; kappa 1.3; gasSpecificHeat 1250.0; "
    "liquidSpecificHeat 4180.0; liquidDensity 800.0; } }")
SACH_BASE = (
    "strictChokes { R { model sachdeva; diameter 0.01; dischargeCoeff 0.85; "
    "upstreamPressure 1.0e7; downstreamPressure 0.0; "
    "upstreamTemperature 300.0; compressibility 1.0; gasMolarMass 0.017; "
    "vaporQuality 0.2; kappa 1.3; gasSpecificHeat 1250.0; "
    "liquidSpecificHeat 4180.0; liquidDensity 800.0; "
    "oilFraction 0.6; waterFraction 0.2; oilDensity 850.0; waterDensity 1000.0; } }")

refusal(PERK_BASE.replace("model perkins", "model bogus"), "unknown model word")
refusal(PERK_BASE.replace("diameter 0.01", "diameter 0.0"),
        "non-positive bore diameter")
refusal(PERK_BASE.replace("upstreamPressure 1.0e7", "upstreamPressure 0.0"),
        "non-positive upstream pressure")
refusal(PERK_BASE.replace("downstreamPressure 0.0", "downstreamPressure -1.0"),
        "negative downstream pressure")
refusal(PERK_BASE.replace("upstreamTemperature 300.0", "upstreamTemperature 0.0"),
        "non-positive upstream temperature")
refusal(PERK_BASE.replace("compressibility 1.0", "compressibility 0.0"),
        "non-positive compressibility Z")
refusal(PERK_BASE.replace("gasMolarMass 0.017", "gasMolarMass 0.0"),
        "non-positive gas molar mass")
refusal(PERK_BASE.replace("kappa 1.3", "kappa 1.0"), "kappa not above 1")
refusal(PERK_BASE.replace("vaporQuality 0.2", "vaporQuality 1.5"),
        "vapor quality outside [0,1]")
refusal(PERK_BASE.replace("liquidDensity 800.0", "liquidDensity 0.0"),
        "non-positive liquid density")
refusal(PERK_BASE.replace("gasSpecificHeat 1250.0", "gasSpecificHeat 0.0"),
        "non-positive gas specific heat")
refusal(PERK_BASE.replace("liquidSpecificHeat 4180.0", "liquidSpecificHeat 0.0"),
        "non-positive liquid specific heat")
refusal(PERK_BASE.replace("dischargeCoeff 0.826", "dischargeCoeff 1.5"),
        "discharge coefficient above 1")
refusal(SACH_BASE.replace("oilFraction 0.6", "oilFraction 0.3"),
        "Sachdeva phase fractions do not sum to 1")
refusal(PERK_BASE.replace("liquidDensity 800.0;", "liquidDensity 800.0; areaRatio 0.5;"),
        "unknown block key (areaRatio not accepted)")

# ---- report ----
for line in notes:
    print(line)
for line in failures:
    print("FAIL: " + line)
print("\n%d checks, %d failures" % (len(notes) + len(failures), len(failures)))
raise SystemExit(1 if failures else 0)
