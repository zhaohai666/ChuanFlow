#!/usr/bin/env python3
"""5.589 (COMBTEMP): steady combustion with temperature feedback.

`combustion{ thermal{ rho; cp; conductivity; heatRelease; } }` couples the
energy equation div(phi T) - div(alpha grad T) = (heatRelease/cp) k(T) Yf Yo
(alpha = conductivity/(rho cp)) with the species solver; cell temperature is
printed with each `combustion cell` line and drives the Arrhenius rate.

The checker re-evaluates k(T), rate, source and the 5-point finite-volume
residuals of both species and energy from the printed fields and the deck
constants, verifies the summary, the heatRelease=0 twin (uniform boundary T and
legacy species), conductivity/heatRelease trends, and 10 loud refusals.

usage: check_combustion_thermal.py <chflow-3d-combustion> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
ncheck = 0


def check(cond, msg):
    global ncheck
    ncheck += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel=1e-5, abs_=1e-8):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def scalar(txt, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", txt)
    if m:
        return float(m.group(1))
    if default is not None:
        return default
    raise RuntimeError("no scalar " + key)


def block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        return None
    i = m.end() - 1
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[i + 1:j]
    raise RuntimeError("unbalanced " + name)


def remove_block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m:
        raise RuntimeError("no " + name)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[:m.start()] + txt[j + 1:]
    raise RuntimeError("unbalanced " + name)


if len(sys.argv) != 3:
    raise SystemExit("usage: check_combustion_thermal.py <binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="cf_combtemp_")


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


CELL_RE = re.compile(
    r"combustion cell (\d+): Yf (" + NUM + r") Yo (" + NUM + r") rate ("
    + NUM + r")(?: T (" + NUM + r") source (" + NUM + r"))?\s*$")
THERM_RE = re.compile(
    r"combustion thermal: rho (" + NUM + r") cp (" + NUM + r") conductivity ("
    + NUM + r") heatRelease (" + NUM + r") alpha (" + NUM + r") Tmin ("
    + NUM + r") Tmax (" + NUM + r") Tmean (" + NUM + r") source ("
    + NUM + r") iters (\d+) converged (\d+)\s*$")


def parse(out):
    cells, summary = {}, None
    for line in out.splitlines():
        m = CELL_RE.search(line)
        if m:
            i = int(m.group(1))
            rec = dict(Yf=float(m.group(2)), Yo=float(m.group(3)),
                       rate=float(m.group(4)))
            if m.group(5) is not None:
                rec["T"] = float(m.group(5))
                rec["source"] = float(m.group(6))
            cells[i] = rec
            continue
        mt = THERM_RE.search(line)
        if mt:
            summary = dict(rho=float(mt.group(1)), cp=float(mt.group(2)),
                           kappa=float(mt.group(3)), Q=float(mt.group(4)),
                           alpha=float(mt.group(5)), Tmin=float(mt.group(6)),
                           Tmax=float(mt.group(7)), Tmean=float(mt.group(8)),
                           sourceTotal=float(mt.group(9)),
                           iters=int(mt.group(10)), converged=int(mt.group(11)))
    return cells, summary


def deck_params(txt):
    comb = block(txt, "combustion")
    blk = block(txt, "block")
    cells = [int(float(v)) for v in re.search(
        r"cells\s*\(([^)]*)\)", blk).group(1).split()]
    mins = [float(v) for v in re.search(
        r"min\s*\(([^)]*)\)", blk).group(1).split()]
    maxs = [float(v) for v in re.search(
        r"max\s*\(([^)]*)\)", blk).group(1).split()]
    xmin, xmax = mins[0], maxs[0]
    n = cells[0]
    dx = (xmax - xmin) / n
    area = (maxs[1] - mins[1]) * (maxs[2] - mins[2])
    p = dict(
        n=n, dx=dx, area=area,
        D=scalar(comb, "diffusivity"),
        A=scalar(comb, "preExp"),
        Ea=scalar(comb, "activationE"),
        R=scalar(comb, "gasConstant", 8.314462618),
        s=scalar(comb, "stoich"),
        fixedOx=scalar(comb, "fixedOxidiser", -1.0),
        T0=scalar(comb, "temperature"))
    th = block(comb, "thermal")
    if th is not None:
        p.update(
            rho=scalar(th, "rho"), cp=scalar(th, "cp"),
            kappa=scalar(th, "conductivity", 0.0),
            Q=scalar(th, "heatRelease"))
    patches = block(txt, "patches") or ""
    lm = re.search(r"left\s*\{([^}]*)\}", patches)
    rm = re.search(r"right\s*\{([^}]*)\}", patches)
    p["fuelL"] = scalar(lm.group(1), "fuelValue", 0.0) if lm else 0.0
    p["fuelR"] = scalar(rm.group(1), "fuelValue", 0.0) if rm else 0.0
    p["TL"] = scalar(lm.group(1), "temperatureValue", p["T0"]) if lm else p["T0"]
    p["TR"] = scalar(rm.group(1), "temperatureValue", p["T0"]) if rm else p["T0"]
    return p


def verify(tag, txt, out, require_thermal=True):
    p = deck_params(txt)
    cells, summ = parse(out)
    n = p["n"]
    check(len(cells) == n, "%s cells %d != %d" % (tag, len(cells), n))
    for i in range(n):
        check(i in cells, "%s missing cell %d" % (tag, i))
    if require_thermal:
        check(summ is not None, "%s thermal summary missing" % tag)
        if summ is None:
            return cells, summ
        check(summ["converged"] == 1, "%s did not converge" % tag)
        check(summ["iters"] >= 1, "%s iterations %d" % (tag, summ["iters"]))
        alpha = p["kappa"] / (p["rho"] * p["cp"])
        check(close(summ["alpha"], alpha, 1e-9, 1e-12),
              "%s alpha %g != %g" % (tag, summ["alpha"], alpha))
        check(close(summ["rho"], p["rho"], 1e-12, 0),
              "%s rho mismatch" % tag)
        check(close(summ["cp"], p["cp"], 1e-12, 0), "%s cp mismatch" % tag)
        check(close(summ["kappa"], p["kappa"], 1e-12, 0), "%s kappa mismatch" % tag)
        check(close(summ["Q"], p["Q"], 1e-12, 0), "%s heatRelease mismatch" % tag)
    if any("T" not in cells.get(i, {}) for i in range(n)):
        return cells, summ
    Y = [cells[i]["Yf"] for i in range(n)]
    T = [cells[i]["T"] for i in range(n)]
    rate = [cells[i]["rate"] for i in range(n)]
    src = [cells[i]["source"] for i in range(n)]
    Qcp = p["Q"] / p["cp"]
    k = [p["A"] * math.exp(-p["Ea"] / (p["R"] * T[i])) for i in range(n)]
    for i in range(n):
        check(close(rate[i], k[i] * Y[i] * cells[i]["Yo"], 1e-5, 1e-9),
              "%s c%d rate %g != %g" % (tag, i, rate[i], k[i] * Y[i] * cells[i]["Yo"]))
        check(close(src[i], Qcp * rate[i], 1e-5, 1e-9),
              "%s c%d source %g != %g" % (tag, i, src[i], Qcp * rate[i]))
    # 5-point steady residuals (Dirichlet at both x faces; half-cell distance
    # gives the 2*face value boundary stencil).
    def lap(f, i, fbL, fbR):
        if i == 0:
            return (2.0 * fbL - 3.0 * f[i] + f[i + 1]) / (p["dx"] ** 2)
        if i == n - 1:
            return (f[i - 1] - 3.0 * f[i] + 2.0 * fbR) / (p["dx"] ** 2)
        return (f[i - 1] - 2.0 * f[i] + f[i + 1]) / (p["dx"] ** 2)

    alpha = p["kappa"] / (p["rho"] * p["cp"])
    for i in range(n):
        rY = -p["D"] * lap(Y, i, p["fuelL"], p["fuelR"]) + rate[i]
        rT = -alpha * lap(T, i, p["TL"], p["TR"]) - src[i]
        scaleY = max(abs(rate[i]), p["D"] * max(abs(Y[i - 1] if i > 0 else p["fuelL"]),
                                               abs(Y[i + 1] if i + 1 < n else p["fuelR"]),
                                               1.0) / p["dx"] ** 2, 1.0)
        scaleT = max(abs(src[i]), alpha * max(abs(T[i - 1] if i > 0 else p["TL"]),
                                              abs(T[i + 1] if i + 1 < n else p["TR"]),
                                              1.0) / p["dx"] ** 2, 1.0)
        check(abs(rY) <= 1e-4 * scaleY + 1e-7,
              "%s c%d species residual %g (rate %g)" % (tag, i, rY, rate[i]))
        check(abs(rT) <= 1e-4 * scaleT + 1e-6,
              "%s c%d energy residual %g (source %g)" % (tag, i, rT, src[i]))
    if require_thermal and summ is not None:
        check(close(summ["Tmin"], min(T), 1e-7, 1e-9),
              "%s Tmin %g != %g" % (tag, summ["Tmin"], min(T)))
        check(close(summ["Tmax"], max(T), 1e-7, 1e-9),
              "%s Tmax %g != %g" % (tag, summ["Tmax"], max(T)))
        tmean = sum(T) / n
        check(close(summ["Tmean"], tmean, 1e-7, 1e-9),
              "%s Tmean %g != %g" % (tag, summ["Tmean"], tmean))
        st = sum(src) * p["dx"] * p["area"]
        check(close(summ["sourceTotal"], st, 1e-6, 1e-9),
              "%s sourceTotal %g != %g" % (tag, summ["sourceTotal"], st))
    return cells, summ


# ---------------- base ----------------
rc0, out0 = run(BASE, "base")
check(rc0 == 0, "base rc=%d %s" % (rc0, out0[-200:]))
c0, s0 = verify("base", BASE, out0, True)
p0 = deck_params(BASE)
Y0 = [c0[i]["Yf"] for i in range(p0["n"])]
T0 = [c0[i]["T"] for i in range(p0["n"])]
check(T0[0] > p0["TL"] and T0[-1] > p0["TR"],
      "base T rises above boundaries (%g,%g)" % (T0[0], T0[-1]))
check(max(T0) > min(T0) + 5.0, "base temperature feedback significant")
check(s0["Tmax"] > p0["T0"], "base Tmax above initial temperature")
check(max(T0[0], T0[-1]) < 2000, "base temperature stays physical")
check(all(Y0[i] >= Y0[i + 1] - 1e-10 for i in range(p0["n"] - 1)),
      "fuel decreases from left to right")
check(Y0[0] < p0["fuelL"] and Y0[-1] > p0["fuelR"],
      "fuel bounded by Dirichlet walls")

# ---------------- heatRelease=0 twin: uniform T, legacy species ----------------
zero = BASE.replace("heatRelease   5000.0;", "heatRelease   0.0;")
check(zero != BASE, "zero heatRelease twin applied")
rc1, out1 = run(zero, "zero")
check(rc1 == 0, "zero heatRelease rc=%d" % rc1)
c1, s1 = verify("zero", zero, out1, True)
for i in range(p0["n"]):
    check(abs(c1[i]["T"] - p0["T0"]) <= 1e-7,
          "zero heat c%d T %g != %g" % (i, c1[i]["T"], p0["T0"]))
    check(abs(c1[i]["source"]) <= 1e-12, "zero heat c%d source nonzero" % i)

# legacy twin without thermal block (species compared against zero-heat twin)
legacy = remove_block(BASE, "thermal")
rc2, out2 = run(legacy, "legacy")
check(rc2 == 0, "legacy rc=%d" % rc2)
cl, sl = verify("legacy", legacy, out2, False)
check(sl is None, "legacy has no thermal summary")
for i in range(p0["n"]):
    check(close(cl[i]["Yf"], c1[i]["Yf"], 1e-7, 1e-10)
          and close(cl[i]["Yo"], c1[i]["Yo"], 1e-7, 1e-10)
          and close(cl[i]["rate"], c1[i]["rate"], 1e-6, 1e-10),
          "legacy differs from zero-heat twin at cell %d" % i)

# ---------------- stronger heat release raises peak T ----------------
hot = BASE.replace("heatRelease   5000.0;", "heatRelease   10000.0;")
rc3, out3 = run(hot, "hot")
check(rc3 == 0, "hot rc=%d" % rc3)
ch, sh = verify("hot", hot, out3, True)
check(sh["Tmax"] > s0["Tmax"] + 1.0,
      "double heatRelease raises Tmax %g -> %g" % (s0["Tmax"], sh["Tmax"]))
check(sh["sourceTotal"] > s0["sourceTotal"],
      "double heatRelease raises integrated source")

# ---------------- higher conductivity cools the slab ----------------
cond = BASE.replace("conductivity  10.0;", "conductivity  20.0;")
rc4, out4 = run(cond, "cond")
check(rc4 == 0, "cond rc=%d" % rc4)
cc, sc = verify("cond", cond, out4, True)
check(sc["Tmax"] < s0["Tmax"] - 0.5,
      "higher conductivity lowers Tmax %g -> %g" % (s0["Tmax"], sc["Tmax"]))

# ---------------- refusals ----------------
refusals = [
    ("unknown key", BASE.replace("heatRelease   5000.0;",
                                 "heatRelease   5000.0; foo 1;", 1),
     "thermal declares unknown key 'foo'"),
    ("missing rho", BASE.replace("        rho           1.0;\n", "", 1),
     "thermal needs rho"),
    ("missing cp", BASE.replace("        cp            1000.0;\n", "", 1),
     "thermal needs cp"),
    ("missing heatRelease", BASE.replace("        heatRelease   5000.0;\n", "", 1),
     "thermal needs heatRelease"),
    ("rho zero", BASE.replace("rho           1.0;", "rho           0;", 1),
     "thermal rho must be finite and positive"),
    ("cp zero", BASE.replace("cp            1000.0;", "cp            0;", 1),
     "thermal cp must be finite and positive"),
    ("conductivity negative", BASE.replace("conductivity  10.0;",
                                            "conductivity  -1.0;", 1),
     "thermal conductivity must be finite and nonnegative"),
    ("heatRelease negative", BASE.replace("heatRelease   5000.0;",
                                           "heatRelease   -5.0;", 1),
     "thermal heatRelease must be finite and nonnegative"),
    ("temperatureValue zero",
     BASE.replace("left  { fuelValue 1.0; temperatureValue 1200.0; }",
                  "left  { fuelValue 1.0; temperatureValue 0.0; }", 1),
     "temperatureValue must be finite and positive"),
    ("no fixed temperature",
     BASE.replace("left  { fuelValue 1.0; temperatureValue 1200.0; }",
                  "left  { fuelValue 1.0; }", 1).replace(
         "right { fuelValue 0.0; temperatureValue 1200.0; }",
         "right { fuelValue 0.0; }", 1),
     "thermal needs at least one patch temperatureValue"),
]
for tag, tx, needle in refusals:
    check(tx != BASE, "refusal %s applied" % tag)
    r, o = run(tx, "r_" + tag)
    check(r != 0 and needle in o,
          "refusal %s rc=%d %s" % (tag, r, o[-180:]))

if fails:
    print("combustion thermal FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:40]:
        print("  -", f)
    sys.exit(1)
print("combustion thermal OK: %d checks -- per-cell Arrhenius/source replay,"
      " 5-point species+energy residuals, scalar summary, zero-heat/legacy twins,"
      " heat/conductivity trends, 10 refusals" % ncheck)
