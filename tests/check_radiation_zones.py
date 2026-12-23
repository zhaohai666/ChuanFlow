#!/usr/bin/env python3
"""5.587 (RADZONE): multi-zone surface-to-surface radiation stack.

`model s2s; radiation{ zones{ zone0{ temperature; emissivity; } ... } }`
models M grey infinite parallel surfaces separated by transparent gaps. Each
adjacent gap is an independent view-factor-1 two-surface enclosure:

    q_i = sigma (T_i^4 - T_{i+1}^4) / (1/eps_i + 1/eps_{i+1} - 1)
    J_a = E_a - q_i (1-eps_a)/eps_a,   J_b = J_a - q_i
    G   = 2 * mean_i (J_a + J_b)
    zoneNet_0 = -q_0, zoneNet_i = q_{i-1} - q_i, zoneNet_{M-1} = q_{M-2}

The checker rebuilds every gap flux, zone net flux, cell flux mapping and the
summary from the deck constants; grades a two-zone black twin against the
legacy (no zones) S2S path, a grey twin, an isothermal twin, and the refusals.

usage: check_radiation_zones.py <chflow-3d-radiation-do> <radiationZones/case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
SIGMA = 5.670374419e-8
fails = []
ncheck = 0


def check(cond, msg):
    global ncheck
    ncheck += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel, abs_=0.0):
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
        raise RuntimeError("no " + name + " block")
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
        raise RuntimeError("no " + name + " block")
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
    raise SystemExit("usage: check_radiation_zones.py <binary> <case.dict>")
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="cf_radzone_")


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def geom(txt):
    rad = block(txt, "radiation")
    zones = []
    if re.search(r"\bzones\s*\{", rad):
        zd = block(rad, "zones")
        for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", zd, re.S):
            body = m.group(2)
            zones.append((m.group(1), scalar(body, "temperature"),
                          scalar(body, "emissivity", 1.0)))
    blk = block(txt, "block")
    cells = [int(float(v)) for v in re.search(r"cells\s*\(([^)]*)\)", blk).group(1).split()]
    pat = block(txt, "patches")
    TL = scalar(block(pat, "left"), "wallTemperature")
    TR = scalar(block(pat, "right"), "wallTemperature")
    return zones, cells[0], TL, TR


def expected(txt):
    zones, nc, TL, TR = geom(txt)
    if not zones:
        q = SIGMA * (TL ** 4 - TR ** 4)
        return dict(zones=[], nc=nc, gap=[], net=[], qleft=q, qright=-q,
                    vol=0.0, G=2.0 * SIGMA * (TL ** 4 + TR ** 4), qcell=[q] * nc)
    M = len(zones)
    gaps, gapJ = [], []
    net = [0.0] * M
    for i in range(M - 1):
        _, Ta, ea = zones[i]
        _, Tb, eb = zones[i + 1]
        Ea, Eb = SIGMA * Ta ** 4, SIGMA * Tb ** 4
        denom = 1.0 / ea + 1.0 / eb - 1.0
        q = (Ea - Eb) / denom
        gaps.append(q)
        Ja = Ea - q * (1.0 - ea) / ea
        Jb = Ja - q
        gapJ.append(Ja + Jb)
        net[i] -= q
        net[i + 1] += q
    G = 2.0 * sum(gapJ) / (M - 1)
    qcell = []
    for c in range(nc):
        xi = (c + 0.5) / nc
        gi = int(xi * (M - 1))
        if gi >= M - 1:
            gi = M - 2
        qcell.append(gaps[gi])
    interior = sum(net[1:M - 1])
    return dict(zones=zones, nc=nc, gap=gaps, net=net, qleft=gaps[0],
                qright=-gaps[-1], vol=interior, G=G, qcell=qcell)


def summary(out):
    m = re.search(r"RADDO t 0 model (\w+) Gmean (" + NUM + r") qLeft ("
                  + NUM + r") qRight (" + NUM + r") volSrc (" + NUM
                  + r") balance (" + NUM + r") Gmin (" + NUM + r") Gmax ("
                  + NUM + r") viewFactor (" + NUM + r")", out)
    if not m:
        return None
    keys = ["model", "Gmean", "qLeft", "qRight", "volSrc", "balance",
            "Gmin", "Gmax", "viewFactor"]
    d = dict(zip(keys, m.groups()))
    for k in keys[1:]:
        d[k] = float(d[k])
    return d


def arm(tag, txt, want_zones):
    exp = expected(txt)
    rc, out = run(txt, tag)
    check(rc == 0, "%s rc=%d %s" % (tag, rc, out[-200:]))
    s = summary(out)
    check(s is not None, "%s summary line" % tag)
    if not s:
        return exp, out
    check(s["model"] == "s2s", "%s model s2s" % tag)
    check(close(s["qLeft"], exp["qleft"], 1e-8, 1e-6),
          "%s qLeft %g != %g" % (tag, s["qLeft"], exp["qleft"]))
    check(close(s["qRight"], exp["qright"], 1e-8, 1e-6),
          "%s qRight %g != %g" % (tag, s["qRight"], exp["qright"]))
    check(close(s["volSrc"], exp["vol"], 1e-8, 1e-6),
          "%s volSrc %g != %g" % (tag, s["volSrc"], exp["vol"]))
    check(abs(s["balance"]) <= 1e-6 * max(abs(s["qLeft"]), 1.0),
          "%s balance %g" % (tag, s["balance"]))
    check(close(s["Gmean"], exp["G"], 1e-8, 1e-6),
          "%s G %g != %g" % (tag, s["Gmean"], exp["G"]))
    check(close(s["Gmin"], exp["G"], 1e-8, 1e-6)
          and close(s["Gmax"], exp["G"], 1e-8, 1e-6),
          "%s G uniform" % tag)
    check(close(s["viewFactor"], 1.0, 1e-12, 1e-12), "%s viewFactor 1" % tag)

    cells = {int(m.group(1)): float(m.group(2)) for m in re.finditer(
        r"RADDO cell (\d+) x " + NUM + r" G " + NUM + r" q (" + NUM + r")", out)}
    check(len(cells) == exp["nc"], "%s cell count %d != %d"
          % (tag, len(cells), exp["nc"]))
    for c, q in cells.items():
        check(close(q, exp["qcell"][c], 1e-8, 1e-6),
              "%s cell %d q %g != %g" % (tag, c, q, exp["qcell"][c]))

    if want_zones:
        mz = re.search(r"RADDO zones: n (\d+)", out)
        check(mz is not None and int(mz.group(1)) == len(exp["zones"]),
              "%s zones line" % tag)
        gaps = [float(m.group(2)) for m in re.finditer(
            r"RADDO gap (\d+): q (" + NUM + r")", out)]
        net = [float(m.group(2)) for m in re.finditer(
            r"RADDO zone (\d+): qNet (" + NUM + r")", out)]
        check(len(gaps) == len(exp["gap"]), "%s gap count %d != %d"
              % (tag, len(gaps), len(exp["gap"])))
        check(len(net) == len(exp["net"]), "%s zone count %d != %d"
              % (tag, len(net), len(exp["net"])))
        for i, (g, e) in enumerate(zip(gaps, exp["gap"])):
            check(close(g, e, 1e-8, 1e-6), "%s gap %d %g != %g"
                  % (tag, i, g, e))
        for i, (g, e) in enumerate(zip(net, exp["net"])):
            check(close(g, e, 1e-8, 1e-6), "%s zone %d net %g != %g"
                  % (tag, i, g, e))
        if net:
            check(abs(sum(net)) <= 1e-6 * max(abs(exp["qleft"]), 1.0),
                  "%s zone net flux sum %g != 0" % (tag, sum(net)))
    else:
        check("RADDO zones" not in out, "%s no zones log expected" % tag)
    return exp, out


# ---------------- base: 3 zones (black / 0.8 / 0.6) ----------------
exp1, out1 = arm("base", BASE, True)
check(len(exp1["zones"]) == 3, "base has 3 zones")
check(close(exp1["qleft"], 184287.168617, 1e-8, 1e-4), "base gap0 flux")
check(close(-exp1["qright"], 25750.4029268, 1e-8, 1e-4), "base gap1 flux")
check(exp1["qleft"] > 0 and -exp1["qright"] > 0, "base heat flows hot->cold")
check(abs(exp1["net"][0] + exp1["qleft"]) <= 1e-9 * exp1["qleft"],
      "zone0 loses gap0")
check(close(exp1["net"][2], -exp1["qright"], 1e-8, 1e-6), "zone2 gains gap1")
check(close(exp1["net"][1], exp1["qleft"] + exp1["qright"], 1e-8, 1e-6),
      "middle zone net = q0 - q1")

# ---------------- two-zone black twin = legacy no-zone S2S ----------------
black = re.sub(r"\s*zone0\s*\{[^}]*\}\s*zone1\s*\{[^}]*\}\s*zone2\s*\{[^}]*\}",
               "\n        zone0 { temperature 1500; emissivity 1.0; }\n"
               "        zone1 { temperature 900;  emissivity 1.0; }\n", BASE)
expb, outb = arm("black2", black, True)
legacy = remove_block(BASE, "zones")
expl, outl = arm("legacy", legacy, False)
check(close(expb["qleft"], SIGMA * (1500.0 ** 4 - 900.0 ** 4), 1e-10, 1e-6),
      "two-zone black q = sigma(TL^4-TR^4)")
check(close(expb["qleft"], expl["qleft"], 1e-10, 1e-6)
      and close(expb["G"], expl["G"], 1e-10, 1e-6),
      "two-zone black matches legacy no-zone S2S")
check(close(summary(outb)["qLeft"], summary(outl)["qLeft"], 1e-10, 1e-6),
      "logged two-zone black qLeft matches legacy")
check(close(expb["net"][0], -expb["qleft"], 1e-8, 1e-6)
      and close(expb["net"][1], expb["qleft"], 1e-8, 1e-6),
      "two-zone black net flux exchange")

# ---------------- grey two-zone twin ----------------
grey = black.replace("zone0 { temperature 1500; emissivity 1.0; }",
                     "zone0 { temperature 1500; emissivity 0.8; }").replace(
                     "zone1 { temperature 900;  emissivity 1.0; }",
                     "zone1 { temperature 900;  emissivity 0.8; }")
expg, outg = arm("grey2", grey, True)
check(close(expg["qleft"], expb["qleft"] / 1.5, 1e-10, 1e-6),
      "grey eps=0.8 both reduces q by 1.5")
check(expg["qleft"] < expb["qleft"], "grey resistance lowers flux")

# ---------------- isothermal triple twin ----------------
iso = BASE.replace("temperature 1500;", "temperature 1000;").replace(
    "temperature 1000; emissivity 0.8;", "temperature 1000; emissivity 0.7;", 1).replace(
    "temperature 600;  emissivity 0.6;", "temperature 1000; emissivity 0.5;")
expi, outi = arm("iso", iso, True)
check(all(abs(q) <= 1e-9 for q in expi["gap"]), "isothermal gaps zero")
check(all(abs(q) <= 1e-9 for q in expi["net"]), "isothermal zone net zero")
check(close(expi["G"], 4.0 * SIGMA * 1000.0 ** 4, 1e-10, 1e-6),
      "isothermal G = 4 sigma T^4")

# ---------------- refusals ----------------
reject_cases = [
    ("model do", BASE.replace("model s2s;", "model do;", 1),
     "zones{} is only supported for model s2s"),
    ("one zone", re.sub(r"\s*zone1\s*\{[^}]*\}\s*zone2\s*\{[^}]*\}", "\n", BASE),
     "needs at least two zones"),
    ("missing T", BASE.replace("zone1 { temperature 1000; emissivity 0.8; }",
                               "zone1 { emissivity 0.8; }", 1),
     "needs temperature"),
    ("zero T", BASE.replace("zone1 { temperature 1000;", "zone1 { temperature 0;", 1),
     "temperature must be finite and positive"),
    ("eps zero", BASE.replace("emissivity 0.6;", "emissivity 0.0;", 1),
     "emissivity must be in (0, 1]"),
    ("eps >1", BASE.replace("emissivity 0.6;", "emissivity 1.2;", 1),
     "emissivity must be in (0, 1]"),
    ("unknown key", BASE.replace("emissivity 0.6;", "emissivity 0.6; area 2;", 1),
     "declares unknown key 'area'"),
]
for tag, tx, needle in reject_cases:
    check(tx != BASE, "refusal %s applied" % tag)
    rc, out = run(tx, "r_" + tag)
    check(rc != 0 and needle in out,
          "refusal %s rc=%d: %s" % (tag, rc, out[-200:]))

if fails:
    print("radiation zones FAILED %d of %d checks:" % (len(fails), ncheck))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)
print("radiation zones OK: %d checks -- gap/zone flux, cell q map, grey/black/"
      "isothermal twins, legacy parity, 7 refusals" % ncheck)
