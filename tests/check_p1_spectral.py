#!/usr/bin/env python3
"""5.687 (P2): non-grey spectral P1 radiation on the 1D two-band slab.

Each band b obeys gamma_b G_b'' - kappa_b G_b + 4 kappa_b sigma T_m^4 f_b = 0
with G_b(0) = f_b 4 sigma T_L^4, G_b(L) = f_b 4 sigma T_R^4 and
m_b^2 = 3 beta_b kappa_b. The total G is sum_b G_b; every number is rebuilt
here from the case file. Also probes fraction-sum / missing-key refusals.

usage: check_p1_spectral.py <solver-binary> <case.dict>
"""
import math, os, re, subprocess, sys
SIGMA = 5.670374419e-8
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
def check(cond, msg):
    if not cond: fails.append(msg)
def scalar(txt, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", txt)
    if not m:
        if default is not None: return default
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))
def block(txt, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", txt)
    if not m: raise RuntimeError("no block " + name)
    start = m.end() - 1; depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{": depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0: return txt[start+1:j]
    raise RuntimeError("unbalanced " + name)
def vec(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(\s*(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")\s*\)", txt)
    return tuple(float(m.group(i)) for i in (1,2,3))
BINARY, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
rad = block(BASE, "radiation")
Tm = scalar(rad, "mediumTemperature")
bands_txt = block(rad, "bands")
bands = []
for k in re.findall(r"\bband\d+\s*\{", bands_txt):
    name = k.split()[0].rstrip("{")
    sb = block(bands_txt, name)
    bands.append((scalar(sb, "absorption"), scalar(sb, "scattering", 0.0), scalar(sb, "fraction")))
blk = block(BASE, "block")
mn = vec(blk, "min"); mx = vec(blk, "max"); nc = vec(blk, "cells")
L = mx[0] - mn[0]; N = int(nc[0]); dx = L / N
pat = block(BASE, "patches")
TL = scalar(block(pat, "left"), "wallTemperature"); TR = scalar(block(pat, "right"), "wallTemperature")
def analytic(x):
    G = 0.0
    for ka, ks, f in bands:
        gamma = 1.0 / (3.0 * (ka + ks)); mm = math.sqrt(ka / gamma)
        Gm = f * 4 * SIGMA * Tm**4
        G0 = f * 4 * SIGMA * TL**4; GL = f * 4 * SIGMA * TR**4
        C1 = G0 - Gm; C2 = (GL - Gm - C1 * math.cosh(mm * L)) / math.sinh(mm * L)
        G += Gm + C1 * math.cosh(mm * x) + C2 * math.sinh(mm * x)
    return G
r = subprocess.run([BINARY, CASE], capture_output=True, text=True)
check(r.returncode == 0, "solver returned %d: %s" % (r.returncode, (r.stdout+r.stderr)[-400:]))
out = r.stdout
cells = {}
for line in out.splitlines():
    m = re.search(r"p1 cell (\d+): G (" + NUM + r")", line)
    if m: cells[int(m.group(1))] = float(m.group(2))
bal = re.search(r"p1 balance: volumeSource (" + NUM + r") boundaryFlux (" + NUM + r") sum (" + NUM + r")", out)
check(len(cells) == N, "expected %d cells" % N)
check(bal is not None, "no balance line")
if bal:
    v, s, b = map(float, bal.groups())
    check(abs(b) <= 1e-6 * max(abs(v), abs(s), 1.0), "balance not closed: %g" % b)
jump = abs(4*SIGMA*TL**4 - 4*SIGMA*TR**4)
worst = 0.0
for i in sorted(cells):
    xc = mn[0] + (i + 0.5) * dx
    err = abs(cells[i] - analytic(xc)); worst = max(worst, err)
    check(err <= 3e-3 * jump, "cell %d G %g != analytic %g" % (i, cells[i], analytic(xc)))
wall = {m.group(1): float(m.group(3)) for m in [re.search(r"p1 wall (\w+): T (" + NUM + r") K -> G (" + NUM + r")", l) for l in out.splitlines()] if m}
check(abs(wall.get("left", 0) - 4*SIGMA*TL**4) <= 1e-9*4*SIGMA*TL**4, "left wall total G wrong")
check(abs(wall.get("right", 0) - 4*SIGMA*TR**4) <= 1e-9*4*SIGMA*TR**4, "right wall total G wrong")
# refusals
import tempfile
with tempfile.TemporaryDirectory() as td:
    def refuse(txt, needle):
        p = os.path.join(td, "bad.dict"); open(p, "w").write(txt)
        q = subprocess.run([BINARY, p], capture_output=True, text=True)
        check(q.returncode != 0 and needle in q.stdout+q.stderr, "refuse %s failed" % needle)
    refuse(BASE.replace("fraction 0.60;", "fraction 0.50;"), "sum to 1")
    refuse(BASE.replace("band0 { absorption 2.0;", "band0 { bogus 1; absorption 2.0;"), "unknown key")
    refuse(BASE.replace("band1 { absorption 0.5;", "band1 {"), "needs absorption")
if fails:
    print("FAIL", len(fails)); [print(" -", f) for f in fails]; sys.exit(1)
print("PASS spectral P1: %d cells, %d bands, worst O(dx^2) err %.3e, balance %.3e, 3 refusals" % (N, len(bands), worst, float(bal.group(3)) if bal else 0.0))
