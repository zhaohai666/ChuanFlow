#!/usr/bin/env python3
"""5.279: independent verification of the ESP and its affinity triple.

The rated-speed curve is the quadratic pinned at the declared BEP,
    H_rated(q) = H_so - (H_so - H_bep) (q / Q_bep)^2,
and the operating speed maps it by the affinity laws q' = r q, H' = r^2 H,
P' = r^3 P with r = n / n_rated:
    H(q; n) = r^2 H_rated(q / r).
The multiphase arm prices the head on the homogeneous mixture density
    rho_mix = rho_L (1 - GVF) + rho_G GVF,
so dp = rho_mix g H, hydraulic power = dp q, shaft power = / eta_bep.
The BEP at speed reads (r Q_bep, r^2 H_bep) and its shaft power is
r^3 of the rated BEP shaft power -- the triple the directional checks
lock. Everything is re-derived from the case text alone; out-of-envelope
declarations are refused loudly.

usage: check_steady_esp_pump.py <pointExe> <case>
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
G = 9.80665

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-9, atol=1e-12):
    return abs(got - want) <= rtol * abs(want) + atol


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
    raise SystemExit("case: unbalanced block")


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
esps_block = block_body(text, "espPumps")
arms = {}
for name in top_names(esps_block):
    body = block_body(esps_block, name)
    arms[name] = {
        "n0": scalar(body, "ratedSpeed"),
        "n": scalar(body, "operatingSpeed"),
        "qb": scalar(body, "bepFlow"),
        "hb": scalar(body, "bepHead"),
        "hso": scalar(body, "shutoffHead"),
        "eta": scalar(body, "bepEfficiency"),
        "q": scalar(body, "operatingFlow"),
        "gvf": scalar(body, "gvf", 0.0),
        "rhoL": scalar(body, "rhoL"),
        "rhoG": scalar(body, "rhoG", 0.0),
    }

proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
if proc.returncode != 0:
    raise SystemExit(f"point exe failed rc={proc.returncode}\n"
                     f"{proc.stdout}\n{proc.stderr}")


def parse_kv(line, prefix):
    tok = line.replace("[chflow]", "").split()
    if not tok or tok[0] != prefix:
        return None
    d = {"name": tok[1]}
    for a, b in zip(tok[2::2], tok[3::2]):
        try:
            d[a] = float(b)
        except ValueError:
            d[a] = b
    return d


got = {}
for line in proc.stdout.splitlines():
    r = parse_kv(line, "esp")
    if r:
        got[r["name"]] = r

check("all esp arms printed", len(got) == len(arms),
      f"got {len(got)} want {len(arms)}")

for name, a in arms.items():
    if name not in got:
        check(f"esp {name} printed", False)
        continue
    g = got[name]
    r = a["n"] / a["n0"]
    x = a["q"] / r / a["qb"]
    h = r * r * (a["hso"] - (a["hso"] - a["hb"]) * x * x)
    rhom = a["rhoL"] * (1.0 - a["gvf"]) + a["rhoG"] * a["gvf"]
    dp = rhom * G * h
    ph = dp * a["q"]
    ps = ph / a["eta"]
    qb = r * a["qb"]
    hb = r * r * a["hb"]
    pbr = rhom * G * a["qb"] * a["hb"] / a["eta"]
    pb = r * r * r * pbr

    check(f"esp {name}: BEP-anchored curve, affinity map, mixture dp and "
          "powers",
          near(g.get("r", -1), r)
          and near(g.get("h", -1), h)
          and near(g.get("rhom", -1), rhom)
          and near(g.get("dp", -1), dp)
          and near(g.get("ph", -1), ph)
          and near(g.get("ps", -1), ps)
          and near(g.get("qb", -1), qb)
          and near(g.get("hb", -1), hb)
          and near(g.get("pb", -1), pb)
          and near(g.get("pbr", -1), pbr),
          f"h got {g.get('h')} want {h}")

# Directional: the affinity triple on ESP_FAST (r = 1.25 on the BEP).
fast = got["ESP_FAST"]
rated = got["ESP_RATED"]
check("affinity triple: at r = 1.25 the BEP moves to 1.25 x flow, "
      "1.5625 x head and 1.953125 x shaft power",
      near(fast.get("qb", -1), 1.25 * rated.get("qb", -1), 1e-12)
      and near(fast.get("hb", -1), 1.5625 * rated.get("hb", -1), 1e-12)
      and near(fast.get("pb", -1), 1.953125 * rated.get("pb", -1), 1e-12))
check("affinity: the duty point on the BEP at speed reads the BEP head "
      "and the BEP power ratio is exactly the cube of the speed ratio",
      near(fast.get("h", -1), fast.get("hb", -1), 1e-12)
      and near(fast.get("pb", -1) / fast.get("pbr", -1),
               fast.get("r", 0) ** 3, 1e-12))
check("shutoff: ESP_ZERO at zero flow reads r^2 H_so, the highest head "
      "on the curve",
      near(got["ESP_ZERO"].get("h", -1), got["ESP_ZERO"].get("r", 1) ** 2
           * arms["ESP_ZERO"]["hso"], 1e-12)
      and got["ESP_ZERO"].get("ph", -1) == 0.0)
check("multiphase: ESP_GAS prices the same head on the mixture density "
      "and its dp falls below the liquid-only dp",
      near(got["ESP_GAS"].get("rhom", -1), 0.6 * 900.0 + 0.4 * 120.0)
      and got["ESP_GAS"].get("dp", 0) < rated.get("dp", 0)
      and near(got["ESP_GAS"].get("h", -1), rated.get("h", -1), 1e-12))


# Rejections
def probe(exe, case_text, needle, label):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "probe.dict")
        open(path, "w").write(case_text)
        rr = subprocess.run([exe, path], capture_output=True, text=True)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {label}", ok, f"needle '{needle}'")


def sub1(pattern, repl, src):
    out = re.sub(pattern, repl, src, count=1)
    if out == src:
        raise SystemExit(f"probe did not mutate the case: {pattern}")
    return out


probe(POINT_EXE,
      sub1(r"\bbepEfficiency 0\.6;", "bepEfficiency 1.5;", text),
      "efficiency", "esp eta above 1")
probe(POINT_EXE,
      sub1(r"\bbepEfficiency 0\.6;", "bepEfficiency 0.0;", text),
      "efficiency", "esp eta zero")
probe(POINT_EXE,
      sub1(r"\bshutoffHead 1800;", "shutoffHead 1000;", text),
      "shutoff head", "esp shutoff below BEP head")
probe(POINT_EXE,
      sub1(r"\boperatingSpeed 1800;", "operatingSpeed 0;", text),
      "operating speed", "esp zero operating speed")
probe(POINT_EXE,
      sub1(r"\boperatingFlow 0\.002;", "operatingFlow -1.0;", text),
      "non-negative", "esp negative operating flow")
probe(POINT_EXE,
      sub1(r"\bgvf 0\.4;", "gvf 1.0;", text),
      "GVF", "esp GVF at 1")
probe(POINT_EXE,
      sub1(r"\brhoG 120;", "", text),
      "gas density", "esp gas arm without gas density")


if fails:
    raise SystemExit(f"steadyEspPump FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyEspPump OK: {NCHECK[0]} checks passed -- BEP-anchored curve, "
      "affinity triple, homogeneous mixture pricing, all refusals")
