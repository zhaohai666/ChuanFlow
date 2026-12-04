#!/usr/bin/env python3
"""5.282: independent verification of the ICD/AICD and the perforation set.

The ICD drop is the superposition dp = a q + b' q^2 and it inverts in
closed form -- the positive root q = (-a + sqrt(a^2 + 4 b' dp)) / (2 b'),
with q = dp / a when b' = 0 -- so the printed resid (the forward law at
the inverted rate minus the declared drop) must close to round-off. The
AICD arm multiplies b by the gas factor above the switch GVF. The
perforation set is pure Bernoulli over the open-hole area
A = n (pi/4) d^2: dp = rho q^2 / (2 (Cd A)^2), inverted as
q = Cd A sqrt(2 dp / rho). Everything is re-derived from the case text
alone; out-of-envelope declarations are refused loudly.

usage: check_steady_icd_perforation.py <pointExe> <case>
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

icds_block = block_body(text, "icds")
icd_arms = {}
for name in top_names(icds_block):
    body = block_body(icds_block, name)
    icd_arms[name] = {
        "a": scalar(body, "linearCoeff", 0.0),
        "b": scalar(body, "quadraticCoeff", 0.0),
        "sw": scalar(body, "gasSwitchGvf", 0.0),
        "f": scalar(body, "gasQuadraticFactor", 1.0),
        "gvf": scalar(body, "flowingGvf", 0.0),
        "q": scalar(body, "rate", 0.0),
        "dp": scalar(body, "pressureDrop", 0.0),
    }

perfs_block = block_body(text, "perforations")
perf_arms = {}
for name in top_names(perfs_block):
    body = block_body(perfs_block, name)
    perf_arms[name] = {
        "d": scalar(body, "holeDiameter"),
        "nn": scalar(body, "holeCount"),
        "Cd": scalar(body, "dischargeCoeff"),
        "rho": scalar(body, "rho"),
        "q": scalar(body, "rate", 0.0),
        "dp": scalar(body, "pressureDrop", 0.0),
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


got_icd, got_perf = {}, {}
for line in proc.stdout.splitlines():
    r = parse_kv(line, "icd")
    if r:
        got_icd[r["name"]] = r
    p = parse_kv(line, "perf")
    if p:
        got_perf[p["name"]] = p

check("all icd arms printed", len(got_icd) == len(icd_arms),
      f"got {len(got_icd)} want {len(icd_arms)}")
check("all perforation arms printed", len(got_perf) == len(perf_arms),
      f"got {len(got_perf)} want {len(perf_arms)}")

for name, a in icd_arms.items():
    if name not in got_icd:
        check(f"icd {name} printed", False)
        continue
    g = got_icd[name]
    b = a["b"] * a["f"] if (a["sw"] > 0.0 and a["gvf"] > a["sw"]) else a["b"]
    if a["q"] > 0.0:
        dp = a["a"] * a["q"] + b * a["q"] * a["q"]
        q = 0.0
        resid = 0.0
    else:
        if b > 0.0:
            q = (-a["a"] + math.sqrt(a["a"] * a["a"] + 4.0 * b * a["dp"])) \
                / (2.0 * b)
        else:
            q = a["dp"] / a["a"]
        dp = 0.0
        resid = a["a"] * q + b * q * q - a["dp"]
    check(f"icd {name}: superposition law, closed-form inversion and "
          "round-trip closure",
          near(g.get("b", -1), b)
          and near(g.get("dp", -1), dp)
          and near(g.get("q", -1), q)
          and abs(g.get("resid", 1e9)) <= 1e-9 * max(a["dp"], 1.0) + 1e-12,
          f"q got {g.get('q')} want {q}")

for name, a in perf_arms.items():
    if name not in got_perf:
        check(f"perf {name} printed", False)
        continue
    g = got_perf[name]
    area = a["nn"] * 0.25 * math.pi * a["d"] * a["d"]
    ca = a["Cd"] * area
    if a["q"] > 0.0:
        dp = a["rho"] * a["q"] * a["q"] / (2.0 * ca * ca)
        q = 0.0
        resid = 0.0
    else:
        q = ca * math.sqrt(2.0 * a["dp"] / a["rho"])
        dp = 0.0
        resid = a["rho"] * q * q / (2.0 * ca * ca) - a["dp"]
    check(f"perf {name}: Bernoulli over the open-hole area, inversion and "
          "closure",
          near(g.get("a", -1), area)
          and near(g.get("dp", -1), dp)
          and near(g.get("q", -1), q)
          and abs(g.get("resid", 1e9)) <= 1e-9 * max(a["dp"], 1.0) + 1e-12,
          f"a got {g.get('a')} want {area}")

# Directional: the AICD arm restricts only above the switch.
check("AICD: the switched arm pays b' = 5b and passes less than the "
      "unswitched arm at the same drop",
      near(got_icd["AICD_ON"].get("b", -1), 5.0 * icd_arms["AICD_ON"]["b"],
           1e-12)
      and got_icd["AICD_ON"].get("q", 0) < got_icd["AICD_OFF"].get("q", 0))
check("AICD: below the switch the device is the plain ICD -- same b, same "
      "rate",
      near(got_icd["AICD_OFF"].get("b", -1), icd_arms["AICD_OFF"]["b"],
           1e-12)
      and near(got_icd["AICD_OFF"].get("q", -1), got_icd["ICD_MIX"].get("q", -1),
               1e-12))

# Round-trip: PERF_INV's rate must reproduce PERF_FWD's drop.
q_inv = got_perf["PERF_INV"].get("q", -1)
a_perf = perf_arms["PERF_FWD"]
area = a_perf["nn"] * 0.25 * math.pi * a_perf["d"] * a_perf["d"]
ca = a_perf["Cd"] * area
dp_back = a_perf["rho"] * q_inv * q_inv / (2.0 * ca * ca)
check("perforation: the inverted rate re-prices the declared drop",
      near(dp_back, perf_arms["PERF_INV"]["dp"], 1e-9))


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
      sub1(r"\blinearCoeff 2\.0e8; rate 1\.0e-4;",
           "linearCoeff 2.0e8; quadraticCoeff 0.0; rate 1.0e-4; "
           "pressureDrop 1.0e4;", text),
      "two duties", "icd rate and drop together")
probe(POINT_EXE,
      sub1(r"\bquadraticCoeff 5\.0e9;", "", text),
      "control device", "icd with no arms")
probe(POINT_EXE,
      sub1(r"\bflowingGvf 0\.8;", "flowingGvf 1.5;", text),
      "GVF", "icd flowing GVF above 1")
probe(POINT_EXE,
      sub1(r"\bgasSwitchGvf 0\.5;", "gasSwitchGvf 1.5;", text),
      "switch GVF", "icd switch above 1")
probe(POINT_EXE,
      sub1(r"\brate 5\.0e-4;", "rate 5.0e-4; pressureDrop 1.0e3;", text),
      "two duties", "perf rate and drop together")
probe(POINT_EXE,
      sub1(r"\bdischargeCoeff 0\.6;", "dischargeCoeff 1.5;", text),
      "discharge coefficient", "perf Cd above 1")
probe(POINT_EXE,
      sub1(r"\bholeCount 12;", "holeCount 0;", text),
      "at least one hole", "perf zero holes")


if fails:
    raise SystemExit(f"steadyIcdPerforation FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyIcdPerforation OK: {NCHECK[0]} checks passed -- linear+quadratic "
      "superposition with closed-form inversion, AICD selectivity, "
      "perforation Bernoulli, all refusals")
