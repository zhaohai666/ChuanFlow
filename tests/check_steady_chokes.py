#!/usr/bin/env python3
"""5.281: independent verification of the choke family and its critical
transition points.

Gas: the isentropic nozzle flux
    G = Cd A sqrt( 2 rho_up p_up k/(k-1) [r^(2/k) - r^((k+1)/k)] )
has its own maximum at r* = (2/(k+1))^(k/(k-1)) -- differentiating the
bracket gives 2 r^((1-k)/k) = k+1, the textbook 0.528 at k = 1.4 -- so
the transition point is p* = p_up r* and the flux pins at G(r*) below it.
Liquid: Bernoulli G = Cd A sqrt(2 rho (p_up - p_down)) until the throat
flashes; the transition point is p* = p_vap and the spendable differential
caps at (p_up - p_vap). Back pressure above the upstream pressure passes
nothing. Everything is re-derived from the case text alone; out-of-envelope
declarations are refused loudly.

usage: check_steady_chokes.py <pointExe> <case>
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
chokes_block = block_body(text, "chokes")
arms = {}
for name in top_names(chokes_block):
    body = block_body(chokes_block, name)
    arms[name] = {
        "gas": re.search(r"\bphase\s+(gas|liquid)\s*;", body).group(1) == "gas",
        "A": scalar(body, "area"),
        "Cd": scalar(body, "dischargeCoeff"),
        "p1": scalar(body, "upstreamPressure"),
        "p2": scalar(body, "downstreamPressure"),
        "rho": scalar(body, "rho"),
        "k": scalar(body, "kappa", 0.0),
        "pv": scalar(body, "vaporPressure", 0.0),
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
    r = parse_kv(line, "choke")
    if r:
        got[r["name"]] = r

check("all choke arms printed", len(got) == len(arms),
      f"got {len(got)} want {len(arms)}")

for name, a in arms.items():
    if name not in got:
        check(f"choke {name} printed", False)
        continue
    g = got[name]
    ratio = a["p2"] / a["p1"]
    if a["gas"]:
        rc = (2.0 / (a["k"] + 1.0)) ** (a["k"] / (a["k"] - 1.0))
        pstar = a["p1"] * rc
    else:
        pstar = a["pv"]
    if a["p2"] >= a["p1"]:
        m = 0.0
        choked = False
    elif a["gas"]:
        choked = ratio <= rc
        reff = rc if choked else ratio
        bracket = reff ** (2.0 / a["k"]) - reff ** ((a["k"] + 1.0) / a["k"])
        m = a["Cd"] * a["A"] * math.sqrt(
            2.0 * a["rho"] * a["p1"] * a["k"] / (a["k"] - 1.0) * bracket)
    else:
        choked = a["p2"] <= a["pv"]
        spent = a["p1"] - max(a["p2"], a["pv"])
        m = a["Cd"] * a["A"] * math.sqrt(2.0 * a["rho"] * spent)

    check(f"choke {name}: mass rate, critical point and choke state",
          near(g.get("m", -1), m)
          and near(g.get("ratio", -1), ratio)
          and near(g.get("pstar", -1), pstar)
          and g.get("choked", -1) == (1.0 if choked else 0.0),
          f"m got {g.get('m')} want {m}")

# Directional: the critical ratio is the bracket's own maximum.
k = arms["CK_GAS_SUB"]["k"]
rc = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
check("critical ratio: r* = (2/(k+1))^(k/(k-1)) is 0.528 at k = 1.4 and "
      "the printed pstar is p_up r*",
      abs(rc - 0.528282) < 1e-6
      and near(got["CK_GAS_SUB"].get("pstar", -1),
               arms["CK_GAS_SUB"]["p1"] * rc, 1e-9))
check("choked pin: CK_GAS_CRIT and CK_GAS_DEEP sit below p* and pass the "
      "identical mass rate",
      got["CK_GAS_CRIT"].get("choked") == 1.0
      and got["CK_GAS_DEEP"].get("choked") == 1.0
      and near(got["CK_GAS_CRIT"].get("m", -1),
               got["CK_GAS_DEEP"].get("m", -1), 1e-12)
      and got["CK_GAS_CRIT"].get("m", 0) > got["CK_GAS_SUB"].get("m", 0))
check("flashing pin: CK_FLASH is choked at p* = p_vap and passes more "
      "than the subcritical liquid arm",
      got["CK_FLASH"].get("choked") == 1.0
      and near(got["CK_FLASH"].get("pstar", -1), arms["CK_FLASH"]["pv"],
               1e-12)
      and got["CK_FLASH"].get("m", 0) > got["CK_LIQ"].get("m", 0))
check("backwards taps: CK_REV passes nothing and is not choked",
      got["CK_REV"].get("m", -1) == 0.0
      and got["CK_REV"].get("choked", -1) == 0.0)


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
      sub1(r"\bdischargeCoeff 0\.85;", "dischargeCoeff 1.2;", text),
      "discharge coefficient", "choke Cd above 1")
probe(POINT_EXE,
      sub1(r"\bkappa 1\.4;", "kappa 1.0;", text),
      "kappa", "choke gas arm with kappa 1")
probe(POINT_EXE,
      sub1(r"\bvaporPressure 1\.0e5;", "vaporPressure 5.0e6;", text),
      "vapour pressure", "choke liquid vapour pressure at p_up")
probe(POINT_EXE,
      sub1(r"\bdownstreamPressure 3\.0e6;", "downstreamPressure -1.0;", text),
      "non-negative", "choke negative downstream pressure")
probe(POINT_EXE,
      sub1(r"\barea 1\.0e-4;", "area 0;", text),
      "bore area", "choke zero area")


if fails:
    raise SystemExit(f"steadyChokes FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyChokes OK: {NCHECK[0]} checks passed -- isentropic critical "
      "ratio, flashing liquid pin, backwards taps, all refusals")
