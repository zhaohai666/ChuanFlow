#!/usr/bin/env python3
"""5.280: independent verification of the reciprocating compressor.

The swept volume is geometry: V_sw = (pi/4) B^2 S per cylinder, and the
swept rate is V_sw x cylinders x rpm / 60. The clearance fraction C
charges it the volumetric efficiency of the textbook indicator diagram,
    eta_v = 1 - C (PR^(1/n) - 1),
so the suction rate is eta_v x sweptRate, the mass rate carries the
ideal-gas suction density p_s / (R_spec T_s), the discharge temperature
is the passive T_s PR^((n-1)/n) (T_s at the n = 1 isothermal limit) and
the indicated work per unit mass is the enthalpy integral
    w = n/(n-1) R_spec T_s (PR^((n-1)/n) - 1),
with the isothermal limit w = R_spec T_s ln PR at n = 1. eta_v <= 0 is
NO-DELIVERY. Every number is re-derived from the case text alone;
out-of-envelope declarations are refused loudly.

usage: check_steady_recip_compressor.py <pointExe> <case>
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
recips_block = block_body(text, "recipCompressors")
arms = {}
for name in top_names(recips_block):
    body = block_body(recips_block, name)
    arms[name] = {
        "B": scalar(body, "bore"),
        "S": scalar(body, "stroke"),
        "rpm": scalar(body, "speedPerMinute"),
        "cyl": scalar(body, "cylinders", 1.0),
        "C": scalar(body, "clearanceFraction", 0.0),
        "n": scalar(body, "exponent"),
        "R": scalar(body, "specificGasConstant"),
        "p1": scalar(body, "suctionPressure"),
        "T1": scalar(body, "suctionTemperature"),
        "p2": scalar(body, "dischargePressure"),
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
    r = parse_kv(line, "recip")
    if r:
        got[r["name"]] = r

check("all recip arms printed", len(got) == len(arms),
      f"got {len(got)} want {len(arms)}")

for name, a in arms.items():
    if name not in got:
        check(f"recip {name} printed", False)
        continue
    g = got[name]
    pr = a["p2"] / a["p1"]
    vsw = 0.25 * math.pi * a["B"] * a["B"] * a["S"]
    qswept = vsw * a["cyl"] * a["rpm"] / 60.0
    ev = 1.0 - a["C"] * (pr ** (1.0 / a["n"]) - 1.0)
    if ev <= 0.0:
        state = "NO-DELIVERY"
        ev = 0.0
        q = m = w = power = 0.0
        t2 = a["T1"]
    else:
        state = "PUMPING"
        q = ev * qswept
        m = a["p1"] * q / (a["R"] * a["T1"])
        if a["n"] == 1.0:
            t2 = a["T1"]
            w = a["R"] * a["T1"] * math.log(pr)
        else:
            ex = (a["n"] - 1.0) / a["n"]
            t2 = a["T1"] * pr ** ex
            w = a["R"] * a["T1"] / ex * (pr ** ex - 1.0)
        power = m * w

    check(f"recip {name}: PR, eta_v, sweep, suction rate, mass, T2, work "
          "and power",
          g.get("state") == state
          and near(g.get("pr", -1), pr)
          and near(g.get("qswept", -1), qswept)
          and near(g.get("ev", -1), ev)
          and near(g.get("q", -1), q)
          and near(g.get("m", -1), m)
          and near(g.get("t2", -1), t2)
          and near(g.get("w", -1), w)
          and near(g.get("power", -1), power),
          f"ev got {g.get('ev')} want {ev}")

# Directional: the clearance costs volume, nothing else.
check("directional: C = 0 delivers the whole sweep; C = 0.1 delivers "
      "eta_v of it at the same PR",
      near(got["RC_BARE"].get("ev", -1), 1.0, 1e-12)
      and near(got["RC_BARE"].get("q", -1), got["RC_BARE"].get("qswept", -1),
               1e-12)
      and got["RC_CLEAR"].get("q", 0) < got["RC_BARE"].get("q", 0)
      and near(got["RC_CLEAR"].get("ev", -1),
               1.0 - 0.1 * (4.0 ** (1.0 / 1.3) - 1.0), 1e-12))
check("directional: RC_NODEL delivers nothing but still sweeps",
      got["RC_NODEL"].get("state") == "NO-DELIVERY"
      and got["RC_NODEL"].get("m", -1) == 0.0
      and got["RC_NODEL"].get("power", -1) == 0.0
      and got["RC_NODEL"].get("qswept", 0) > 0.0)
check("isothermal limit: n = 1 discharges at suction temperature with "
      "w = R T ln PR",
      near(got["RC_ISO"].get("t2", -1), arms["RC_ISO"]["T1"], 1e-12)
      and near(got["RC_ISO"].get("w", -1),
               arms["RC_ISO"]["R"] * arms["RC_ISO"]["T1"] * math.log(4.0)))
check("unity ratio: PR = 1 costs no work and loses no volumetric "
      "efficiency",
      near(got["RC_UNIT"].get("ev", -1), 1.0, 1e-12)
      and near(got["RC_UNIT"].get("power", -1), 0.0, 1e-12)
      and near(got["RC_UNIT"].get("w", -1), 0.0, 1e-12))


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
      sub1(r"\bclearanceFraction 0\.0;", "clearanceFraction 1.0;", text),
      "clearance fraction", "recip C at 1")
probe(POINT_EXE,
      sub1(r"\bexponent 1\.3;", "exponent 0;", text),
      "exponent", "recip zero exponent")
probe(POINT_EXE,
      sub1(r"\bdischargePressure 2\.0e6;", "dischargePressure 4.0e5;", text),
      "at or above", "recip discharge below suction")
probe(POINT_EXE,
      sub1(r"\bbore 0\.2;", "bore 0;", text),
      "bore", "recip zero bore")
probe(POINT_EXE,
      sub1(r"\bspeedPerMinute 300;", "speedPerMinute 0;", text),
      "crank speed", "recip zero rpm")
probe(POINT_EXE,
      sub1(r"\bcylinders 2;", "cylinders 0.5;", text),
      "cylinder count", "recip fewer than one cylinder")


if fails:
    raise SystemExit(f"steadyRecipCompressor FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyRecipCompressor OK: {NCHECK[0]} checks passed -- swept "
      "kinematics, clearance volumetric efficiency, isothermal limit, "
      "NO-DELIVERY, all refusals")
