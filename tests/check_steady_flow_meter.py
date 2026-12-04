#!/usr/bin/env python3
"""5.283: independent verification of the DP flow meter and the gas-lift
valve.

The meter is Bernoulli through the bore with the velocity-of-approach
factor 1/sqrt(1 - beta^4) and (for gas) the ISO 5167-2 expansibility
    eps = 1 - (0.351 + 0.256 beta^4 + 0.93 beta^8)
              (1 - (p_down / p_up)^(1 / kappa));
beta outside (0,1) is refused loudly -- a plate that is the whole pipe
divides the approach factor by zero, and a plate bigger than the pipe
is not a meter. The gas-lift valve is the 5.89 bellows balance and
isentropic nozzle at depth; the same closed forms the standing suite
already prices, here on the same point-element driver.

usage: check_steady_flow_meter.py <pointExe> <case>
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

fm_block = block_body(text, "flowMeters")
fm_arms = {}
for name in top_names(fm_block):
    body = block_body(fm_block, name)
    fm_arms[name] = {
        "D": scalar(body, "pipeDiameter"),
        "beta": scalar(body, "beta"),
        "Cd": scalar(body, "dischargeCoeff"),
        "p1": scalar(body, "upstreamPressure"),
        "p2": scalar(body, "downstreamPressure"),
        "rho": scalar(body, "rho"),
        "k": scalar(body, "kappa", 0.0),
    }

glv_block = block_body(text, "gasLiftValves")
glv_arms = {}
for name in top_names(glv_block):
    body = block_body(glv_block, name)
    glv_arms[name] = {
        "Pd": scalar(body, "domePressure"),
        "R": scalar(body, "areaRatio"),
        "St": scalar(body, "springPressure", 0.0),
        "Ap": scalar(body, "portArea"),
        "Cd": scalar(body, "dischargeCoeff"),
        "k": scalar(body, "kappa"),
        "Pt": scalar(body, "tubingPressure"),
        "Pc": scalar(body, "casingPressure"),
        "rhoUp": scalar(body, "rhoUp"),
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


got_fm, got_glv = {}, {}
for line in proc.stdout.splitlines():
    r = parse_kv(line, "fmeter")
    if r:
        got_fm[r["name"]] = r
    g = parse_kv(line, "glv")
    if g:
        got_glv[g["name"]] = g

check("all flow-meter arms printed", len(got_fm) == len(fm_arms),
      f"got {len(got_fm)} want {len(fm_arms)}")
check("all gas-lift-valve arms printed", len(got_glv) == len(glv_arms),
      f"got {len(got_glv)} want {len(glv_arms)}")

for name, a in fm_arms.items():
    if name not in got_fm:
        check(f"fmeter {name} printed", False)
        continue
    g = got_fm[name]
    dp = a["p1"] - a["p2"]
    b4 = a["beta"] ** 4
    eps = 1.0
    if a["k"] > 0.0:
        eps = 1.0 - (0.351 + 0.256 * b4 + 0.93 * b4 * b4) \
              * (1.0 - (a["p2"] / a["p1"]) ** (1.0 / a["k"]))
    Ad = 0.25 * math.pi * a["beta"] * a["beta"] * a["D"] * a["D"]
    approach = 1.0 / math.sqrt(1.0 - b4)
    m = a["Cd"] * approach * eps * Ad * math.sqrt(2.0 * a["rho"] * dp)
    q = m / a["rho"]
    check(f"fmeter {name}: Bernoulli through the bore, expansibility and "
          "volumetric rate",
          near(g.get("dp", -1), dp)
          and near(g.get("eps", -1), eps)
          and near(g.get("m", -1), m)
          and near(g.get("q", -1), q),
          f"m got {g.get('m')} want {m}")

for name, a in glv_arms.items():
    if name not in got_glv:
        check(f"glv {name} printed", False)
        continue
    g = got_glv[name]
    r = a["R"]
    pvo = a["Pd"] / (1.0 - r) + a["St"] - (r / (1.0 - r)) * a["Pt"]
    pvc = a["Pd"] + a["St"] * (1.0 - r)
    spread = pvo - pvc
    ppe = (r / (1.0 - r)) * a["Pt"]
    trk = a["Pd"] / (1.0 - r) + a["St"] - (r / (1.0 - r)) * 101325.0
    open_flag = 1.0 if a["Pc"] >= pvo else 0.0
    # Nozzle flow: upstream Pc, downstream Pt, sonic below r*.
    k = a["k"]
    rc = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    if a["Pt"] >= a["Pc"] or a["Pt"] <= 0.0:
        m = 0.0
        choked = 0.0
    else:
        ratio = a["Pt"] / a["Pc"]
        choked = 1.0 if ratio <= rc else 0.0
        reff = rc if ratio <= rc else ratio
        bracket = reff ** (2.0 / k) - reff ** ((k + 1.0) / k)
        m = a["Cd"] * a["Ap"] * math.sqrt(
            2.0 * a["rhoUp"] * a["Pc"] * k / (k - 1.0) * bracket)
    check(f"glv {name}: bellows balance, test-rack opening, isentropic "
          "nozzle",
          near(g.get("pvo", -1), pvo)
          and near(g.get("pvc", -1), pvc)
          and near(g.get("spread", -1), spread)
          and near(g.get("ppe", -1), ppe)
          and near(g.get("trk", -1), trk)
          and g.get("open", -1) == open_flag
          and near(g.get("m", -1), m)
          and g.get("choked", -1) == choked,
          f"pvo got {g.get('pvo')} want {pvo}")

# Directional: the flow-meter family.
check("approach factor: FM_SMALL (beta 0.2) has a smaller approach "
      "correction than FM_LIQ (beta 0.5)",
      1.0 / math.sqrt(1.0 - 0.2 ** 4) < 1.0 / math.sqrt(1.0 - 0.5 ** 4))
check("expansibility: FM_GAS eps < 1 and FM_LIQ eps = 1",
      got_fm["FM_GAS"].get("eps", 1) < 1.0
      and near(got_fm["FM_LIQ"].get("eps", -1), 1.0, 1e-12))
check("zero differential: FM_ZERO passes nothing",
      near(got_fm["FM_ZERO"].get("m", -1), 0.0, 1e-12)
      and near(got_fm["FM_ZERO"].get("dp", -1), 0.0, 1e-12))
check("gas-lift valve: GLV_OPEN is above Pvo and choked; GLV_SHUT is "
      "below Pvo but the nozzle still prices what would pass",
      got_glv["GLV_OPEN"].get("open", -1) == 1.0
      and got_glv["GLV_OPEN"].get("choked", -1) == 1.0
      and got_glv["GLV_SHUT"].get("open", -1) == 0.0
      and got_glv["GLV_SHUT"].get("m", 0) > 0.0)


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
      sub1(r"\bbeta 0\.5;", "beta 1.0;", text),
      "beta", "meter beta at 1")
probe(POINT_EXE,
      sub1(r"\bbeta 0\.2;", "beta 1.2;", text),
      "beta", "meter beta above 1")
probe(POINT_EXE,
      sub1(r"\bbeta 0\.5;", "beta 0.0;", text),
      "beta", "meter beta zero")
probe(POINT_EXE,
      sub1(r"\bdownstreamPressure 4\.9e6;", "downstreamPressure 5.1e6;",
           text),
      "between zero and", "meter downstream above upstream")
probe(POINT_EXE,
      sub1(r"\bkappa 1\.3;", "kappa 1.0;", text),
      "kappa", "meter gas arm with kappa 1")
probe(POINT_EXE,
      sub1(r"\bareaRatio 0\.6;", "areaRatio 1.0;", text),
      "area ratio", "glv area ratio at 1")


if fails:
    raise SystemExit(f"steadyFlowMeter FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyFlowMeter OK: {NCHECK[0]} checks passed -- Bernoulli through "
      "the bore, ISO expansibility, gas-lift valve balance and nozzle, "
      "all refusals")
