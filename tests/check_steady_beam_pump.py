#!/usr/bin/env python3
"""5.278: independent verification of the beam pump.

The swept rate is Q_th = (pi/4) D^2 S N (N = strokesPerMinute / 60); the
elastic stretch is Hooke's delta = dp A_p L / (A_r E); the gas factor is
the polytropic re-compression of the free-gas charge,
    E_gas = 1 - phi (1 - (p_i / p_d)^(1/n));
the slip factor is 1 - q_slip / Q_th, q_slip = k_s dp. Each is an
independent multiplicative arm on the swept volume; a NO-LOAD arm sees
the differential the wrong way round and the whole sweep is delivered at
zero work; a STALLED arm stretches past the stroke and nothing leaves.
The checker re-derives every number from the case text alone, to 1e-9
relative, and refuses the out-of-envelope declarations loudly.

usage: check_steady_beam_pump.py <pointExe> <case>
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
beams_block = block_body(text, "beamPumps")
arms = {}
for name in top_names(beams_block):
    body = block_body(beams_block, name)
    arms[name] = {
        "D": scalar(body, "plungerDiameter"),
        "S": scalar(body, "strokeLength"),
        "N": scalar(body, "strokesPerMinute"),
        "d": scalar(body, "rodDiameter"),
        "L": scalar(body, "rodLength"),
        "E": scalar(body, "youngModulus"),
        "rho": scalar(body, "rho"),
        "pi": scalar(body, "intakePressure"),
        "pd": scalar(body, "dischargePressure"),
        "phi": scalar(body, "freeGasFraction", 0.0),
        "n": scalar(body, "gasExponent", 0.0),
        "ks": scalar(body, "slipPerPressure", 0.0),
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
    r = parse_kv(line, "beam")
    if r:
        got[r["name"]] = r

check("all beam arms printed", len(got) == len(arms),
      f"got {len(got)} want {len(arms)}")

for name, a in arms.items():
    if name not in got:
        check(f"beam {name} printed", False)
        continue
    g = got[name]
    D, S, N, d, L, E = a["D"], a["S"], a["N"], a["d"], a["L"], a["E"]
    rho, pi_, pd = a["rho"], a["pi"], a["pd"]
    phi, n, ks = a["phi"], a["n"], a["ks"]
    ap = 0.25 * math.pi * D * D
    ar = 0.25 * math.pi * d * d
    qth = ap * S * (N / 60.0)
    dp = pd - pi_
    if dp <= 0.0:
        state = "NO-LOAD"
        df, seev, ee, eg, es = 0.0, S, 1.0, 1.0, 1.0
        qsl, ev, q = 0.0, 1.0, qth
        power = 0.0
        dp_used = 0.0
    else:
        df = dp * ap * L / (ar * E)
        seev = max(S - df, 0.0)
        ee = seev / S
        eg = (1.0 - phi * (1.0 - (pi_ / pd) ** (1.0 / n))
              if phi > 0.0 else 1.0)
        qsl = ks * dp
        es = max(1.0 - qsl / qth, 0.0)
        ev = ee * eg * es
        q = qth * ev
        state = "STALLED" if q <= 0.0 else "PUMPING"
        power = q * dp
        dp_used = dp
    m = rho * q

    check(f"beam {name}: state, swept, stretch, factors and rate",
          g.get("state") == state
          and near(g.get("ap", -1), ap)
          and near(g.get("qth", -1), qth)
          and near(g.get("dp", -1), dp_used)
          and near(g.get("df", -1), df)
          and near(g.get("seev", -1), seev)
          and near(g.get("ee", -1), ee)
          and near(g.get("eg", -1), eg)
          and near(g.get("qsl", -1), qsl)
          and near(g.get("es", -1), es)
          and near(g.get("ev", -1), ev)
          and near(g.get("q", -1), q)
          and near(g.get("m", -1), m)
          and near(g.get("power", -1), power),
          f"q got {g.get('q')} want {q}")


# Directional: BP_ALL = product of the three factors on BP_BARE
def arm(name):
    return got[name]


a_bare = arm("BP_BARE")
a_gas = arm("BP_GAS")
a_slip = arm("BP_SLIP")
a_all = arm("BP_ALL")
check("directional: BP_GAS eg < 1, BP_SLIP es < 1, BP_ALL = bare * eg * es "
      "in the ratio sense",
      a_gas.get("eg", 1) < 1.0
      and a_slip.get("es", 1) < 1.0
      and near(a_all.get("ev", 0),
               a_bare.get("ee", 1) * a_gas.get("eg", 1) * a_slip.get("es", 1),
               1e-9))
check("directional: BP_IDLE is NO-LOAD with the full sweep and zero work",
      arm("BP_IDLE").get("state") == "NO-LOAD"
      and near(arm("BP_IDLE").get("q", -1), a_bare.get("qth", -1))
      and near(arm("BP_IDLE").get("power", -1), 0.0))
check("directional: BP_STALL is STALLED with zero net rate",
      arm("BP_STALL").get("state") == "STALLED"
      and near(arm("BP_STALL").get("q", -1), 0.0, 1e-12))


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
      sub1(r"\bfreeGasFraction 0\.3;", "freeGasFraction 1.2;", text),
      "free-gas fraction", "beam phi above 1")
probe(POINT_EXE,
      sub1(r"\bslipPerPressure 1\.0e-11;", "slipPerPressure -1.0;", text),
      "slip line", "beam negative slip")
probe(POINT_EXE,
      sub1(r"\bstrokesPerMinute 120;", "strokesPerMinute 0;", text),
      "stroke rate", "beam zero stroke rate")
probe(POINT_EXE,
      sub1(r"\bintakePressure 1\.0e7;", "intakePressure -1.0;", text),
      "absolute", "beam negative intake pressure")
probe(POINT_EXE,
      sub1(r"\bgasExponent 1\.4;", "", text),
      "gas exponent", "beam gas arm without exponent")
probe(POINT_EXE,
      sub1(r"\bplungerDiameter 0\.05;", "plungerDiameter 0;", text),
      "plunger diameter", "beam zero plunger diameter")
probe(POINT_EXE,
      sub1(r"\bgasExponent 1\.4;", "gasExponent -1.0;", text),
      "gas exponent", "beam negative gas exponent")


if fails:
    raise SystemExit(f"steadyBeamPump FAILED ({len(fails)}/{NCHECK[0]}): "
                     f"{fails}")
print(f"steadyBeamPump OK: {NCHECK[0]} checks passed -- swept displacement, "
      "three independent correction arms, NO-LOAD and STALLED dispositions, "
      "all refusals")
