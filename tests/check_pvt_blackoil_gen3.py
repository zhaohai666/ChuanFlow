#!/usr/bin/env python3
"""5.315 (D7): independent verification of black-oil table generation 3.

blackOilGen3{} builds a table from the vendor's black-oil generation arms; every cell is
re-derived here with math.log10/pow/exp at 1e-12:

  ElSharkawy Rs (API>30):  Rs = gg^0.04439 p^0.94776 API^1.1394 10^(0.0008392 T-2.188)
  ElSharkawy Rs (API<=30): Rs = gg p^1.18026 10^(0.4636 API/T - 1.2179)
  ElSharkawy pb:           exact inverse pair (1/0.94776, 1/1.18026)
  ElSharkawy Bob:          1 + 4.0428e-4 Rs + 6.3802e-4 (T-60) + 7.8e-6 Rs (T-60) gg/API
  ElSharkawy muod:         10^(10^(2.16924 - 0.68875 log10 T - 0.02525 API)) - 1
  ElSharkawy muos:         1241.932 (Rs+641.026)^-1.1241 muod^(1768.841 (Rs+1180.335)^-1.06622)
  Hossain muod:            10^(22.13766-0.71523 API) T^(0.269024 API-8.268047)
  Hossain muos:            [(1.58031e-6 Rs-1.718831e-3)Rs+1] muod^[(3.47559e-6 Rs-2.052461e-3)Rs+1]
  Hossain muou:            X + (p-pb) 0.004481 (0.555955 X^1.068099 - 0.527737 X^1.063547)
  Bergman muou:            X exp{[6.5698e-7 L^2 - 1.48211e-5 L + 2.27877e-4](p-pb)^(0.873204+0.0224623 L)}, L=ln X
  Kartoatmodjo muod:       1.6e9 T^-2.8177 (log10 API)^(5.7526 log10 T - 26.9718)
  Egbogah muod:            10^(10^e)-1, e=389.45/(131.5+API)-1.7095+(138.585/(131.5+API)-1.2943)log10(max(T-32,1)*5/9)
  Labedi pb:               21.38 [(Rs/gg)^0.83 10^(0.00091 T-0.0125 API)]^0.9653
  Labedi muod:             1.6749428760264382e9 / (API^4.7013 T^0.6739)

Physical anchors: the ElSharkawy Rs<->pb round-trip; Rs(p) monotone
non-decreasing (clamped at the declared bubble GOR above pb); Bob > 1;
saturated viscosity below dead oil; undersaturated viscosity equal to the
saturated value at/below pb and strictly above it beyond. The block is
opt-in (twin byte-identical); out-of-domain inputs are refused loudly.

usage: check_pvt_blackoil_gen3.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PVT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want)


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def strip_block(src, name):
    out, depth, inb = [], 0, False
    for line in src.splitlines(True):
        if not inb and re.match(r"\s*" + name + r"\s*$", line):
            inb = True
        if inb:
            depth += line.count("{") - line.count("}")
            if depth <= 0 and "}" in line:
                inb = False
            continue
        out.append(line)
    return "".join(out)


src = open(CASE).read()
src_nocomment = "\n".join(
    l for l in src.splitlines() if not l.strip().startswith("//"))
body = re.search(r"blackOilGen3\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
gg = float(re.search(r"\bgasGravity\s+([-+0-9.eE]+)\s*;", body).group(1))
api = float(re.search(r"\bapi\s+([-+0-9.eE]+)\s*;", body).group(1))
TF = float(re.search(r"\btemperatureF\s+([-+0-9.eE]+)\s*;", body).group(1))
rsb = float(re.search(r"\brsBubble\s+([-+0-9.eE]+)\s*;", body).group(1))
plist = [float(t) for t in
         re.search(r"\bpressures\s*\(([^)]*)\)", body).group(1).split()]

rc, out = run(CASE)
check("app ran", rc == 0)


def es_rs(p):
    if api > 30.0:
        return (gg ** 0.04439 * p ** 0.94776 * api ** 1.1394
                * 10.0 ** (0.0008392 * TF - 2.188))
    return gg * p ** 1.18026 * 10.0 ** (0.4636 * api / TF - 1.2179)


def es_pb(rs):
    if api > 30.0:
        den = gg ** 0.04439 * api ** 1.1394 * 10.0 ** (0.0008392 * TF - 2.188)
        return (rs / den) ** 1.0551194395205536
    den = gg * 10.0 ** (0.4636 * api / TF - 1.2179)
    return (rs / den) ** 0.8472709403012895


def es_bob(rs):
    return (1.0 + 4.0428e-4 * rs + 6.3802e-4 * (TF - 60.0)
            + 7.8e-6 * rs * (TF - 60.0) * gg / api)


def es_muod():
    e = 2.16924 - 0.68875 * math.log10(TF) - 0.02525 * api
    return 10.0 ** 10.0 ** e - 1.0


def es_muos(rs, muod):
    a = 1241.932 * (rs + 641.026) ** -1.1241
    b = 1768.841 * (rs + 1180.335) ** -1.06622
    return a * muod ** b


def hoss_muod():
    return (10.0 ** (22.13766 - 0.71523 * api)
            * TF ** (0.269024 * api - 8.268047))


def hoss_muos(rs, muod):
    a = (1.58031e-6 * rs - 1.718831e-3) * rs + 1.0
    b = (3.47559e-6 * rs - 2.052461e-3) * rs + 1.0
    return a * muod ** b


def hoss_muou(muos, p, pb):
    if p <= pb:
        return muos
    f = 0.004481 * (0.555955 * muos ** 1.068099 - 0.527737 * muos ** 1.063547)
    return muos + (p - pb) * f


def berg_muou(x, p, pb):
    if p <= pb:
        return x
    L = math.log(x)
    e = 6.5698e-7 * L * L - 1.48211e-5 * L + 2.27877e-4
    return x * math.exp(e * (p - pb) ** (0.873204 + 0.0224623 * L))


def kart_muod():
    return (1.6e9 * TF ** -2.8177
            * math.log10(api) ** (5.7526 * math.log10(TF) - 26.9718))


def egbo_muod():
    tc = max(TF - 32.0, 1.0) * 5.0 / 9.0
    g = 131.5 + api
    e = (389.45 / g - 1.7095
         + (138.585 / g - 1.2943) * math.log10(tc))
    return 10.0 ** 10.0 ** e - 1.0


def lab_pb(rs):
    inner = (rs / gg) ** 0.83 * 10.0 ** (0.00091 * TF - 0.0125 * api)
    return 21.38 * inner ** 0.9653


def lab_muod():
    return 1.6749428760264382e9 / (api ** 4.7013 * TF ** 0.6739)


pb = es_pb(rsb)
m = re.search(r"blackOilGen3 pbESPsia ([-+0-9.eE]+) pbLabediPsia ([-+0-9.eE]+)", out)
check("elsharkawy pb (1e-12)", m and near(float(m.group(1)), pb),
      f"{m.group(1) if m else None} vs {pb!r}")
check("labedi pb (1e-12)", m and near(float(m.group(2)), lab_pb(rsb)),
      f"{m.group(2) if m else None} vs {lab_pb(rsb)!r}")

rows = [(float(a), float(b), float(c), float(d), float(e), float(f),
         float(g), float(h), float(i), float(j), float(k), float(l))
        for a, b, c, d, e, f, g, h, i, j, k, l in re.findall(
    r"blackOilGen3 row p ([-+0-9.eE]+) rsES ([-+0-9.eE]+) boES ([-+0-9.eE]+)"
    r" muodES ([-+0-9.eE]+) muosES ([-+0-9.eE]+) muodHossain ([-+0-9.eE]+)"
    r" muosHossain ([-+0-9.eE]+) muouHossain ([-+0-9.eE]+) muouBergman"
    r" ([-+0-9.eE]+) muodKartoatmodjo ([-+0-9.eE]+) muodEgbogah"
    r" ([-+0-9.eE]+) muodLabedi ([-+0-9.eE]+)", out)]
check("row count matches pressures", len(rows) == len(plist))

muod_es, muod_h = es_muod(), hoss_muod()
prev_rs = None
for (p, rs, bo, md_es, ms_es, md_h, ms_h, mu_h, mu_b,
     md_k, md_eg, md_l) in rows:
    rs_want = es_rs(p) if p <= pb else rsb
    check(f"row p={p} rsES (1e-12)", near(rs, rs_want), f"{rs!r} vs {rs_want!r}")
    check(f"row p={p} boES (1e-12)", near(bo, es_bob(rs_want)))
    check(f"row p={p} muodES (1e-12)", near(md_es, muod_es))
    check(f"row p={p} muosES (1e-12)", near(ms_es, es_muos(rs_want, muod_es)))
    check(f"row p={p} muodHossain (1e-12)", near(md_h, muod_h))
    check(f"row p={p} muosHossain (1e-12)", near(ms_h, hoss_muos(rs_want, muod_h)))
    check(f"row p={p} muouHossain (1e-12)", near(mu_h, hoss_muou(ms_h, p, pb)))
    check(f"row p={p} muouBergman (1e-12)", near(mu_b, berg_muou(ms_es, p, pb)))
    check(f"row p={p} muodKartoatmodjo (1e-12)", near(md_k, kart_muod()))
    check(f"row p={p} muodEgbogah (1e-12)", near(md_eg, egbo_muod()))
    check(f"row p={p} muodLabedi (1e-12)", near(md_l, lab_muod()))
    if prev_rs is not None:
        check(f"row p={p} Rs monotone non-decreasing", rs >= prev_rs)
    prev_rs = rs
    # inverse round-trip: pb(rsES(p)) recovers p below the bubble point
    if p <= pb:
        check(f"row p={p} ES Rs<->pb round-trip (1e-9)",
              abs(es_pb(rs) - p) <= 1e-9 * p)
    check(f"row p={p} boES > 1", bo > 1.0)
    check(f"row p={p} ES muos < muod", ms_es < md_es)
    check(f"row p={p} Hossain muos < muod", ms_h < md_h)
    check(f"row p={p} muou >= muos", mu_h >= ms_h and mu_b >= ms_es)
    if p > pb:
        check(f"row p={p} muou strictly above muos beyond pb",
              mu_h > ms_h and mu_b > ms_es)

check("dead oils positive and distinct",
      len({muod_es, muod_h, kart_muod(), egbo_muod(), lab_muod()}) == 5
      and all(v > 0 for v in (muod_es, muod_h, kart_muod(), egbo_muod(),
                              lab_muod())))

# --- gated twin ---
twin_src = strip_block(src, "blackOilGen3")
with open("/tmp/_cf_bog3_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_bog3_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no table", "blackOilGen3" not in out2)
base_lines = [l for l in out.splitlines() if "blackOilGen3" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("pressures (500.0", "pressures (-500.0")
with open("/tmp/_cf_bog3_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bog3_bad1.dict")
check("reject non-positive pressure", rc3 != 0 and "positive" in err3,
      err3[-100:])

bad = src.replace("rsBubble 800.0;", "rsBubble 0.0;")
with open("/tmp/_cf_bog3_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bog3_bad2.dict")
check("reject non-positive rsBubble", rc4 != 0 and "positive" in err4,
      err4[-100:])

bad = src.replace("api 35.0;", "api 1.0;")
with open("/tmp/_cf_bog3_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_bog3_bad3.dict")
check("reject API<=1 (Kartoatmodjo domain)", rc5 != 0 and "API > 1" in err5,
      err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
