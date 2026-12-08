#!/usr/bin/env python3
"""5.315 (D7): independent verification of black-oil table generation 3.

blackOilGen3{} builds a table from published black-oil correlation arms;
every cell is re-derived here with math.log10/pow/exp at 1e-12:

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
  Vazquez-Beggs pb:        a1 (Rs/gg)^a2 exp(a3 API/(T+459.67)); API<=30: 20.7880/0.9143/-23.5202,
                           API>30: 29.7818/0.8425/-20.1609 (JPT 32:968, 1980)
  Vazquez-Beggs Rs:        C1 gg p^C2 exp(C3 API/(T+459.67)); API<=30: 0.0362/1.0937/25.724,
                           API>30: 0.0178/1.187/23.931 (inverse-pair anchor vs. the pb arm)
  Beggs-Robinson muod:     10^(10^(3.0324-0.02023 API) T^-1.163) - 1  (SPE 4696, 1975)
  Beggs-Robinson muos:     10.715 (Rs+100)^-0.515 muod^(5.44 (Rs+150)^-0.338)
  Khan muou:               muos exp[9.6e-5 (p-pb)]  (Khan et al. 1987)
  Kouzel muou:             muos exp[(5.50318e-5+3.77163e-5 muos^0.278)(p-pb)]  (Kouzel 1965)
  De Ghetto muou:          API<=10: muos + 10^-2.19 muod^1.055 pb^0.3132 / 10^(0.0099 API) (p/pb-1)
                           22.3<API<=31.1: muos + 10^-3.8055 muod^1.4131 pb^0.6957 / 10^(0.00288 API) (p/pb-1)
                           inert (== muos) in the suspect 10-22.3 band and above API 31.1

Physical anchors: the ElSharkawy Rs<->pb round-trip; the Vazquez-Beggs
Rs<->pb inverse pair at the published rounded precision; the Kouzel
published implementation example (muob=1.5 cp, p-pb=500 psi -> 1.57473 cp);
Rs(p) monotone non-decreasing (clamped at the declared bubble GOR above
pb); Bob > 1; saturated viscosity below dead oil; undersaturated viscosity
equal to the saturated value at/below pb and strictly above it beyond (for
the active bands). The block is opt-in (twin byte-identical); out-of-domain
inputs are refused loudly.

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


def vb_rs(p):
    tr = TF + 459.67
    if api > 30.0:
        return 0.0178 * gg * p ** 1.187 * math.exp(23.931 * api / tr)
    return 0.0362 * gg * p ** 1.0937 * math.exp(25.724 * api / tr)


def vb_pb(rs):
    tr = TF + 459.67
    if api > 30.0:
        return 29.7818 * (rs / gg) ** 0.8425 * math.exp(-20.1609 * api / tr)
    return 20.7880 * (rs / gg) ** 0.9143 * math.exp(-23.5202 * api / tr)


def br_muod():
    x = 10.0 ** (3.0324 - 0.02023 * api) * TF ** -1.163
    return 10.0 ** x - 1.0


def br_muos(rs, muod):
    a = 10.715 * (rs + 100.0) ** -0.515
    b = 5.44 * (rs + 150.0) ** -0.338
    return a * muod ** b


def khan_muou(muos, p, pb):
    if p <= pb:
        return muos
    return muos * math.exp(9.6e-5 * (p - pb))


def kouzel_muou(muos, p, pb):
    if p <= pb:
        return muos
    alpha = 5.50318e-5 + 3.77163e-5 * muos ** 0.278
    return muos * math.exp(alpha * (p - pb))


def joghetti_band():
    if api <= 10.0:
        return "xheavy"
    if api <= 22.3:
        return "inert-suspect"
    if api <= 31.1:
        return "medium"
    return "inert-above"


def joghetti_muou(muod, muos, p, pb):
    if p <= pb:
        return muos
    band = joghetti_band()
    if band not in ("xheavy", "medium"):
        return muos
    ratio = p / pb - 1.0
    if band == "xheavy":
        return (muos + 10.0 ** -2.19 * muod ** 1.055 * pb ** 0.3132
                / 10.0 ** (0.0099 * api) * ratio)
    return (muos + 10.0 ** -3.8055 * muod ** 1.4131 * pb ** 0.6957
            / 10.0 ** (0.00288 * api) * ratio)


pb = es_pb(rsb)
m = re.search(r"blackOilGen3 pbESPsia ([-+0-9.eE]+) pbLabediPsia ([-+0-9.eE]+)"
              r" pbVazquezBeggsPsia ([-+0-9.eE]+)", out)
check("elsharkawy pb (1e-12)", m and near(float(m.group(1)), pb),
      f"{m.group(1) if m else None} vs {pb!r}")
check("labedi pb (1e-12)", m and near(float(m.group(2)), lab_pb(rsb)),
      f"{m.group(2) if m else None} vs {lab_pb(rsb)!r}")
pb_vb = vb_pb(rsb)
check("vazquez-beggs pb (1e-12)", m and near(float(m.group(3)), pb_vb),
      f"{m.group(3) if m else None} vs {pb_vb!r}")
# published inverse pair: pb(rsVB(p)) recovers p to the printed precision
check("VB Rs<->pb inverse pair (1e-3)",
      m and abs(vb_pb(vb_rs(2000.0)) - 2000.0) <= 2.0
      and abs(vb_pb(vb_rs(4000.0)) - 4000.0) <= 4.0)

rows = [(float(a), float(b), float(c), float(d), float(e), float(f),
         float(g), float(h), float(i), float(j), float(k), float(l),
         float(mm), float(n), float(o), float(pp), float(q))
        for a, b, c, d, e, f, g, h, i, j, k, l, mm, n, o, pp, q in re.findall(
    r"blackOilGen3 row p ([-+0-9.eE]+) rsES ([-+0-9.eE]+) boES ([-+0-9.eE]+)"
    r" muodES ([-+0-9.eE]+) muosES ([-+0-9.eE]+) muodHossain ([-+0-9.eE]+)"
    r" muosHossain ([-+0-9.eE]+) muouHossain ([-+0-9.eE]+) muouBergman"
    r" ([-+0-9.eE]+) muodKartoatmodjo ([-+0-9.eE]+) muodEgbogah"
    r" ([-+0-9.eE]+) muodLabedi ([-+0-9.eE]+) muodBeggsRobinson"
    r" ([-+0-9.eE]+) muosBeggsRobinson ([-+0-9.eE]+) muouKhan"
    r" ([-+0-9.eE]+) muouKouzel ([-+0-9.eE]+) muouJoghetti ([-+0-9.eE]+)", out)]
check("row count matches pressures", len(rows) == len(plist))

muod_es, muod_h, muod_br = es_muod(), hoss_muod(), br_muod()
prev_rs = prev_muos_br = None
prev_khan = prev_kouzel = prev_jogh = None
prev_p = None
for (p, rs, bo, md_es, ms_es, md_h, ms_h, mu_h, mu_b,
     md_k, md_eg, md_l, md_br, ms_br, mu_kh, mu_kz, mu_jg) in rows:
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
    check(f"row p={p} muodBeggsRobinson (1e-12)", near(md_br, muod_br))
    check(f"row p={p} muosBeggsRobinson (1e-12)",
          near(ms_br, br_muos(rs_want, muod_br)))
    check(f"row p={p} muouKhan (1e-12)", near(mu_kh, khan_muou(ms_es, p, pb)))
    check(f"row p={p} muouKouzel (1e-12)", near(mu_kz, kouzel_muou(ms_es, p, pb)))
    check(f"row p={p} muouJoghetti (1e-12)",
          near(mu_jg, joghetti_muou(md_es, ms_es, p, pb)))
    if prev_rs is not None:
        check(f"row p={p} Rs monotone non-decreasing", rs >= prev_rs)
        check(f"row p={p} BR muos monotone non-increasing",
              ms_br <= prev_muos_br)
        if p <= pb:
            # below pb the undersaturated arms are the saturated row value,
            # which falls with p as more gas stays in solution
            check(f"row p={p} Khan muou non-increasing below pb",
                  mu_kh <= prev_khan)
            check(f"row p={p} Kouzel muou non-increasing below pb",
                  mu_kz <= prev_kouzel)
            check(f"row p={p} Joghetti muou non-increasing below pb",
                  mu_jg <= prev_jogh)
        if prev_p is not None and prev_p > pb:
            check(f"row p={p} Khan muou increasing above pb", mu_kh > prev_khan)
            check(f"row p={p} Kouzel muou increasing above pb",
                  mu_kz > prev_kouzel)
            check(f"row p={p} Joghetti muou non-decreasing above pb",
                  mu_jg >= prev_jogh)
    prev_rs, prev_muos_br = rs, ms_br
    prev_khan, prev_kouzel, prev_jogh = mu_kh, mu_kz, mu_jg
    prev_p = p
    # inverse round-trip: pb(rsES(p)) recovers p below the bubble point
    if p <= pb:
        check(f"row p={p} ES Rs<->pb round-trip (1e-9)",
              abs(es_pb(rs) - p) <= 1e-9 * p)
    check(f"row p={p} boES > 1", bo > 1.0)
    check(f"row p={p} ES muos < muod", ms_es < md_es)
    check(f"row p={p} Hossain muos < muod", ms_h < md_h)
    check(f"row p={p} BR muos < muod", ms_br < md_br)
    check(f"row p={p} muou >= muos",
          mu_h >= ms_h and mu_b >= ms_es and mu_kh >= ms_es
          and mu_kz >= ms_es and mu_jg >= ms_es)
    if p > pb:
        check(f"row p={p} muou strictly above muos beyond pb",
              mu_h > ms_h and mu_b > ms_es and mu_kh > ms_es
              and mu_kz > ms_es)
        if joghetti_band() in ("xheavy", "medium"):
            check(f"row p={p} Joghetti strictly above muos beyond pb",
                  mu_jg > ms_es)
        else:
            check(f"row p={p} Joghetti inert band equals muos",
                  near(mu_jg, ms_es))

check("dead oils positive and distinct",
      len({muod_es, muod_h, kart_muod(), egbo_muod(), lab_muod(), muod_br}) == 6
      and all(v > 0 for v in (muod_es, muod_h, kart_muod(), egbo_muod(),
                              lab_muod(), muod_br)))

# published implementation anchor for the Kouzel exponent correlation:
# muob=1.5 cp, p-pb=500 psi -> 1.57473 cp
check("Kouzel published example anchor (1e-4)",
      abs(kouzel_muou(1.5, 3000.0, 2500.0) - 1.57473) <= 1.57473 * 1e-4,
      f"{kouzel_muou(1.5, 3000.0, 2500.0)!r}")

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
block_m = re.search(r"(?m)^\s*blackOilGen3\s*\{[^}]*\}", src)
block = block_m.group(0)


def with_block(mod):
    return src[:block_m.start()] + mod + src[block_m.end():]


bad = with_block(re.sub(r"(pressures\s*\(\s*)([0-9][0-9.]*)",
                        r"\g<1>-\g<2>", block, count=1))
with open("/tmp/_cf_bog3_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_bog3_bad1.dict")
check("reject non-positive pressure", rc3 != 0 and "positive" in err3,
      err3[-100:])

bad = with_block(re.sub(r"(rsBubble\s+)[0-9][0-9.]*", r"\g<1>0.0", block))
with open("/tmp/_cf_bog3_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_bog3_bad2.dict")
check("reject non-positive rsBubble", rc4 != 0 and "positive" in err4,
      err4[-100:])

bad = with_block(re.sub(r"(api\s+)[0-9][0-9.]*", r"\g<1>1.0", block))
with open("/tmp/_cf_bog3_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_bog3_bad3.dict")
check("reject API<=1 (Kartoatmodjo domain)", rc5 != 0 and "API > 1" in err5,
      err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
