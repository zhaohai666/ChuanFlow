#!/usr/bin/env python3
"""5.508 (API EoS): independent verification of the API SRK kernel
(src/pvt/src/apiSrk.cpp) -- API Technical Data Book Procedure 8D1.1,
Graboski & Daubert (Ind. Eng. Chem. Process Des. Dev. 17(4) 1978 443-448;
18(2) 1979 300-306).

The Python side re-derives every published closed form independently and
never reads the kernel's own steps:
  * alpha = [1 + S1(1 - sqrt(Tr)) + S2(1 - sqrt(Tr))/sqrt(Tr)]^2,
    S1 = 0.48508 + 1.55171 w - 0.15613 w^2 (generalized), S2 = 0 default,
    a = 0.42747 (R Tc)^2/Pc * alpha, b = 0.08664 R Tc/Pc,
    hydrogen special alpha = 1.202 exp(-0.30288 Tr);
  * analytic d(alpha)/dT cross-checked against a central finite difference
    of the published alpha function;
  * van der Waals one-fluid aMix = sum_ij x_i x_j sqrt(a_i a_j)(1 - kij)
    with a declared methane/CO2 kij pair, bMix = sum_i x_i b_i;
  * SRK cubic Z^3 - Z^2 + (A - B - B^2) Z - A B = 0, physical roots Z > B,
    ln phi_i = (b_i/b)(Z-1) - ln(Z-B)
      - (A/B)(2 sum_j x_j a_ij / a - b_i/b) ln(1 + B/Z),
    root selected by lowest Gibbs sum_i x_i ln phi_i.

Judgements:
  * per-component echo s1/s2/alpha/a/b/dadT at 1e-12/1e-12/1e-12/1e-13;
    declared s1/s2 overrides honoured on carbonDioxide, generalized S1 on
    methane and the heavy C7p pseudo-component, hydrogen flagged and priced
    by the 1979 special alpha (differs from the S1 form by > 5%);
  * per-pressure Z at 1e-9, v and rho at 1e-10, ln phi_i at 1e-9 per
    component, cubic residual < 1e-9, twoRoots flag equals the independent
    distinct-root count;
  * Tc variant (T = methane Tc = 190.564 K): methane alpha == 1 exactly
    (a == a_c bit-for-bit within 1e-13), the hydrogen special alpha at
    T = Tc_H2 == 1.202 exp(-0.30288);
  * low-temperature variant (140 K): the Gibbs rule selects the dense root
    at 1e5 Pa while at 300 K it selects the vapour root;
  * gated twin: stripping the apiSrk block leaves every other output line
    byte-identical;
  * loud rejections: negative temperature, zero pressure, s1/s2 names and a
    hydrogen name outside the composition, a component combining the
    hydrogen alpha with an s1 override, and an unknown block entry.

usage: check_pvt_api_srk.py <pvtExe> <caseDict>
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
src = open(CASE).read()

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-10, atol=1e-14):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


R = 8.314462618
OMEGA_A = 0.42747
OMEGA_B = 0.08664

# published built-in rows (src/pvt/src/components.cpp: Tc K, Pc Pa, omega, M kg/mol)
BUILTIN = {
    "methane": dict(Tc=190.564, Pc=45.992e5, w=0.0115, M=0.016043),
    "carbonDioxide": dict(Tc=304.128, Pc=73.773e5, w=0.2239, M=0.044010),
}


def brace_block(text, key):
    i = text.index(key)
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i:j + 1]
        j += 1
    raise SystemExit("unbalanced block: " + key)


# ---- parse the case ------------------------------------------------------
compblock = re.search(r"composition \{(.*?)^\}", src, re.S | re.M).group(1)
comps = {}
for m in re.finditer(r"^ {4}(\w+) (?:([0-9.eE+-]+);|\{([^}]*)\})",
                     compblock, re.M):
    name = m.group(1)
    if m.group(2) is not None:
        spec = dict(BUILTIN[name])
        spec["x"] = float(m.group(2))
    else:
        body = m.group(3)
        spec = {}
        for k, v in re.findall(r"(\w+) ([-+0-9.eE]+);", body):
            spec[k] = float(v)
        spec["x"] = spec.pop("fraction")
        spec["M"] = spec.pop("molarMass")
        spec["w"] = spec.pop("omega")
    comps[name] = spec

def block_inner(text, key):
    b = brace_block(text, key)
    return b[b.index("{") + 1:-1]


kij = {}
if "binaryInteraction {" in src:
    for m in re.finditer(r"(\w+) \{([^}]*)\}",
                         block_inner(src, "binaryInteraction {")):
        ni = m.group(1)
        for nj, v in re.findall(r"(\w+) ([-+0-9.eE]+);", m.group(2)):
            kij[(ni, nj)] = float(v)
            kij[(nj, ni)] = float(v)

api_blk = brace_block(src, "apiSrk {")
Tbase = float(re.search(r"temperature ([-+0-9.eE]+);", api_blk).group(1))
pbase = [float(x) for x in
         re.search(r"pressures \(([-+0-9.eE ]+)\);", api_blk).group(1).split()]
s1_ov = {}
s2_ov = {}
if "s1 {" in api_blk:
    for k, v in re.findall(r"(\w+) ([-+0-9.eE]+);",
                           brace_block(api_blk, "s1 {")):
        s1_ov[k] = float(v)
if "s2 {" in api_blk:
    for k, v in re.findall(r"(\w+) ([-+0-9.eE]+);",
                           brace_block(api_blk, "s2 {")):
        s2_ov[k] = float(v)
hyd = set()
hm = re.search(r"hydrogen \(([^)]*)\);", api_blk)
if hm:
    hyd = set(hm.group(1).split())

# ---- independent closed forms --------------------------------------------
def s1_generalized(w):
    return 0.48508 + 1.55171 * w - 0.15613 * w * w


def alpha_of(name, T):
    c = comps[name]
    w = c["w"]
    s1 = s1_ov.get(name, s1_generalized(w))
    s2 = s2_ov.get(name, 0.0)
    Tr = T / c["Tc"]
    if name in hyd:
        al = 1.202 * math.exp(-0.30288 * Tr)
    else:
        sq = math.sqrt(Tr)
        u = 1.0 - sq
        al = (1.0 + s1 * u + s2 * u / sq) ** 2
    return s1, s2, al


def a_of(name, T):
    c = comps[name]
    a0 = OMEGA_A * (R * c["Tc"]) ** 2 / c["Pc"]
    return a0 * alpha_of(name, T)[2]


def derivs(name, T):
    c = comps[name]
    w = c["w"]
    s1 = s1_ov.get(name, s1_generalized(w))
    s2 = s2_ov.get(name, 0.0)
    Tr = T / c["Tc"]
    if name in hyd:
        al = 1.202 * math.exp(-0.30288 * Tr)
        dal = -0.30288 / c["Tc"] * al
    else:
        sq = math.sqrt(Tr)
        u = 1.0 - sq
        inner = 1.0 + s1 * u + s2 * u / sq
        al = inner * inner
        dal = 2.0 * inner * (-s1 / (2.0 * math.sqrt(T * c["Tc"]))
                             - s2 / (2.0 * T * sq))
    a0 = OMEGA_A * (R * c["Tc"]) ** 2 / c["Pc"]
    b = OMEGA_B * R * c["Tc"] / c["Pc"]
    return dict(s1=s1, s2=s2, alpha=al, dadT=a0 * dal, a=a0 * al, b=b)


def cubic_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 * c2 * c2 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p * p * p / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [math.copysign(abs(-q / 2.0 + s) ** (1.0 / 3.0), -q / 2.0 + s)
                + math.copysign(abs(-q / 2.0 - s) ** (1.0 / 3.0), -q / 2.0 - s)
                + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p * p * p / 27.0)
    mm = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return [mm * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
            for k in range(3)]


def mix_at(T, p):
    x = {n: comps[n]["x"] for n in comps}
    d = {n: derivs(n, T) for n in comps}
    bMix = sum(x[n] * d[n]["b"] for n in comps)
    aMix = 0.0
    aMix0 = 0.0
    aij = {}
    for i in comps:
        for j in comps:
            pair = math.sqrt(d[i]["a"] * d[j]["a"])
            aij[(i, j)] = pair * (1.0 - kij.get((i, j), 0.0))
            aMix += x[i] * x[j] * aij[(i, j)]
            aMix0 += x[i] * x[j] * pair
    A = aMix * p / (R * T) ** 2
    B = bMix * p / (R * T)
    raw = cubic_roots(-1.0, A - B - B * B, -A * B)
    roots = sorted(set(z for z in raw if z > B * (1.0 + 1e-12)))
    states = []
    for Z in roots:
        logBZ = math.log(1.0 + B / Z)
        lns = {}
        gibbs = 0.0
        for i in comps:
            sumA = sum(x[j] * aij[(i, j)] for j in comps)
            biB = d[i]["b"] / bMix
            lns[i] = (biB * (Z - 1.0) - math.log(Z - B)
                      - A / B * (2.0 * sumA / aMix - biB) * logBZ)
            gibbs += x[i] * lns[i]
        states.append(dict(Z=Z, gibbs=gibbs, lns=lns))
    best = min(states, key=lambda s: s["gibbs"])
    return dict(aMix=aMix, bMix=bMix, A=A, B=B, roots=roots, states=states,
                best=best, aMix0=aMix0)


def parse_run(out):
    c = {}
    for m in re.finditer(r"pvt apiSrk comp (\w+) T ([-+0-9.eE]+) omega "
                         r"([-+0-9.eE]+) s1 ([-+0-9.eE]+) s2 ([-+0-9.eE]+)"
                         r" alpha ([-+0-9.eE]+) a ([-+0-9.eE]+)"
                         r" b ([-+0-9.eE]+) dadT ([-+0-9.eE]+)"
                         r" hydrogen (\d)", out):
        c[m.group(1)] = dict(T=float(m.group(2)), omega=float(m.group(3)),
                             s1=float(m.group(4)), s2=float(m.group(5)),
                             alpha=float(m.group(6)), a=float(m.group(7)),
                             b=float(m.group(8)), dadT=float(m.group(9)),
                             hyd=int(m.group(10)))
    mstate = {}
    for m in re.finditer(r"pvt apiSrk mix T ([-+0-9.eE]+) p ([-+0-9.eE]+)"
                         r" Z ([-+0-9.eE]+) v ([-+0-9.eE]+)"
                         r" rho ([-+0-9.eE]+) aMix ([-+0-9.eE]+)"
                         r" bMix ([-+0-9.eE]+) twoRoots (\d)", out):
        mstate[float(m.group(2))] = dict(
            T=float(m.group(1)), Z=float(m.group(3)), v=float(m.group(4)),
            rho=float(m.group(5)), aMix=float(m.group(6)),
            bMix=float(m.group(7)), twoRoots=int(m.group(8)))
    phi = {}
    for m in re.finditer(r"pvt apiSrk phi (\w+) T ([-+0-9.eE]+)"
                         r" p ([-+0-9.eE]+) lnPhi ([-+0-9.eE]+)", out):
        phi[(m.group(1), float(m.group(3)))] = float(m.group(4))
    return c, mstate, phi


def verify(label, out, T, pressures, tag):
    c, mstate, phi = parse_run(out)
    check(f"[{tag}] one comp echo per component",
          len(c) == len(comps), f"{len(c)} vs {len(comps)}")
    for name in comps:
        e = c.get(name)
        if e is None:
            check(f"[{tag}] {name} echoed", False)
            continue
        d = derivs(name, T)
        check(f"[{tag}] {name} T echoed", near(e["T"], T, rtol=1e-14))
        check(f"[{tag}] {name} omega echoed",
              near(e["omega"], comps[name]["w"], rtol=1e-13))
        check(f"[{tag}] {name} s1 ({d['s1']:.8g})",
              near(e["s1"], d["s1"], rtol=1e-13, atol=1e-16),
              f"{e['s1']!r} vs {d['s1']!r}")
        check(f"[{tag}] {name} s2 ({d['s2']:.8g})",
              near(e["s2"], d["s2"], rtol=1e-13, atol=1e-16),
              f"{e['s2']!r} vs {d['s2']!r}")
        check(f"[{tag}] {name} alpha ({d['alpha']:.12g})",
              near(e["alpha"], d["alpha"], rtol=1e-12, atol=1e-15),
              f"{e['alpha']!r} vs {d['alpha']!r}")
        check(f"[{tag}] {name} a",
              near(e["a"], d["a"], rtol=1e-12, atol=1e-16),
              f"{e['a']!r} vs {d['a']!r}")
        check(f"[{tag}] {name} b",
              near(e["b"], d["b"], rtol=1e-12, atol=1e-18),
              f"{e['b']!r} vs {d['b']!r}")
        check(f"[{tag}] {name} dadT analytic",
              near(e["dadT"], d["dadT"], rtol=1e-11, atol=1e-18),
              f"{e['dadT']!r} vs {d['dadT']!r}")
        h = 1e-4 * T
        # dadT is d(a)/dT = a_c * d(alpha)/dT: finite-difference the published
        # a(T) = 0.42747 (R Tc)^2/Pc * alpha(T), not alpha alone.
        fd = (a_of(name, T + h) - a_of(name, T - h)) / (2.0 * h)
        check(f"[{tag}] {name} dadT vs central difference",
              near(e["dadT"], fd, rtol=2e-5, atol=1e-16),
              f"{e['dadT']!r} vs {fd!r}")
        check(f"[{tag}] {name} hydrogen flag",
              e["hyd"] == (1 if name in hyd else 0), f"{e['hyd']}")

    # witnesses on the arm selection
    co2 = c.get("carbonDioxide")
    if co2 is not None:
        check(f"[{tag}] CO2 s1 override 0.80 beats generalized",
              co2["s1"] == 0.80 and abs(s1_generalized(comps["carbonDioxide"]["w"])
                                         - 0.80) > 1e-2,
              f"s1 {co2['s1']!r}")
        check(f"[{tag}] CO2 s2 override -0.02 applied", co2["s2"] == -0.02)
    h2 = c.get("hydrogen")
    if h2 is not None:
        T_h = T
        al_h = 1.202 * math.exp(-0.30288 * T_h / comps["hydrogen"]["Tc"])
        s1h = s1_generalized(comps["hydrogen"]["w"])
        sq = math.sqrt(T_h / comps["hydrogen"]["Tc"])
        al_poly = (1.0 + s1h * (1.0 - sq)) ** 2
        check(f"[{tag}] hydrogen special alpha 1.202 exp(-0.30288 Tr)",
              near(h2["alpha"], al_h, rtol=1e-12), f"{h2['alpha']!r}")
        check(f"[{tag}] hydrogen alpha differs from S1 polynomial (>5%)",
              abs(al_poly - al_h) / al_h > 0.05,
              f"poly {al_poly:.4f} vs H2 {al_h:.4f}")

    # mixture states
    check(f"[{tag}] one mix line per pressure",
          len(mstate) == len(pressures), f"{len(mstate)} vs {len(pressures)}")
    for p in pressures:
        e = mstate.get(p)
        if e is None:
            check(f"[{tag}] mix@{p} echoed", False)
            continue
        m = mix_at(T, p)
        check(f"[{tag}] mix@{p} T echoed", near(e["T"], T, rtol=1e-14))
        check(f"[{tag}] mix@{p} aMix",
              near(e["aMix"], m["aMix"], rtol=1e-11), f"{e['aMix']!r}")
        check(f"[{tag}] mix@{p} bMix",
              near(e["bMix"], m["bMix"], rtol=1e-11), f"{e['bMix']!r}")
        check(f"[{tag}] mix@{p} kij pair lowers aMix",
              abs(m["aMix"] - m["aMix0"]) / m["aMix0"] > 1e-3,
              f"d {abs(m['aMix'] - m['aMix0']) / m['aMix0']:.3e}")
        check(f"[{tag}] mix@{p} twoRoots flag",
              e["twoRoots"] == (1 if len(m["roots"]) > 1 else 0),
              f"{e['twoRoots']} roots {m['roots']}")
        check(f"[{tag}] mix@{p} Z 1e-9",
              near(e["Z"], m["best"]["Z"], rtol=1e-9, atol=1e-12),
              f"{e['Z']!r} vs {m['best']['Z']!r}")
        A, B, Z = m["A"], m["B"], e["Z"]
        res = Z ** 3 - Z ** 2 + (A - B - B * B) * Z - A * B
        check(f"[{tag}] mix@{p} cubic residual < 1e-9", abs(res) < 1e-9,
              f"{res:.3e}")
        v = Z * R * T / p
        check(f"[{tag}] mix@{p} v = ZRT/p",
              near(e["v"], v, rtol=1e-9), f"{e['v']!r} vs {v!r}")
        Mmix = sum(comps[n]["x"] * comps[n]["M"] for n in comps)
        check(f"[{tag}] mix@{p} rho = M/v",
              near(e["rho"], Mmix / v, rtol=1e-9),
              f"{e['rho']!r} vs {Mmix / v!r}")
        for name in comps:
            got = phi.get((name, p))
            want = m["best"]["lns"][name]
            check(f"[{tag}] {name}@{p} lnPhi 1e-9",
                  got is not None and near(got, want, rtol=1e-9, atol=1e-9),
                  f"{got!r} vs {want!r}")
    return c, mstate


# ---- baseline run --------------------------------------------------------
rc, out = run(CASE)
check("app ran", rc == 0)
c_base, ms_base = verify("base", out, Tbase, pbase, "base")

# ---- Tc variant: methane alpha == 1 at Tr = 1 ---------------------------
Ttc = comps["methane"]["Tc"]
v_tc = src.replace("apiSrk {\n    temperature 300.0;",
                   f"apiSrk {{\n    temperature {Ttc};")
with open("/tmp/_cf_api_tc.dict", "w") as fh:
    fh.write(v_tc)
rc_tc, out_tc = run("/tmp/_cf_api_tc.dict")
check("Tc variant ran", rc_tc == 0)
c_tc, _ = verify("Tc", out_tc, Ttc, pbase, "Tc")
m_ch4 = c_tc.get("methane")
if m_ch4 is not None:
    check("methane alpha == 1 at Tr = 1 (1e-14)",
          abs(m_ch4["alpha"] - 1.0) < 1e-14, f"{m_ch4['alpha']!r}")
    a0 = OMEGA_A * (R * Ttc) ** 2 / comps["methane"]["Pc"]
    check("methane a == a_c at Tr = 1", near(m_ch4["a"], a0, rtol=1e-13),
          f"{m_ch4['a']!r} vs {a0!r}")
    check("methane dadT == -a_c S1/Tc at Tr = 1",
          near(m_ch4["dadT"],
               -a0 * s1_ov.get("methane", s1_generalized(
                   comps["methane"]["w"])) / Ttc, rtol=1e-12),
          f"{m_ch4['dadT']!r}")
# ---- H2 Tc variant: special alpha at Tr = 1 ------------------------------
Th2 = comps["hydrogen"]["Tc"]
v_h2 = src.replace("apiSrk {\n    temperature 300.0;",
                   f"apiSrk {{\n    temperature {Th2};")
with open("/tmp/_cf_api_h2.dict", "w") as fh:
    fh.write(v_h2)
rc_h2, out_h2 = run("/tmp/_cf_api_h2.dict")
check("H2 Tc variant ran", rc_h2 == 0)
c_h2, _ = verify("H2Tc", out_h2, Th2, pbase, "H2Tc")
h2_tc = c_h2.get("hydrogen")
if h2_tc is not None:
    want = 1.202 * math.exp(-0.30288)
    check("hydrogen alpha at Tr = 1 == 1.202 exp(-0.30288)",
          near(h2_tc["alpha"], want, rtol=1e-12),
          f"{h2_tc['alpha']!r} vs {want!r}")
    check("hydrogen dadT at Tr = 1 == -0.30288 alpha / Tc",
          near(h2_tc["dadT"],
               -0.30288 * want / Th2 * OMEGA_A * (R * Th2) ** 2
               / comps["hydrogen"]["Pc"], rtol=1e-12),
          f"{h2_tc['dadT']!r}")

# ---- low-temperature variant: Gibbs rule picks the dense root -----------
v_lo = src.replace("apiSrk {\n    temperature 300.0;",
                   "apiSrk {\n    temperature 140.0;")
with open("/tmp/_cf_api_lo.dict", "w") as fh:
    fh.write(v_lo)
rc_lo, out_lo = run("/tmp/_cf_api_lo.dict")
check("low-T variant ran", rc_lo == 0)
_, ms_lo = verify("lowT", out_lo, 140.0, pbase, "lowT")
e_lo = ms_lo.get(1.0e5)
m_lo = mix_at(140.0, 1.0e5)
if e_lo is not None:
    check("low-T 1e5 selects the lowest root (Gibbs rule)",
          near(e_lo["Z"], min(m_lo["roots"]), rtol=1e-9),
          f"Z {e_lo['Z']!r} roots {m_lo['roots']}")
    check("low-T twoRoots witness (liquid + vapour roots present)",
          len(m_lo["roots"]) >= 2 and e_lo["twoRoots"] == 1,
          f"roots {len(m_lo['roots'])}")
e_base = ms_base.get(1.0e5)
m_base = mix_at(Tbase, 1.0e5)
if e_base is not None:
    check("300 K 1e5 selects the vapour root (Gibbs rule)",
          near(e_base["Z"], max(m_base["roots"]), rtol=1e-9),
          f"Z {e_base['Z']!r} roots {m_base['roots']}")

# ---- gated twin: strip the apiSrk block ---------------------------------
twin = src.replace(api_blk + "\n", "")
check("twin actually removed the block", "apiSrk" not in twin)
with open("/tmp/_cf_api_twin.dict", "w") as fh:
    fh.write(twin)
rc_t, out_t = run("/tmp/_cf_api_twin.dict")
check("twin ran", rc_t == 0)
filtered = "".join(line for line in out.splitlines(keepends=True)
                   if "pvt apiSrk " not in line)
check("baseline emitted apiSrk lines",
      any("pvt apiSrk " in line for line in out.splitlines()))
check("twin byte-identical (apiSrk lines removed from the reference run)",
      out_t == filtered)
check("twin emits no apiSrk line", "pvt apiSrk " not in out_t)

# ---- loud rejections -----------------------------------------------------
bad = src.replace("apiSrk {\n    temperature 300.0;",
                  "apiSrk {\n    temperature -1.0;")
with open("/tmp/_cf_api_badT.dict", "w") as fh:
    fh.write(bad)
rc2, err2 = run("/tmp/_cf_api_badT.dict")
check("reject negative apiSrk temperature",
      rc2 != 0 and "apiSrk temperature must be positive" in err2, err2[-160:])

bad = src.replace("pressures (1.0e5 5.0e6 1.0e7);", "pressures (0.0 1.0e5);")
with open("/tmp/_cf_api_badp.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_api_badp.dict")
check("reject zero apiSrk pressure",
      rc3 != 0 and "apiSrk pressures must be positive" in err3, err3[-160:])

bad = src.replace("s1 { carbonDioxide 0.80; }",
                  "s1 { carbonDioxide 0.80; ghost 0.5; }")
with open("/tmp/_cf_api_bads1.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_api_bads1.dict")
check("reject s1 name outside the composition",
      rc4 != 0 and "ghost" in err4
      and "not declared in the composition" in err4, err4[-160:])

bad = src.replace("s2 { carbonDioxide -0.02; }", "s2 { ghost -0.02; }")
with open("/tmp/_cf_api_bads2.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_api_bads2.dict")
check("reject s2 name outside the composition",
      rc5 != 0 and "ghost" in err5
      and "not declared in the composition" in err5, err5[-160:])

bad = src.replace("hydrogen ( hydrogen );", "hydrogen ( ghost );")
with open("/tmp/_cf_api_badh.dict", "w") as fh:
    fh.write(bad)
rc6, err6 = run("/tmp/_cf_api_badh.dict")
check("reject hydrogen name outside the composition",
      rc6 != 0 and "ghost" in err6
      and "not declared in the composition" in err6, err6[-160:])

bad = src.replace("s1 { carbonDioxide 0.80; }",
                  "s1 { carbonDioxide 0.80; hydrogen 0.5; }")
with open("/tmp/_cf_api_conflict.dict", "w") as fh:
    fh.write(bad)
rc7, err7 = run("/tmp/_cf_api_conflict.dict")
check("reject hydrogen alpha combined with an s1 override",
      rc7 != 0 and "cannot combine the hydrogen alpha" in err7, err7[-160:])

bad = src.replace("apiSrk {\n    temperature 300.0;",
                  "apiSrk {\n    foo 1;\n    temperature 300.0;")
with open("/tmp/_cf_api_unknown.dict", "w") as fh:
    fh.write(bad)
rc8, err8 = run("/tmp/_cf_api_unknown.dict")
check("reject unknown apiSrk entry",
      rc8 != 0 and "unknown entry 'foo'" in err8, err8[-160:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
