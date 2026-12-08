#!/usr/bin/env python3
"""Section 11: Twu (1995) three-parameter alpha + declarative volume shift.

The prAlpha / srkAlpha echoes are checked against the published forms,
re-derived here in Python:

  Twu, Coon & Cunningham (1995), Fluid Phase Equilibria 105:49, in the
  exponential-polynomial form
      ln alpha = L(1-Tr) + M(1-Tr^2) + K(1-Tr^3)
               = (1-Tr) (L + M(1+Tr) + K(1+Tr+Tr^2))
      dalpha/dT = -alpha (L + 2 M Tr + 3 K Tr^2) / Tc
  shared by the PR (prAlphaDerivative) and the SRK family
  (mixtureParametersSrk) through twuAlpha1995.

  Undeclared components stay on the Soave-type arm in the historical
  operation order (PR76 kappa / Soave m), checked BITWISE.

  alpha(Tr=1) = exp(0) = 1 exactly (twin echo at heavy's Tc, bitwise).

  Thern et al. (2006) L = 0.48508 + 1.55171 w - 0.20065 w^2 with M=K=0:
  the Tr=1 slope of ln alpha is -L for Twu and -kappa for Soave, and
  L > kappa, so the Twu arm sits ABOVE the Soave arm below Tr = 1
  (the deviation-direction witness the task pins).

  Volume translation (Peneloux et al. 1982): v' = v - sum x_i c_i applied
  at the density READ-OUT only. The flash lines (beta, x, y) of the shifted
  and the shift-stripped twin are compared BITWISE -- the published
  VLE-invariance witness -- and the shifted density must satisfy
  1/rho' = M/rho_EoS - cMix exactly. c from shiftC, or from the Peneloux
  estimate c = 0.40768 (R Tc/Pc)(0.29441 - Zra) when zra is declared.

Bad declarations (2/4 coefficients, mcAlpha+twuAlpha, shiftC+zra, unknown
component keys, non-finite coefficients) are refused loudly.

usage: check_pvt_twu_alpha.py <pvtExe> <caseDict>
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

R_GAS = 8.314462618
OMEGA_A_PR = 0.45723552892138218
OMEGA_B_PR = 0.07779607390388846
OMEGA_A_SRK = 0.42748023354034
OMEGA_B_SRK = 0.08664007007534

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12):
    return abs(got - want) <= rtol * abs(want) + 1e-300


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_tmp(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


NUM = r"[-+0-9.eE]+"
src = open(CASE).read()

comps = {}
for m in re.finditer(r"(\w+)\s*\{\s*fraction (%s);\s*Tc (%s);\s*Pc (%s);"
                     r"\s*omega (%s);\s*molarMass (%s);(.*?)\}" %
                     (NUM, NUM, NUM, NUM, NUM), src, re.S):
    c = dict(fraction=float(m.group(2)), Tc=float(m.group(3)),
             Pc=float(m.group(4)), omega=float(m.group(5)))
    tail = m.group(7)
    tw = re.search(r"twuAlpha\s*\(([^)]*)\)", tail)
    if tw:
        c["twu"] = [float(v) for v in tw.group(1).split()]
    sh = re.search(r"shiftC\s+(%s)" % NUM, tail)
    if sh:
        c["shiftC"] = float(sh.group(1))
    zr = re.search(r"zra\s+(%s)" % NUM, tail)
    if zr:
        c["zra"] = float(zr.group(1))
    comps[m.group(1)] = c

check("parsed the composition", len(comps) == 3, sorted(comps))

T = float(re.search(r"prAlpha\s*\{\s*temperature (%s)" % NUM, src).group(1))
TC_HEAVY = comps["heavy"]["Tc"]


def pr_kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w * w * w


def twu(c, t):
    Tr = t / c["Tc"]
    L, M, K = c["twu"]
    F = (1.0 - Tr) * (L + M * (1.0 + Tr) + K * (1.0 + Tr + Tr * Tr))
    alpha = math.exp(F)
    dalpha = -alpha * (L + Tr * (2.0 * M + 3.0 * K * Tr)) / c["Tc"]
    return alpha, dalpha


def pr_soave(c, t):
    sqrtTr = math.sqrt(t / c["Tc"])
    k = pr_kappa(c["omega"])
    f = 1.0 + k * (1.0 - sqrtTr)
    return f * f, -k * f / math.sqrt(t * c["Tc"])


def srk_soave(c, t):
    w = c["omega"]
    m = 0.480 + 1.574 * w - 0.176 * w * w
    sqTr = math.sqrt(t / c["Tc"])
    return ((1.0 + m * (1.0 - sqTr)) * (1.0 + m * (1.0 - sqTr)),
            -m * (1.0 + m * (1.0 - sqTr)) / math.sqrt(t * c["Tc"]))


rc, out = run(CASE)
check("app ran", rc == 0, out[-200:] if rc else "")

# ---------------- PR echo ----------------
pr = {}
for m in re.finditer(r"prAlpha comp (\w+) T (%s) omega (%s) kappa (%s) "
                     r"alpha (%s) a (%s) b (%s) dadT (%s) mc (\d) twu (\d)"
                     % ((NUM,) * 7), out):
    pr[m.group(1)] = dict(alpha=float(m.group(5)), a=float(m.group(6)),
                          b=float(m.group(7)), dadT=float(m.group(8)),
                          twu=int(m.group(10)))
twud = {}
for m in re.finditer(r"prAlphaTwu comp (\w+) L (%s) M (%s) K (%s)"
                     % ((NUM,) * 3), out):
    twud[m.group(1)] = [float(m.group(2)), float(m.group(3)), float(m.group(4))]

check("every component echoed (PR)", set(pr) == set(comps),
      f"{sorted(pr)} vs {sorted(comps)}")
check("twu flag matches declaration",
      all(p["twu"] == (1 if "twu" in comps[k] else 0) for k, p in pr.items()))
check("prAlphaTwu line only for declared",
      set(twud) == {k for k, c in comps.items() if "twu" in c})

for name, c in comps.items():
    p = pr.get(name)
    if p is None:
        continue
    Rtc = R_GAS * c["Tc"]
    a0 = OMEGA_A_PR * Rtc * Rtc / c["Pc"]
    check(f"{name} b (PR, 1e-12)", near(p["b"], OMEGA_B_PR * Rtc / c["Pc"]))
    if "twu" in c:
        check(f"{name} coefficients echoed", twud.get(name) == c["twu"])
        alpha, dalpha = twu(c, T)
        check(f"{name} Twu alpha (PR, 1e-12)", near(p["alpha"], alpha),
              f"{p['alpha']!r} vs {alpha!r}")
        check(f"{name} Twu a (PR, 1e-12)", near(p["a"], a0 * alpha))
        check(f"{name} Twu dadT same arm (PR, 1e-12)",
              near(p["dadT"], a0 * dalpha), f"{p['dadT']!r}")
    else:
        alpha, dalpha = pr_soave(c, T)
        check(f"{name} fallback PR76 alpha bitwise", p["alpha"] == alpha,
              f"{p['alpha']!r} vs {alpha!r}")
        check(f"{name} fallback PR76 a bitwise", p["a"] == a0 * alpha)
        check(f"{name} fallback PR76 dadT bitwise", p["dadT"] == a0 * dalpha)

# Thern (2006) L, M=K=0 vs the Soave arm: d ln alpha / d Tr at Tr=1 is -L
# for Twu and -kappa for Soave (the quadratic's slope), and L > kappa here,
# so below Tr=1 the Twu arm is the STEEPER one: alpha_twu > alpha_soave --
# the deviation-DIRECTION pin the task asks for.
light = comps["light"]
Lthern = 0.48508 + 1.55171 * light["omega"] - 0.20065 * light["omega"] ** 2
check("light L is the Thern correlation (1e-6)",
      abs(twud["light"][0] - Lthern) < 1e-6,
      f"{twud['light'][0]!r} vs {Lthern!r}")
check("Thern L exceeds the PR76 kappa (slope premise)",
      Lthern > pr_kappa(light["omega"]))
check("Thern-L Twu alpha > Soave alpha at the scan Tr < 1",
      pr["light"]["alpha"] > pr_soave(light, T)[0] and pr["light"]["alpha"] > 1.0,
      f"{pr['light']['alpha']!r} vs {pr_soave(light, T)[0]!r}")

# ---------------- SRK echo ----------------
sk = {}
for m in re.finditer(r"srkAlpha comp (\w+) T (%s) omega (%s) m (%s) "
                     r"alpha (%s) a (%s) b (%s) dadT (%s) twu (\d)"
                     % ((NUM,) * 7), out):
    sk[m.group(1)] = dict(alpha=float(m.group(5)), a=float(m.group(6)),
                          b=float(m.group(7)), dadT=float(m.group(8)),
                          twu=int(m.group(9)))
sktwu = {}
for m in re.finditer(r"srkAlphaTwu comp (\w+) L (%s) M (%s) K (%s)"
                     % ((NUM,) * 3), out):
    sktwu[m.group(1)] = [float(m.group(2)), float(m.group(3)),
                         float(m.group(4))]

check("every component echoed (SRK)", set(sk) == set(comps))
check("srkAlphaTwu line only for declared",
      set(sktwu) == {k for k, c in comps.items() if "twu" in c})
for name, c in comps.items():
    s = sk.get(name)
    if s is None:
        continue
    Rtc = R_GAS * c["Tc"]
    a0 = OMEGA_A_SRK * Rtc * Rtc / c["Pc"]
    check(f"{name} b (SRK, 1e-12)", near(s["b"], OMEGA_B_SRK * Rtc / c["Pc"]))
    if "twu" in c:
        alpha, dalpha = twu(c, T)
        check(f"{name} Twu alpha (SRK, 1e-12)", near(s["alpha"], alpha))
        check(f"{name} Twu dadT (SRK, 1e-12)", near(s["dadT"], a0 * dalpha))
        # ONE alpha function serves both EOS: identical to the PR echo.
        check(f"{name} PR/SRK alpha identical (twu single source)",
              s["alpha"] == pr[name]["alpha"])
    else:
        alpha, dalpha = srk_soave(c, T)
        check(f"{name} fallback Soave alpha bitwise (SRK)",
              s["alpha"] == alpha, f"{s['alpha']!r} vs {alpha!r}")
        check(f"{name} fallback Soave dadT bitwise (SRK)",
              s["dadT"] == a0 * dalpha)

# ---------------- alpha(Tr=1) = 1 exactly ----------------
twin = src.replace("prAlpha { temperature %s; }" % re.search(
    r"prAlpha\s*\{\s*temperature (%s)" % NUM, src).group(1),
    "prAlpha { temperature %r; }" % TC_HEAVY).replace(
    "srkAlpha { temperature %s; }" % re.search(
        r"srkAlpha\s*\{\s*temperature (%s)" % NUM, src).group(1),
    "srkAlpha { temperature %r; }" % TC_HEAVY)
rc2, out2 = run(write_tmp("/tmp/_cf_twu_tc.dict", twin))
check("Tr=1 twin ran", rc2 == 0)
got = {}
for kind, rx in (("pr", r"prAlpha comp (\w+) T %s.*?alpha (%s)" % (NUM, NUM)),
                 ("srk", r"srkAlpha comp (\w+) T %s.*?alpha (%s)" % (NUM, NUM))):
    for m in re.finditer(rx, out2):
        got.setdefault(kind, {})[m.group(1)] = float(m.group(2))
check("PR alpha(Tr=1) == 1 bitwise", got.get("pr", {}).get("heavy") == 1.0,
      repr(got.get("pr", {}).get("heavy")))
check("SRK alpha(Tr=1) == 1 bitwise", got.get("srk", {}).get("heavy") == 1.0,
      repr(got.get("srk", {}).get("heavy")))

# ---------------- volume translation ----------------
# effective c: declared shiftC, or the Peneloux estimate from zra
eff = {}
for name, c in comps.items():
    if "shiftC" in c:
        eff[name] = c["shiftC"]
    elif "zra" in c:
        eff[name] = 0.40768 * R_GAS * c["Tc"] / c["Pc"] * (0.29441 - c["zra"])
echoC = {}
for m in re.finditer(r"shiftC comp (\w+) c (%s) (peneloux zra (%s)|declared)"
                     % (NUM, NUM), out):
    echoC[m.group(1)] = (float(m.group(2)), m.group(4) is not None)
check("shift echo covers exactly the shifted components",
      set(echoC) == set(eff), f"{sorted(echoC)} vs {sorted(eff)}")
for name, c in eff.items():
    got_c, is_pen = echoC.get(name, (None, None))
    check(f"{name} effective c echoed (1e-12)",
          got_c is not None and near(got_c, c), f"{got_c!r} vs {c!r}")
    check(f"{name} provenance flag", is_pen == ("zra" in comps[name]))

# VLE invariance: strip ONLY the shift declarations; the flash lines must be
# byte-identical, the density lines must move.
noshift = re.sub(r"\s*(shiftC|zra)\s+%s;" % NUM, "", src)
rc3, out3 = run(write_tmp("/tmp/_cf_twu_noshift.dict", noshift))
check("shift-stripped twin ran", rc3 == 0)
pat = re.compile(r"pvt (flash .*|x \w+ .*|y \w+ .*)$")
a = [m.group(1) for m in (pat.search(l) for l in out.splitlines()) if m]
b = [m.group(1) for m in (pat.search(l) for l in out3.splitlines()) if m]
check("VLE lines bitwise identical with/without translation",
      len(a) > 0 and a == b, f"{len(a)} lines")

# density translation: 1/rho' = M/rho_EoS - cMix, per phase and pressure
def phases(text):
    fl = [m for m in re.finditer(r"pvt flash T %s p (%s)" % (NUM, NUM), text)]
    liq = re.findall(r"pvt liquid rho (%s) M (%s)(?: cMix (%s) vEos (%s))?"
                     % ((NUM,) * 4), text)
    vap = re.findall(r"pvt vapour rho (%s) M (%s)(?: cMix (%s) vEos (%s))?"
                     % ((NUM,) * 4), text)
    return fl, liq, vap

fl_s, liq_s, vap_s = phases(out)
fl_n, liq_n, vap_n = phases(out3)
check("same number of reported states",
      len(fl_s) == len(fl_n) == len(liq_s) == len(vap_s))
xlines = re.findall(r"pvt (x|y) (\w+) (%s)" % NUM, out)
for k in range(len(liq_s)):
    # rebuild the phase compositions from the x/y echoes (feed order)
    xs, ys = {}, {}
    for tag, name, v in xlines[k * 2 * len(comps):(k + 1) * 2 * len(comps)]:
        (xs if tag == "x" else ys)[name] = float(v)
    for tag, sh, ns in (("liquid", liq_s[k], liq_n[k]),
                        ("vapour", vap_s[k], vap_n[k])):
        rho, M, cMix, vEos = (float(sh[0]), float(sh[1]),
                              float(sh[2]), float(sh[3]))
        rhoEos = float(ns[0])
        cph = sum((xs if tag == "liquid" else ys)[n] * eff.get(n, 0.0)
                  for n in comps)
        check(f"{tag} p#{k} cMix = sum x c (1e-12)", near(cMix, cph),
              f"{cMix!r} vs {cph!r}")
        check(f"{tag} p#{k} vEos = M/rho_EoS (1e-12)", near(vEos, M / rhoEos))
        check(f"{tag} p#{k} M/rho' = vEos - cMix (1e-12)",
              near(M / rho, vEos - cMix))
        check(f"{tag} p#{k} density actually moved", rho != rhoEos)

# ---------------- refusals ----------------
def refuse(name, text, needle=None):
    rcx, ex = run(write_tmp("/tmp/_cf_twu_bad.dict", text))
    check(name, rcx != 0 and (needle is None or needle in ex), ex[-120:])

refuse("reject twuAlpha with 2 coefficients",
       src.replace("twuAlpha (0.7500 0.1500 0.0500);",
                   "twuAlpha (0.7500 0.1500);"), "twuAlpha")
refuse("reject twuAlpha with 4 coefficients",
       src.replace("twuAlpha (0.7500 0.1500 0.0500);",
                   "twuAlpha (0.7500 0.1500 0.0500 0.01);"))
refuse("reject twuAlpha with a non-finite coefficient",
       src.replace("twuAlpha (0.7500 0.1500 0.0500);",
                   "twuAlpha (0.7500 1e999 0.0500);"), "finite")
refuse("reject mcAlpha together with twuAlpha",
       src.replace("twuAlpha (0.7500 0.1500 0.0500);",
                   "mcAlpha (0.4 0.1 0.02); twuAlpha (0.75 0.15 0.05);"),
       "mcAlpha")
refuse("reject shiftC together with zra",
       src.replace("shiftC 3.0e-5;", "shiftC 3.0e-5; zra 0.26;"), "zra")
refuse("reject unknown component key",
       src.replace("zra 0.2763;", "zrra 0.2763;"), "unknown")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
