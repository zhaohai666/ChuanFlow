#!/usr/bin/env python3
"""5.471 (PVT): independent verification of the Whitson n/C/S three-family
splitting of the C7+ (src/pvt/src/whitsonC7plus.cpp,
whitsonC7plusGammaSplitFamilies).

The kernel superposes three DECLARED family fractions (n/C/S, sum = 1) on
their own shifted gamma number distributions and splits each family with the
verified 5.260 equal-mole kernel. The checker never reads the kernel's own
steps: it re-derives the regularised incomplete gamma independently, rebuilds
every family's cut table in Python, and pins:

  * per-family cut boundaries, equal-mole fractions F_f*zC7plus/N_f and
    number-average MWs eta + alpha*beta*N*dP(alpha+1) at 1e-12;
  * the family mole-fraction constraint: sum F_f == 1 (1e-12) and the total
    cut sum == the declared C7+ fraction (1e-12);
  * GOLDEN closed shifted-gamma moments Mn = eta + alpha*beta and
    Mw = (eta^2 + 2 eta alpha beta + alpha (alpha+1) beta^2)/(eta+alpha beta),
    both cross-checked against an independent Simpson quadrature (1e-6);
  * FAMILY INDEPENDENCE (app-vs-app golden): each family's cut table is
    identical to running that family alone through the 5.260 whitsonC7plus
    block with fraction F_f*zC7plus;
  * directionality: Mw > Mn strictly, cut MWs strictly increasing;
  * loud rejections: family fractions not summing to 1, a non-positive family
    fraction, an unknown family key, fewer than three families;
  * gated twin: stripping the block leaves every other line byte-identical.

usage: check_pvt_whitson_ncs.py <pvtExe> <caseDict>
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


def near(got, want, rtol=1e-12, atol=1e-15):
    return abs(got - want) <= rtol * abs(want) + atol


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


# --- independent regularised lower incomplete gamma P(a, x) (series + Lentz) -
EPS = 1.0e-15
FP_MIN = 1.0e-300


def _gammaQ(a, x):
    b = x + 1.0 - a
    c = 1.0 / FP_MIN
    d = 1.0 / b
    h = d
    for i in range(1, 1001):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < FP_MIN:
            d = FP_MIN
        c = b + an / c
        if abs(c) < FP_MIN:
            c = FP_MIN
        d = 1.0 / d
        del_ = d * c
        h *= del_
        if abs(del_ - 1.0) < EPS:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def P(a, x):
    if x == 0.0:
        return 0.0
    if x < a + 1.0:
        ap = a
        s = 1.0 / a
        d = s
        for _ in range(1000):
            ap += 1.0
            d *= x / ap
            s += d
            if abs(d) < abs(s) * EPS:
                break
        return s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    return 1.0 - _gammaQ(a, x)


def quantile(a, target):
    lo, hi = 0.0, max(1.0, a + 1.0)
    while P(a, hi) < target:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if P(a, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --- parse the declared families ------------------------------------------
def strip_block(text, key):
    i = text.index(key)
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
        j += 1
    raise SystemExit("unbalanced block: " + key)


def parse_families(text):
    body = re.search(r"whitsonC7plusFamilies\s*\{(.*?)\n\}", text, re.S).group(1)
    zc = float(re.search(r"fraction\s+([-+0-9.eE]+)\s*;", body).group(1))
    fbody = re.search(r"families\s*\{(.*?)\n {4}\}", body, re.S).group(1)
    fams = []
    for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", fbody):
        g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;",
                                      m.group(2)).group(1))
        fams.append(dict(name=m.group(1), fraction=g("fraction"),
                         alpha=g("alpha"), beta=g("beta"), eta=g("eta"),
                         N=int(g("components"))))
    return zc, fams


zC7, fams = parse_families(src)
check("three families declared", len(fams) == 3, f"{len(fams)}")
check("family fractions sum to 1 (1e-12)",
      abs(sum(f["fraction"] for f in fams) - 1.0) <= 1e-12)

rc, out = run(CASE)
check("app ran", rc == 0)

# --- per-family independent re-derivation at 1e-12 -------------------------
sumZ = 0.0
for f in fams:
    zf = f["fraction"] * zC7
    N = f["N"]
    zEach = zf / N
    xs = [quantile(f["alpha"], i / N) for i in range(1, N)] + [float("inf")]
    p1 = [P(f["alpha"] + 1.0, x) if not math.isinf(x) else 1.0 for x in xs]
    rows = []
    for m in re.finditer(r"pvt whitsonC7plusFamilies cut " + f["name"] +
                         r" (\d+) lower ([-+0-9.eE]+) upper ([-+0-9.eE]+)"
                         r" z ([-+0-9.eE]+) MW ([-+0-9.eE]+)", out):
        rows.append((int(m.group(1)), float(m.group(2)), float(m.group(3)),
                     float(m.group(4)), float(m.group(5))))
    check(f"{f['name']} cut count", len(rows) == N, f"{len(rows)} vs {N}")
    prev = 0.0
    for i, (idx, lo, hi, z, mw) in enumerate(rows):
        check(f"{f['name']} cut {i} index", idx == i)
        check(f"{f['name']} cut {i} lower (1e-12)",
              near(lo, f["eta"] + f["beta"] * (xs[i - 1] if i else 0.0)))
        if math.isinf(xs[i]):
            check(f"{f['name']} cut {i} upper inf", hi == -1.0)
        else:
            check(f"{f['name']} cut {i} upper (1e-12)",
                  near(hi, f["eta"] + f["beta"] * xs[i]))
        check(f"{f['name']} cut {i} z (1e-12)", near(z, zEach))
        check(f"{f['name']} cut {i} MW (1e-12)",
              near(mw, f["eta"] + f["alpha"] * f["beta"] * N * (p1[i] - prev)))
        prev = p1[i]
        sumZ += z
    check(f"{f['name']} cut sum == F_f * zC7plus (1e-12)",
          near(sum(r[3] for r in rows), zf))

check("total cut sum == declared C7+ fraction (1e-12)", near(sumZ, zC7))

# --- GOLDEN closed shifted-gamma moments + independent quadrature ----------
for f in fams:
    e = re.search(r"pvt whitsonC7plusFamilies family " + f["name"] +
                  r" fraction ([-+0-9.eE]+) components (\d+) Mn ([-+0-9.eE]+)"
                  r" Mw ([-+0-9.eE]+)", out)
    check(f"{f['name']} family line echoed", e is not None)
    if not e:
        continue
    fr, nc, mn, mw = float(e.group(1)), int(e.group(2)), float(e.group(3)), \
        float(e.group(4))
    check(f"{f['name']} fraction echoed", fr == f["fraction"] and nc == f["N"])
    a, b, eta = f["alpha"], f["beta"], f["eta"]
    mn_closed = eta + a * b
    mw_closed = (eta * eta + 2 * eta * a * b + a * (a + 1) * b * b) / mn_closed
    check(f"{f['name']} Mn closed form (1e-12)", near(mn, mn_closed),
          f"{mn!r} vs {mn_closed!r}")
    check(f"{f['name']} Mw closed form (1e-12)", near(mw, mw_closed),
          f"{mw!r} vs {mw_closed!r}")

    def simpson(g, x0, x1, n=6000):
        h = (x1 - x0) / n
        s = g(x0) + g(x1)
        for k in range(1, n):
            s += g(x0 + k * h) * (4.0 if k % 2 else 2.0)
        return s * h / 3.0

    # Moments of the shifted gamma in x = (M - eta)/beta via the substitution
    # x = t^2: int x^(a+j-1) e^-x dx = int 2 t^(2a+2j-1) e^-t^2 dt, a SMOOTH
    # integrand for every a > 0 (no kink at the cut edge), so plain Simpson
    # converges to round-off. Tail beyond X = max(90, a+30) carries < 1e-15.
    X = max(90.0, a + 30.0)
    T = math.sqrt(X)
    lg = math.lgamma(a)

    def mx(j):
        return simpson(
            lambda t: 2.0 * math.exp((2 * a + 2 * j - 1) * math.log(max(t, 1e-300))
                                     - t * t - lg), 0.0, T)

    m0, m1, m2 = mx(0), mx(1), mx(2)
    mn_quad = eta + b * m1 / m0
    mw_quad = (eta * eta + 2 * eta * b * m1 / m0 + b * b * m2 / m0) / mn_quad
    check(f"{f['name']} Mn vs quadrature (1e-9)",
          abs(mn - mn_quad) <= 1e-9 * mn_quad, f"{mn!r} vs {mn_quad!r}")
    check(f"{f['name']} Mw vs quadrature (1e-8)",
          abs(mw - mw_quad) <= 1e-8 * mw_quad, f"{mw!r} vs {mw_quad!r}")
    check(f"{f['name']} Mw > Mn (directional)", mw > mn, f"{mw} vs {mn}")

# --- cut MWs strictly increasing per family (directional) ------------------
for f in fams:
    mws = [float(m.group(1)) for m in re.finditer(
        r"pvt whitsonC7plusFamilies cut " + f["name"] + r" \d+ lower"
        r" [-+0-9.eE]+ upper [-+0-9.eE]+ z [-+0-9.eE]+ MW ([-+0-9.eE]+)", out)]
    check(f"{f['name']} cut MWs strictly increasing",
          all(y > x for x, y in zip(mws, mws[1:])), f"{mws}")

# --- FAMILY INDEPENDENCE: family alone through the 5.260 block -------------
for f in fams:
    twin = strip_block(src, "whitsonC7plusFamilies")
    twin += ("\nwhitsonC7plus { fraction %.17g; eta %.17g; alpha %.17g;"
             " beta %.17g; components %d; }\n"
             % (f["fraction"] * zC7, f["eta"], f["alpha"], f["beta"], f["N"]))
    path = f"/tmp/_cf_ncs_alone_{f['name']}.dict"
    with open(path, "w") as fh:
        fh.write(twin)
    rc2, out2 = run(path)
    check(f"{f['name']} alone ran", rc2 == 0)
    alone = [(float(m.group(1)), float(m.group(2)))
             for m in re.finditer(
                 r"pvt whitsonC7plus comp \d+ lower [-+0-9.eE]+ upper"
                 r" [-+0-9.eE]+ z ([-+0-9.eE]+) MW ([-+0-9.eE]+)", out2)]
    fam = [(float(m.group(1)), float(m.group(2))) for m in re.finditer(
        r"pvt whitsonC7plusFamilies cut " + f["name"] + r" \d+ lower"
        r" [-+0-9.eE]+ upper [-+0-9.eE]+ z ([-+0-9.eE]+) MW ([-+0-9.eE]+)", out)]
    check(f"{f['name']} alone == family in split (bitwise)",
          alone == fam, f"{alone[:2]} vs {fam[:2]}")

# --- gated twin -------------------------------------------------------------
twin = strip_block(src, "whitsonC7plusFamilies")
with open("/tmp/_cf_ncs_twin.dict", "w") as fh:
    fh.write(twin)
rc3, out3 = run("/tmp/_cf_ncs_twin.dict")
check("twin ran", rc3 == 0)
check("twin byte-identical (family lines removed from the reference run)",
      out3 == "".join(l for l in out.splitlines(keepends=True)
                      if "whitsonC7plusFamilies" not in l))

# --- loud rejections ---------------------------------------------------------
bad = src.replace("n { fraction 0.55;", "n { fraction 0.65;")
with open("/tmp/_cf_ncs_badsum.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_ncs_badsum.dict")
check("reject family fractions not summing to 1",
      rc4 != 0 and "sum to 1" in err4, err4[-120:])

bad = src.replace("C { fraction 0.30;", "C { fraction 0.0;")
with open("/tmp/_cf_ncs_badf.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_ncs_badf.dict")
check("reject non-positive family fraction",
      rc5 != 0 and "fraction" in err5, err5[-120:])

bad = src.replace("eta 98.0;", "offset 98.0;")
with open("/tmp/_cf_ncs_badkey.dict", "w") as fh:
    fh.write(bad)
rc6, err6 = run("/tmp/_cf_ncs_badkey.dict")
check("reject unknown family key", rc6 != 0 and "offset" in err6, err6[-120:])

mS = re.search(r"\n {8}S \{[^}]*\}\n", src)
bad = src[:mS.start()] + src[mS.end():]
with open("/tmp/_cf_ncs_two.dict", "w") as fh:
    fh.write(bad)
rc7, err7 = run("/tmp/_cf_ncs_two.dict")
check("reject fewer than three families",
      rc7 != 0 and "three" in err7, err7[-120:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
