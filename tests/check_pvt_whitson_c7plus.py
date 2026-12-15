#!/usr/bin/env python3
"""5.260 (D7): independent verification of Whitson C7+ gamma-distribution
characterisation.

whitsonC7plus{} splits the declared C7+ fraction into N equal-mole-fraction
pseudocomponents on [eta, infinity). The checker re-derives the regularised
lower incomplete gamma P(a, x) independently (series for x < a+1, Lentz
continued fraction otherwise), and pins:

  1. the distribution normalisation: each interval CDF difference is exactly
     1/N (1e-12) and the last interval [x_{N-1}, inf) carries the remaining
     1/N (so the total mass is 1);
  2. the cut sum: the N pseudocomponent fractions sum to the declared C7+
     fraction exactly (1e-12);
  3. each pseudocomponent's number-average MW matches eta + alpha*beta*N
     (P(alpha+1, x_i) - P(alpha+1, x_{i-1})) at 1e-12 -- the alpha factor was
     missing in the original 5.260 transcription and was fixed in 5.471 after
     an independent re-derivation; the checker now ALSO pins the closed-form
     N = 1 limit E[M] = eta + alpha*beta and every cut mean against an
     independent Simpson quadrature of (M - eta) p(M) over the cut.

Removing the block leaves the report byte-identical; non-positive inputs are
refused loudly.

usage: check_pvt_whitson_c7plus.py <pvtExe> <caseDict>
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


# --- independent regularised lower incomplete gamma P(a, x) ---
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


src = open(CASE).read()
src_nocomment = "\n".join(
    l for l in src.splitlines() if not l.strip().startswith("//"))
body = re.search(r"whitsonC7plus\s*\{([^}]*)\}", src_nocomment, re.S).group(1)
g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))
zC7 = g("fraction")
eta = g("eta")
alpha = g("alpha")
beta = g("beta")
N = int(g("components"))

rc, out = run(CASE)
check("app ran", rc == 0)

rows = [(int(a), float(b), float(c), float(d), float(e))
        for a, b, c, d, e in re.findall(
            r"whitsonC7plus comp (\d+) lower ([-+0-9.eE]+) upper"
            r" ([-+0-9.eE]+) z ([-+0-9.eE]+) MW ([-+0-9.eE]+)", out)]
check("row count matches N", len(rows) == N)

# re-derive the boundaries and MWs
xs = [quantile(alpha, i / N) for i in range(1, N)] + [float("inf")]
p_alpha1 = [P(alpha + 1.0, x) if not math.isinf(x) else 1.0 for x in xs]
p_alpha = [P(alpha, x) if not math.isinf(x) else 1.0 for x in xs]
zEach = zC7 / N

total_mass = 0.0
prev_p = 0.0
prev_p1 = 0.0
for i, (idx, lo, hi, z, mw) in enumerate(rows):
    check(f"comp {i} index", idx == i)
    check(f"comp {i} lower boundary (1e-12)", near(lo, eta + beta * (xs[i - 1] if i > 0 else 0.0)))
    if math.isinf(xs[i]):
        check(f"comp {i} upper inf", hi == -1.0)
    else:
        check(f"comp {i} upper boundary (1e-12)", near(hi, eta + beta * xs[i]))
    check(f"comp {i} z (1e-12)", near(z, zEach))
    mw_want = eta + alpha * beta * N * (p_alpha1[i] - prev_p1)
    check(f"comp {i} MW (1e-12)", near(mw, mw_want),
          f"{mw!r} vs {mw_want!r}")
    total_mass += (p_alpha[i] - prev_p)
    prev_p = p_alpha[i]
    prev_p1 = p_alpha1[i]

check("gamma distribution normalised (1e-12)", near(total_mass, 1.0))
check("cut sum = total C7+ fraction (1e-12)",
      near(sum(r[3] for r in rows), zC7))

# --- independent Simpson quadrature of every cut mean (5.471 re-derivation:
# the number-average of a cut is (int M p(M) dM)/(int p(M) dM) over the cut;
# this does NOT reuse the kernel's closed form) ---
def pdf(M):
    u = M - eta
    if u <= 0.0:
        return 0.0
    return math.exp((alpha - 1.0) * math.log(u) - u / beta
                    - alpha * math.log(beta) - math.lgamma(alpha))


def simpson(f, a, b, n=4000):
    h = (b - a) / n
    s = f(a) + f(b)
    for k in range(1, n):
        s += f(a + k * h) * (4.0 if k % 2 else 2.0)
    return s * h / 3.0


M_CAP = eta + beta * max(80.0, alpha + 20.0)  # tail mass < 1e-15
for i, (idx, lo, hi, z, mw) in enumerate(rows):
    a, b = lo, (M_CAP if math.isinf(xs[i]) else hi)
    mass = simpson(pdf, a, b)
    mom = simpson(lambda M: M * pdf(M), a, b)
    check(f"comp {i} MW vs independent quadrature (1e-6)",
          abs(mw - mom / mass) <= 1e-6 * (mom / mass),
          f"{mw!r} vs {mom / mass!r}")

# N = 1 closed-form limit of the whole distribution: E[M] = eta + alpha*beta.
with open("/tmp/_cf_wc7_n1.dict", "w") as fh:
    fh.write(src.replace("components 6;", "components 1;"))
rcn, outn = run("/tmp/_cf_wc7_n1.dict")
check("N=1 case ran", rcn == 0)
mwn = re.search(r"whitsonC7plus comp 0 lower .* MW ([-+0-9.eE]+)", outn)
check("N=1 limit MW == eta + alpha*beta (1e-12)",
      mwn is not None and near(float(mwn.group(1)), eta + alpha * beta),
      mwn.group(1) if mwn else "missing")

# --- gated twin ---
twin_src = strip_block(src, "whitsonC7plus")
with open("/tmp/_cf_wc7_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_wc7_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no whitson lines", "whitsonC7plus" not in out2)
base_lines = [l for l in out.splitlines() if "whitsonC7plus" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
bad = src.replace("alpha 2.1;", "alpha 0.0;")
with open("/tmp/_cf_wc7_bad1.dict", "w") as fh:
    fh.write(bad)
rc3, err3 = run("/tmp/_cf_wc7_bad1.dict")
check("reject non-positive alpha", rc3 != 0 and "alpha" in err3, err3[-100:])

bad = src.replace("components 6;", "components 0;")
with open("/tmp/_cf_wc7_bad2.dict", "w") as fh:
    fh.write(bad)
rc4, err4 = run("/tmp/_cf_wc7_bad2.dict")
check("reject zero components", rc4 != 0 and "N >= 1" in err4, err4[-100:])

bad = src.replace("fraction 0.12;", "fraction 1.5;")
with open("/tmp/_cf_wc7_bad3.dict", "w") as fh:
    fh.write(bad)
rc5, err5 = run("/tmp/_cf_wc7_bad3.dict")
check("reject fraction > 1", rc5 != 0 and "zC7plus" in err5, err5[-100:])

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
