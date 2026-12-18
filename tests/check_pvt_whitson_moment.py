#!/usr/bin/env python3
"""5.542 (PVTWINV): independent verification of the Whitson n/C/S three-family
moment inverse (src/pvt/src/whitsonC7plus.cpp,
whitsonC7plusGammaSplitFamiliesFromMoments; pvtApp `whitsonC7plusFamilies`).

The base deck declares the three shifted-gamma family shapes (alpha, beta, eta,
components) and the overall C7+ moments Mn/Mw, but NOT the family fractions.
The checker never uses the kernel's algebra: it reads the deck, recomputes each
family's closed moments, solves the 3x3 system
    sum F = 1,  sum F Mn_f = Mn,  sum F Mn_f Mw_f = Mn Mw
independently, rebuilds the regularised incomplete gamma P(a,x) and every
family's equal-mole cut table in Python, and pins against the app's 17-digit
`momentFit`, `cut` and `family` lines:

  * recovered fractions vs the independent solution at 1e-12, each in (0,1],
    sum = 1; family Mn/Mw closed forms at 1e-12;
  * momentFit Mn/Mw vs the declared moments, residuals ~0 (1e-10);
  * every cut lower/upper boundary, z and number-average MW at 1e-12, cut sums
    equal F_f * zC7plus and total cut sum equal C7+ fraction;
  * a second moment target (a different positive split) and the round trip:
    typing the recovered fractions into the declared-fraction mode reproduces
    the same cut table (1e-12);
  * loud refusals: only Mn or only Mw, both moments and a family fraction, no
    fractions and no moments, a missing family fraction in declared mode,
    unknown top-level/family keys, Mw <= Mn, non-positive Mn/Mw, singular
    family shapes, moments with no positive split, fewer than three families,
    zero components or non-positive alpha;
  * stripping the block leaves a clean run with no whitsonC7plusFamilies line.

usage: check_pvt_whitson_moment.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PVT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)
SRC = open(CASE, encoding="utf-8").read()
TMP = tempfile.mkdtemp(prefix="chflow-whitson-moment-")

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-15):
    return abs(got - want) <= rtol * abs(want) + atol


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([PVT_EXE, path], capture_output=True, text=True)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


# --- independent regularised lower incomplete gamma P(a, x) -----------------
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


# --- deck parsing / editing (one-line entries) ------------------------------
def block_end(text, open_pos):
    depth = 0
    for i in range(open_pos, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return i + 1
    raise SystemExit("checker: unbalanced block")


def families_body(text):
    i = text.index("families")
    j = text.index("{", i)
    k = block_end(text, j)
    return j + 1, k - 1


def parse_family_specs(text):
    a, b = families_body(text)
    out = []
    for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", text[a:b]):
        body = m.group(2)

        def num(k):
            return float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))

        out.append(dict(name=m.group(1), alpha=num("alpha"), beta=num("beta"),
                        eta=num("eta"), N=int(num("components"))))
    return out


zc = float(re.search(r"(?m)^[ \t]*fraction\s+([-+0-9.eE]+)\s*;", SRC).group(1))
fams = parse_family_specs(SRC)
check("deck declares three families", len(fams) == 3, f"{len(fams)}")
check("deck has no family fractions (moment mode)",
      all("fraction" not in m.group(2) for m in
          re.finditer(r"(\w+)\s*\{([^}]*)\}", SRC[families_body(SRC)[0]:families_body(SRC)[1]])))


def set_moments(text, Mn=None, Mw=None):
    if Mn is not None:
        text = re.sub(r"(?m)^([ \t]*)Mn\s+[-+0-9.eE]+\s*;",
                      lambda m: "%sMn %.17g;" % (m.group(1), Mn), text, count=1)
    if Mw is not None:
        text = re.sub(r"(?m)^([ \t]*)Mw\s+[-+0-9.eE]+\s*;",
                      lambda m: "%sMw %.17g;" % (m.group(1), Mw), text, count=1)
    return text


def drop_line(text, key):
    new, n = re.subn(r"(?m)^[ \t]*" + key + r"\s+[-+0-9.eE]+\s*;\n?", "", text, count=1)
    if n != 1:
        raise SystemExit("checker: cannot drop line " + key)
    return new


def set_family_field(text, name, field, value_text):
    a, b = families_body(text)
    body = text[a:b]
    m = re.search(r"(" + name + r"\s*\{)([^}]*)(\})", body)
    if not m:
        raise SystemExit("checker: family " + name + " not found")
    inner = m.group(2)
    if re.search(r"\b" + field + r"\s+[-+0-9.eE]+\s*;", inner):
        inner = re.sub(r"\b" + field + r"\s+[-+0-9.eE]+\s*;",
                       "%s %s;" % (field, value_text), inner, count=1)
    else:
        inner = " " + field + " " + value_text + ";" + inner
    return text[:a] + body[:m.start()] + m.group(1) + inner + m.group(3) + body[m.end():] + text[b:]


def declared_twin(text, fractions):
    t = drop_line(drop_line(text, "Mn"), "Mw")
    for name, F in zip([f["name"] for f in fams], fractions):
        t = set_family_field(t, name, "fraction", "%.17g" % F)
    return t


# --- independent moments + 3x3 solve ----------------------------------------
def family_moments(f):
    a, b, e = f["alpha"], f["beta"], f["eta"]
    mn = e + a * b
    m2 = e * e + 2 * e * a * b + a * (a + 1.0) * b * b
    return mn, m2, m2 / mn


def solve_fractions(Mn, Mw, fams):
    mn = [family_moments(f)[0] for f in fams]
    m2 = [family_moments(f)[1] for f in fams]
    A = [[1.0, 1.0, 1.0, 1.0],
         [mn[0], mn[1], mn[2], Mn],
         [m2[0], m2[1], m2[2], Mn * Mw]]
    for col in range(3):
        p = max(range(col, 3), key=lambda r: abs(A[r][col]))
        if abs(A[p][col]) <= 1e-12:
            return None
        A[col], A[p] = A[p], A[col]
        d = A[col][col]
        A[col] = [x / d for x in A[col]]
        for r in range(3):
            if r != col:
                fac = A[r][col]
                A[r] = [x - fac * y for x, y in zip(A[r], A[col])]
    return [A[i][3] for i in range(3)]


def parse_result(out):
    fit = re.search(r"momentFit Mn (\S+) Mw (\S+) residualMn (\S+) residualMw (\S+)", out)
    fam_lines = {}
    for m in re.finditer(
            r"pvt whitsonC7plusFamilies family (\w+) fraction (\S+) components (\d+)"
            r" Mn (\S+) Mw (\S+)", out):
        fam_lines[m.group(1)] = (float(m.group(2)), int(m.group(3)),
                                 float(m.group(4)), float(m.group(5)))
    cuts = {}
    for m in re.finditer(
            r"pvt whitsonC7plusFamilies cut (\w+) (\d+) lower (\S+) upper (\S+)"
            r" z (\S+) MW (\S+)", out):
        cuts.setdefault(m.group(1), []).append(
            (int(m.group(2)), float(m.group(3)), float(m.group(4)),
             float(m.group(5)), float(m.group(6))))
    sz = re.search(r"pvt whitsonC7plusFamilies sum fraction (\S+) sum z (\S+)", out)
    return fit, fam_lines, cuts, sz


# --- arm 1: base moment inverse ---------------------------------------------
m_match = re.search(r"(?m)^[ \t]*Mn\s+([-+0-9.eE]+)\s*;", SRC)
w_match = re.search(r"(?m)^[ \t]*Mw\s+([-+0-9.eE]+)\s*;", SRC)
Mn0, Mw0 = float(m_match.group(1)), float(w_match.group(1))
F0 = solve_fractions(Mn0, Mw0, fams)
check("independent 3x3 solve gives a positive split",
      F0 is not None and all(0 < x <= 1 for x in F0), str(F0))
rc0, out0 = run(SRC, "base")
check("app ran", rc0 == 0)
fit, flines, cuts, sz = parse_result(out0)
check("momentFit line present", fit is not None)
check("family lines for all three families", len(flines) == 3 and len(cuts) == 3)

if F0 is not None:
    check("recovered fractions sum to 1 (1e-12)", near(sum(F0), 1.0, 1e-12))
    if fit:
        check("momentFit Mn matches declared Mn (1e-12)",
              near(float(fit.group(1)), Mn0))
        check("momentFit Mw matches declared Mw (1e-12)",
              near(float(fit.group(2)), Mw0))
        check("momentFit residual Mn ~ 0 (1e-10)",
              abs(float(fit.group(3))) <= 1e-10 * Mn0)
        check("momentFit residual Mw ~ 0 (1e-10)",
              abs(float(fit.group(4))) <= 1e-10 * Mw0)
    for fi, f in enumerate(fams):
        name = f["name"]
        check(f"{name} family line present", name in flines)
        if name not in flines:
            continue
        Fapp, nc, mnApp, mwApp = flines[name]
        mnExp, m2Exp, mwExp = family_moments(f)
        check(f"{name} recovered fraction vs independent solve (1e-12)",
              near(Fapp, F0[fi]), f"{Fapp!r} vs {F0[fi]!r}")
        check(f"{name} components / Mn closed form",
              nc == f["N"] and near(mnApp, mnExp))
        check(f"{name} Mw closed form (1e-12)", near(mwApp, mwExp))
        rows = cuts.get(name, [])
        check(f"{name} cut count", len(rows) == f["N"])
        a, b, e = f["alpha"], f["beta"], f["eta"]
        N = f["N"]
        xs = [quantile(a, i / N) for i in range(1, N)] + [float("inf")]
        prev = 0.0
        sumz = 0.0
        for i, (idx, lo, hi, z, mw) in enumerate(rows):
            check(f"{name} cut {i} index", idx == i)
            check(f"{name} cut {i} lower (1e-12)",
                  near(lo, e + b * (xs[i - 1] if i else 0.0)))
            if math.isinf(xs[i]):
                check(f"{name} cut {i} upper inf -> -1", hi == -1.0)
            else:
                check(f"{name} cut {i} upper (1e-12)", near(hi, e + b * xs[i]))
            check(f"{name} cut {i} z = F*zC/N (1e-12)",
                  near(z, F0[fi] * zc / N))
            p1 = 1.0 if math.isinf(xs[i]) else P(a + 1.0, xs[i])
            check(f"{name} cut {i} MW closed (1e-12)",
                  near(mw, e + a * b * N * (p1 - prev)))
            prev = p1
            sumz += z
        check(f"{name} cut z sum == F*zC (1e-12)", near(sumz, F0[fi] * zc))
    if sz:
        check("sum fraction == 1 (1e-12)", near(float(sz.group(1)), 1.0))
        check("sum z == C7+ fraction (1e-12)", near(float(sz.group(2)), zc))

# --- arm 2: another moment pair; round trip into declared-fraction mode -----
Mn2, Mw2 = 161.1, 177.55090006207323
F2 = solve_fractions(Mn2, Mw2, fams)
check("arm2 independent solve positive", F2 is not None and all(0 < x <= 1 for x in F2),
      str(F2))
rc2, out2 = run(set_moments(SRC, Mn2, Mw2), "arm2")
check("arm2 runs", rc2 == 0)
fit2, flines2, cuts2, _ = parse_result(out2)
if fit2 and F2 is not None:
    check("arm2 momentFit matches target", near(float(fit2.group(1)), Mn2)
          and near(float(fit2.group(2)), Mw2))
    for i, f in enumerate(fams):
        got = flines2.get(f["name"], (None,))[0]
        check(f"arm2 {f['name']} fraction vs independent (1e-12)",
              got is not None and near(got, F2[i], 1e-12), f"{got!r} vs {F2[i]!r}")

if F0 is not None:
    twin = declared_twin(SRC, F0)
    rcT, outT = run(twin, "twin")
    check("round-trip declared-fraction twin runs", rcT == 0)
    check("declared twin prints no momentFit line", "momentFit" not in outT)
    _, _, cutsT, _ = parse_result(outT)
    same = True
    for f in fams:
        a0 = cuts.get(f["name"], [])
        a1 = cutsT.get(f["name"], [])
        if len(a0) != len(a1):
            same = False
            break
        for r0, r1 in zip(a0, a1):
            if not all(near(x, y, 1e-12) for x, y in zip(r0[1:], r1[1:])):
                same = False
    check("round-trip declared-fraction cuts match the inverse split (1e-12)", same)

# --- refusals ---------------------------------------------------------------
def refusal(tag, text, needle):
    rc, out = run(text, tag)
    ok = rc != 0 and needle in out
    last = out.strip().splitlines()[-1] if out.strip() else "<no output>"
    check("refusal " + tag, ok, needle if ok else last[-180:])


refusal("only_Mn", drop_line(SRC, "Mw"), "needs both Mn and Mw")
refusal("only_Mw", drop_line(SRC, "Mn"), "needs both Mn and Mw")
refusal("both_moments_and_fraction",
        set_family_field(SRC, "n", "fraction", "0.5"),
        "declares both Mn/Mw and a family fraction")
no_mom = set_family_field(drop_line(drop_line(SRC, "Mn"), "Mw"), "n", "fraction", "0.5")
no_mom = set_family_field(no_mom, "C", "fraction", "0.3")
refusal("partial_fractions_declared", no_mom, "family 'S' declares no fraction")
no_frac = drop_line(drop_line(SRC, "Mn"), "Mw")
refusal("no_fraction_no_moment", no_frac, "declares no family fraction and no Mn/Mw")
refusal("unknown_top_key", SRC.replace("    families\n", "    foo 1;\n    families\n", 1),
        "unknown entry 'foo'")
refusal("unknown_family_key",
        set_family_field(SRC, "n", "offset", "1.0").replace("offset 1.0;", "offset 1.0;", 1)
        if False else SRC.replace("beta 40.0;", "beta 40.0; offset 1.0;", 1),
        "has an unknown entry 'offset'")
refusal("Mw_le_Mn", set_moments(SRC, Mw=Mn0), "needs Mw > Mn")
refusal("Mn_zero", set_moments(SRC, Mn=0.0).replace("Mn 0;", "Mn 0;", 1),
        "finite positive Mn")
refusal("Mw_negative", set_moments(SRC, Mw=-183.0), "finite positive Mw")
identical_shapes = SRC
for nm in ("C", "S"):
    identical_shapes = set_family_field(identical_shapes, nm, "alpha", "2.0")
    identical_shapes = set_family_field(identical_shapes, nm, "beta", "40.0")
    identical_shapes = set_family_field(identical_shapes, nm, "eta", "98.0")
refusal("singular_shapes", identical_shapes, "moment inverse is singular")
refusal("no_positive_split", set_moments(SRC, 170.0, 186.0),
        "gives no positive three-family split")
no_s = re.sub(r"(?m)^[ \t]*S\s*\{[^}]*\}\s*$", "", SRC, count=1)
refusal("two_families", no_s, "needs exactly three families")
refusal("zero_components", set_family_field(SRC, "n", "components", "0").replace(
    "components 0.0;", "components 0;"), "needs at least one component")
refusal("zero_alpha", set_family_field(SRC, "n", "alpha", "0.0"),
        "needs finite alpha > 0, beta > 0, eta >= 0")

# gated twin: remove the whole whitsonC7plusFamilies block
i = SRC.index("whitsonC7plusFamilies")
j = SRC.index("{", i)
k = block_end(SRC, j)
stripped = SRC[:i] + SRC[k:]
rcS, outS = run(stripped, "stripped")
check("stripped deck runs", rcS == 0)
check("stripped deck prints no whitsonC7plusFamilies line",
      "whitsonC7plusFamilies" not in outS)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
