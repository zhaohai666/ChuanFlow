#!/usr/bin/env python3
"""5.458 (C1): the three-phase (vapour - hydrocarbon liquid - aqueous liquid) TP flash.

The library already had both halves: `tpFlash` (PR vapour-liquid, batch 2) and
`lleFlash` (NRTL/UNIQUAC/Wilson isoactivity liquid split, 5.316). This increment
assembles them into the answer a compositional flow model actually needs - oil, water
and gas at one (T, p) with a full component set - by the textbook SEQUENTIAL
decomposition, and reports what the decomposition leaves on the table instead of
hiding it.

Judgments, all re-derived in Python from the case dict (nothing here re-runs the
kernel):

  * amount closure  betaV + betaO + betaW == 1
  * COMPONENT balance  z_i == betaV y_i + betaO xO_i + betaW xW_i  for every i
  * composition closure on all three phases
  * NRTL gammas recomputed from the declared tau/alpha, then
    ISOACTIVITY  xO_i gammaO_i == xW_i gammaW_i  on the reported final phases
  * molar masses and mass fractions from the declared molarMass values
  * the pressure sweep: the vapour leg collapses to betaV == 0 EXACTLY while the
    two liquids stay resolved (a three-liquid-free model cannot say this at all)
  * four degenerate twins, each of which has to reproduce the plain two-phase flash:
    no activity model, an ideal (miscible) model, a water-free feed, and a
    purity-declared aqueous shortcut; plus guessTrials 1 == guessTrials 3
  * the block is opt-in: removing it leaves every other line byte-identical
  * eight refusals, quoted from the kernel.

usage: check_pvt_three_phase.py <chflow-pvt> <case.dict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = sys.argv[2]

fails = []
judgments = [0]


def check_true(cond, msg):
    judgments[0] += 1
    if not cond:
        fails.append(msg)
        print("FAIL " + msg)


def check_close(got, want, tol, what):
    judgments[0] += 1
    if not (got == got and abs(got - want) <= tol):
        fails.append("%s: got %.12g want %.12g (tol %.1g)" % (what, got, want, tol))
        print("FAIL " + fails[-1])


TEXT = open(CASE).read()


# ------------------------------------------------------------- deck tokenizer
def tokenize(src):
    src = "\n".join(l for l in src.splitlines() if not l.strip().startswith("#"))
    TOK = re.compile(r"\{|\}|\(|\)|;|[A-Za-z_][A-Za-z_0-9]*|-?\d+\.?\d*(?:[eE][-+]?\d+)?")
    return [m.group(0) for m in TOK.finditer(src)]


def parse_block(t, i):
    d = {}
    while t[i] != "}":
        key = t[i]
        i += 1
        if t[i] == "{":
            d[key], i = parse_block(t, i + 1)
        elif t[i] == "(":
            j = t.index(")", i)
            d[key] = [float(v) for v in t[i + 1:j]]
            i = j + 1
        elif re.fullmatch(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?", t[i]):
            d[key] = float(t[i])
            i += 1
        else:
            d[key] = t[i]
            i += 1
        if i < len(t) and t[i] == ";":
            i += 1
    return d, i + 1


DECK, _ = parse_block(["{"] + tokenize(TEXT) + ["}"], 1)
COMPS = list(DECK["composition"].keys())
N = len(COMPS)
Z = [DECK["composition"][c]["fraction"] for c in COMPS]
MM = [DECK["composition"][c]["molarMass"] for c in COMPS]
TP = DECK["threePhase"]
FEED = TP["feed"]
PGRID = TP["pressures"]
WIDX = COMPS.index(TP["water"])
TDEG = TP["temperature"]
check_true(len(FEED) == N and len(PGRID) == 3, "deck shape")

# independent NRTL (tau_ij = a_ij + b_ij/T, G_ij = exp(-alpha_ij tau_ij), symmetric alpha)
AM = DECK["activityModels"]["nrtl"]
A = [[0.0] * N for _ in range(N)]
B = [[0.0] * N for _ in range(N)]
for i, ci in enumerate(COMPS):
    for j, cj in enumerate(COMPS):
        v = AM["tau"].get(ci, {}).get(cj)
        if isinstance(v, list):
            A[i][j], B[i][j] = v
        elif isinstance(v, (int, float)):
            A[i][j] = float(v)
AL = [[0.3] * N for _ in range(N)]
for i, ci in enumerate(COMPS):
    for j, cj in enumerate(COMPS):
        v = AM.get("alpha", {}).get(ci, {}).get(cj)
        if isinstance(v, (int, float)):
            AL[i][j] = AL[j][i] = float(v)
TN = DECK["activityModels"]["temperature"]


def nrtl_ln(x, tau_scale=1.0):
    s = sum(x)
    x = [v / s for v in x]
    tau = [[0.0 if i == j else (A[i][j] + B[i][j] / TN) * tau_scale for j in range(N)]
           for i in range(N)]
    G = [[1.0 if i == j else math.exp(-AL[i][j] * tau[i][j]) for j in range(N)]
         for i in range(N)]
    S = [sum(x[k] * G[k][j] for k in range(N)) for j in range(N)]
    C = [sum(x[m] * tau[m][j] * G[m][j] for m in range(N)) / S[j] for j in range(N)]
    return [sum(x[j] * tau[j][i] * G[j][i] / S[i] for j in range(N))
            + sum(x[j] * G[i][j] / S[j] * (tau[i][j] - C[j]) for j in range(N))
            for i in range(N)]


# ------------------------------------------------------------------ the runner
def cut_section(src, name):
    """Remove `name { ... }` (balanced) so a twin really lacks the block."""
    i = src.index(name + " {")
    j = src.index("{", i)
    depth = 0
    while True:
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                break
        j += 1
    return src[:i] + src[j + 1:]


def run(text, tag):
    path = os.path.join(os.environ.get("TEST_TMPDIR", "/tmp"), "three_phase_%s.dict" % tag)
    with open(path, "w") as fh:
        fh.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr


FLOATS = ("betaV", "betaO", "betaW", "bL", "bal", "iso", "vle", "gapVO", "gapVW",
          "nVO", "nVW", "wV", "wO", "wW", "MW", "MO", "MV", "z", "y", "xO", "xW",
          "gO", "gW", "lnK", "T", "p", "conv", "trials",
          "rhoO", "rhoV", "rhoW")


def parse(blob):
    heads, comps, flash = [], {}, []
    for line in blob.splitlines():
        m = re.match(r"^\[chflow\] pvt threePhase T (\S+) p (\S+) (.*)$", line)
        if m:
            d = {"T": float(m.group(1)), "p": float(m.group(2))}
            it = m.group(3).split()
            i = 0
            while i < len(it):
                k = it[i]
                if k in ("conv", "trials", "nVO", "nVW"):
                    d[k] = int(float(it[i + 1])); i += 2
                elif k in FLOATS:
                    d[k] = float(it[i + 1]); i += 2
                elif k == "route":
                    d["route"] = it[i + 1]; i += 2
                elif k == "water":
                    break
                else:
                    i += 1
            heads.append(d)
            continue
        m = re.match(r"^\[chflow\] pvt threePhase comp (\w+) (.*)$", line)
        if m:
            it = m.group(2).split()
            vals = {it[i]: float(it[i + 1]) for i in range(0, len(it) - 1, 2)}
            comps.setdefault(len(heads) - 1, {})[m.group(1)] = vals
            continue
        m = re.match(r"^\[chflow\] pvt flash T (\S+) p (\S+) beta (\S+) single (\S+)",
                     line)
        if m:
            flash.append({"p": float(m.group(2)), "beta": float(m.group(3)),
                          "x": {}, "y": {}})
            continue
        m = re.match(r"^\[chflow\] pvt (x|y) (\w+) (\S+)", line)
        if m and flash:
            flash[-1][m.group(1)][m.group(2)] = float(m.group(3))
    return heads, comps, flash


rc, blob = run(TEXT, "base")
check_true(rc == 0, "deck rc=%d\n%s" % (rc, blob[-1500:]))
HEADS, CROW, FLASH = parse(blob)
check_true(len(HEADS) == 3, "expected 3 pressure points, got %d" % len(HEADS))
check_true(len(FLASH) == 3, "expected 3 main-flash points, got %d" % len(FLASH))
if fails:
    print("\n%d FAILURES before the per-point audit" % len(fails))
    sys.exit(1)

# ======================================= per-point: the defining equations, twice
for k, h in enumerate(HEADS):
    tag = "p=%.6g" % h["p"]
    row = CROW[k]
    check_true(h["route"] == "lle", "%s: route is %s, expected an LLE split"
               % (tag, h["route"]))
    check_true(h["conv"] == 1, "%s: not converged" % tag)
    check_close(h["betaV"] + h["betaO"] + h["betaW"], 1.0, 1e-15,
                "%s: phase amounts" % tag)
    check_true(h["betaV"] >= 0.0 and h["betaO"] >= 0.0 and h["betaW"] > 0.0,
               "%s: a phase amount is out of range" % tag)
    y = [row[c]["y"] for c in COMPS]
    xo = [row[c]["xO"] for c in COMPS]
    xw = [row[c]["xW"] for c in COMPS]
    # THE anchor: the component balance, recomputed from the printed columns only
    worst = 0.0
    for i in range(N):
        acc = h["betaV"] * y[i] + h["betaO"] * xo[i] + h["betaW"] * xw[i]
        worst = max(worst, abs(FEED[i] - acc))
    check_true(worst < 1e-15, "%s: component balance off by %.3g" % (tag, worst))
    check_true(h["bal"] < 1e-24, "%s: the kernel's own balance residual is %.3g"
               % (tag, h["bal"]))
    judgments[0] += 1  # (the loop above is one judgment, N components deep)
    for name, v in (("y", y), ("xO", xo), ("xW", xw)):
        check_close(sum(v), 1.0, 1e-13, "%s: %s composition closure" % (tag, name))
    if h["betaO"] + h["betaW"] > 0.0:
        check_close(h["betaW"] / (h["betaO"] + h["betaW"]), h["bL"], 1e-14,
                    "%s: bL is not the aqueous fraction of the liquid" % tag)
    # the aqueous phase is identified by the declared water component, and it shows
    check_true(xw[WIDX] > xo[WIDX] and xw[WIDX] > 0.9,
               "%s: the aqueous phase is not water-rich (%.4f vs %.4f)"
               % (tag, xw[WIDX], xo[WIDX]))
    # NRTL gammas, recomputed here from the declared parameters
    gO = [math.exp(v) for v in nrtl_ln(xo)]
    gW = [math.exp(v) for v in nrtl_ln(xw)]
    for i in range(N):
        check_close(row[COMPS[i]]["gO"], gO[i], 1e-11 * max(1.0, gO[i]),
                    "%s: gammaO[%s] is not the declared NRTL model" % (tag, COMPS[i]))
        check_close(row[COMPS[i]]["gW"], gW[i], 1e-11 * max(1.0, gW[i]),
                    "%s: gammaW[%s] is not the declared NRTL model" % (tag, COMPS[i]))
        check_close(row[COMPS[i]]["lnK"],
                    math.log(row[COMPS[i]]["gO"]) - math.log(row[COMPS[i]]["gW"]),
                    1e-13, "%s: lnK[%s]" % (tag, COMPS[i]))
    # isoactivity on the FINAL reported phases: equal activities across the split
    iso = 0.0
    worstl = 0.0
    for i in range(N):
        if xo[i] > 1e-12 and xw[i] > 1e-12:
            d = math.log(xo[i] * gO[i]) - math.log(xw[i] * gW[i])
            iso += d * d
            worstl = max(worstl, abs(d))
    check_true(worstl < 1e-9, "%s: equal-activity condition off by %.3g in the log"
               % (tag, worstl))
    # both residuals sit at the floating-point noise floor, so the judgment is that
    # they ARE noise-floor: the load-bearing check is `worstl` above, recomputed
    # against the printed compositions.
    check_true(h["iso"] < 1e-24 and iso < 1e-24,
               "%s: isoactivity residual %.3g reported / %.3g recomputed"
               % (tag, h["iso"], iso))
    # molar bookkeeping from the declared molarMass values
    mo = sum(xo[i] * MM[i] for i in range(N))
    mw = sum(xw[i] * MM[i] for i in range(N))
    mv = sum(y[i] * MM[i] for i in range(N))
    check_close(h["MO"], mo, 1e-14, "%s: hydrocarbon liquid molar mass" % tag)
    check_close(h["MW"], mw, 1e-14, "%s: aqueous molar mass" % tag)
    if h["betaV"] > 0.0:
        check_close(h["MV"], mv, 1e-14, "%s: vapour molar mass" % tag)
    mt = h["betaV"] * mv + h["betaO"] * mo + h["betaW"] * mw
    if mt > 0.0:
        check_close(h["wV"] + h["wO"] + h["wW"], 1.0, 1e-15, "%s: mass fractions" % tag)
        check_close(h["wW"], h["betaW"] * mw / mt, 1e-14, "%s: water mass fraction" % tag)
    # the reported size of the sequential approximation
    check_true(h["nVO"] == N and h["nVW"] == N,
               "%s: fugacity gaps priced over %d/%d components" % (tag, h["nVO"], h["nVW"]))
    check_true(h["gapVO"] > 0.0 and h["gapVW"] > h["gapVO"],
               "%s: gapVW %.6g should exceed gapVO %.6g - PR is not a water model, and "
               "that is exactly why the water partition comes from isoactivity"
               % (tag, h["gapVW"], h["gapVO"]))
    check_true(h["vle"] < 1e-9, "%s: the VLE leg reports residual %.3g" % (tag, h["vle"]))
    # The volume side, pinned from the reported densities alone. A flow model prices a
    # cell with a 1/(w/rho) sum, so an aqueous density that is computed but never
    # reported would be an invisible number - and PR without volume translation is
    # exactly where a polar liquid's density deserves the least trust.
    check_true(h["rhoO"] > 0.0, "%s: the hydrocarbon liquid has a positive density" % tag)
    if h["betaW"] > 0.0:
        check_true(h["rhoW"] > 0.0,
                   "%s: a resolved aqueous phase carries a positive density" % tag)
    else:
        check_true(h["rhoW"] == 0.0,
                   "%s: no aqueous phase resolved, so none is priced" % tag)
    lo = min(x for x in (h["rhoO"], h["rhoW"], h["rhoV"]) if x > 0.0)
    hi = max(h["rhoO"], h["rhoW"], h["rhoV"])
    if mt > 0.0 and h["rhoW"] > 0.0 and h["rhoV"] > 0.0:
        rho = 1.0 / (h["wV"] / h["rhoV"] + h["wO"] / h["rhoO"] + h["wW"] / h["rhoW"])
        check_true(lo <= rho <= hi,
                   "%s: the no-slip mixture density %.6g lies between the phases "
                   "[%.6g, %.6g]" % (tag, rho, lo, hi))
        check_true(rho < h["rhoO"] or h["wV"] == 0.0,
                   "%s: dissolving gas into the liquid cannot make it heavier than "
                   "the liquid itself" % tag)

# the sweep itself has to behave: gas out of solution as p rises, water still split
check_true(HEADS[0]["betaV"] > HEADS[1]["betaV"] > HEADS[2]["betaV"],
           "the vapour fraction does not collapse monotonically with pressure")
check_close(HEADS[2]["betaV"], 0.0, 0.0,
            "the high-pressure point has no vapour left - the reported state really is "
            "two coexisting liquids, which the two-phase primitive cannot express")
check_close(HEADS[2]["betaO"] + HEADS[2]["betaW"], 1.0, 1e-15,
            "with no vapour the two liquids must carry the whole feed")
check_true(HEADS[2]["betaW"] > HEADS[0]["betaW"],
           "free water did not grow as the gas was compressed back into the liquids")

# ==================== degenerate twin 1: no activity model == the two-phase flash
# Deleting the activityModels block must give the plain tpFlash answer - and the
# comparison target is the app's OWN main flash report for the same feed, so this
# cross-checks two independent code paths, not one against itself.
noam = cut_section(TEXT, "activityModels")
rc, b1 = run(noam, "noam")
check_true(rc == 0, "no-activity-model twin rc=%d" % rc)
H1, C1, F1 = parse(b1)
check_true(len(H1) == 3 and len(F1) == 3, "twin point count %d/%d" % (len(H1), len(F1)))
for k, h in enumerate(H1):
    check_true(h["route"] == "no-activity-model",
               "twin point %d route %s" % (k, h["route"]))
    check_close(h["betaW"], 0.0, 0.0, "twin point %d still resolved an aqueous phase" % k)
    check_close(h["betaV"], F1[k]["beta"], 1e-11,
                "twin point %d betaV differs from the app's own flash report" % k)
    check_close(h["betaO"] + h["betaV"], 1.0, 1e-15, "twin point %d amounts" % k)
    if F1[k]["x"]:
        for c in COMPS:
            check_close(C1[k][c]["xO"], F1[k]["x"][c], 1e-11,
                        "twin point %d: xO[%s] != the main flash liquid column"
                        % (k, c))
            if h["betaV"] > 0.0:
                check_close(C1[k][c]["y"], F1[k]["y"][c], 1e-11,
                            "twin point %d: y[%s] != the main flash vapour column"
                            % (k, c))

# =================== degenerate twin 2: an ideal model finds one liquid ==========
# tau all zero == the activity model says the liquid is miscible, so the split has to
# collapse to the two-phase answer rather than inventing an aqueous phase.
ideal = TEXT
for ci in COMPS:
    ideal = ideal.replace(ci + " (4.0 0.0);", ci + " (0.0 0.0);")
for pair in ("methane (4.0 0.0)", "propane (4.0 0.0)", "nHexane (4.0 0.0)", "water (4.0 0.0)"):
    ideal = ideal.replace(pair, pair.replace("4.0", "0.0"))
check_true("(4.0 0.0)" not in ideal.split("activityModels")[1].split("threePhase")[0],
           "the ideal twin still declares a non-zero tau")
rc, b2 = run(ideal, "ideal")
check_true(rc == 0, "miscible twin rc=%d" % rc)
H2, _, F2 = parse(b2)
for k, h in enumerate(H2):
    check_true(h["route"] == "miscible", "miscible twin point %d route %s"
               % (k, h["route"]))
    check_close(h["betaW"], 0.0, 0.0, "miscible twin point %d found water anyway" % k)
    check_close(h["betaV"], F2[k]["beta"], 1e-11,
                "miscible twin point %d betaV differs from the plain flash" % k)

# ====================== degenerate twin 3: a water-free feed ===================
nowater = TEXT.replace("feed ( 0.12 0.40 0.28 0.20 );", "feed ( 0.0 0.52 0.28 0.20 );")
rc, b3 = run(nowater, "nowater")
check_true(rc == 0, "no-water twin rc=%d" % rc)
H3, _, _ = parse(b3)
for k, h in enumerate(H3):
    check_true(h["route"] == "no-water", "no-water twin point %d route %s"
               % (k, h["route"]))
    check_close(h["betaW"], 0.0, 0.0, "no-water twin point %d still has free water" % k)

# ========== twin 4: the purity shortcut (declared, unreachable by default) =======
pure = TEXT.replace("feed ( 0.12 0.40 0.28 0.20 );",
                    "feed ( 0.9980 0.0005 0.0010 0.0005 );")
pure = pure.replace("aqueousPurity 1.0;", "aqueousPurity 0.99;")
rc, b4 = run(pure, "pure")
check_true(rc == 0, "purity twin rc=%d\n%s" % (rc, b4[-600:]))
H4, C4, _ = parse(b4)
routes = [h["route"] for h in H4]
check_true("pure-water-liquid" in routes,
           "the purity shortcut never fired on a 99.8%% water feed: %r" % routes)
for k, h in enumerate(H4):
    if h["route"] != "pure-water-liquid":
        continue
    check_close(h["betaO"], 0.0, 0.0, "purity twin point %d kept a hydrocarbon liquid" % k)
    check_close(h["betaV"] + h["betaW"], 1.0, 1e-15, "purity twin point %d amounts" % k)
    check_true(C4[k]["water"]["xW"] > 0.99, "purity twin aqueous phase is not water")

# ===== twin 5: the split must not be guess luck - one trial gives the same answer ===
one = TEXT.replace("guessTrials 3;", "guessTrials 1;")
rc, b5 = run(one, "one")
check_true(rc == 0, "single-trial twin rc=%d" % rc)
H5, C5, _ = parse(b5)
check_true(len(H5) == len(HEADS), "single-trial point count")
for k, h in enumerate(H5):
    check_close(h["betaW"], HEADS[k]["betaW"], 1e-15,
                "trial count changed the aqueous amount at p=%.6g" % h["p"])
    check_close(h["betaV"], HEADS[k]["betaV"], 1e-15,
                "trial count changed the vapour amount at p=%.6g" % h["p"])
    for c in COMPS:
        check_close(C5[k][c]["xW"], CROW[k][c]["xW"], 1e-15,
                    "trial count changed the aqueous composition at p=%.6g" % h["p"])

# =============================== opt-in: without the block, nothing changes -----
notp = TEXT[:TEXT.index("threePhase {")]
rc, b0 = run(notp, "notp")
check_true(rc == 0, "block-free twin rc=%d" % rc)
check_true("threePhase" not in b0, "the undeclared case still reports threePhase")
base_lines = [L for L in blob.splitlines() if "threePhase" not in L]
twin_lines = [L for L in b0.splitlines() if "threePhase" not in L]
check_true(base_lines == twin_lines,
           "removing threePhase{} changed %d other lines"
           % sum(1 for x, y in zip(base_lines, twin_lines) if x != y)
           if len(base_lines) == len(twin_lines) else "line count changed")

# ------------------------------------------------------------- eight refusals
def expect_fatal(tag, text, needle):
    rc, blob = run(text, "rej")
    check_true(rc != 0, "rejection " + tag + ": expected a refusal, rc=0")
    check_true(needle in blob, "rejection " + tag + ": " + repr(needle) + " not in "
               + (blob.strip().splitlines()[-1][:200] if blob.strip() else "nothing"))


bad = [
    ("water not in feed", "water water;", "water brine;",
     "is not in the declared composition"),
    ("feed length", "feed ( 0.12 0.40 0.28 0.20 );", "feed ( 0.12 0.40 );",
     "one value per component"),
    ("empty pressure list", "pressures ( 0.2e6 2.0e6 20.0e6 );\n    tol",
     "pressures ( );\n    tol", "is not a numeric list"),
    ("missing pressure list", "pressures ( 0.2e6 2.0e6 20.0e6 );\n    tol", "tol",
     "missing required key 'pressures'"),
    ("guessTrials zero", "guessTrials 3;", "guessTrials 0;",
     "guessTrials must be at least one"),
    ("tol zero", "tol 1.0e-10;", "tol 0;", "tol must be positive"),
    ("purity zero", "aqueousPurity 1.0;", "aqueousPurity 0;",
     "aqueousPurity must be in (0,1]"),
    ("purity above one", "aqueousPurity 1.0;", "aqueousPurity 1.5;",
     "aqueousPurity must be in (0,1]"),
    ("temperature zero", "threePhase {\n    temperature 300.0;",
     "threePhase {\n    temperature 0.0;", "temperature must be positive"),
    ("negative pressure", "pressures ( 0.2e6 2.0e6 20.0e6 );\n    tol",
     "pressures ( -0.2e6 );\n    tol", "pressures must be positive"),
]
for tag, old, new, needle in bad:
    check_true(old in TEXT, "deck anchor missing: " + tag)
    expect_fatal(tag, TEXT.replace(old, new, 1), needle)

print()
if fails:
    print("FAILED %d/%d" % (len(fails), judgments[0]))
    for x in fails[:12]:
        print("  " + x)
    raise SystemExit(1)
print(f"ALL {judgments[0]} JUDGMENTS GREEN")
