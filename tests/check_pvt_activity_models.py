#!/usr/bin/env python3
"""5.316: independent verification of the NRTL / UNIQUAC / WILSON kernels.

activityModels{} evaluates the three local-composition g^E models declared
in-case; every lnGammaC / lnGammaR / lnGamma / gamma is re-derived here from
the published defining equations at 1e-12:

  NRTL:    tau_ij = a_ij + b_ij/T, G_ij = exp(-alpha_ij tau_ij),
           ln g_i = sum_j xj tau_ji G_ji / S_i
                  + sum_j xj G_ij / S_j (tau_ij - C_j),
           S_j = sum_k xk G_kj,  C_j = sum_m xm tau_mj G_mj / S_j
  UNIQUAC: Stavermann-Guggenheim (z=10) combinatorial +
           ln gR_i = q_i (1 - ln S_i - sum_j TH_j tau_ij / S_j),
           tau_ij = exp(-u_ij/T), TH_i = q_i x_i / sum q x
  WILSON:  Lam_ii = 1, Lam_ij = (V_j/V_i) exp(-w_ij/T),
           ln g_i = 1 - ln S_i - sum_k xk Lam_ki / S_k, S_k = sum_j xj Lam_kj

Physical anchors, independent of the parameter values: the pure-component
limits give ln g_i(e_i) == 0 exactly; the Gibbs-Duhem sum sum_i x_i dln g_i
vanishes along the declared binary path (midpoint rule, 2e-3 at h = 0.1);
gE_RT equals sum(x lnGamma). Declared fractions are normalised to sum 1. The block is
opt-in (twin byte-identical); out-of-domain inputs are refused loudly.

usage: check_pvt_activity_models.py <pvtExe> <caseDict>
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


def close(got, want, tol=1e-12):
    return abs(got - want) <= tol * max(1.0, abs(want))


# --- minimal case.dict reader (nested blocks, scalar/word/list values) ---
TOK = re.compile(r"[A-Za-z_]\w*|-?\d+\.?\d*(?:[eE][-+]?\d+)?|\{|\}|\(|\)|;")


def tokenize(src):
    src = "\n".join(l for l in src.splitlines()
                    if not l.strip().startswith("//")
                    and not l.strip().startswith("#"))
    return TOK.findall(src)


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
        if t[i] == ";":  # semicolon optional after a nested block
            i += 1
    return d, i + 1


src = open(CASE).read()
toks = ["{"] + tokenize(src) + ["}"]
d, _ = parse_block(toks, 1)
COMPS = list(d["composition"].keys())
N = len(COMPS)
AM = d["activityModels"]
T = AM["temperature"]
POINTS = {k: v for k, v in AM["points"].items()}


def matrix(block, default=0.0, pair=False):
    m = [[default] * N for _ in range(N)]
    if block is None:
        return m
    for i, ci in enumerate(COMPS):
        row = block.get(ci)
        if row is None:
            continue
        for j, cj in enumerate(COMPS):
            if cj in row:
                m[i][j] = row[cj]
    return m


A = [[0.0] * N for _ in range(N)]
B = [[0.0] * N for _ in range(N)]
for i, ci in enumerate(COMPS):
    row = AM["nrtl"]["tau"].get(ci, {})
    for j, cj in enumerate(COMPS):
        v = row.get(cj)
        if isinstance(v, list):
            A[i][j], B[i][j] = v
        elif isinstance(v, float):
            A[i][j] = v
ALPHA = [[0.3] * N for _ in range(N)]
for i, ci in enumerate(COMPS):
    row = AM["nrtl"].get("alpha", {}).get(ci, {})
    for j, cj in enumerate(COMPS):
        if isinstance(row.get(cj), float):
            ALPHA[i][j] = ALPHA[j][i] = row[cj]
U = matrix(AM["uniquac"].get("tau"), pair=False)
W = matrix(AM["wilson"].get("tau"), pair=False)
R = AM["uniquac"]["r"]
Q = AM["uniquac"]["q"]
V = AM["wilson"]["molarVolumes"]


def norm(x):
    s = sum(x)
    return [v / s for v in x]


def nrtl_ln(x):
    x = norm(x)
    tau = [[0.0 if i == j else A[i][j] + B[i][j] / T for j in range(N)]
           for i in range(N)]
    G = [[1.0 if i == j else math.exp(-ALPHA[i][j] * tau[i][j])
          for j in range(N)] for i in range(N)]
    S = [sum(x[k] * G[k][j] for k in range(N)) for j in range(N)]
    C = [sum(x[m] * tau[m][j] * G[m][j] for m in range(N)) / S[j]
         for j in range(N)]
    return [sum(x[j] * tau[j][i] * G[j][i] / S[i] for j in range(N))
            + sum(x[j] * G[i][j] / S[j] * (tau[i][j] - C[j]) for j in range(N))
            for i in range(N)]


def uniquac_ln(x):
    x = norm(x)
    sumRX = sum(R[i] * x[i] for i in range(N))
    sumQX = sum(Q[i] * x[i] for i in range(N))
    theta = [Q[i] * x[i] / sumQX for i in range(N)]
    l = [5.0 * (R[i] - Q[i]) - (R[i] - 1.0) for i in range(N)]
    sumXL = sum(x[i] * l[i] for i in range(N))
    lnC = []
    for i in range(N):
        phiOverX = R[i] / sumRX
        lnC.append(math.log(phiOverX)
                   + 5.0 * Q[i] * math.log((Q[i] / sumQX) / phiOverX)
                   + l[i] - phiOverX * sumXL)
    tau = [[1.0 if i == j else math.exp(-U[i][j] / T) for j in range(N)]
           for i in range(N)]
    S = [sum(theta[k] * tau[k][j] for k in range(N)) for j in range(N)]
    lnR = [Q[i] * (1.0 - math.log(S[i])
                   - sum(theta[j] * tau[i][j] / S[j] for j in range(N)))
           for i in range(N)]
    return lnC, lnR


def wilson_ln(x):
    x = norm(x)
    lam = [[1.0 if i == j else V[j] / V[i] * math.exp(-W[i][j] / T)
            for j in range(N)] for i in range(N)]
    S = [sum(x[j] * lam[i][j] for j in range(N)) for i in range(N)]
    return [1.0 - math.log(S[i])
            - sum(x[k] * lam[k][i] / S[k] for k in range(N)) for i in range(N)]


def derive(model, x):
    if model == "nrtl":
        ln = nrtl_ln(x)
        return [0.0] * N, ln
    if model == "wilson":
        ln = wilson_ln(x)
        return [0.0] * N, ln
    return uniquac_ln(x)


MODELS = [m for m in ("nrtl", "uniquac", "wilson") if m in AM]


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


rc, out = run(CASE)
check("app ran", rc == 0, out[-300:] if rc else "")

# --- per model/point/component re-derivation ---
got = {}  # (model, point) -> (x, [(lnC, lnR, lnG, g)])
for m, pt, comp, xs, lc, lr, lg, gg in re.findall(
        r"pvt activityModels model (\w+) point (\w+) comp (\w+) x ([-+0-9.eE]+)"
        r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+) lnGamma ([-+0-9.eE]+)"
        r" gamma ([-+0-9.eE]+)", out):
    got.setdefault((m, pt), {})[comp] = tuple(
        float(v) for v in (xs, lc, lr, lg, gg))
gE = {(m, pt): float(v) for m, pt, v in re.findall(
    r"pvt activityModels model (\w+) point (\w+) gE_RT ([-+0-9.eE]+)", out)}

check("all model/point/component lines present",
      len(got) == len(MODELS) * len(POINTS)
      and all(len(v) == N for v in got.values()))
check("all gE lines present", len(gE) == len(MODELS) * len(POINTS))

for m in MODELS:
    for pt, x in POINTS.items():
        lnC, lnR = derive(m, x)
        xn = norm(x)
        for i, ci in enumerate(COMPS):
            row = got.get((m, pt), {}).get(ci)
            check(f"{m}/{pt}/{ci} present", row is not None)
            if row is None:
                continue
            _, lc, lr, lg, gg = row
            check(f"{m}/{pt}/{ci} x echo", close(row[0], x[i]))
            check(f"{m}/{pt}/{ci} lnGammaC (1e-12)", close(lc, lnC[i]))
            check(f"{m}/{pt}/{ci} lnGammaR (1e-12)", close(lr, lnR[i]))
            check(f"{m}/{pt}/{ci} lnGamma (1e-12)", close(lg, lnC[i] + lnR[i]))
            check(f"{m}/{pt}/{ci} gamma (1e-12)",
                  close(gg, math.exp(lnC[i] + lnR[i])))
        want_gE = sum(xn[i] * (lnC[i] + lnR[i]) for i in range(N))
        check(f"{m}/{pt} gE_RT (1e-12)", close(gE.get((m, pt), 1e9), want_gE))

# --- pure-component limits: ln g_i(e_i) == 0 exactly ---
for m in MODELS:
    for i, ci in enumerate(COMPS):
        pt = "pure" + ci[0].upper() + ci[1:]
        row = got.get((m, pt), {}).get(ci)
        check(f"{m}/{pt} {ci} lnGamma bitwise zero",
              row is not None and abs(row[3]) < 1e-15)
        check(f"{m}/{pt} {ci} gamma == 1",
              row is not None and row[4] == 1.0)

# --- Gibbs-Duhem along the binary path (midpoint rule) ---
gd = sorted([pt for pt in POINTS if pt.startswith("gd")],
            key=lambda p: int(p[2:]))
for m in MODELS:
    for a, b in zip(gd, gd[1:]):
        if (m, a) not in got or (m, b) not in got:
            check(f"{m} Gibbs-Duhem {a}->{b} lines present", False)
            continue
        xa, xb = POINTS[a], POINTS[b]
        la = [got[(m, a)][c][3] for c in COMPS]
        lb = [got[(m, b)][c][3] for c in COMPS]
        res = sum(0.5 * (xa[i] + xb[i]) * (lb[i] - la[i]) for i in range(N))
        # midpoint-rule discretisation error is O(h^2) at h = 0.1 (~1e-3);
        # a genuine GD violation (wrong kernel) shows up two orders larger.
        check(f"{m} Gibbs-Duhem {a}->{b} (2e-3)", abs(res) < 2e-3,
              f"residual {res:.3e}")

# --- NRTL/Wilson carry no separate combinatorial arm ---
for m in ("nrtl", "wilson"):
    if m in MODELS:
        check(f"{m} lnGammaC identically zero",
              all(v[1] == 0.0 for pt in POINTS
                  for v in got.get((m, pt), {}).values()))

# --- gated twin ---
def strip_block(text, name):
    out, depth, inb = [], 0, False
    for line in text.splitlines(True):
        if not inb and re.match(r"\s*" + name + r"\s*$", line):
            inb = True
        if inb:
            depth += line.count("{") - line.count("}")
            if depth <= 0 and "}" in line:
                inb = False
            continue
        out.append(line)
    return "".join(out)


twin_src = strip_block(src, "activityModels")
with open("/tmp/_cf_act_twin.dict", "w") as fh:
    fh.write(twin_src)
rc2, out2 = run("/tmp/_cf_act_twin.dict")
check("twin ran", rc2 == 0)
check("twin has no activityModels lines", "activityModels" not in out2)
base_lines = [l for l in out.splitlines() if "activityModels" not in l]
check("twin byte-identical elsewhere", base_lines == out2.splitlines())

# --- loud rejections ---
def reject(name, bad_src, needle):
    path = "/tmp/_cf_act_bad.dict"
    with open(path, "w") as fh:
        fh.write(bad_src)
    rcx, err = run(path)
    check(f"reject {name}", rcx != 0 and needle in err, err[-120:])


reject("non-positive temperature",
       src.replace("temperature 353.15;\n    points",
                   "temperature -1.0;\n    points"),
       "positive")
reject("point size mismatch",
       src.replace("mix         (0.4 0.35 0.25);", "mix         (0.4 0.35);"),
       "one fraction per component")
reject("undeclared component",
       src.replace("water   { ethanol 139.7; }", "water   { octane 139.7; }"),
       "not a declared component")
reject("wilson tau list",
       src.replace("water   { ethanol 139.7; }",
                   "water   { ethanol (139.7 1 2); }"),
       "must be a number")
reject("non-positive molar volume",
       src.replace("molarVolumes (18.07e-6", "molarVolumes (0.0"),
       "positive")
reject("negative uniquac r",
       src.replace("r (0.92 2.1055 1.4311);", "r (-0.92 2.1055 1.4311);"),
       "positive")
reject("no model declared",
       strip_block(strip_block(src, "nrtl"), "uniquac").replace(
           "wilson", "wilsonX"),
       "at least one")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
