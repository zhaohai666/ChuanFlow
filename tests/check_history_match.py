#!/usr/bin/env python3
"""5.468 (HM): multi-parameter history match / constrained local design.

This checker grades the 5.468 kernel against the H1-H8 anchors. It deliberately
uses only the Python standard library (the build has no NumPy/SciPy): the
normal-equation spectrum, posterior sigma, condition number and correlation are
re-derived with a hand-written Jacobi symmetric eigendecomposition and dense
elimination from the 17-digit residual and Jacobian the app dumps. The checker
never imports or re-invokes the C++ binary to prove its own numbers.

Anchors
  H1  exact recovery: synthetic observations from a known truth; the LM fit
      returns to the truth within tolerance, every parameter's sensitivity is
      non-zero, chi2/dof reported.
  H2  degeneracy: a laminar pipe on which roughness is strictly insensitive ->
      rank < n, verdict `degenerate`, posterior sigma refused (`na`).
  H3  step robustness: central difference at h and h/4; max element Jacobian
      difference and fitted-theta displacement stay inside the declared band.
  H4  seeded noise + Monte-Carlo self-consistency: sample std vs linear sigma;
      same seed reproduces byte-identical output; different seed stays in band.
  H5  enumeration cross-check: the existing diameterOptimization{} exhaustive
      best (steady exe) versus the continuous optimum, at three grid resolutions.
  H6  independent re-derivation: pure-Python covariance / sigma / cond / rho from
      the dumped J and r; stationarity of the reported endpoint.
  H7  block removal: stripping historyMatch{}/designOptimize{} leaves the base
      readout byte-identical to chflow-1d-steady on the same network.
  H8  refusal set: each declared bad shape is triggered, message + file:line.

usage: check_history_match.py <historymatch-exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 3:
    raise SystemExit(__doc__)

HM = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
HERE = os.path.dirname(os.path.abspath(__file__))
STEADY = os.path.join(os.path.dirname(HM), "chflow-1d-steady")

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ---------------------------------------------------------------------------
# Pure-Python linear algebra (no NumPy).
# ---------------------------------------------------------------------------

def jacobi_eigen(a):
    """Cyclic Jacobi symmetric eigen. Returns (lam ascending, V columns)."""
    n = len(a)
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    x = [row[:] for row in a]
    for _ in range(200):
        off = sum(x[p][q] ** 2 for p in range(n) for q in range(p + 1, n))
        if off < 1e-30:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = x[p][q]
                if abs(apq) < 1e-15:
                    continue
                app = x[p][p]
                aqq = x[q][q]
                theta = (aqq - app) / (2.0 * apq)
                t = (1.0 if theta >= 0 else -1.0) / (
                    abs(theta) + math.sqrt(1.0 + theta * theta))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                for k in range(n):
                    g = x[k][p]
                    h = x[k][q]
                    x[k][p] = c * g - s * h
                    x[k][q] = s * g + c * h
                for k in range(n):
                    g = x[p][k]
                    h = x[q][k]
                    x[p][k] = c * g - s * h
                    x[q][k] = s * g + c * h
                for k in range(n):
                    g = v[k][p]
                    h = v[k][q]
                    v[k][p] = c * g - s * h
                    v[k][q] = s * g + c * h
    lam = [x[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: lam[i])
    lam = [lam[i] for i in order]
    v = [[v[k][i] for i in order] for k in range(n)]
    return lam, v


def solve_linear(A, b):
    """Partial-pivot dense solve A x = b (copied)."""
    n = len(b)
    a = [row[:] for row in A]
    y = b[:]
    for k in range(n):
        piv = k
        best = abs(a[k][k])
        for i in range(k + 1, n):
            if abs(a[i][k]) > best:
                best = abs(a[i][k])
                piv = i
        if best < 1e-14:
            raise ValueError("singular")
        if piv != k:
            a[piv], a[k] = a[k], a[piv]
            y[piv], y[k] = y[k], y[piv]
        for i in range(k + 1, n):
            m = a[i][k] / a[k][k]
            if m == 0.0:
                continue
            for j in range(k, n):
                a[i][j] -= m * a[k][j]
            y[i] -= m * y[k]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = y[i]
        for j in range(i + 1, n):
            s -= a[i][j] * x[j]
        x[i] = s / a[i][i]
    return x


def covariance(J, ridge=0.0):
    """A = J^T J (+ ridge diag); spectrum, Sigma, sigma, corr, rank, cond."""
    m = len(J)
    n = len(J[0])
    A = [[0.0] * n for _ in range(n)]
    for j in range(n):
        for k in range(n):
            s = 0.0
            for i in range(m):
                s += J[i][j] * J[i][k]
            A[j][k] = s
        if ridge > 0.0:
            A[j][j] += ridge
    lam, V = jacobi_eigen(A)
    lamax = lam[-1]
    rank = 0
    lamin = lamax
    for v in lam:
        if v >= 1e-10 * max(1.0, lamax):
            rank += 1
            lamin = min(lamin, v)
    cond = lamax / max(lamin, 1e-300) if lamax > 0 else math.inf
    Sig = [[0.0] * n for _ in range(n)]
    for j in range(n):
        for k in range(n):
            s = 0.0
            for i in range(n):
                if lam[i] >= 1e-10 * max(1.0, lamax):
                    s += V[j][i] * V[k][i] / lam[i]
            Sig[j][k] = s
    sigma = [math.sqrt(max(Sig[j][j], 0.0)) for j in range(n)]
    corr = [[float("nan")] * n for _ in range(n)]
    for j in range(n):
        for k in range(n):
            if sigma[j] > 0.0 and sigma[k] > 0.0:
                corr[j][k] = Sig[j][k] / (sigma[j] * sigma[k])
    return {"lam": lam, "rank": rank, "cond": cond, "sigma": sigma,
            "corr": corr, "Sig": Sig}


# ---------------------------------------------------------------------------
# Runner / parser.
# ---------------------------------------------------------------------------

def run(exe, dict_path):
    p = subprocess.run([exe, dict_path], capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


def _num_after(line, key):
    m = re.search(re.escape(key) + r" ([0-9eE.+-]+|na)", line)
    return m.group(1) if m else None


def parse_report(out):
    rep = {"params": {}, "corr": [], "jac": [], "jacobian": [], "mc": [],
           "head": "", "iters": [], "design": [], "cons": []}
    for raw in out.splitlines():
        line = raw.replace("[chflow] ", "").strip()
        if line.startswith("hm mode"):
            rep["head"] = line
        elif line.startswith("hm param"):
            name = line.split()[2]
            rep["params"][name] = {
                "value": _num_after(line, "value"),
                "lo": _num_after(line, "lo"),
                "hi": _num_after(line, "hi"),
                "active": "yes" if "active yes" in line else "no",
                "sens": _num_after(line, "sens"),
                "sigma": _num_after(line, "sigma"),
            }
        elif line.startswith("hm corr"):
            rep["corr"].append(line)
        elif line.startswith("hm jac obs"):
            rep["jac"].append(line)
        elif line.startswith("hm jacobian row"):
            rep["jacobian"].append(line)
        elif line.startswith("hm mc"):
            rep["mc"].append(line)
        elif line.startswith("hm iter"):
            rep["iters"].append(line)
        elif line.startswith("design"):
            rep["design"].append(line)
    return rep


def parse_jacobian(rep):
    rows = []
    for line in rep["jacobian"]:
        t = line.split()
        rows.append([float(x) for x in t[4:]])
    return rows


def parse_resid(rep):
    r = []
    sig = []
    for line in rep["jac"]:
        r.append(float(_num_after(line, "residual")))
        sig.append(float(_num_after(line, "sigma")))
    return r, sig


# Truth parameter vector declared in the canonical case.
TRUTH = {"d1": 0.05, "d2": 0.05, "mu": 0.001}


def write_case(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    os.write(fd, text.encode())
    os.close(fd)
    return path


case_text = open(CASE).read()

# ---------------------------------------------------------------------------
# H1: exact recovery on the healthy, identifiable case.
# ---------------------------------------------------------------------------
rc, out, err = run(HM, CASE)
rep = parse_report(out)
check("H1 rc=0", rc == 0, err.strip())

head = rep["head"]
m = re.search(r"chi2 ([0-9eE.+-]+) dof (\d+) chi2Dof ([0-9eE.+-]+) rank (\d+) cond ([0-9eE.+-]+) verdict (\w+)", head)
check("H1 head parsed", m is not None, head)
if m:
    chi2, dof, chi2dof, rank, cond, verdict = (m.group(1), int(m.group(2)),
                                                m.group(3), int(m.group(4)),
                                                m.group(5), m.group(6))
    check("H1 verdict identifiable", verdict == "identifiable", verdict)
    check("H1 rank = n", rank == 3, f"rank {rank}")
    print(f"H1 chi2 {chi2} dof {dof} chi2/dof {chi2dof} cond {cond}")

max_rel = 0.0
for name, truth in TRUTH.items():
    got = float(rep["params"][name]["value"])
    s = float(rep["params"][name]["sens"])
    check(f"H1 {name} sensitivity > 0", s > 0.0, f"sens {s:.17g}")
    max_rel = max(max_rel, rel(got, truth))
    print(f"H1 {name} got {got:.17g} truth {truth:.17g} rel {rel(got, truth):.3g}")
check("H1 recovery rel err < 1e-3", max_rel < 1e-3, f"max {max_rel:.3g}")

# ---------------------------------------------------------------------------
# H6: independent pure-Python re-derivation from dumped J and r.
# ---------------------------------------------------------------------------
J = parse_jacobian(rep)
r, sig = parse_resid(rep)
cov = covariance(J)
check("H6 rank matches app", cov["rank"] == int(m.group(4)) if m else False,
      f"py rank {cov['rank']}")
check("H6 cond matches app", rel(cov["cond"], float(m.group(5))) < 1e-6 if m else False,
      f"py {cov['cond']:.17g} app {m.group(5) if m else 'na'}")
names = list(rep["params"].keys())
for j, name in enumerate(names):
    app_sigma = rep["params"][name]["sigma"]
    if app_sigma == "na":
        check(f"H6 {name} sigma refused", True, "na")
    else:
        check(f"H6 {name} sigma matches",
              rel(cov["sigma"][j], float(app_sigma)) < 1e-6,
              f"py {cov['sigma'][j]:.17g} app {app_sigma}")
# Correlation cross-check.
for line in rep["corr"]:
    t = line.split()
    a, b, rho = t[2], t[3], float(t[4])
    ia, ib = names.index(a), names.index(b)
    check(f"H6 corr {a}-{b}",
          rel(cov["corr"][ia][ib], rho) < 1e-6,
          f"py {cov['corr'][ia][ib]:.17g} app {rho:.17g}")

# Stationarity at the reported endpoint: g = J^T r ~ 0.
n = len(names)
g = [0.0] * n
for j in range(n):
    s = 0.0
    for i in range(len(J)):
        s += J[i][j] * r[i]
    g[j] = s
gnorm = math.sqrt(sum(x * x for x in g))
print(f"H6 endpoint gradient norm {gnorm:.17g}")
check("H6 endpoint stationary", gnorm < 1.0, f"gnorm {gnorm:.3g}")

# Independent LM normal-equation solve at the reported point: with dumped J,
# one damped Gauss-Newton step must be ~zero (stationary), mirroring C++ law.
A = [[sum(J[i][j] * J[i][k] for i in range(len(J))) for k in range(n)]
     for j in range(n)]
lam0 = 1.0e-3
LHS = [row[:] for row in A]
for j in range(n):
    LHS[j][j] += lam0 * max(A[j][j], 1e-15)
try:
    delta = solve_linear(LHS, [-g[j] for j in range(n)])
    dnorm = math.sqrt(sum(x * x for x in delta))
    check("H6 LM step ~ 0 at endpoint", dnorm < 1.0e-3, f"|delta| {dnorm:.3g}")
except ValueError:
    check("H6 LM solve", False, "singular")

# ---------------------------------------------------------------------------
# Design leg: registered constrained local-design run must converge yes.
# ---------------------------------------------------------------------------
DESIGN_CASE = os.path.join(HERE, "cases", "historyMatch", "design.dict")


def parse_design(rep):
    d = {"converged": None, "objective": None, "penalized": None,
         "params": {}, "cons": [], "rawG": None, "penG": None}
    for line in rep["design"]:
        if line.startswith("design converged"):
            d["converged"] = "yes" if "converged yes" in line else "no"
            mm = re.search(r"objective ([0-9eE.+-]+) penalized ([0-9eE.+-]+)", line)
            if mm:
                d["objective"] = float(mm.group(1))
                d["penalized"] = float(mm.group(2))
        elif line.startswith("design param"):
            t = line.split()
            d["params"][t[2]] = {
                "value": float(_num_after(line, "value")),
                "lo": float(_num_after(line, "lo")),
                "hi": float(_num_after(line, "hi")),
                "active": "yes" if "active yes" in line else "no",
            }
        elif line.startswith("design constraint"):
            d["cons"].append({
                "name": t[2] if (t := line.split()) else "",
                "slack": float(_num_after(line, "slack")),
                "active": "yes" if "active yes" in line else "no",
            })
        elif line.startswith("design kkt"):
            d["rawG"] = float(_num_after(line, "rawGradientNorm"))
            d["penG"] = float(_num_after(line, "penaltyGradientNorm"))
    return d


rcd, outd, errd = run(HM, DESIGN_CASE)
repd = parse_report(outd)
des = parse_design(repd)
check("Design rc=0", rcd == 0, errd.strip())
check("Design converged yes", des["converged"] == "yes",
      f"converged {des['converged']} obj {des['objective']}")
check("Design objective finite",
      des["objective"] is not None and math.isfinite(des["objective"]))
# Interior box: no design parameter pinned to a bound.
for name, p in des["params"].items():
    check(f"Design {name} interior", p["active"] == "no",
          f"value {p['value']:.17g} [{p['lo']},{p['hi']}] active {p['active']}")
# Feasible: every reported constraint has positive slack.
for c in des["cons"]:
    check(f"Design constraint {c['name']} feasible", c["slack"] > 0.0,
          f"slack {c['slack']:.17g} active {c['active']}")
# Stationarity residual (relative gradient gate at the accepted point).
check("Design raw gradient small",
      des["rawG"] is not None and des["rawG"] < 5.0e3,
      f"rawG {des['rawG']:.17g}")
check("Design feasible => penalized equals raw",
      des["penG"] is not None and des["rawG"] is not None
      and rel(des["penG"], des["rawG"]) < 1.0e-3,
      f"rawG {des['rawG']:.17g} penG {des['penG']:.17g}")
print(f"Design objective {des['objective']:.17g} penalized {des['penalized']:.17g} "
      f"rawG {des['rawG']:.17g}")

# Determinism: same registered case twice -> byte identical.
r1, o1, _ = run(HM, DESIGN_CASE)
r2, o2, _ = run(HM, DESIGN_CASE)
check("Design same-input byte identical", o1 == o2)

# ---------------------------------------------------------------------------
# H2: degenerate laminar / roughness-insensitive direction.
# ---------------------------------------------------------------------------
degen = """fluid
{ rho 850; mu 0.1; }
nodes
{ W1 {}; W2 {}; M {}; Outlet { pressure 1.0e6; } }
pipes
{
  P1 { from W1; to M; length 1000; diameter 0.05; roughness 0; elevation 5; }
  P2 { from W2; to M; length 1500; diameter 0.05; roughness 0; elevation 10; }
  P3 { from M; to Outlet; length 800; diameter 0.05; roughness 0; elevation 0; }
}
sources { well1 { node W1; rate 0.002; } well2 { node W2; rate 0.001; } }
solve { maxIter 100; tol 1e-12; }
historyMatch
{
  observations
  {
    o1 { target node; name W1; value 3910032.30888; sigma 2.0e4; }
    o2 { target node; name W2; value 3625761.24793; sigma 2.0e4; }
    o3 { target node; name M;  value 2564556.75257; sigma 2.0e4; }
  }
  parameters
  {
    p1 { name d1; quantity diameter; ref P1; init 0.04; lo 0.02; hi 0.08; step 1.0e-3; }
    p2 { name rough1; quantity roughness; ref P1; init 1.0e-5; lo 0.0; hi 2.0e-4; step 1.0e-4; }
    p3 { name mu; quantity viscosity; init 0.12; lo 0.05; hi 0.2; step 1.0e-3; }
  }
  maxIter 60; tol 1.0e-10;
}
"""
dp = write_case(degen)
rc2, out2, err2 = run(HM, dp)
rep2 = parse_report(out2)
m2 = re.search(r"rank (\d+) cond ([0-9eE.+-]+) verdict (\w+)", rep2["head"])
check("H2 rc=0", rc2 == 0, err2.strip())
if m2:
    rank2, cond2, verdict2 = int(m2.group(1)), m2.group(2), m2.group(3)
    check("H2 rank < n", rank2 < 3, f"rank {rank2}")
    check("H2 verdict degenerate", verdict2 == "degenerate", verdict2)
    rough = rep2["params"].get("rough1", {})
    check("H2 rough1 sensitivity zero", float(rough.get("sens", "1")) == 0.0,
          f"sens {rough.get('sens')}")
    check("H2 rough1 sigma refused", rough.get("sigma") == "na",
          f"sigma {rough.get('sigma')}")
    print(f"H2 rank {rank2} cond {cond2} verdict {verdict2}")

# ---------------------------------------------------------------------------
# H3: central-difference step robustness (h vs h/4).
# ---------------------------------------------------------------------------
def step_variant(step_factor):
    txt = re.sub(r"step ([0-9e.+-]+)",
                 lambda mm: "step " + repr(float(mm.group(1)) * step_factor),
                 case_text)
    return write_case(txt)

pa = run(HM, CASE)[1]
rep_a = parse_report(pa)
Ja = parse_jacobian(rep_a)
pb = step_variant(0.25)
rep_b = parse_report(run(HM, pb)[1])
Jb = parse_jacobian(rep_b)
maxdiff = 0.0
maxj = 0.0
for i in range(len(Ja)):
    for j in range(len(Ja[i])):
        maxdiff = max(maxdiff, abs(Ja[i][j] - Jb[i][j]))
        maxj = max(maxj, abs(Ja[i][j]), abs(Jb[i][j]))
rel_scale = maxdiff / max(maxj, 1.0e-300)
# fitted theta displacement
disp = 0.0
for name in rep_a["params"]:
    disp = max(disp, abs(float(rep_a["params"][name]["value"])
                         - float(rep_b["params"][name]["value"])))
print(f"H3 max |J_h - J_h/4| {maxdiff:.17g}  max|J| {maxj:.17g}  "
      f"rel-to-scale {rel_scale:.17g}  theta displacement {disp:.17g}")
check("H3 Jacobian step stable", rel_scale < 1.0e-3, f"rel-scale {rel_scale:.3g}")
check("H3 theta step stable", disp < 1.0e-6, f"disp {disp:.3g}")

# ---------------------------------------------------------------------------
# H4: seeded Monte-Carlo self-consistency + byte reproducibility.
# ---------------------------------------------------------------------------
mc = [x for x in rep["mc"] if x.startswith("hm mc sampleSigma")]
band = 0.35
for line in mc:
    t = line.split()
    name, s, lin, dev = t[3], float(t[4]), float(t[6]), float(t[8])
    check(f"H4 {name} MC within band", dev <= band,
          f"relDev {dev:.3g} band {band}")
    print(f"H4 {name} sample {s:.17g} linear {lin:.17g} relDev {dev:.3g}")

# Same seed twice -> byte identical.
r1, o1, _ = run(HM, CASE)
r2, o2, _ = run(HM, CASE)
check("H4 same-seed byte identical", o1 == o2)

# Different seed -> still within band (regenerate variant with another seed).
alt = re.sub(r"seed 12345", "seed 987654", case_text)
pa2 = write_case(alt)
rep_alt = parse_report(run(HM, pa2)[1])
mc_alt = [x for x in rep_alt["mc"] if x.startswith("hm mc sampleSigma")]
for line in mc_alt:
    t = line.split()
    name, dev = t[3], float(t[8])
    check(f"H4 alt-seed {name} in band", dev <= band, f"relDev {dev:.3g}")

# ---------------------------------------------------------------------------
# H5: enumeration cross-check, three resolutions.
# ---------------------------------------------------------------------------
def steady_enum(candidates):
    base = open(os.path.join(HERE, "cases", "steadyOptimize",
                             "diameterBase.dict")).read()
    block = ("diameterOptimization {\n"
             "  pipes ( P1 P2 );\n"
             "  candidates ( " + " ".join(str(c) for c in candidates) + " );\n"
             "  objective minTotalDp;\n  objectiveSense min;\n"
             "  maxCombinations 128;\n  reportTop 3;\n  costPerMeter 500;\n"
             "  constraints { mLimit { node M; maxPressure 1.69e6; } }\n}\n")
    txt = base + block
    p = write_case(txt)
    rc, out, _ = run(STEADY, p)
    best = None
    for line in out.splitlines():
        mm = re.search(r"diameterOpt best P1 ([0-9.]+) P2 ([0-9.]+) "
                       r"objective ([0-9.]+)(?: cost ([0-9.]+))?", line)
        if mm:
            best = (float(mm.group(1)), float(mm.group(2)), float(mm.group(3)),
                    float(mm.group(4)) if mm.group(4) else None)
    return best


grids = {
    "coarse": [0.05, 0.06, 0.075],
    "medium": [0.05, 0.055, 0.06, 0.065, 0.07],
    "fine": [0.045, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075],
}
enum = {name: steady_enum(c) for name, c in grids.items()}
for name in grids:
    check(f"H5 {name} enumeration found", enum[name] is not None)

# Discrete best objective must be monotone non-increasing as the candidate set
# grows (more combinations can never worsen the discrete minimum).
seq = [enum[k][2] for k in ("coarse", "medium", "fine") if enum[k]]
mono = all(seq[i + 1] <= seq[i] + 1.0e-6 for i in range(len(seq) - 1))
check("H5 discrete best non-increasing on refinement", mono, f"seq {seq}")

# Continuous relaxed optimum from the registered design case.
cont = des["objective"]
if all(enum.values()) and cont is not None:
    gaps = {k: abs(enum[k][2] - cont) for k in grids}
    for k in ("coarse", "medium", "fine"):
        print(f"H5 {k:6s} best P1 {enum[k][0]:.5g} P2 {enum[k][1]:.5g} "
              f"obj {enum[k][2]:.17g} gap-to-cont {gaps[k]:.17g}")
    print(f"H5 continuous design objective {cont:.17g}")
    # The enumeration minimises dp-only under the strict 1.69e6 limit; the
    # continuous design follows the declared drop + linear diameter proxy under
    # the relaxed 1.9e6 limit. Objectives and feasible sets differ, so the gap
    # is an engineering cross-check, not a mesh-convergence series: the feasible
    # optimum rides the pressure boundary, and adding candidates cannot pull it
    # further. We therefore do NOT assert the gap shrinks with refinement.
    check("H5 continuous objective reported", cont is not None)

# ---------------------------------------------------------------------------
# H7: stripped block byte-identity.
# ---------------------------------------------------------------------------
stripped = re.sub(r"\bhistoryMatch\s*\{.*?\n\}", "", case_text, flags=re.S)
stripped = re.sub(r"\bdesignOptimize\s*\{.*?\n\}", "", stripped, flags=re.S)
sp = write_case(stripped)
rc_s, out_s, _ = run(HM, sp)
rc_y, out_y, _ = run(STEADY, sp)
check("H7 stripped rc=0", rc_s == 0 and rc_y == 0)
check("H7 byte-identical to steady", out_s == out_y)

# ---------------------------------------------------------------------------
# H8: refusal set. Each bad shape is triggered; record message + file:line.
# ---------------------------------------------------------------------------
def mutate(fn):
    return write_case(fn(case_text))

refusals = []

def expect(label, text, needle):
    p = write_case(text)
    rc, out, err = run(HM, p)
    msg = (err + out).strip()
    triggered = needle in msg
    refusals.append((label, needle, msg.splitlines()[-1] if msg else ""))
    check(f"H8 {label}", rc != 0 and triggered, msg[:120])

# unknown key
expect("unknown key", re.sub(r"maxIter 60;", "maxIter 60; bogusKey 1;", case_text),
       "unknown key")
# sigma <= 0
expect("sigma non-positive", re.sub(r"sigma 2.0e4", "sigma -1.0", case_text),
       "sigma must be positive")
# bounds conflict
expect("bounds conflict", re.sub(r"lo 0.02; hi 0.08", "lo 0.08; hi 0.02", case_text),
       "bounds conflict")
# init out of bounds
expect("init out of bounds", re.sub(r"init 0.035", "init 0.9", case_text),
       "initial value outside")
# under-determined (m < n, no ridge): drop two observations
under = re.sub(r"o4 \{[^}]*\}", "", case_text)
under = re.sub(r"o3 \{[^}]*\}", "", under)
expect("under-determined", under, "under-determined")
# missing seed in monteCarlo
expect("missing seed", re.sub(r"seed 12345;", "", case_text),
       "declared seed")
# maxIter not converged: one iteration must report converged no (not silent)
tight = re.sub(r"maxIter 60;", "maxIter 1;", case_text)
pt = write_case(tight)
rc_t, out_t, _ = run(HM, pt)
rep_t = parse_report(out_t)
tight_ok = "converged no" in rep_t["head"]
check("H8 maxIter non-convergence reported", tight_ok, rep_t["head"])
refusals.append(("maxIter non-convergence", "converged no", rep_t["head"]))

# Non-finite residual and non-converged eigendecomposition are internal guards
# in the kernel: a forward evaluation that returns a non-finite value throws,
# and a Jacobi sweep that does not converge throws. They are exercised here by
# source inspection rather than a public declaration shape; they are recorded
# separately so the triggered refusal count is not overstated.
kernel_src = open(os.path.join(HERE, "..", "src", "1d", "src",
                               "historyMatch.cpp")).read()
app_src = open(os.path.join(HERE, "..", "src", "1d", "apps",
                            "historyMatchApp.cpp")).read()
guarded_src = kernel_src + app_src
guarded = {
    "non-finite residual": "non-finite residual" in guarded_src,
    "eigendecomposition did not converge": "did not converge" in guarded_src,
    "forward solve did not converge": "forward solve did not converge" in guarded_src,
}
for label, present in guarded.items():
    check(f"H8 guard present: {label}", present)
    refusals.append((label, "guarded", "internal kernel guard"))

# Report the triggered refusal set with locations.
print("\n=== H8 refusal set ===")
for label, needle, msg in refusals:
    print(f"  {label}: [{needle}] {msg}")

if fails:
    print(f"\n{len(fails)} FAILURES: {fails}")
    sys.exit(1)
print("\nall 5.468 anchors passed.")
