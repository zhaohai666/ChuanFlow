#!/usr/bin/env python3
"""5.473 (Regress): independent verification of the LBCFIT weighted
least-squares regression (src/pvt/src/lbcFit.cpp + regression.cpp).

Independent re-derivations on the checker side:
  * LBC forward model from the published SPE-915 quartic (Lohrenz-Bray-Clark,
    1964) with Kay averages and the Stiel-Thodos / Herning-Zipperer dilute-gas
    term (the same closed forms lbcViscosity uses), parameterized as
      Vc_i = theta(vcScale_i) * Vc0_i, xi = theta(xiScale) * xiBase,
      mu0  = theta(mu0Scale) * mu0Base.
  * The exact chain-rule Jacobian d mu / d theta (independent calculus) and a
    central finite difference of the Python model.
  * The posterior sigma from the inverse of the weighted normal matrix.

Judgements:
  * synthetic table reproduces the declared truth (vcScale methane 1.12,
    ethane 0.88, propane 1.21, xiScale 0.82, mu0Scale 1.07) at 1e-12;
  * C++ initialModel == Python model at the declared init (1e-12);
  * the fit converges (converged 1, stop converged, verdict identifiable,
    rank 5, dof 7, cond <= 1e8, chi2 < 1e-12) and the iteration history is
    monotone decreasing in chi2;
  * recovered parameters match the truth to <= 1e-6 relative (actual ~1e-10);
  * C++ weighted Jacobian == Python analytic Jacobian (1e-8) == Python central
    difference (1e-6); posterior sigma/sens match the inverse normal matrix;
  * the derived Vc_i equal theta(vcScale_i) * Vc0_i and every point residual
    is consistent with (model - obs) / sigma;
  * gradient finiteDifference twin recovers the same solution to 1e-6 and its
    reported Jacobian matches the analytic one (1e-5);
  * box projection: with hi = 0.03 < truth the fit saturates at the bound
    (activeBound 1, value == 0.03);
  * opt-in: stripping the lbcFit block leaves the report byte-identical and
    emits no lbcFit lines;
  * loud rejections: 17 malformed / non-physical / degraded declarations.

usage: check_pvt_lbc_fit.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
SRC = open(CASE).read()

KATM = 101325.0
NUM = r"-?\d+\.?\d*(?:[eE][-+]?\d+)?"
TOK = re.compile(r"[A-Za-z_]\w*|" + NUM + r"|\{|\}|\(|\)|;")

TRUTH = {
    "sMethane": 1.12,
    "sEthane": 0.88,
    "sPropane": 1.21,
    "sXi": 0.82,
    "sMu0": 1.07,
}

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def close(got, want, tol=1e-12):
    return abs(got - want) <= tol * max(1.0, abs(want))


def rel(got, want):
    return abs(got - want) / max(abs(want), 1e-300)


# --- minimal case.dict reader (nested blocks, scalars, lists) ---------------
def tokenize(text):
    keep = []
    for line in text.splitlines():
        line = line.split("//", 1)[0].split("#", 1)[0]
        keep.append(line)
    return TOK.findall("\n".join(keep))


def parse_block(t, i):
    d = {}
    while t[i] != "}":
        key = t[i]
        i += 1
        if t[i] == "{":
            d[key], i = parse_block(t, i + 1)
        elif t[i] == "(":
            j = t.index(")", i)
            vals = t[i + 1:j]
            d[key] = [float(v) for v in vals] if vals and all(
                re.fullmatch(NUM, v) for v in vals) else vals
            i = j + 1
        elif re.fullmatch(NUM, t[i]):
            d[key] = float(t[i])
            i += 1
        else:
            d[key] = t[i]
            i += 1
        if t[i] == ";":
            i += 1
    return d, i + 1


def parse_dict(text):
    toks = ["{"] + tokenize(text) + ["}"]
    out, _ = parse_block(toks, 1)
    return out


# --- brace-aware block helpers -----------------------------------------------
def block_span(text, name, start=0):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text[start:])
    if not m:
        raise KeyError(name)
    a = start + m.start()
    i = start + m.end() - 1
    depth = 0
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return (a, i + 1)
        i += 1
    raise ValueError("unbalanced block " + name)


def strip_named(text, name):
    a, b = block_span(text, name)
    return text[:a] + text[b:]


def replace_named(text, name, new_text):
    a, b = block_span(text, name)
    return text[:a] + new_text + text[b:]


# --- case data ----------------------------------------------------------------
D = parse_dict(SRC)
LBC = D["lbcFit"]
COMP_ORDER = list(LBC["components"].keys())
NC = len(COMP_ORDER)
COMP = [LBC["components"][nm] for nm in COMP_ORDER]
COMP_IDX = {nm: i for i, nm in enumerate(COMP_ORDER)}


def normalized(vals):
    s = 0.0
    for v in vals:
        s += v
    return [v / s for v in vals]


BASE_Z = normalized([c["fraction"] for c in COMP])

PARAM_NAMES = list(LBC["parameters"].keys())
PARAMS = []
for nm in PARAM_NAMES:
    p = LBC["parameters"][nm]
    PARAMS.append({
        "name": nm,
        "kind": p["kind"],
        "component": p.get("component", ""),
        "init": float(p["init"]),
        "lo": float(p["lo"]),
        "hi": float(p["hi"]),
        "step": float(p["step"]),
    })
NP = len(PARAMS)

VC_PARAM = {}
XI_PARAM = None
MU0_PARAM = None
for p in PARAMS:
    if p["kind"] == "vcScale":
        VC_PARAM[COMP_IDX[p["component"]]] = p["name"]
    elif p["kind"] == "xiScale":
        XI_PARAM = p["name"]
    elif p["kind"] == "mu0Scale":
        MU0_PARAM = p["name"]

PTS = []
for nm, pt in LBC["points"].items():
    z = normalized([float(v) for v in pt["composition"].values()]) \
        if "composition" in pt else list(BASE_Z)
    PTS.append({
        "name": nm,
        "T": float(pt["T"]),
        "Vm": float(pt["Vm"]),
        "mu": float(pt["mu"]),
        "sigma": float(pt["sigma"]),
        "z": z,
    })
NPTS = len(PTS)


# --- independent LBC model -----------------------------------------------------
def xi_base(Tc, Pc, MW):
    pc_atm = Pc / KATM
    return Tc ** (1.0 / 6.0) / (math.sqrt(MW) * pc_atm ** (2.0 / 3.0))


def stiel_thodos(T, Tc, Pc, MW):
    Tr = T / Tc
    xi = xi_base(Tc, Pc, MW)
    if Tr > 1.5:
        mu_cp = 17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / xi
    else:
        mu_cp = 34.0e-5 * Tr ** 0.94 / xi
    return mu_cp * 1e-3


def lbc_dilute_cp(T, z):
    num = 0.0
    den = 0.0
    for i in range(NC):
        root = math.sqrt(COMP[i]["molarMass"])
        num += z[i] * stiel_thodos(T, COMP[i]["Tc"], COMP[i]["Pc"],
                                   COMP[i]["molarMass"]) * root
        den += z[i] * root
    return (num / den) * 1.0e3


def point_parts(theta, i):
    pt = PTS[i]
    z = pt["z"]
    Tc_mix = Pc_mix = MW_mix = 0.0
    for c in range(NC):
        Tc_mix += z[c] * COMP[c]["Tc"]
        Pc_mix += z[c] * COMP[c]["Pc"]
        MW_mix += z[c] * COMP[c]["molarMass"]
    vc_mix = 0.0
    for c in range(NC):
        scale = theta[VC_PARAM[c]] if c in VC_PARAM else 1.0
        vc_mix += z[c] * scale * COMP[c]["vc"]
    xi_scale = theta[XI_PARAM] if XI_PARAM else 1.0
    mu0_scale = theta[MU0_PARAM] if MU0_PARAM else 1.0
    rr = vc_mix / pt["Vm"]
    xb = xi_base(Tc_mix, Pc_mix, MW_mix)
    xi = xi_scale * xb
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr * rr
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    res_cp = (poly ** 4 - 1.0e-4) / xi
    mu0 = lbc_dilute_cp(pt["T"], z)
    mu = 1.0e-3 * (mu0_scale * mu0 + res_cp)
    return rr, xb, xi, poly, mu0, mu, z, vc_mix


def model(theta, i):
    return point_parts(theta, i)[5]


def analytic_jac(theta, i):
    rr, xb, xi, poly, mu0, _mu, z, _vc = point_parts(theta, i)
    pt = PTS[i]
    dpoly = (0.023364 + 2.0 * 0.058533 * rr - 3.0 * 0.040758 * rr * rr
             + 4.0 * 0.0093324 * rr ** 3)
    dmu_drr = 1.0e-3 * (4.0 * poly ** 3 * dpoly / xi)
    out = []
    for p in PARAMS:
        if p["kind"] == "vcScale":
            c = COMP_IDX[p["component"]]
            out.append(dmu_drr * z[c] * COMP[c]["vc"] / pt["Vm"])
        elif p["kind"] == "xiScale":
            th = theta[p["name"]]
            out.append(1.0e-3 * (-(poly ** 4 - 1.0e-4)) / (th * th * xb))
        else:
            out.append(1.0e-3 * mu0)
    return out


def fd_jac(theta, i):
    out = []
    for p in PARAMS:
        h = p["step"] * max(abs(theta[p["name"]]), 1.0e-6)
        tp = dict(theta)
        tm = dict(theta)
        tp[p["name"]] += h
        tm[p["name"]] -= h
        out.append((model(tp, i) - model(tm, i)) / (2.0 * h))
    return out


def invert(mat):
    n = len(mat)
    aug = [list(mat[i]) + [1.0 if i == j else 0.0 for j in range(n)]
           for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda r: abs(aug[r][k]))
        aug[k], aug[piv] = aug[piv], aug[k]
        pv = aug[k][k]
        for j in range(2 * n):
            aug[k][j] /= pv
        for r in range(n):
            if r == k:
                continue
            f = aug[r][k]
            for j in range(2 * n):
                aug[r][j] -= f * aug[k][j]
    return [row[n:] for row in aug]


# --- runner -------------------------------------------------------------------
TMP = tempfile.mkdtemp(prefix="cf_lbcfit_")
RUN_ID = [0]


def run_text(text):
    RUN_ID[0] += 1
    path = os.path.join(TMP, f"case_{RUN_ID[0]}.dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def parse_report(out):
    rep = {"gradient": None, "initialModel": {}, "iter": [], "summary": {},
           "params": {}, "vc": {}, "points": {}, "jac": {}}
    for line in out.splitlines():
        idx = line.find("pvt lbcFit ")
        if idx < 0:
            continue
        tk = line[idx + len("pvt lbcFit "):].split()
        head = tk[0]
        if head == "gradient":
            rep["gradient"] = tk[1]
        elif head == "initialModel":
            rep["initialModel"][int(tk[1])] = float(tk[2])
        elif head == "iter":
            rep["iter"].append({
                "k": int(tk[1]),
                "lambda": float(tk[3]),
                "chi2": float(tk[5]),
                "accepted": int(tk[7]),
            })
        elif head == "summary":
            kv = dict(zip(tk[1::2], tk[2::2]))
            rep["summary"] = {
                "converged": int(kv["converged"]),
                "stop": kv["stop"],
                "iterations": int(kv["iterations"]),
                "chi2": float(kv["chi2"]),
                "dof": int(kv["dof"]),
                "chi2Dof": float(kv["chi2Dof"]),
                "rank": int(kv["rank"]),
                "cond": float(kv["cond"]),
                "verdict": kv["verdict"],
            }
        elif head == "param":
            kv = dict(zip(tk[2::2], tk[3::2]))
            rep["params"][tk[1]] = {
                "kind": kv["kind"],
                "value": float(kv["value"]),
                "init": float(kv["init"]),
                "lo": float(kv["lo"]),
                "hi": float(kv["hi"]),
                "activeBound": int(kv["activeBound"]),
                "sens": float(kv["sens"]),
                "sigma": float(kv["sigma"]),
            }
        elif head == "vc":
            rep["vc"][tk[1]] = float(tk[2])
        elif head == "point":
            kv = dict(zip(tk[2::2], tk[3::2]))
            rep["points"][int(tk[1])] = {
                "model": float(kv["modelPaS"]),
                "obs": float(kv["obsPaS"]),
                "sigma": float(kv["sigmaPaS"]),
                "resid": float(kv["resid"]),
            }
        elif head == "jac":
            rep["jac"][(int(tk[1]), int(tk[2]))] = float(tk[3])
    return rep


# --- base run -----------------------------------------------------------------
rc, out = run_text(SRC)
check("base case ran", rc == 0, out[-200:] if rc else "")
rep = parse_report(out)
check("report echoes analytic gradient",
      rep["gradient"] == "analytic", str(rep["gradient"]))
check("param/point echoes complete",
      len(rep["params"]) == NP and len(rep["points"]) == NPTS)

init_theta = {p["name"]: p["init"] for p in PARAMS}

# synthetic table reproduces the declared truth
dev = max(abs(model(TRUTH, i) - PTS[i]["mu"]) / PTS[i]["mu"] for i in range(NPTS))
check("synthetic table reproduces truth at 1e-12", dev <= 1e-12, f"{dev:.3e}")

# initial model echo
dev = max(abs(rep["initialModel"][i] - model(init_theta, i)) / model(init_theta, i)
          for i in range(NPTS))
check("initialModel echo == Python model at init (1e-12)", dev <= 1e-12, f"{dev:.3e}")

s = rep["summary"]
check("fit converged", s["converged"] == 1 and s["stop"] == "converged",
      f"{s['converged']} {s['stop']}")
check("verdict identifiable, rank 5, dof 7",
      s["verdict"] == "identifiable" and s["rank"] == NP and s["dof"] == NPTS - NP,
      f"{s['verdict']} r{s['rank']} d{s['dof']}")
check("condition number within condMax (1e8)", s["cond"] <= 1.0e8, f"{s['cond']:.3e}")
check("chi2 at the optimum < 1e-12", s["chi2"] < 1.0e-12, f"{s['chi2']:.3e}")
check("chi2Dof consistent", close(s["chi2Dof"], s["chi2"] / (NPTS - NP), 1e-9))

hist = rep["iter"]
check("iteration history non-empty and <= maxIter",
      1 <= len(hist) <= 100 and len(hist) >= s["iterations"])
check("history monotone decreasing in chi2",
      all(hist[k]["chi2"] < hist[k - 1]["chi2"] for k in range(1, len(hist))))
check("history accepted on every step",
      all(h["accepted"] == 1 for h in hist))
check("history ends at summary chi2", close(hist[-1]["chi2"], s["chi2"], 1e-12))
check("history lambda positive", all(h["lambda"] > 0.0 for h in hist))

theta_star = {p["name"]: rep["params"][p["name"]]["value"] for p in PARAMS}
worst = max(rel(theta_star[nm], TRUTH[nm]) for nm in TRUTH)
check("parameters recovered to <= 1e-6 relative", worst <= 1.0e-6, f"{worst:.3e}")

# weighted Jacobian at theta_star
J = [[analytic_jac(theta_star, i)[j] / PTS[i]["sigma"] for j in range(NP)]
     for i in range(NPTS)]
dev = max(abs(rep["jac"][(i, j)] - J[i][j]) / max(abs(J[i][j]), 1e-300)
          for i in range(NPTS) for j in range(NP))
check("C++ weighted Jacobian == Python analytic (1e-8)", dev <= 1e-8, f"{dev:.3e}")

dev = 0.0
for i in range(NPTS):
    fa = analytic_jac(theta_star, i)
    ff = fd_jac(theta_star, i)
    for j in range(NP):
        dev = max(dev, abs(ff[j] - fa[j]) / max(abs(fa[j]), 1e-300))
check("Python central difference == analytic derivative (1e-6)", dev <= 1e-6, f"{dev:.3e}")

# posterior sigma / sens from the inverse normal matrix
A = [[sum(J[i][j] * J[i][l] for i in range(NPTS)) for l in range(NP)] for j in range(NP)]
Ainv = invert(A)
dev_sens = 0.0
dev_sig = 0.0
for j, p in enumerate(PARAMS):
    rp = rep["params"][p["name"]]
    dev_sens = max(dev_sens, rel(rp["sens"], math.sqrt(A[j][j])))
    dev_sig = max(dev_sig, rel(rp["sigma"], math.sqrt(Ainv[j][j])))
check("Jacobian column sens == sqrt(diag(J^T J)) (1e-8)", dev_sens <= 1e-8, f"{dev_sens:.3e}")
check("posterior sigma == sqrt(diag(inv(J^T J))) (1e-5)", dev_sig <= 1e-5, f"{dev_sig:.3e}")
check("no parameter on a bound at the interior optimum",
      all(rep["params"][p["name"]]["activeBound"] == 0 for p in PARAMS))

# point residuals and derived Vc
dev = 0.0
for i in range(NPTS):
    pt = rep["points"][i]
    pred = model(theta_star, i)
    dev = max(dev, rel(pt["model"], pred))
    check_resid = abs((pt["model"] - pt["obs"]) - pt["resid"] * pt["sigma"])
    dev = max(dev, check_resid / max(abs(pt["model"]), 1e-300))
check("point model == Python model and resid == (model-obs)/sigma (1e-9)",
      dev <= 1e-9, f"{dev:.3e}")

dev = 0.0
for c, nm in enumerate(COMP_ORDER):
    scale = theta_star[VC_PARAM[c]] if c in VC_PARAM else 1.0
    dev = max(dev, rel(rep["vc"][nm], scale * COMP[c]["vc"]))
check("derived Vc_i == theta(vcScale_i) * Vc0_i (1e-12)", dev <= 1e-12, f"{dev:.3e}")

# --- finiteDifference gradient twin -------------------------------------------
fd_src = re.sub(r"lbcFit\s*\{", "lbcFit {\n    gradient finiteDifference;", SRC, count=1)
rcf, outf = run_text(fd_src)
check("finiteDifference twin ran", rcf == 0, outf[-200:] if rcf else "")
repf = parse_report(outf)
sf = repf["summary"]
check("finiteDifference twin converged identifiable",
      sf["converged"] == 1 and sf["verdict"] == "identifiable", f"{sf['verdict']}")
check("finiteDifference echo", repf["gradient"] == "finiteDifference")
thetaf = {p["name"]: repf["params"][p["name"]]["value"] for p in PARAMS}
worstf = max(rel(thetaf[nm], TRUTH[nm]) for nm in TRUTH)
check("finiteDifference twin recovers truth to 1e-6", worstf <= 1.0e-6, f"{worstf:.3e}")
Jf = [[analytic_jac(thetaf, i)[j] / PTS[i]["sigma"] for j in range(NP)]
      for i in range(NPTS)]
dev = max(abs(repf["jac"][(i, j)] - Jf[i][j]) / max(abs(Jf[i][j]), 1e-300)
          for i in range(NPTS) for j in range(NP))
check("finiteDifference reported Jacobian matches analytic (1e-5)", dev <= 1e-5, f"{dev:.3e}")

# --- box bound: clamp kij-equivalent scale at 0.03 ----------------------------
# Saturate the sMu0 upper bound at 1.02 (< truth 1.07): the fit must stop on the
# bound, report activeBound 1 and value == 1.02, with a non-zero residual.
bound_src = SRC.replace(
    "sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 2.0; step 1.0e-5; }",
    "sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 1.02; step 1.0e-5; }")
check("bound variant edited", bound_src != SRC)
rcb, outb = run_text(bound_src)
check("bound variant ran", rcb == 0, outb[-200:] if rcb else "")
repb = parse_report(outb)
pb = repb["params"]["sMu0"]
check("box projection saturates at the upper bound",
      abs(pb["value"] - 1.02) <= 1e-12 and pb["activeBound"] == 1,
      f"{pb['value']} bound {pb['activeBound']}")
check("bound optimum keeps a non-zero chi2", repb["summary"]["chi2"] > 1.0, f"{repb['summary']['chi2']:.3e}")

# --- opt-in twin ---------------------------------------------------------------
twin_src = strip_named(SRC, "lbcFit")
check("twin edited", twin_src != SRC)
rct, outt = run_text(twin_src)
check("full-strip twin ran", rct == 0, outt[-200:] if rct else "")
check("full-strip twin has no lbcFit lines", "lbcFit" not in outt)
base_lines = [l for l in out.splitlines() if "pvt lbcFit " not in l]
check("full-strip twin byte-identical elsewhere",
      base_lines == outt.splitlines())

# --- loud rejections -----------------------------------------------------------
def reject(name, bad_src, needle):
    rcx, outx = run_text(bad_src)
    check(f"reject {name}", rcx != 0 and needle in outx,
          outx.strip().splitlines()[-1][-140:] if rcx else "RAN OK")


def insert_in_lbc(body):
    a, b = block_span(SRC, "lbcFit")
    return SRC[:b - 1] + body + "\n" + SRC[b - 1:]


def insert_in_lbc_sub(sub, body):
    a, b = block_span(SRC, "lbcFit")
    inner = SRC[a:b]
    sa, sb = block_span(inner, sub)
    inner = inner[:sb - 1] + body + "\n" + inner[sb - 1:]
    return SRC[:a] + inner + SRC[b:]


reject("unknown top-level key",
       insert_in_lbc("    bogus 1;"), "unknown entry 'bogus'")
reject("component missing vc",
       SRC.replace("vc 9.86e-5; ", ""), "missing 'vc'")
reject("non-positive component fraction",
       SRC.replace("fraction 0.50; molarMass 16.043;",
                   "fraction 0.0; molarMass 16.043;"),
       "'fraction' must be positive")
reject("unknown parameter kind",
       SRC.replace("kind vcScale; component methane;",
                   "kind betaScale; component methane;"),
       "unknown kind")
reject("vcScale undeclared component",
       SRC.replace("kind vcScale; component methane;",
                   "kind vcScale; component butane;"),
       "undeclared component 'butane'")
reject("duplicate vcScale for one component",
       insert_in_lbc_sub("parameters",
                         "dupM { kind vcScale; component methane; init 1.0;"
                         " lo 0.5; hi 2.0; step 1.0e-5; }"),
       "two vcScale parameters")
reject("second xiScale parameter",
       insert_in_lbc_sub("parameters",
                         "sXi2 { kind xiScale; init 1.0; lo 0.5; hi 2.0;"
                         " step 1.0e-5; }"),
       "more than one xiScale")
reject("xiScale with component",
       SRC.replace("sXi      { kind xiScale; init",
                   "sXi      { kind xiScale; component methane; init"),
       "must not declare a component")
reject("non-positive scale lo",
       SRC.replace("sMu0     { kind mu0Scale; init 1.0; lo 0.5;",
                   "sMu0     { kind mu0Scale; init 1.0; lo 0.0;"),
       "lo must be > 0")
reject("lo >= hi",
       SRC.replace("sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 2.0;",
                   "sMu0     { kind mu0Scale; init 1.0; lo 2.0; hi 2.0;"),
       "needs lo < hi")
reject("init outside bounds",
       SRC.replace("sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 2.0;",
                   "sMu0     { kind mu0Scale; init 2.5; lo 0.5; hi 2.0;"),
       "init must lie inside")
reject("missing step",
       SRC.replace("sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 2.0; step 1.0e-5; }",
                   "sMu0     { kind mu0Scale; init 1.0; lo 0.5; hi 2.0; }"),
       "needs init, lo, hi and step")
reject("undeclared component in point composition",
       SRC.replace("composition { methane 0.2; ethane 0.55;",
                   "composition { xylane 0.2; ethane 0.55;"),
       "undeclared component 'xylane'")
reject("point composition missing a component",
       SRC.replace("composition { methane 0.65; ethane 0.15; propane 0.2; }",
                   "composition { methane 0.65; ethane 0.15; }"),
       "must list every declared component")
reject("non-positive point Vm",
       SRC.replace("Vm 2.000000e-04; mu 1.8141092743139047e-05",
                   "Vm 0.0; mu 1.8141092743139047e-05"),
       "'Vm' must be positive")
reject("unknown gradient word",
       insert_in_lbc("    gradient magic;"), "must be analytic or finiteDifference")

# fewer points than parameters: keep only p1
a, b = block_span(SRC, "points")
p1 = re.search(r"p1\s*\{[^}]*\}", SRC[a:b]).group(0)
few_src = SRC[:a] + "points {\n        " + p1 + "\n    }" + SRC[b:]
reject("fewer observations than parameters", few_src,
       "need at least as many observations")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
