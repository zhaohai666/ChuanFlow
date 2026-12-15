#!/usr/bin/env python3
"""5.473 (Regress): independent verification of the PVTi fluid-model regression
framework (src/pvt/src/pvtiRegress.cpp + regression.cpp).

Independently re-derived on the checker side:
  * the Peng-Robinson (1976) EOS state from the published cubic
    Z^3 - (1-B) Z^2 + (A - 3B^2 - 2B) Z - (AB - B^2 - B^3) = 0 with the
    van der Waals one-fluid mixing rule a_ij = sqrt(a_i a_j)(1 - kij) and the
    PR76 kappa(w) = 0.37464 + 1.54226 w - 0.26992 w^2 alpha function;
  * the Peneloux-type read-out translation v' = v - sum_i x_i c_i;
  * the implicit-function (adjoint) gradient
      dv/dtheta = -(d p_PR / d aMix)(d aMix / d theta) / (d p_PR / d v),
      d aMix / d kij = -2 x_i x_j sqrt(a_i a_j),  d v' / d c_m = -x_m,
    plus the density chain rule rho = M / v';
  * a central finite difference of the Python model for the derivative
    cross-check, and the posterior sigma from inv(J^T J).

Judgements:
  * synthetic table reproduces the declared truth (kij13 = 0.045,
    cPropane = -1.5e-5 m3/mol) at 1e-12;
  * C++ initialModel == Python model at the declared init (1e-12);
  * adjoint run: converged, identifiable, rank 2, dof 2, cond <= 1e8,
    chi2 < 1e-12, history monotone, parameters recovered to <= 1e-6;
  * reported weighted Jacobian == Python adjoint derivative (1e-8) == Python
    central difference (1e-6); sens == sqrt(diag(J^T J)); posterior sigma ==
    sqrt(diag(inv(J^T J))) (1e-5);
  * finiteDifference twin recovers the same truth to 1e-6 and its Jacobian
    matches the adjoint one (1e-5);
  * flash-based finiteDifference variant (two-pass synthetic generation through
    initialModel at truth): bubblePressure + vaporFraction + molarVolume, then
    regression from a perturbed start recovers kij and shiftC to 1e-6 with
    chi2 == sum resid^2;
  * box projection: kij hi = 0.03 < truth saturates at the bound
    (activeBound 1, value == 0.03, non-zero chi2);
  * opt-in: stripping pvtiRegress leaves the report byte-identical;
  * loud rejections: 21 malformed / non-physical / unsupported declarations.

usage: check_pvti_regress.py <pvtExe> <caseDict>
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

R = 8.314462618
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
NUM = r"-?\d+\.?\d*(?:[eE][-+]?\d+)?"
TOK = re.compile(r"[A-Za-z_]\w*|" + NUM + r"|\{|\}|\(|\)|;")

# Built-in component constants (same published values as componentData.cpp).
BUILTIN = {
    "methane": (16.043e-3, 190.564, 45.992e5, 0.0115),
    "ethane": (30.070e-3, 305.322, 48.722e5, 0.0995),
    "propane": (44.097e-3, 369.834, 42.477e5, 0.1523),
    "iButane": (58.123e-3, 407.817, 36.480e5, 0.1835),
    "nButane": (58.123e-3, 425.125, 37.962e5, 0.2002),
    "nPentane": (72.150e-3, 469.700, 33.700e5, 0.2515),
    "nHexane": (86.178e-3, 507.600, 30.250e5, 0.3013),
    "carbonDioxide": (44.010e-3, 304.128, 73.773e5, 0.2239),
    "hydrogenSulphide": (34.081e-3, 373.400, 89.628e5, 0.0900),
    "nitrogen": (28.014e-3, 126.192, 33.958e5, 0.0372),
    "water": (18.01528e-3, 647.096, 220.64e5, 0.3443),
}

TRUTH = {"kij13": 0.045, "cProp": -1.5e-5}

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


# --- minimal dictionary reader -------------------------------------------------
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
    toks = ["{" ] + tokenize(text) + ["}"]
    out, _ = parse_block(toks, 1)
    return out


# --- brace-aware helpers -------------------------------------------------------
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


def insert_in_sub(text, outer, sub, body):
    a, b = block_span(text, outer)
    inner = text[a:b]
    sa, sb = block_span(inner, sub)
    inner = inner[:sb - 1] + body + "\n" + inner[sb - 1:]
    return text[:a] + inner + text[b:]


# --- case data -----------------------------------------------------------------
D = parse_dict(SRC)
COMP_NAMES = []
COMPS = []
RAW_FRAC = []
for nm, val in D["composition"].items():
    if not isinstance(val, float):
        raise SystemExit("checker: custom component blocks not expected here")
    M, Tc, Pc, w = BUILTIN[nm]
    COMP_NAMES.append(nm)
    COMPS.append({"name": nm, "M": M, "Tc": Tc, "Pc": Pc, "omega": w})
    RAW_FRAC.append(val)
NC = len(COMPS)
s_sum = 0.0
for v in RAW_FRAC:
    s_sum += v
X = [v / s_sum for v in RAW_FRAC]
M_MIX = 0.0
for i in range(NC):
    M_MIX += X[i] * COMPS[i]["M"]

PV = D["pvtiRegress"]
PARAMS = []
for nm, p in PV["parameters"].items():
    ent = {
        "name": nm,
        "kind": p["kind"],
        "init": float(p["init"]),
        "lo": float(p["lo"]),
        "hi": float(p["hi"]),
        "step": float(p["step"]),
    }
    if ent["kind"] == "bic":
        pair = p["pair"]
        ent["a"] = COMP_NAMES.index(pair[0])
        ent["b"] = COMP_NAMES.index(pair[1])
    elif ent["kind"] == "shiftC":
        ent["comp"] = COMP_NAMES.index(p["component"])
    PARAMS.append(ent)
NP = len(PARAMS)

OBS = []
for nm, o in PV["observations"].items():
    OBS.append({
        "name": nm,
        "kind": o["kind"],
        "phase": o.get("phase", ""),
        "T": float(o["T"]),
        "p": float(o.get("p", 0.0)),
        "value": float(o["value"]),
        "sigma": float(o["sigma"]),
    })
NO = len(OBS)


# --- independent PR76 + Peneloux read-out + implicit derivative ---------------
def pr_kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w * w * w


def pr_a(T, c):
    sqrt_tr = math.sqrt(T / c["Tc"])
    f = 1.0 + pr_kappa(c["omega"]) * (1.0 - sqrt_tr)
    alpha = f * f
    rtc = R * c["Tc"]
    return OMEGA_A * rtc * rtc / c["Pc"] * alpha


def pr_b(c):
    return OMEGA_B * R * c["Tc"] / c["Pc"]


def cubic_roots(c2, c1, c0):
    a, b, c = c2, c1, c0
    p = b - a * a / 3.0
    q = 2.0 * a * a * a / 27.0 - a * b / 3.0 + c
    disc = (q / 2.0) ** 2 + (p / 3.0) ** 3
    if disc > 0.0:
        sd = math.sqrt(disc)
        u = math.copysign(abs(-q / 2.0 + sd) ** (1.0 / 3.0), -q / 2.0 + sd)
        v = math.copysign(abs(-q / 2.0 - sd) ** (1.0 / 3.0), -q / 2.0 - sd)
        return [u + v - a / 3.0]
    m = 2.0 * math.sqrt(max(-p / 3.0, 0.0))
    arg = 0.0 if p == 0.0 else (3.0 * q) / (2.0 * p) * math.sqrt(-3.0 / p)
    arg = max(-1.0, min(1.0, arg))
    phi = math.acos(arg) / 3.0
    return [m * math.cos(phi - 2.0 * math.pi * k / 3.0) - a / 3.0
            for k in range(3)]


def mix_parts(T, theta):
    aI = []
    bI = []
    for c in COMPS:
        aI.append(pr_a(T, c))
        bI.append(pr_b(c))
    kij = [[0.0] * NC for _ in range(NC)]
    for p in PARAMS:
        if p["kind"] == "bic":
            i, j = p["a"], p["b"]
            kij[i][j] = kij[j][i] = theta[p["name"]]
    a_mix = 0.0
    b_mix = 0.0
    for i in range(NC):
        b_mix += X[i] * bI[i]
        for j in range(NC):
            aij = math.sqrt(aI[i] * aI[j]) * (1.0 - kij[i][j])
            a_mix += X[i] * X[j] * aij
    return aI, bI, a_mix, b_mix


def eos_volume(T, p, theta, phase):
    _aI, _bI, a_mix, b_mix = mix_parts(T, theta)
    A = a_mix * p / (R * T * R * T)
    B = b_mix * p / (R * T)
    roots = [z for z in cubic_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                                    -(A * B - B * B - B * B * B))
             if z > B * (1.0 + 1e-12)]
    if not roots:
        raise RuntimeError("no physical cubic root")
    Z = min(roots) if phase == "liquid" else max(roots)
    return Z * R * T / p, a_mix, b_mix, _aI


def shift_vector(theta):
    cvec = [0.0] * NC
    for p in PARAMS:
        if p["kind"] == "shiftC":
            cvec[p["comp"]] = theta[p["name"]]
    return cvec


def translated_volume(v, theta):
    cvec = shift_vector(theta)
    c_mix = 0.0
    for i in range(NC):
        c_mix += X[i] * cvec[i]
    return v - c_mix


def model(theta, i):
    o = OBS[i]
    if o["kind"] == "molarVolume":
        v, _a, _b, _aI = eos_volume(o["T"], o["p"], theta, o["phase"])
        return translated_volume(v, theta)
    if o["kind"] == "density":
        v, _a, _b, _aI = eos_volume(o["T"], o["p"], theta, o["phase"])
        return M_MIX / translated_volume(v, theta)
    raise RuntimeError("model() called on a flash observation")


def analytic_deriv(theta, i):
    """d obs_i / d theta_j (unweighted), implicit-function theorem."""
    o = OBS[i]
    T, p = o["T"], o["p"]
    aI, _bI, a_mix, b_mix = mix_parts(T, theta)
    v, _a, _b, _ = eos_volume(T, p, theta, o["phase"])
    D = v * v + 2.0 * b_mix * v - b_mix * b_mix
    dDdv = 2.0 * v + 2.0 * b_mix
    vb = v - b_mix
    dpdv = -R * T / (vb * vb) + a_mix * dDdv / (D * D)
    dpda = -1.0 / D
    vp = translated_volume(v, theta)
    out = []
    for prm in PARAMS:
        if prm["kind"] == "bic":
            ia, ib = prm["a"], prm["b"]
            da = -2.0 * X[ia] * X[ib] * math.sqrt(aI[ia] * aI[ib])
            dvp = -(dpda * da) / dpdv
        else:
            dvp = -X[prm["comp"]]
        if o["kind"] == "molarVolume":
            out.append(dvp)
        else:
            out.append(-M_MIX / (vp * vp) * dvp)
    return out


def fd_deriv(theta, i):
    out = []
    for prm in PARAMS:
        h = prm["step"] * max(abs(theta[prm["name"]]), 1e-6)
        tp = dict(theta)
        tm = dict(theta)
        tp[prm["name"]] += h
        tm[prm["name"]] -= h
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


# --- runner --------------------------------------------------------------------
TMP = tempfile.mkdtemp(prefix="cf_pvtireg_")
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
           "params": {}, "obs": {}, "jac": {}}
    for line in out.splitlines():
        idx = line.find("pvt pvtiRegress ")
        if idx < 0:
            continue
        tk = line[idx + len("pvt pvtiRegress "):].split()
        head = tk[0]
        if head == "gradient":
            rep["gradient"] = tk[1]
        elif head == "initialModel":
            rep["initialModel"][int(tk[1])] = (tk[2], float(tk[3]))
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
        elif head == "obs":
            kv = dict(zip(tk[3::2], tk[4::2]))
            rep["obs"][int(tk[1])] = {
                "name": tk[2],
                "kind": kv["kind"],
                "model": float(kv["model"]),
                "value": float(kv["value"]),
                "sigma": float(kv["sigma"]),
                "resid": float(kv["resid"]),
            }
        elif head == "jac":
            rep["jac"][(int(tk[1]), int(tk[2]))] = float(tk[3])
    return rep


# --- base (adjoint) run --------------------------------------------------------
rc, out = run_text(SRC)
check("base case ran", rc == 0, out[-200:] if rc else "")
rep = parse_report(out)
check("report echoes adjoint gradient", rep["gradient"] == "adjoint", str(rep["gradient"]))
check("param/obs echoes complete",
      len(rep["params"]) == NP and len(rep["obs"]) == NO)

init_theta = {p["name"]: p["init"] for p in PARAMS}

dev = max(abs(model(TRUTH, i) - OBS[i]["value"]) / OBS[i]["value"]
          for i in range(NO))
check("synthetic table reproduces truth at 1e-12", dev <= 1e-12, f"{dev:.3e}")

dev = max(abs(rep["initialModel"][i][1] - model(init_theta, i))
          / model(init_theta, i) for i in range(NO))
check("initialModel echo == Python model at init (1e-12)", dev <= 1e-12, f"{dev:.3e}")

s = rep["summary"]
check("fit converged", s["converged"] == 1 and s["stop"] == "converged",
      f"{s['converged']} {s['stop']}")
check("verdict identifiable, rank 2, dof 2",
      s["verdict"] == "identifiable" and s["rank"] == NP and s["dof"] == NO - NP,
      f"{s['verdict']} r{s['rank']} d{s['dof']}")
check("condition number within condMax (1e8)", s["cond"] <= 1.0e8, f"{s['cond']:.3e}")
check("chi2 at the optimum < 1e-12", s["chi2"] < 1.0e-12, f"{s['chi2']:.3e}")
check("chi2Dof consistent", close(s["chi2Dof"], s["chi2"] / (NO - NP), 1e-9))

hist = rep["iter"]
check("iteration history non-empty and bounded",
      1 <= len(hist) <= 100 and len(hist) >= s["iterations"])
check("history monotone decreasing in chi2",
      all(hist[k]["chi2"] < hist[k - 1]["chi2"] for k in range(1, len(hist))))
check("history accepted on every step", all(h["accepted"] == 1 for h in hist))
check("history ends at summary chi2", close(hist[-1]["chi2"], s["chi2"], 1e-12))

theta_star = {p["name"]: rep["params"][p["name"]]["value"] for p in PARAMS}
worst = max(rel(theta_star[nm], TRUTH[nm]) for nm in TRUTH)
check("parameters recovered to <= 1e-6 relative", worst <= 1.0e-6, f"{worst:.3e}")

J = [[analytic_deriv(theta_star, i)[j] / OBS[i]["sigma"] for j in range(NP)]
     for i in range(NO)]
dev = max(abs(rep["jac"][(i, j)] - J[i][j]) / max(abs(J[i][j]), 1e-300)
          for i in range(NO) for j in range(NP))
check("C++ weighted Jacobian == Python adjoint derivative (1e-8)", dev <= 1e-8, f"{dev:.3e}")

dev = 0.0
for i in range(NO):
    fa = analytic_deriv(theta_star, i)
    ff = fd_deriv(theta_star, i)
    for j in range(NP):
        dev = max(dev, abs(ff[j] - fa[j]) / max(abs(fa[j]), 1e-300))
check("Python central difference == adjoint derivative (1e-6)", dev <= 1e-6, f"{dev:.3e}")

A = [[sum(J[i][j] * J[i][l] for i in range(NO)) for l in range(NP)] for j in range(NP)]
Ainv = invert(A)
dev_sens = 0.0
dev_sig = 0.0
for j, p in enumerate(PARAMS):
    rp = rep["params"][p["name"]]
    dev_sens = max(dev_sens, rel(rp["sens"], math.sqrt(A[j][j])))
    dev_sig = max(dev_sig, rel(rp["sigma"], math.sqrt(Ainv[j][j])))
check("Jacobian column sens == sqrt(diag(J^T J)) (1e-8)", dev_sens <= 1e-8, f"{dev_sens:.3e}")
check("posterior sigma == sqrt(diag(inv(J^T J))) (1e-5)", dev_sig <= 1e-5, f"{dev_sig:.3e}")

dev = 0.0
for i in range(NO):
    o = rep["obs"][i]
    pred = model(theta_star, i)
    dev = max(dev, rel(o["model"], pred))
    dev = max(dev, abs((o["model"] - o["value"]) - o["resid"] * o["sigma"])
              / max(abs(o["model"]), 1e-300))
check("obs model == Python model and resid == (model-value)/sigma (1e-9)",
      dev <= 1e-9, f"{dev:.3e}")

# --- finiteDifference twin -------------------------------------------------------
fd_src = SRC.replace("gradient adjoint;", "gradient finiteDifference;")
check("FD twin edited", fd_src != SRC)
rcf, outf = run_text(fd_src)
check("FD twin ran", rcf == 0, outf[-200:] if rcf else "")
repf = parse_report(outf)
sf = repf["summary"]
check("FD twin converged identifiable",
      sf["converged"] == 1 and sf["verdict"] == "identifiable", f"{sf['verdict']}")
check("FD twin echo", repf["gradient"] == "finiteDifference")
thetaf = {p["name"]: repf["params"][p["name"]]["value"] for p in PARAMS}
worstf = max(rel(thetaf[nm], TRUTH[nm]) for nm in TRUTH)
check("FD twin recovers truth to 1e-6", worstf <= 1.0e-6, f"{worstf:.3e}")
Jf = [[analytic_deriv(thetaf, i)[j] / OBS[i]["sigma"] for j in range(NP)]
      for i in range(NO)]
dev = max(abs(repf["jac"][(i, j)] - Jf[i][j]) / max(abs(Jf[i][j]), 1e-300)
          for i in range(NO) for j in range(NP))
check("FD twin reported Jacobian matches adjoint one (1e-5)", dev <= 1e-5, f"{dev:.3e}")

# --- flash observations through the finiteDifference path (two-pass synthetic) --
prefix = SRC[:block_span(SRC, "pvtiRegress")[0]]
vL1_value = None
for o in OBS:
    if o["name"] == "vL1":
        vL1_value = o["value"]
check("base case carries vL1 molarVolume", vL1_value is not None)

FLASH_BLOCK = """pvtiRegress {
    gradient finiteDifference;
    parameters {
        kij13 { kind bic; pair (methane propane); init %(ik)s; lo -0.2; hi 0.2; step 1.0e-4; }
        cProp { kind shiftC; component propane; init %(ic)s; lo -1.0e-4; hi 1.0e-4; step 1.0e-3; }
    }
    observations {
        bp { kind bubblePressure; T 250.0; value %(bp)s; sigma 1.0e4; }
        vf { kind vaporFraction; T 250.0; p 3.0e6; value %(vf)s; sigma 1.0e-4; }
        vL1 { kind molarVolume; T 230.0; p 2.000000e+07; phase liquid; value %(vL1)s; sigma 1.0e-8; }
    }
    controls { maxIter 100; tol 1.0e-13; lambda0 1.0e-3; lambdaFactor 10.0; }
}
"""

probe_src = prefix + FLASH_BLOCK % {"ik": "0.045", "ic": "-1.5e-5",
                                    "bp": "0.0", "vf": "0.0",
                                    "vL1": repr(vL1_value)}
rcp, outp = run_text(probe_src)
check("flash probe ran (initialModel at truth)", rcp == 0, outp[-300:] if rcp else "")
repp = parse_report(outp)
if rcp == 0:
    bp_pred = repp["initialModel"][0][1]
    vf_pred = repp["initialModel"][1][1]
    vl_pred = repp["initialModel"][2][1]
    check("flash probe bp initialModel label",
          repp["initialModel"][0][0] == "bp"
          and repp["initialModel"][1][0] == "vf")
    check("flash probe vL1 matches Python model at truth (1e-12)",
          rel(vl_pred, vL1_value) <= 1e-12, f"{rel(vl_pred, vL1_value):.3e}")
    check("flash probe values physical",
          1.0e6 < bp_pred < 2.0e7 and 0.0 < vf_pred < 1.0,
          f"bp={bp_pred:.6g} vf={vf_pred:.6g}")

    flash_src = prefix + FLASH_BLOCK % {
        "ik": "0.02", "ic": "-5.0e-6",
        "bp": repr(bp_pred), "vf": repr(vf_pred), "vL1": repr(vL1_value)}
    rcg, outg = run_text(flash_src)
    check("flash FD regression ran", rcg == 0, outg[-300:] if rcg else "")
    repg = parse_report(outg)
    sg = repg["summary"]
    check("flash FD regression converged",
          sg["converged"] == 1 and sg["stop"] == "converged",
          f"{sg['converged']} {sg['stop']} {sg['verdict']}")
    thetag = {p["name"]: repg["params"][p["name"]]["value"] for p in PARAMS}
    worstg = max(rel(thetag[nm], TRUTH[nm]) for nm in TRUTH)
    check("flash FD regression recovers truth to 1e-6", worstg <= 1.0e-6, f"{worstg:.3e}")
    check("flash FD regression chi2 < 1e-10", sg["chi2"] < 1.0e-10, f"{sg['chi2']:.3e}")
    sum_r2 = sum(repg["obs"][i]["resid"] ** 2 for i in range(3))
    check("flash chi2 == sum resid^2 (1e-8)", close(sg["chi2"], sum_r2, 1e-8))
    bp_init = repg["initialModel"][0][1]
    vf_init = repg["initialModel"][1][1]
    check("perturbed start moves the flash predictions",
          abs(bp_init - bp_pred) > 1.0e3 and abs(vf_init - vf_pred) > 1.0e-3,
          f"dbp={bp_init - bp_pred:.4g} dvf={vf_init - vf_pred:.4g}")

# --- box projection: kij upper bound at 0.03 < truth ----------------------------
bound_src = SRC.replace(
    "pair (methane propane); init 0.02; lo -0.2; hi 0.2; step 1.0e-4;",
    "pair (methane propane); init 0.02; lo -0.2; hi 0.03; step 1.0e-4;")
check("bound variant edited", bound_src != SRC)
rcb, outb = run_text(bound_src)
check("bound variant ran", rcb == 0, outb[-200:] if rcb else "")
repb = parse_report(outb)
pb = repb["params"]["kij13"]
check("box projection saturates at the upper bound",
      abs(pb["value"] - 0.03) <= 1e-12 and pb["activeBound"] == 1,
      f"{pb['value']} bound {pb['activeBound']}")
check("bound optimum keeps a non-zero chi2", repb["summary"]["chi2"] > 1.0,
      f"{repb['summary']['chi2']:.3e}")

# --- opt-in twin ------------------------------------------------------------------
twin_src = strip_named(SRC, "pvtiRegress")
check("twin edited", twin_src != SRC)
rct, outt = run_text(twin_src)
check("full-strip twin ran", rct == 0, outt[-200:] if rct else "")
check("full-strip twin has no pvtiRegress lines", "pvtiRegress" not in outt)
base_lines = [l for l in out.splitlines() if "pvt pvtiRegress " not in l]
check("full-strip twin byte-identical elsewhere",
      base_lines == outt.splitlines())

# --- loud rejections ----------------------------------------------------------------
def reject(name, bad_src, needle):
    rcx, outx = run_text(bad_src)
    check(f"reject {name}", rcx != 0 and needle in outx,
          outx.strip().splitlines()[-1][-140:] if rcx else "RAN OK")


def insert_in_pvti(body, sub=None):
    if sub is None:
        a, b = block_span(SRC, "pvtiRegress")
        return SRC[:b - 1] + body + "\n" + SRC[b - 1:]
    return insert_in_sub(SRC, "pvtiRegress", sub, body)


reject("unknown top-level key", insert_in_pvti("    bogus 1;"), "unknown entry 'bogus'")
reject("unknown parameter kind",
       SRC.replace("kind bic; pair (methane propane);",
                   "kind kijk; pair (methane propane);"),
       "unknown kind")
reject("bic self pair",
       SRC.replace("pair (methane propane);", "pair (methane methane);"),
       "distinct components")
reject("bic undeclared component",
       SRC.replace("pair (methane propane);", "pair (methane butane);"),
       "not in this mixture")
reject("bic pair length",
       SRC.replace("pair (methane propane);", "pair (methane);"),
       "exactly two components")
reject("bic declares component",
       SRC.replace("kind bic; pair (methane propane);",
                   "kind bic; pair (methane propane); component methane;"),
       "must not declare a component")
reject("shiftC missing component",
       SRC.replace("kind shiftC; component propane;", "kind shiftC;"),
       "needs a component")
reject("shiftC declares pair",
       SRC.replace("kind shiftC; component propane;",
                   "kind shiftC; component propane; pair (methane ethane);"),
       "must not declare a pair")
reject("duplicate bic pair",
       insert_in_pvti("kij13b { kind bic; pair (propane methane); init 0.0;"
                      " lo -0.2; hi 0.2; step 1.0e-4; }", "parameters"),
       "two bic parameters")
reject("duplicate shiftC target",
       insert_in_pvti("cProp2 { kind shiftC; component propane; init 0.0;"
                      " lo -1.0e-4; hi 1.0e-4; step 1.0e-3; }", "parameters"),
       "two shiftC parameters")
reject("lo >= hi",
       SRC.replace("init 0.02; lo -0.2; hi 0.2;", "init 0.02; lo 0.3; hi 0.2;"),
       "needs lo < hi")
reject("init outside bounds",
       SRC.replace("init 0.02; lo -0.2; hi 0.2;", "init 0.5; lo -0.2; hi 0.2;"),
       "init must lie inside")
reject("non-positive step",
       SRC.replace("hi 0.2; step 1.0e-4;", "hi 0.2; step 0.0;"),
       "positive finite-difference step")
reject("missing step",
       SRC.replace("hi 0.2; step 1.0e-4; }", "hi 0.2; }"),
       "needs init, lo, hi and step")
reject("unknown observation kind",
       SRC.replace("kind molarVolume; T 230.0", "kind densityX; T 230.0"),
       "unknown kind")
reject("molarVolume missing phase",
       SRC.replace("T 230.0; p 2.000000e+07; phase liquid;",
                   "T 230.0; p 2.000000e+07;"),
       "needs a phase")
reject("unknown phase word",
       SRC.replace("phase liquid; value 5.6771234143103210e-05",
                   "phase gas; value 5.6771234143103210e-05"),
       "phase must be liquid or vapour")
reject("bubblePressure declares p",
       insert_in_pvti("bp { kind bubblePressure; T 250.0; p 1.0e6;"
                      " value 1.0; sigma 1.0; }", "observations"),
       "must not declare p or phase")
reject("vaporFraction declares phase",
       insert_in_pvti("vf { kind vaporFraction; T 250.0; p 3.0e6;"
                      " phase liquid; value 0.5; sigma 1.0; }", "observations"),
       "must not declare phase")
reject("non-positive sigma",
       SRC.replace("value 5.6771234143103210e-05; sigma 1.0e-08;",
                   "value 5.6771234143103210e-05; sigma 0.0;"),
       "'sigma' must be positive")
reject("non-positive T",
       SRC.replace("T 230.0; p 2.000000e+07;", "T 0.0; p 2.000000e+07;"),
       "'T' must be positive")
reject("missing observation value",
       SRC.replace("value 5.6771234143103210e-05; ", ""),
       "is missing 'value'")
reject("adjoint gradient with flash observation",
       insert_in_pvti("bp { kind bubblePressure; T 250.0; value 1.0;"
                      " sigma 1.0; }", "observations"),
       "adjoint has no kernel")
reject("unknown gradient word",
       SRC.replace("gradient adjoint;", "gradient magic;"),
       "must be adjoint or finiteDifference")
reject("bic pair with declared temperature slope",
       SRC + "\nbinaryInteractionT {\n    methane { propane { kT -1.0e-4; }; };\n}\n",
       "constant-kij regression only")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
