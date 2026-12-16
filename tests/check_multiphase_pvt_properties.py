#!/usr/bin/env python3
"""5.481 (PVTMP): unified PVT prices the 3D multiphase apps' phase properties.

Before this increment the 3D VOF and Euler-Euler apps declared their fluids by
hand (`surfaceTension{ sigma; rho; nu; }`, `fluid{ rhoG; rhoL; muG; muL; }`),
while every 1D case on the same composition flashed it. A case-level
`properties{ model liveFlash; composition; temperature; pressure; [parachors]; }`
now asks `cf_pvt` at one (T, p) and gets both phases at once:

  rhoL, rhoV   phase mass densities           (tpFlash via flowPhaseProperties)
  muL,  muV    LBC phase viscosities          (flowPhaseProperties)
  sigma        Weinaug-Katz [N/m]             (only when parachors declared)
  nuL,  nuV    mu/rho kinematic viscosities

The VOF momentum is one-fluid kinematic: the alpha = 1 (liquid) phase is its
reference, so it reads sigma, rhoL and nuL; rhoV/muV are flashed and logged but
no variable-density momentum is claimed. Euler-Euler is truly two-fluid: gas =
vapour (rhoG = rhoV, muG = muV), liquid = (rhoL, muL).

What is verified, in order:

  A. VOF provenance. The `multiphase properties:` line matches an independent
     PURE-PYTHON derivation (PR cubic flash with Wilson K / Rachford-Rice /
     successive substitution + LBC residual viscosity + Weinaug-Katz, all
     transcribed from the published formulas, no library call) and repeats
     chflow-pvt at the same (T, p, composition). The `vof csf` line reports
     sigma/rhoL and nuL = muL/rhoL, and the solved Laplace jump dp is within
     a few percent of sigma/(rhoL R).

  B. VOF plumbing. A typed twin (`properties` dropped, sigma/rhoL/nuL written
     into surfaceTension from the independent derivation) reproduces alpha,
     kappa, U, p and csf to output rounding; the twin prints no multiphase
     line. A state mutation to p = 3.5 MPa with an explicit SI parachor list
     matches the independent derivation there, and its csf scales with the
     new sigma/rhoL.

  C. Euler-Euler provenance and dynamics. The logged rhoG/rhoL/muG/muL equal
     the independent derivation and chflow-pvt; rhoG is the flashed vapour.
     Every EE frame equals the closed-form implicit drag pair replay
     (a = K dt/(alphaG rhoG), b = K dt/(alphaL rhoL)) with the independent
     rhoG/rhoL; the mixture momentum invariant and phase masses hold.

  D. Euler-Euler typed twin and viscosity arms. A typed fluid{} twin with the
     independent numbers reproduces every frame. A schillerNaumann arm replays
     per step with K = 3/4 Cd(Re) rhoL alphaG |s| / d using the independent
     rhoL/muL, and a tiny inlet-driven channel arm reads muG (the PVT run
     matches its typed twin, while a x100 muG mutation moves it far outside
     tolerance).

  E. Refusals. VOF: sigma/rho/nu/sigmaFromP beside properties; missing or
     malformed parachors; unknown/phase keys; empty block; missing/unknown
     model; missing/empty composition; negative fraction; unknown component;
     missing/negative temperature; non-positive pressure; single-phase state;
     bad flashTol/flashMaxIter; properties beside velocity{} or without
     surfaceTension{}. Euler: properties beside fluid{}, single-phase state,
     and neither fluid{} nor properties{}.

usage: check_multiphase_pvt_properties.py <vof> <euler> <pvt> <vof-case>
                                          <euler-case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)

VOF = os.path.abspath(sys.argv[1])
EULER = os.path.abspath(sys.argv[2])
PVT = os.path.abspath(sys.argv[3])
CASE_VOF = os.path.abspath(sys.argv[4])
CASE_EULER = os.path.abspath(sys.argv[5])

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
CGS_TO_SI = 10.0 ** -6.75

# Component data (MW [g/mol], Tc [K], Pc [bar], acentric) and Weinaug-Katz cgs
# parachors transcribed from src/pvt/src/ComponentData.cpp and componentData.cpp.
COMPONENTS = {
    "methane": (16.043, 190.564, 45.992, 0.0115),
    "ethane": (30.070, 305.322, 48.722, 0.0995),
    "propane": (44.097, 369.834, 42.477, 0.1523),
}
PARACHORS_CGS = {"methane": 77.0, "ethane": 108.0, "propane": 150.3}

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def strip_comments(text):
    return re.sub(r"//[^\n]*", "", text)


def find_block(text, key):
    m = re.search(r"(?m)^[ \t]*" + re.escape(key) + r"\s*\{", text)
    if not m:
        raise RuntimeError("no %s{} block" % key)
    ob = m.end() - 1
    depth = 0
    i = ob
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return m.start(), ob, i
        i += 1
    raise RuntimeError("unbalanced %s{} block" % key)


def block_text(text, key):
    _, ob, cb = find_block(text, key)
    return text[ob:cb + 1]


def remove_block(text, key):
    s, ob, cb = find_block(text, key)
    return text[:s] + text[cb + 1:]


def replace_block(text, key, new):
    s, ob, cb = find_block(text, key)
    return text[:s] + new + text[cb + 1:]


def insert_block_end(text, key, add):
    _, ob, cb = find_block(text, key)
    return text[:cb] + add + text[cb:]


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


TMP = tempfile.mkdtemp(prefix="chflow-multiphase-pvt-")


def run(exe, text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    p = subprocess.run([exe, path], capture_output=True, text=True, cwd=TMP)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-1200:]))
    return blob, p.returncode


def refuse(exe, text, tag, needle):
    blob, rc = run(exe, text, tag, expect_zero=False)
    if rc == 0:
        fail("refusal %s: run succeeded instead of refusing" % tag)
    elif needle not in blob:
        fail("refusal %s: expected %r in\n%s" % (tag, needle, blob[-900:]))
    else:
        ok("refused %s" % tag)


# ------------------------------------------------------------- PR + LBC + WK --
# Independent transcription of the published relations (Peng-Robinson 1976
# cubic via Wilson K / Rachford-Rice / successive-substitution flash, the
# Lohrenz-Bray-Clark 1964 residual viscosity with Stiel-Thodos dilute gas,
# and Weinaug-Katz 1943). No call into chflow-pvt or cf_pvt.

def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def wilson_k(comp, T, p):
    _, tc, pc, w = comp
    return pc / p * math.exp(5.373 * (1.0 + w) * (1.0 - tc / T))


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [math.cbrt(-q / 2.0 + s) + math.cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def pr_state(comps, x, T, p, pref):
    n = len(comps)
    aI, bI = [], []
    aij = [[0.0] * n for _ in range(n)]
    RT = R * T
    for i, (mw, tc, pc, w) in enumerate(comps):
        k = pr76_kappa(w)
        alpha = (1.0 + k * (1.0 - math.sqrt(T / tc))) ** 2
        rtc = R * tc
        aI.append(OMEGA_A * rtc * rtc / pc * alpha)
        bI.append(OMEGA_B * rtc / pc)
    a_mix = b_mix = 0.0
    for i in range(n):
        b_mix += x[i] * bI[i]
        for j in range(n):
            a = math.sqrt(aI[i] * aI[j])
            aij[i][j] = a
            a_mix += x[i] * x[j] * a
    A = a_mix * p / (RT * RT)
    B = b_mix * p / RT
    roots = [z for z in cubic_real_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                                         -(A * B - B * B - B ** 3))
             if z > B * (1.0 + 1e-12)]
    if not roots:
        raise RuntimeError("PR cubic has no physical root")
    distinct = []
    for z in roots:
        if z not in distinct:
            distinct.append(z)
    log_base = 2.0 * SQRT2 * B

    def build(Z):
        vm = Z * RT / p
        log_term = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        ln_phi, gibbs = [], 0.0
        for i in range(n):
            sum_a = sum(x[j] * aij[i][j] for j in range(n))
            bi_b = bI[i] / b_mix
            lp = (bi_b * (Z - 1.0) - math.log(Z - B)
                  - A / log_base * (2.0 * sum_a / a_mix - bi_b) * log_term)
            ln_phi.append(lp)
            gibbs += x[i] * lp
        return dict(Vm=vm, lnPhi=ln_phi, gibbs=gibbs)

    if pref == "Liquid":
        pick = min(distinct)
    elif pref == "Vapor":
        pick = max(distinct)
    else:
        pick = distinct[0]
        for z in distinct:
            if build(z)["gibbs"] < build(pick)["gibbs"]:
                pick = z
    return build(pick)


def normalise(v):
    s = sum(v)
    if s <= 0.0:
        raise RuntimeError("zero composition")
    return [q / s for q in v]


def rr_residue(z, K, beta):
    return sum(zi * (ki - 1.0) / (1.0 + beta * (ki - 1.0))
               for zi, ki in zip(z, K))


def solve_rr(z, K):
    lo, hi, beta = 0.0, 1.0, 0.5
    for _ in range(100):
        f = rr_residue(z, K, beta)
        if f > 0.0:
            lo = beta
        else:
            hi = beta
        df = 0.0
        for zi, ki in zip(z, K):
            d = ki - 1.0
            w = 1.0 + beta * d
            df -= zi * d * d / (w * w)
        nxt = beta - f / df if df != 0.0 else 0.5 * (lo + hi)
        if not (lo < nxt < hi):
            nxt = 0.5 * (lo + hi)
        if abs(nxt - beta) < 1e-15:
            beta = nxt
            break
        beta = nxt
    return beta


def flash(names, feed, T, p):
    comps = [(COMPONENTS[nm][0] * 1.0e-3, COMPONENTS[nm][1],
              COMPONENTS[nm][2] * 1.0e5, COMPONENTS[nm][3]) for nm in names]
    n = len(names)
    z = normalise(list(feed))
    K = [wilson_k(c, T, p) for c in comps]
    for _ in range(1000):
        f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
        if f0 <= 0.0:
            x = list(z)
            ys = [K[i] * z[i] for i in range(n)]
            s = sum(ys)
            y = [q / s for q in ys]
        elif f1 >= 0.0:
            y = list(z)
            xs = [z[i] / K[i] for i in range(n)]
            s = sum(xs)
            x = [q / s for q in xs]
        else:
            beta = solve_rr(z, K)
            x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            y = [K[i] * x[i] for i in range(n)]
            x, y = normalise(x), normalise(y)
        sl = pr_state(comps, x, T, p, "Liquid")
        sv = pr_state(comps, y, T, p, "Vapor")
        change = 0.0
        for i in range(n):
            nk = math.exp(sl["lnPhi"][i] - sv["lnPhi"][i])
            change = max(change, abs(math.log(nk / K[i])))
            K[i] = nk
        if change < 1.0e-12:
            break
    f0, f1 = rr_residue(z, K, 0.0), rr_residue(z, K, 1.0)
    spread = max(abs(k - 1.0) for k in K)
    two = False
    beta = 0.0
    if f0 > 0.0 and f1 < 0.0 and spread > 1e-6:
        beta = solve_rr(z, K)
        if 0.0 < beta < 1.0:
            xt = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
            yt = [K[i] * xt[i] for i in range(n)]
            xt, yt = normalise(xt), normalise(yt)
            if max(abs(yt[i] - xt[i]) for i in range(n)) > 1e-8:
                two = True
    if not two:
        return None
    x = [z[i] / (1.0 + beta * (K[i] - 1.0)) for i in range(n)]
    y = [K[i] * x[i] for i in range(n)]
    x, y = normalise(x), normalise(y)
    vl = pr_state(comps, x, T, p, "Liquid")["Vm"]
    vg = pr_state(comps, y, T, p, "Vapor")["Vm"]
    return x, y, vl, vg, beta


def viscosity_reducing(Tc, Pc, MWg):
    pcAtm = Pc / 101325.0
    return Tc ** (1.0 / 6.0) / (math.sqrt(MWg) * pcAtm ** (2.0 / 3.0))


def stiel_thodos(T, Tc, Pc, MWg):
    Tr = T / Tc
    xi = viscosity_reducing(Tc, Pc, MWg)
    if Tr > 1.5:
        return 17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / xi
    return 34.0e-5 * Tr ** 0.94 / xi


def lbc_mu(T, Vm, zs, names):
    MWs = [COMPONENTS[nm][0] for nm in names]
    Tcs = [COMPONENTS[nm][1] for nm in names]
    Pcs = [COMPONENTS[nm][2] * 1.0e5 for nm in names]
    Vcs = [0.3074 * R * Tcs[i] / Pcs[i] for i in range(len(names))]
    Tc = sum(z * c for z, c in zip(zs, Tcs))
    MW = sum(z * c for z, c in zip(zs, MWs))
    Pc = sum(z * c for z, c in zip(zs, Pcs))
    Vc = sum(z * c for z, c in zip(zs, Vcs))
    rr = Vc / Vm
    num = sum(zs[i] * stiel_thodos(T, Tcs[i], Pcs[i], MWs[i]) * math.sqrt(MWs[i])
              for i in range(len(names)))
    den = sum(zs[i] * math.sqrt(MWs[i]) for i in range(len(names)))
    mu0Cp = num / den
    xi = viscosity_reducing(Tc, Pc, MW)
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr * rr
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    return (mu0Cp + (poly ** 4 - 1.0e-4) / xi) * 1.0e-3


def phase_props(names, feed, T, p, parachors):
    fl = flash(names, feed, T, p)
    if fl is None:
        raise RuntimeError("state is single phase")
    x, y, vl, vg, beta = fl
    ML = sum(x[i] * COMPONENTS[names[i]][0] for i in range(len(names))) / 1000.0
    MV = sum(y[i] * COMPONENTS[names[i]][0] for i in range(len(names))) / 1000.0
    rhoL, rhoV = ML / vl, MV / vg
    muL, muV = lbc_mu(T, vl, x, names), lbc_mu(T, vg, y, names)
    sigma = None
    if parachors is not None:
        sigma = sum(q * (xi / vl - yi / vg)
                    for q, xi, yi in zip(parachors, x, y)) ** 4
    return dict(beta=beta, rhoL=rhoL, rhoV=rhoV, muL=muL, muV=muV,
                sigma=sigma, nuL=muL / rhoL, nuV=muV / rhoV)


# --------------------------------------------------------------- case parse --
def parse_properties_block(text):
    pb = block_text(text, "properties")
    T = float(re.search(r"\btemperature\s+(" + NUM + r")\s*;", pb).group(1))
    p = float(re.search(r"\bpressure\s+(" + NUM + r")\s*;", pb).group(1))
    comp = block_text(pb, "composition")
    pairs = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s+(" + NUM + r")\s*;", comp)
    names = [n for n, _ in pairs]
    zraw = [float(v) for _, v in pairs]
    s = sum(zraw)
    z = [q / s for q in zraw]
    m = re.search(r"\bparachors\s+([^;]+);", pb)
    if m is None:
        parachors = None
    elif m.group(1).strip() == "fromTable":
        parachors = [PARACHORS_CGS[n] * CGS_TO_SI for n in names]
    else:
        vals = [float(v) for v in re.findall(NUM, m.group(1))]
        parachors = vals
    return dict(T=T, p=p, names=names, z=z, parachors=parachors)


def parse_props_word(text, key):
    m = re.search(r"(?m)^[ \t]*" + re.escape(key) + r"\s+(" + NUM + r")\s*;",
                  text)
    return float(m.group(1))


# ------------------------------------------------------------- log parsers ---
MP_RE = re.compile(
    r"multiphase properties: model (\S+) T (\S+) p (\S+) rhoL (\S+) rhoV (\S+) "
    r"muL (\S+) muV (\S+) beta (\S+) sigma (\S+)")


def parse_mp(blob):
    m = MP_RE.search(blob)
    if not m:
        return None
    d = {"model": m.group(1), "Ttok": m.group(2), "ptok": m.group(3),
         "rhoL_tok": m.group(4), "rhoV_tok": m.group(5),
         "muL_tok": m.group(6), "muV_tok": m.group(7),
         "beta_tok": m.group(8), "sigma_tok": m.group(9)}
    d["T"] = float(m.group(2))
    d["p"] = float(m.group(3))
    d["rhoL"] = float(m.group(4))
    d["rhoV"] = float(m.group(5))
    d["muL"] = float(m.group(6))
    d["muV"] = float(m.group(7))
    d["beta"] = float(m.group(8))
    d["sigma"] = None if m.group(9) == "none" else float(m.group(9))
    return d


def parse_vof_csf(blob):
    m = re.search(r"vof csf: sigma/rho (" + NUM + r") nu (" + NUM + r")", blob)
    if not m:
        return None
    return float(m.group(1)), float(m.group(2))


def parse_vof_final(blob):
    best = None
    for m in re.finditer(r"vof t (" + NUM + r") mass (" + NUM + r") massErr ("
                         + NUM + r") .*? dp (" + NUM + r") ", blob):
        best = {"t": float(m.group(1)), "mass": float(m.group(2)),
                "dp": float(m.group(4))}
    return best


def parse_vof_maxf(blob):
    m = re.search(r"vof csf: sigma/rho (" + NUM + r") nu (" + NUM + r")"
                  r".*?max \|f\| (" + NUM + r")", blob)
    return float(m.group(3)) if m else None


def parse_ee_fluid(blob):
    m = re.search(r"eulerEuler: rhoG (\S+) rhoL (\S+) muG (\S+) muL (\S+)", blob)
    if not m:
        return None
    return {"rhoG_tok": m.group(1), "rhoL_tok": m.group(2),
            "muG_tok": m.group(3), "muL_tok": m.group(4),
            "rhoG": float(m.group(1)), "rhoL": float(m.group(2)),
            "muG": float(m.group(3)), "muL": float(m.group(4))}


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") "
    r"ULz (" + NUM + r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") "
    r"massG (" + NUM + r") massL (" + NUM + r") cont (" + NUM + r") "
    r"alphaCent (" + NUM + r")")


def parse_ee(blob):
    out = []
    for line in blob.splitlines():
        m = EE_RE.search(line)
        if m:
            out.append({"t": float(m.group(1)), "amax": float(m.group(2)),
                        "ug": float(m.group(3)), "ul": float(m.group(4)),
                        "dpdz": float(m.group(5)), "amin": float(m.group(6)),
                        "massG": float(m.group(7)), "massL": float(m.group(8)),
                        "cont": float(m.group(9)), "acent": float(m.group(10))})
    return out


def pvt_ref(names, z, T, p, tag):
    comp = " ".join("%s %.17g;" % (n, q) for n, q in zip(names, z))
    txt = ("temperature %.17g;\npressures (%.17g);\ncomposition { %s }\n"
           "viscosity { model lbc; }\nsolve { tol 1.0e-12; maxIter 1000; }\n"
           % (T, p, comp))
    blob, rc = run(PVT, txt, tag)
    if rc != 0:
        return None
    rl = re.search(r"pvt liquid rho (\S+)", blob)
    rv = re.search(r"pvt vapour rho (\S+)", blob)
    mu = re.search(r"pvt viscosity liquid (\S+) vapour (\S+)", blob)
    if not (rl and rv and mu):
        fail("chflow-pvt printed no density/viscosity: %s" % blob[-300:])
        return None
    return {"rhoL": float(rl.group(1)), "rhoV": float(rv.group(1)),
            "muL": float(mu.group(1)), "muV": float(mu.group(2))}


def read_vtu(path):
    txt = read(path)
    arrays = {}
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        nm = re.search(r'Name="([^"]+)"', m.group(1))
        if nm:
            arrays[nm.group(1)] = [float(v) for v in m.group(2).split()]
    return arrays


def compare_field(name, a, b, rtol=1e-9, atol=1e-18):
    if len(a) != len(b):
        fail("%s: length %d != %d" % (name, len(a), len(b)))
        return None
    scale = max([abs(v) for v in a] + [0.0])
    md = max(abs(x - y) for x, y in zip(a, b)) if a else 0.0
    if md > rtol * scale + atol:
        fail("%s: max |diff| %.3e > tol %.3e (scale %.3e)"
             % (name, md, rtol * scale + atol, scale))
    return md, scale


# ================================================================= VOF =======
vof_case = read(CASE_VOF)
vof_txt = strip_comments(vof_case)
vp = parse_properties_block(vof_txt)
vind = phase_props(vp["names"], vp["z"], vp["T"], vp["p"], vp["parachors"])

blob, _ = run(VOF, vof_case, "vofPvt")
mp = parse_mp(blob)
csf_log = parse_vof_csf(blob)
fin = parse_vof_final(blob)
maxf = parse_vof_maxf(blob)

if mp is None:
    fail("A: vof PVT run printed no multiphase properties line\n%s" % blob[-900:])
else:
    if mp["model"] != "liveFlash":
        fail("A: model %s != liveFlash" % mp["model"])
    if mp["T"] != vp["T"] or mp["p"] != vp["p"]:
        fail("A: logged T,p (%r,%r) != declared (%r,%r)"
             % (mp["T"], mp["p"], vp["T"], vp["p"]))
    for key in ("beta", "rhoL", "rhoV", "muL", "muV"):
        if key == "beta":
            if abs(mp[key] - vind[key]) > 1e-11:
                fail("A: beta %.17g vs independent %.17g" % (mp[key], vind[key]))
        elif rel(mp[key], vind[key]) > 1e-11:
            fail("A: %s %s vs independent %r (rel %.2e)"
                 % (key, mp[key], vind[key], rel(mp[key], vind[key])))
    if mp["sigma"] is None or rel(mp["sigma"], vind["sigma"]) > 1e-11:
        fail("A: sigma %r vs independent %r" % (mp["sigma"], vind["sigma"]))
    ok("A: VOF multiphase line repeats independent PR+LBC+WK "
       "(rhoL %.2e rhoV %.2e muL %.2e muV %.2e sigma %.2e rel)"
       % (rel(mp["rhoL"], vind["rhoL"]), rel(mp["rhoV"], vind["rhoV"]),
          rel(mp["muL"], vind["muL"]), rel(mp["muV"], vind["muV"]),
          rel(mp["sigma"], vind["sigma"])))

    # chflow-pvt cross-application identity
    ref = pvt_ref(vp["names"], vp["z"], vp["T"], vp["p"], "pvtVofRef")
    if ref is None:
        fail("A: chflow-pvt reference failed")
    else:
        worst = max(rel(mp["rhoL"], ref["rhoL"]), rel(mp["rhoV"], ref["rhoV"]),
                    rel(mp["muL"], ref["muL"]), rel(mp["muV"], ref["muV"]))
        if worst > 1e-10:
            fail("A: chflow-pvt disagreement %.2e" % worst)
        else:
            ok("A: VOF state repeats chflow-pvt at T=%g p=%g (worst rel %.2e)"
               % (vp["T"], vp["p"], worst))

if csf_log is None:
    fail("A: no 'vof csf' log line")
else:
    sor_ind = vind["sigma"] / vind["rhoL"]
    if rel(csf_log[0], sor_ind) > 1e-10:
        fail("A: csf sigma/rho %.12g vs independent %.12g"
             % (csf_log[0], sor_ind))
    if rel(csf_log[1], vind["nuL"]) > 1e-10:
        fail("A: csf nu %.12g vs independent muL/rhoL %.12g"
             % (csf_log[1], vind["nuL"]))
    ok("A: vof csf reports sigma/rho %.6e and nu %.6e (independent: %.6e, %.6e)"
       % (csf_log[0], csf_log[1], sor_ind, vind["nuL"]))

R_DROP = 0.16
if fin is None:
    fail("A: no 'vof t' line")
else:
    dp_exact = sor_ind / R_DROP
    if rel(fin["dp"], dp_exact) > 0.05:
        fail("A: Laplace jump dp %.6e vs sigma/(rhoL R) %.6e (rel %.3e)"
             % (fin["dp"], dp_exact, rel(fin["dp"], dp_exact)))
    else:
        ok("A: Laplace jump dp %.6e vs sigma/(rhoL R) %.6e (rel %.2e%%)"
           % (fin["dp"], dp_exact, 100.0 * rel(fin["dp"], dp_exact)))

# ---- B: typed twin ----------------------------------------------------------
twin = remove_block(vof_txt, "properties")
twin = must_replace(
    twin, "surfaceTension\n{\n    correctors    2;",
    ("surfaceTension\n{\n    sigma %.17g;\n    rho %.17g;\n    nu %.17g;\n"
     "    correctors    2;")
    % (vind["sigma"], vind["rhoL"], vind["nuL"]), "vof-twin")
twin = twin.replace("out_vof_pvt_droplet.vtu", "out_vof_twin.vtu")
twin = twin.replace("initial_vof_pvt_droplet.vtu", "init_vof_twin.vtu")
blob_t, _ = run(VOF, twin, "vofTwin")
if "multiphase properties:" in blob_t:
    fail("B: typed twin printed a multiphase properties line")
else:
    ok("B: typed twin prints no multiphase line")
csf_t = parse_vof_csf(blob_t)
if csf_t is None:
    fail("B: typed twin printed no vof csf line")
else:
    if rel(csf_t[0], sor_ind) > 1e-10 or rel(csf_t[1], vind["nuL"]) > 1e-10:
        fail("B: typed twin csf %.12g/%.12g != declared %.12g/%.12g"
             % (csf_t[0], csf_t[1], sor_ind, vind["nuL"]))
    else:
        ok("B: typed twin reads the declared sigma/rhoL and nuL")

vpvt_keys = ("alpha", "kappa", "U", "p", "csf")
try:
    f_pvt = read_vtu(os.path.join(TMP, "out_vof_pvt_droplet.vtu"))
    f_twin = read_vtu(os.path.join(TMP, "out_vof_twin.vtu"))
except OSError as exc:
    fail("B: cannot read vtu: %s" % exc)
    f_pvt = f_twin = None
if f_pvt and f_twin:
    worst = 0.0
    bad = False
    for key in vpvt_keys:
        res = compare_field("B: vof %s" % key, f_pvt[key], f_twin[key])
        if res is None:
            bad = True
        else:
            worst = max(worst, res[0] / max(res[1], 1e-300))
    if not bad:
        ok("B: VOF PVT vs typed twin .vtu fields agree to output rounding "
           "(worst %.2e of scale)" % worst)

# ---- state mutation: p = 3.5 MPa with an explicit SI parachor list ----------
SI_PARA = [PARACHORS_CGS[n] * CGS_TO_SI for n in vp["names"]]
alt = must_replace(vof_txt, "pressure     3.0e6;", "pressure     3.5e6;", "alt-p")
alt = must_replace(alt, "parachors    fromTable;",
                   "parachors    (%.17g %.17g %.17g);" % tuple(SI_PARA), "alt-par")
alt = alt.replace("out_vof_pvt_droplet.vtu", "out_vof_alt.vtu")
alt = alt.replace("initial_vof_pvt_droplet.vtu", "init_vof_alt.vtu")
blob_a, _ = run(VOF, alt, "vofAlt")
mp_a = parse_mp(blob_a)
csf_a = parse_vof_csf(blob_a)
fin_a = parse_vof_final(blob_a)
maxf_a = parse_vof_maxf(blob_a)
if mp_a is None or csf_a is None or fin_a is None:
    fail("B: state-mutation run missing expected log lines\n%s" % blob_a[-800:])
else:
    aind = phase_props(vp["names"], vp["z"], 280.0, 3.5e6, SI_PARA)
    worst = max(rel(mp_a["rhoL"], aind["rhoL"]), rel(mp_a["rhoV"], aind["rhoV"]),
                rel(mp_a["muL"], aind["muL"]), rel(mp_a["muV"], aind["muV"]),
                rel(mp_a["sigma"], aind["sigma"]))
    if worst > 1e-11:
        fail("B: mutated state disagrees with independent derivation (%.2e)"
             % worst)
    else:
        ok("B: p=3.5 MPa with SI parachor list agrees with independent "
           "derivation (worst rel %.2e); sigma %.6e vs %.6e"
           % (worst, mp_a["sigma"], aind["sigma"]))
    sor_a = aind["sigma"] / aind["rhoL"]
    if rel(csf_a[0], sor_a) > 1e-10 or rel(csf_a[1], aind["nuL"]) > 1e-10:
        fail("B: mutated csf sigma/rho %.12g nu %.12g vs %.12g/%.12g"
             % (csf_a[0], csf_a[1], sor_a, aind["nuL"]))
    if rel(fin_a["dp"], sor_a / R_DROP) > 0.05:
        fail("B: mutated dp %.6e vs sigma/(rhoL R) %.6e"
             % (fin_a["dp"], sor_a / R_DROP))
    if csf_log and csf_a:
        ratio = csf_a[0] / csf_log[0]
        if rel(mp_a["sigma"] / mp_a["rhoL"], csf_a[0]) > 1e-11:
            fail("B: mutated state sigma/rho mismatch")
        if abs(ratio - sor_a / (vind["sigma"] / vind["rhoL"])) > 1e-8 * ratio:
            fail("B: csf ratio moved differently from sigma/rho")
    if maxf and maxf_a and maxf > 0:
        want = maxf * (csf_a[0] / csf_log[0])
        if rel(maxf_a, want) > 1e-8:
            fail("B: max |f| %.12g != base * sigma/rho ratio %.12g"
                 % (maxf_a, want))
        else:
            ok("B: max |f| scales with sigma/rho (%.6e -> %.6e, ratio %.6f)"
               % (maxf, maxf_a, maxf_a / maxf))
try:
    f_alt = read_vtu(os.path.join(TMP, "out_vof_alt.vtu"))
except OSError as exc:
    fail("B: cannot read alt vtu: %s" % exc)
    f_alt = None
if f_pvt and f_alt and csf_log:
    # alpha is not advected; csf must be the base csf times the sigma/rho ratio
    compare_field("B: alt alpha", f_pvt["alpha"], f_alt["alpha"])
    ratio = (mp_a["sigma"] / mp_a["rhoL"]) / (csf_log[0])
    scaled = [v * ratio for v in f_pvt["csf"]]
    compare_field("B: alt csf", f_alt["csf"], scaled, rtol=1e-8, atol=1e-14)
    ok("B: mutated csf equals base csf scaled by sigma/rho ratio %.6f" % ratio)
    if mp is not None and mp_a["p"] != mp["p"]:
        ok("B: state actually moved (p %g -> %g)" % (mp["p"], mp_a["p"]))
    else:
        fail("B: mutation did not change pressure")

# ---- E (VOF refusals) ------------------------------------------------------
def add_st_line(extra):
    return must_replace(vof_txt, "surfaceTension\n{\n    correctors    2;",
                        "surfaceTension\n{\n" + extra + "    correctors    2;",
                        "st-add")


refuse(VOF, add_st_line("    sigma 0.001;\n"), "vof_sigma_conflict",
       "surfaceTension sigma and properties{} both declare")
refuse(VOF, add_st_line("    rho 500.0;\n"), "vof_rho_conflict",
       "surfaceTension rho and properties{} both declare")
refuse(VOF, add_st_line("    nu 1.0e-5;\n"), "vof_nu_conflict",
       "surfaceTension nu and properties{} both declare")
refuse(VOF, add_st_line("    sigmaFromP { }\n"), "vof_sigmap_conflict",
       "surfaceTension sigmaFromP and properties{} both declare")
refuse(VOF, must_replace(vof_txt, "    parachors    fromTable;\n", "", "np"),
       "vof_no_parachors", "needs 'parachors'")
refuse(VOF, must_replace(vof_txt, "parachors    fromTable;",
                         "parachors    fromBook;", "pb"), "vof_bad_parachors",
       "parachors must be fromTable or an SI list")
refuse(VOF, must_replace(vof_txt, "parachors    fromTable;",
                         "parachors    (1.0 1.0);", "pc"), "vof_parachor_count",
       "one SI value per component")
refuse(VOF, must_replace(vof_txt, "parachors    fromTable;",
                         "parachors    (-1.0 1.0 1.0);", "pn"), "vof_parachor_neg",
       "parachors must be positive and finite")
refuse(VOF, insert_block_end(vof_txt, "properties", "    foo 1;\n"),
       "vof_unknown_key", "unknown key 'foo'")
refuse(VOF, insert_block_end(vof_txt, "properties", "    phase liquid;\n"),
       "vof_phase_key", "'phase' selects one phase")
refuse(VOF, replace_block(vof_txt, "properties", "properties { }"),
       "vof_empty_props", "properties: the block is empty")
refuse(VOF, must_replace(vof_txt, "    model        liveFlash;\n", "", "nm"),
       "vof_no_model", "no 'model' declared")
refuse(VOF, must_replace(vof_txt, "model        liveFlash;",
                         "model        constant;", "mc"),
       "vof_const_model", "unknown model 'constant'")
refuse(VOF, must_replace(
    vof_txt, "    composition  { methane 0.40; ethane 0.30; propane 0.30; }\n",
    "", "nc"), "vof_no_composition", "needs a 'composition' block")
refuse(VOF, must_replace(
    vof_txt, "composition  { methane 0.40; ethane 0.30; propane 0.30; }",
    "composition  { }", "ec"), "vof_empty_composition", "composition is empty")
refuse(VOF, must_replace(vof_txt, "methane 0.40;", "methane -0.40;", "nf"),
       "vof_neg_fraction", "must be non-negative and finite")
refuse(VOF, must_replace(vof_txt, "methane 0.40;", "bogus 0.40;", "uc"),
       "vof_unknown_component", "component 'bogus'")
refuse(VOF, must_replace(vof_txt, "    temperature  280.0;\n", "", "nt"),
       "vof_no_temperature", "needs 'temperature' (K)")
refuse(VOF, must_replace(vof_txt, "temperature  280.0;",
                         "temperature  -280.0;", "nt2"),
       "vof_neg_temperature", "temperature must be positive in kelvin")
refuse(VOF, must_replace(vof_txt, "pressure     3.0e6;", "pressure     0.0;", "zp"),
       "vof_zero_pressure", "pressure must be positive in Pa")
single = must_replace(vof_txt, "temperature  280.0;", "temperature  300.0;", "sp1")
single = must_replace(single, "pressure     3.0e6;", "pressure     2.0e6;", "sp2")
refuse(VOF, single, "vof_single_phase", "is single-phase")
refuse(VOF, insert_block_end(vof_txt, "properties", "    flashTol 0.0;\n"),
       "vof_bad_flashtol", "flashTol must be positive and finite")
refuse(VOF, insert_block_end(vof_txt, "properties", "    flashMaxIter 0;\n"),
       "vof_bad_maxiter", "flashMaxIter must be at least 1")
trans = remove_block(vof_txt, "surfaceTension")
trans = trans + "\nvelocity { type uniform; U (0.1 0 0); }\n"
trans = trans.replace("out_vof_pvt_droplet.vtu", "out_vof_trans.vtu")
refuse(VOF, trans, "vof_props_transport", "prices the surface-tension momentum")
refuse(VOF, remove_block(vof_txt, "surfaceTension"), "vof_props_no_st",
       "needs a surfaceTension{} block")

# =============================================================== Euler ======
eu_case = read(CASE_EULER)
eu_txt = strip_comments(eu_case)
ep = parse_properties_block(eu_txt)
eind = phase_props(ep["names"], ep["z"], ep["T"], ep["p"], None)

blob_e, _ = run(EULER, eu_case, "eePvt")
mp_e = parse_mp(blob_e)
fl_e = parse_ee_fluid(blob_e)
fr_e = parse_ee(blob_e)
steps_e = int(parse_props_word(eu_txt, "steps"))
dt_e = parse_props_word(eu_txt, "dt")
beta_e = parse_props_word(eu_txt, "beta")
aG_e = parse_props_word(eu_txt, "alphaG0")

if mp_e is None or fl_e is None:
    fail("C: Euler PVT run missing log lines\n%s" % blob_e[-900:])
else:
    if mp_e["sigma"] is not None:
        fail("C: Euler properties without parachors logged sigma %r"
             % mp_e["sigma"])
    else:
        ok("C: Euler properties{} without parachors logs sigma none")
    # exact token identity between the flash line and the eulerEuler line
    pairs = (("rhoL", "rhoL_tok"), ("rhoV", "rhoG_tok"),
             ("muL", "muL_tok"), ("muV", "muG_tok"))
    bad = [p for p in pairs if mp_e[p[0] + "_tok"] != fl_e[p[1]]]
    if bad:
        fail("C: eulerEuler line does not carry the flashed tokens: %s" % bad)
    else:
        ok("C: eulerEuler line carries the flashed rhoG=rhoV, rhoL, muG=muV, muL")
    for key, val in (("rhoL", eind["rhoL"]), ("rhoV", eind["rhoV"]),
                     ("muL", eind["muL"]), ("muV", eind["muV"])):
        if rel(mp_e[key], val) > 1e-11:
            fail("C: %s %.17g vs independent %.17g" % (key, mp_e[key], val))
    ok("C: Euler multiphase line repeats independent PR+LBC")
    ref = pvt_ref(ep["names"], ep["z"], ep["T"], ep["p"], "pvtEulerRef")
    if ref is None:
        fail("C: chflow-pvt Euler reference failed")
    else:
        worst = max(rel(mp_e["rhoL"], ref["rhoL"]), rel(mp_e["rhoV"], ref["rhoV"]),
                    rel(mp_e["muL"], ref["muL"]), rel(mp_e["muV"], ref["muV"]))
        if worst > 1e-10:
            fail("C: Euler state vs chflow-pvt %.2e" % worst)
        else:
            ok("C: Euler state repeats chflow-pvt (worst rel %.2e)" % worst)

# ---- C: drag-arm closed-form replay ----------------------------------------
rhoG_ind, rhoL_ind = eind["rhoV"], eind["rhoL"]
muL_ind = eind["muL"]
aG, aL = aG_e, 1.0 - aG_e
mG, mL = aG * rhoG_ind, aL * rhoL_ind
if len(fr_e) != steps_e + 1:
    fail("C: expected %d frames, got %d" % (steps_e + 1, len(fr_e)))
else:
    a = beta_e * dt_e / mG
    b = beta_e * dt_e / mL
    D = 1.0 + a + b
    worst = 0.0
    P0 = mG * fr_e[0]["ug"] + mL * fr_e[0]["ul"]
    pscale = abs(mG * fr_e[0]["ug"]) + abs(mL * fr_e[0]["ul"])
    for i in range(1, len(fr_e)):
        ug0, ul0 = fr_e[i - 1]["ug"], fr_e[i - 1]["ul"]
        ug1 = ((1.0 + b) * ug0 + a * ul0) / D
        ul1 = (b * ug0 + (1.0 + a) * ul0) / D
        e = max(abs(fr_e[i]["ug"] - ug1), abs(fr_e[i]["ul"] - ul1))
        worst = max(worst, e)
        if e > 1e-12 + 1e-9 * max(abs(ug1), abs(ul1)):
            fail("C: drag step %d: UG/UL %.12g/%.12g vs closed form %.12g/%.12g"
                 % (i, fr_e[i]["ug"], fr_e[i]["ul"], ug1, ul1))
            break
        P = mG * fr_e[i]["ug"] + mL * fr_e[i]["ul"]
        if abs(P - P0) > 1e-11 * max(pscale, 1e-300):
            fail("C: drag step %d: mixture momentum %.6e != %.6e" % (i, P, P0))
            break
        if abs(fr_e[i]["amax"] - aG) > 1e-12 or abs(fr_e[i]["amin"] - aG) > 1e-12:
            fail("C: drag step %d: alphaG moved" % i)
            break
        if not (-1e-12 <= fr_e[i]["amin"] and fr_e[i]["amax"] <= 1.0 + 1e-12):
            fail("C: drag step %d: alphaG outside [0,1]" % i)
            break
    else:
        ok("C: all %d drag steps equal the closed-form implicit pair with "
           "independent rhoG/rhoL (worst %.2e m/s); mixture momentum invariant"
           % (steps_e, worst))
    # phase masses alpha rho V with the independent densities
    vol = 0.1 * 0.1 * 0.5
    mG_exact, mL_exact = aG * rhoG_ind * vol, aL * rhoL_ind * vol
    if (rel(fr_e[-1]["massG"], mG_exact) > 1e-9
            or rel(fr_e[-1]["massL"], mL_exact) > 1e-9):
        fail("C: phase masses %.12g/%.12g vs alpha rho V %.12g/%.12g"
             % (fr_e[-1]["massG"], fr_e[-1]["massL"], mG_exact, mL_exact))
    else:
        ok("C: phase masses match alpha rho V with independent densities "
           "(rel %.1e / %.1e)"
           % (rel(fr_e[-1]["massG"], mG_exact), rel(fr_e[-1]["massL"], mL_exact)))

# ---- D: Euler typed twin ----------------------------------------------------
fluid_txt = ("fluid\n{\n    rhoG %.17g;\n    rhoL %.17g;\n    muG %.17g;\n"
             "    muL %.17g;\n}" % (eind["rhoV"], eind["rhoL"],
                                    eind["muV"], eind["muL"]))
eu_typed = replace_block(eu_txt, "properties", fluid_txt)
blob_et, _ = run(EULER, eu_typed, "eeTyped")
fr_et = parse_ee(blob_et)
if "multiphase properties:" in blob_et:
    fail("D: Euler typed twin printed a multiphase properties line")
else:
    ok("D: Euler typed twin prints no multiphase line")
if len(fr_et) != len(fr_e):
    fail("D: typed twin frames %d != %d" % (len(fr_et), len(fr_e)))
else:
    worst = 0.0
    bad = False
    for i, (x, y) in enumerate(zip(fr_e, fr_et)):
        for key in ("amax", "ug", "ul", "dpdz", "amin", "massG", "massL",
                    "cont", "acent"):
            d = abs(x[key] - y[key])
            scale = max(abs(x[key]), abs(y[key]))
            worst = max(worst, d / max(scale, 1e-12) if scale > 1e-12 else d)
            if d > 1e-9 * scale + 1e-11:
                fail("D: Euler twin frame %d %s %.12g vs %.12g"
                     % (i, key, x[key], y[key]))
                bad = True
                break
        if bad:
            break
    if not bad:
        ok("D: Euler PVT vs typed fluid{} twin frames identical "
           "(worst %.2e)" % worst)

# ---- D: schillerNaumann arm replay -----------------------------------------
sn = must_replace(
    eu_txt, "drag\n{\n    model constant;\n    beta  1200.0;\n}",
    "drag\n{\n    model schillerNaumann;\n    diameter 0.002;\n}", "sn")
blob_sn, _ = run(EULER, sn, "eeSN")
fr_sn = parse_ee(blob_sn)
dp_sn = 0.002
if len(fr_sn) != steps_e + 1:
    fail("D: SN arm expected %d frames, got %d" % (steps_e + 1, len(fr_sn)))
else:
    worst = 0.0
    bad = False
    for i in range(1, len(fr_sn)):
        ug0, ul0 = fr_sn[i - 1]["ug"], fr_sn[i - 1]["ul"]
        s = abs(ug0 - ul0)
        if s > 0.0:
            Re = rhoL_ind * s * dp_sn / muL_ind
            cd = 0.44 if Re > 1000.0 else (24.0 / Re) * (1.0 + 0.15 * Re ** 0.687)
            K = 0.75 * cd * rhoL_ind * aG * s / dp_sn
        else:
            K = 0.0
        a = K * dt_e / mG
        b = K * dt_e / mL
        D = 1.0 + a + b
        ug1 = ((1.0 + b) * ug0 + a * ul0) / D
        ul1 = (b * ug0 + (1.0 + a) * ul0) / D
        e = max(abs(fr_sn[i]["ug"] - ug1), abs(fr_sn[i]["ul"] - ul1))
        worst = max(worst, e)
        if e > 1e-12 + 1e-9 * max(abs(ug1), abs(ul1)):
            fail("D: SN step %d: %.12g/%.12g vs replay %.12g/%.12g"
                 % (i, fr_sn[i]["ug"], fr_sn[i]["ul"], ug1, ul1))
            bad = True
            break
        if not (-1e-12 <= fr_sn[i]["amin"] and fr_sn[i]["amax"] <= 1.0 + 1e-12):
            fail("D: SN step %d: alphaG outside [0,1]" % i)
            bad = True
            break
    if not bad:
        ok("D: all %d schillerNaumann steps replay with independent rhoL/muL "
           "(worst %.2e m/s)" % (steps_e, worst))

# ---- D: inlet channel arm reads muG ----------------------------------------
chan_block = """block
{
    min   (0 0 0);
    max   (1.0e-4 1.0e-4 4.0e-4);
    cells (1 1 4);
    xmin  { name west;   type wall;   }
    xmax  { name east;   type wall;   }
    ymin  { name south;  type wall;   }
    ymax  { name north;  type wall;   }
    zmin  { name bottom; type outlet; }
    zmax  { name top;    type outlet; }
}"""
chan_fields = """fields
{
    alphaG0 0.4;
    UG (0 0 0);
    UL (0 0 0);
    gravity (0 0 0);
    dpdz 0;
}"""
chan_bounds = """bounds
{
    inlet  { patches (bottom); UG (0 0 0.001); UL (0 0 0.001); alphaG 0.4; }
    outlet { patches (top); p 0; }
    walls  { patches (west east south north); }
}"""
chan_run = """run
{
    steps 50;
    dt 1.0e-4;
    reportEvery 5;
}"""
chan = replace_block(eu_txt, "block", chan_block)
chan = replace_block(chan, "fields", chan_fields)
chan = replace_block(chan, "bounds", chan_bounds)
chan = replace_block(chan, "run", chan_run)
blob_cp, _ = run(EULER, chan, "eeChanPvt")
chan_t = replace_block(chan, "properties", fluid_txt)
blob_ct, _ = run(EULER, chan_t, "eeChanTyped")
muG_big = eind["muV"] * 100.0
chan_m = replace_block(chan, "properties", fluid_txt.replace(
    "muG %.17g;" % eind["muV"], "muG %.17g;" % muG_big))
blob_cm, _ = run(EULER, chan_m, "eeChanBigMu")
fr_cp, fr_ct, fr_cm = parse_ee(blob_cp), parse_ee(blob_ct), parse_ee(blob_cm)
if not fr_cp or len(fr_cp) != len(fr_ct) or len(fr_cp) != len(fr_cm):
    fail("D: inlet arm frame counts differ: %d/%d/%d"
         % (len(fr_cp), len(fr_ct), len(fr_cm)))
else:
    worst = 0.0
    bad = False
    for i, (x, y) in enumerate(zip(fr_cp, fr_ct)):
        for key in ("amax", "ug", "ul", "dpdz", "amin", "massG", "massL",
                    "cont", "acent"):
            d = abs(x[key] - y[key])
            scale = max(abs(x[key]), abs(y[key]))
            worst = max(worst, d / max(scale, 1e-9) if scale > 1e-9 else d)
            if d > 1e-8 * scale + 1e-9:
                fail("D: inlet arm frame %d %s %.12g vs typed %.12g"
                     % (i, key, x[key], y[key]))
                bad = True
                break
        if bad:
            break
    if not bad:
        ok("D: inlet arm PVT matches typed twin (worst %.2e of scale)" % worst)
    ug_t, ug_m = abs(fr_ct[-1]["ug"]), abs(fr_cm[-1]["ug"])
    if abs(ug_m - ug_t) <= 1e-2 * max(ug_t, 1e-12):
        fail("D: x100 muG mutation left the inlet arm unchanged "
             "(%.6e vs %.6e)" % (ug_m, ug_t))
    else:
        ok("D: inlet arm reads muG (x100 muG moves final UGz %.6e -> %.6e, "
           "%.1f%%)" % (ug_t, ug_m, 100.0 * abs(ug_m - ug_t) / max(ug_t, 1e-30)))
    for frx, tag in ((fr_cp, "pvt"), (fr_ct, "typed"), (fr_cm, "mug")):
        for f in frx:
            if not (-1e-12 <= f["amin"] and f["amax"] <= 1.0 + 1e-12):
                fail("D: inlet arm %s left alphaG [0,1]" % tag)
                break

# ---- E (Euler refusals) ----------------------------------------------------
both = eu_txt + "\nfluid { rhoG 42.0; rhoL 470.0; muG 1.0e-5; muL 1.1e-4; }\n"
refuse(EULER, both, "ee_props_and_fluid",
       "properties{} and fluid{} both declare the phase properties")
single_e = must_replace(eu_txt, "temperature  280.0;", "temperature  300.0;", "es1")
single_e = must_replace(single_e, "pressure     3.0e6;", "pressure     2.0e6;", "es2")
refuse(EULER, single_e, "ee_single_phase", "is single-phase")
refuse(EULER, remove_block(eu_txt, "properties"), "ee_no_fluid",
       "case has no fluid{} block")

print("")
if FAILURES:
    print("%d FAILURES" % len(FAILURES))
    sys.exit(1)
print("all checks passed")
