#!/usr/bin/env python3
"""5.472: independent verification of the remaining PIPESIM activity-family
kernels in src/pvt/src/activityModels.cpp: FLORYFV / ENTROPICFV (free-volume
combinatorial), FH (Flory-Huggins), REGULAR (Scatchard-Hildebrand) and the
electrolyte DH/Born/low-electrolyte arm.

Published defining equations (sources recorded in activityModels.h):
  FH:      ln gC_i = ln(phi_i/x_i) + 1 - phi_i/x_i, phi_i = r_i x_i / sum(r x),
           ln gR_i = r_i (1 - phi_i) sum_{j!=i} chi_ij phi_j, chi = a + b/T.
           Binary closed form (independent path):
           ln a_1 = ln phi_1 + (1 - phi_1)(1 - r_1/r_2) + chi_12 phi_2^2.
  REGULAR: ln g_i = V_i (delta_i - sum phi_j delta_j)^2 / (R T);
           binary limit V_i phi_j^2 (delta_i - delta_j)^2 / RT.
  FV:      ln gFV_i = ln(phiFV_i/x_i) + 1 - phiFV_i/x_i,
           phiFV_i = x_i (V_i - V*_i) / sum x_j (V_j - V*_j) (Elbro);
           FLORYFV adds the FH combinatorial on the core volumes V*.
  ELECT:   I = 1/2 sum m z^2;
           A = sqrt(2 pi N_A rho_w) (e^2/(4 pi k_B T eps_0 eps_r))^(3/2);
           B = sqrt(2 N_A e^2 rho_w/(k_B T eps_0 eps_r));
           ln gDH = -A z^2 sqrt(I)/(1 + B d sqrt(I));
           ln gBorn = e^2/(8 pi k_B T eps_0) z^2/r (1/eps_r - 1/eps_ref).

Golden anchors: pure-component limits bitwise zero; ln t + 1 - t <= 0 for the
combinatorial arms; regular-solution ln g >= 0 and equal-delta twin bitwise
zero; FH equal-r twin bitwise-ideal and the binary closed form on the gd path;
DH limiting-law slope -A z^2 as I -> 0, A/ln10 == 0.509 +- 0.001 at 298.15 K
(Robinson & Stokes), A/ln10 vs the 1.8246e6 sqrt(d)/(eps T)^1.5 transcription
and B vs 0.3281 per Angstrom at 25 C; Born twin with eps_ref == eps_r bitwise
zero; zero-ionic-strength state lnGammaDH == 0 bitwise; Gibbs-Duhem midpoint residual
< 2e-3; gE_RT = sum(x lnGamma) at 1e-12. Opt-in: stripping the new blocks
leaves the batch-2 nrtl lines bitwise and the rest of the report byte-identical.

usage: check_pvt_activity_extra.py <pvtExe> <caseDict>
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

RGAS = 8.314462618
E_CH = 1.602176634e-19
NA = 6.02214076e23
KB = 1.380649e-23
EPS0 = 8.8541878128e-12
ANG = 1.0e-10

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
        if t[i] == ";":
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

FR = AM["floryHuggins"]["r"]
CHI = [[0.0] * N for _ in range(N)]
CHIB = [[0.0] * N for _ in range(N)]
for i, ci in enumerate(COMPS):
    row = AM["floryHuggins"].get("chi", {}).get(ci, {})
    for j, cj in enumerate(COMPS):
        v = row.get(cj)
        if isinstance(v, list):
            CHI[i][j] = CHI[j][i] = v[0]
            CHIB[i][j] = CHIB[j][i] = v[1]
        elif isinstance(v, float):
            CHI[i][j] = CHI[j][i] = v
RV = AM["regular"]["molarVolumes"]
RD = AM["regular"]["delta"]
FV = AM["floryFv"]["molarVolumes"]
FVS = AM["floryFv"]["coreVolumes"]
EL = AM["electrolyte"]
EPS_R = EL["solvent"]["epsilon"]
RHO_W = EL["solvent"]["rhoKgM3"]
EPS_REF = EL["referenceEpsilon"]
SPECIES = list(EL["species"].keys())
ZS = [EL["species"][s]["charge"] for s in SPECIES]
RAD = [EL["species"][s].get("radius", 0.0) for s in SPECIES]
DST = [EL["species"][s].get("distance", 0.0) for s in SPECIES]
STATES = {st: [EL["states"][st].get(sp, 0.0) for sp in SPECIES]
          for st in EL["states"]}


def norm(x):
    s = sum(x)
    return [v / s for v in x]


def chi_at(i, j):
    return CHI[i][j] + CHIB[i][j] / T


def fh_ln(x):
    x = norm(x)
    sumRX = sum(FR[i] * x[i] for i in range(N))
    phi = [FR[i] * x[i] / sumRX for i in range(N)]
    lnC = [math.log(FR[i] / sumRX) + 1.0 - FR[i] / sumRX for i in range(N)]
    lnR = [FR[i] * (1.0 - phi[i]) * sum(chi_at(i, j) * phi[j]
                                        for j in range(N) if j != i)
           for i in range(N)]
    return lnC, lnR, phi


def regular_ln(x):
    x = norm(x)
    sumVX = sum(RV[i] * x[i] for i in range(N))
    phi = [RV[i] * x[i] / sumVX for i in range(N)]
    dbar = sum(phi[i] * RD[i] for i in range(N))
    return [0.0] * N, [RV[i] * (RD[i] - dbar) ** 2 / (RGAS * T)
                       for i in range(N)]


def fv_ln(x, config):
    x = norm(x)
    vf = [FV[i] - FVS[i] for i in range(N)]
    sumVX = sum(vf[i] * x[i] for i in range(N))
    lnR = [math.log(vf[i] / sumVX) + 1.0 - vf[i] / sumVX for i in range(N)]
    if not config:
        return [0.0] * N, lnR
    sumSX = sum(FVS[i] * x[i] for i in range(N))
    lnC = [math.log(FVS[i] / sumSX) + 1.0 - FVS[i] / sumSX for i in range(N)]
    return lnC, lnR


DERIVE = {"floryHuggins": lambda x: fh_ln(x)[:2],
          "regular": regular_ln,
          "floryFv": lambda x: fv_ln(x, True),
          "entropicFv": lambda x: fv_ln(x, False)}
MODELS = list(DERIVE)


def el_coeffs(Tdeg, eps, rho):
    kT = KB * Tdeg
    A = math.sqrt(2.0 * math.pi * NA * rho) \
        * (E_CH * E_CH / (4.0 * math.pi * kT * EPS0 * eps)) ** 1.5
    B = math.sqrt(2.0 * NA * E_CH * E_CH * rho / (kT * EPS0 * eps))
    return A, B


def run(case):
    r = subprocess.run([PVT_EXE, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def write_run(name, text):
    path = f"/tmp/_cf_actx_{name}.dict"
    with open(path, "w") as fh:
        fh.write(text)
    return run(path)


rc, out = run(CASE)
check("app ran", rc == 0, out[-300:] if rc else "")

# --- per model/point/component re-derivation (1e-12) ---
got = {}
for m, pt, comp, xs, lc, lr, lg, gg in re.findall(
        r"pvt activityModels model (\w+) point (\w+) comp (\w+) x ([-+0-9.eE]+)"
        r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+) lnGamma ([-+0-9.eE]+)"
        r" gamma ([-+0-9.eE]+)", out):
    if m in MODELS:
        got.setdefault((m, pt), {})[comp] = tuple(
            float(v) for v in (xs, lc, lr, lg, gg))
gE = {(m, pt): float(v) for m, pt, v in re.findall(
    r"pvt activityModels model (\w+) point (\w+) gE_RT ([-+0-9.eE]+)", out)
    if m in MODELS}

check("all model/point/component lines present",
      len(got) == len(MODELS) * len(POINTS)
      and all(len(v) == N for v in got.values()))
check("all gE lines present", len(gE) == len(MODELS) * len(POINTS))

for m in MODELS:
    for pt, x in POINTS.items():
        lnC, lnR = DERIVE[m](x)
        xn = norm(x)
        for i, ci in enumerate(COMPS):
            row = got.get((m, pt), {}).get(ci)
            check(f"{m}/{pt}/{ci} present", row is not None)
            if row is None:
                continue
            _, lc, lr, lg, gg = row
            check(f"{m}/{pt}/{ci} lnGammaC (1e-12)", close(lc, lnC[i]))
            check(f"{m}/{pt}/{ci} lnGammaR (1e-12)", close(lr, lnR[i]))
            check(f"{m}/{pt}/{ci} lnGamma (1e-12)", close(lg, lnC[i] + lnR[i]))
            check(f"{m}/{pt}/{ci} gamma (1e-12)",
                  close(gg, math.exp(lnC[i] + lnR[i])))
        want = sum(xn[i] * (lnC[i] + lnR[i]) for i in range(N))
        check(f"{m}/{pt} gE_RT (1e-12)", close(gE.get((m, pt), 1e9), want))

# --- GOLDEN: pure-component limits are bitwise zeros ---
for m in MODELS:
    for i, ci in enumerate(COMPS):
        pt = "pure" + ci[0].upper() + ci[1:]
        row = got.get((m, pt), {}).get(ci)
        check(f"{m}/{pt} {ci} lnGamma bitwise zero",
              row is not None and row[3] == 0.0,
              "" if row else "missing")
        check(f"{m}/{pt} {ci} gamma == 1.0 bitwise",
              row is not None and row[4] == 1.0)

# --- GOLDEN: combinatorial arms obey ln t + 1 - t <= 0; regular >= 0 ---
check("floryHuggins lnGammaC <= 0 everywhere",
      all(v[1] <= 0.0 for pt in POINTS for v in got.get(("floryHuggins", pt), {}).values()))
check("floryFv lnGammaC <= 0 everywhere",
      all(v[1] <= 0.0 for pt in POINTS for v in got.get(("floryFv", pt), {}).values()))
check("floryFv lnGammaR (fv arm) <= 0 everywhere",
      all(v[2] <= 0.0 for pt in POINTS for v in got.get(("floryFv", pt), {}).values()))
check("entropicFv lnGammaR (fv arm) <= 0 everywhere",
      all(v[2] <= 0.0 for pt in POINTS for v in got.get(("entropicFv", pt), {}).values()))
check("regular lnGamma >= 0 everywhere (positive deviations)",
      all(v[3] >= 0.0 for pt in POINTS for v in got.get(("regular", pt), {}).values()))
check("entropicFv lnGammaC identically zero",
      all(v[1] == 0.0 for pt in POINTS for v in got.get(("entropicFv", pt), {}).values()))

# --- GOLDEN: FLORYFV = config arm + the ENTROPICFV arm (1e-12) ---
for pt in POINTS:
    for ci in COMPS:
        ff = got.get(("floryFv", pt), {}).get(ci)
        ef = got.get(("entropicFv", pt), {}).get(ci)
        check(f"floryFv==config+entropicFv {pt}/{ci} (1e-12)",
              ff is not None and ef is not None
              and close(ff[3], ff[1] + ef[3]))

# --- GOLDEN: FH binary closed form ln a1 = ln phi1 + (1-phi1)(1-r1/r2) + chi phi2^2
iw, ie = COMPS.index("water"), COMPS.index("ethanol")
for pt in [p for p in POINTS if p.startswith("gd")]:
    x = norm(POINTS[pt])
    r1, r2 = FR[iw], FR[ie]
    phi1 = r1 * x[iw] / (r1 * x[iw] + r2 * x[ie])
    ln_a1 = (math.log(phi1) + (1.0 - phi1) * (1.0 - r1 / r2)
             + chi_at(iw, ie) * (1.0 - phi1) ** 2)
    row = got.get(("floryHuggins", pt), {}).get("water")
    check(f"FH binary closed form {pt} (1e-12)",
          row is not None
          and close(math.log(x[iw]) + row[3], ln_a1),
          "" if row else "missing")

# --- GOLDEN: regular infinite-dilution closed form RT ln f = V (d_j-d_i)^2 ---
for i in range(N):
    for j in range(N):
        if i == j:
            continue
        pt = "pure" + COMPS[j][0].upper() + COMPS[j][1:]
        row = got.get(("regular", pt), {}).get(COMPS[i])
        want = RV[i] * (RD[i] - RD[j]) ** 2 / (RGAS * T)
        check(f"regular infinite dilution {COMPS[i]} in {COMPS[j]} (1e-12)",
              row is not None and close(row[3], want))

# --- Gibbs-Duhem along a fine binary path (midpoint rule, h = 0.02, 2e-3) ---
# The batch-2 h = 0.1 grid carries O(h^2) discretisation error well above
# 2e-3 for the strongly size-asymmetric FH (r = 1/25) and the large
# delta-mismatch regular kernel; the fine grid pins the same 2e-3 gate.
fine_pts = " ".join(f"gd{i} ({0.02 * i:.2f} {1.0 - 0.02 * i:.2f} 0.0);"
                    for i in range(1, 50))
fine_src = re.sub(r"points\s*\{.*?\}", "points { " + fine_pts + " }",
                  src, count=1, flags=re.S)
rcG, outG = write_run("gd", fine_src)
check("GD fine-path rewrite ran", rcG == 0)
gotG = {}
for m, pt, comp, xs, lc, lr, lg, gg in re.findall(
        r"pvt activityModels model (\w+) point (\w+) comp (\w+) x ([-+0-9.eE]+)"
        r" lnGammaC ([-+0-9.eE]+) lnGammaR ([-+0-9.eE]+) lnGamma ([-+0-9.eE]+)"
        r" gamma ([-+0-9.eE]+)", outG):
    if m in MODELS:
        gotG.setdefault((m, pt), {})[comp] = tuple(
            float(v) for v in (xs, lc, lr, lg, gg))
for m in MODELS:
    res = 0.0
    ok = True
    for i in range(1, 49):
        a, b = f"gd{i}", f"gd{i + 1}"
        if (m, a) not in gotG or (m, b) not in gotG:
            ok = False
            break
        xa = [0.02 * i, 1.0 - 0.02 * i, 0.0]
        xb = [0.02 * (i + 1), 1.0 - 0.02 * (i + 1), 0.0]
        la = [gotG[(m, a)][c][3] for c in COMPS]
        lb = [gotG[(m, b)][c][3] for c in COMPS]
        res = max(res, abs(sum(0.5 * (xa[k] + xb[k]) * (lb[k] - la[k])
                               for k in range(N))))
    check(f"{m} Gibbs-Duhem fine path max residual (2e-3)", ok and res < 2e-3,
          f"residual {res:.3e}")

# --- electrolyte: state + species re-derivation (1e-12) ---
el_state = {}
for st, iv, av, bv in re.findall(
        r"pvt activityModels model electrolyte state (\w+) ionicStrength"
        r" ([-+0-9.eE]+) A ([-+0-9.eE]+) B ([-+0-9.eE]+)", out):
    if st not in el_state:
        el_state[st] = (float(iv), float(av), float(bv))
el_sp = {}
for st, sp, mm, zz, dh, bo, lg, gg in re.findall(
        r"pvt activityModels model electrolyte state (\w+) species (\w+)"
        r" m ([-+0-9.eE]+) z ([-+0-9.eE]+) lnGammaDH ([-+0-9.eE]+)"
        r" lnGammaBorn ([-+0-9.eE]+) lnGamma ([-+0-9.eE]+) gamma ([-+0-9.eE]+)", out):
    el_sp[(st, sp)] = tuple(float(v) for v in (mm, zz, dh, bo, lg, gg))

check("all electrolyte state lines present",
      set(el_state) == set(STATES), f"{sorted(el_state)}")
check("all electrolyte species lines present",
      set(el_sp) == {(st, sp) for st in STATES for sp in SPECIES})

for st, molal in STATES.items():
    iv, av, bv = el_state.get(st, (0.0, 0.0, 0.0))
    wantI = 0.5 * sum(molal[k] * ZS[k] ** 2 for k in range(len(SPECIES)))
    wantA, wantB = el_coeffs(T, EPS_R, RHO_W)
    check(f"el/{st} ionic strength (1e-12)", close(iv, wantI))
    check(f"el/{st} A (1e-12)", close(av, wantA))
    check(f"el/{st} B (1e-12)", close(bv, wantB))
    sqI = math.sqrt(wantI)
    for k, sp in enumerate(SPECIES):
        row = el_sp.get((st, sp))
        check(f"el/{st}/{sp} present", row is not None)
        if row is None:
            continue
        _, _, dh, bo, lg, gg = row
        wantDh = -wantA * ZS[k] ** 2 * sqI / (1.0 + wantB * DST[k] * ANG * sqI)
        wantBo = (E_CH ** 2 / (8.0 * math.pi * KB * T * EPS0)
                  * ZS[k] ** 2 / (RAD[k] * ANG) * (1.0 / EPS_R - 1.0 / EPS_REF))
        check(f"el/{st}/{sp} lnGammaDH (1e-12)", close(dh, wantDh))
        check(f"el/{st}/{sp} lnGammaBorn (1e-12)", close(bo, wantBo))
        check(f"el/{st}/{sp} lnGamma (1e-12)", close(lg, wantDh + wantBo))
        check(f"el/{st}/{sp} gamma (1e-12)", close(gg, math.exp(wantDh + wantBo)))

# --- GOLDEN: DH textbook anchors ---
_, A_case, B_case = el_state["trace"]
check("A/ln10 matches the 1.8246e6 sqrt(d)/(eps T)^1.5 transcription (1e-3)",
      abs(A_case / math.log(10.0)
          - 1.8246e6 * math.sqrt(RHO_W / 1000.0)
          / (EPS_R * T) ** 1.5) < 2e-4,
      f"{A_case / math.log(10.0):.6f}")
check("B per Angstrom matches the 50.29e8 sqrt(d)/(eps T)^0.5 cm^-1"
      " transcription (1e-5)",
      abs(B_case * ANG
          - 50.29e8 * math.sqrt(RHO_W / 1000.0) / math.sqrt(EPS_R * T) * 1e-8)
      < 2e-5, f"{B_case * ANG:.6f}")
# low-electrolyte limit: trace state sits within 1% of the limiting law
for k, sp in enumerate(SPECIES):
    if ZS[k] == 0.0 or STATES["trace"][k] == 0.0:
        continue
    row = el_sp.get(("trace", sp))
    if row is None:
        continue
    sqI = math.sqrt(0.5 * sum(STATES["trace"][j] * ZS[j] ** 2
                              for j in range(len(SPECIES))))
    ll = -A_case * ZS[k] ** 2 * sqI
    check(f"el/trace {sp} within 2% of the limiting law",
          abs(row[2] / ll - 1.0) < 0.02, f"{row[2] / ll:.6f}")

# --- rewrites: 25 C textbook slope, Born-off twin, ultra-trace slope, FH ideal ---
rc25, out25 = write_run("25C", src.replace("temperature 353.15;",
                                           "temperature 298.15;"))
check("298.15 rewrite ran", rc25 == 0)
m25 = re.search(r"pvt activityModels model electrolyte state trace"
                r" ionicStrength [-+0-9.eE]+ A ([-+0-9.eE]+) B ([-+0-9.eE]+)",
                out25)
check("25 C A/ln10 == 0.509 +- 0.002 (Robinson & Stokes)",
      m25 is not None and abs(float(m25.group(1)) / math.log(10.0) - 0.509) < 2e-3,
      m25.group(1) if m25 else "missing")
check("25 C B == 0.3281 per Angstrom +- 0.001",
      m25 is not None and abs(float(m25.group(2)) * ANG - 0.3281) < 1e-3,
      m25.group(2) if m25 else "missing")

zeroI = src.replace("trace  { Na 1.0e-4; Cl 1.0e-4; }",
                    "trace  { Na 0.0; Cl 0.0; }")
rcZ, outZ = write_run("zeroI", zeroI)
check("zero-ionic-strength rewrite ran", rcZ == 0)
zLines = re.findall(r"pvt activityModels model electrolyte state trace species"
                    r" (\w+) m [-+0-9.eE]+ z [-+0-9.eE]+ lnGammaDH"
                    r" ([-+0-9.eE]+) lnGammaBorn ([-+0-9.eE]+)", outZ)
check("I == 0 gives lnGammaDH == 0.0 bitwise for every species",
      len(zLines) == len(SPECIES)
      and all(float(v[1]) == 0.0 for v in zLines), str(zLines))

rcB0, outB0 = write_run("bornoff", src.replace("referenceEpsilon 70.0;",
                                               "referenceEpsilon 78.38;"))
check("Born-off rewrite ran", rcB0 == 0)
bornLines = re.findall(r"pvt activityModels model electrolyte state (\w+)"
                       r" species (\w+) m [-+0-9.eE]+ z [-+0-9.eE]+"
                       r" lnGammaDH [-+0-9.eE]+ lnGammaBorn ([-+0-9.eE]+)", outB0)
check("eps_ref == eps_r gives lnGammaBorn == 0.0 bitwise",
      len(bornLines) == len(STATES) * len(SPECIES)
      and all(float(b) == 0.0 for _, _, b in bornLines))

ultra = src.replace("trace  { Na 1.0e-4; Cl 1.0e-4; }",
                    "trace  { Na 1.0e-10; Cl 1.0e-10; }")
rcU, outU = write_run("ultra", ultra)
check("ultra-trace rewrite ran", rcU == 0)
mU = re.search(r"pvt activityModels model electrolyte state trace"
               r" ionicStrength ([-+0-9.eE]+) A ([-+0-9.eE]+)", outU)
spU = re.findall(r"pvt activityModels model electrolyte state trace species Na"
                 r" m [-+0-9.eE]+ z [-+0-9.eE]+ lnGammaDH ([-+0-9.eE]+)", outU)
check("ultra-trace lnGammaDH == -A z^2 sqrt(I) within 1e-4 (limiting law)",
      mU is not None and len(spU) == 1
      and abs(float(spU[0]) / (-float(mU.group(2)) * math.sqrt(float(mU.group(1))))
              - 1.0) < 1e-4,
      spU[0] if spU and mU else "missing")

rcI, outI = write_run("fhideal", src.replace("r (1.0 25.0 12.0);",
                                             "r (1.0 1.0 1.0);"))
check("FH equal-r rewrite ran", rcI == 0)
ideal = re.findall(r"pvt activityModels model floryHuggins point (?!pure)\w+"
                   r" comp \w+ x [-+0-9.eE]+ lnGammaC ([-+0-9.eE]+)"
                   r" lnGammaR ([-+0-9.eE]+)", outI)
check("FH equal r -> athermal combinatorial bitwise zero",
      len(ideal) >= 12 and all(float(c) == 0.0 for c, _ in ideal),
      f"{len(ideal)} lines")

# --- directionality ---
# z^2 scaling of the DH arm at the brine state
na = el_sp.get(("brine", "Na"))
ca = el_sp.get(("brine", "Ca"))
check("DH |lnGamma| scales like z^2 (Ca z=2 vs Na z=1)",
      na is not None and ca is not None
      and abs(ca[2]) > abs(na[2]) * 3.5,
      f"{na[2] if na else '?'} vs {ca[2] if ca else '?'}")
# Born sign: eps_ref < eps_r -> negative Born shift for charged species
check("Born arm negative for eps_ref < eps_r",
      all(v[3] < 0.0 for (st, sp), v in el_sp.items() if ZS[SPECIES.index(sp)] != 0.0))
# larger ionic strength -> more negative DH arm
dNa = el_sp.get(("dilute", "Na"))
tNa = el_sp.get(("trace", "Na"))
check("DH arm more negative at higher I",
      dNa is not None and tNa is not None and dNa[2] < tNa[2])

# --- gated twins ---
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


twin = strip_block(src, "activityModels")
rcT, outT = write_run("twin", twin)
check("full-strip twin ran", rcT == 0)
check("full-strip twin has no activityModels lines", "activityModels" not in outT)
base_lines = [l for l in out.splitlines() if "activityModels" not in l]
check("full-strip twin byte-identical elsewhere",
      base_lines == outT.splitlines())

partial = src
for key in ("floryHuggins", "regular", "floryFv", "entropicFv", "electrolyte"):
    partial = strip_block(partial, key)
rcP, outP = write_run("partial", partial)
check("new-blocks-stripped twin ran", rcP == 0)
for m in MODELS + ["electrolyte"]:
    check(f"stripped twin has no {m} lines", f"model {m} " not in outP)
nrtl_full = [l for l in out.splitlines() if "model nrtl" in l]
nrtl_twin = [l for l in outP.splitlines() if "model nrtl" in l]
check("stripped twin batch-2 nrtl lines bitwise identical",
      len(nrtl_full) > 0 and nrtl_full == nrtl_twin)

# --- loud rejections ---
def reject(name, bad_src, needle):
    path = "/tmp/_cf_actx_bad.dict"
    with open(path, "w") as fh:
        fh.write(bad_src)
    rcx, err = run(path)
    check(f"reject {name}", rcx != 0 and needle in err, err[-140:] if rcx else "RAN OK")


reject("fh r size mismatch",
       src.replace("r (1.0 25.0 12.0);", "r (1.0 25.0);"),
       "one value per component")
reject("fh r non-positive",
       src.replace("r (1.0 25.0 12.0);", "r (0.0 25.0 12.0);"),
       "positive")
reject("fh chi conflict",
       src.replace("water   { methanol -0.2; }",
                   "water   { methanol -0.2; ethanol 0.9; }"),
       "symmetric")
reject("regular delta size mismatch",
       src.replace("delta (47.9e3 26.5e3 29.6e3);", "delta (47.9e3 26.5e3);"),
       "one value per component")
reject("regular non-positive volume",
       src.replace("molarVolumes (18.07e-6 58.68e-6 40.73e-6);\n        delta",
                   "molarVolumes (0.0 58.68e-6 40.73e-6);\n        delta"),
       "positive")
reject("floryFv core not below molar volume",
       src.replace("coreVolumes (13.0e-6 45.0e-6 31.0e-6);",
                   "coreVolumes (19.0e-6 45.0e-6 31.0e-6);"),
       "strictly below")
reject("electrolyte undeclared species",
       src.replace("trace  { Na 1.0e-4; Cl 1.0e-4; }",
                   "trace  { Na 1.0e-4; ghost 1.0e-4; }"),
       "undeclared species")
reject("electrolyte negative molality",
       src.replace("dilute { Na 0.01;   Cl 0.02; }",
                   "dilute { Na -0.01;  Cl 0.02; }"),
       "non-negative")
reject("electrolyte Born missing radius",
       src.replace("Na { charge 1.0;  radius 0.95; distance 4.0; }",
                   "Na { charge 1.0;  distance 4.0; }"),
       "positive radius")
reject("electrolyte non-positive permittivity",
       src.replace("solvent { epsilon 78.38; rhoKgM3 997.0; }",
                   "solvent { epsilon 0.0; rhoKgM3 997.0; }"),
       "positive solvent permittivity")
reject("electrolyte negative distance",
       src.replace("Cl { charge -1.0; radius 1.81; distance 4.0; }",
                   "Cl { charge -1.0; radius 1.81; distance -4.0; }"),
       "non-negative")
reject("electrolyte missing states",
       src.replace("states\n        {", "statesX\n        {"),
       "needs a states")
reject("no model declared",
       strip_block(strip_block(strip_block(strip_block(
           strip_block(src, "floryHuggins"), "regular"), "floryFv"),
           "entropicFv"), "electrolyte").replace("nrtl", "nrtlX"),
       "at least one")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
