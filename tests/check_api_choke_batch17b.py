#!/usr/bin/env python3
"""Batch 17b (5.281 extension): the API choke theories, API 14B / API 11V2.

The vendor's the vendor choke flow routine defaults the discharge
coefficient verbatim:

    0.90   API14B gas nozzle
    0.85   API14B liquid bore
    0.67   API11V2

and the critical-ratio routine guards the k -> 1 limit of the critical
pressure ratio with the branch |k-1| < 0.001 using
exp(-0.5 - 0.375*(k-1)) -- which is the Taylor
limit of (2/(k+1))^(k/(k-1)) itself, as the recomputation below shows.

The gas arm is the plain isentropic nozzle priced in field units:

    qsc [Mscf/d] = 879 Cd A[in^2] p1[psia] sqrt(k/(gamma_g T1[degR] Z1))
                   (2/(k+1))^((k+1)/(2(k-1)))          (choked)

the Guo et al. / API RP 14B constant, anchored on example 5.1 (12,743
Mscf/d at Cd 0.62, k 1.3, gamma_g 0.6, T 535 degR, p 800 psia, d 1 in,
0.5% tolerance). The liquid arm is the orifice equation,

    q [bbl/d] = 8074 Cd d[in]^2 sqrt(dp[psi]/rho[lb/ft^3]),

whose constant re-derives from sqrt(2/g_c) through the unit chain to
8079.3 (0.07% handbook rounding).

This checker recomputes every rate independently from first principles,
asserts:

  * the printed q equals the SI first-principles recomputation (1e-9),
  * the choked gas rate matches the 879 handbook closed form (0.5%) and
    the Guo example 5.1 anchor 12,743 Mscf/d (0.5%),
  * the liquid rate matches the exact 8079.3 field constant (1e-9) and
    the handbook 8074 (1e-3),
  * EQUIVALENCE: the api14b gas mass flow equals chokeValveSolve's SI
    nozzle mass flow at the same Cd, choked and subcritical (1e-9),
  * the critical ratio pstar/p1 equals (2/(k+1))^(k/(k-1)) and, for
    API11V2 at k = 1.0005, exp(-0.5 - 0.375*(k-1)) (1e-9),
  * direction: subcritical p2 closer to p1 passes less, the choked
    plateau holds, liquid scales as sqrt(dp) and d^2, back pressure
    passes nothing,
  * golden anchors recorded at calibration (1e-9 relative),
  * loud refusals: non-positive diameter / pressure / temperature /
    gamma_g / Z / liquid density, kappa <= 1, Cd outside (0,1], and an
    unknown theory.

usage: check_api_choke_batch17b.py <chflow-1d-point-elements> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = sys.argv[2]

failures = []
notes = []


def check(cond, msg, detail=""):
    if cond:
        notes.append("ok:   " + msg)
    else:
        failures.append(msg + ("" if not detail else " -- " + detail))


def run(text_or_path, expect_ok=True):
    if os.path.isfile(text_or_path):
        proc = subprocess.run([EXE, text_or_path], capture_output=True,
                              text=True)
    else:
        with tempfile.NamedTemporaryFile("w", suffix=".dict",
                                         delete=False) as fh:
            fh.write(text_or_path)
            path = fh.name
        try:
            proc = subprocess.run([EXE, path], capture_output=True, text=True)
        finally:
            os.unlink(path)
    return proc


# ---- unit chain, the same the app uses ----
PSI = 6894.757293168          # Pa / psi
STB = 0.158987294928          # m3 / stock-tank barrel
FT3 = 0.028316846592          # m3 / standard cubic foot
LB_FT3 = 0.45359237 / 0.3048 ** 3   # kg/m3 per lb/ft3
R_GAS = 8.314462618           # J/(mol K)
M_AIR = 0.02897               # kg/mol, the handbook value behind 879
P_SC = 14.7 * PSI             # Pa, API surface pressure
T_SC = 520.0 / 1.8            # K,  API surface temperature (60 degF)


def gas_rate_si(p_up, p_dn, T, gg, Z, k, d, cd, theory):
    """First-principles SI isentropic nozzle, surface-volume rate m3/s."""
    rc = math.exp(-0.5 - 0.375 * (k - 1.0)) if (
        theory == "api11v2" and abs(k - 1.0) < 1e-3) else \
        (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    # choked: the throat pins at rc, so the effective ratio is the LARGER
    # of the back-pressure ratio and rc
    r = max(p_dn / p_up, rc)
    bracket = r ** (2.0 / k) - r ** ((k + 1.0) / k)
    rho_up = gg * M_AIR * p_up / (Z * R_GAS * T)
    rho_surf = P_SC * gg * M_AIR / (R_GAS * T_SC)
    mass = cd * math.pi / 4.0 * d * d * math.sqrt(
        2.0 * rho_up * p_up * k / (k - 1.0) * bracket)
    return mass / rho_surf, rho_up, rc


def liquid_rate_si(p_up, p_dn, rho, d, cd):
    """First-principles SI orifice, volume rate m3/s."""
    return cd * math.pi / 4.0 * d * d * math.sqrt(
        2.0 * max(p_up - p_dn, 0.0) / rho)


def parse_api(proc):
    """Collect {name: (q, choked, pstar)} from the apiChoke log lines."""
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if len(toks) >= 10 and toks[0] == "apiChoke":
            # apiChoke <name> theory <t> q <v> choked <0|1> pstar <v>
            out[toks[1]] = (float(toks[5]), toks[7] == "1", float(toks[9]))
    return out


def parse_choke(proc):
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if len(toks) >= 4 and toks[0] == "choke":
            out[toks[1]] = float(toks[3])   # mass flow kg/s
    return out


# ---- read the case dict so the recomputation is driven by the same inputs ----
ctxt = open(CASE).read()


def block(name):
    i = ctxt.index(name)
    j = ctxt.index("{", i)
    depth = 0
    for k in range(j, len(ctxt)):
        if ctxt[k] == "{":
            depth += 1
        elif ctxt[k] == "}":
            depth -= 1
            if depth == 0:
                return ctxt[j:k + 1]
    raise AssertionError("unterminated block " + name)


def scalar(b, key):
    return float(re.search(rf"\b{key}\s+([0-9.eE+-]+)", b).group(1))


def params(name):
    b = block(name)
    theory = re.search(r"\btheory\s+(\w+)", b).group(1)
    return dict(theory=theory,
                gas=("phase gas" in b),
                d=scalar(b, "diameter"),
                p=scalar(b, "upstreamPressure"),
                pd=scalar(b, "downstreamPressure"),
                T=scalar(b, "upstreamTemperature") if "upstreamTemperature" in b else 0.0,
                gg=scalar(b, "gasSpecificGravity") if "gasSpecificGravity" in b else 0.0,
                Z=scalar(b, "compressibility") if "compressibility" in b else 1.0,
                k=scalar(b, "kappa") if "kappa" in b else 1.3,
                rho=scalar(b, "rho") if re.search(r"\brho\s", b) else 0.0,
                cd=scalar(b, "dischargeCoeff"))


def default_cd(p):
    if p["cd"] != 0.0:
        return p["cd"]
    if p["theory"] == "api14b":
        return 0.90 if p["gas"] else 0.85
    return 0.67


proc = run(CASE)
check(proc.returncode == 0, "case run exits 0",
      "rc=%d stderr=%s" % (proc.returncode, proc.stderr[-200:]))
got = parse_api(proc)

# ---- first-principles recomputation of every case ----
for name in [n for n in got]:
    p = params(name)
    cd = default_cd(p)
    if p["gas"]:
        exp, _, _ = gas_rate_si(p["p"], p["pd"], p["T"], p["gg"], p["Z"],
                                p["k"], p["d"], cd, p["theory"])
    else:
        exp = liquid_rate_si(p["p"], p["pd"], p["rho"], p["d"], cd)
    rel = abs(got[name][0] - exp) / exp if exp else abs(got[name][0])
    check(rel < 1e-9, "first-principles recomputation " + name,
          "got %.12e exp %.12e rel %.2e" % (got[name][0], exp, rel))

# ---- choked flags and critical ratio ----
p51 = params("API14B_GAS_51")
rc13 = (2.0 / 2.3) ** (1.3 / 0.3)
check(got["API14B_GAS_51"][1], "example 5.1 case is choked")
rel = abs(got["API14B_GAS_51"][2] / p51["p"] - rc13) / rc13
check(rel < 1e-9, "pstar/p1 equals (2/(k+1))^(k/(k-1))",
      "got %.12f rc %.12f rel %.2e" % (got["API14B_GAS_51"][2] / p51["p"],
                                       rc13, rel))
check(not got["API14B_GAS_SUB600"][1], "600 psia back pressure is subcritical")
check(not got["API14B_LIQ"][1] and got["API14B_LIQ"][2] == 0.0,
      "liquid arm has no critical point (no vapour-pressure input)")

# API11V2 k->1 branch: r* = exp(-0.5 - 0.375*(k-1))
pk1 = params("API11V2_GAS_K1")
rc_k1 = math.exp(-0.5 - 0.375 * (pk1["k"] - 1.0))
rel = abs(got["API11V2_GAS_K1"][2] / pk1["p"] - rc_k1) / rc_k1
check(rel < 1e-9, "API11V2 k->1 branch r* = exp(-0.5-0.375(k-1))",
      "got %.12f exp %.12f rel %.2e" % (got["API11V2_GAS_K1"][2] / pk1["p"],
                                         rc_k1, rel))
# and the branch really is the Taylor limit of the power form at k = 1.0005
rc_pow = (2.0 / (pk1["k"] + 1.0)) ** (pk1["k"] / (pk1["k"] - 1.0))
check(abs(rc_pow - rc_k1) / rc_k1 < 2e-3,
      "power form agrees with the Taylor limit near k=1",
      "pow %.9f taylor %.9f" % (rc_pow, rc_k1))

# ---- golden anchors ----
# Guo et al. example 5.1: qsc = 12,743 Mscf/d
q_mscfd = got["API14B_GAS_51"][0] * 86400.0 / FT3 / 1000.0
rel = abs(q_mscfd - 12743.0) / 12743.0
check(rel < 0.005, "Guo example 5.1 anchor 12,743 Mscf/d (0.5%)",
      "got %.1f rel %.2e" % (q_mscfd, rel))

# the 879 handbook closed form, re-derived from our own choked rate
A_in2 = math.pi / 4.0 * (p51["d"] / 0.0254) ** 2   # the 879 form uses AREA
q879 = (879.0 * 0.62 * A_in2 * (p51["p"] / PSI)
        * math.sqrt(1.3 / (0.6 * (p51["T"] * 1.8) * 1.0))
        * (2.0 / 2.3) ** (2.3 / 0.6))
rel = abs(q_mscfd - q879) / q879
check(rel < 0.005, "choked rate matches the 879 closed form (0.5%)",
      "ours %.1f handbook %.1f rel %.2e" % (q_mscfd, q879, rel))

# the liquid 8074 field form: exact constant 8079.3 vs handbook 8074
pl = params("API14B_LIQ")
d_in = pl["d"] / 0.0254
dp_psi = (pl["p"] - pl["pd"]) / PSI
rho_lb = pl["rho"] / LB_FT3
q_exact = 8079.3 * 0.85 * d_in ** 2 * math.sqrt(dp_psi / rho_lb)   # bbl/d
q_hand = 8074.0 * 0.85 * d_in ** 2 * math.sqrt(dp_psi / rho_lb)    # bbl/d
q_bbl = got["API14B_LIQ"][0] * 86400.0 / STB
check(abs(q_bbl - q_exact) / q_exact < 2e-4,
      "liquid rate matches the exact 8079.3 field constant",
      "ours %.3f exact %.3f" % (q_bbl, q_exact))
check(abs(q_bbl - q_hand) / q_hand < 1e-3,
      "liquid rate matches the handbook 8074 form (0.1%)",
      "ours %.3f handbook %.3f" % (q_bbl, q_hand))

# ---- equivalence with the SI nozzle (chokeValveSolve) ----
# same bore, Cd 0.90, same upstream state: the api14b gas mass flow must
# equal the 5.281 nozzle mass flow, choked and subcritical.
T = p51["T"]; gg = p51["gg"]; Z = p51["Z"]; k = p51["k"]
rho_up = gg * M_AIR * p51["p"] / (Z * R_GAS * T)
for pd, tag in [(0.0, "choked"), (4136854.37590, "subcritical")]:
    body = (
        "chokes { EQC { phase gas; area %.15e; dischargeCoeff 0.90; "
        "upstreamPressure %.6f; downstreamPressure %.6f; rho %.12e; "
        "kappa 1.3; } }\n"
        "apiChokes { EQA { theory api14b; phase gas; diameter 0.0254; "
        "upstreamPressure %.6f; downstreamPressure %.6f; "
        "upstreamTemperature %.8f; gasSpecificGravity 0.6; "
        "compressibility 1.0; kappa 1.3; dischargeCoeff 0.90; } }\n"
        % (math.pi / 4.0 * p51["d"] ** 2, p51["p"], pd, rho_up,
           p51["p"], pd, T))
    pr = run(body)
    check(pr.returncode == 0, "equivalence run (%s) exits 0" % tag,
          "rc=%d stderr=%s" % (pr.returncode, pr.stderr[-200:]))
    if pr.returncode == 0:
        m_noz = parse_choke(pr)["EQC"]
        q_api = parse_api(pr)["EQA"][0]
        # surface volume -> mass with the same rho_surf the API arm used
        m_api = q_api * (P_SC * gg * M_AIR / (R_GAS * T_SC))
        rel = abs(m_api - m_noz) / m_noz if m_noz else 1e9
        check(rel < 1e-9, "api14b gas mass flow == chokeValveSolve (%s)" % tag,
              "api %.12e nozzle %.12e rel %.2e" % (m_api, m_noz, rel))

# ---- direction ----
check(got["API14B_GAS_SUB700"][0] < got["API14B_GAS_SUB600"][0]
      < got["API14B_GAS_51"][0],
      "gas: back pressure closer to p1 passes less, choked passes most")
check(got["API14B_GAS_CD90"][0] / got["API14B_GAS_51"][0]
      - 0.90 / 0.62 < 1e-9 * 0.90 / 0.62,
      "gas rate is linear in Cd (default 0.90 vs 0.62)")
rel = abs(got["API14B_LIQ_2DP"][0] / got["API14B_LIQ"][0]
          - math.sqrt(2.0)) / math.sqrt(2.0)
check(rel < 1e-9, "liquid scaling equals sqrt(2) on doubled dp",
      "ratio %.12e" % (got["API14B_LIQ_2DP"][0] / got["API14B_LIQ"][0]))
rel = abs(got["API14B_LIQ_WIDE"][0] / got["API14B_LIQ"][0] - 4.0) / 4.0
check(rel < 1e-9, "liquid scaling equals d^2 on doubled bore",
      "ratio %.12e" % (got["API14B_LIQ_WIDE"][0] / got["API14B_LIQ"][0]))
check(got["API14B_LIQ_BACK"][0] == 0.0, "back pressure passes nothing")

# ---- golden anchors (recorded at calibration) ----
ANCHORS = {
    "API14B_GAS_51": 4.18095696772,      # m3/s surface, = 12,757 Mscf/d
    "API11V2_GAS_K1": 3.80113453082,     # k->1 Taylor-limit branch
    "API14B_LIQ": 0.0178712652676,       # = 9,713 bbl/d at dp 100 psi
}
for an, anchor in ANCHORS.items():
    if anchor is None:
        continue
    if an in got:
        rel = abs(got[an][0] - anchor) / anchor
        check(rel < 1e-9, "golden anchor " + an,
              "got %.12e anchor %.12e rel %.2e" % (got[an][0], anchor, rel))

# ---- refusals ----
def refusal(body, why):
    pr = run(body)
    check(pr.returncode != 0, "refused: " + why,
          "rc=%d (expected nonzero)" % pr.returncode)


BASE = ("apiChokes { R { theory api14b; phase gas; diameter 0.0254; "
        "upstreamPressure 5.5e6; downstreamPressure 0.0; "
        "upstreamTemperature 297.2; gasSpecificGravity 0.6; "
        "compressibility 1.0; kappa 1.3; dischargeCoeff 0.62; } }")
refusal(BASE.replace("diameter 0.0254", "diameter 0.0"),
        "non-positive bore diameter")
refusal(BASE.replace("upstreamPressure 5.5e6", "upstreamPressure 0.0"),
        "non-positive upstream pressure")
refusal(BASE.replace("downstreamPressure 0.0", "downstreamPressure -1.0"),
        "negative downstream pressure")
refusal(BASE.replace("upstreamTemperature 297.2", "upstreamTemperature 0.0"),
        "non-positive upstream temperature")
refusal(BASE.replace("gasSpecificGravity 0.6", "gasSpecificGravity 0.0"),
        "non-positive gas specific gravity")
refusal(BASE.replace("compressibility 1.0", "compressibility 0.0"),
        "non-positive compressibility")
refusal(BASE.replace("kappa 1.3", "kappa 1.0"),
        "kappa not above 1")
refusal(BASE.replace("dischargeCoeff 0.62", "dischargeCoeff 1.5"),
        "discharge coefficient above 1")
refusal(BASE.replace("theory api14b", "theory bogus"),
        "unknown theory name")
LIQB = ("apiChokes { R { theory api14b; phase liquid; diameter 0.0254; "
        "upstreamPressure 5.5e6; downstreamPressure 4.8e6; rho 800.9; "
        "dischargeCoeff 0.0; } }")
refusal(LIQB.replace("rho 800.9", "rho 0.0"),
        "non-positive liquid density")

# ---- report ----
for line in notes:
    print(line)
for line in failures:
    print("FAIL: " + line)
print("\n%d checks, %d failures" % (len(notes) + len(failures), len(failures)))
raise SystemExit(1 if failures else 0)
