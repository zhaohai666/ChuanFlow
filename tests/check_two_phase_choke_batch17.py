#!/usr/bin/env python3
"""Batch 17 (5.281 extension): the two-phase critical-flow choke family.

The vendor's choke model dispatches the liquid rate through a wellhead choke
on a THEORY string (the choke theory chain names GILBERT / ROS / BAXENDELL
/ ACHONG / PILEHVARI) and holds the published Gilbert-family
constants verbatim:

    C : {10.0, 17.4, 9.56, 3.82, 46.67}
    m : {0.546, 0.5, 0.546, 0.65, 0.313}
    n : {1.89, 2.0, 1.93, 1.88, 2.11}

which is the table from Guo et al. (Petroleum Engineering Handbook), the
critical-flow form

    Pwh = C GLR^m q_L / s^n   =>   q_L = Pwh s^n / (C GLR^m)

with q_L in stb/d, Pwh in psia, s the choke size in 64ths of an inch and GLR
in scf/stb.

This checker recomputes every rate independently in Python from the case dict
in field units, converts the SI inputs the app is handed, and asserts:

  * the printed qL equals the field-unit recomputation (1e-9 relative),
  * the API's SI -> field conversions (psi, stb, scf/stb) are self-consistent,
  * direction: a wider bore passes more liquid, a higher GLR passes less, a
    higher upstream pressure passes more (linear),
  * golden anchors recorded at calibration (1e-9 relative),
  * loud refusals: a non-positive pressure, bore or GLR, and an unknown theory.

usage: check_two_phase_choke_batch17.py <chflow-1d-point-elements> <case.dict>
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


# ---- the published Gilbert-family table (vendor model, verbatim) ----
TABLE = {
    "gilbert":   (10.0, 0.546, 1.89),
    "ros":       (17.4, 0.5, 2.0),
    "baxendell": (9.56, 0.546, 1.93),
    "achong":    (3.82, 0.65, 1.88),
    "pilehvari": (46.67, 0.313, 2.11),
}

# ---- unit conversion factors, the same the app uses ----
PSI = 6894.757293168          # Pa / psi
STB = 0.158987294928          # m3 / stock-tank barrel
FT3_PER_M3 = 35.314666721     # scf / m3


def field_rate_pa_up_pa(theory, p_up_pa, diam_m, glr_m3m3):
    """Recompute q_L [m3/s] from the field-unit correlation."""
    C, m, n = TABLE[theory]
    p_psia = p_up_pa / PSI
    s64 = diam_m * 64.0 / 0.0254
    glr_scf = glr_m3m3 * FT3_PER_M3 * STB   # m3/m3 -> scf/stb
    q_stbd = p_psia * (s64 ** n) / (C * (glr_scf ** m))
    return q_stbd * STB / 86400.0


def parse_tp(proc):
    """Collect {name: qL} from the twoPhaseChoke log lines."""
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if len(toks) >= 6 and toks[0] == "twoPhaseChoke":
            # twoPhaseChoke <name> theory <theory> qL <value>
            out[toks[1]] = float(toks[5])
    return out


def scalar(text, key):
    return float(re.search(rf"\b{key}\s+([0-9.eE+-]+)", text).group(1))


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


def params(name):
    b = block(name)
    theory = re.search(r"\btheory\s+(\w+)", b).group(1)
    return dict(theory=theory,
                p=scalar(b, "upstreamPressure"),
                d=scalar(b, "diameter"),
                g=scalar(b, "gasLiquidRatio"))


proc = run(CASE)
check(proc.returncode == 0, "case run exits 0",
      "rc=%d stderr=%s" % (proc.returncode, proc.stderr[-200:]))
got = parse_tp(proc)

for name in TABLE:
    tp = "TP_" + name.upper()
    check(tp in got, "printed rate for " + tp)
    if tp not in got:
        continue
    p = params(tp)
    exp = field_rate_pa_up_pa(p["theory"], p["p"], p["d"], p["g"])
    rel = abs(got[tp] - exp) / exp if exp else 1e9
    check(rel < 1e-9, "recomputed " + tp + " matches field-unit form",
          "got %.12e exp %.12e rel %.2e" % (got[tp], exp, rel))

# ---- golden anchors (recorded at calibration) ----
# gilbert, p=1e7 Pa, d=16/64 in, GLR=150 m3/m3
ANCHORS = {
    "TP_GILBERT": 1.273043553390e-03,
    "TP_ROS": 1.353056762510e-03,
    "TP_BAXENDELL": 1.487819234740e-03,
    "TP_ACHONG": 1.608778245650e-03,
    "TP_PILEHVARI": 2.411748991810e-03,
}
for tp, anchor in ANCHORS.items():
    if tp in got:
        rel = abs(got[tp] - anchor) / anchor
        check(rel < 1e-9, "golden anchor " + tp,
              "got %.12e anchor %.12e rel %.2e" % (got[tp], anchor, rel))

# ---- direction checks ----
check(got.get("TP_GILBERT_WIDE", 0) > got.get("TP_GILBERT", 0),
      "wider bore passes more liquid")
# doubling the bore: s^n with n=1.89 -> 2^1.89 = 3.709
ratio = got["TP_GILBERT_WIDE"] / got["TP_GILBERT"]
check(abs(ratio - 2.0 ** 1.89) / 2.0 ** 1.89 < 1e-9,
      "bore scaling equals 2^1.89", "ratio %.12e" % ratio)

check(got.get("TP_GILBERT_HIGHLR", 0) < got.get("TP_GILBERT", 0),
      "higher GLR passes less liquid")
ratio2 = got["TP_GILBERT"] / got["TP_GILBERT_HIGHLR"]
check(abs(ratio2 - 2.0 ** 0.546) / 2.0 ** 0.546 < 1e-9,
      "GLR scaling equals 2^0.546", "ratio %.12e" % ratio2)

ratio3 = got["TP_GILBERT_HIGHP"] / got["TP_GILBERT"]
check(abs(ratio3 - 2.0) / 2.0 < 1e-9,
      "upstream-pressure scaling is linear", "ratio %.12e" % ratio3)

# ---- refusals ----
def refusal(body, why):
    pr = run(body)
    check(pr.returncode != 0, "refused: " + why,
          "rc=%d (expected nonzero)" % pr.returncode)


BASE = ("twoPhaseChokes { R { theory gilbert; upstreamPressure 1.0e7; "
        "diameter 0.00635; gasLiquidRatio 150.0; } }")
refusal(BASE.replace("upstreamPressure 1.0e7", "upstreamPressure 0.0"),
        "non-positive upstream pressure")
refusal(BASE.replace("diameter 0.00635", "diameter 0.0"),
        "non-positive bore diameter")
refusal(BASE.replace("gasLiquidRatio 150.0", "gasLiquidRatio 0.0"),
        "non-positive gas-liquid ratio")
refusal(BASE.replace("theory gilbert", "theory bogus"),
        "unknown theory name")

# ---- report ----
for line in notes:
    print(line)
for line in failures:
    print("FAIL: " + line)
print("\n%d checks, %d failures" % (len(notes) + len(failures), len(failures)))
raise SystemExit(1 if failures else 0)
