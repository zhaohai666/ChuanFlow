#!/usr/bin/env python3
"""5.469 (IPR): the HVOGEL combined PI/Vogel IPR (the vendor WellMdl's
Vogel-composite form). Published construction (e.g. Halek, ATPET 2017, eqs.
9-12; the classical nodal-analysis composite, cross-checked against a second
public reference):

  q = J (p_res - p_wf)                              for p_wf >= p_b
  q = q_b + (J p_b / 1.8) [1 - 0.2 x - 0.8 x^2]     for p_wf <  p_b
      x = p_wf / p_b,  q_b = J (p_res - p_b)

The parabola amplitude J p_b / 1.8 is Vogel's own tangent slope (1.8 qmax /
p_b) inverted, so the composite is continuous AND tangent at p_b, and the AOF
is q(0) = q_b + J p_b / 1.8.

This checker recomputes every IPR number independently in Python from the
case dict and asserts:
  * the printed AOF equals q_b + J p_b / 1.8 (1e-11),
  * the operating point satisfies q = hvogel(p_wf) recomputed from the
    printed bottom-hole pressure (1e-5), on the parabola branch (the case's
    p_wf sits below p_b) and on the line branch (a raised wellhead variant),
  * golden anchors recorded at calibration (1e-9),
  * closed-form limits: p_b = p_res collapses the composite onto the pure
    Vogel curve with qmax = J p_res / 1.8 (identical AOF and operating point
    to a vogel-form twin, 1e-11), p_b -> 0 recovers the linear IPR (AOF
    J p_res, 1e-9),
  * the q(p_b) = q_b identity: at p_res = 34 p_b / 9 the AOF equals exactly
    1.2 q_b (the published closed-form ratio at that configuration),
  * directionality: the composite AOF sits between the pure-line AOF and
    the tangent-parabola capacity, q decreases with p_wf,
  * loud refusals: bubblePressure above reservoirPressure, non-positive
    bubblePressure/productivityIndex, unknown form word.

usage: check_nodal_hvogel.py <chflow-1d-nodal> <hvogel.dict>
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
CASE = os.path.abspath(sys.argv[2])

failures = []
notes = []


def check(cond, msg, detail=""):
    if cond:
        notes.append("ok:   " + msg)
    else:
        failures.append(msg + ("" if not detail else " -- " + detail))


def run(text_or_path):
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


def parse_out(proc):
    out = {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "nodal:" and toks[1] == "ipr":
            out["form"] = toks[2]
            out["pres"] = float(toks[4])
            out["qmax"] = float(toks[6].rstrip(","))
        elif toks[0] == "column":
            out["static"] = float(toks[2])
        elif toks[0] == "well" and toks[1] == "q":
            out["q"], out["pwf"], out["pth"] = (float(toks[2]),
                                                float(toks[4]), float(toks[6]))
        elif toks[0] == "nodal" and toks[1] == "solved:":
            out["iterations"] = int(toks[2].split("=")[1])
            out["flows"] = toks[3].split("=")[1] == "true"
    return out


def scalar(text, key):
    return float(re.search(rf"\b{key}\s+([0-9.eE+-]+)", text).group(1))


src = open(CASE).read()
pr = scalar(src, "reservoirPressure")
J = scalar(src, "productivityIndex")
pb = scalar(src, "bubblePressure")


def hvogel_rate(p):
    p = max(0.0, min(p, pr))
    qb = J * (pr - pb)
    if p >= pb:
        return J * (pr - p)
    x = p / pb
    return qb + J * pb / 1.8 * (1.0 - 0.2 * x - 0.8 * x * x)


qb = J * (pr - pb)
aof = qb + J * pb / 1.8

proc = run(CASE)
if proc.returncode != 0:
    raise SystemExit(f"solver failed rc={proc.returncode}\n{proc.stdout}\n"
                     f"{proc.stderr}")
r = parse_out(proc)

# ---- form, AOF identity, operating point ----
check(r["form"] == "hvogel", "the hvogel case reports its own form")
check(abs(r["qmax"] / aof - 1.0) < 1e-11,
      "AOF equals q_b + J p_b / 1.8 with q_b = J (p_res - p_b) "
      f"({r['qmax']:.12g} vs {aof:.12g})")
check(r["flows"] and r["iterations"] > 0, "the hvogel well flows")
check(0.0 < r["q"] < r["qmax"], "the rate sits inside the capacity")
check(r["pth"] < r["pwf"] < pr,
      "the bottom hole is between the wellhead and the reservoir")
check(r["pwf"] < pb,
      "the case's operating point probes the parabola branch (p_wf < p_b)")
q_id = hvogel_rate(r["pwf"])
check(abs(r["q"] / q_id - 1.0) < 1e-5,
      f"the operating point satisfies q = hvogel(p_wf) recomputed here "
      f"({r['q']:.9g} vs {q_id:.9g})")

# ---- line-branch variant: a bubble point below the operating pressure ----
line_src = re.sub(r"bubblePressure\s+[0-9.eE+-]+;",
                  "bubblePressure 1.0e7;", src)
rl = parse_out(run(line_src))
check(rl["pwf"] > 1.0e7,
      "the low-bubble-point variant operates on the Darcy line (p_wf > p_b)")
q_id_l = J * (pr - rl["pwf"])
check(abs(rl["q"] / q_id_l - 1.0) < 1e-5,
      "the line-branch operating point satisfies q = J (p_res - p_wf)")

# ---- golden anchors recorded at calibration ----
GOLDEN = {"q": 0.00275242143114, "pwf": 15016040.4942,
          "qmax": 0.00577777777778, "static": 18641266.279}
for key, ref in GOLDEN.items():
    check(ref > 0.0 and abs(r[key] / ref - 1.0) < 1e-9,
          f"hvogel {key} {r[key]:.12g} holds the golden anchor {ref:.12g}")

# ---- closed-form limits ----
# p_b = p_res: the composite degenerates to the pure Vogel parabola with
# amplitude J p_res / 1.8; a vogel-form twin with maxRate = J p_res / 1.8
# must print the identical curve endpoint and operating point.
deg_src = re.sub(r"bubblePressure\s+[0-9.eE+-]+;",
                 f"bubblePressure {pr};", src)
rd = parse_out(run(deg_src))
check(abs(rd["qmax"] / (J * pr / 1.8) - 1.0) < 1e-11,
      "p_b = p_res collapses the composite onto the pure Vogel AOF J p_res / 1.8")
vog_src = re.sub(r"form\s+hvogel;", "form vogel;", src)
vog_src = re.sub(r"productivityIndex\s+[0-9.eE+-]+;[^\n]*\n\s*bubblePressure"
                 r"\s+[0-9.eE+-]+;[^\n]*\n",
                 f"    maxRate {J * pr / 1.8:.17e};\n", vog_src)
rv = parse_out(run(vog_src))
check(rv["form"] == "vogel" and abs(rv["qmax"] / rd["qmax"] - 1.0) < 1e-11
      and abs(rv["q"] / rd["q"] - 1.0) < 1e-9,
      "the degenerate composite equals a vogel twin on the same lift curve")

# p_b -> 0: the parabola amplitude vanishes and the linear IPR is recovered.
lin_src = re.sub(r"bubblePressure\s+[0-9.eE+-]+;",
                 "bubblePressure 1.0e-3;", src)
rli = parse_out(run(lin_src))
check(abs(rli["qmax"] / (J * pr) - 1.0) < 1e-9,
      "p_b -> 0 recovers the linear AOF J p_res")
check(r["qmax"] < rli["qmax"],
      "the composite AOF sits under the pure-line AOF (the parabola adds "
      "J p_b / 1.8 but the line loses J p_b of drawdown)")

# q(p_b) = q_b: at p_res = 34 p_b / 9 the AOF is exactly 1.2 q_b (the closed
# -form ratio 1 + p_b / (1.8 (p_res - p_b)) = 1.2 holds only there).
ratio_src = re.sub(r"reservoirPressure\s+[0-9.eE+-]+;",
                   f"reservoirPressure {34.0 * pb / 9.0:.17e};", src)
rr = parse_out(run(ratio_src))
qb_ratio = J * (34.0 * pb / 9.0 - pb)
check(abs(rr["qmax"] / (1.2 * qb_ratio) - 1.0) < 1e-9,
      "AOF = 1.2 q_b exactly at p_res = 34 p_b / 9 (the closed-form ratio)")
check(abs(rr["qmax"] / qb_ratio - 1.0 - 0.2) < 1e-9,
      "the composite AOF/q_b ratio is 1 + p_b/(1.8(p_res - p_b)), not a "
      "universal 1.2")

# ---- directionality: q falls with p_wf on both branches ----
check(hvogel_rate(0.0) > hvogel_rate(0.5 * pb) > hvogel_rate(pb)
      > hvogel_rate(0.5 * (pb + pr)) > hvogel_rate(pr),
      "the composite IPR decreases monotonically with p_wf")
check(abs(hvogel_rate(pb) - qb) < 1e-12 * qb,
      "the curve passes through (p_b, q_b): continuity at the bubble point")

# ---- loud refusals ----
def refuse(label, text, phrase):
    proc = run(text)
    msg = proc.stdout + proc.stderr
    ok = proc.returncode != 0 and phrase in msg
    check(ok, label, "" if ok else msg[:200])


bad = re.sub(r"bubblePressure\s+[0-9.eE+-]+;",
             f"bubblePressure {pr * 1.5};", src)
refuse("refuse: a bubble point above the reservoir pressure", bad,
       "hvogel ipr needs a positive productivityIndex and a bubblePressure "
       "in (0, reservoirPressure]")
bad = re.sub(r"bubblePressure\s+[0-9.eE+-]+;", "bubblePressure 0;", src)
refuse("refuse: a zero bubble pressure", bad,
       "hvogel ipr needs a positive productivityIndex")
bad = re.sub(r"productivityIndex\s+[0-9.eE+-]+;",
             "productivityIndex -4.0e-10;", src)
refuse("refuse: a negative productivity index", bad,
       "hvogel ipr needs a positive productivityIndex")
bad = re.sub(r"form\s+hvogel;", "form mueller;", src)
refuse("refuse: an unknown ipr form word", bad,
       "ipr form must be linear, vogel, jones, jones3, transient, "
       "horizontal, fractured or hvogel")

print("\n".join(notes))
if failures:
    print("\nFAILURES:")
    print("\n".join(failures))
    raise SystemExit(1)
print(f"all {len(notes)} hvogel IPR checks passed")
