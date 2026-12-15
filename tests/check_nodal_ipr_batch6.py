#!/usr/bin/env python3
"""Batch 6 (5.271): the Jones three-term and transient IPR forms.

The two shipped cases cross each new inflow curve with the same Beggs-Brill
lift curve as the nodalVogel case. This checker recomputes every IPR number
independently in Python from the case dict -

  jones3   q = C dP (1 + A sqrt(dP) + B dP)          (Jones 1976, the
           per-phase LIQA/LIQB model of the vendor's DWellJones)
  transient q = J(t) dP,  J(t) = 4 pi k h / (mu B [ln t_D + 0.80907 + 2s]),
            t_D = k t / (phi mu c_t r_w^2),  s += (k/k_d - 1) ln(r_d/r_w)
           (van Everdingen-Hurst / Ramey line-source asymptote, the model the
           vendor's DWellTransient property map stands for)

and asserts:
  * the printed AOF equals the closed form recomputed here (1e-11, the
    print carries 12 significant digits),
  * the operating point satisfies the IPR identity recomputed from the
    printed bottom-hole pressure (1e-5, the solve's own residual),
  * the operating point is a real crossing inside the capacity, under the
    static column, between the wellhead and the reservoir,
  * golden anchors recorded at calibration (1e-9),
  * the nodalVogel legacy case still lands on its old golden numbers
    (the batch changed no existing curve),
  * jones3 degenerates to the linear PI at A = B = 0 (closed form 1e-11),
  * the transient AOF moves with the log of the producing time (time is
    really an input, not a steady-state disguise),
  * loud refusals: unknown form word, negative jonesA, a damage pair given
    only halfway, a transient bracket driven non-positive by skin.

usage: check_nodal_ipr_batch6.py <chflow-1d-nodal> <jones3.dict> <transient.dict> <vogel.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASES = {"jones3": sys.argv[2], "transient": sys.argv[3], "vogel": sys.argv[4]}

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


# ---- closed-form IPR recomputations, straight from the case dict ----
def jones3_qmax(pres, C, A, B):
    return C * pres * (1.0 + A * math.sqrt(pres) + B * pres)


def jones3_rate(pres, C, A, B, pwf):
    dp = pres - pwf
    return C * dp * (1.0 + A * math.sqrt(dp) + B * dp)


def transient_pi(p):
    tD = (p["k"] * p["t"]
          / (p["phi"] * p["mu"] * p["ct"] * p["rw"] * p["rw"]))
    s = p["skin"]
    if p.get("kd", 0.0) > 0.0 and p.get("dd", 0.0) > 0.0:
        s += (p["k"] / p["kd"] - 1.0) * math.log(0.5 * p["dd"] / p["rw"])
    return (4.0 * math.pi * p["k"] * p["h"]
            / (p["mu"] * p["B"] * (math.log(tD) + 0.80907 + 2.0 * s)))


j3txt = open(CASES["jones3"]).read()
trtxt = open(CASES["transient"]).read()
j3 = dict(pres=scalar(j3txt, "reservoirPressure"),
          C=scalar(j3txt, "deliverability"),
          A=scalar(j3txt, "jonesA"),
          B=scalar(j3txt, "jonesB"))
tr = dict(pres=scalar(trtxt, "reservoirPressure"),
          k=scalar(trtxt, "permeability"), phi=scalar(trtxt, "porosity"),
          h=scalar(trtxt, "thickness"), mu=scalar(trtxt, "viscosity"),
          ct=scalar(trtxt, "compressibility"),
          rw=scalar(trtxt, "wellboreRadius"), t=scalar(trtxt, "time"),
          skin=scalar(trtxt, "skin"),
          B=scalar(trtxt, "formationVolumeFactor"),
          dd=scalar(trtxt, "damageDiameter"),
          kd=scalar(trtxt, "damagePermeability"))

# ---- golden anchors recorded at calibration ----
GOLDEN = {
    "jones3": {"q": 0.0027957521281, "pwf": 15035239.8714,
               "qmax": 0.00889762551317, "static": 18641266.279},
    "transient": {"q": 0.00591438249688, "pwf": 18279853.2043,
                  "qmax": 0.034976170634, "static": 18641266.279},
    "vogel": {"q": 0.00290813254206, "pwf": 15119687.6356,
              "static": 18641266.279},
}

results = {}
for name in ("jones3", "transient", "vogel"):
    proc = run(CASES[name])
    if proc.returncode != 0:
        raise SystemExit(f"solver failed on {name} rc={proc.returncode}\n"
                         f"{proc.stdout}\n{proc.stderr}")
    results[name] = parse_out(proc)
    r = results[name]
    notes.append(f"{name}: q {r['q']:.9g} pwf {r['pwf']:.9g} qmax "
                 f"{r.get('qmax', float('nan')):.9g} static {r['static']:.9g} "
                 f"iterations {r['iterations']} flows {r['flows']}")

# ---- jones3: closed form, identity, crossing ----
r = results["jones3"]
check(r["form"] == "jones3", "the jones3 case reports its own form")
check(abs(r["qmax"] / jones3_qmax(j3["pres"], j3["C"], j3["A"], j3["B"])
          - 1.0) < 1e-11,
      "jones3 AOF equals the closed form C p_res (1 + A sqrt + B p_res)")
check(r["flows"] and r["iterations"] > 0, "the jones3 well flows after a "
      "real secant solve")
check(0.0 < r["q"] < r["qmax"], "the jones3 rate sits inside the capacity")
check(r["pth"] < r["pwf"] < r["pres"],
      "the jones3 bottom hole is between the wellhead and the reservoir")
check(r["pwf"] < r["static"],
      "the jones3 flowing bottom hole sits under the static column")
q_id = jones3_rate(j3["pres"], j3["C"], j3["A"], j3["B"], r["pwf"])
check(abs(r["q"] / q_id - 1.0) < 1e-5,
      f"the jones3 operating point satisfies the three-term identity "
      f"recomputed here ({r['q']:.9g} vs {q_id:.9g})")

# ---- transient: closed form, identity, crossing ----
r = results["transient"]
check(r["form"] == "transient", "the transient case reports its own form")
Jref = transient_pi(tr)
check(abs(r["qmax"] / (Jref * tr["pres"]) - 1.0) < 1e-11,
      "transient AOF equals J(t) p_res with the published line-source PI "
      "(the print carries 12 significant digits)")
check(r["flows"] and r["iterations"] > 0, "the transient well flows")
check(0.0 < r["q"] < r["qmax"], "the transient rate sits inside the capacity")
check(r["pth"] < r["pwf"] < r["pres"],
      "the transient bottom hole is between the wellhead and the reservoir")
q_id = Jref * (tr["pres"] - r["pwf"])
check(abs(r["q"] / q_id - 1.0) < 1e-5,
      f"the transient operating point satisfies q = J(t) dP recomputed "
      f"here ({r['q']:.9g} vs {q_id:.9g})")

# ---- the legacy vogel case is untouched ----
check(results["vogel"]["form"] == "vogel",
      "the vogel legacy case still runs on its own form")

# ---- goldens ----
for name, gold in GOLDEN.items():
    for key, ref in gold.items():
        got = results[name][key]
        check(abs(got / ref - 1.0) < 1e-9,
              f"{name} {key} {got:.12g} holds the golden anchor {ref:.12g}")

# ---- contrasts ----
# jones3 at A = B = 0 is exactly the linear PI C: the printed AOF must equal
# C p_res to closed-form precision.
flat = re.sub(r"jonesA\s+[0-9.eE+-]+;", "jonesA 0;", j3txt)
flat = re.sub(r"jonesB\s+[0-9.eE+-]+;", "jonesB 0;", flat)
rf = parse_out(run(flat))
check(abs(rf["qmax"] / (j3["C"] * j3["pres"]) - 1.0) < 1e-11,
      "jones3 with A = B = 0 collapses onto the linear PI C")

# the transient AOF falls as the log of the producing time grows (J(t) is
# proportional to 1/ln t_D - the drawdown cone deepens): time is a real
# input of the curve, not decoration.
later = re.sub(r"time\s+[0-9.eE+-]+;", "time 6.3072e7;", trtxt)
rl = parse_out(run(later))
tD2 = (tr["k"] * 6.3072e7
       / (tr["phi"] * tr["mu"] * tr["ct"] * tr["rw"] * tr["rw"]))
s2 = tr["skin"] + (tr["k"] / tr["kd"] - 1.0) * math.log(0.5 * tr["dd"] / tr["rw"])
J2 = (4.0 * math.pi * tr["k"] * tr["h"]
      / (tr["mu"] * tr["B"] * (math.log(tD2) + 0.80907 + 2.0 * s2)))
check(rl["qmax"] < r["qmax"]
      and abs(rl["qmax"] / (J2 * tr["pres"]) - 1.0) < 1e-11,
      "doubling the producing time lowers the transient AOF along the "
      "published 1/ln(t_D) law")


# ---- loud refusals ----
def refuse(label, text, phrase):
    proc = run(text)
    msg = proc.stdout + proc.stderr
    ok = proc.returncode != 0 and phrase in msg
    check(ok, label, "" if ok else msg[:200])


bad = re.sub(r"form\s+jones3;", "form mueller;", j3txt)
refuse("refuse: an unknown ipr form word", bad,
       "ipr form must be linear, vogel, jones, jones3, transient, horizontal, "
       "fractured or hvogel")
bad = re.sub(r"jonesA\s+[0-9.eE+-]+;", "jonesA -1e-8;", j3txt)
refuse("refuse: a negative jonesA breaks the monotone inverse", bad,
       "jones3 ipr needs a positive deliverability and non-negative "
       "jonesA/jonesB")
bad = re.sub(r"damagePermeability\s+[0-9.eE+-]+;\n", "", trtxt)
refuse("refuse: a damage diameter without its permeability", bad,
       "either both damageDiameter and damagePermeability or neither")
bad = re.sub(r"skin\s+[0-9.eE+-]+;", "skin -50;", trtxt)
refuse("refuse: a skin that drives the transient bracket non-positive", bad,
       "ln(t_D) + 0.80907 + 2s must be positive")
bad = re.sub(r"compressibility\s+[0-9.eE+-]+;", "compressibility 0;", trtxt)
refuse("refuse: a zero compressibility kills t_D", bad,
       "transient ipr needs positive")

print("\n".join(notes))
if failures:
    print("\nFAILURES:")
    print("\n".join(failures))
    raise SystemExit(1)
print(f"all {len(notes)} batch-6 IPR checks passed")
