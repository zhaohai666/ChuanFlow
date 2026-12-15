#!/usr/bin/env python3
"""Batch 16 (5.271 extension): the Joshi horizontal and Cinco-Ley fractured
IPR forms.

The vendor carries the horizontal-well family as DWellHorizModel
(the FrmJoshiBabu dialog, "Horizontal Well Model (Babu)") and the
hydraulic-fracture family as DWellHydFract (CONDUCTIVITY / XF property map).
The exact coefficient-level assembly is not published; the model identity is
established by the class names, the dialog labels and the shape function
x*(ln x + 0.145 - 0.137 x^2) read out of  vendor routine/ vendor routine.

This checker recomputes every IPR number independently in Python from the
case dict -

  horizontal (Joshi 1988):
    J = 2 pi k_e h / (mu B [ln(R_e/r_w) + (h/L) ln(h/(2 r_w)) + s])
    R_e = sqrt(A/pi),  k_e = sqrt(k_h k_v) when k_v > 0 else k_h
  fractured (Cinco-Ley & Samaniego 1981, Ramey effective radius):
    r_wa = x_f / 4.1628
    J = 2 pi k h / (mu B [ln(R_e/r_wa) + s + s_f])
    s_f = ln(1 + 1/F_CD) when C_f > 0 (F_CD = C_f/(k x_f)), else 0

and asserts:
  * the printed AOF equals the closed form recomputed here (1e-11),
  * the operating point satisfies the IPR identity q = J (p_res - p_wf)
    recomputed from the printed bottom-hole pressure (1e-5),
  * the operating point is a real crossing inside the capacity, under the
    static column, between the wellhead and the reservoir,
  * golden anchors recorded at calibration (1e-9),
  * the isotropic horizontal limit (k_v = k_h) collapses onto k_h,
  * the finite-conductivity fracture flows less than its infinite twin,
  * loud refusals: unknown form word, a horizontal R_e below r_w, a fracture
    R_e below the Ramey radius, a negative fracture conductivity.

usage: check_nodal_ipr_batch16.py <chflow-1d-nodal> <horizontal.dict> <fractured.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASES = {"horizontal": sys.argv[2], "fractured": sys.argv[3]}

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
def horizontal_pi(p):
    k_h = p["kh"]
    k_v = p.get("kv", 0.0)
    k_e = math.sqrt(k_h * k_v) if k_v > 0.0 else k_h
    Re = math.sqrt(p["A"] / math.pi)
    bracket = (math.log(Re / p["rw"])
               + (p["h"] / p["L"]) * math.log(p["h"] / (2.0 * p["rw"]))
               + p["skin"])
    return 2.0 * math.pi * k_e * p["h"] / (p["mu"] * p["B"] * bracket)


def fracture_pi(p):
    Re = math.sqrt(p["A"] / math.pi)
    rwa = p["xf"] / 4.1628
    bracket = math.log(Re / rwa) + p["skin"]
    if p.get("Cf", 0.0) > 0.0:
        fCD = p["Cf"] / (p["k"] * p["xf"])
        bracket += math.log(1.0 + 1.0 / fCD)
    return 2.0 * math.pi * p["k"] * p["h"] / (p["mu"] * p["B"] * bracket)


hstxt = open(CASES["horizontal"]).read()
frtxt = open(CASES["fractured"]).read()
hp = dict(pres=scalar(hstxt, "reservoirPressure"),
          kh=scalar(hstxt, "permeability"), h=scalar(hstxt, "thickness"),
          mu=scalar(hstxt, "viscosity"), rw=scalar(hstxt, "wellboreRadius"),
          L=scalar(hstxt, "horizontalLength"), A=scalar(hstxt, "drainageArea"),
          kv=scalar(hstxt, "verticalPermeability"),
          skin=scalar(hstxt, "skin"),
          B=scalar(hstxt, "formationVolumeFactor"))
fp = dict(pres=scalar(frtxt, "reservoirPressure"),
          k=scalar(frtxt, "permeability"), h=scalar(frtxt, "thickness"),
          mu=scalar(frtxt, "viscosity"), xf=scalar(frtxt, "fractureHalfLength"),
          A=scalar(frtxt, "drainageArea"),
          Cf=scalar(frtxt, "fractureConductivity"),
          skin=scalar(frtxt, "skin"),
          B=scalar(frtxt, "formationVolumeFactor"))

# ---- golden anchors recorded at calibration ----
GOLDEN = {
    "horizontal": {"q": 0.00820915037877, "pwf": 21356231.6508,
                   "qmax": 0.280537100886, "static": 18641266.279},
    "fractured": {"q": 0.00856954424249, "pwf": 21862429.5959,
                  "qmax": 1.37040688589, "static": 18641266.279},
}

results = {}
for name in ("horizontal", "fractured"):
    proc = run(CASES[name])
    if proc.returncode != 0:
        raise SystemExit(f"solver failed on {name} rc={proc.returncode}\n"
                         f"{proc.stdout}\n{proc.stderr}")
    results[name] = parse_out(proc)
    r = results[name]
    notes.append(f"{name}: q {r['q']:.9g} pwf {r['pwf']:.9g} qmax "
                 f"{r.get('qmax', float('nan')):.9g} static {r['static']:.9g} "
                 f"iterations {r['iterations']} flows {r['flows']}")

# ---- horizontal: closed form, identity, crossing ----
r = results["horizontal"]
check(r["form"] == "horizontal", "the horizontal case reports its own form")
Jh = horizontal_pi(hp)
check(abs(r["qmax"] / (Jh * hp["pres"]) - 1.0) < 1e-11,
      "horizontal AOF equals J p_res with the published Joshi PI "
      "(the print carries 12 significant digits)")
check(r["flows"] and r["iterations"] > 0, "the horizontal well flows")
check(0.0 < r["q"] < r["qmax"], "the horizontal rate sits inside the capacity")
check(r["pth"] < r["pwf"] < r["pres"],
      "the horizontal bottom hole is between the wellhead and the reservoir")
q_id = Jh * (hp["pres"] - r["pwf"])
check(abs(r["q"] / q_id - 1.0) < 1e-5,
      f"the horizontal operating point satisfies q = J dP recomputed here "
      f"({r['q']:.9g} vs {q_id:.9g})")

# ---- fractured: closed form, identity, crossing ----
r = results["fractured"]
check(r["form"] == "fractured", "the fractured case reports its own form")
Jf = fracture_pi(fp)
check(abs(r["qmax"] / (Jf * fp["pres"]) - 1.0) < 1e-11,
      "fractured AOF equals J p_res with the published Cinco-Ley PI")
check(r["flows"] and r["iterations"] > 0, "the fractured well flows")
check(0.0 < r["q"] < r["qmax"], "the fractured rate sits inside the capacity")
check(r["pth"] < r["pwf"] < r["pres"],
      "the fractured bottom hole is between the wellhead and the reservoir")
q_id = Jf * (fp["pres"] - r["pwf"])
check(abs(r["q"] / q_id - 1.0) < 2e-5,
      f"the fractured operating point satisfies q = J dP recomputed here "
      f"({r['q']:.9g} vs {q_id:.9g})")

# ---- goldens ----
for name, gold in GOLDEN.items():
    for key, ref in gold.items():
        got = results[name][key]
        check(abs(got / ref - 1.0) < 1e-9,
              f"{name} {key} {got:.12g} holds the golden anchor {ref:.12g}")

# ---- contrasts ----
# the isotropic horizontal limit (k_v = k_h) uses k_e = k_h exactly.
iso = re.sub(r"verticalPermeability\s+[0-9.eE+-]+;",
             f"verticalPermeability {hp['kh']};", hstxt)
ri = parse_out(run(iso))
Jiso = horizontal_pi(dict(hp, kv=hp["kh"]))
check(abs(ri["qmax"] / (Jiso * hp["pres"]) - 1.0) < 1e-11,
      "a horizontal well with k_v = k_h collapses onto the isotropic k_h PI")
# anisotropy (k_v < k_h) lowers the effective conductivity k_e = sqrt(kh kv),
# so the anisotropic AOF sits under the isotropic one.
check(ri["qmax"] > results["horizontal"]["qmax"],
      "the isotropic horizontal AOF exceeds the anisotropic (k_v < k_h) case")

# a finite-conductivity fracture flows less than its infinite-conductivity
# twin: the fracture-face skin ln(1 + 1/F_CD) is a real resistance.
fin = re.sub(r"fractureConductivity\s+[0-9.eE+-]+;",
             "fractureConductivity 5.0e-9;", frtxt)
rf = parse_out(run(fin))
Jfin = fracture_pi(dict(fp, Cf=5.0e-9))
check(abs(rf["qmax"] / (Jfin * fp["pres"]) - 1.0) < 1e-11,
      "the finite-conductivity AOF equals the Cinco-Ley PI with the "
      "fracture-face skin")
check(rf["qmax"] < results["fractured"]["qmax"],
      "a finite-conductivity fracture flows less than its infinite twin")


# ---- loud refusals ----
def refuse(label, text, phrase):
    proc = run(text)
    msg = proc.stdout + proc.stderr
    ok = proc.returncode != 0 and phrase in msg
    check(ok, label, "" if ok else msg[:200])


bad = re.sub(r"form\s+horizontal;", "form radial;", hstxt)
refuse("refuse: an unknown ipr form word", bad,
       "ipr form must be linear, vogel, jones, jones3, transient, "
       "horizontal, fractured or hvogel")
bad = re.sub(r"drainageArea\s+[0-9.eE+-]+;", "drainageArea 0;", hstxt)
refuse("refuse: a zero drainage area kills the horizontal R_e", bad,
       "horizontal ipr needs positive")
bad = re.sub(r"horizontalLength\s+[0-9.eE+-]+;", "horizontalLength -10;", hstxt)
refuse("refuse: a negative horizontal length", bad,
       "horizontal ipr needs positive")
# a tiny drainage area drives R_e below r_w: the Joshi bracket turns non-positive
bad = re.sub(r"drainageArea\s+[0-9.eE+-]+;", "drainageArea 1e-4;", hstxt)
refuse("refuse: a drainage area smaller than the wellbore", bad,
       "the Joshi bracket")
bad = re.sub(r"fractureHalfLength\s+[0-9.eE+-]+;",
             "fractureHalfLength 1.0e6;", frtxt)
refuse("refuse: a fracture whose Ramey radius exceeds the drainage", bad,
       "R_e must exceed the Ramey effective radius")
bad = re.sub(r"fractureConductivity\s+[0-9.eE+-]+;",
             "fractureConductivity -1e-9;", frtxt)
refuse("refuse: a negative fracture conductivity", bad,
       "fractured ipr needs positive")

print("\n".join(notes))
if failures:
    print("\nFAILURES:")
    print("\n".join(failures))
    raise SystemExit(1)
print(f"all {len(notes)} batch-16 IPR checks passed")
