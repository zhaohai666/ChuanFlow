#!/usr/bin/env python3
"""Verification of emulsion phase inversion and the Krieger-Dougherty law
(5.526 EMULINV).

usage: check_two_fluid_emulsion_inversion.py <exe> <case.dict>

`emulsion{}` historically offered brinkman (mu_oil (1 + 2.5 phi)) and
richardson (mu_oil^(1-phi) mu_water^phi) with oil always the continuous phase.
The opt-in 5.526 keys add:
  * `model kriegerDougherty` with declared `packingLimit` (phi_max in (0,1]) and
    `intrinsicViscosity` ([eta] > 0):
        mu_e = mu_c (1 - phi_d/phi_max)^(-[eta] phi_max),
  * `inversion true; inversionWaterCut phi_i;` which swaps continuous and
    dispersed liquids from the transported cell water cut: below phi_i the
    emulsion is water-in-oil (mu_c = muOil, phi_d = phi), at/above it
    oil-in-water (mu_c = muWater, phi_d = 1 - phi).

The checker does not trust the kernel: it parses the printed per-cell `water`
and `muEff` columns and independently evaluates each declared law at the
printed water cut for every cell and frame, across seven deck variants
(kriegerDougherty with inversion and without, brinkman with inversion, no
inversion and thresholds on both sides of the cut including the exact ==
boundary, richardson with/without inversion symmetry, declared parameter
sensitivity), checks the report lines, the old-output byte identity of
`inversion false`/deleted key, the pressure-drop change inversion causes, and
13 loud refusals including the runtime packing-limit guard.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
TMP = tempfile.mkdtemp(prefix="chflow-emulinv-")

MU_L = 0.01
MU_W = 0.001


def parse(out):
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            frames.append({"t": float(tok[1]), "dp": float(tok[5]),
                           "cells": []})
        elif tok[0] == "cell" and frames:
            c = {}
            key = None
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    c[key] = float(w)
                    key = None
            frames[-1]["cells"].append(c)
    return frames


def run(text, tag):
    p = os.path.join(TMP, tag + ".dict")
    open(p, "w").write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def mu_formula(kind, phi, mu_l, mu_w, inv=False, cut=0.5,
               pml=0.74, eta=2.5):
    """Independent transcript of each declared law."""
    mu_c, mu_d, phi_d = mu_l, mu_w, phi
    if inv and phi >= cut:
        mu_c, mu_d, phi_d = mu_w, mu_l, 1.0 - phi
    if kind == "brinkman":
        return mu_c * (1.0 + 2.5 * phi_d)
    if kind == "richardson":
        return (mu_c ** (1.0 - phi_d)) * (mu_d ** phi_d)
    if phi_d >= pml:
        raise ValueError("packing limit")
    return mu_c * ((1.0 - phi_d / pml) ** (-eta * pml))


src = open(CASE).read()
fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name +
          (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def verify_profile(name, out, kind, inv, cut, pml=0.74, eta=2.5):
    fr = parse(out)
    check(name + ": frames and cells parsed", len(fr) >= 2
          and all(len(f["cells"]) == 20 for f in fr),
          f"frames={len(fr)}")
    worst = 0.0
    seen_water = set()
    for f in fr:
        for c in f["cells"]:
            seen_water.add(round(c["water"], 9))
            want = mu_formula(kind, c["water"], MU_L, MU_W, inv, cut, pml, eta)
            worst = max(worst, abs(c["muEff"] / want - 1.0))
    check(f"{name}: every cell/frame muEff matches the independent "
          f"{kind}{' + inversion' if inv else ''} law (max {worst:.2e})",
          worst <= 2e-11, f"worst={worst:.3e}")
    return fr, seen_water


# ---- A. the declared deck: KD + inversion at 0.60 water -------------------
rc, out = run(src, "A_base")
check("A: declared kriegerDougherty + inversion deck exits 0", rc == 0,
      out[-300:])
check("A: report names kriegerDougherty and its declared parameters",
      "twoFluid emulsion: model kriegerDougherty muWater 0.001 muOil 0.01" in out
      and "packingLimit 0.74 intrinsicViscosity 2.5" in out
      and "twoFluid emulsion inversion: waterCut 0.5" in out)
frA, wA = verify_profile("A", out, "kriegerDougherty", True, 0.5)
check("A: water cut stays at the declared 0.60 (inversion active)",
      wA == {0.6}, str(sorted(wA)))
mu_inv = mu_formula("kriegerDougherty", 0.6, MU_L, MU_W, True, 0.5)
mu_noinv = mu_formula("kriegerDougherty", 0.6, MU_L, MU_W, False, 0.5)
ratio_want = ((MU_W / MU_L)
              * (((1.0 - 0.4 / 0.74) / (1.0 - 0.6 / 0.74)) ** (-2.5 * 0.74)))
check("A: inversion swaps in the water-continuous branch (muEff %.6g vs "
      "oil-continuous %.6g)" % (mu_inv, mu_noinv),
      abs(mu_inv / mu_noinv - ratio_want) < 1e-12)

# ---- B. brinkman with inversion / without / thresholds --------------------
def deck(repl, tag):
    t = src
    for a, b in repl:
        assert a in t, (tag, a)
        t = t.replace(a, b, 1)
    return t

variants = [
    ("B1_brinkman_inv", deck([
        ("model kriegerDougherty;", "model brinkman;"),
        ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", "")],
        "B1"), "brinkman", True, 0.5, 0.74, 2.5),
    ("B2_brinkman_noinv", deck([
        ("model kriegerDougherty;", "model brinkman;"),
        ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", ""),
        ("    inversion true;\n    inversionWaterCut 0.5;\n", "")],
        "B2"), "brinkman", False, 0.5, 0.74, 2.5),
    ("B3_brinkman_cut07", deck([
        ("model kriegerDougherty;", "model brinkman;"),
        ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", ""),
        ("inversionWaterCut 0.5;", "inversionWaterCut 0.7;")],
        "B3"), "brinkman", True, 0.7, 0.74, 2.5),
    ("B4_brinkman_eq", deck([
        ("model kriegerDougherty;", "model brinkman;"),
        ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", ""),
        ("water 0.6;", "water 0.5;"),
        ("waterFraction 0.6;", "waterFraction 0.5;")],
        "B4"), "brinkman", True, 0.5, 0.74, 2.5),
    ("B5_brinkman_beloweq", deck([
        ("model kriegerDougherty;", "model brinkman;"),
        ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", ""),
        ("inversionWaterCut 0.5;", "inversionWaterCut 0.500001;"),
        ("water 0.6;", "water 0.5;"),
        ("waterFraction 0.6;", "waterFraction 0.5;")],
        "B5"), "brinkman", True, 0.500001, 0.74, 2.5),
]
for tag, text, kind, inv, cut, pml, eta in variants:
    rc, out = run(text, tag)
    check(f"{tag}: exits 0", rc == 0, out[-250:])
    if rc == 0:
        verify_profile(tag, out, kind, inv, cut, pml, eta)

# B4 vs B5: the exact boundary uses >= (inverted) and one part in 2e6 above
# switches to the non-inverted branch
_, outB4 = run(variants[3][1], "B4b")
_, outB5 = run(variants[4][1], "B5b")
fr4, _ = parse(outB4), None
fr5 = parse(outB5)
m4 = fr4[0]["cells"][0]["muEff"]
m5 = fr5[0]["cells"][0]["muEff"]
check("B: exact cutoff is inverted (water-continuous) and 0.500001 is not",
      abs(m4 - MU_W * (1 + 2.5 * 0.5)) < 1e-15
      and abs(m5 - MU_L * (1 + 2.5 * 0.5)) < 1e-15,
      f"m4={m4} m5={m5}")

# ---- C. richardson inversion invariance -----------------------------------
rc, outC = run(deck([
    ("model kriegerDougherty;", "model richardson;"),
    ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", "")],
    "C1"), "C1_rich_inv")
check("C: richardson + inversion exits 0", rc == 0, outC[-250:])
if rc == 0:
    verify_profile("C", outC, "richardson", True, 0.5)
rc, outC0 = run(deck([
    ("model kriegerDougherty;", "model richardson;"),
    ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", ""),
    ("    inversion true;\n    inversionWaterCut 0.5;\n", "")],
    "C0"), "C0_rich_noinv")
check("C: richardson without inversion exits 0", rc == 0, outC0[-250:])
if rc == 0:
    verify_profile("C0", outC0, "richardson", False, 0.5)
    worst = max(abs(a["muEff"] / b["muEff"] - 1.0)
                for fa, fb in zip(parse(outC), parse(outC0))
                for a, b in zip(fa["cells"], fb["cells"]))
    check("C: richardson is symmetric under phase inversion (max rel "
          f"{worst:.2e})", worst <= 1e-15)

# ---- D. KD without inversion, and declared-parameter sensitivity ----------
rc, outD = run(deck([
    ("    inversion true;\n    inversionWaterCut 0.5;\n", "")],
    "D1"), "D1_kd_noinv")
check("D: kriegerDougherty without inversion exits 0", rc == 0, outD[-250:])
if rc == 0:
    verify_profile("D", outD, "kriegerDougherty", False, 0.5)
rc, outE = run(deck([
    ("packingLimit 0.74;", "packingLimit 0.80;"),
    ("intrinsicViscosity 2.5;", "intrinsicViscosity 1.5;")],
    "E1"), "E1_kd_params")
check("E: kriegerDougherty with declared 0.80/1.5 exits 0", rc == 0,
      outE[-250:])
if rc == 0:
    frE, _ = verify_profile("E", outE, "kriegerDougherty", True, 0.5, 0.80, 1.5)
    check("E: the declared packingLimit/intrinsicViscosity actually move muEff",
          abs(frE[0]["cells"][0]["muEff"]
              / mu_formula("kriegerDougherty", 0.6, MU_L, MU_W, True, 0.5)
              - 1.0) > 1e-3)

# ---- F. byte identity: inversion false == deleted key; old report line ----
base_br = deck([
    ("model kriegerDougherty;", "model brinkman;"),
    ("    inversion true;\n    inversionWaterCut 0.5;\n", ""),
    ("    packingLimit 0.74;\n    intrinsicViscosity 2.5;\n", "")], "F")
rcf, outf = run(base_br.replace("    model brinkman;",
                                "    model brinkman;\n    inversion false;"),
                "F_false")
rcd, outd = run(base_br, "F_deleted")
check("F: brinkman inversion false exits 0", rcf == 0 and rcd == 0,
      (outf + outd)[-200:])
check("F: inversion false is byte-identical to the deleted key",
      rcf == 0 and rcd == 0 and outf == outd)
check("F: old emulsion report line is unchanged for old declarations",
      "twoFluid emulsion: model brinkman muWater 0.001 muOil 0.01" in outd
      and "emulsion inversion" not in outd
      and "kriegerDougherty:" not in outd)
# pressure drop moves with the inverted continuous phase
check("A: inversion lowers the line dp relative to the oil-continuous law",
      frA[0]["dp"] < 0.5 * parse(outD)[0]["dp"],
      f"{frA[0]['dp']} vs {parse(outD)[0]['dp']}")

# ---- G. loud refusals -----------------------------------------------------
def refuses(tag, text, needle):
    rc_, out_ = run(text, tag)
    ok = rc_ != 0 and needle in out_
    print(("ok:   " if ok else "FAIL: ") + f"refused: {tag}")
    if not ok:
        print("   ", (out_.splitlines()[-1] if out_ else "no output")[:200])
        fails.append(tag)
    nchecks[0] += 1

refuses("G_unknown_key", src.replace("muWater 0.001;",
                                     "muWater 0.001;\n    bogus 1;"),
        "unknown key 'bogus'")
refuses("G_unknown_model", src.replace("model kriegerDougherty;",
                                       "model carreau;"),
        "unknown emulsion model 'carreau'")
refuses("G_bad_inversion", src.replace("inversion true;",
                                       "inversion maybe;"),
        "inversion must be true or false")
refuses("G_missing_cut", src.replace("    inversionWaterCut 0.5;\n", ""),
        "needs inversionWaterCut")
refuses("G_cut_without_inv",
        src.replace("inversion true;", "inversion false;"),
        "only read with inversion true")
refuses("G_cut_zero", src.replace("inversionWaterCut 0.5;",
                                  "inversionWaterCut 0.0;"),
        "must lie in (0, 1)")
refuses("G_cut_one", src.replace("inversionWaterCut 0.5;",
                                 "inversionWaterCut 1.0;"),
        "must lie in (0, 1)")
refuses("G_kd_no_packing",
        src.replace("    packingLimit 0.74;\n", ""),
        "needs packingLimit")
refuses("G_kd_no_eta",
        src.replace("    intrinsicViscosity 2.5;\n", ""),
        "needs intrinsicViscosity")
refuses("G_packing_bad",
        src.replace("packingLimit 0.74;", "packingLimit 1.2;"),
        "packingLimit must lie in (0, 1]")
refuses("G_eta_bad",
        src.replace("intrinsicViscosity 2.5;", "intrinsicViscosity 0;"),
        "intrinsicViscosity must be positive")
refuses("G_packing_on_brinkman",
        deck([("model kriegerDougherty;", "model brinkman;"),
              ("    intrinsicViscosity 2.5;\n", "")], "G_pb"),
        "only read with model kriegerDougherty")
refuses("G_runtime_packing",
        deck([("    inversion true;\n    inversionWaterCut 0.5;\n", ""),
              ("water 0.6;", "water 0.9;"),
              ("waterFraction 0.6;", "waterFraction 0.9;")], "G_rt"),
        "packingLimit")

print()
if fails:
    print(f"{len(fails)} EMULINV judgment(s) FAILED (of {nchecks[0]}):")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"all {nchecks[0]} EMULINV judgments passed")
