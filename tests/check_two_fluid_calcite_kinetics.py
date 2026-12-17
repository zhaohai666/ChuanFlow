#!/usr/bin/env python3
"""5.515 (CALCITEKIN): calcite kinetics scale model, independently re-derived.

The kinetic arm replaces the 5.99 declared-Omega relaxation with the
Plummer-Wigley-Parkhurst (1978) calcite rate law and the Plummer &
Busenberg (1982) Ksp(T). The checker embeds the two published formulas
directly from the case's declared brine and temperature:

  log10 Ksp(T) = -171.9065 - 0.077993 T + 2839.319/T + 71.595 log10 T
  k1 = 10^(0.198 - 444/T)
  k2 = 10^(2.84 - 2177/T)
  k3 = T <= 298.15 K ? 10^(-5.86 - 317/T) : 10^(-1.1 - 1737/T)
  SI  = log10(a_Ca2+ a_CO3 2- / Ksp(T))
  rf  = k1 a_H+ + k2 a_CO2 + k3 a_H2O          [mmol cm^-2 s^-1]
  net = rf (1 - 10^(2/3 SI))                   [+ = dissolution]
  ds/dt = -40 areaFactor Vm net / D            [1/s]

It reproduces every frame's scale deposit with the same explicit-Euler
[0, z_s] clamp from the declared constants, never calling a kernel
constitutive function. It checks the 25 C anchors (Ksp = 10^-8.480,
k1/k2/k3), the k1/k2/k3 dominance arms, the 25 C k3 branch switch, both
temperature endpoints 5 C / 60 C, undersaturation dissolution, exact
saturation equilibrium, clamping at z_s and at zero, areaFactor and
molarVolume proportionality, the declared-model gating twin (no
scaleSI/scaleRate tokens, 5.99 relaxation), and loud rejections.

Usage: check_two_fluid_calcite_kinetics.py <exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

FAILS = []
NCHECK = 0


def check(name, ok, detail=""):
    global NCHECK
    NCHECK += 1
    if not ok:
        FAILS.append(f"{name} {detail}".strip())


def near(name, got, want, rtol=1e-9, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def scalar(src, name, default=None):
    m = re.search(r"\b" + re.escape(name) + r"\s+([-\d.eE+]+)\s*;", src)
    return float(m.group(1)) if m else default


def block(src, name):
    # anchor to the line start so `scale{}` inside prose comments never wins
    m = re.search(r"^[ \t]*" + re.escape(name) + r"\s*\{(.*?)^[ \t]*\}",
                  src, re.S | re.M)
    return m.group(1) if m else ""


def run(exe, case):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"case failed ({r.returncode}): "
                           + (r.stdout + r.stderr)[-500:])
    frames, cur = [], None
    for line in r.stdout.splitlines():
        line = line.replace("[chflow] ", "")
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 4:
            cur = {"t": float(tok[1]), "cells": {}}
            frames.append(cur)
        elif tok[0] == "cell" and cur is not None:
            i = int(tok[1])
            d = {}
            for j in range(2, len(tok) - 1):
                if tok[j] in ("scale", "scaleSI", "scaleRate"):
                    d[tok[j]] = float(tok[j + 1])
            cur["cells"][i] = d
    return frames


def set_key(text, key, value):
    """Replace the numeric value of `key` with `value` (verbatim text)."""
    pat = re.compile(r"(\b" + re.escape(key) + r"\s+)[-\d.eE+]+(\s*;)")
    out, n = pat.subn(lambda m: m.group(1) + value + m.group(2), text, 1)
    if n != 1:
        raise RuntimeError(f"set_key: key not found: {key}")
    return out


def set_scale_key(text, key, value, word=False):
    """Replace a key inside the scale{} block only, so the closure block's
    own `model` keyword is never touched."""
    m = re.search(r"^([ \t]*scale\s*\{)(.*?)(^[ \t]*\})", text,
                  re.S | re.M)
    if not m:
        raise RuntimeError("set_scale_key: no scale{} block")
    if word:
        pat = re.compile(r"(\b" + re.escape(key) + r"\s+)([A-Za-z_]\w*)"
                         r"(\s*;)")
        body, n = pat.subn(lambda mm: mm.group(1) + value + mm.group(3),
                           m.group(2), 1)
    else:
        pat = re.compile(r"(\b" + re.escape(key) + r"\s+)[-\d.eE+]+(\s*;)")
        body, n = pat.subn(lambda mm: mm.group(1) + value + mm.group(2),
                           m.group(2), 1)
    if n != 1:
        raise RuntimeError(f"set_scale_key: key not found in scale: {key}")
    return text[:m.start()] + m.group(1) + body + m.group(3) + text[m.end():]


def run_text(exe, text, what, needle):
    fd, p = tempfile.mkstemp(suffix=".dict", prefix="cf_5_515_reject_")
    os.write(fd, text.encode())
    os.close(fd)
    try:
        rr = subprocess.run([exe, p], capture_output=True, text=True)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"reject: {what}", ok,
              f"rc={rr.returncode} tail={(rr.stdout + rr.stderr)[-120:]!r}")
    finally:
        os.remove(p)


# ---- independent published laws -------------------------------------------
def ksp_pb(T):
    return 10.0 ** (-171.9065 - 0.077993 * T + 2839.319 / T
                    + 71.595 * math.log10(T))


def pwp_state(T, pH, co2, aH2O, aCa, aCo):
    K = ksp_pb(T)
    si = math.log10(aCa * aCo / K)
    k1 = 10.0 ** (0.198 - 444.0 / T)
    k2 = 10.0 ** (2.84 - 2177.0 / T)
    k3 = (10.0 ** (-5.86 - 317.0 / T) if T <= 298.15
          else 10.0 ** (-1.1 - 1737.0 / T))
    aH = 10.0 ** (-pH)
    t1, t2, t3 = k1 * aH, k2 * co2, k3 * aH2O
    rf = t1 + t2 + t3
    net = rf * (1.0 - 10.0 ** ((2.0 / 3.0) * si))
    return {"K": K, "k1": k1, "k2": k2, "k3": k3, "aH": aH,
            "rf": rf, "si": si, "net": net, "t1": t1, "t2": t2, "t3": t3}


def deposit_series(s0, dt, steps, geom, net, zs):
    s = s0
    out = [s]
    for _ in range(steps):
        s = min(max(s - dt * geom * net, 0.0), zs)
        out.append(s)
    return out


def arm_params(src):
    sb = block(src, "scale")
    pb = block(src, "pipe")
    ib = block(src, "initial")
    return {
        "aCa": scalar(sb, "calciumActivity"),
        "aCo": scalar(sb, "carbonateActivity"),
        "zs": scalar(sb, "scaleFraction"),
        "s0": scalar(sb, "initial", 0.0),
        "pH": scalar(sb, "pH"),
        "co2": scalar(sb, "co2Activity"),
        "aH2O": scalar(sb, "waterActivity", 1.0),
        "areaFactor": scalar(sb, "areaFactor", 1.0),
        "Vm": scalar(sb, "molarVolume", 3.693e-5),
        "T": scalar(ib, "temperature"),
        "D": scalar(pb, "diameter"),
        "nsec": int(float(scalar(pb, "sections"))),
        "dt": scalar(block(src, "time"), "dt"),
    }


def check_arm(exe, src, label, case_path=None):
    """Run one kinetic arm and verify SI, rate, recursion and bounds."""
    p = arm_params(src)
    st = pwp_state(p["T"], p["pH"], p["co2"], p["aH2O"], p["aCa"], p["aCo"])
    geom = 40.0 * p["areaFactor"] * p["Vm"] / p["D"]
    if case_path is not None:
        frames = run(exe, case_path)
    else:
        fd, tmp = tempfile.mkstemp(suffix=".dict", prefix="cf_5_515_arm_")
        os.write(fd, src.encode())
        os.close(fd)
        try:
            frames = run(exe, tmp)
        finally:
            os.remove(tmp)
    nsec = p["nsec"]
    check(f"{label}: frames emitted", len(frames) >= 2, f"{len(frames)} frames")
    check(f"{label}: every frame has all cells",
          all(len(f["cells"]) == nsec for f in frames), "cell count")
    # uniform sealed isothermal line: every cell identical every frame
    for f in frames:
        vals = [f["cells"][i]["scale"] for i in range(nsec)]
        check(f"{label}: frame {f['t']} scale uniform",
              max(vals) - min(vals) < 1e-15,
              f"spread {max(vals) - min(vals):.3e}")
        for i in range(nsec):
            near(f"{label}: frame {f['t']} cell {i} SI",
                 f["cells"][i]["scaleSI"], st["si"], rtol=1e-10, atol=1e-12)
            near(f"{label}: frame {f['t']} cell {i} rate",
                 f["cells"][i]["scaleRate"], st["net"], rtol=1e-10,
                 atol=1e-18)
    steps = len(frames) - 1
    want = deposit_series(p["s0"], p["dt"], steps, geom, st["net"], p["zs"])
    near(f"{label}: frame 0 starts at the declared initial",
         frames[0]["cells"][0]["scale"], p["s0"], atol=1e-18)
    worst = 0.0
    for n, f in enumerate(frames):
        got = f["cells"][0]["scale"]
        worst = max(worst, abs(got - want[n]))
        check(f"{label}: frame {n} deposit bounded [0, z_s]",
              -1e-18 <= got <= p["zs"] + 1e-18, f"got {got:.6g}")
        near(f"{label}: frame {n} deposit on the Euler recursion",
             got, want[n], rtol=1e-10, atol=1e-16)
    return {"frames": frames, "p": p, "st": st, "geom": geom,
            "want": want, "worst": worst}


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: check_two_fluid_calcite_kinetics.py "
                         "<exe> <case.dict>")
    exe, case = sys.argv[1], sys.argv[2]
    src = open(case).read()
    p = arm_params(src)
    check("case parses", None not in (
        p["aCa"], p["aCo"], p["zs"], p["pH"], p["co2"], p["T"], p["D"],
        p["dt"]) and p["D"] > 0 and p["nsec"] > 0, f"params {p}")
    check("case selects model pwp", "model pwp" in block(src, "scale"))

    # ---- published 25 C anchors straight from the two formulas -----------
    K25 = ksp_pb(298.15)
    st25 = pwp_state(298.15, 7.0, 0.0, 1.0, 1.0, 1.0)
    near("Ksp(25 C) = 10^-8.480 (Plummer & Busenberg 1982)", K25,
         10.0 ** -8.48, rtol=2e-3)
    near("log10 Ksp(25 C) anchors -8.480", math.log10(K25), -8.480,
         atol=2e-3)
    near("k1(25 C) = 0.05114 mmol cm^-2 s^-1", st25["k1"], 0.05114,
         rtol=2e-3)
    near("k2(25 C) = 3.45e-5 mmol cm^-2 s^-1", st25["k2"], 3.45e-5,
         rtol=3e-3)
    near("k3(25 C) = 1.19e-7 mmol cm^-2 s^-1", st25["k3"], 1.19e-7,
         rtol=3e-3)
    print(f"  Ksp(298.15) = {K25:.9e}  k1={st25['k1']:.6e} "
          f"k2={st25['k2']:.6e} k3={st25['k3']:.6e}")

    # ---- main arm: supersaturated brine, pH 4 (k1-dominated) ------------
    main_arm = check_arm(exe, src, "main", case_path=case)
    st = main_arm["st"]
    check("main: SI > 0 (supersaturated brine)", st["si"] > 0.0,
          f"SI={st['si']:.6f}")
    check("main: net rate negative (precipitation)", st["net"] < 0.0,
          f"net={st['net']:.6e}")
    check("main: deposit grows monotonically",
          all(main_arm["want"][n + 1] > main_arm["want"][n]
              for n in range(len(main_arm["want"]) - 1)), "monotonic")
    check("main: k1 a_H+ dominates at pH 4", st["t1"] > 0.95 * st["rf"],
          f"terms {st['t1']:.3e} {st['t2']:.3e} {st['t3']:.3e}")
    dsdt = -main_arm["geom"] * st["net"]
    near("main: ds/dt = 4.7486e-8 /s", dsdt, 4.7486e-8, rtol=1e-3)
    print(f"  main: SI={st['si']:+.9f} net={st['net']:.6e} "
          f"final scale={main_arm['frames'][-1]['cells'][0]['scale']:.8e}")

    # ---- k2-dominated arm: neutral pH, high CO2 activity -----------------
    k2_src = set_key(set_key(src, "pH", "8"), "co2Activity", "0.1")
    a2 = check_arm(exe, k2_src, "k2")
    s2 = a2["st"]
    check("k2 arm: k2 a_CO2 dominates", s2["t2"] > 0.9 * s2["rf"],
          f"terms {s2['t1']:.3e} {s2['t2']:.3e} {s2['t3']:.3e}")
    check("k2 arm: SI matches the main arm (brine + T unchanged)",
          abs(s2["si"] - st["si"]) < 1e-12, f"{s2['si']} vs {st['si']}")
    check("k2 arm: slower than the pH 4 arm", abs(s2["net"]) < abs(st["net"]),
          f"{s2['net']:.3e} vs {st['net']:.3e}")

    # ---- k3-dominated arm: neutral pH, trace CO2 -------------------------
    k3_src = set_key(set_key(src, "pH", "8"), "co2Activity", "1e-7")
    a3 = check_arm(exe, k3_src, "k3")
    s3 = a3["st"]
    check("k3 arm: k3 a_H2O dominates", s3["t3"] > 0.9 * s3["rf"],
          f"terms {s3['t1']:.3e} {s3['t2']:.3e} {s3['t3']:.3e}")

    # ---- 25 C k3 branch switch: 298.15 uses the low branch --------------
    hi_src = set_key(src, "temperature", "298.16")
    ahi = check_arm(exe, hi_src, "T25High")
    s_hi = ahi["st"]
    k3_low = 10.0 ** (-5.86 - 317.0 / 298.15)
    k3_high = 10.0 ** (-1.1 - 1737.0 / 298.16)
    check("main (298.15 K) uses the low k3 branch",
          abs(st["k3"] - k3_low) / k3_low < 1e-9, f"{st['k3']:.9e}")
    check("298.16 K uses the high k3 branch",
          abs(s_hi["k3"] - k3_high) / k3_high < 1e-9, f"{s_hi['k3']:.9e}")
    check("25 C branch switch is a small downward step (~0.58 %)",
          0.990 < k3_high / k3_low < 0.998, f"{k3_high / k3_low:.6f}")

    # ---- temperature endpoints 5 C and 60 C ------------------------------
    t5_src = set_key(src, "temperature", "278.15")
    a5 = check_arm(exe, t5_src, "T5C")
    t60_src = set_key(src, "temperature", "333.15")
    a60 = check_arm(exe, t60_src, "T60C")
    check("T5C: Ksp rises and SI falls at 5 C",
          a5["st"]["K"] > K25 and a5["st"]["si"] < st["si"],
          f"K={a5['st']['K']:.4e} SI={a5['st']['si']:+.6f}")
    check("T60C: Ksp falls and SI rises at 60 C",
          a60["st"]["K"] < K25 and a60["st"]["si"] > st["si"],
          f"K={a60['st']['K']:.4e} SI={a60['st']['si']:+.6f}")
    check("T60C: high-temperature k3 branch is larger than at 25 C",
          a60["st"]["k3"] > st["k3"], f"{a60['st']['k3']:.4e}")

    # ---- dissolution arm: undersaturated brine, small initial deposit ----
    dis_src = set_key(set_key(src, "calciumActivity", "1e-6"),
                      "initial", "1e-6")
    dis = check_arm(exe, dis_src, "dissolve")
    sd = dis["st"]
    check("dissolve: SI < 0 and net rate positive",
          sd["si"] < 0.0 and sd["net"] > 0.0,
          f"SI={sd['si']:.6f} net={sd['net']:.4e}")
    check("dissolve: deposit decreases monotonically",
          dis["want"][1] < dis["want"][0]
          and all(dis["want"][n + 1] <= dis["want"][n]
                  for n in range(len(dis["want"]) - 1)), "monotonic")
    check("dissolve: clamps at zero within the run",
          dis["frames"][-1]["cells"][0]["scale"] == 0.0,
          f"{dis['frames'][-1]['cells'][0]['scale']:.3e}")

    # ---- exact equilibrium arm: IAP == Ksp(298.15) -> net rate zero -----
    eq_src = set_key(src, "carbonateActivity", repr(K25 / p["aCa"]))
    eq = check_arm(exe, eq_src, "equilibrium")
    check("equilibrium: |SI| < 1e-12", abs(eq["st"]["si"]) < 1e-12,
          f"SI={eq['st']['si']:.3e}")
    check("equilibrium: deposit stays at the initial value",
          abs(eq["frames"][-1]["cells"][0]["scale"]) < 1e-15,
          f"{eq['frames'][-1]['cells'][0]['scale']:.3e}")

    # ---- clamp arm: z_s small -> saturates at the declared capacity -----
    clamp_src = set_key(src, "scaleFraction", "1e-7")
    cl = check_arm(exe, clamp_src, "clamp")
    near("clamp: final deposit saturates at z_s",
         cl["frames"][-1]["cells"][0]["scale"], 1e-7, rtol=1e-10)
    check("clamp: saturation happens before the last frame",
          cl["frames"][-2]["cells"][0]["scale"] == 1e-7, "not saturated")

    # ---- areaFactor and molarVolume proportionality ----------------------
    af_src = set_key(src, "areaFactor", "2")
    af = check_arm(exe, af_src, "area2")
    near("area2: final deposit doubles",
         af["frames"][-1]["cells"][0]["scale"],
         2.0 * main_arm["frames"][-1]["cells"][0]["scale"], rtol=1e-9)
    near("area2: SI and rate unchanged (area does not enter SI or r_f)",
         af["frames"][-1]["cells"][0]["scaleRate"], st["net"], rtol=1e-11)
    vm_src = set_key(src, "molarVolume", "7.386e-5")
    vm = check_arm(exe, vm_src, "mvol2")
    near("mvol2: final deposit doubles",
         vm["frames"][-1]["cells"][0]["scale"],
         2.0 * main_arm["frames"][-1]["cells"][0]["scale"], rtol=1e-9)

    # ---- declared-model gating twin: old 5.99 path, no new tokens --------
    decl = re.sub(r"\bmodel\s+pwp\s*;", "model declared;", src, count=1)
    decl = re.sub(r"^\s*(pH|co2Activity|waterActivity|areaFactor|"
                  r"molarVolume)\s+[^;]+;\s*$\n?", "", decl, flags=re.M)
    decl = decl.replace(
        "scaleFraction 0.2;",
        "solubilityProduct 3.311e-9;\n    scaleFraction 0.2;\n"
        "    growthRate 0.05;\n    dissolutionRate 0.05;")
    d_frames = run_text_frames(exe, decl)
    check("declared twin: no scaleSI/scaleRate tokens",
          all("scaleSI" not in f["cells"][i]
              and "scaleRate" not in f["cells"][i]
              for f in d_frames for i in range(p["nsec"])), "token leaked")
    omega_d = p["aCa"] * p["aCo"] / 3.311e-9
    s_eq = p["zs"] * min(max(omega_d - 1.0, 0.0), 1.0)
    w = 0.0
    worstD = 0.0
    for n in range(1, len(d_frames)):
        w = min(max((w / p["dt"] + 0.05 * s_eq) / (1.0 / p["dt"] + 0.05),
                    0.0), p["zs"])
        worstD = max(worstD, abs(d_frames[n]["cells"][0]["scale"] - w))
    check("declared twin: 5.99 relaxation reproduced (1e-9)",
          worstD < 1e-9, f"worst {worstD:.3e}")

    # ---- loud rejections --------------------------------------------------
    run_text(exe, set_scale_key(src, "model", "bogus", word=True),
             "unknown model word", "scale model must be declared or pwp")
    run_text(exe, src.replace("    pH 4;\n", ""),
             "missing pH", "needs pH")
    run_text(exe, src.replace("    co2Activity 1e-5;\n", ""),
             "missing co2Activity", "needs co2Activity")
    run_text(exe, set_key(src, "pH", "-1"),
             "pH below 0", "pH must lie in [0, 14]")
    run_text(exe, set_key(src, "pH", "15"),
             "pH above 14", "pH must lie in [0, 14]")
    run_text(exe, set_key(src, "co2Activity", "-1e-5"),
             "negative co2Activity", "negative scale pwp co2Activity")
    run_text(exe, set_key(src, "waterActivity", "-1"),
             "negative waterActivity", "negative scale pwp waterActivity")
    run_text(exe, set_key(src, "calciumActivity", "0"),
             "zero calciumActivity", "positive calciumActivity")
    run_text(exe, set_key(src, "carbonateActivity", "0"),
             "zero carbonateActivity", "positive calciumActivity")
    run_text(exe, set_key(src, "scaleFraction", "0"),
             "zero scaleFraction", "positive scaleFraction")
    run_text(exe, set_key(src, "areaFactor", "0"),
             "zero areaFactor", "positive areaFactor")
    run_text(exe, set_key(src, "molarVolume", "0"),
             "zero molarVolume", "positive molarVolume")
    run_text(exe, src.replace("    pH 4;\n",
                              "    solubilityProduct 3.311e-9;\n    pH 4;\n"),
             "solubilityProduct declared under pwp",
             "remove solubilityProduct")
    run_text(exe, src.replace("    pH 4;\n",
                              "    growthRate 0.05;\n    pH 4;\n"),
             "growthRate declared under pwp",
             "remove growthRate/dissolutionRate")
    run_text(exe, src.replace("    pH 4;\n", "    ph 4;\n"),
             "unknown key typo ph", "unknown key")
    run_text(exe, set_key(src, "temperature", "278.14"),
             "temperature below 5 C", "outside the Plummer-Wigley-Parkhurst")
    run_text(exe, set_key(src, "temperature", "333.16"),
             "temperature above 60 C", "outside the Plummer-Wigley-Parkhurst")

    if FAILS:
        print("\n".join("FAIL: " + m for m in FAILS))
        raise SystemExit(f"{len(FAILS)} calcite kinetics check(s) failed")
    print(f"calciteKinetics: {NCHECK} checks, "
          f"{len(main_arm['frames'])} frames x {p['nsec']} cells, "
          f"SI {st['si']:+.9f}, final scale "
          f"{main_arm['frames'][-1]['cells'][0]['scale']:.8e} - all checks "
          f"passed")


def run_text_frames(exe, text):
    fd, p = tempfile.mkstemp(suffix=".dict", prefix="cf_5_515_arm_")
    os.write(fd, text.encode())
    os.close(fd)
    try:
        return run(exe, p)
    finally:
        os.remove(p)


if __name__ == "__main__":
    main()
