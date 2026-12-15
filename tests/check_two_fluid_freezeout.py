#!/usr/bin/env python3
"""5.474 (F3): generic freezeout / ice precipitation primitive, independently
re-derived (chflow-1d-twofluid).

The kernel's freezeoutStep runs per section on its own current temperature,
before thermalStep in each step, through the same three stages as the 5.96
wax precedence:
    1. solubility   x_sat(T) = exp[-(dHf/R)(1/T - 1/Tf)]
    2. supersaturation S = z / x_sat,  w_eq = max(0, z - x_sat)
    3. deposition   w_new = (w/dt + k w_eq)/(1/dt + k),  k = kg if z>xsat
                                                              else kd
clamped to [0, z]; precipitation releases latentHeat into thermalStep and
feedback yes switches d_eff = D sqrt(1 - w_total).

Usage: check_two_fluid_freezeout.py <exe> <case.dict>

Checks:
  1. per-frame, per-cell implicit-Euler recursion from the PREVIOUS frame's
     reported T and frz;
  2. reported frzSat = x_sat(T_prev) and frzSup = z/x_sat(T_prev);
  3. the two arms: warm cells (x_sat >= z) stay clean, cold cells deposit
     monotonically and approach the closed-form w_eq; the boundary is
     x_sat(T) = z at T* = 1/(1/Tf - R ln z / dHf), far below Tf;
  4. bounded frz in [0, z] every frame;
  5. the latent-heat twin raises the deposit-zone temperature while the
     latentHeat=0 case's temperatures are bit-identical to the no-block twin;
  6. the feedback twin reports d_eff = D sqrt(1 - frz) per cell while the
     warm cells keep d_eff = D;
  7. loud rejections for every malformed declaration.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

R = 8.314462618
FAILS = []


def check(name, cond, detail=""):
    if not cond:
        FAILS.append(f"{name} {detail}".strip())
        print(f"FAIL: {name} ({detail})")
    else:
        print(f"ok:   {name}")


def near(name, got, want, rtol, atol=0.0):
    check(name, abs(got - want) <= atol + rtol * abs(want),
          f"got {got:.12g} want {want:.12g}")


def tmp_path():
    fd, p = tempfile.mkstemp(suffix=".dict")
    os.close(fd)
    return p


def run_case(exe, path):
    r = subprocess.run([exe, path], capture_output=True, text=True,
                       timeout=120)
    if r.returncode != 0:
        raise RuntimeError("case failed: " + (r.stdout + r.stderr)[-400:])
    return r.stdout


def parse_case(path):
    src = open(path).read()
    fr = {}
    fb = re.search(r"\bfreezeout\s*\{(.*?)\n\}", src, re.S)
    if fb:
        for k in ("meltingTemperature", "fusionEnthalpy", "dissolvedFraction",
                  "growthRate", "dissolutionRate", "latentHeat", "initial"):
            m = re.search(r"\b" + k + r"\s+([-\d.eE+]+)\s*;", fb.group(1))
            if m:
                fr[k] = float(m.group(1))
    dt = float(re.search(r"\bdt\s+([-\d.eE+]+)\s*;", src).group(1))
    pb = re.search(r"\bpipe\s*\{(.*?)\n\}", src, re.S)
    length = float(re.search(r"\blength\s+([-\d.eE+]+)", pb.group(1)).group(1))
    diam = float(re.search(r"\bdiameter\s+([-\d.eE+]+)", pb.group(1)).group(1))
    nsec = int(float(re.search(r"\bsections\s+([-\d.eE+]+)",
                               pb.group(1)).group(1)))
    dx = length / nsec
    drops = [(i + 0.5) * dx for i in range(nsec)]
    tb = re.search(r"\bthermal\s*\{(.*?)\n\}", src, re.S)
    surface = float(re.search(r"\bsurfaceTemperature\s+([-\d.eE+]+)\s*;",
                              tb.group(1)).group(1))
    grad = float(re.search(r"\bgradient\s+([-\d.eE+]+)\s*;",
                           tb.group(1)).group(1))
    depth = float(re.search(r"\binletDepth\s+([-\d.eE+]+)\s*;",
                            tb.group(1)).group(1))
    return src, fr, dt, diam, (surface, grad, depth), drops, nsec


def parse_frames(out):
    frames, cur = [], None
    for line in out.splitlines():
        body = line.replace("[chflow] ", "")
        tok = body.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 2:
            cur = {"t": float(tok[1]), "cells": {}}
            frames.append(cur)
        elif tok[0] == "cell" and cur is not None:
            i = int(tok[1])
            d = {}
            for j in range(2, len(tok) - 1):
                if tok[j] in ("T", "frz", "frzSat", "frzSup", "dEff"):
                    d[tok[j]] = float(tok[j + 1])
            cur["cells"][i] = d
    return frames


def xsat(T, Tf, dHf):
    return math.exp(-(dHf / R) * (1.0 / T - 1.0 / Tf))


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    exe, case = sys.argv[1:3]
    src, fr, dt, D, wall, drops, nsec = parse_case(case)
    Tf = fr["meltingTemperature"]
    dHf = fr["fusionEnthalpy"]
    z = fr["dissolvedFraction"]
    kg = fr["growthRate"]
    kd = fr["dissolutionRate"]
    check("freezeout case parsed", bool(fr) and dt > 0 and Tf > 0
          and dHf > 0 and z > 0, str(fr))

    out = run_case(exe, case)
    check("declaration names itself", "twoFluid freezeout: meltingTemperature"
          in out)
    frames = parse_frames(out)
    check("all frames emitted", len(frames) >= 2, f"{len(frames)} frames")
    check("every frame has all cells",
          all(len(f["cells"]) == nsec for f in frames))
    check("every cell row carries frz/frzSat/frzSup",
          all(all(k in f["cells"][i]
                  for k in ("T", "frz", "frzSat", "frzSup"))
              for f in frames for i in range(nsec)))

    # ---- 1 & 2: implicit-Euler recursion from the previous frame's T ------
    worst_w = 0.0
    worst_xs = 0.0
    worst_sup = 0.0
    bounded = True
    for n in range(1, len(frames)):
        prev, now = frames[n - 1], frames[n]
        for i in range(nsec):
            T0 = prev["cells"][i]["T"]
            w0 = prev["cells"][i]["frz"]
            w1 = now["cells"][i]["frz"]
            xs = xsat(T0, Tf, dHf)
            drive = z - xs
            weq = max(drive, 0.0)
            k = kg if drive > 0 else kd
            pred = min(max((w0 / dt + k * weq) / (1.0 / dt + k), 0.0), z)
            worst_w = max(worst_w, abs(w1 - pred))
            worst_xs = max(worst_xs, abs(now["cells"][i]["frzSat"] - xs))
            sup = now["cells"][i]["frzSup"]
            worst_sup = max(worst_sup, abs(sup - z / xs) / (z / xs))
            if not (-1e-12 <= w1 <= z + 1e-12):
                bounded = False
    check("frz recursion reproduced (1e-9)", worst_w < 1e-9,
          f"worst {worst_w:.3e}")
    check("reported x_sat equals van't Hoff(T_prev) (1e-8)", worst_xs < 1e-8,
          f"worst {worst_xs:.3e}")
    check("reported supersaturation S = z/xsat (1e-7)", worst_sup < 1e-7,
          f"worst {worst_sup:.3e}")
    check("frz bounded in [0, z] every frame", bounded)

    # ---- 3: closed-form equilibrium, boundary and two arms ----------------
    last = frames[-1]
    surface, grad, depth = wall
    wallT = [surface + grad * (depth - d) for d in drops]
    warm, cold = [], []
    for i in range(nsec):
        T = last["cells"][i]["T"]
        xs = xsat(T, Tf, dHf)
        if xs >= z:
            warm.append(i)
            check(f"warm cell {i} stays clean",
                  abs(last["cells"][i]["frz"]) < 1e-10,
                  f"w={last['cells'][i]['frz']}")
            check(f"warm cell {i} undersaturated S<1",
                  last["cells"][i]["frzSup"] < 1.0)
        else:
            cold.append(i)
            check(f"cold cell {i} supersaturated S>1",
                  last["cells"][i]["frzSup"] > 1.0)
    check("both arms visited", len(warm) > 0 and len(cold) > 0,
          f"warm={len(warm)} cold={len(cold)}")

    Tstar = 1.0 / (1.0 / Tf - (R * math.log(z)) / dHf)
    check("freezeout boundary is xsat=z, not Tf", abs(Tstar - Tf) > 10.0,
          f"T*={Tstar:.3f} Tf={Tf}")
    # the boundary sits where the wall profile crosses T*
    for i in range(nsec):
        below = wallT[i] < Tstar
        check(f"cell {i} arm matches wall profile vs T*",
              below == (i in cold), f"Tw={wallT[i]:.3f} T*={Tstar:.3f}")

    for i in cold:
        seq = [f["cells"][i]["frz"] for f in frames]
        mono = all(seq[j + 1] >= seq[j] - 1e-12 for j in range(len(seq) - 1))
        check(f"cold cell {i} monotone deposit", mono)
        T = last["cells"][i]["T"]
        weq = max(z - xsat(T, Tf, dHf), 0.0)
        near(f"cold cell {i} reaches equilibrium", seq[-1], weq, 1e-3, 1e-6)

    worst_T = max(abs(last["cells"][i]["T"] - wallT[i])
                  for i in range(nsec))
    check("late temperature matches geothermal wall (1e-6)", worst_T < 1e-6,
          f"worst {worst_T:.3e}")

    # ---- 5: latent twin and no-block twin ----------------------------------
    base_dir = os.path.dirname(case)
    latent = parse_frames(run_case(exe,
                                   os.path.join(base_dir, "case_latent.dict")))
    nofrz = parse_frames(run_case(exe,
                                  os.path.join(base_dir, "case_nofrz.dict")))
    diffs = [abs(a["cells"][i]["T"] - b["cells"][i]["T"])
             for a, b in zip(frames, nofrz) for i in range(nsec)]
    check("no-freezeout twin temperature is bit-identical",
          max(diffs) == 0.0, f"max {max(diffs):.3e}")
    nofrz_out = run_case(exe, os.path.join(base_dir, "case_nofrz.dict"))
    check("no-freezeout twin prints no freezeout header or frz column",
          "twoFluid freezeout" not in nofrz_out and " frz " not in nofrz_out)
    check("base case prints no dEff column",
          " dEff " not in out and "dEff" not in out)
    rise = 0.0
    for a, b in zip(frames, latent):
        for i in cold:
            rise = max(rise, b["cells"][i]["T"] - a["cells"][i]["T"])
    check("latent heat raises deposit-zone temperature", rise > 0.1,
          f"max rise {rise:.4f} K")

    # ---- 6: feedback twin d_eff = D sqrt(1 - frz) --------------------------
    fb = parse_frames(run_case(
        exe, os.path.join(base_dir, "case_feedback.dict")))
    worst_de = 0.0
    worst_warm_de = 0.0
    for f in fb:
        for i in range(nsec):
            w = f["cells"][i]["frz"]
            de = f["cells"][i].get("dEff")
            if de is None:
                worst_de = float("inf")
                continue
            worst_de = max(worst_de, abs(de - D * math.sqrt(max(1.0 - w, 0.0))))
            if i in warm:
                worst_warm_de = max(worst_warm_de, abs(de - D))
    check("feedback dEff = D sqrt(1 - frz) (1e-9)", worst_de < 1e-9,
          f"worst {worst_de:.3e}")
    check("feedback warm cells keep dEff = D", worst_warm_de < 1e-12,
          f"worst {worst_warm_de:.3e}")

    # ---- 7: loud rejections ------------------------------------------------
    rejects = [
        ("non-positive meltingTemperature",
         src.replace("meltingTemperature 273.15", "meltingTemperature -1"),
         "positive meltingTemperature and fusionEnthalpy"),
        ("negative fusionEnthalpy",
         src.replace("fusionEnthalpy 6007", "fusionEnthalpy -1"),
         "positive meltingTemperature and fusionEnthalpy"),
        ("dissolvedFraction above 1",
         src.replace("dissolvedFraction 0.5", "dissolvedFraction 1.5"),
         "dissolvedFraction outside"),
        ("negative growthRate",
         src.replace("growthRate 0.01", "growthRate -0.01"),
         "negative freezeout rate"),
        ("initial above dissolvedFraction",
         src.replace("initial 0;", "initial 0.9;"),
         "initial freezeout fraction outside"),
        ("negative latentHeat",
         src.replace("latentHeat 0;", "latentHeat -1;"),
         "negative freezeout latentHeat"),
        ("negative depositRoughness",
         src.replace("initial 0;", "initial 0;\n    depositRoughness -1;"),
         "negative freezeout depositRoughness"),
        ("unknown key",
         src.replace("initial 0;", "initial 0;\n    bogus 1;"),
         "unknown key"),
        ("freezeout without thermal",
         re.sub(r"\nthermal\s*\{.*?\n\}\n", "\n", src, count=1, flags=re.S),
         "needs a thermal"),
    ]
    for what, txt, needle in rejects:
        p = tmp_path()
        with open(p, "w") as fh:
            fh.write(txt)
        rr = subprocess.run([exe, p], capture_output=True, text=True)
        os.remove(p)
        check("reject: " + what,
              rr.returncode != 0 and needle in (rr.stdout + rr.stderr),
              f"rc={rr.returncode}")

    if FAILS:
        print("\n".join("FAIL: " + m for m in FAILS))
        raise SystemExit(f"{len(FAILS)} freezeout check(s) failed")
    print(f"freezeout: {len(frames)} frames x {nsec} cells, {len(warm)} warm /"
          f" {len(cold)} cold, worst recursion {worst_w:.3e}, T*"
          f" {Tstar:.3f} K, latent rise {rise:.3f} K - all checks passed")


if __name__ == "__main__":
    main()
