#!/usr/bin/env python3
"""Verify 5.582 EEWALLSHEAR: Euler-Euler momentum wall shear.

usage: check_3d_euler_euler_shear.py <chflow-3d-euler-euler> <shear_case.dict>

Pure stdlib.  Replays the 5.581 rough-wall u_tau and the wall shear force
  F_wall = -rho_m u_tau^2 (A_wall/V) t_hat
split by phase mass share w_k = alpha_k rho_k/rho_m, so both pressure-free
velocities shift by dt*F_wall/rho_m = -dt*u_tau^2*(A/V)*t_hat, then replays
the coupled drag pair for the unequal-velocity arm.  Twins cover smooth vs
rough, wallShear false vs absent, low-speed viscous branch, zero speed,
alpha=0.8 mass-share invariance, diagonal tangential vector, unequal phase
velocities + drag, 2-step continuation/checkpoint restart, wallShear meta
mismatch and malformed declarations.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-8, atol=1e-13):
    check(name, abs(got - want) <= atol + rtol * abs(want),
          "got %.12g want %.12g" % (got, want))


def strip_comments(txt):
    return "\n".join(re.sub(r"//.*", "", line) for line in txt.splitlines())


def extract_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    depth, i = 1, m.end()
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    return txt[m.end():i - 1]


def num1(pat, txt, what="number"):
    m = re.search(pat, txt)
    if not m:
        raise SystemExit("cannot read %s matching %r" % (what, pat))
    return float(m.group(1))


def vec3(pat, txt, what="vector"):
    m = re.search(pat, txt)
    if not m:
        raise SystemExit("cannot read %s matching %r" % (what, pat))
    return [float(v) for v in m.group(1).split()]


def parse_case(txt):
    txt = strip_comments(txt)
    blk = extract_block(txt, "block")
    fluid = extract_block(txt, "fluid")
    drag = extract_block(txt, "drag")
    turb = extract_block(txt, "turbulence")
    fields = extract_block(txt, "fields")
    run = extract_block(txt, "run")
    p = {
        "min": vec3(r"\bmin\s*\(([^)]*)\)", blk),
        "max": vec3(r"\bmax\s*\(([^)]*)\)", blk),
        "cells": [int(v) for v in re.search(
            r"\bcells\s*\(([^)]*)\)", blk).group(1).split()],
        "rhoG": num1(r"\brhoG\s+(" + NUM + r")\s*;", fluid),
        "rhoL": num1(r"\brhoL\s+(" + NUM + r")\s*;", fluid),
        "muG": num1(r"\bmuG\s+(" + NUM + r")\s*;", fluid),
        "muL": num1(r"\bmuL\s+(" + NUM + r")\s*;", fluid),
        "beta": num1(r"\bbeta\s+(" + NUM + r")\s*;", drag),
        "alpha": num1(r"\balphaG0\s+(" + NUM + r")\s*;", fields),
        "UG": vec3(r"\bUG\s*\(([^)]*)\)", fields),
        "UL": vec3(r"\bUL\s*\(([^)]*)\)", fields),
        "dt": num1(r"\bdt\s+(" + NUM + r")\s*;", run),
        "Cmu": num1(r"\bCmu\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bCmu\s+" + NUM + r"\s*;", turb) else 0.09,
        "kappa": num1(r"\bkappa\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bkappa\s+" + NUM + r"\s*;", turb) else 0.41,
        "E": num1(r"\bE\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bE\s+" + NUM + r"\s*;", turb) else 9.0,
        "yPlusLam": num1(r"\byPlusLam\s+(" + NUM + r")\s*;", turb)
                    if re.search(r"\byPlusLam\s+" + NUM + r"\s*;", turb)
                    else 11.225,
        "ks": num1(r"\broughnessHeight\s+(" + NUM + r")\s*;", turb)
              if re.search(r"\broughnessHeight\s+" + NUM + r"\s*;", turb)
              else 0.0,
        "Cs": num1(r"\broughnessConstant\s+(" + NUM + r")\s*;", turb)
              if re.search(r"\broughnessConstant\s+" + NUM + r"\s*;", turb)
              else 0.5,
    }
    m = re.search(r"\bwallFunction\s+(\w+)\s*;", turb)
    p["wallFunction"] = (m.group(1) == "true") if m else False
    m = re.search(r"\bwallShear\s+(\w+)\s*;", turb)
    p["wallShear"] = (m.group(1) == "true") if m else False
    return p


def wall_state(p):
    """Step-start rough wall u_tau, t_hat and shear shift."""
    a = p["alpha"]
    rhoM = a * p["rhoG"] + (1 - a) * p["rhoL"]
    muM = a * p["muG"] + (1 - a) * p["muL"]
    nu = muM / rhoM
    uM = [(a * p["rhoG"] * p["UG"][k]
           + (1 - a) * p["rhoL"] * p["UL"][k]) / rhoM for k in range(3)]
    y = 0.5 * (p["max"][1] - p["min"][1]) / p["cells"][1]
    Ut = math.sqrt(uM[0] ** 2 + uM[2] ** 2)  # bottom wall ymin, tangent xz
    area = (p["max"][0] - p["min"][0]) * (p["max"][2] - p["min"][2])
    vol = area * (p["max"][1] - p["min"][1])
    areaVol = area / vol
    if Ut <= 0.0:
        return {"uTau": 0.0, "Ut": 0.0, "shift": [0.0, 0.0, 0.0],
                "areaVol": areaVol, "nu": nu, "y": y, "rhoM": rhoM,
                "branch": "zero"}
    kappa, E, ypl, ks, Cs = (p["kappa"], p["E"], p["yPlusLam"],
                             p["ks"], p["Cs"])
    uLam = ypl * nu / y
    uLogMin = (uLam / kappa) * math.log(
        E * ypl / (1.0 + Cs * ks * uLam / nu))
    if Ut <= uLogMin:
        uTau = math.sqrt(Ut * nu / y)
        branch = "viscous"
    else:
        def g(u):
            return (u / kappa) * math.log(
                E * y * u / nu / (1.0 + Cs * ks * u / nu)) - Ut
        lo = uLam
        hi = max(2.0 * lo, math.sqrt(Ut * nu / y))
        while g(hi) <= 0.0 and hi < 1e12:
            hi *= 2.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if g(mid) > 0.0:
                hi = mid
            else:
                lo = mid
        uTau = 0.5 * (lo + hi)
        branch = "log"
    fac = -p["dt"] * uTau * uTau * areaVol / Ut
    if p["wallShear"]:
        shift = [fac * uM[0], 0.0, fac * uM[2]]
    else:
        shift = [0.0, 0.0, 0.0]
    kw = uTau * uTau / math.sqrt(p["Cmu"])
    ew = uTau ** 3 / (kappa * y)
    return {"uTau": uTau, "Ut": Ut, "shift": shift, "areaVol": areaVol,
            "nu": nu, "y": y, "rhoM": rhoM, "branch": branch,
            "k": max(kw, 1e-30), "eps": max(ew, 1e-30)}


def drag_pair(p, hG, hL, gradP=(0.0, 0.0, 0.0)):
    """Exact single-cell applyDragPair with gradP (default zero)."""
    a = p["alpha"]
    respG = p["dt"] / (a * p["rhoG"])
    respL = p["dt"] / ((1 - a) * p["rhoL"])
    dragG = p["beta"] * respG
    dragL = p["beta"] * respL
    denom = 1.0 + dragG + dragL
    pG = p["dt"] / p["rhoG"]
    pL = p["dt"] / p["rhoL"]
    gR = [hG[k] - pG * gradP[k] for k in range(3)]
    lR = [hL[k] - pL * gradP[k] for k in range(3)]
    UG = [((1 + dragL) * gR[k] + dragG * lR[k]) / denom for k in range(3)]
    UL = [(dragL * gR[k] + (1 + dragG) * lR[k]) / denom for k in range(3)]
    return UG, UL


def parse_reports(out):
    reps = {}
    for line in out.splitlines():
        if not line.startswith("EE "):
            continue
        parts = line.split()
        d = {}
        for i in range(2, len(parts) - 1, 2):
            try:
                d[parts[i]] = float(parts[i + 1])
            except ValueError:
                pass
        reps[float(parts[1])] = d
    return reps


def vtk_arrays(path):
    if not os.path.exists(path):
        return {}
    txt = open(path).read()
    out = {}
    for name in ("k", "epsilon", "p", "UG", "UL"):
        m = re.search(r'<DataArray[^>]*Name="' + name
                      + r'"[^>]*>(.*?)</DataArray>', txt, re.S)
        out[name] = [float(v) for v in m.group(1).split()] if m else None
    return out


def run_text(work, label, text):
    d = os.path.join(work, label)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as fh:
        fh.write(text)
    proc = subprocess.run([EXE, "case.dict"], cwd=d,
                          capture_output=True, text=True)
    return proc, proc.stdout + proc.stderr, d


def verify_arm(work, label, txt, expect_shear=None):
    p = parse_case(txt)
    if expect_shear is None:
        expect_shear = p["wallShear"]
    proc, out, d = run_text(work, label, txt)
    check(label + " runs", proc.returncode == 0, out[-500:])
    if proc.returncode != 0:
        return None
    vt = vtk_arrays(os.path.join(d, "out_euler_wallfunc.vtu"))
    w = wall_state(p)
    # expected velocities after the implicit momentum response + drag pair
    # (single cell with p=0 / zero gradP on this deck)
    hG = [p["UG"][k] + w["shift"][k] for k in range(3)]
    hL = [p["UL"][k] + w["shift"][k] for k in range(3)]
    UG, UL = drag_pair(p, hG, hL)
    if expect_shear:
        check(label + " wallShear log",
              "eulerEuler: turbulence wallShear true" in out)
    else:
        check(label + " no wallShear log",
              "eulerEuler: turbulence wallShear" not in out)
    for k, name in enumerate(("x", "y", "z")):
        if vt.get("UG"):
            close(label + " UG" + name, vt["UG"][k], UG[k], 1e-8, 1e-12)
            close(label + " UL" + name, vt["UL"][k], UL[k], 1e-8, 1e-12)
    if vt.get("p"):
        close(label + " p stays 0", vt["p"][0], 0.0, 0, 1e-12)
    reps = parse_reports(out)
    t1 = p["dt"]
    if w["branch"] in ("log", "viscous"):
        if vt.get("k"):
            close(label + " k wall state", vt["k"][0], w["k"], 1e-8, 1e-13)
            close(label + " eps wall state", vt["epsilon"][0], w["eps"],
                  1e-8, 1e-13)
    else:
        if vt.get("k"):
            close(label + " zero k floor", vt["k"][0], 1e-30, 0, 1e-35)
            close(label + " zero eps floor", vt["epsilon"][0], 1e-30, 0, 1e-35)
    return {"p": p, "out": out, "dir": d, "vtk": vt, "w": w,
            "UG": UG, "UL": UL, "reps": reps, "t1": t1}


def reject(work, label, txt, needle):
    proc, out, _ = run_text(work, "rej", txt)
    check("reject " + label, proc.returncode != 0 and needle in out,
          "rc=%d out=%s" % (proc.returncode, out.strip()[-240:]))


def set_steps(txt, n):
    return re.sub(r"(run\s*\{\s*steps\s+)\d+\s*;",
                  r"\g<1>" + str(n) + ";", txt, count=1)


def main():
    base_txt = strip_comments(open(CASE).read())
    with tempfile.TemporaryDirectory(prefix="eeShear_") as work:
        base = verify_arm(work, "base", base_txt)
        if not base:
            raise SystemExit("base arm failed")
        p = base["p"]
        w = base["w"]
        check("base wallShear true", p["wallShear"])
        check("base rough log branch", w["branch"] == "log", w["branch"])
        close("base UG x", base["VTK"] if False else base["vtk"]["UG"][0],
              9.99756927492, 1e-9, 1e-11)
        close("base UL x", base["vtk"]["UL"][0], 9.99756927492, 1e-9, 1e-11)
        check("base phases stay equal", base["vtk"]["UG"] == base["vtk"]["UL"])

        # smooth wall shear: only wall-function u_tau changes
        smooth_txt = base_txt.replace("roughnessHeight 0.0005;",
                                      "roughnessHeight 0;", 1)
        sa = verify_arm(work, "smooth", smooth_txt)
        if sa:
            close("smooth uTau", sa["w"]["uTau"], 0.3919740393399396,
                  1e-8, 1e-12)
            check("rough shear larger drop",
                  base["UG"][0] < sa["UG"][0] < 10.0)
            close("smooth UG", sa["vtk"]["UG"][0], sa["UG"][0],
                  1e-8, 1e-12)

        # wallShear false explicit == absent wallShear (5.581 default path)
        off_txt = base_txt.replace("wallShear true;", "wallShear false;", 1)
        oa = verify_arm(work, "shear_false", off_txt, expect_shear=False)
        absent_txt = base_txt.replace("    wallShear true;\n", "", 1)
        proc_a, out_a, d_a = run_text(work, "shear_absent", absent_txt)
        check("shear_absent runs", proc_a.returncode == 0, out_a[-400:])
        if oa and proc_a.returncode == 0:
            va = vtk_arrays(os.path.join(d_a, "out_euler_wallfunc.vtu"))
            check("false equals absent UG/UL",
                  oa["vtk"]["UG"] == va["UG"]
                  and oa["vtk"]["UL"] == va["UL"])
            close("false leaves UG at 10", oa["vtk"]["UG"][0], 10.0,
                  1e-12, 1e-14)
            check("false equals absent reports",
                  oa["reps"] == parse_reports(out_a))

        # low-speed viscous branch still drags, with tiny shear shift
        low = base_txt.replace("UG (10 0 0);", "UG (0.01 0 0);", 1)
        low = low.replace("UL (10 0 0);", "UL (0.01 0 0);", 1)
        la = verify_arm(work, "viscous", low)
        if la:
            check("viscous branch", la["w"]["branch"] == "viscous",
                  la["w"]["branch"])
            check("viscous UG slightly below 0.01",
                  0.0099999 < la["vtk"]["UG"][0] < 0.01)

        # zero speed: zero shear, floors
        zero = base_txt.replace("UG (10 0 0);", "UG (0 0 0);", 1)
        zero = zero.replace("UL (10 0 0);", "UL (0 0 0);", 1)
        za = verify_arm(work, "zero_u", zero)
        if za:
            check("zero stays zero", za["vtk"]["UG"] == [0.0, 0.0, 0.0])

        # alpha=0.8 mass-share split: same mixture shift, phases stay equal
        a8 = base_txt.replace("alphaG0 0.4;", "alphaG0 0.8;", 1)
        aa = verify_arm(work, "alpha08", a8)
        if aa:
            # alpha changes the mixture wall u_tau, so the replay itself is
            # the anchor; the mass-share split must keep both phases equal.
            check("alpha08 phases stay equal",
                  aa["vtk"]["UG"] == aa["vtk"]["UL"])
            check("alpha08 decreases below 10",
                  9.99 < aa["vtk"]["UG"][0] < 10.0)

        # diagonal tangential vector: shear opposes U_t in xz, y stays 0
        diag = base_txt.replace("UG (10 0 0);", "UG (10 0 3);", 1)
        diag = diag.replace("UL (10 0 0);", "UL (10 0 3);", 1)
        da = verify_arm(work, "diag", diag)
        if da:
            check("diag reduces x and z, y stays 0",
                  da["vtk"]["UG"][0] < 10.0 and da["vtk"]["UG"][2] < 3.0
                  and abs(da["vtk"]["UG"][1]) < 1e-12)
            close("diag keeps direction ratio",
                  (10.0 - da["vtk"]["UG"][0]) * 3.0,
                  (3.0 - da["vtk"]["UG"][2]) * 10.0, 1e-8, 1e-11)

        # unequal phase velocities + drag pair replay
        uneq = base_txt.replace("UL (10 0 0);", "UL (8 0 0);", 1)
        ua = verify_arm(work, "unequal", uneq)
        if ua:
            check("unequal UG > UL after drag",
                  ua["vtk"]["UG"][0] > ua["vtk"]["UL"][0])
            close("unequal mixture momentum shift",
                  (p["alpha"] * p["rhoG"] * (ua["vtk"]["UG"][0] - 10.0)
                   + (1 - p["alpha"]) * p["rhoL"]
                   * (ua["vtk"]["UL"][0] - 8.0)),
                  ua["w"]["rhoM"] * ua["w"]["shift"][0], 1e-8, 1e-12)

        # 2-step continuation / checkpoint restart + wallShear meta mismatch
        two = set_steps(base_txt, 2)
        cp_cont = two + '\ncheckpoint\n{\n    prefix "cp";\n    every 1;\n}\n'
        proc2, out2, d2 = run_text(work, "cp_cont", cp_cont)
        check("cp_cont runs", proc2.returncode == 0, out2[-400:])
        cp_file = os.path.join(d2, "cp_000001.chk")
        if proc2.returncode == 0 and os.path.exists(cp_file):
            v2 = vtk_arrays(os.path.join(d2, "out_euler_wallfunc.vtu"))
            # second step also drags: U2 < U1 < 10
            check("2step monotone decay",
                  9.99 < v2["UG"][0] < base["vtk"]["UG"][0] < 10.0,
                  "%.12g %.12g" % (v2["UG"][0], base["vtk"]["UG"][0]))
            rd = os.path.join(work, "cp_resume")
            os.makedirs(rd, exist_ok=True)
            shutil.copy(cp_file, os.path.join(rd, "cp_000001.chk"))
            resume = two + '\ncheckpoint\n{\n    restartFrom "cp_000001.chk";\n}\n'
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(resume)
            proc3 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out3 = proc3.stdout + proc3.stderr
            check("cp_resume runs", proc3.returncode == 0, out3[-400:])
            if proc3.returncode == 0:
                r3 = parse_reports(out3)
                r2 = parse_reports(out2)
                t2 = 2 * p["dt"]
                for key in ("k", "eps", "nut", "turbProd"):
                    close("cp_resume " + key, r3[t2][key], r2[t2][key],
                          1e-9, 1e-12)
            changed = resume.replace("wallShear true;",
                                     "wallShear false;", 1)
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(changed)
            proc4 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out4 = proc4.stdout + proc4.stderr
            check("cp wallShear mismatch refused",
                  proc4.returncode != 0
                  and "turbulenceWallShear mismatch" in out4, out4[-200:])

        # rejections
        nowall = base_txt.replace("    wallFunction true;\n", "", 1)
        nowall = nowall.replace("    kappa  0.41;\n", "", 1)
        nowall = nowall.replace("    E      9.0;\n", "", 1)
        nowall = nowall.replace("    yPlusLam 11.225;\n", "", 1)
        nowall = nowall.replace("    roughnessHeight 0.0005;\n", "", 1)
        nowall = nowall.replace("    roughnessConstant 0.5;\n", "", 1)
        reject(work, "wallShear without wallFunction", nowall,
               "wallShear needs wallFunction true")
        reject(work, "wallShear not boolean",
               base_txt.replace("wallShear true;", "wallShear maybe;", 1),
               "wallShear must be true or false")
        reject(work, "unknown turbulence key",
               base_txt.replace("wallShear true;",
                                "wallShear true;\n    bogus 1;", 1),
               "turbulence: unknown key 'bogus'")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
