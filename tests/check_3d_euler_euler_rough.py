#!/usr/bin/env python3
"""Verify 5.581 EEROUGH: sand-grain rough-wall k-epsilon wall function.

usage: check_3d_euler_euler_rough.py <chflow-3d-euler-euler> <rough_case.dict>

Pure stdlib.  Recomputes the 5.580 mixture quantities and the rough log law
  rough(u) = 1 + Cs ks u/nu
  uLogMin  = (yPlusLam nu/y)/kappa * ln(E yPlusLam / (1+Cs ks yPlusLam/y))
  U_t <= uLogMin -> u_tau = sqrt(U_t nu/y)
  else              U_t = (u_tau/kappa) ln(E y u_tau/nu / (1+Cs ks u_tau/nu))
  k_w = u_tau^2/sqrt(Cmu), eps_w = u_tau^3/(kappa y), P_w = eps_w
with ks=0 reducing exactly to the smooth 5.580 formula.  Compares report/VTK
k,eps,nut,turbProd and the wallRoughness log.  Twins cover ks=0 explicit,
ks=0.1mm/1mm, Cs=0.25, viscous low velocity unaffected, zero velocity floors,
2-step continuation/checkpoint restart, roughness meta mismatch and refusals.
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
    mn = vec3(r"\bmin\s*\(([^)]*)\)", blk)
    mx = vec3(r"\bmax\s*\(([^)]*)\)", blk)
    cells = [int(v) for v in re.search(
        r"\bcells\s*\(([^)]*)\)", blk).group(1).split()]
    fluid = extract_block(txt, "fluid")
    turb = extract_block(txt, "turbulence")
    fields = extract_block(txt, "fields")
    run = extract_block(txt, "run")
    p = {
        "min": mn, "max": mx, "cells": cells,
        "rhoG": num1(r"\brhoG\s+(" + NUM + r")\s*;", fluid),
        "rhoL": num1(r"\brhoL\s+(" + NUM + r")\s*;", fluid),
        "muG": num1(r"\bmuG\s+(" + NUM + r")\s*;", fluid),
        "muL": num1(r"\bmuL\s+(" + NUM + r")\s*;", fluid),
        "alpha": num1(r"\balphaG0\s+(" + NUM + r")\s*;", fields),
        "UG": vec3(r"\bUG\s*\(([^)]*)\)", fields),
        "UL": vec3(r"\bUL\s*\(([^)]*)\)", fields),
        "dt": num1(r"\bdt\s+(" + NUM + r")\s*;", run),
        "steps": int(num1(r"\bsteps\s+(" + NUM + r")\s*;", run)),
        "Cmu": num1(r"\bCmu\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bCmu\s+" + NUM + r"\s*;", turb) else 0.09,
        "C2": num1(r"\bC2\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bC2\s+" + NUM + r"\s*;", turb) else 1.92,
        "k0": num1(r"\bk0\s+(" + NUM + r")\s*;", turb),
        "eps0": num1(r"\beps0\s+(" + NUM + r")\s*;", turb),
        "kappa": num1(r"\bkappa\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bkappa\s+" + NUM + r"\s*;", turb) else 0.41,
        "E": num1(r"\bE\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bE\s+" + NUM + r"\s*;", turb) else 9.0,
        "yPlusLam": num1(r"\byPlusLam\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\byPlusLam\s+" + NUM + r"\s*;", turb) else 11.225,
        "ks": num1(r"\broughnessHeight\s+(" + NUM + r")\s*;", turb)
              if re.search(r"\broughnessHeight\s+" + NUM + r"\s*;", turb)
              else 0.0,
        "Cs": num1(r"\broughnessConstant\s+(" + NUM + r")\s*;", turb)
              if re.search(r"\broughnessConstant\s+" + NUM + r"\s*;", turb)
              else 0.5,
    }
    m = re.search(r"\bwallFunction\s+(\w+)\s*;", turb)
    p["wallFunction"] = (m.group(1) == "true") if m else False
    return p


def rough_state(p):
    a = p["alpha"]
    rhoM = a * p["rhoG"] + (1 - a) * p["rhoL"]
    muM = a * p["muG"] + (1 - a) * p["muL"]
    nu = muM / rhoM
    uM = [(a * p["rhoG"] * p["UG"][k]
           + (1 - a) * p["rhoL"] * p["UL"][k]) / rhoM for k in range(3)]
    y = 0.5 * (p["max"][1] - p["min"][1]) / p["cells"][1]
    Ut = math.sqrt(uM[0] ** 2 + uM[2] ** 2)
    if Ut <= 0.0:
        return {"uTau": 0.0, "k": 1e-30, "eps": 1e-30, "prod": 0.0,
                "nu": nu, "y": y, "branch": "floor"}
    kappa, E, ypl = p["kappa"], p["E"], p["yPlusLam"]
    ks, Cs = p["ks"], p["Cs"]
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
    kw = uTau * uTau / math.sqrt(p["Cmu"])
    ew = uTau ** 3 / (kappa * y)
    return {"uTau": uTau, "k": max(kw, 1e-30), "eps": max(ew, 1e-30),
            "prod": max(ew, 0.0), "nu": nu, "y": y, "branch": branch,
            "ksPlus": ks * uTau / nu}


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
    for name in ("k", "epsilon"):
        m = re.search(r'<DataArray[^>]*Name="' + name
                      + r'"[^>]*>(.*?)</DataArray>', txt, re.S)
        out[name] = [float(v) for v in m.group(1).split()] if m else None
    return out


def run_text(work, label, text):
    d = os.path.join(work, label)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as fh:
        fh.write(text)
    proc = subprocess.run([EXE, "case.dict"], cwd=d, capture_output=True, text=True)
    return proc, proc.stdout + proc.stderr, d


def verify_arm(work, label, txt):
    p = parse_case(txt)
    proc, out, d = run_text(work, label, txt)
    check(label + " runs", proc.returncode == 0, out[-500:])
    if proc.returncode != 0:
        return None
    reps = parse_reports(out)
    t1 = p["dt"]
    check(label + " has t0", 0.0 in reps)
    check(label + " has t1", t1 in reps)
    vt = vtk_arrays(os.path.join(d, "out_euler_wallfunc.vtu"))
    w = rough_state(p)
    if t1 in reps:
        r = reps[t1]
        close(label + " report k", r.get("k", -1), w["k"], 1e-8, 1e-13)
        close(label + " report eps", r.get("eps", -1), w["eps"], 1e-8, 1e-13)
        close(label + " report nut", r.get("nut", -1),
              p["Cmu"] * w["k"] * w["k"] / w["eps"], 1e-7, 1e-14)
        close(label + " report turbProd", r.get("turbProd", -1),
              w["prod"], 1e-8, 1e-13)
    if vt.get("k") is not None:
        close(label + " VTK k", vt["k"][0], w["k"], 1e-8, 1e-13)
        close(label + " VTK eps", vt["epsilon"][0], w["eps"], 1e-8, 1e-13)
    check(label + " wallFunction log",
          "eulerEuler: turbulence wallFunction true kappa" in out)
    if p["ks"] > 0.0:
        # match both ks and Cs numbers
        m = re.search(r"turbulence wallRoughness height (" + NUM
                      + r") constant (" + NUM + r")", out)
        check(label + " wallRoughness log", m is not None)
        if m:
            close(label + " log ks", float(m.group(1)), p["ks"])
            close(label + " log Cs", float(m.group(2)), p["Cs"])
    else:
        check(label + " no wallRoughness log for smooth",
              "turbulence wallRoughness" not in out)
    return {"p": p, "reps": reps, "out": out, "dir": d, "vtk": vt, "w": w}


def reject(work, label, txt, needle):
    proc, out, _ = run_text(work, "rej", txt)
    check("reject " + label, proc.returncode != 0 and needle in out,
          "rc=%d out=%s" % (proc.returncode, out.strip()[-240:]))


def set_steps(txt, n):
    return re.sub(r"(run\s*\{\s*steps\s+)\d+\s*;",
                  r"\g<1>" + str(n) + ";", txt, count=1)


def main():
    base_txt = strip_comments(open(CASE).read())
    with tempfile.TemporaryDirectory(prefix="eeRough_") as work:
        base = verify_arm(work, "base", base_txt)
        if not base:
            raise SystemExit("base arm failed")
        p = base["p"]
        w = base["w"]
        check("base ks > 0", p["ks"] > 0.0)
        check("base log branch", w["branch"] == "log", w["branch"])

        # smooth explicit ks=0 twin
        smooth_txt = base_txt.replace("roughnessHeight 0.0005;",
                                      "roughnessHeight 0;", 1)
        sa = verify_arm(work, "smooth_explicit", smooth_txt)
        if sa:
            check("smooth has larger k than rough",
                  base["vtk"]["k"][0] > sa["vtk"]["k"][0])
            close("smooth uTau", sa["w"]["uTau"], 0.3919740393399396,
                  1e-8, 1e-12)
        # remove roughness keys entirely: same smooth result (byte-equal VTK)
        smooth_abs = base_txt.replace("    roughnessHeight 0.0005;\n", "", 1)
        smooth_abs = smooth_abs.replace("    roughnessConstant 0.5;\n", "", 1)
        proc_s, out_s, d_s = run_text(work, "smooth_absent", smooth_abs)
        check("smooth_absent runs", proc_s.returncode == 0, out_s[-400:])
        if proc_s.returncode == 0 and sa:
            check("smooth ks=0 equals absent reports",
                  sa["reps"] == parse_reports(out_s))
            vs = vtk_arrays(os.path.join(d_s, "out_euler_wallfunc.vtu"))
            close("smooth absent k", vs["k"][0], sa["vtk"]["k"][0], 1e-12, 1e-16)
            close("smooth absent eps", vs["epsilon"][0],
                  sa["vtk"]["epsilon"][0], 1e-12, 1e-16)

        # ks 0.1 mm and 1 mm: more roughness raises u_tau, k and eps
        a1 = verify_arm(work, "ks01", base_txt.replace(
            "roughnessHeight 0.0005;", "roughnessHeight 0.0001;", 1))
        a2 = verify_arm(work, "ks1", base_txt.replace(
            "roughnessHeight 0.0005;", "roughnessHeight 0.001;", 1))
        if a1 and a2:
            check("monotone uTau in ks",
                  a1["w"]["uTau"] < w["uTau"] < a2["w"]["uTau"],
                  "%.12g %.12g %.12g" % (a1["w"]["uTau"], w["uTau"],
                                         a2["w"]["uTau"]))
            check("ks01 k lower", a1["vtk"]["k"][0] < base["vtk"]["k"][0])
            check("ks1 k higher", a2["vtk"]["k"][0] > base["vtk"]["k"][0])

        # Cs 0.25 half roughness constant: less shift -> lower u_tau and k
        ca = verify_arm(work, "Cs025", base_txt.replace(
            "roughnessConstant 0.5;", "roughnessConstant 0.25;", 1))
        if ca:
            check("Cs025 lowers uTau", ca["w"]["uTau"] < w["uTau"],
                  "%.12g vs %.12g" % (ca["w"]["uTau"], w["uTau"]))
            close("Cs025 matches rough replay", ca["vtk"]["k"][0],
                  ca["w"]["k"], 1e-8, 1e-13)

        # low velocity with roughness: still viscous branch, rough law unused
        low = base_txt.replace("UG (10 0 0);", "UG (0.01 0 0);", 1)
        low = low.replace("UL (10 0 0);", "UL (0.01 0 0);", 1)
        la = verify_arm(work, "viscous", low)
        if la:
            check("viscous branch", la["w"]["branch"] == "viscous")
            close("viscous k", la["vtk"]["k"][0], 3.3706368238742323e-06,
                  1e-8, 1e-13)
            close("viscous eps", la["vtk"]["epsilon"][0],
                  2.480081581311219e-07, 1e-8, 1e-13)

        # zero velocity: floors and zero production regardless of ks
        zero = base_txt.replace("UG (10 0 0);", "UG (0 0 0);", 1)
        zero = zero.replace("UL (10 0 0);", "UL (0 0 0);", 1)
        za = verify_arm(work, "zero_u", zero)
        if za:
            close("zero k", za["vtk"]["k"][0], 1e-30, 0, 1e-35)
            close("zero eps", za["vtk"]["epsilon"][0], 1e-30, 0, 1e-35)
            close("zero prod", za["reps"][p["dt"]].get("turbProd", -1),
                  0.0, 0, 1e-35)

        # 2-step continuation and checkpoint restart + roughness meta mismatch
        two = set_steps(base_txt, 2)
        cp_cont = two + '\ncheckpoint\n{\n    prefix "cp";\n    every 1;\n}\n'
        proc2, out2, d2 = run_text(work, "cp_cont", cp_cont)
        check("cp_cont runs", proc2.returncode == 0, out2[-400:])
        cp_file = os.path.join(d2, "cp_000001.chk")
        if proc2.returncode == 0 and os.path.exists(cp_file):
            rr2 = parse_reports(out2)
            t2 = 2 * p["dt"]
            check("cp_cont has t2", t2 in rr2, str(sorted(rr2)))
            if t2 in rr2:
                close("2step k stays rough wall", rr2[t2].get("k", -1),
                      w["k"], 1e-8, 1e-13)
                close("2step eps stays rough wall", rr2[t2].get("eps", -1),
                      w["eps"], 1e-8, 1e-13)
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
                rr = parse_reports(out3)
                check("cp_resume t2", t2 in rr)
                if t2 in rr and t2 in rr2:
                    for key in ("k", "eps", "nut", "turbProd"):
                        close("cp_resume " + key, rr[t2].get(key, -999),
                              rr2[t2].get(key, 0), 1e-9, 1e-12)
            # same checkpoint with different ks -> roughness meta mismatch
            changed = resume.replace("roughnessHeight 0.0005;",
                                     "roughnessHeight 0.0001;", 1)
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(changed)
            proc4 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out4 = proc4.stdout + proc4.stderr
            check("cp roughness mismatch refused",
                  proc4.returncode != 0
                  and "turbulenceWallRoughness mismatch" in out4,
                  out4[-200:])

        # refusals
        reject(work, "negative roughnessHeight",
               base_txt.replace("roughnessHeight 0.0005;",
                                "roughnessHeight -0.0005;", 1),
               "roughnessHeight must be finite and nonnegative")
        reject(work, "negative roughnessConstant",
               base_txt.replace("roughnessConstant 0.5;",
                                "roughnessConstant -0.5;", 1),
               "roughnessConstant must be finite and nonnegative")
        nowall = base_txt.replace("    wallFunction true;\n", "", 1)
        nowall = nowall.replace("    kappa  0.41;\n", "", 1)
        nowall = nowall.replace("    E      9.0;\n", "", 1)
        nowall = nowall.replace("    yPlusLam 11.225;\n", "", 1)
        reject(work, "roughness without wallFunction", nowall,
               "roughnessHeight/roughnessConstant need wallFunction true")
        reject(work, "unknown turbulence key",
               base_txt.replace("roughnessHeight 0.0005;",
                                "roughnessHeight 0.0005;\n    bogus 1;", 1),
               "turbulence: unknown key 'bogus'")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
