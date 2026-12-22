#!/usr/bin/env python3
"""Verify 5.580 EEWALLFUNC: algebraic equilibrium k-epsilon wall function.

usage: check_3d_euler_euler_wallfunc.py <chflow-3d-euler-euler> <wallfunc_case.dict>

Pure stdlib.  On the 1x1x1 box the bottom wall y=0 is at distance y=H/2 from
the cell centre.  The checker recomputes the mixture properties
  rho_m = a rhoG + (1-a) rhoL, mu_m = a muG + (1-a) muL, nu_m = mu_m/rho_m,
  U_m = (a rhoG UG + (1-a) rhoL UL)/rho_m, U_t = |U_m - n(n.U_m)|
and the wall law:
  uLogMin = (yPlusLam nu/y)/kappa * ln(E yPlusLam)
  U_t <= uLogMin -> u_tau = sqrt(U_t nu / y)          (linear sublayer)
  else              U_t = (u_tau/kappa) ln(E y u_tau/nu) (log-law bisection)
  k_w = u_tau^2/sqrt(Cmu), eps_w = u_tau^3/(kappa y), P_w = eps_w
  U_t = 0 -> k=eps=1e-30, P=0
and compares report probe/VTK k,eps,nut,turbProd.  Twins cover kappa, E,
yPlusLam branch switch, viscous velocity, zero velocity floors, wallFunction
false/absent equality, a 1x2x1 box where the non-wall cell keeps the local
source update, 2-step continuation/checkpoint restart, transport meta
mismatch, and malformed blocks.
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


def read_file(path):
    with open(path) as fh:
        return fh.read()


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


def remove_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    i, depth = m.end(), 1
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    return txt[:m.start()] + txt[i:]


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
    mn = vec3(r"\bmin\s*\(([^)]*)\)", blk, "block min")
    mx = vec3(r"\bmax\s*\(([^)]*)\)", blk, "block max")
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
        "UG": vec3(r"\bUG\s*\(([^)]*)\)", fields, "fields UG"),
        "UL": vec3(r"\bUL\s*\(([^)]*)\)", fields, "fields UL"),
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
    }
    m = re.search(r"\bwallFunction\s+(\w+)\s*;", turb)
    p["wallFunction"] = (m.group(1) == "true") if m else False
    return p


def wall_state(p):
    a = p["alpha"]
    rhoM = a * p["rhoG"] + (1 - a) * p["rhoL"]
    muM = a * p["muG"] + (1 - a) * p["muL"]
    nu = muM / rhoM
    uM = [(a * p["rhoG"] * p["UG"][k]
           + (1 - a) * p["rhoL"] * p["UL"][k]) / rhoM for k in range(3)]
    # bottom wall inward normal (0,1,0); y-distance is half one cell height
    y = 0.5 * (p["max"][1] - p["min"][1]) / p["cells"][1]
    Ut = math.sqrt(uM[0] ** 2 + uM[2] ** 2)
    if Ut <= 0.0:
        return {"uTau": 0.0, "k": 1e-30, "eps": 1e-30, "prod": 0.0,
                "nu": nu, "y": y, "Ut": Ut, "branch": "floor"}
    kappa, E, ypl = p["kappa"], p["E"], p["yPlusLam"]
    uLam = ypl * nu / y
    uLogMin = (uLam / kappa) * math.log(E * ypl)
    if Ut <= uLogMin:
        uTau = math.sqrt(Ut * nu / y)
        branch = "viscous"
    else:
        def g(u):
            return (u / kappa) * math.log(E * y * u / nu) - Ut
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
            "prod": max(ew, 0.0), "nu": nu, "y": y, "Ut": Ut,
            "uLogMin": uLogMin, "branch": branch}


def local_source(p):
    # uniform 1-cell transport identity, P=0: only the local source step
    k = p["k0"]
    e = p["eps0"]
    kn = max(k + p["dt"] * (0.0 - e), 1e-30)
    en = max(e + p["dt"] * (-p["C2"] * e * e / k), 1e-30)
    return kn, en


def parse_reports(out):
    reps = {}
    for line in out.splitlines():
        if not line.startswith("EE "):
            continue
        parts = line.split()
        t = float(parts[1])
        d = {}
        for i in range(2, len(parts) - 1, 2):
            try:
                d[parts[i]] = float(parts[i + 1])
            except ValueError:
                pass
        reps[t] = d
    return reps


def vtk_arrays(path):
    if not os.path.exists(path):
        return {}
    txt = read_file(path)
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
    check(label + " VTK k/eps", vt.get("k") is not None
          and vt.get("epsilon") is not None)
    single = p["cells"] == [1, 1, 1]
    if p["wallFunction"]:
        w = wall_state(p)
        if single and t1 in reps:
            r = reps[t1]
            close(label + " report k", r.get("k", -1), w["k"], 1e-8, 1e-13)
            close(label + " report eps", r.get("eps", -1), w["eps"], 1e-8, 1e-13)
            close(label + " report nut", r.get("nut", -1),
                  p["Cmu"] * w["k"] * w["k"] / w["eps"], 1e-7, 1e-14)
            close(label + " report turbProd", r.get("turbProd", -1),
                  w["prod"], 1e-8, 1e-13)
            close(label + " report bubbleProd", r.get("bubbleProd", -1), 0.0,
                  0, 1e-14)
        if single and vt.get("k") is not None:
            close(label + " VTK k", vt["k"][0], w["k"], 1e-8, 1e-13)
            close(label + " VTK eps", vt["epsilon"][0], w["eps"], 1e-8, 1e-13)
        m = re.search(r"eulerEuler: turbulence wallFunction true kappa ("
                      + NUM + r") E (" + NUM + r") yPlusLam (" + NUM + r")",
                      out)
        check(label + " wallFunction log", m is not None)
        if m:
            close(label + " log kappa", float(m.group(1)), p["kappa"])
            close(label + " log E", float(m.group(2)), p["E"])
            close(label + " log yPlusLam", float(m.group(3)), p["yPlusLam"])
    else:
        if single and vt.get("k") is not None:
            kn, en = local_source(p)
            close(label + " local k", vt["k"][0], kn, 1e-9, 1e-14)
            close(label + " local eps", vt["epsilon"][0], en, 1e-9, 1e-14)
        check(label + " no wallFunction log",
              "eulerEuler: turbulence wallFunction" not in out)
    return {"p": p, "out": out, "reps": reps, "dir": d, "vtk": vt}


def reject(work, label, txt, needle):
    proc, out, _ = run_text(work, "rej", txt)
    check("reject " + label, proc.returncode != 0 and needle in out,
          "rc=%d out=%s" % (proc.returncode, out.strip()[-240:]))


def set_steps(txt, n):
    return re.sub(r"(run\s*\{\s*steps\s+)\d+\s*;",
                  r"\g<1>" + str(n) + ";", txt, count=1)


def main():
    base_txt = strip_comments(read_file(CASE))
    with tempfile.TemporaryDirectory(prefix="eeWallF_") as work:
        base = verify_arm(work, "base", base_txt)
        if not base:
            raise SystemExit("base arm failed")
        p = base["p"]
        w = wall_state(p)
        check("base log branch", w["branch"] == "log", w["branch"])
        check("base positive wall production", w["prod"] > 1.0)

        # kappa and E twins move u_tau per the log law
        for label, key, val in (("kappa05", "kappa", "0.5"),
                                ("E10", "E", "10.0")):
            twin = base_txt.replace("kappa  0.41;", "kappa 0.5;", 1) \
                if key == "kappa" else base_txt.replace("E      9.0;", "E 10.0;", 1)
            ta = verify_arm(work, label, twin)
            if ta:
                ww = wall_state(ta["p"])
                check(label + " changes u_tau",
                      abs(ww["uTau"] - w["uTau"]) > 1e-3,
                      "%.12g vs %.12g" % (ww["uTau"], w["uTau"]))

        # yPlusLam 5000 pushes U_t=10 into the viscous sublayer branch
        yp = base_txt.replace("yPlusLam 11.225;", "yPlusLam 5000.0;", 1)
        ya = verify_arm(work, "yPlusLam5000", yp)
        if ya:
            ww = wall_state(ya["p"])
            check("yPlusLam5000 viscous branch", ww["branch"] == "viscous")
            check("yPlusLam5000 lowers k", ya["vtk"]["k"][0] < base["vtk"]["k"][0])

        # low velocity 0.01 m/s: viscous branch with default threshold
        low = base_txt.replace("UG (10 0 0);", "UG (0.01 0 0);", 1)
        low = low.replace("UL (10 0 0);", "UL (0.01 0 0);", 1)
        la = verify_arm(work, "viscous", low)
        if la:
            ww = wall_state(la["p"])
            check("viscous branch", ww["branch"] == "viscous")
            close("viscous u_tau", ww["uTau"],
                  math.sqrt(0.01 * ww["nu"] / ww["y"]), 1e-11, 1e-16)

        # zero tangential velocity: floors and zero production
        zero = base_txt.replace("UG (10 0 0);", "UG (0 0 0);", 1)
        zero = zero.replace("UL (10 0 0);", "UL (0 0 0);", 1)
        za = verify_arm(work, "zero_u", zero)
        if za:
            ww = wall_state(za["p"])
            check("zero_u floor", ww["branch"] == "floor")
            close("zero_u k", za["vtk"]["k"][0], 1e-30, 0, 1e-35)
            close("zero_u eps", za["vtk"]["epsilon"][0], 1e-30, 0, 1e-35)
            close("zero_u turbProd", za["reps"][p["dt"]].get("turbProd", -1),
                  0.0, 0, 1e-35)

        # wallFunction false: local source only, no wall log (tuning keys
        # removed because kappa/E/yPlusLam without wallFunction true refuse)
        wf = base_txt.replace("wallFunction true;", "wallFunction false;", 1)
        wf = wf.replace("    kappa  0.41;\n", "", 1)
        wf = wf.replace("    E      9.0;\n", "", 1)
        wf = wf.replace("    yPlusLam 11.225;\n", "", 1)
        wfa = verify_arm(work, "wallFunction_false", wf)
        # absent wall keys (wallFunction/kappa/E/yPlusLam removed): identical
        absent = base_txt.replace("    wallFunction true;\n", "", 1)
        absent = absent.replace("    kappa  0.41;\n", "", 1)
        absent = absent.replace("    E      9.0;\n", "", 1)
        absent = absent.replace("    yPlusLam 11.225;\n", "", 1)
        proc_a, out_a, d_a = run_text(work, "absent", absent)
        check("absent runs", proc_a.returncode == 0, out_a[-400:])
        if proc_a.returncode == 0 and wfa:
            check("false equals absent reports",
                  wfa["reps"] == parse_reports(out_a))
            vta = vtk_arrays(os.path.join(d_a, "out_euler_wallfunc.vtu"))
            close("absent vs false k", vta["k"][0], wfa["vtk"]["k"][0],
                  1e-12, 1e-16)
            close("absent vs false eps", vta["epsilon"][0],
                  wfa["vtk"]["epsilon"][0], 1e-12, 1e-16)

        # 1x2x1 box: bottom cell gets wall state, top cell local source only
        two_y = base_txt.replace("max   (0.1 0.02 0.02);",
                                 "max   (0.1 0.04 0.02);", 1)
        two_y = two_y.replace("cells (1 1 1);", "cells (1 2 1);", 1)
        # bottom cell distance is still 0.01; plane unchanged
        ty = verify_arm(work, "two_y", two_y)
        if ty:
            w2 = wall_state(ty["p"])
            kn, en = local_source(p)
            ks = sorted(ty["vtk"]["k"])
            es = sorted(ty["vtk"]["epsilon"])
            wk = sorted([w2["k"], kn])
            we = sorted([w2["eps"], en])
            check("two_y has two cells", len(ks) == 2 and len(es) == 2)
            for i in range(min(2, len(ks))):
                close("two_y k[%d]" % i, ks[i], wk[i], 1e-8, 1e-13)
                close("two_y eps[%d]" % i, es[i], we[i], 1e-8, 1e-13)
            check("two_y wall cell differs from local",
                  abs(w2["k"] - kn) > 1e-6 and abs(w2["eps"] - en) > 1e-6)

        # 2-step continuation and checkpoint restart
        two = set_steps(base_txt, 2)
        cp_cont = two + '\ncheckpoint\n{\n    prefix "cp";\n    every 1;\n}\n'
        proc2, out2, d2 = run_text(work, "cp_cont", cp_cont)
        check("cp_cont runs", proc2.returncode == 0, out2[-400:])
        cp_file = os.path.join(d2, "cp_000001.chk")
        check("cp file exists", os.path.exists(cp_file))
        if proc2.returncode == 0 and os.path.exists(cp_file):
            rr2 = parse_reports(out2)
            check("cp_cont t=0.0002", 2 * p["dt"] in rr2,
                  str(sorted(rr2)))
            if 2 * p["dt"] in rr2:
                close("2step k stays wall", rr2[2 * p["dt"]].get("k", -1),
                      w["k"], 1e-8, 1e-13)
                close("2step eps stays wall", rr2[2 * p["dt"]].get("eps", -1),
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
                cc = parse_reports(out2)
                check("cp_resume t=0.0002", 2 * p["dt"] in rr, str(sorted(rr)))
                if 2 * p["dt"] in rr and 2 * p["dt"] in cc:
                    for key in ("k", "eps", "nut", "turbProd", "bubbleProd",
                                "alphaGmax", "massG", "massL"):
                        close("cp_resume matches " + key,
                              rr[2 * p["dt"]].get(key, -999),
                              cc[2 * p["dt"]].get(key, 0), 1e-9, 1e-12)
            # meta mismatch: wallFunction off (remove wall tuning keys)
            off = resume.replace("wallFunction true;", "wallFunction false;", 1)
            off = off.replace("    kappa  0.41;\n", "", 1)
            off = off.replace("    E      9.0;\n", "", 1)
            off = off.replace("    yPlusLam 11.225;\n", "", 1)
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(off)
            proc4 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out4 = proc4.stdout + proc4.stderr
            check("cp_resume wallFunction mismatch refused",
                  proc4.returncode != 0
                  and "turbulenceWallFunction mismatch" in out4,
                  out4[-200:])

        # refusals
        reject(work, "wallFunction bad word",
               base_txt.replace("wallFunction true;", "wallFunction yes;", 1),
               "wallFunction must be true or false")
        reject(work, "kappa without wallFunction",
               base_txt.replace("wallFunction true;", "wallFunction false;", 1),
               "kappa/E/yPlusLam need wallFunction true")
        reject(work, "zero kappa",
               base_txt.replace("kappa  0.41;", "kappa 0;", 1),
               "kappa must be finite and positive")
        reject(work, "zero E",
               base_txt.replace("E      9.0;", "E 0;", 1),
               "E must be finite and positive")
        reject(work, "negative yPlusLam",
               base_txt.replace("yPlusLam 11.225;", "yPlusLam -11;", 1),
               "yPlusLam must be finite and positive")
        reject(work, "unknown turbulence key",
               base_txt.replace("wallFunction true;",
                                "wallFunction true;\n    bogus 1;", 1),
               "turbulence: unknown key 'bogus'")
        nowall = base_txt.replace(
            "outlet { patches (west east north front back); p 0; }",
            "outlet { patches (west east north front back bottom); p 0; }", 1)
        nowall = nowall.replace("walls  { patches (bottom); p 0; pOn bottom; }",
                                "walls  { patches (); }", 1)
        reject(work, "wallFunction needs wall patch", nowall,
               "turbulence wallFunction needs at least one declared wall patch")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
