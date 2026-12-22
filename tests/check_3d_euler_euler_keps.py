#!/usr/bin/env python3
"""Verify 5.577 EEMTURB: local mixture k-epsilon source closure.

usage: check_3d_euler_euler_keps.py <chflow-3d-euler-euler> <turb_case.dict> <turbdisp_case.dict>

Pure stdlib.  On the seeded linear shear the checker re-derives
  nu_t = Cmu k0^2/eps0, P = nu_t * 2 S_ij S_ij,
  Pb = Cb alphaG(1-alphaG) |UG-UL|^3 / db,
  k1 = k0 + dt (P + Pb - eps0),
  eps1 = eps0 + dt (C1 eps0/k0 (P + Pb) - C2 eps0^2/k0),
  nu_t1 = Cmu k1^2/eps1
in Python and compares the t=0 / t=1 EE report frames, log line and VTK
fields.  Twins cover doubled shear, doubled bubble coefficient, removed
bubble block, removed turbulence block and checkpoint restart (k/eps carried
in the .chk, mismatch refused).  A turbulentDispersion{ fromTurbulence true }
arm is compared with a constant-turbulentViscosity twin using nu_t0 = Cmu
k0^2/eps0 (the online field on the first step) at two k0 values.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
BASE = os.path.abspath(sys.argv[2])
TURBDISP = os.path.abspath(sys.argv[3])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-14):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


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
    if depth:
        raise SystemExit("unbalanced %s{} block" % key)
    return txt[m.end():i - 1]


def remove_block(txt, key):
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
    return txt[:m.start()] + txt[i:]


def num1(pattern, text, what="number"):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("cannot read %s matching %r" % (what, pattern))
    return float(m.group(1))


def vec_from(pattern, text):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("cannot read vector matching %r" % pattern)
    return [float(v) for v in m.group(1).split()]


def parse_grad(fields, key):
    g = [[0.0] * 3 for _ in range(3)]
    block = extract_block(fields, key)
    for comp, axis in enumerate("xyz"):
        m = re.search(r"\b" + axis + r"\s*\(([^)]*)\)", block)
        if not m:
            continue
        v = [float(q) for q in m.group(1).split()]
        for d in range(3):
            g[comp][d] = v[d]
    return g


def parse_turb_case(txt):
    fields = strip_comments(extract_block(txt, "fields"))
    turb = strip_comments(extract_block(txt, "turbulence"))
    p = {
        "Cmu": num1(r"\bCmu\s+(" + NUM + r")\s*;", turb) if re.search(r"\bCmu\s+" + NUM + r"\s*;", turb) else 0.09,
        "C1": num1(r"\bC1\s+(" + NUM + r")\s*;", turb) if re.search(r"\bC1\s+" + NUM + r"\s*;", turb) else 1.44,
        "C2": num1(r"\bC2\s+(" + NUM + r")\s*;", turb) if re.search(r"\bC2\s+" + NUM + r"\s*;", turb) else 1.92,
        "k0": num1(r"\bk0\s+(" + NUM + r")\s*;", turb),
        "eps0": num1(r"\beps0\s+(" + NUM + r")\s*;", turb),
        "alpha": num1(r"\balphaG0\s+(" + NUM + r")\s*;", fields),
        "UG": vec_from(r"\bUG\s*\(([^)]*)\)", fields),
        "UL": vec_from(r"\bUL\s*\(([^)]*)\)", fields),
        "G_UG": parse_grad(fields, "UGgrad"),
        "G_UL": parse_grad(fields, "ULgrad"),
        "dt": num1(r"\bdt\s+(" + NUM + r")\s*;",
                   strip_comments(extract_block(txt, "run"))),
    }
    p["bubble"] = False
    p["Cb"] = 0.0
    p["db"] = 0.0
    if re.search(r"\bbubbleInduced\s*\{", turb):
        b = strip_comments(extract_block(turb, "bubbleInduced"))
        p["bubble"] = True
        p["Cb"] = num1(r"\bcoefficient\s+(" + NUM + r")\s*;", b)
        p["db"] = num1(r"\bdiameter\s+(" + NUM + r")\s*;", b)
    return p


def strain_sq(G):
    # 2 S_ij S_ij with S_ij = 0.5 (dUi/dxj + dUj/dxi)
    g = G
    s01 = 0.5 * (g[0][1] + g[1][0])
    s02 = 0.5 * (g[0][2] + g[2][0])
    s12 = 0.5 * (g[1][2] + g[2][1])
    return 2.0 * (g[0][0] ** 2 + g[1][1] ** 2 + g[2][2] ** 2
                  + 2.0 * (s01 ** 2 + s02 ** 2 + s12 ** 2))


def rederive(p):
    nut0 = p["Cmu"] * p["k0"] * p["k0"] / p["eps0"]
    S2 = strain_sq(p["G_UL"])
    P = nut0 * S2
    slip = math.sqrt(sum((p["UG"][i] - p["UL"][i]) ** 2 for i in range(3)))
    Pb = 0.0
    if p["bubble"]:
        a = p["alpha"]
        Pb = p["Cb"] * a * (1.0 - a) * slip ** 3 / p["db"]
    Ptot = P + Pb
    k1 = max(p["k0"] + p["dt"] * (Ptot - p["eps0"]), 1e-30)
    eps1 = max(p["eps0"] + p["dt"] * (
        p["C1"] * p["eps0"] / p["k0"] * Ptot
        - p["C2"] * p["eps0"] * p["eps0"] / p["k0"]), 1e-30)
    nut1 = p["Cmu"] * k1 * k1 / eps1
    return {"nut0": nut0, "S2": S2, "slip": slip, "P": P, "Pb": Pb,
            "k1": k1, "eps1": eps1, "nut1": nut1}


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


def vtk_names(path):
    if not os.path.exists(path):
        return set()
    txt = read_file(path)
    return set(re.findall(r'<DataArray[^>]*Name="([^"]+)"', txt))


def run_text(work, label, text):
    d = os.path.join(work, label)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as fh:
        fh.write(text)
    proc = subprocess.run([EXE, "case.dict"], cwd=d, capture_output=True, text=True)
    out = proc.stdout + proc.stderr
    return proc, out, d


def reject(work, label, text, needle):
    p, out, _ = run_text(work, "rej", text)
    check("reject " + label, p.returncode != 0 and needle in out,
          "rc=%d out=%s" % (p.returncode, out.strip()[-260:]))


def verify_arm(work, label, txt, active=True):
    txt = strip_comments(txt)
    p = parse_turb_case(txt)
    w = rederive(p)
    proc, out, d = run_text(work, label, txt)
    check(label + " runs", proc.returncode == 0, out[-500:])
    if proc.returncode != 0:
        return None
    reps = parse_reports(out)
    check(label + " t0/t1 frames", 0.0 in reps and p["dt"] in reps)
    if 0.0 not in reps or p["dt"] not in reps:
        return None
    r0, r1 = reps[0.0], reps[p["dt"]]
    logm = re.search(r"eulerEuler: turbulence (\S+) Cmu (" + NUM + r") C1 ("
                     + NUM + r") C2 (" + NUM + r") k0 (" + NUM + r") eps0 ("
                     + NUM + r") bubbleCoefficient (" + NUM + r")"
                     r" bubbleDiameter (" + NUM + r")", out)
    check(label + " turbulence log line", logm is not None)
    if logm:
        check(label + " log model", logm.group(1) == "mixtureKEpsilon", logm.group(1))
        close(label + " log Cmu", float(logm.group(2)), p["Cmu"])
        close(label + " log C1", float(logm.group(3)), p["C1"])
        close(label + " log C2", float(logm.group(4)), p["C2"])
        close(label + " log k0", float(logm.group(5)), p["k0"])
        close(label + " log eps0", float(logm.group(6)), p["eps0"])
        close(label + " log bubbleCoefficient", float(logm.group(7)),
              p["Cb"] if p["bubble"] else 0.0)
        close(label + " log bubbleDiameter", float(logm.group(8)),
              p["db"] if p["bubble"] else 0.0)
    # t=0 frame
    close(label + " t0 k", r0.get("k", -1), p["k0"], 1e-10, 1e-16)
    close(label + " t0 eps", r0.get("eps", -1), p["eps0"], 1e-10, 1e-16)
    close(label + " t0 nut", r0.get("nut", -1), w["nut0"], 1e-10, 1e-16)
    check(label + " t0 prod zero", r0.get("turbProd", -1) == 0.0
          and r0.get("bubbleProd", -1) == 0.0)
    # t=1 frame
    close(label + " t1 k", r1.get("k", -1), w["k1"], 1e-9, 1e-16)
    close(label + " t1 eps", r1.get("eps", -1), w["eps1"], 1e-9, 1e-16)
    close(label + " t1 nut", r1.get("nut", -1), w["nut1"], 1e-9, 1e-16)
    close(label + " t1 turbProd", r1.get("turbProd", -1), w["P"], 1e-9, 1e-16)
    close(label + " t1 bubbleProd", r1.get("bubbleProd", -1), w["Pb"], 1e-9, 1e-16)
    check(label + " cont finite", abs(r1.get("cont", 0.0)) < 1e-10,
          str(r1.get("cont")))
    names = vtk_names(os.path.join(d, "out_euler_turb.vtu"))
    check(label + " vtk k field", "k" in names, str(sorted(names)))
    check(label + " vtk eps field", "epsilon" in names, str(sorted(names)))
    return {"params": p, "want": w, "reps": reps, "out": out, "dir": d,
            "names": names}


def set_steps(txt, n):
    return re.sub(r"(run\s*\{\s*steps\s+)\d+\s*;",
                  r"\g<1>" + str(n) + ";", txt, count=1)


def set_td_viscosity(txt, val):
    m = re.search(r"turbulentViscosity\s+" + NUM + r"\s*;", txt)
    if not m:
        raise SystemExit("turbulentDispersion has no turbulentViscosity")
    return txt[:m.start()] + "turbulentViscosity %r;" % val + txt[m.end():]


def make_coupling(src, k0, nut_override=None):
    s = strip_comments(src)
    s = set_steps(s, 1)
    if nut_override is None:
        s = re.sub(r"\n\s*turbulentViscosity\s+" + NUM + r"\s*;", "", s, count=1)
        s = s.replace("model diffusion;",
                      "model diffusion;\n    fromTurbulence true;", 1)
        turb = ("\nturbulence\n{\n    model mixtureKEpsilon;\n    Cmu 0.09;\n"
                "    C1 1.44;\n    C2 1.92;\n    k0 %r;\n    eps0 0.1;\n}\n"
                % k0)
        s = s.replace("\nfields\n{", turb + "\nfields\n{", 1)
    else:
        s = set_td_viscosity(s, nut_override)
    return s


def main():
    base_txt = strip_comments(read_file(BASE))
    td_txt = read_file(TURBDISP)
    with tempfile.TemporaryDirectory(prefix="eeTurb_") as work:
        base = verify_arm(work, "base", base_txt, active=True)
        if not base:
            raise SystemExit("base arm failed to run")
        b = base["want"]
        check("base shear S2 = 100", abs(b["S2"] - 100.0) < 1e-12, str(b["S2"]))
        check("base slip = 0.5", abs(b["slip"] - 0.5) < 1e-12, str(b["slip"]))
        check("base P = 0.009", abs(b["P"] - 0.009) < 1e-12, str(b["P"]))
        check("base Pb = 1.5", abs(b["Pb"] - 1.5) < 1e-12, str(b["Pb"]))

        # shear doubled: ULgrad and UGgrad x (0 20 0)
        shear = base_txt.replace("x (0 10 0);", "x (0 20 0);")
        check("shear twin edits both gradients",
              shear.count("x (0 20 0);") == 2, str(shear.count("x (0 20 0);")))
        sa = verify_arm(work, "shear20", shear, active=True)
        if sa:
            close("shear20 P = 4*base", sa["want"]["P"], 4.0 * b["P"], 1e-10, 1e-16)
            close("shear20 Pb unchanged", sa["want"]["Pb"], b["Pb"], 1e-10, 1e-16)
            close("shear20 report turbProd", sa["reps"][0.001]["turbProd"],
                  4.0 * b["P"], 1e-9, 1e-16)

        # bubble coefficient doubled: Pb doubles, P unchanged
        cb = base_txt.replace("coefficient 0.1;", "coefficient 0.2;", 1)
        ca = verify_arm(work, "bubble2", cb, active=True)
        if ca:
            close("bubble2 Pb = 2*base", ca["want"]["Pb"], 2.0 * b["Pb"], 1e-10, 1e-16)
            close("bubble2 P unchanged", ca["want"]["P"], b["P"], 1e-10, 1e-16)

        # removed bubbleInduced: Pb = 0
        nb_txt = remove_block(base_txt, "bubbleInduced")
        nb = verify_arm(work, "no_bubble", nb_txt, active=True)
        if nb:
            check("no_bubble Pb = 0", nb["want"]["Pb"] == 0.0)
            close("no_bubble report Pb 0", nb["reps"][0.001]["bubbleProd"], 0.0, 0, 1e-30)
            close("no_bubble report turbProd", nb["reps"][0.001]["turbProd"],
                  b["P"], 1e-9, 1e-16)

        # removed turbulence block: no log/suffix/VTK fields, core momentum same
        nt_txt = remove_block(base_txt, "turbulence")
        proc, out, d = run_text(work, "no_turb", nt_txt)
        check("no_turb runs", proc.returncode == 0, out[-400:])
        if proc.returncode == 0:
            check("no_turb no turbulence log", "eulerEuler: turbulence" not in out)
            rp = parse_reports(out)
            r1 = rp.get(0.001, {})
            check("no_turb no k suffix", "k" not in r1 and "turbProd" not in r1,
                  str(sorted(r1)))
            names = vtk_names(os.path.join(d, "out_euler_turb.vtu"))
            check("no_turb no k/epsilon in VTK",
                  "k" not in names and "epsilon" not in names, str(sorted(names)))
            br1 = base["reps"][0.001]
            for key in ("alphaGmax", "alphaGmin", "massG", "massL", "alphaCent",
                        "UGz", "ULz", "dpdz", "cont"):
                close("no_turb same " + key, r1.get(key, -999), br1.get(key, 0),
                      1e-9, 1e-12)
            nr0 = parse_reports(out).get(0.0, {})
            for key, val in nr0.items():
                if key in base["reps"][0.0]:
                    close("no_turb same t0 " + key, val,
                          base["reps"][0.0][key], 1e-9, 1e-12)

        # checkpoint twin: continuous 2 steps vs restart from step-1 checkpoint
        two = set_steps(base_txt, 2)
        cp_cont = two + ('\ncheckpoint\n{\n    prefix "cp";\n    every 1;\n}\n')
        proc, out, d = run_text(work, "cp_cont", cp_cont)
        check("cp_cont runs", proc.returncode == 0, out[-400:])
        cp_file = os.path.join(d, "cp_000001.chk")
        check("cp file written", os.path.exists(cp_file))
        if proc.returncode == 0 and os.path.exists(cp_file):
            cont_reps = parse_reports(out)
            check("cp_cont has t=0.002", 0.002 in cont_reps,
                  str(sorted(cont_reps)))
            rd = os.path.join(work, "cp_resume")
            os.makedirs(rd, exist_ok=True)
            shutil.copy(cp_file, os.path.join(rd, "cp_000001.chk"))
            resume = two + ('\ncheckpoint\n{\n    restartFrom "cp_000001.chk";\n}\n')
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(resume)
            proc2 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out2 = proc2.stdout + proc2.stderr
            check("cp_resume runs", proc2.returncode == 0, out2[-400:])
            if proc2.returncode == 0:
                rr = parse_reports(out2)
                check("cp_resume has t=0.002", 0.002 in rr, str(sorted(rr)))
                if 0.002 in rr and 0.002 in cont_reps:
                    for key in ("alphaGmax", "alphaGmin", "massG", "massL",
                                "UGz", "ULz", "k", "eps", "nut", "turbProd",
                                "bubbleProd"):
                        close("cp_resume matches " + key, rr[0.002].get(key, -999),
                              cont_reps[0.002].get(key, 0), 1e-9, 1e-12)
            # turbulence meta mismatch refused
            mismatch = remove_block(resume, "turbulence")
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(mismatch)
            proc3 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out3 = proc3.stdout + proc3.stderr
            check("cp_resume turbulence mismatch refused",
                  proc3.returncode != 0 and "turbulence mismatch" in out3,
                  out3[-200:])

        # coupling: turbulentDispersion fromTurbulence true vs constant twin
        for k0, tag in ((0.01, "k001"), (0.02, "k002")):
            nut0 = 0.09 * k0 * k0 / 0.1
            cp_deck = make_coupling(td_txt, k0, None)
            tw_deck = make_coupling(td_txt, k0, nut0)
            p1, o1, d1 = run_text(work, "couple_" + tag, cp_deck)
            p2, o2, d2 = run_text(work, "twin_" + tag, tw_deck)
            check("couple " + tag + " runs", p1.returncode == 0, o1[-400:])
            check("twin " + tag + " runs", p2.returncode == 0, o2[-400:])
            if p1.returncode or p2.returncode:
                continue
            r1 = parse_reports(o1).get(0.001, {})
            r2 = parse_reports(o2).get(0.001, {})
            check("couple " + tag + " has online suffix",
                  all(key in r1 for key in ("k", "eps", "nut", "turbProd",
                                            "bubbleProd")), str(sorted(r1)))
            check("couple " + tag + " log fromTurbulence",
                  "fromTurbulence true" in o1)
            check("couple " + tag + " drives gas velocity",
                  abs(r1.get("UGx", 0.0)) > 1e-8, str(r1.get("UGx")))
            for key in ("alphaGmax", "alphaGmin", "massG", "massL",
                        "alphaCent", "UGz", "ULz", "dpdz", "cont",
                        "UGx", "UGy", "ULx", "ULy"):
                if key in r2 or key in r1:
                    close("couple " + tag + " equals constant twin " + key,
                          r1.get(key, -999), r2.get(key, 0), 1e-9, 1e-12)
            close("couple " + tag + " online nut at t0", parse_reports(o1)[0.0]
                  .get("nut", -1), nut0, 1e-9, 1e-16)
            close("couple " + tag + " online k0 at t0", parse_reports(o1)[0.0]
                  .get("k", -1), k0, 1e-9, 1e-16)
        # stronger k0 doubles/quadruples the online nu_t0 and the response
        p1, o1, _ = run_text(work, "couple_k001", make_coupling(td_txt, 0.01, None))
        p2, o2, _ = run_text(work, "couple_k002", make_coupling(td_txt, 0.02, None))
        if p1.returncode == 0 and p2.returncode == 0:
            a1 = parse_reports(o1)[0.001]
            a2 = parse_reports(o2)[0.001]
            z1 = parse_reports(o1)[0.0]
            z2 = parse_reports(o2)[0.0]
            close("k0 x2 -> nut0 x4", z2["nut"] / z1["nut"], 4.0, 1e-9, 1e-12)
            check("k0 changes online dispersion",
                  abs(a2.get("UGx", 0) - a1.get("UGx", 0)) > 1e-7)

        # refusals
        reject(work, "turbulence unknown key",
               base_txt.replace("k0    0.01;", "k0 0.01;\n    bogus 1;", 1),
               "turbulence: unknown key 'bogus'")
        reject(work, "turbulence missing model",
               base_txt.replace("model mixtureKEpsilon;", "", 1),
               "turbulence: needs model")
        reject(work, "unknown turbulence model",
               base_txt.replace("model mixtureKEpsilon;", "model kOmega;", 1),
               "turbulence model 'kOmega' is unknown")
        reject(work, "missing k0",
               base_txt.replace("k0    0.01;", "", 1),
               "turbulence: needs k0 and eps0")
        reject(work, "zero Cmu",
               base_txt.replace("Cmu   0.09;", "Cmu 0;", 1),
               "Cmu, C1 and C2 must be finite and positive")
        reject(work, "negative C1",
               base_txt.replace("C1    1.44;", "C1 -1;", 1),
               "Cmu, C1 and C2 must be finite and positive")
        reject(work, "zero C2",
               base_txt.replace("C2    1.92;", "C2 0;", 1),
               "Cmu, C1 and C2 must be finite and positive")
        reject(work, "zero k0",
               base_txt.replace("k0    0.01;", "k0 0;", 1),
               "k0 and eps0 must be finite and positive")
        reject(work, "negative eps0",
               base_txt.replace("eps0  0.1;", "eps0 -1;", 1),
               "k0 and eps0 must be finite and positive")
        reject(work, "bubbleInduced missing diameter",
               base_txt.replace("diameter    0.002;", "", 1),
               "bubbleInduced: needs coefficient and diameter")
        reject(work, "bubbleInduced unknown key",
               base_txt.replace("diameter    0.002;",
                                "diameter 0.002;\n        bogus 1;", 1),
               "bubbleInduced: unknown key 'bogus'")
        reject(work, "zero bubble coefficient",
               base_txt.replace("coefficient 0.1;", "coefficient 0;", 1),
               "bubbleCoefficient must be finite and positive")
        reject(work, "zero bubble diameter",
               base_txt.replace("diameter    0.002;", "diameter 0;", 1),
               "bubbleDiameter must be finite and positive")
        reject(work, "bad fromTurbulence word",
               make_coupling(td_txt, 0.02, None).replace(
                   "fromTurbulence true;", "fromTurbulence maybe;", 1),
               "fromTurbulence must be true or false")
        reject(work, "fromTurbulence with turbulentViscosity",
               make_coupling(td_txt, 0.02, 9e-5).replace(
                   "model diffusion;", "model diffusion;\n    fromTurbulence true;", 1),
               "cannot give both turbulentViscosity and fromTurbulence true")
        # model none with fromTurbulence true
        td_none = td_txt.replace("model diffusion;",
                                 "model none;\n    fromTurbulence true;", 1)
        reject(work, "fromTurbulence with model none", td_none,
               "fromTurbulence needs model diffusion")
        # model diffusion fromTurbulence true but no turbulence block
        no_block = td_txt.replace("turbulentViscosity 1e-3;", "fromTurbulence true;", 1)
        reject(work, "fromTurbulence without turbulence block", no_block,
               "fromTurbulence needs an enabled turbulence{} block")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
