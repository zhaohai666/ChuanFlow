#!/usr/bin/env python3
"""Verify 5.579 EETRANS: k/epsilon advection + diffusion transport.

usage: check_3d_euler_euler_trans.py <chflow-3d-euler-euler> <trans_case.dict>

Pure stdlib.  On the 1D 10-cell column with uniform equal phase velocity the
checker re-derives step by step:
  1. advection of k and eps with the gas flux through the same implicit
     upwind M-matrix as alpha (zeroGradient inflow holds cell 0; for CFL>0
     cell i solves (1+CFL) T_i - CFL T_{i-1} = T_old_i),
  2. explicit conservative diffusion with face coefficient
     0.5 (nu_t,o + nu_t,n) / sigma, nu_t = Cmu k^2 / eps from the advected
     fields,
  3. local source step k <- kB + dt(-epsB), eps <- epsB + dt(-C2 epsB^2/kB)
     when velocities are uniform (P=Pb=0),
and compares every VTK cell plus the t=0/t=dt probe report.  Twins cover
zero velocity (diffusion only), sigmaK/sigmaEps scaling, CFL=2, transport
false/absent local-only source, uniform seeds, 2-step continuation and a
checkpoint restart (turbulenceTransport mismatch refused).  Malformed decks
are refused.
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
    if depth:
        raise SystemExit("unbalanced %s{} block" % key)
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


def parse_profile(fields, key, default):
    if not re.search(r"\b" + key + r"\s*\{", fields):
        return dict(default, on=False)
    b = extract_block(fields, key)
    pl = extract_block(b, "plane")
    return {
        "on": True,
        "point": vec3(r"\bpoint\s*\(([^)]*)\)", pl, key + " point"),
        "normal": vec3(r"\bnormal\s*\(([^)]*)\)", pl, key + " normal"),
        "thickness": num1(r"\bthickness\s+(" + NUM + r")\s*;", b),
        "low": num1(r"\blow\s+(" + NUM + r")\s*;", b),
        "high": num1(r"\bhigh\s+(" + NUM + r")\s*;", b),
    }


def parse_case(txt):
    txt = strip_comments(txt)
    blk = extract_block(txt, "block")
    mn = vec3(r"\bmin\s*\(([^)]*)\)", blk, "block min")
    mx = vec3(r"\bmax\s*\(([^)]*)\)", blk, "block max")
    cells = [int(v) for v in re.search(
        r"\bcells\s*\(([^)]*)\)", blk).group(1).split()]
    if cells[1] != 1 or cells[2] != 1:
        raise SystemExit("checker expects a 1x1 transverse column")
    fields = extract_block(txt, "fields")
    turb = extract_block(txt, "turbulence") if "turbulence" in txt else ""
    run = extract_block(txt, "run")
    p = {
        "min": mn, "max": mx, "n": cells[0],
        "dx": (mx[0] - mn[0]) / cells[0],
        "dt": num1(r"\bdt\s+(" + NUM + r")\s*;", run),
        "steps": int(num1(r"\bsteps\s+(" + NUM + r")\s*;", run)),
        "alpha": num1(r"\balphaG0\s+(" + NUM + r")\s*;", fields),
        "UG": vec3(r"\bUG\s*\(([^)]*)\)", fields, "fields UG"),
        "UL": vec3(r"\bUL\s*\(([^)]*)\)", fields, "fields UL"),
        "kProfile": parse_profile(fields, "kProfile",
                                  {"point": [0, 0, 0], "normal": [1, 0, 0],
                                   "thickness": 1, "low": 0.01, "high": 0.01}),
        "epsProfile": parse_profile(fields, "epsProfile",
                                    {"point": [0, 0, 0], "normal": [1, 0, 0],
                                     "thickness": 1, "low": 0.1, "high": 0.1}),
    }
    if turb:
        p["Cmu"] = num1(r"\bCmu\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bCmu\s+" + NUM + r"\s*;", turb) else 0.09
        p["C1"] = num1(r"\bC1\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bC1\s+" + NUM + r"\s*;", turb) else 1.44
        p["C2"] = num1(r"\bC2\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bC2\s+" + NUM + r"\s*;", turb) else 1.92
        p["k0"] = num1(r"\bk0\s+(" + NUM + r")\s*;", turb)
        p["eps0"] = num1(r"\beps0\s+(" + NUM + r")\s*;", turb)
        m = re.search(r"\btransport\s+(\w+)\s*;", turb)
        p["transport"] = (m.group(1) == "true") if m else False
        p["sigmaK"] = num1(r"\bsigmaK\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bsigmaK\s+" + NUM + r"\s*;", turb) else 1.0
        p["sigmaEps"] = num1(r"\bsigmaEps\s+(" + NUM + r")\s*;", turb) if re.search(
            r"\bsigmaEps\s+" + NUM + r"\s*;", turb) else 1.3
    else:
        p["transport"] = False
    return p


def centers(p):
    out = []
    for i in range(p["n"]):
        out.append([p["min"][0] + (i + 0.5) * p["dx"],
                    0.5 * (p["min"][1] + p["max"][1]),
                    0.5 * (p["min"][2] + p["max"][2])])
    return out


def profile_values(prof, p, uniform):
    cs = centers(p)
    if not prof["on"]:
        return [uniform] * p["n"]
    n = prof["normal"]
    mn = math.sqrt(sum(v * v for v in n))
    nhat = [v / mn for v in n]
    vals = []
    for c in cs:
        d = sum((c[k] - prof["point"][k]) * nhat[k] for k in range(3))
        t = 0.5 * (1.0 + math.tanh(d / prof["thickness"]))
        vals.append(prof["low"] + (prof["high"] - prof["low"]) * t)
    return vals


def advect(old, cfl):
    n = len(old)
    if cfl == 0.0:
        return list(old)
    if cfl < 0:
        raise SystemExit("checker expects non-negative x velocity")
    out = [0.0] * n
    out[0] = old[0]
    for i in range(1, n):
        out[i] = (old[i] + cfl * out[i - 1]) / (1.0 + cfl)
    return out


def diffuse(s, nut, p, sigma):
    n = p["n"]
    dt = p["dt"]
    dx = p["dx"]
    area = (p["max"][1] - p["min"][1]) * (p["max"][2] - p["min"][2])
    vol = area * dx
    delta = [0.0] * n
    for i in range(n - 1):
        dface = 0.5 * (nut[i] + nut[i + 1]) / sigma
        rate = dface * area / dx * (s[i + 1] - s[i])
        delta[i] += dt * rate / vol
        delta[i + 1] -= dt * rate / vol
    return [max(s[i] + delta[i], 1e-30) for i in range(n)]


def replay(p, steps=None):
    n = p["n"]
    k = profile_values(p["kProfile"], p, p["k0"])
    e = profile_values(p["epsProfile"], p, p["eps0"])
    ux = p["UG"][0]
    cfl = ux * p["dt"] / p["dx"]
    hist = []
    for _ in range(steps if steps is not None else p["steps"]):
        if p["transport"]:
            ka = advect(k, cfl)
            ea = advect(e, cfl)
            nut = [p["Cmu"] * max(ka[i], 1e-30) ** 2
                   / max(ea[i], 1e-30) for i in range(n)]
            kb = diffuse(ka, nut, p, p["sigmaK"])
            eb = diffuse(ea, nut, p, p["sigmaEps"])
            # uniform equal velocities: no shear/slip production
            kn = [max(kb[i] + p["dt"] * (0.0 - eb[i]), 1e-30)
                  for i in range(n)]
            en = [max(eb[i] + p["dt"] * (
                p["C1"] * eb[i] / kb[i] * 0.0
                - p["C2"] * eb[i] * eb[i] / kb[i]), 1e-30)
                  for i in range(n)]
        else:
            kn = [max(k[i] + p["dt"] * (0.0 - e[i]), 1e-30)
                  for i in range(n)]
            en = [max(e[i] + p["dt"] * (
                p["C1"] * e[i] / k[i] * 0.0
                - p["C2"] * e[i] * e[i] / k[i]), 1e-30)
                  for i in range(n)]
        k, e = kn, en
        hist.append((list(k), list(e)))
    return k, e, hist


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


def probe_index(p):
    cx = 0.5 * (p["min"][0] + p["max"][0])
    cy = 0.5 * (p["min"][1] + p["max"][1])
    cz = 0.5 * (p["min"][2] + p["max"][2])
    best, bi = None, 0
    for i, c in enumerate(centers(p)):
        d = (c[0] - cx) ** 2 + (c[1] - cy) ** 2 + (c[2] - cz) ** 2
        if best is None or d < best:
            best, bi = d, i
    return bi


def verify_arm(work, label, txt, expect_transport_log=None, steps=None):
    p = parse_case(txt)
    steps = p["steps"] if steps is None else steps
    k_init = profile_values(p["kProfile"], p, p["k0"])
    e_init = profile_values(p["epsProfile"], p, p["eps0"])
    k_w, e_w, hist = replay(p, steps)
    # reset replay to initial for initial comparison
    k0v, e0v, _ = replay(p, 0)
    proc, out, d = run_text(work, label, txt)
    check(label + " runs", proc.returncode == 0, out[-500:])
    if proc.returncode != 0:
        return None
    reps = parse_reports(out)
    times = [0.0] + [p["dt"] * (s + 1) for s in range(steps)]
    for t in times:
        check(label + " report t=%.6g" % t, t in reps, str(sorted(reps)))
    vt = vtk_arrays(os.path.join(d, "out_euler_trans.vtu"))
    check(label + " VTK k/epsilon", vt.get("k") is not None
          and vt.get("epsilon") is not None)
    if vt.get("k") is not None:
        check(label + " VTK length", len(vt["k"]) == p["n"]
              and len(vt["epsilon"]) == p["n"])
        for i in range(p["n"]):
            close(label + " k[%d]" % i, vt["k"][i], k_w[i])
            close(label + " eps[%d]" % i, vt["epsilon"][i], e_w[i])
    pi = probe_index(p)
    if 0.0 in reps:
        close(label + " t0 report k", reps[0.0].get("k", -1), k0v[pi], 1e-9, 1e-14)
        close(label + " t0 report eps", reps[0.0].get("eps", -1),
              e0v[pi], 1e-9, 1e-14)
    if p["dt"] in reps:
        close(label + " t1 report k", reps[p["dt"]].get("k", -1), k_w[pi])
        close(label + " t1 report eps", reps[p["dt"]].get("eps", -1), e_w[pi])
        check(label + " t1 no production",
              abs(reps[p["dt"]].get("turbProd", -1)) < 1e-14
              and abs(reps[p["dt"]].get("bubbleProd", -1)) < 1e-14,
              str(reps[p["dt"]].get("turbProd")))
    if p["transport"]:
        m = re.search(r"eulerEuler: turbulence transport true sigmaK ("
                      + NUM + r") sigmaEps (" + NUM + r")", out)
        check(label + " transport log", m is not None)
        if m:
            close(label + " log sigmaK", float(m.group(1)), p["sigmaK"])
            close(label + " log sigmaEps", float(m.group(2)), p["sigmaEps"])
    else:
        check(label + " no transport log",
              "eulerEuler: turbulence transport" not in out)
    check(label + " turbulence log", "eulerEuler: turbulence mixtureKEpsilon" in out)
    return {"p": p, "reps": reps, "out": out, "dir": d, "vtk": vt,
            "want": (k_w, e_w), "init": (k0v, e0v), "probe": pi}


def reject(work, label, txt, needle):
    proc, out, _ = run_text(work, "rej", txt)
    check("reject " + label, proc.returncode != 0 and needle in out,
          "rc=%d out=%s" % (proc.returncode, out.strip()[-240:]))


def set_steps(txt, n):
    return re.sub(r"(run\s*\{\s*steps\s+)\d+\s*;",
                  r"\g<1>" + str(n) + ";", txt, count=1)


def main():
    base_txt = strip_comments(read_file(CASE))
    with tempfile.TemporaryDirectory(prefix="eeTrans_") as work:
        base = verify_arm(work, "base", base_txt)
        if not base:
            raise SystemExit("base arm failed to run")
        p = base["p"]
        check("base has transport", p["transport"])
        check("base default sigmaK", abs(p["sigmaK"] - 1.0) < 1e-12)
        check("base default sigmaEps", abs(p["sigmaEps"] - 1.3) < 1e-12)
        kw, ew = base["want"]
        k_init, e_init = base["init"]
        # transport must materially change the profiles vs local-only source
        check("base advection/diffusion moves k",
              max(abs(kw[i] - k_init[i]) for i in range(p["n"])) > 1e-3)

        # zero velocity: diffusion-only twin
        zero = base_txt.replace("UG (1 0 0);", "UG (0 0 0);", 1)
        zero = zero.replace("UL (1 0 0);", "UL (0 0 0);", 1)
        za = verify_arm(work, "zero_vel", zero)
        if za:
            check("zero velocity differs from base k",
                  max(abs(za["want"][0][i] - kw[i]) for i in range(p["n"])) > 1e-4)
            # pure diffusion check: no advection shift in cell 1
            check("zero velocity no advective shift",
                  za["want"][0][1] < k_init[1] * 1.02,
                  str(za["want"][0][1]))

        # sigmaK 0.5 doubles k diffusion (k and downstream eps change)
        sk = base_txt.replace("transport true;", "transport true;\n    sigmaK 0.5;", 1)
        sa = verify_arm(work, "sigmaK05", sk)
        if sa:
            check("sigmaK05 changes k",
                  max(abs(sa["want"][0][i] - kw[i]) for i in range(p["n"])) > 1e-5)

        # sigmaEps 0.65 doubles eps diffusion
        se = base_txt.replace("transport true;", "transport true;\n    sigmaEps 0.65;", 1)
        sea = verify_arm(work, "sigmaEps065", se)
        if sea:
            check("sigmaEps065 changes eps",
                  max(abs(sea["want"][1][i] - ew[i]) for i in range(p["n"])) > 1e-5)

        # CFL=2: velocity doubled
        fast = base_txt.replace("UG (1 0 0);", "UG (2 0 0);", 1)
        fast = fast.replace("UL (1 0 0);", "UL (2 0 0);", 1)
        fa = verify_arm(work, "cfl2", fast)
        if fa:
            check("cfl2 changes k",
                  max(abs(fa["want"][0][i] - kw[i]) for i in range(p["n"])) > 1e-4)

        # transport false twin: local source only, no transport log
        tf = base_txt.replace("transport true;", "transport false;", 1)
        tfa = verify_arm(work, "transport_false", tf)
        if tfa:
            check("transport_false local only keeps higher k[5]",
                  tfa["vtk"]["k"][5] > kw[5])
        # transport key removed: identical local-only output to false
        tr = base_txt.replace("    transport true;\n", "", 1)
        proc_r, out_r, d_r = run_text(work, "transport_absent", tr)
        check("transport_absent runs", proc_r.returncode == 0, out_r[-400:])
        if proc_r.returncode == 0 and tfa:
            check("transport_false equals absent reports",
                  tfa["reps"] == parse_reports(out_r))
            vta = vtk_arrays(os.path.join(d_r, "out_euler_trans.vtu"))
            for i in range(p["n"]):
                close("absent vs false k[%d]" % i, vta["k"][i],
                      tfa["vtk"]["k"][i], 1e-12, 1e-16)
                close("absent vs false eps[%d]" % i, vta["epsilon"][i],
                      tfa["vtk"]["epsilon"][i], 1e-12, 1e-16)

        # uniform seeds: advection/diffusion identity, only source decay
        uniform = base_txt
        uniform = remove_block(uniform, "kProfile")
        uniform = remove_block(uniform, "epsProfile")
        ua = verify_arm(work, "uniform", uniform)
        if ua:
            for i in range(p["n"]):
                close("uniform k[%d]" % i, ua["vtk"]["k"][i],
                      ua["vtk"]["k"][0], 1e-12, 1e-15)
                close("uniform eps[%d]" % i, ua["vtk"]["epsilon"][i],
                      ua["vtk"]["epsilon"][0], 1e-12, 1e-15)

        # 2-step continuation and checkpoint restart
        two = set_steps(base_txt, 2)
        cp_cont = two + '\ncheckpoint\n{\n    prefix "cp";\n    every 1;\n}\n'
        proc2, out2, d2 = run_text(work, "cp_cont", cp_cont)
        check("cp_cont runs", proc2.returncode == 0, out2[-400:])
        cp_file = os.path.join(d2, "cp_000001.chk")
        check("cp file", os.path.exists(cp_file))
        if proc2.returncode == 0 and os.path.exists(cp_file):
            _, _, hist = replay(p, 2)
            k2, e2 = hist[1]
            vt2 = vtk_arrays(os.path.join(d2, "out_euler_trans.vtu"))
            for i in range(p["n"]):
                close("2step k[%d]" % i, vt2["k"][i], k2[i], 1e-8, 1e-13)
                close("2step eps[%d]" % i, vt2["epsilon"][i], e2[i], 1e-8, 1e-13)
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
                check("cp_resume has t=0.02", 0.02 in rr, str(sorted(rr)))
                if 0.02 in rr and 0.02 in cc:
                    for key in ("k", "eps", "nut", "turbProd", "bubbleProd",
                                "alphaGmax", "massG", "massL"):
                        close("cp_resume matches " + key,
                              rr[0.02].get(key, -999), cc[0.02].get(key, 0),
                              1e-9, 1e-12)
                rvt = vtk_arrays(os.path.join(rd, "out_euler_trans.vtu"))
                for i in range(p["n"]):
                    close("resume k[%d]" % i, rvt["k"][i], vt2["k"][i],
                          1e-9, 1e-13)
                    close("resume eps[%d]" % i, rvt["epsilon"][i],
                          vt2["epsilon"][i], 1e-9, 1e-13)
            # transport meta mismatch refused
            mismatch = resume.replace("transport true;", "transport false;", 1)
            with open(os.path.join(rd, "case.dict"), "w") as fh:
                fh.write(mismatch)
            proc4 = subprocess.run([EXE, "case.dict"], cwd=rd,
                                   capture_output=True, text=True)
            out4 = proc4.stdout + proc4.stderr
            check("cp_resume transport mismatch refused",
                  proc4.returncode != 0
                  and "turbulenceTransport mismatch" in out4, out4[-200:])

        # refusals
        reject(work, "transport bad word",
               base_txt.replace("transport true;", "transport yes;", 1),
               "transport must be true or false")
        reject(work, "sigmaK without transport",
               base_txt.replace("transport true;",
                                "transport false;\n    sigmaK 0.5;", 1),
               "sigmaK/sigmaEps need transport true")
        reject(work, "zero sigmaK",
               base_txt.replace("transport true;",
                                "transport true;\n    sigmaK 0;", 1),
               "sigmaK must be finite and positive")
        reject(work, "negative sigmaEps",
               base_txt.replace("transport true;",
                                "transport true;\n    sigmaEps -1;", 1),
               "sigmaEps must be finite and positive")
        reject(work, "unknown turbulence key",
               base_txt.replace("transport true;",
                                "transport true;\n    bogus 1;", 1),
               "turbulence: unknown key 'bogus'")
        reject(work, "kProfile without turbulence",
               remove_block(base_txt, "turbulence"),
               "fields kProfile/epsProfile needs an enabled turbulence{} block")
        reject(work, "kProfile unknown key",
               base_txt.replace("thickness 0.006;\n        low  0.004;",
                                "thickness 0.006;\n        bogus 1;\n        low  0.004;", 1),
               "eulerEuler kProfile: unknown key 'bogus'")
        reject(work, "kProfile missing plane",
               re.sub(r"kProfile\s*\{[\s\S]*?plane\s*\{[\s\S]*?\}",
                      "kProfile {", base_txt, count=1),
               "eulerEuler kProfile: missing required block 'plane'")
        reject(work, "kProfile plane unknown key",
               base_txt.replace("plane { point (0.045 0.05 0.05); normal (1 0 0); }",
                                "plane { point (0.045 0.05 0.05); normal (1 0 0); bogus 1; }", 1),
               "eulerEuler kProfile plane: unknown key 'bogus'")
        reject(work, "kProfile plane missing normal",
               base_txt.replace("plane { point (0.045 0.05 0.05); normal (1 0 0); }",
                                "plane { point (0.045 0.05 0.05); }", 1),
               "eulerEuler kProfile plane: needs point and normal")
        reject(work, "kProfile zero normal",
               base_txt.replace("plane { point (0.045 0.05 0.05); normal (1 0 0); }",
                                "plane { point (0.045 0.05 0.05); normal (0 0 0); }", 1),
               "eulerEuler kProfile plane: normal must be non-zero")
        reject(work, "kProfile missing thickness",
               base_txt.replace("thickness 0.006;\n        low  0.004;",
                                "low  0.004;", 1),
               "eulerEuler kProfile: needs thickness, low and high")
        reject(work, "kProfile zero thickness",
               base_txt.replace("thickness 0.006;", "thickness 0;", 1),
               "eulerEuler kProfile thickness must be finite and positive (m)")
        reject(work, "kProfile negative low",
               base_txt.replace("low  0.004;", "low -0.004;", 1),
               "eulerEuler kProfile low/high must be finite and positive")
        reject(work, "kProfile equal low high",
               base_txt.replace("high 0.02;", "high 0.004;", 1),
               "eulerEuler kProfile low and high must be distinct")
        reject(work, "transport backward ddt",
               base_txt.replace("ddt Euler;", "ddt backward;", 1),
               "turbulence transport advects through vof::advectAlpha, so schemes"
               " ddt for alpha must be Euler or CrankNicolson (got 'backward')")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
