#!/usr/bin/env python3
"""5.574 (EETURB): verify the Euler-Euler turbulent-dispersion closure.

The checker derives every arm from cases/3dEulerEulerTurbDisp/case.dict by
rewriting blocks in its tmp directory, runs the app, and independently
replays the first step from the declared case constants:

  * planar tanh gas-fraction profile on a uniform x-column; the gas-force
    gradient F_G = -C_TD rhoL (nu_t / sigma_t) grad(alphaG) at the probe cell
    is re-derived from the analytic cell-centred alpha values (central
    difference of the two neighbours), then the equal-density drag pair
      gR_G = UG0 + dt F/m_G,  gR_L = UL0 - dt F/m_L,
      UG' = ((1+b) gR_G + a gR_L)/D, UL' = (b gR_G + (1+a) gR_L)/D
    with a = Kdt/m_G, b = Kdt/m_L, D = 1+a+b. The probe UGx/ULx match that
    closed form (small O(1e-2) residual from the face-mixture pressure
    projection), the force points down the alpha gradient, the mixture
    momentum m_G UGx + m_L ULx vanishes and mass is conserved;
  * second step: alphaGmax decreases / alphaGmin increases (dispersion
    smooths the holdup profile), mass stays put, and |UGx| / ULx grow;
  * linearity twins: coefficient, nu_t and 1/sigma_t each scale UGx/ULx
    exactly 2x; reversing the profile normal flips the velocity signs;
  * zero-coefficient twin has zero velocities and the same EE core fields
    as the block-free run; model none is byte-identical to block-free;
  * 12 loud refusals (unknown model/key, missing keys, non-positive nu_t /
    sigma_t, negative coefficient, nan).

usage: check_3d_euler_euler_turb.py <binary> <case.dict> <tmpdir>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
BINARY, CASE, TMP = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
os.makedirs(TMP, exist_ok=True)
BASE = open(CASE).read()

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
nchecks = [0]


def check(cond, msg):
    nchecks[0] += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel, abs_=0.0):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def scalar_in(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", text)
    if not m:
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))


def vec_in(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)\s*;", text)
    if not m:
        raise RuntimeError("no vector " + key)
    return [float(x) for x in m.group(1).split()]


def block_body(text, name):
    m = re.search(r"\b" + name + r"\s*\{", text)
    if not m:
        raise RuntimeError("missing block " + name)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i + 1:j]
    raise RuntimeError("unclosed block " + name)


def remove_block(text, name):
    m = re.search(r"\b" + name + r"\s*\{", text)
    if not m:
        raise RuntimeError("missing block " + name)
    i = m.end() - 1
    depth = 0
    for j in range(i, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:m.start()] + text[j + 1:]
    raise RuntimeError("unclosed block " + name)


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([BINARY, path], capture_output=True, text=True, cwd=TMP)
    return r, r.stdout + r.stderr


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz ("
    + NUM + r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM
    + r") massL (" + NUM + r") cont (" + NUM + r") alphaCent (" + NUM + r")")
SUF_RE = re.compile(
    r" UGx (" + NUM + r") UGy (" + NUM + r") ULx (" + NUM + r") ULy (" + NUM
    + r")")


def frames(out):
    rows = []
    for line in out.splitlines():
        m = EE_RE.search(line)
        if not m:
            continue
        f = {"t": float(m.group(1)), "amax": float(m.group(2)),
             "ugz": float(m.group(3)), "ulz": float(m.group(4)),
             "dpdz": float(m.group(5)), "amin": float(m.group(6)),
             "massG": float(m.group(7)), "massL": float(m.group(8)),
             "cont": float(m.group(9)), "acent": float(m.group(10)),
             "suffix": False}
        s = SUF_RE.search(line)
        if s:
            f["ugx"] = float(s.group(1))
            f["ugy"] = float(s.group(2))
            f["ulx"] = float(s.group(3))
            f["uly"] = float(s.group(4))
            f["suffix"] = True
        rows.append(f)
    return rows


def core(out):
    """EE lines with any UGx/UGy/ULx/ULy suffix stripped, for twin compares."""
    return [l for l in out.splitlines()
            if l.startswith("EE ") or l.startswith("[chflow] eulerEuler:")]


def parse_case(text):
    geo = block_body(text, "block")
    p = {"mn": vec_in(geo, "min"), "mx": vec_in(geo, "max"),
         "cells": [int(v) for v in vec_in(geo, "cells")]}
    fl = block_body(text, "fluid")
    p["rhoG"] = scalar_in(fl, "rhoG")
    p["rhoL"] = scalar_in(fl, "rhoL")
    fd = block_body(text, "fields")
    p["aG0"] = scalar_in(fd, "alphaG0")
    ap = block_body(fd, "alphaProfile")
    plane = block_body(ap, "plane")
    p["pt"] = vec_in(plane, "point")
    p["nrm"] = vec_in(plane, "normal")
    p["thick"] = scalar_in(ap, "thickness")
    p["low"] = scalar_in(ap, "low") if re.search(r"\blow\b", ap) else 0.0
    p["high"] = scalar_in(ap, "high") if re.search(r"\bhigh\b", ap) else 1.0
    p["beta"] = scalar_in(block_body(text, "drag"), "beta")
    td = block_body(text, "turbulentDispersion")
    p["model"] = re.search(r"\bmodel\s+([A-Za-z0-9_]+)\s*;", td).group(1)
    p["nu_t"] = scalar_in(td, "turbulentViscosity")
    p["sigma"] = scalar_in(td, "schmidtNumber")
    p["C"] = scalar_in(td, "coefficient")
    rd = block_body(text, "run")
    p["dt"] = scalar_in(rd, "dt")
    p["steps"] = int(scalar_in(rd, "steps"))
    return p


def cell_centres(p):
    xs = [p["mn"][0] + (i + 0.5) * (p["mx"][0] - p["mn"][0]) / p["cells"][0]
          for i in range(p["cells"][0])]
    yc = [p["mn"][1] + (j + 0.5) * (p["mx"][1] - p["mn"][1]) / p["cells"][1]
          for j in range(p["cells"][1])]
    zc = [p["mn"][2] + (k + 0.5) * (p["mx"][2] - p["mn"][2]) / p["cells"][2]
          for k in range(p["cells"][2])]
    return xs, yc, zc


def alpha_values(p):
    xs, _, _ = cell_centres(p)
    n = math.sqrt(sum(v * v for v in p["nrm"]))
    nhat = [v / n for v in p["nrm"]]
    out = []
    for x in xs:
        d = (x - p["pt"][0]) * nhat[0] + (0.0 - p["pt"][1]) * nhat[1] \
            + (0.0 - p["pt"][2]) * nhat[2]
        t = 0.5 * (1.0 + math.tanh(d / p["thick"]))
        out.append(p["low"] + (p["high"] - p["low"]) * t)
    return out


def probe_index(p):
    centre = [(p["mn"][i] + p["mx"][i]) * 0.5 for i in range(3)]
    xs, yc, zc = cell_centres(p)
    best = None
    for i, x in enumerate(xs):
        for j, y in enumerate(yc):
            for k, z in enumerate(zc):
                d = (x - centre[0]) ** 2 + (y - centre[1]) ** 2 \
                    + (z - centre[2]) ** 2
                if best is None or d < best[0]:
                    best = (d, i)
    return best[1]


def closed_form(p, alpha):
    xs, _, _ = cell_centres(p)
    ip = probe_index(p)
    n = len(xs)
    if ip == 0:
        grad = (alpha[1] - alpha[0]) / (xs[1] - xs[0])
    elif ip == n - 1:
        grad = (alpha[-1] - alpha[-2]) / (xs[-1] - xs[-2])
    else:
        grad = (alpha[ip + 1] - alpha[ip - 1]) / (xs[ip + 1] - xs[ip - 1])
    F = -p["C"] * p["rhoL"] * p["nu_t"] / p["sigma"] * grad
    a = alpha[ip]
    mG, mL = a * p["rhoG"], (1.0 - a) * p["rhoL"]
    dt = p["dt"]
    Kdt = p["beta"] * dt
    gRG = dt * F / mG
    gRL = -dt * F / mL
    aa, bb = Kdt / mG, Kdt / mL
    D = 1.0 + aa + bb
    ug = ((1.0 + bb) * gRG + aa * gRL) / D
    ul = (bb * gRG + (1.0 + aa) * gRL) / D
    return dict(alpha=a, mG=mG, mL=mL, grad=grad, F=F, ug=ug, ul=ul)


def main():
    p = parse_case(BASE)
    alpha = alpha_values(p)
    cfp = closed_form(p, alpha)

    r, out = run(BASE, "base")
    check(r.returncode == 0, "base run failed: " + out[-200:])
    fr = frames(out)
    check(len(fr) == p["steps"] + 1, "base frames %d" % len(fr))
    check("eulerEuler: turbulentDispersion diffusion turbulentViscosity "
          + "%g" % p["nu_t"] in out, "base missing log line")
    check("turbulentViscosity 0.001" in out and "schmidtNumber 2" in out
          and "coefficient 1.5" in out, "base log constants")
    if len(fr) == p["steps"] + 1:
        f0, f1, f2 = fr[0], fr[1], fr[2]
        check(abs(f0["amax"] - max(alpha)) < 1e-13, "t0 alpha max")
        check(abs(f0["amin"] - min(alpha)) < 1e-13, "t0 alpha min")
        check(f0["suffix"] and f1["suffix"] and f2["suffix"],
              "active block must publish probe suffix")
        check(f0["ugx"] == 0.0 and f0["ulx"] == 0.0, "t0 zero velocity")
        # first-step closed form (O(1e-2) discrete-projection residual)
        check(f1["ugx"] < 0.0, "gas force must point down grad(alpha)")
        check(f1["ulx"] > 0.0, "liquid force must oppose gas")
        close_ok = close(f1["ugx"], cfp["ug"], 1e-2) \
            and close(f1["ulx"], cfp["ul"], 1e-2)
        check(close_ok, "probe velocities vs closed form: UGx=%.6g want %.6g;"
              " ULx=%.6g want %.6g" % (f1["ugx"], cfp["ug"], f1["ulx"], cfp["ul"]))
        mom = cfp["mG"] * f1["ugx"] + cfp["mL"] * f1["ulx"]
        scale = abs(cfp["mG"] * cfp["ug"])
        check(abs(mom) <= 2e-2 * scale,
              "probe mixture momentum residual too large: %g" % mom)
        check(abs(f1["massG"] - f0["massG"]) < 1e-12
              and abs(f1["massL"] - f0["massL"]) < 1e-12,
              "mass not conserved on step 1")
        check(abs(f1["amax"] - f0["amax"]) < 1e-14
              and abs(f1["amin"] - f0["amin"]) < 1e-14,
              "alpha must not move before first gas flux exists")
        check(abs(f1["dpdz"]) < 1e-12, "dpdz not zero")
        check(abs(f1["ugy"]) < 1e-6 and abs(f1["uly"]) < 1e-6
              and abs(f1["ugz"]) < 1e-6 and abs(f1["ulz"]) < 1e-6,
              "cross components should be projection-level only")
        # second step: dispersion smooths the holdup profile
        check(f2["amax"] < f1["amax"], "step2 alphaGmax must decrease")
        check(f2["amin"] > f1["amin"], "step2 alphaGmin must increase")
        check((f2["amax"] - f2["amin"]) < (f1["amax"] - f1["amin"]),
              "step2 alpha range must shrink")
        check(abs(f2["acent"] - f0["acent"]) < 1e-12,
              "symmetric profile centroid must stay put")
        check(abs(f2["massG"] - f0["massG"]) < 1e-8
              and abs(f2["massL"] - f0["massL"]) < 1e-8,
              "step2 mass drift")
        check(f2["ugx"] < 0.0 and abs(f2["ugx"]) > abs(f1["ugx"]),
              "step2 gas velocity should grow in the same direction")
        check(f2["ulx"] > 0.0 and f2["ulx"] > f1["ulx"],
              "step2 liquid velocity should grow in the same direction")

    # linearity twins: coefficient, nu_t, 1/sigma each double the response
    for tag, repl, old in [
            ("coef2", ("coefficient 1.5;", "coefficient 3.0;"), None),
            ("nu2", ("turbulentViscosity 1e-3;", "turbulentViscosity 2e-3;"), None),
            ("sig2", ("schmidtNumber 2.0;", "schmidtNumber 1.0;"), None)]:
        t = BASE.replace(repl[0], repl[1], 1)
        check(t != BASE, "twin edit failed: " + tag)
        r2, out2 = run(t, tag)
        fr2 = frames(out2)
        check(r2.returncode == 0 and len(fr2) == 3, tag + " run failed")
        if len(fr2) == 3 and len(fr) == 3:
            check(close(fr2[1]["ugx"], 2.0 * fr[1]["ugx"], 1e-6),
                  tag + " UGx not 2x: %.9g vs %.9g" % (fr2[1]["ugx"], fr[1]["ugx"]))
            check(close(fr2[1]["ulx"], 2.0 * fr[1]["ulx"], 1e-6),
                  tag + " ULx not 2x")
            check(close(fr2[2]["ugx"], 2.0 * fr[2]["ugx"], 1e-6),
                  tag + " final UGx not 2x")

    # reversed gradient normal: force and velocities reverse sign
    rev = BASE.replace("normal (1 0 0);", "normal (-1 0 0);", 1)
    check(rev != BASE, "reverse edit failed")
    rr, rout = run(rev, "reverse")
    frr = frames(rout)
    check(rr.returncode == 0 and len(frr) == 3, "reverse run failed")
    if len(frr) == 3 and len(fr) == 3:
        check(frr[1]["ugx"] > 0.0 and frr[1]["ulx"] < 0.0,
              "reverse gradient must flip force signs")
        check(close(frr[1]["ugx"], -fr[1]["ugx"], 3e-2),
              "reverse UGx not mirrored: %.9g vs %.9g" % (frr[1]["ugx"], fr[1]["ugx"]))
        check(close(frr[1]["ulx"], -fr[1]["ulx"], 3e-2),
              "reverse ULx not mirrored")

    # zero coefficient: force off, same core fields as block-free run
    zero = BASE.replace("coefficient 1.5;", "coefficient 0.0;", 1)
    rz, zout = run(zero, "zero")
    frz = frames(zout)
    check(rz.returncode == 0 and len(frz) == 3, "zero-coefficient run failed")
    if len(frz) == 3:
        check(all(abs(f["ugx"]) < 1e-14 and abs(f["ulx"]) < 1e-14
                  and abs(f["ulz"]) < 1e-14 for f in frz),
              "zero coefficient must produce zero force/velocity")
        check(all(f["suffix"] for f in frz), "zero-coefficient block still active")

    # absent block vs model none: byte-identical stdout without suffix/log
    no_block = remove_block(BASE, "turbulentDispersion")
    rn, nout = run(no_block, "absent")
    frn = frames(nout)
    check(rn.returncode == 0 and len(frn) == 3, "absent-block run failed")
    check(bool(frn) and all(not f["suffix"] for f in frn),
          "absent block must not publish probe suffix")
    check("eulerEuler: turbulentDispersion" not in nout,
          "absent block must not print turbulentDispersion log")
    if len(frz) == 3 and len(frn) == 3:
        same = True
        for a, b in zip(frz, frn):
            for k in ("amax", "amin", "massG", "massL", "dpdz", "acent", "cont"):
                if abs(a[k] - b[k]) > 1e-14 * max(1.0, abs(a[k])):
                    same = False
        check(same, "zero-coefficient core fields differ from block-free")
    # model none with no keys == absent (byte-identical output)
    none_block = remove_block(BASE, "turbulentDispersion")
    none_block = none_block.replace("drag\n{", "turbulentDispersion { model none; }\n\ndrag\n{", 1)
    rnn, nnout = run(none_block, "modelnone")
    check(rnn.returncode == 0 and nnout == nout,
          "model none must be byte-identical to absent block")

    # loud refusals
    refusals = [
        (BASE.replace("model diffusion;", "model frank;"),
         "turbulentDispersion model 'frank' is unknown", "unk_model"),
        (BASE.replace("    turbulentViscosity 1e-3;\n", ""),
         "needs turbulentViscosity, schmidtNumber and coefficient", "no_nu"),
        (BASE.replace("    schmidtNumber 2.0;\n", ""),
         "needs turbulentViscosity, schmidtNumber and coefficient", "no_sig"),
        (BASE.replace("    coefficient 1.5;\n", ""),
         "needs turbulentViscosity, schmidtNumber and coefficient", "no_coef"),
        (BASE.replace("turbulentViscosity 1e-3;", "turbulentViscosity 0;"),
         "turbulentViscosity must be finite and positive", "nu_zero"),
        (BASE.replace("turbulentViscosity 1e-3;", "turbulentViscosity -1e-3;"),
         "turbulentViscosity must be finite and positive", "nu_neg"),
        (BASE.replace("turbulentViscosity 1e-3;", "turbulentViscosity nan;"),
         "turbulentViscosity must be finite and positive", "nu_nan"),
        (BASE.replace("schmidtNumber 2.0;", "schmidtNumber 0;"),
         "schmidtNumber must be finite and positive", "sig_zero"),
        (BASE.replace("schmidtNumber 2.0;", "schmidtNumber -1;"),
         "schmidtNumber must be finite and positive", "sig_neg"),
        (BASE.replace("coefficient 1.5;", "coefficient -1;"),
         "coefficient must be finite and non-negative", "coef_neg"),
        (BASE.replace("coefficient 1.5;", "coefficient nan;"),
         "coefficient must be finite and non-negative", "coef_nan"),
        (BASE.replace("coefficient 1.5;", "coefficient 1.5;\n    bounce 1;"),
         "unknown key 'bounce'", "unk_key"),
    ]
    for text, needle, tag in refusals:
        check(text != BASE, "refusal edit failed: " + tag)
        rx, ox = run(text, "refuse_" + tag)
        check(rx.returncode != 0 and needle in ox,
              "refusal '%s' not loud (rc=%d): %s"
              % (tag, rx.returncode, ox[-180:].replace("\n", " ")))

    if fails:
        print("eulerEuler turbulentDispersion FAILED %d of %d checks:"
              % (len(fails), nchecks[0]))
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print("eulerEuler turbulentDispersion OK (%d checks): closed-form "
          "gradient-diffusion force + drag-pair replay, dispersion smoothing, "
          "3 linearity twins, reverse-gradient sign flip, zero/absent twins, "
          "12 loud refusals" % nchecks[0])


main()
