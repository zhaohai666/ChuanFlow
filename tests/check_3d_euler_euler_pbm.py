#!/usr/bin/env python3
"""5.575 (PBMEE): verify the online PBM closure nested in sizeGroups{}.

Every arm is derived from cases/3dEulerEulerPbm/case.dict in a tmp directory.
The checker independently replays the one-step PBM arithmetic:

  * nucleation: dn = dt*J (limited by (1-alphaG)/vS) added to nSmall, with
    alphaG += dn*vS and liquid->gas mass rate mDot = rhoG*dn*vS/dt;
    continuity volume source mDot*(1/rhoG - 1/rhoL)*V. Checks NG1/NG2,
    alphaG, massG/massL, pbmNucRate/pbmNucMass, and the room-limited twin
    where alphaG saturates at 1;
  * coalescence kernels: constant Kc = C and Kolmogorov
    Kc = C eps^(1/3) (dS+dL)^(7/3), using the 5.558 volume-conserving pair
    transfer with positivity limiter lam = min(1, 1/(dt ratio Kc nS)).
    Replays probe NG/values and pbmCoal; checks the turbulent kernel against
    an equivalent constant-coefficient twin, an eps x8 -> Kc x2 twin, and the
    fully limited arm (nSmall -> 0);
  * group diffusion: nonuniform alphaProfile on a 5x2x2 layout, one-step
    explicit conservative face flux D A/d (nN-nO); replays probe nSmall/nLarge,
    pbmDiff and conserved NG1/NG2, and checks a 2x diffusivity linear twin;
  * combined nucleation + constant kernel ordering (nucleate then coalesce);
  * pbm-block-free twin is byte-identical to deleting pbm (no pbm log/suffix)
    and the all-zero pbm block keeps every core field while adding zero
    pbm suffix columns; 13 loud refusals cover malformed blocks.

usage: check_3d_euler_euler_pbm.py <binary> <case.dict> <tmpdir>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
BINARY, CASE, TMP = (os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]),
                     os.path.abspath(sys.argv[3]))
os.makedirs(TMP, exist_ok=True)
BASE = open(CASE).read()
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
PI = math.pi
fails = []
nchecks = [0]


def check(cond, msg):
    nchecks[0] += 1
    if not cond:
        fails.append(msg)


def close(a, b, rel=1e-10, abs_=1e-14):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def scalar_in(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", text)
    if not m:
        raise RuntimeError("no scalar " + key)
    return float(m.group(1))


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


EE_HEAD = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz ("
    + NUM + r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM
    + r") massL (" + NUM + r") cont (" + NUM + r") alphaCent (" + NUM
    + r") NG1 (" + NUM + r") NG2 (" + NUM + r") AI1 (" + NUM + r") AI2 ("
    + NUM + r")")
PBM_RE = re.compile(
    r" pbmNucRate (" + NUM + r") pbmNucMass (" + NUM + r") pbmCoal (" + NUM
    + r") pbmDiff (" + NUM + r") pbmN1 (" + NUM + r") pbmN2 (" + NUM + r")")


def frames(out):
    rows = []
    for line in out.splitlines():
        m = EE_HEAD.search(line)
        if not m:
            continue
        f = {"t": float(m.group(1)), "amax": float(m.group(2)),
             "ugz": float(m.group(3)), "ulz": float(m.group(4)),
             "dpdz": float(m.group(5)), "amin": float(m.group(6)),
             "massG": float(m.group(7)), "massL": float(m.group(8)),
             "cont": float(m.group(9)), "acent": float(m.group(10)),
             "NG1": float(m.group(11)), "NG2": float(m.group(12)),
             "AI1": float(m.group(13)), "AI2": float(m.group(14)),
             "pbm": False}
        s = PBM_RE.search(line)
        if s:
            f["pbm"] = True
            f["pbmNucRate"] = float(s.group(1))
            f["pbmNucMass"] = float(s.group(2))
            f["pbmCoal"] = float(s.group(3))
            f["pbmDiff"] = float(s.group(4))
            f["pbmN1"] = float(s.group(5))
            f["pbmN2"] = float(s.group(6))
        rows.append(f)
    return rows


def parse_base(text):
    geo = block_body(text, "block")
    mn = [float(v) for v in re.search(r"\bmin\s*\(([^)]*)\)", geo).group(1).split()]
    mx = [float(v) for v in re.search(r"\bmax\s*\(([^)]*)\)", geo).group(1).split()]
    cells = [int(v) for v in re.search(r"\bcells\s*\(([^)]*)\)", geo).group(1).split()]
    vol = 1.0
    for i in range(3):
        vol *= (mx[i] - mn[i])
    fl = block_body(text, "fluid")
    sg = block_body(text, "sizeGroups")
    rd = block_body(text, "run")
    fd = block_body(text, "fields")
    return dict(mn=mn, mx=mx, cells=cells, vol=vol,
                rhoG=scalar_in(fl, "rhoG"), rhoL=scalar_in(fl, "rhoL"),
                dS=scalar_in(sg, "smallDiameter"),
                dL=scalar_in(sg, "largeDiameter"),
                fS=scalar_in(sg, "smallFraction"),
                alpha0=scalar_in(fd, "alphaG0"),
                dt=scalar_in(rd, "dt"), steps=int(scalar_in(rd, "steps")))


def main():
    p = parse_base(BASE)
    vS = PI / 6.0 * p["dS"] ** 3
    vL = PI / 6.0 * p["dL"] ** 3
    ratio = vL / vS
    n1_0 = p["fS"] * p["alpha0"] / vS
    n2_0 = (1.0 - p["fS"]) * p["alpha0"] / vL
    V = p["vol"]
    nCells = p["cells"][0] * p["cells"][1] * p["cells"][2]
    dt = p["dt"]

    # ---------- base (pbm all zero) ----------
    r, out = run(BASE, "base")
    check(r.returncode == 0, "base run failed: " + out[-250:])
    fr = frames(out)
    check(len(fr) == 2, "base frames %d" % len(fr))
    check("sizeGroups pbm nucleationRate 0" in out, "base pbm log missing")
    if len(fr) == 2:
        f0, f1 = fr
        check(f0["pbm"] and f1["pbm"], "pbm suffix must be present")
        check(close(f0["NG1"], n1_0 * V, 1e-11), "t0 NG1 mismatch")
        check(close(f0["NG2"], n2_0 * V, 1e-11), "t0 NG2 mismatch")
        check(f1["pbmNucRate"] == 0.0 and f1["pbmNucMass"] == 0.0
              and f1["pbmCoal"] == 0.0 and f1["pbmDiff"] == 0.0,
              "all-zero pbm must report zero sources")
        check(close(f1["pbmN1"], n1_0, 1e-11), "base pbmN1")
        check(close(f1["pbmN2"], n2_0, 1e-11), "base pbmN2")
        check(close(f1["NG1"], n1_0 * V, 1e-11)
              and close(f1["NG2"], n2_0 * V, 1e-11), "base NG conserved")
        check(f1["amax"] == f0["amax"] and f1["amin"] == f0["amin"]
              and f1["massG"] == f0["massG"] and f1["massL"] == f0["massL"],
              "all-zero pbm must not move alpha/mass")

    # ---------- absent pbm block twin ----------
    absent = remove_block(BASE, "pbm")
    check(absent != BASE, "pbm removal edit failed")
    ra, aout = run(absent, "absent")
    fra = frames(aout)
    check(ra.returncode == 0 and len(fra) == 2, "absent run failed")
    check("sizeGroups pbm" not in aout, "absent block must not print pbm log")
    check(bool(fra) and all(not f["pbm"] for f in fra),
          "absent block must not print pbm suffix")
    if len(fr) == 2 and len(fra) == 2:
        same = True
        for a, b in zip(fr, fra):
            for k in ("amax", "amin", "massG", "massL", "dpdz", "cont",
                      "NG1", "NG2", "AI1", "AI2"):
                if not close(a[k], b[k], 1e-14, 1e-16):
                    same = False
        check(same, "all-zero pbm core fields differ from absent block")
    # restore pbm block for twins
    pbm_block_re = re.compile(r"    pbm\s*\{.*?\n    \}", re.S)
    base_pbm = pbm_block_re.search(BASE).group(0)

    def edit_pbm(text, new_block):
        return pbm_block_re.sub(new_block, text, count=1)

    def pbm_text(nuc=0.0, diff=0.0, kernel="none", coeff=None, eps=None):
        s = "    pbm\n    {\n"
        s += "        nucleationRate %s;\n" % fmt(nuc)
        s += "        diffusivity %s;\n" % fmt(diff)
        s += "        coalescenceKernel %s;\n" % kernel
        if coeff is not None:
            s += "        kernelCoefficient %s;\n" % fmt(coeff)
        if eps is not None:
            s += "        dissipation %s;\n" % fmt(eps)
        s += "    }"
        return s

    def fmt(x):
        return x if isinstance(x, str) else ("%.17g" % x)

    # ---------- nucleation arm ----------
    J = 1e8
    nuc_t = edit_pbm(BASE, pbm_text(nuc=J))
    rn, nout = run(nuc_t, "nuc")
    frn = frames(nout)
    check(rn.returncode == 0 and len(frn) == 2, "nucleation run failed")
    if len(frn) == 2:
        f0, f1 = frn
        dn = dt * J
        dalpha = dn * vS
        n1_exp = n1_0 + dn
        n2_exp = n2_0
        check(close(f1["pbmN1"], n1_exp, 1e-11), "nuc pbmN1 %.12g" % f1["pbmN1"])
        check(close(f1["pbmN2"], n2_exp, 1e-11), "nuc pbmN2")
        check(close(f1["NG1"], n1_exp * V, 1e-11), "nuc NG1")
        check(close(f1["NG2"], n2_exp * V, 1e-11), "nuc NG2")
        check(close(f1["amax"], p["alpha0"] + dalpha, 1e-12), "nuc alpha max")
        check(close(f1["amin"], p["alpha0"] + dalpha, 1e-12), "nuc alpha min")
        check(close(f1["pbmNucRate"], J * V, 1e-12), "nuc rate")
        massRate = p["rhoG"] * J * vS * V
        check(close(f1["pbmNucMass"], massRate, 1e-12), "nuc mass rate")
        check(close(f1["massG"] - f0["massG"], dt * massRate, 1e-10, 1e-15),
              "nuc massG increase")
        check(close(f0["massL"] - f1["massL"],
                    dt * massRate * (p["rhoL"] / p["rhoG"]), 1e-10, 1e-15),
              "nuc massL displaced volume decrease")
        # double-J linear twin
        rd, dout = run(edit_pbm(BASE, pbm_text(nuc=2.0 * J)), "nuc2")
        frd = frames(dout)
        check(rd.returncode == 0 and len(frd) == 2, "nuc2 run failed")
        if len(frd) == 2:
            check(close(frd[1]["amax"], f0["amax"] + 2.0 * dalpha, 1e-12),
                  "nuc2 alpha not doubled")
            check(close(frd[1]["pbmNucMass"], 2.0 * massRate, 1e-12),
                  "nuc2 mass rate not doubled")
            check(close(frd[1]["pbmN1"], n1_0 + 2.0 * dn, 1e-11),
                  "nuc2 n1 not doubled")
        # room-limited twin: J huge saturates alpha at 1
        Jbig = 1e12
        rr, rout = run(edit_pbm(BASE, pbm_text(nuc=Jbig)), "nuc_room")
        frr = frames(rout)
        check(rr.returncode == 0 and len(frr) == 2, "nuc room-limited run failed")
        if len(frr) == 2:
            room = 1.0 - p["alpha0"]
            dnmax = room / vS
            check(close(frr[1]["amax"], 1.0, 1e-12) and close(frr[1]["amin"], 1.0, 1e-12),
                  "nuc room-limited alpha must saturate at 1")
            check(close(frr[1]["pbmN1"], n1_0 + dnmax, 1e-10),
                  "nuc room-limited n1")
            check(close(frr[1]["NG1"], (n1_0 + dnmax) * V, 1e-10),
                  "nuc room-limited NG1")
            check(close(frr[1]["pbmNucRate"], (dnmax / dt) * V, 1e-10),
                  "nuc room-limited rate")
            mdot = p["rhoG"] * (dnmax / dt) * vS
            check(close(frr[1]["pbmNucMass"], mdot * V, 1e-10),
                  "nuc room-limited mass rate")
            check(close(frr[1]["massG"] - frr[0]["massG"], dt * mdot * V,
                        1e-10, 1e-15), "nuc room-limited massG")

    # ---------- coalescence constant kernel ----------
    Kc = 1e-8
    coal_t = edit_pbm(BASE, pbm_text(kernel="constant", coeff=Kc))
    rc_out, cout = run(coal_t, "coal")
    frc = frames(cout)
    check(rc_out.returncode == 0 and len(frc) == 2, "coalescence run failed")
    if len(frc) == 2:
        f0, f1 = frc
        lam = min(1.0, 1.0 / (dt * ratio * Kc * n1_0))
        rc = lam * dt * Kc * n1_0 * n1_0
        n1e = n1_0 - ratio * rc
        n2e = n2_0 + rc
        check(close(f1["pbmN1"], n1e, 1e-11), "coal pbmN1")
        check(close(f1["pbmN2"], n2e, 1e-11), "coal pbmN2")
        check(close(f1["NG1"], n1e * V, 1e-11), "coal NG1")
        check(close(f1["NG2"], n2e * V, 1e-11), "coal NG2")
        check(close(f1["pbmCoal"], rc * V / dt, 1e-10), "coal event rate")
        check(close(n1e * vS + n2e * vL, p["alpha0"], 1e-12),
              "coal volume not conserved")
        check(f1["amax"] == f0["amax"] and f1["massG"] == f0["massG"],
              "coal must not change alpha/mass")
        # fully limited twin: Kc huge -> nSmall goes to zero, nLarge gets n1/ratio
        rl, lout = run(edit_pbm(BASE, pbm_text(kernel="constant", coeff=1e4)),
                       "coal_limited")
        frl = frames(lout)
        check(rl.returncode == 0 and len(frl) == 2, "coal limited run failed")
        if len(frl) == 2:
            check(frl[1]["pbmN1"] == 0.0, "coal limited n1 must be zero")
            check(close(frl[1]["pbmN2"], n2_0 + n1_0 / ratio, 1e-10),
                  "coal limited n2")
            check(close(frl[1]["NG2"], (n2_0 + n1_0 / ratio) * V, 1e-10),
                  "coal limited NG2")
            check(close(frl[1]["pbmCoal"], (n1_0 / ratio) * V / dt, 1e-10),
                  "coal limited event rate")

    # ---------- turbulent kernel ----------
    Ct = 1e-3
    eps = 1e-2
    Kct = Ct * eps ** (1.0 / 3.0) * (p["dS"] + p["dL"]) ** (7.0 / 3.0)
    turb_t = edit_pbm(BASE, pbm_text(kernel="turbulent", coeff=Ct, eps=eps))
    rt, tout = run(turb_t, "turb")
    frt = frames(tout)
    check(rt.returncode == 0 and len(frt) == 2, "turbulent run failed")
    if len(frt) == 2:
        lam = min(1.0, 1.0 / (dt * ratio * Kct * n1_0))
        rc = lam * dt * Kct * n1_0 * n1_0
        check(close(frt[1]["pbmN1"], n1_0 - ratio * rc, 1e-10),
              "turb pbmN1")
        check(close(frt[1]["pbmCoal"], rc * V / dt, 1e-9), "turb event rate")
        # equivalent constant twin
        eqt = edit_pbm(BASE, pbm_text(kernel="constant", coeff=Kct))
        re_, eout = run(eqt, "turb_eq")
        fre = frames(eout)
        check(re_.returncode == 0 and len(fre) == 2, "turb eq run failed")
        if len(fre) == 2:
            check(close(frt[1]["pbmN1"], fre[1]["pbmN1"], 1e-11),
                  "turb vs equivalent constant N1")
            check(close(frt[1]["pbmCoal"], fre[1]["pbmCoal"], 1e-11),
                  "turb vs equivalent constant coal")
        # eps x8 -> Kc x2
        e8t = edit_pbm(BASE, pbm_text(kernel="turbulent", coeff=Ct, eps=8.0 * eps))
        r8, o8 = run(e8t, "turb_e8")
        fr8 = frames(o8)
        check(r8.returncode == 0 and len(fr8) == 2, "turb e8 run failed")
        if len(fr8) == 2:
            Kc2 = 2.0 * Kct
            lam2 = min(1.0, 1.0 / (dt * ratio * Kc2 * n1_0))
            rc2 = lam2 * dt * Kc2 * n1_0 * n1_0
            check(close(fr8[1]["pbmCoal"], rc2 * V / dt, 1e-9),
                  "turb eps x8 event rate")
            check(close(fr8[1]["pbmN1"], n1_0 - ratio * rc2, 1e-10),
                  "turb eps x8 N1")

    # ---------- group diffusion arm ----------
    D = 1e-3
    diff_t = edit_pbm(BASE, pbm_text(diff=D))
    diff_t = diff_t.replace("cells (2 2 10);", "cells (5 2 2);", 1)
    diff_t = diff_t.replace(
        "    alphaG0 0.3;\n",
        "    alphaG0 0.3;\n"
        "    alphaProfile {\n"
        "        plane { point (0.04 0 0); normal (1 0 0); }\n"
        "        thickness 0.03;\n"
        "        low 0.1;\n"
        "        high 0.5;\n"
        "    }\n", 1)
    rd, dout = run(diff_t, "diff")
    frd = frames(dout)
    check(rd.returncode == 0 and len(frd) == 2, "diffusion run failed")
    if len(frd) == 2:
        f0, f1 = frd
        Lx = p["mx"][0] - p["mn"][0]
        dx = Lx / 5.0
        xs = [p["mn"][0] + (i + 0.5) * dx for i in range(5)]
        # all cells in y/z identical
        alpha = []
        for x in xs:
            d = (x - 0.04) / 1.0
            alpha.append(0.1 + 0.4 * 0.5 * (1.0 + math.tanh(d / 0.03)))
        n1 = [p["fS"] * a / vS for a in alpha]
        n2 = [(1.0 - p["fS"]) * a / vL for a in alpha]
        Aface = (p["mx"][1] - p["mn"][1]) / 2.0 * (p["mx"][2] - p["mn"][2]) / 2.0
        nY, nZ = 2, 2
        cellV = dx * (p["mx"][1] - p["mn"][1]) / nY * (p["mx"][2] - p["mn"][2]) / nZ
        # each (y,z) lane sees one face of area Aface per x-plane; the probe
        # cell belongs to one lane, while pbmDiff sums all nY*nZ lanes.
        fluxScale = D * Aface / dx  # m3/s per face per unit difference
        def diff_step(n):
            delta = [0.0] * 5
            diffsum = 0.0
            for i in range(4):
                rate = fluxScale * (n[i + 1] - n[i])  # number/s per face
                diffsum += nY * nZ * abs(rate)
                delta[i] += dt * rate / cellV
                delta[i + 1] -= dt * rate / cellV
            return [n[i] + delta[i] for i in range(5)], diffsum
        n1d, diff1 = diff_step(n1)
        n2d, diff2 = diff_step(n2)
        check(close(f1["pbmN1"], n1d[2], 1e-9), "diff pbmN1 %.12g want %.12g"
              % (f1["pbmN1"], n1d[2]))
        check(close(f1["pbmN2"], n2d[2], 1e-9), "diff pbmN2")
        check(close(f1["pbmDiff"], diff1 + diff2, 1e-9), "diff pbmDiff")
        check(close(f1["NG1"], f0["NG1"], 1e-11)
              and close(f1["NG2"], f0["NG2"], 1e-11),
              "diff NG totals not conserved")
        check(f1["pbmDiff"] > 0.0, "diff should be nonzero")
        # 2x diffusivity linear twin
        diff2_t = diff_t.replace("diffusivity 0.001;", "diffusivity 0.002;", 1)
        check(diff2_t != diff_t, "diff2 edit failed")
        r2d, o2d = run(diff2_t, "diff2")
        fr2 = frames(o2d)
        check(r2d.returncode == 0 and len(fr2) == 2, "diff2 run failed")
        if len(fr2) == 2:
            n1e2, diff12 = diff_step([v for v in n1])
            # explicit: delta scales 2x -> use 2*D formula directly
            def diff_step_D(n, DD):
                delta = [0.0] * 5
                diffsum = 0.0
                fs = DD * Aface / dx
                for i in range(4):
                    rate = fs * (n[i + 1] - n[i])
                    diffsum += nY * nZ * abs(rate)
                    delta[i] += dt * rate / cellV
                    delta[i + 1] -= dt * rate / cellV
                return [n[i] + delta[i] for i in range(5)], diffsum
            n1d2, d1_2 = diff_step_D(n1, 2.0 * D)
            n2d2, d2_2 = diff_step_D(n2, 2.0 * D)
            check(close(fr2[1]["pbmN1"], n1d2[2], 1e-9), "diff2 probe n1")
            check(close(fr2[1]["pbmDiff"], d1_2 + d2_2, 1e-9), "diff2 pbmDiff")
            check(close(fr2[1]["pbmDiff"], 2.0 * (diff1 + diff2), 1e-9),
                  "diff2 flux not 2x")
            check(close(fr2[1]["pbmN1"] - n1[2], 2.0 * (f1["pbmN1"] - n1[2]), 1e-4),
                  "diff2 probe change not 2x")

    # ---------- combined nucleation + constant kernel ----------
    combo_t = edit_pbm(BASE, pbm_text(nuc=J, kernel="constant", coeff=Kc))
    rc_, combo_out = run(combo_t, "combo")
    fcombo = frames(combo_out)
    check(rc_.returncode == 0 and len(fcombo) == 2, "combo run failed")
    if len(fcombo) == 2:
        f0, f1 = fcombo
        n1a = n1_0 + dt * J
        lam = min(1.0, 1.0 / (dt * ratio * Kc * n1a))
        rc = lam * dt * Kc * n1a * n1a
        n1e = n1a - ratio * rc
        n2e = n2_0 + rc
        check(close(f1["pbmN1"], n1e, 1e-10), "combo pbmN1")
        check(close(f1["pbmN2"], n2e, 1e-10), "combo pbmN2")
        check(close(f1["pbmCoal"], rc * V / dt, 1e-9), "combo coal")
        check(close(f1["amax"], p["alpha0"] + dt * J * vS, 1e-12),
              "combo alpha")
        check(close(f1["pbmNucMass"], p["rhoG"] * J * vS * V, 1e-12),
              "combo nuc mass")

    # ---------- loud refusals ----------
    refusals = [
        (edit_pbm(BASE, pbm_text().replace("    }", "        foo 1;\n    }")),
         "sizeGroups pbm: unknown key 'foo'", "unk_key"),
        (edit_pbm(BASE, pbm_text(kernel="frank", coeff=1.0)),
         "pbm coalescenceKernel 'frank' is unknown", "unk_kernel"),
        (edit_pbm(BASE, pbm_text(nuc=-1)),
         "pbm nucleationRate must be finite and non-negative", "nuc_neg"),
        (edit_pbm(BASE, pbm_text(nuc="nan")),
         "pbm nucleationRate must be finite and non-negative", "nuc_nan"),
        (edit_pbm(BASE, pbm_text(diff=-1)),
         "pbm diffusivity must be finite and non-negative", "diff_neg"),
        (edit_pbm(BASE, pbm_text(diff="nan")),
         "pbm diffusivity must be finite and non-negative", "diff_nan"),
        (edit_pbm(BASE, pbm_text(kernel="constant")),
         "coalescenceKernel needs kernelCoefficient", "no_coeff"),
        (edit_pbm(BASE, pbm_text(kernel="constant", coeff=-1)),
         "pbm kernelCoefficient must be finite and non-negative", "coeff_neg"),
        (edit_pbm(BASE, pbm_text(kernel="constant", coeff="nan")),
         "pbm kernelCoefficient must be finite and non-negative", "coeff_nan"),
        (edit_pbm(BASE, pbm_text(kernel="turbulent", coeff=1e-3)),
         "turbulent kernel needs dissipation", "no_eps"),
        (edit_pbm(BASE, pbm_text(kernel="turbulent", coeff=1e-3, eps=0)),
         "turbulent kernel needs finite positive dissipation", "eps_zero"),
        (BASE.replace("    smallFraction 0.4;\n",
                      "    smallFraction 0.4;\n    coalescence 1e-10;\n", 1)
             .replace("coalescenceKernel none;",
                      "coalescenceKernel constant;\n        kernelCoefficient 1e-8;", 1),
         "cannot both be active", "both_coal"),
    ]
    for text, needle, tag in refusals:
        check(text != BASE, "refusal edit failed: " + tag)
        rx, ox = run(text, "refuse_" + tag)
        check(rx.returncode != 0 and needle in ox,
              "refusal '%s' not loud (rc=%d): %s"
              % (tag, rx.returncode, ox[-200:].replace("\n", " ")))

    if fails:
        print("eulerEuler PBM FAILED %d of %d checks:" % (len(fails), nchecks[0]))
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print("eulerEuler PBM OK (%d checks): nucleation + room limit, constant/"
          "turbulent kernels + limiter, conservative group diffusion + 2x D, "
          "combined ordering, absent twin, 12 loud refusals" % nchecks[0])


main()
