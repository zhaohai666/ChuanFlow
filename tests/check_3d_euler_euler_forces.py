#!/usr/bin/env python3
"""5.492: verify the Euler-Euler non-drag interphase forces (ESE).

The checker derives every arm from the two declared cases in its tmp
directory, runs the app, and re-derives the physics in Python:

  * virtual mass (cases/3dEulerEulerForces/case.dict):
    - uniform arm: the closed-form 2x2 pair with the added mass
        A_k = m_k + K dt + M, B = K dt + M, M = Cvm alphaG rhoL,
        rhs_G = m_G gR_G - M S, rhs_L = m_L gR_L + M S, S = UL - UG
      is replayed step by step to 1e-9, the mixture momentum
      m_G UG + m_L UL is invariant, the slip decays as
      lambda_vm^n with lambda_vm = (mu+M)/(mu+M+Kdt) (slower than
      lambda_0 = mu/(mu+Kdt)), and coefficient 0 / an absent block are
      byte-identical to each other and to the classic drag pair;
    - buoyancy-slip arm (gravity + declared dpdz = -rho_mix g, zero
      initial momentum): the slip follows S_n = S*(1 - lambda^n) with the
      terminal S* = -alphaG alphaL (rhoL-rhoG) g / K of the drag kernel
      (virtual mass changes the transient, not the terminal slip);
  * lift (cases/3dEulerEulerLift/case.dict, equal-density closure arm):
    - the linear shear UL_x = gamma y seeded by fields ULgrad gives the
      discrete curl (0,0,-gamma) on the interior probe cell, so
        Cl = (3/(2pi)) 6.46 sqrt((muL/rhoL)/|omega|) / d,
        F_G = Cl alphaG rhoL ((UL-UG) x omega),
      and the step-1 probe velocities replay the momentum response + drag
      pair closed form: gas pushed toward the faster carrier (+y), liquid
      opposite, mixture momentum unchanged, p still zero;
    - `saffmanMei` multiplies Cl by Mei's f(Re, Sr) in both Re <= 40 and
      Re > 40 (two declared diameters), each replayed from the vtu-free
      stdout probe; both differ from pure Saffman at the same diameter;
    - added virtual mass on top of lift replays the combined 2x2 pair;
    - zero slip / zero carrier vorticity arms stay exactly uniform;
  * refusals: unknown lift model, missing / non-positive lift diameter,
    negative virtual mass, virtualMass block without coefficient, a
    ULgrad row of the wrong length.

usage: check_3d_euler_euler_forces.py <binary> <vm_case.dict> <lift_case.dict> <tmpdir>
"""
import math
import os
import re
import subprocess
import sys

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


def replace_block(text, name, body):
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
                return text[:m.start()] + name + "\n{\n" + body + "\n}" + text[j + 1:]
    raise RuntimeError("unclosed block " + name)


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz (" + NUM +
    r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM + r") massL (" +
    NUM + r") cont (" + NUM + r") alphaCent (" + NUM + r")")
SUF_RE = re.compile(
    r" UGx (" + NUM + r") UGy (" + NUM + r") ULx (" + NUM + r") ULy (" + NUM + r")")


def run(binary, text, tmpdir, tag):
    path = os.path.join(tmpdir, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([binary, path], capture_output=True, text=True, cwd=tmpdir)
    return r, path


def frames(stdout):
    out = []
    for line in stdout.splitlines():
        m = EE_RE.search(line)
        if m:
            f = {"t": float(m.group(1)), "amax": float(m.group(2)),
                 "ugz": float(m.group(3)), "ulz": float(m.group(4)),
                 "dpdz": float(m.group(5)), "amin": float(m.group(6)),
                 "massG": float(m.group(7)), "massL": float(m.group(8)),
                 "cont": float(m.group(9)), "suffix": False}
            s = SUF_RE.search(line)
            if s:
                f["ugx"] = float(s.group(1))
                f["ugy"] = float(s.group(2))
                f["ulx"] = float(s.group(3))
                f["uly"] = float(s.group(4))
                f["suffix"] = True
            out.append(f)
    return out


def common_checks(fr, tag):
    check(len(fr) >= 2, tag + ": no EE frames")
    if not fr:
        return
    m0, l0 = fr[0]["massG"], fr[0]["massL"]
    for i, f in enumerate(fr):
        check(-1e-13 <= f["amin"] and f["amax"] <= 1.0 + 1e-13,
              "%s frame %d: alphaG outside [0,1]: [%g, %g]"
              % (tag, i, f["amin"], f["amax"]))
        check(abs(f["massG"] - m0) <= 1e-10 * max(abs(m0), 1e-300)
              and abs(f["massL"] - l0) <= 1e-10 * max(abs(l0), 1e-300),
              "%s frame %d: phase mass moved: %g/%g vs %g/%g"
              % (tag, i, f["massG"], f["massL"], m0, l0))


def pair_update(ug, ul, mG, mL, K, dt, M, fG=0.0, fL=0.0):
    """One uniform cell's per-phase momentum step: pressure-free responses
    gR_k = U_k + dt f_k / m_k (gravity/dpdz/lift already folded into f),
    then the closed-form pair with drag K and added mass M."""
    Kdt = K * dt
    gRG = ug + dt * fG / mG
    gRL = ul + dt * fL / mL
    if M > 0.0:
        AG = mG + Kdt + M
        AL = mL + Kdt + M
        B = Kdt + M
        det = AG * AL - B * B
        S = ul - ug  # step-start slip
        rhsG = mG * gRG - M * S
        rhsL = mL * gRL + M * S
        return (AL * rhsG + B * rhsL) / det, (B * rhsG + AG * rhsL) / det
    a = Kdt / mG
    b = Kdt / mL
    D = 1.0 + a + b
    return ((1.0 + b) * gRG + a * gRL) / D, (b * gRG + (1.0 + a) * gRL) / D


def vm_params(vm_text):
    fl = block_body(vm_text, "fluid")
    rhoG = scalar_in(fl, "rhoG")
    rhoL = scalar_in(fl, "rhoL")
    aG = scalar_in(block_body(vm_text, "fields"), "alphaG0")
    beta = scalar_in(block_body(vm_text, "drag"), "beta")
    rd = block_body(vm_text, "run")
    dt = scalar_in(rd, "dt")
    steps = int(scalar_in(rd, "steps"))
    return rhoG, rhoL, aG, beta, dt, steps


def lift_params(lift_text):
    fl = block_body(lift_text, "fluid")
    rhoG = scalar_in(fl, "rhoG")
    rhoL = scalar_in(fl, "rhoL")
    muL = scalar_in(fl, "muL")
    fd = block_body(lift_text, "fields")
    aG = scalar_in(fd, "alphaG0")
    beta = scalar_in(block_body(lift_text, "drag"), "beta")
    ld = block_body(lift_text, "lift")
    model = re.search(r"\bmodel\s+([A-Za-z0-9_]+)\s*;", ld).group(1)
    diameter = scalar_in(ld, "diameter") if re.search(r"\bdiameter\b", ld) else 0.0
    rd = block_body(lift_text, "run")
    dt = scalar_in(rd, "dt")
    steps = int(scalar_in(rd, "steps"))
    gd = block_body(fd, "ULgrad") if "ULgrad" in fd else ""
    rows = {}
    for name in ("x", "y", "z"):
        if gd:
            rows[name] = vec_in(gd, name)
        else:
            rows[name] = [0.0, 0.0, 0.0]
    geo = block_body(lift_text, "block")
    mn = vec_in(geo, "min")
    mx = vec_in(geo, "max")
    cells = [int(v) for v in vec_in(geo, "cells")]
    return dict(rhoG=rhoG, rhoL=rhoL, muL=muL, aG=aG, beta=beta, model=model,
                diameter=diameter, dt=dt, steps=steps, rows=rows,
                mn=mn, mx=mx, cells=cells)


def lift_probe(p, y_probe, cvm=0.0):
    """Closed-form step-1 probe state for the shear-lift arms. The probe cell
    is interior (j=4 of 9 in y), where the corrected Gauss gradient of the
    linear carrier profile is exactly (0, gamma, 0); so omega = (0,0,-gamma)
    and the lift source is F = (0, Cl alphaG rhoL gamma^2 y, 0). Equal
    densities leave the mixture flux unchanged, so p = 0 and the
    pressure-free responses are just the lift + old velocity."""
    rhoG = p["rhoG"]
    rhoL = p["rhoL"]
    muL = p["muL"]
    aG = p["aG"]
    gamma = p["rows"]["x"][1]  # UL_x = gamma * y
    slip = gamma * y_probe
    mG = aG * rhoG
    mL = (1.0 - aG) * rhoL
    cl0 = (3.0 / (2.0 * math.pi)) * 6.46 * math.sqrt((muL / rhoL) / gamma) / p["diameter"]
    cl = cl0
    re = rhoL * slip * p["diameter"] / muL
    sr = gamma * p["diameter"] / slip
    fcorr = 1.0
    if p["model"] == "saffmanMei":
        if re <= 40.0:
            fcorr = (1.0 - 0.3314 * math.sqrt(sr)) * math.exp(-re / 10.0) \
                    + 0.3314 * math.sqrt(sr)
        else:
            fcorr = 0.0524 * math.sqrt(sr * re)
        cl *= fcorr
    fy = cl * aG * rhoL * slip * gamma  # (slip x omega)_y = slip * gamma
    dt = p["dt"]
    K = p["beta"]
    Kdt = K * dt
    M = cvm * aG * rhoL
    # old fields at the probe: UG = 0, UL = (gamma y, 0, 0); lift = +y on
    # gas, -y on liquid; the implicit drag pair the same as pair_update
    gRG = [0.0, dt * fy / mG, 0.0]
    gRL = [slip, -dt * fy / mL, 0.0]
    oldS = [slip, 0.0, 0.0]
    ug = [0.0, 0.0, 0.0]
    ul = [0.0, 0.0, 0.0]
    for comp in range(2):
        if M > 0.0:
            AG = mG + Kdt + M
            AL = mL + Kdt + M
            B = Kdt + M
            det = AG * AL - B * B
            rhsG = mG * gRG[comp] - M * oldS[comp]
            rhsL = mL * gRL[comp] + M * oldS[comp]
            ug[comp] = (AL * rhsG + B * rhsL) / det
            ul[comp] = (B * rhsG + AG * rhsL) / det
        else:
            a = Kdt / mG
            b = Kdt / mL
            D = 1.0 + a + b
            ug[comp] = ((1.0 + b) * gRG[comp] + a * gRL[comp]) / D
            ul[comp] = (b * gRG[comp] + (1.0 + a) * gRL[comp]) / D
    diag = {"cl": cl, "cl0": cl0, "fy": fy, "re": re, "sr": sr, "fcorr": fcorr}
    return ug, ul, diag


if len(sys.argv) != 5:
    raise SystemExit("usage: check_3d_euler_euler_forces.py <binary> "
                     "<vm_case.dict> <lift_case.dict> <tmpdir>")
BINARY, VM_CASE, LIFT_CASE, TMP = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
os.makedirs(TMP, exist_ok=True)
VM_BASE = open(VM_CASE).read()
LIFT_BASE = open(LIFT_CASE).read()

# ===========================================================================
# A. virtual mass arms
# ===========================================================================
rhoG, rhoL, aG, beta, dt, steps = vm_params(VM_BASE)
Cvm = scalar_in(block_body(VM_BASE, "virtualMass"), "coefficient")
aL = 1.0 - aG
mG = aG * rhoG
mL = aL * rhoL

# ---- A1: base arm with Cvm = 0.5 ------------------------------------------
r, _ = run(BINARY, VM_BASE, TMP, "vmBase")
check(r.returncode == 0, "vmBase returned %d: %s"
      % (r.returncode, (r.stdout + r.stderr)[-400:]))
check("UGx" not in r.stdout, "vmBase: lift-none report must not carry the lift suffix")
fr = frames(r.stdout)
common_checks(fr, "vmBase")
check(len(fr) == steps + 1, "vmBase: %d frames != steps+1" % len(fr))
if len(fr) == steps + 1:
    M = Cvm * aG * rhoL
    ug, ul = fr[0]["ugz"], fr[0]["ulz"]
    P0 = mG * ug + mL * ul
    # characteristic momentum scale of the arm; the pair cancels the added-mass
    # terms to round-off (~1e-12 over 200 steps), so the invariant is judged
    # against that scale, not against the near-zero initial sum.
    P_scale = max(mG * abs(ug) + mL * abs(ul), 1.0)
    s0 = ul - ug
    mu = mG * mL / (mG + mL)
    Kdt = beta * dt
    lam = (mu + M) / (mu + M + Kdt)
    lam0 = mu / (mu + Kdt)
    for i in range(1, len(fr)):
        ugn, uln = pair_update(ug, ul, mG, mL, beta, dt, M)
        check(close(fr[i]["ugz"], ugn, 1e-9, 1e-12),
              "vmBase step %d: UGz %g != closed form %g" % (i, fr[i]["ugz"], ugn))
        check(close(fr[i]["ulz"], uln, 1e-9, 1e-12),
              "vmBase step %d: ULz %g != closed form %g" % (i, fr[i]["ulz"], uln))
        P = mG * fr[i]["ugz"] + mL * fr[i]["ulz"]
        check(abs(P - P0) <= 1e-10 * P_scale,
              "vmBase step %d: mixture momentum %g != invariant %g" % (i, P, P0))
        if i <= 20:
            s = fr[i]["ulz"] - fr[i]["ugz"]
            check(close(s, lam ** i * s0, 1e-9, 1e-13),
                  "vmBase step %d: slip %g != lambda_vm^i s0 %g"
                  % (i, s, lam ** i * s0))
        ug, ul = ugn, uln
    s_end = fr[-1]["ulz"] - fr[-1]["ugz"]
    check(close(s_end, lam ** steps * s0, 1e-9, 1e-12),
          "vmBase: final slip %g != lambda_vm^steps s0 %g"
          % (s_end, lam ** steps * s0))
    check(lam > lam0, "vmBase: virtual mass must slow the slip decay")

# ---- A2: coefficient 0 and absent block are the classic pair, identical --
vm_zero = VM_BASE.replace("coefficient 0.5;", "coefficient 0.0;")
vm_zero = vm_zero.replace("steps 200;", "steps 60;")
vm_absent = replace_block(vm_zero, "virtualMass", "")
# drop the (now empty) block entirely by removing its header text
vm_absent = re.sub(r"\nvirtualMass\s*\{\s*\}\s*", "\n", vm_absent)
r0, _ = run(BINARY, vm_zero, TMP, "vmZero")
r1, _ = run(BINARY, vm_absent, TMP, "vmAbsent")
check(r0.returncode == 0 and r1.returncode == 0, "vmZero/vmAbsent failed")
check(r0.stdout == r1.stdout,
      "vmZero vs absent block: default path is not byte-identical")
fz = frames(r0.stdout)
common_checks(fz, "vmZero")
check(len(fz) == 61, "vmZero: %d frames != 61" % len(fz))
if len(fz) == 61:
    ug, ul = fz[0]["ugz"], fz[0]["ulz"]
    a, b = beta * dt / mG, beta * dt / mL
    D = 1.0 + a + b
    maxe = 0.0
    for i in range(1, len(fz)):
        ugn = ((1.0 + b) * ug + a * ul) / D
        uln = (b * ug + (1.0 + a) * ul) / D
        maxe = max(maxe, abs(fz[i]["ugz"] - ugn), abs(fz[i]["ulz"] - uln))
        ug, ul = ugn, uln
    check(maxe <= 1e-9, "vmZero: classic drag pair mismatch %g" % maxe)

# ---- A3: buoyancy-slip transient & terminal slip with/without virtual mass
gmag = 9.81
rho_mix = aG * rhoG + aL * rhoL
Fb = aG * aL * (rhoL - rhoG) * gmag


def terminal_text(coeff, steps_n, report_n, dt_v):
    t = VM_BASE.replace("coefficient 0.5;", "coefficient %r;" % coeff)
    t = t.replace("UG (0 0 0.3);", "UG (0 0 0);")
    t = t.replace("UL (0 0 -0.000240480961923848);", "UL (0 0 0);")
    t = t.replace("gravity (0 0 0);", "gravity (0 0 -%r);" % gmag)
    t = t.replace("dpdz 0;", "dpdz %r;" % (-rho_mix * gmag))
    t = t.replace("steps 200;", "steps %d;" % steps_n)
    t = t.replace("dt 0.001;", "dt %r;" % dt_v)
    t = t.replace("reportEvery 1;", "reportEvery %d;" % report_n)
    return t


t_steps, t_rep, t_dt = 400, 10, dt
mu = mG * mL / (mG + mL)
Kdt = beta * t_dt
for coeff, tag in ((0.05, "vmTerminal"), (0.0, "vmTerminalZero")):
    text = terminal_text(coeff, t_steps, t_rep, t_dt)
    r, _ = run(BINARY, text, TMP, tag)
    check(r.returncode == 0, "%s returned %d: %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-400:]))
    fr = frames(r.stdout)
    common_checks(fr, tag)
    check(len(fr) == t_steps // t_rep + 1,
          "%s: %d frames != %d" % (tag, len(fr), t_steps // t_rep + 1))
    if not fr:
        continue
    Mv = coeff * aG * rhoL
    lam = (mu + Mv) / (mu + Mv + Kdt)
    Sstar = -Fb / beta
    ug, ul = 0.0, 0.0
    want = {}
    for n in range(1, t_steps + 1):
        ug, ul = pair_update(ug, ul, mG, mL, beta, t_dt, Mv, Fb, -Fb)
        if n % t_rep == 0 or n == t_steps:
            want[n] = (ug, ul)
    for i, f in enumerate(fr):
        n = round(f["t"] / t_dt)
        if n == 0:
            check(abs(f["ugz"]) <= 1e-14 and abs(f["ulz"]) <= 1e-14,
                  "%s: initial velocity not zero" % tag)
            continue
        check(n in want, "%s frame %d: unexpected time %g" % (tag, i, f["t"]))
        if n not in want:
            continue
        ugr, ulr = want[n]
        check(close(f["ugz"], ugr, 1e-9, 1e-11) and close(f["ulz"], ulr, 1e-9, 1e-11),
              "%s frame %d: (%g,%g) != closed form (%g,%g)"
              % (tag, i, f["ugz"], f["ulz"], ugr, ulr))
        Sn = f["ulz"] - f["ugz"]
        check(close(Sn, Sstar * (1.0 - lam ** n), 1e-9, 1e-12),
              "%s frame %d: slip %g != S*(1-lambda^n) %g"
              % (tag, i, Sn, Sstar * (1.0 - lam ** n)))
    if fr:
        send = fr[-1]["ulz"] - fr[-1]["ugz"]
        check(close(send, Sstar, 1e-6, 1e-8),
              "%s: terminal slip %g != -alphaG alphaL drho g/K = %g"
              % (tag, send, Sstar))
        # the transverse reports are zero (uniform z flow)
        if fr[-1]["suffix"]:
            check(abs(fr[-1]["ugy"]) < 1e-13 and abs(fr[-1]["uly"]) < 1e-13,
                  "%s: transverse velocity appeared" % tag)


# ===========================================================================
# B. lift arms
# ===========================================================================
lp = lift_params(LIFT_BASE)
rhoG, rhoL, aG = lp["rhoG"], lp["rhoL"], lp["aG"]
beta, dt, steps = lp["beta"], lp["dt"], lp["steps"]
mn, mx, cells = lp["mn"], lp["mx"], lp["cells"]
aG = lp["aG"]
gamma = lp["rows"]["x"][1]
dy = (mx[1] - mn[1]) / cells[1]
# probe cell: the box-centre cell nearest the centre; with 9 y-cells the
# middle row j=4 (y = mn + 4.5 dy) is the unique y, and x/z tie only
# between cells with identical fields (y-only profile)
y_probe = mn[1] + (cells[1] // 2 + 0.5) * dy
y_probe = 0.5 * (mn[1] + mx[1]) if cells[1] % 2 else y_probe
check(abs(y_probe - 0.045) < 1e-12, "lift case geometry changed: probe y=%g" % y_probe)


def run_lift(text, tag):
    r, _ = run(BINARY, text, TMP, tag)
    check(r.returncode == 0, "%s returned %d: %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-400:]))
    fr = frames(r.stdout)
    common_checks(fr, tag)
    check(len(fr) == steps + 1, "%s: %d frames != steps+1" % (tag, len(fr)))
    for f in fr:
        check(f["suffix"], "%s: lift-active report lacks the probe suffix" % tag)
    return fr


def check_lift_arm(tag, text, cvm=0.0, tol=1e-6, abs_tol=1e-9):
    p = lift_params(text)
    yp = p["mn"][1] + (p["cells"][1] // 2 + 0.5) * (p["mx"][1] - p["mn"][1]) / p["cells"][1]
    fr = run_lift(text, tag)
    if len(fr) < steps + 1 or not fr[0]["suffix"]:
        return None
    ug_pred, ul_pred, diag = lift_probe(p, yp, cvm)
    # t=0 seed: UG = 0, UL = (gamma*y, 0, 0)
    f0 = fr[0]
    check(abs(f0["ugx"]) <= 1e-14 and abs(f0["ugy"]) <= 1e-14
          and abs(f0["ulx"] - gamma * yp) <= 1e-12
          and abs(f0["uly"]) <= 1e-14,
          "%s: initial probe seed wrong (%g,%g,%g,%g)"
          % (tag, f0["ugx"], f0["ugy"], f0["ulx"], f0["uly"]))
    f = fr[-1]
    check(abs(f["dpdz"]) <= 1e-12,
          "%s: equal-density lift arm must keep p=0 (dpdz %g)" % (tag, f["dpdz"]))
    check(abs(f["cont"]) <= 1e-6,
          "%s: mixture continuity error %g" % (tag, f["cont"]))
    check(close(f["amax"], aG, 1e-10, 1e-13) and close(f["amin"], aG, 1e-10, 1e-13),
          "%s: alphaG moved on the first step" % tag)
    checks = (("ugx", ug_pred[0]), ("ugy", ug_pred[1]),
              ("ulx", ul_pred[0]), ("uly", ul_pred[1]))
    for key, pred in checks:
        check(close(f[key], pred, tol, abs_tol),
              "%s: probe %s %g != closed form %g" % (tag, key, f[key], pred))
    # lift direction and equal-and-opposite momentum on the probe
    check(f["ugy"] > 0.0 and f["uly"] < 0.0,
          "%s: lift direction wrong (UGy %g, ULy %g)" % (tag, f["ugy"], f["uly"]))
    mG = aG * rhoG
    mL = (1.0 - aG) * rhoL
    scale = mG * abs(f["ugy"]) + mL * abs(f["uly"])
    res = abs(mG * f["ugy"] + mL * f["uly"])
    check(res <= 1e-6 * max(scale, 1e-12),
          "%s: lift pair mixture momentum %g not conserved (scale %g)"
          % (tag, res, scale))
    return fr, diag


# ---- B1: Saffman arm -------------------------------------------------------
res = check_lift_arm("liftSaffman", LIFT_BASE)
if res:
    diag = res[1]
    check(diag["fy"] > 0, "liftSaffman: non-positive lift force")

# ---- B2: Saffman-Mei in both Reynolds branches ----------------------------
for tag, diam, branch in (("liftMeiLow", 0.00005, "le40"),
                          ("liftMeiHigh", 0.0002, "gt40")):
    txt = LIFT_BASE.replace("model saffman;", "model saffmanMei;")
    txt = txt.replace("diameter 0.002;", "diameter %r;" % diam)
    res = check_lift_arm(tag, txt, tol=2e-6, abs_tol=1e-9)
    if res:
        fr, diag = res
        if branch == "le40":
            check(diag["re"] <= 40.0, "%s: Re %g not in the <=40 branch"
                  % (tag, diag["re"]))
        else:
            check(diag["re"] > 40.0, "%s: Re %g not in the >40 branch"
                  % (tag, diag["re"]))
        # Mei correction must change the force vs pure Saffman at that d
        txt0 = txt.replace("model saffmanMei;", "model saffman;")
        r0, _ = run(BINARY, txt0, TMP, tag + "_pure")
        fr0 = frames(r0.stdout)
        if len(fr0) >= 2:
            base_uy = fr0[-1]["ugy"]
            mei_uy = fr[-1]["ugy"]
            check(abs(mei_uy - base_uy) > 0.02 * max(abs(base_uy), abs(mei_uy)),
                  "%s: Mei arm equals pure Saffman" % tag)

# ---- B3: lift + virtual mass combined pair --------------------------------
txt_vm = LIFT_BASE.replace(
    "drag\n{\n    model constant;\n    beta  1200.0;\n}",
    "drag\n{\n    model constant;\n    beta  1200.0;\n}\n\nvirtualMass\n{\n    coefficient 0.5;\n}")
check("virtualMass" in txt_vm, "lift+vm: could not add the virtualMass block")
res_vm = check_lift_arm("liftVirtualMass", txt_vm, cvm=0.5, tol=2e-6, abs_tol=1e-9)
if res:
    check(res[1]["fy"] > 0, "lift+vm: force sanity")
    if res_vm:
        check(abs(res_vm[0][-1]["ugy"] - res[0][-1]["ugy"])
              > 0.02 * abs(res[0][-1]["ugy"]),
              "liftVirtualMass: added mass did not change the step")

# ---- B4: zero slip and zero carrier vorticity stay uniform ----------------
uni = LIFT_BASE.replace("UG (0 0 0);", "UG (0 0 0.1);")
uni = uni.replace("UL (0 0 0);", "UL (0 0 0.1);")
uni = replace_block(uni, "fields", re.sub(
    r"ULgrad\s*\{[^}]*\}", "", block_body(uni, "fields")))
fr = run_lift(uni, "liftUniformSlip")
if fr:
    f = fr[-1]
    for key, inv in (("ugx", 0.0), ("ugy", 0.0), ("ulx", 0.0), ("uly", 0.0)):
        check(abs(f[key] - inv) <= 1e-13, "liftUniformSlip: %s = %g" % (key, f[key]))
    check(abs(f["ugz"] - 0.1) <= 1e-13 and abs(f["ulz"] - 0.1) <= 1e-13,
          "liftUniformSlip: axial velocity moved (%g, %g)" % (f["ugz"], f["ulz"]))

noshear = LIFT_BASE.replace("UG (0 0 0);", "UG (0 0 0.3);")
noshear = replace_block(noshear, "fields", re.sub(
    r"ULgrad\s*\{[^}]*\}", "", block_body(noshear, "fields")))
fr = run_lift(noshear, "liftNoShear")
if len(fr) == steps + 1:
    f = fr[-1]
    check(abs(f["ugy"]) <= 1e-12 and abs(f["uly"]) <= 1e-12,
          "liftNoShear: lift acted without carrier vorticity (%g, %g)"
          % (f["ugy"], f["uly"]))
    # uniform z drag pair still applies
    mG = aG * rhoG
    mL = (1.0 - aG) * rhoL
    ugn, uln = pair_update(0.3, 0.0, mG, mL, beta, dt, 0.0)
    check(close(f["ugz"], ugn, 1e-9, 1e-12) and close(f["ulz"], uln, 1e-9, 1e-12),
          "liftNoShear: drag pair mismatch (%g,%g) vs (%g,%g)"
          % (f["ugz"], f["ulz"], ugn, uln))

# ===========================================================================
# C. refusals
# ===========================================================================
lift_unknown = LIFT_BASE.replace("model saffman;", "model tomiyama;")
lift_nodiam = LIFT_BASE.replace("    diameter 0.002;\n", "")
lift_zerodiam = LIFT_BASE.replace("diameter 0.002;", "diameter 0.0;")
lift_badrow = LIFT_BASE.replace("x (0 10 0);", "x (0 10);")
vm_neg = VM_BASE.replace("coefficient 0.5;", "coefficient -0.5;")
vm_nocoeff = replace_block(VM_BASE, "virtualMass", "")
refusals = [
    (vm_neg, "virtualMass coefficient must be finite and non-negative", "vm_neg"),
    (vm_nocoeff, "missing required key 'coefficient'", "vm_nocoeff"),
    (lift_unknown, "lift model 'tomiyama' is unknown", "lift_unknown"),
    (lift_nodiam, "lift needs a declared positive dispersed diameter", "lift_nodiam"),
    (lift_zerodiam, "lift needs a declared positive dispersed diameter", "lift_zerodiam"),
    (lift_badrow, "fields ULgrad.x needs three components", "lift_badrow"),
]
for text, needle, tag in refusals:
    r, _ = run(BINARY, text, TMP, "refuse_" + tag)
    check(r.returncode != 0 and needle in (r.stdout + r.stderr),
          "refusal '%s' not raised loudly (rc=%d): %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-200:]))

if fails:
    print("eulerEuler forces FAILED %d checks:" % len(fails))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)

print("eulerEuler forces OK (%d checks): virtual mass closed-form 2x2 pair replay to 1e-9 "
      "with momentum invariant and lambda_vm=(mu+M)/(mu+M+Kdt) decay; terminal "
      "slip -alphaG alphaL drho g/K reached with/without added mass; coefficient "
      "0 and absent block byte-identical; Saffman and Saffman-Mei (Re<=40 and "
      "Re>40) probe replay of the lift + drag pair with p=0 and conserved "
      "mixture momentum; lift+virtual-mass combined pair; uniform/zero-shear "
      "identities; 6 loud refusals" % nchecks[0])
