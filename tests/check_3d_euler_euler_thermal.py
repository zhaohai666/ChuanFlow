#!/usr/bin/env python3
"""5.494: verify the Euler-Euler interphase heat transfer / phase change.

The checker derives every arm from cases/3dEulerEulerThermal/case.dict by
rewriting blocks in its tmp directory, runs the app, and re-derives the step
in closed form without trusting the solver:

  * sensible exchange (phaseChange none): Ranz & Marshall
      Nu_k = 2 + 0.6 Re^(1/2) Pr_k^(1/3),  H_L = 6 alphaG Nu_L kL / d^2,
    implicit conservative pair
      a = H dt / C_G, b = H dt / C_L, D = 1 + a + b,
      TG' = ((1+b) TG + a TL)/D, TL' = (b TG + (1+a) TL)/D
    replayed over all 10 zero-slip frames (Re = 0 -> Nu = 2 exactly), the
    weighted sum C_G TG + C_L TL conserved and the difference decaying as
    D^(-n); nonzero-slip arm replays the Re-correlated Nu at the declared
    slip and checks kG is unused; kG-variation stdout EE lines identical;
  * thermal phase change (phaseChange thermal, equal-density limit rhoG =
    rhoL = 1000 so the volume source is zero): two-resistance interface at
    Tsat with
      q_L = H_L (TL - Tsat), q_G = H_G (TG - Tsat),
      m_dot = (q_L + q_G) / (L - cpL (TL - Tsat)),
      M_L' = M_L - dt m_dot,  E_L' = M_L cpL x - dt (q_L + m_dot cpL x),
      M_G' = M_G + dt m_dot,  E_G' = M_G (L + cpG y) - dt q_G + dt m_dot L,
      x' = E_L'/(M_L' cpL), y' = (E_G'/M_G' - L)/cpG,
      alphaG' = alphaG + dt m_dot / rhoG
    replayed over 4 evaporation frames, 4 condensation frames and a
    superheated-gas-at-Tsat-liquid arm (TL pinned to Tsat, TG cools,
    m_dot > 0): probe TG/TL, alphaGmax, massG/massL and the total source
    rate sum(m_dot V) all match; the local two-phase enthalpy E_L + E_G
    is conserved to 1e-9 per step;
  * realistic density arm (rhoG 0.6, rhoL 998): probe TG/TL/m_dot and the
    alphaG source alphaG + dt m_dot/rhoG match the explicit closed form;
    with a top-outlet / side-wall box the volume source m_dot(1/rhoG -
    1/rhoL) drives the probe flow up for evaporation (UGz > 0) and down
    for condensation (UGz < 0) -- the sign of the continuity source;
  * defaults/absent: no block vs model none stdout byte-identical and no
    TG/TL/mdot report suffix;
  * refusals: unknown model / phaseChange, missing diameter, non-positive
    cp/k, thermal without a heat-transfer model, thermal missing Tsat /
    latentHeat, heatTransfer without TG0/TL0, and a runtime liquid bulk
    enthalpy reaching latentHeat.

usage: check_3d_euler_euler_thermal.py <binary> <thermal_case.dict> <tmpdir>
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


def remove_block(text, name):
    text = replace_block(text, name, "")
    return re.sub(r"\n" + name + r"\s*\{\s*\}\s*", "\n", text)


EE_RE = re.compile(
    r"EE (" + NUM + r") alphaGmax (" + NUM + r") UGz (" + NUM + r") ULz (" + NUM +
    r") dpdz (" + NUM + r") alphaGmin (" + NUM + r") massG (" + NUM + r") massL (" +
    NUM + r") cont (" + NUM + r") alphaCent (" + NUM + r")")
THERM_RE = re.compile(
    r" TG (" + NUM + r") TL (" + NUM + r")(?: mdot (" + NUM + r"))?")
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
                 "cont": float(m.group(9)), "acent": float(m.group(10)),
                 "thermal": False, "mdot": None}
            tm = THERM_RE.search(line)
            if tm:
                f["TG"] = float(tm.group(1))
                f["TL"] = float(tm.group(2))
                if tm.group(3) is not None:
                    f["mdot"] = float(tm.group(3))
                f["thermal"] = True
            out.append(f)
    return out


def ee_lines(stdout):
    return [l for l in stdout.splitlines() if l.startswith("EE ")]


def parse_case(text):
    geo = block_body(text, "block")
    p = {"mn": vec_in(geo, "min"), "mx": vec_in(geo, "max"),
         "cells": [int(v) for v in vec_in(geo, "cells")]}
    fl = block_body(text, "fluid")
    p["rhoG"] = scalar_in(fl, "rhoG")
    p["rhoL"] = scalar_in(fl, "rhoL")
    p["muG"] = scalar_in(fl, "muG")
    p["muL"] = scalar_in(fl, "muL")
    fd = block_body(text, "fields")
    p["aG"] = scalar_in(fd, "alphaG0")
    p["UG0"] = vec_in(fd, "UG")
    p["UL0"] = vec_in(fd, "UL")
    p["TG0"] = scalar_in(fd, "TG0")
    p["TL0"] = scalar_in(fd, "TL0")
    rd = block_body(text, "run")
    p["dt"] = scalar_in(rd, "dt")
    p["steps"] = int(scalar_in(rd, "steps"))
    ht = block_body(text, "heatTransfer")
    p["model"] = re.search(r"\bmodel\s+([A-Za-z0-9_]+)\s*;", ht).group(1)
    p["diameter"] = scalar_in(ht, "diameter")
    p["cpG"] = scalar_in(ht, "cpG")
    p["cpL"] = scalar_in(ht, "cpL")
    p["kG"] = scalar_in(ht, "kG")
    p["kL"] = scalar_in(ht, "kL")
    p["phaseChange"] = re.search(r"\bphaseChange\s+([A-Za-z0-9_]+)\s*;",
                                 ht).group(1)
    p["Tsat"] = scalar_in(ht, "Tsat")
    p["latentHeat"] = scalar_in(ht, "latentHeat")
    p["vol"] = 1.0
    for i in range(3):
        p["vol"] *= p["mx"][i] - p["mn"][i]
    return p


def nu_rm(re_, pr):
    return 2.0 + 0.6 * math.sqrt(re_) * pr ** (1.0 / 3.0)


def sensible_step(TG, TL, p):
    aG = p["aG"]
    CG = aG * p["rhoG"] * p["cpG"]
    CL = (1.0 - aG) * p["rhoL"] * p["cpL"]
    slip = [p["UL0"][i] - p["UG0"][i] for i in range(3)]
    mag = math.sqrt(sum(s * s for s in slip))
    re_ = p["rhoL"] * mag * p["diameter"] / p["muL"]
    prL = p["cpL"] * p["muL"] / p["kL"]
    HL = 6.0 * aG * nu_rm(re_, prL) * p["kL"] / p["diameter"] ** 2
    a = HL * p["dt"] / CG
    b = HL * p["dt"] / CL
    D = 1.0 + a + b
    TGn = ((1.0 + b) * TG + a * TL) / D
    TLn = (b * TG + (1.0 + a) * TL) / D
    return TGn, TLn, D, CG, CL


def pc_step(aG, TG, TL, p):
    x = TL - p["Tsat"]
    y = TG - p["Tsat"]
    slip = [p["UL0"][i] - p["UG0"][i] for i in range(3)]
    mag = math.sqrt(sum(s * s for s in slip))
    re_ = p["rhoL"] * mag * p["diameter"] / p["muL"]
    prG = p["cpG"] * p["muG"] / p["kG"]
    prL = p["cpL"] * p["muL"] / p["kL"]
    HL = 6.0 * aG * nu_rm(re_, prL) * p["kL"] / p["diameter"] ** 2
    HG = 6.0 * aG * nu_rm(re_, prG) * p["kG"] / p["diameter"] ** 2
    qL = HL * x
    qG = HG * y
    mdot = (qL + qG) / (p["latentHeat"] - p["cpL"] * x)
    ML = (1.0 - aG) * p["rhoL"]
    MG = aG * p["rhoG"]
    MLn = ML - p["dt"] * mdot
    MGn = MG + p["dt"] * mdot
    EL = ML * p["cpL"] * x - p["dt"] * (qL + mdot * p["cpL"] * x)
    EG = (MG * (p["latentHeat"] + p["cpG"] * y)
          - p["dt"] * qG + p["dt"] * mdot * p["latentHeat"])
    TLn = p["Tsat"] + EL / (MLn * p["cpL"])
    TGn = p["Tsat"] + (EG / MGn - p["latentHeat"]) / p["cpG"]
    aGn = aG + p["dt"] * mdot / p["rhoG"]
    return {"aG": aGn, "TG": TGn, "TL": TLn, "mdot": mdot,
            "E_before": ML * p["cpL"] * x + MG * (p["latentHeat"] + p["cpG"] * y),
            "E_after": (MLn * p["cpL"] * (TLn - p["Tsat"])
                        + MGn * (p["latentHeat"] + p["cpG"] * (TGn - p["Tsat"]))),
            "qL": qL, "qG": qG}


if len(sys.argv) != 4:
    raise SystemExit("usage: check_3d_euler_euler_thermal.py <binary> "
                     "<thermal_case.dict> <tmpdir>")
BINARY, CASE, TMP = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(TMP, exist_ok=True)
BASE = open(CASE).read()

# ---- A: sensible-only base arm, 10 zero-slip frames ------------------------
p = parse_case(BASE)
r_base, _ = run(BINARY, BASE, TMP, "sensBase")
r = r_base
check(r.returncode == 0, "sensBase rc=%d: %s" % (r.returncode, (r.stdout + r.stderr)[-300:]))
fr = frames(r.stdout)
check(len(fr) == p["steps"] + 1, "sensBase: %d frames != steps+1" % len(fr))
if fr:
    check(all(f["thermal"] for f in fr), "sensBase: missing TG/TL suffix")
    check(all(f["mdot"] is None for f in fr),
          "sensBase: mdot suffix appears without phase change")
    TG, TL = p["TG0"], p["TL0"]
    CG = p["aG"] * p["rhoG"] * p["cpG"]
    CL = (1.0 - p["aG"]) * p["rhoL"] * p["cpL"]
    sum0 = CG * TG + CL * TL
    prev_dT = TG - TL
    # frame t = n*dt is the state after n steps
    for n, f in enumerate(fr):
        if n > 0:
            TGn, TLn, D, _, _ = sensible_step(TG, TL, p)
            TG, TL = TGn, TLn
        check(close(f["TG"], TG, 1e-6, 1e-7) and close(f["TL"], TL, 1e-6, 1e-7),
              "sensBase frame %d: TG/TL %g/%g != closed form %g/%g"
              % (n, f["TG"], f["TL"], TG, TL))
        check(close(CG * f["TG"] + CL * f["TL"], sum0, 1e-9, 1e-9),
              "sensBase frame %d: weighted sensible sum not conserved" % n)
        if n > 0:
            check(close((f["TG"] - f["TL"]) / prev_dT, D ** (-1), 1e-5, 1e-9)
                  if abs(prev_dT) > 1e-12 else True,
                  "sensBase frame %d: difference decay != 1/D" % n)
            prev_dT = f["TG"] - f["TL"]
        check(abs(f["dpdz"]) <= 1e-12 and abs(f["cont"]) <= 1e-12,
              "sensBase frame %d: p/cont moved (dpdz %g cont %g)"
              % (n, f["dpdz"], f["cont"]))
        check(abs(f["amax"] - p["aG"]) <= 1e-12,
              "sensBase frame %d: alpha moved without phase change" % n)
    # analytic D consistency: Nu_L(Re=0) = 2, H = 12 alphaG kL / d^2
    H0 = 12.0 * p["aG"] * p["kL"] / p["diameter"] ** 2
    D0 = (1.0 + H0 * p["dt"] / (p["aG"] * p["rhoG"] * p["cpG"])
          + H0 * p["dt"] / ((1.0 - p["aG"]) * p["rhoL"] * p["cpL"]))
    check(close(D0, sensible_step(p["TG0"], p["TL0"], p)[2], 1e-12),
          "sensBase: Nu=2 H sanity mismatch")

# ---- B: nonzero-slip arm: Re-correlated Nu at the declared slip -------------
slip_txt = BASE.replace("UL (0 0 0);", "UL (0 0 0.3);").replace("steps 10;", "steps 1;")
ps = parse_case(slip_txt)
r, _ = run(BINARY, slip_txt, TMP, "sensSlip")
check(r.returncode == 0, "sensSlip rc=%d" % r.returncode)
fr = frames(r.stdout)
if len(fr) == 2:
    TGn, TLn, Dt, _, _ = sensible_step(ps["TG0"], ps["TL0"], ps)
    f = fr[-1]
    check(close(f["TG"], TGn, 1e-5, 1e-6) and close(f["TL"], TLn, 1e-5, 1e-6),
          "sensSlip: TG/TL %g/%g != closed form %g/%g"
          % (f["TG"], f["TL"], TGn, TLn))
    # Re > 0 raises Nu above the Re = 0 value of 2, so the same step must
    # move TG measurably further toward TL than the zero-slip step
    re_ = ps["rhoL"] * 0.3 * ps["diameter"] / ps["muL"]
    check(re_ > 100.0, "sensSlip: expected a non-trivial Reynolds number")
    TG0_step = sensible_step(p["TG0"], p["TL0"], p)[0]
    check(abs(TGn - TG0_step) > 0.2 * abs(TG0_step - ps["TG0"]),
          "sensSlip: slip Re did not increase the exchange")

# kG unused in sensible-only mode: identical EE lines
kg_txt = BASE.replace("kG  0.025;", "kG  0.05;")
r1, _ = run(BINARY, kg_txt, TMP, "sensKG")
check(r1.returncode == 0 and ee_lines(r1.stdout) == ee_lines(r_base.stdout),
      "sensKG: kG must not affect sensible-only exchange")

# ---- C: thermal phase change, equal-density conservative arms --------------
BASE_THERM = BASE.replace("phaseChange none;", "phaseChange thermal;")
BASE_THERM = BASE_THERM.replace("steps 10;", "steps 4;")
EQD = BASE_THERM.replace("rhoG 0.6;", "rhoG 1000.0;").replace("rhoL 998.0;", "rhoL 1000.0;")


# frame n's mdot is the total source rate evaluated during step n, i.e. from
# the state at frame n-1. Replay with that pairing:
def check_pc_arm(tag, text, steps, tol=1e-6, check_energy=True):
    pp = parse_case(text)
    r, _ = run(BINARY, text, TMP, tag)
    check(r.returncode == 0, "%s rc=%d: %s" % (tag, r.returncode, (r.stdout + r.stderr)[-300:]))
    fr = frames(r.stdout)
    check(len(fr) == steps + 1, "%s: %d frames != %d" % (tag, len(fr), steps + 1))
    if len(fr) != steps + 1:
        return None
    check(all(f["thermal"] and f["mdot"] is not None for f in fr),
          "%s: missing TG/TL/mdot suffix" % tag)
    aG, TG, TL = pp["aG"], pp["TG0"], pp["TL0"]
    for n, f in enumerate(fr):
        if n == 0:
            check(close(f["TG"], TG, 1e-9, 1e-9)
                  and close(f["TL"], TL, 1e-9, 1e-9) and abs(f["mdot"]) == 0.0,
                  "%s frame 0: initial state mismatch" % tag)
            continue
        st = pc_step(aG, TG, TL, pp)
        if check_energy:
            scale = max(abs(st["E_before"]), abs(st["E_after"]), 1.0)
            check(abs(st["E_after"] - st["E_before"]) <= 1e-9 * scale,
                  "%s step %d: local enthalpy not conserved (%g)"
                  % (tag, n, st["E_after"] - st["E_before"]))
        aG, TG, TL = st["aG"], st["TG"], st["TL"]
        check(close(f["TG"], TG, tol, 1e-6) and close(f["TL"], TL, tol, 1e-6),
              "%s frame %d: TG/TL %g/%g != closed form %g/%g"
              % (tag, n, f["TG"], f["TL"], TG, TL))
        check(close(f["amax"], aG, tol, 1e-9) and close(f["amin"], aG, tol, 1e-9),
              "%s frame %d: alphaG %g/%g != closed form %g"
              % (tag, n, f["amax"], f["amin"], aG))
        check(close(f["massG"], aG * pp["rhoG"] * pp["vol"], 1e-6, 1e-12)
              and close(f["massL"], (1.0 - aG) * pp["rhoL"] * pp["vol"], 1e-6, 1e-12),
              "%s frame %d: phase masses %g/%g != alpha-implied" % (tag, n, f["massG"], f["massL"]))
        check(close(f["mdot"], st["mdot"] * pp["vol"], 1e-5, 1e-12),
              "%s frame %d: mdot %g != sum(m_dot V) %g"
              % (tag, n, f["mdot"], st["mdot"] * pp["vol"]))
    # equal-density arms keep p = 0 exactly (zero volume source)
    if pp["rhoG"] == pp["rhoL"]:
        check(all(abs(x["dpdz"]) <= 1e-12 and abs(x["cont"]) <= 1e-12 for x in fr),
              "%s: equal-density phase change must keep p = 0" % tag)
    return pp, fr


evap_txt = EQD.replace("TG0 380.0;", "TG0 375.15;").replace("TL0 350.0;", "TL0 378.15;")
res = check_pc_arm("pcEvap", evap_txt, 4)
if res:
    pp, fr = res
    check(fr[-1]["amax"] > pp["aG"] and fr[-1]["mdot"] > 0
          and fr[-1]["TL"] < pp["TL0"] and fr[-1]["amax"] > fr[0]["amax"],
          "pcEvap: expected evaporation (alphaG up, mdot > 0, TL down)")
cond_txt = EQD.replace("TG0 380.0;", "TG0 371.15;").replace("TL0 350.0;", "TL0 371.15;")
res = check_pc_arm("pcCond", cond_txt, 4)
if res:
    pp, fr = res
    check(fr[-1]["amax"] < pp["aG"] and fr[-1]["mdot"] < 0
          and fr[-1]["TL"] > pp["TL0"],
          "pcCond: expected condensation (alphaG down, mdot < 0, TL up)")
super_txt = EQD.replace("TG0 380.0;", "TG0 378.15;").replace("TL0 350.0;", "TL0 373.15;")
super_txt = super_txt.replace("steps 4;", "steps 3;")
res = check_pc_arm("pcSuper", super_txt, 3)
if res:
    pp, fr = res
    check(all(close(x["TL"], pp["Tsat"], 1e-9, 1e-9) for x in fr),
          "pcSuper: TL must stay pinned at Tsat (x = 0)")
    check(fr[-1]["TG"] < pp["TG0"] and fr[-1]["mdot"] > 0 and fr[-1]["amax"] > pp["aG"],
          "pcSuper: superheated gas must cool while evaporating (TG down, mdot > 0)")

# ---- D: realistic density: explicit closed form + volume-source sign ------
REAL = BASE_THERM.replace("steps 4;", "steps 1;").replace("dt 0.001;", "dt 1e-4;")
REAL = REAL.replace("TG0 380.0;", "TG0 374.15;").replace("TL0 350.0;", "TL0 375.15;")
res = check_pc_arm("pcReal", REAL, 1)
if res:
    pp, fr = res
    check(fr[-1]["amax"] > pp["aG"] and fr[-1]["mdot"] > 0,
          "pcReal: expected evaporation source")

# wall-bounded top-outlet box: the continuity volume source must push the
# probe flow up for evaporation (S_v > 0) and pull it down for condensation
WALL_GEO = """    xmin  { name west;   type wall; }
    xmax  { name east;   type wall; }
    ymin  { name south;  type wall; }
    ymax  { name north;  type wall; }
    zmin  { name bottom; type wall; }
    zmax  { name top;    type outlet; }"""
WALL_BOUNDS = """    inlet  { patches (); }
    outlet { patches (top); p 0; }
    walls  { patches (west east south north bottom); }"""


def to_wall_box(text):
    geo = block_body(text, "block")
    body = re.sub(r"\s*xmin\s*\{[^}]*\}\s*xmax\s*\{[^}]*\}\s*ymin\s*\{[^}]*\}\s*"
                  r"ymax\s*\{[^}]*\}\s*zmin\s*\{[^}]*\}\s*zmax\s*\{[^}]*\}",
                  "\n" + WALL_GEO + "\n", geo, count=1)
    t = replace_block(text, "block", body)
    return replace_block(t, "bounds", WALL_BOUNDS)


rw = to_wall_box(REAL)
r, _ = run(BINARY, rw, TMP, "pcRealWallEvap")
check(r.returncode == 0, "pcRealWallEvap rc=%d" % r.returncode)
fr = frames(r.stdout)
if len(fr) == 2:
    # the probe thermal state still follows the explicit closed form with
    # the density of the continuous liquid (volume source only moves flow)
    ppw = parse_case(rw)
    st = pc_step(ppw["aG"], ppw["TG0"], ppw["TL0"], ppw)
    check(close(fr[-1]["TG"], st["TG"], 1e-5, 1e-5)
          and close(fr[-1]["TL"], st["TL"], 1e-5, 1e-5),
          "pcRealWallEvap: thermal probe mismatch (%g,%g vs %g,%g)"
          % (fr[-1]["TG"], fr[-1]["TL"], st["TG"], st["TL"]))
    check(fr[-1]["ugz"] > 1e-3,
          "pcRealWallEvap: volume source must push flow out (+z), got UGz %g" % fr[-1]["ugz"])
rc = to_wall_box(REAL.replace("TG0 374.15;", "TG0 372.15;").replace("TL0 375.15;", "TL0 372.15;"))
r, _ = run(BINARY, rc, TMP, "pcRealWallCond")
check(r.returncode == 0, "pcRealWallCond rc=%d" % r.returncode)
fr = frames(r.stdout)
if len(fr) == 2:
    check(fr[-1]["ugz"] < -1e-3,
          "pcRealWallCond: condensation volume source must pull flow in (-z), got UGz %g"
          % fr[-1]["ugz"])

# ---- E: defaults and absent block byte identity ---------------------------
none_txt = replace_block(BASE, "heatTransfer", "model none;")
absent = remove_block(BASE, "heatTransfer")
r_none, _ = run(BINARY, none_txt, TMP, "heatNone")
r_abs, _ = run(BINARY, absent, TMP, "heatAbsent")
check(r_none.returncode == 0 and r_abs.returncode == 0,
      "heatNone/heatAbsent failed")
check(r_none.stdout == r_abs.stdout,
      "heatNone vs absent block: default path is not byte-identical")
check(" TG " not in r_none.stdout and " TL " not in r_none.stdout
      and " mdot " not in r_none.stdout,
      "heatNone: report carries the thermal suffix without heat transfer")

# ---- F: refusals ----------------------------------------------------------
refusals = [
    (BASE.replace("model ranzMarshall;", "model fourier;"),
     "heatTransfer model 'fourier' is unknown", "heat_model"),
    (BASE.replace("phaseChange none;", "phaseChange lee;"),
     "heatTransfer phaseChange 'lee' is unknown", "heat_pc"),
    (BASE.replace("    diameter 0.002;\n", ""),
     "ranzMarshall heatTransfer needs a declared positive dispersed diameter", "heat_nodiam"),
    (BASE.replace("cpL 4180.0;", "cpL 0.0;"),
     "heatTransfer cpG/cpL must be finite and positive", "heat_cpL"),
    (BASE.replace("kG  0.025;", "kG  -0.025;"),
     "heatTransfer kG/kL must be finite and positive", "heat_kG"),
    (replace_block(BASE, "heatTransfer",
                   "model none;\n    phaseChange thermal;\n    Tsat 373.15;\n    latentHeat 2.26e6;"),
     "phaseChange 'thermal' needs a declared heat transfer model", "heat_nomodel"),
    (BASE_THERM.replace("Tsat 373.15;", "Tsat 0.0;").replace("rhoG 0.6;", "rhoG 1000.0;").replace("rhoL 998.0;", "rhoL 1000.0;"),
     "heatTransfer Tsat must be finite and positive", "heat_tsat"),
    (BASE_THERM.replace("    latentHeat 2.26e6;\n", "").replace("rhoG 0.6;", "rhoG 1000.0;").replace("rhoL 998.0;", "rhoL 1000.0;"),
     "heatTransfer latentHeat must be finite and positive", "heat_latent"),
    (BASE.replace("    TG0 380.0;\n    TL0 350.0;\n", ""),
     "heatTransfer needs declared fields TG0 and TL0", "heat_notemp"),
]
for text, needle, tag in refusals:
    r, _ = run(BINARY, text, TMP, "refuse_" + tag)
    check(r.returncode != 0 and needle in (r.stdout + r.stderr),
          "refusal '%s' not raised loudly (rc=%d): %s"
          % (tag, r.returncode, (r.stdout + r.stderr)[-200:]))

# runtime refusal: liquid bulk enthalpy cpL (TL - Tsat) reaches latentHeat
bad = EQD.replace("TG0 380.0;", "TG0 373.15;").replace("TL0 350.0;", "TL0 973.15;")
bad = bad.replace("steps 4;", "steps 1;")
r, _ = run(BINARY, bad, TMP, "refuse_enthalpy")
check(r.returncode != 0 and "latentHeat must exceed the liquid bulk enthalpy"
      in (r.stdout + r.stderr),
      "refusal 'enthalpy' not raised loudly (rc=%d): %s"
      % (r.returncode, (r.stdout + r.stderr)[-200:]))

if fails:
    print("eulerEuler thermal FAILED %d checks:" % len(fails))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)

print("eulerEuler thermal OK (%d checks): Ranz-Marshall sensible pair replay "
      "(10 zero-slip frames, Re-correlated slip arm, kG-unused sensible "
      "identity), thermal phase-change enthalpy bookkeeping (evaporation, "
      "condensation, superheated gas), realistic-density source and volume-"
      "source flow sign, defaults/absent byte identity, 10 loud refusals"
      % nchecks[0])
