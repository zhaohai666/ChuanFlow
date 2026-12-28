#!/usr/bin/env python3
"""5.661 (P0): the 3D partner block carries a TRANSPORTED liquid fraction.

A single-path steady network (Src -> A -> X(3D) -> B -> Snk) injects a fixed
rate, so every arm is measured at EXACTLY the same q. The block declares
`detail { phases { transport yes; alphaInlet ...; rhoL; rhoG; gravity ...; } }`:
instead of a frozen alpha snapshot it solves a steady advection(-diffusion)
equation for the liquid fraction inside every SIMPLE sweep, against the flux
the momentum solve just produced. The momentum advects alpha and alpha prices
the momentum back through the mixed-density body force (and, with viscosityMix,
the face viscosity) -- the field-level two-way exchange.

With pure advection and a uniform inlet fraction the steady upwind transport
fills the duct with alphaInlet: alphaMean == alphaInlet to solver tolerance,
the outlet fraction equals the inlet, and the discrete alpha-flux imbalance
vanishes. The shipped alpha0 is deliberately different from alphaInlet so a
frozen field (which keeps alpha0) is unmistakably distinguished.

Every arm (including the frozen twin and the refusal probes) is derived from
the one shipped case into the SYSTEM temp directory.

usage: check_coupled_vof_transport.py <solver-binary> <case.dict>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE, encoding="utf-8").read()

fails = []


def check(what, ok, detail=""):
    print(f"{'ok:  ' if ok else 'FAIL:'} {what}" + (f" ({detail})" if detail else ""))
    if not ok:
        fails.append(what)


def close(what, got, want, tol, scale=None):
    s = abs(want) if scale is None else scale
    ok = abs(got - want) <= tol * max(s, 1e-30)
    check(what, ok, f"got={got:.12g} want={want:.12g} tol={tol:.3g}")
    return ok


def body(txt):
    return "\n".join(line.split("//")[0] for line in txt.splitlines())


def scalar(txt, key, default=0.0):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", txt)
    return float(m.group(1)) if m else default


def word(txt, key, default=""):
    m = re.search(r"\b" + re.escape(key) + r"\s+([A-Za-z0-9_]+)\s*;", txt)
    return m.group(1) if m else default


def numbers(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", txt)
    return [float(x) for x in m.group(1).split()] if m else []


def bracket(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        return ""
    start = m.end() - 1
    depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[start + 1:j]
    return ""


# ---- independent closed form, rebuilt from the case text ------------------
FB = body(BASE)
RHO = scalar(bracket(FB, "fluid"), "rho")
MU = scalar(bracket(FB, "fluid"), "mu")
BLOCK = bracket(FB, "block")
LO, HI = numbers(BLOCK, "min"), numbers(BLOCK, "max")
CELLS = numbers(BLOCK, "cells")
Q_IN = scalar(bracket(FB, "feed"), "rate")

AXIS, SIGN = 0, 1
for k, name in enumerate(("x", "y", "z")):
    if re.search(name + r"min\s*\{[^}]*type\s+inlet", FB):
        AXIS, SIGN = k, 1
    if re.search(name + r"max\s*\{[^}]*type\s+inlet", FB):
        AXIS, SIGN = k, -1
L = abs(HI[AXIS] - LO[AXIS])
NX = CELLS[AXIS]
L_MEAS = L * (NX - 1) / NX

PH = re.compile(r"    phases \{.*?\n    \}\n", re.S)
PH_BASE = bracket(body(BASE), "phases")
RHOL = scalar(PH_BASE, "rhoL") or RHO
RHOG = scalar(PH_BASE, "rhoG") or RHO
AIN = scalar(PH_BASE, "alphaInlet")
RHO_DECL = f"rhoL {RHOL}; rhoG {RHOG};"


def arm(text):
    return PH.sub("    phases {\n" + text + "\n    }\n", BASE)


def closed(txt):
    """(alphaMean, rhoMean, muMean, bodyDropPa) of the TRANSPORTED field.

    Pure advection with a uniform inlet fills the duct with alphaInlet, so the
    solved mean IS the inlet fraction -- not the initial alpha0. Rebuilt from
    the dict alone, never read off the solver.
    """
    ph = bracket(body(txt), "phases")
    if not ph.strip() or word(ph, "transport", "no") != "yes":
        return None
    rhoL = scalar(ph, "rhoL") or RHO
    rhoG = scalar(ph, "rhoG") or RHO
    muL = scalar(ph, "muL") or MU
    muG = scalar(ph, "muG") or MU
    a = scalar(ph, "alphaInlet", scalar(ph, "alpha0"))
    rhoM = a * rhoL + (1.0 - a) * rhoG
    muM = a * muL + (1.0 - a) * muG
    g = numbers(ph, "gravity") or [0.0, 0.0, 0.0]
    gFlow = g[AXIS] * SIGN
    drop = -rhoM * gFlow * L_MEAS
    mix = word(ph, "viscosityMix", "no") == "yes"
    return a, rhoM, muM, drop, (muM / MU if mix else 1.0)


def run(txt, tag):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    out = {}
    for line in r.stdout.splitlines():
        if "coupled solved" in line:
            out["dp"] = float(re.search(r"\bdp\s+([-+0-9.eE]+)", line).group(1))
            out["q"] = float(re.search(r"\bq\s+([-+0-9.eE]+)", line).group(1))
        elif "block seed" in line:
            for key in ("sweeps", "probeSlope", "probeSpread", "dpPa"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out[key] = float(m.group(1))
        elif "block phases seed" in line:
            for key in ("alphaMean", "rhoMean", "muMean", "bodyDrop"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out[key] = float(m.group(1))
        elif "block vof seed" in line:
            for key in ("alphaInlet", "alphaMean", "alphaOutlet",
                        "fluxImbalance", "bodyDrop"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out["vof_" + key] = float(m.group(1))
    return out


with tempfile.TemporaryDirectory(prefix="cf_vof_transport_") as TD:
    ARMS = {
        "plain": PH.sub("", BASE),
        # frozen twins: transport absent vs explicit `transport no`, both keep
        # the initial alpha0 -- the byte-identical default of this increment.
        "frozen": arm(f"        {RHO_DECL} alpha0 0.2; gravity ( -2 0 0 );"),
        "frozen_no": arm(f"        {RHO_DECL} alpha0 0.2; transport no; "
                         "gravity ( -2 0 0 );"),
        "main": BASE,
        "low": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                   "alphaInlet 0.3; gravity ( -2 0 0 );"),
        "liquid": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                      "alphaInlet 1.0; gravity ( -2 0 0 );"),
        "gas": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                   "alphaInlet 0.0; gravity ( -2 0 0 );"),
        "diffuse": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                       "alphaInlet 0.7; diffusivity 1e-4; gravity ( -2 0 0 );"),
        "mix_liq": arm(f"        {RHO_DECL} muL 0.2; muG 0.05; alpha0 0.2; "
                       "transport yes; alphaInlet 1.0; viscosityMix yes;"),
        "mix_gas": arm(f"        {RHO_DECL} muL 0.2; muG 0.05; alpha0 0.2; "
                       "transport yes; alphaInlet 0.0; viscosityMix yes;"),
    }
    R = {name: run(txt, name) for name, txt in ARMS.items()}

    # ---- (1) the default is the frozen solve, bit for bit -----------------
    for key in ("dp", "q", "sweeps", "probeSlope", "dpPa", "alphaMean"):
        close(f"frozen twin: {key} bit-identical with/without `transport no`",
              R["frozen_no"][key], R["frozen"][key], 0.0, scale=1.0)
    check("a frozen field keeps the initial alpha0, not the inlet fraction",
          abs(R["frozen"]["alphaMean"] - 0.2) < 1e-9)

    # ---- (2) every arm keeps the imposed rate -----------------------------
    for name in ARMS:
        close(f"arm {name}: the single path carries exactly the injected rate",
              R[name]["q"], Q_IN, 1e-12)

    # ---- (3) transport FILLS the duct with the inlet fraction -------------
    check("the transported arm reports the field-level ledger",
          all("vof_" + k in R["main"] for k in
              ("alphaInlet", "alphaMean", "alphaOutlet", "fluxImbalance")))
    for name in ("main", "low", "liquid", "gas", "diffuse"):
        c = closed(ARMS[name])
        a = c[0]
        close(f"arm {name}: transported alphaMean = the inlet fraction",
              R[name]["vof_alphaMean"], a, 1e-7, scale=1.0)
        close(f"arm {name}: outlet fraction = inlet (steady advection)",
              R[name]["vof_alphaOutlet"], a, 1e-7, scale=1.0)
        check(f"arm {name}: discrete alpha-flux conservation",
              R[name]["vof_fluxImbalance"] < 1e-7,
              f"imbalance={R[name]['vof_fluxImbalance']:.3e}")
    check("transport really advects: the solved field is NOT the initial alpha0",
          abs(R["main"]["vof_alphaMean"] - 0.2) > 0.4
          and abs(R["main"]["vof_alphaMean"] - AIN) < 1e-7)

    # ---- (4) the transported density prices the head ----------------------
    dp0 = R["plain"]["dp"]
    for name in ("main", "low", "liquid", "gas"):
        c = closed(ARMS[name])
        a, rhoM, muM, drop, ratio = c
        close(f"arm {name}: rhoMean blends at the transported fraction",
              R[name]["rhoMean"], rhoM, 1e-7, scale=1000.0)
        close(f"arm {name}: ledger bodyDrop = dict-only analytic head",
              R[name]["vof_bodyDrop"], drop, 1e-7, scale=max(abs(drop), 1.0))
        close(f"arm {name}: dp - dp_plain = the transported distributed head",
              R[name]["dp"] - dp0, drop, 0.02, scale=max(abs(drop), 1.0))
    check("a heavier inlet fraction raises the head monotonically",
          R["gas"]["dp"] < R["low"]["dp"] < R["main"]["dp"] < R["liquid"]["dp"])

    # ---- (5) the transported alpha also prices the wall law ---------------
    # The probe slope carries a small entry-length footprint (the profile is
    # still developing over the probe window), quantified by the 2% band.
    close("all-liquid transported wall doubles the friction gradient",
          R["mix_liq"]["probeSlope"] / R["plain"]["probeSlope"], 2.0, 2e-2,
          scale=1.0)
    close("all-gas transported wall halves the friction gradient",
          R["mix_gas"]["probeSlope"] / R["plain"]["probeSlope"], 0.5, 2e-2,
          scale=1.0)

    # ---- (6) loud refusals: never a silently ignored declaration ----------
    probes = [
        ("transport together with frozen alpha bands",
         arm(f"        {RHO_DECL} transport yes; alpha ( 1 1 0 0 );"),
         "cannot also carry frozen alpha bands"),
        ("alphaInlet above 1",
         arm(f"        {RHO_DECL} transport yes; alphaInlet 1.5;"),
         "alphaInlet must be in [0,1]"),
        ("negative diffusivity",
         arm(f"        {RHO_DECL} transport yes; alphaInlet 0.5; "
             "diffusivity -1;"),
         "finite and"),
        ("alphaInlet without transport",
         arm(f"        {RHO_DECL} alpha0 0.2; alphaInlet 0.5;"),
         "need"),
        ("diffusivity without transport",
         arm(f"        {RHO_DECL} alpha0 0.2; diffusivity 1e-4;"),
         "need"),
        ("unknown transport word",
         arm(f"        {RHO_DECL} transport maybe;"),
         "understands 'yes' and 'no'"),
        ("transport on a region carrying its own du/dt",
         BASE.replace("ddt       steady;", "ddt       Euler;"),
         "steady field-level"),
    ]
    for tag, txt, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(f"coupledVofTransport FAILED: {len(fails)} checks -> {fails}")
print("coupledVofTransport OK: transported alpha fills the duct from the inlet,"
      " discrete flux conservation, transported head + wall law, frozen twin"
      " bit-identical, 7 loud refusals")