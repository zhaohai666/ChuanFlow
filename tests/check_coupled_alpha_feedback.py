#!/usr/bin/env python3
"""5.719 (P0): the transported alpha closes the loop BOTH ways.

Part A -- Wallis drift inside the partner block (`phases { slipVelocity u; }`):
the phase flux is j_l = alpha*u + u_s*alpha*(1-alpha). The inlet plane carries
no drift (the declared composition enters; the slip develops inside), the
steady holdup is the root of alpha*u + u_s*alpha*(1-alpha) = alphaInlet*u, so a
negative slip HOLDS liquid and a positive slip SHEDS it, and the root moves
with q. |u_s| >= 0.9x the plug speed is refused: the face flux would not be
monotone in alpha. The drift enters the upwind transport Newton-linearized
with a forward-flux damping theta, and the inner loop is accepted on the
DISCRETE BALANCE RESIDUAL (the near-wall band with a forward slip sits on a
degenerate double root at the pure-liquid clamp where a |Delta alpha| rule
would crawl forever).

Part B -- alpha feedback onto the 1D row (`couple { feedback { alpha yes; } }`,
steady apps only): every outer pass the block's flux-weighted alphaOutlet and
mixture density alpha*rhoL + (1-alpha)*rhoG price the row's gravity head
(rhoMix*g*elevation instead of fluid.rho*g*elevation). Ownership is split:
the 1D row owns the holdup head, the partner owns everything else -- the row
residual closes as (dpTotal - head - dpBlock)/|dpBlock|, printed as the edge
residual.

usage: check_coupled_alpha_feedback.py <steady-exe> <case.dict> <transient-exe>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE, TEXE = sys.argv[1], sys.argv[2], sys.argv[3]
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
Q_IN = scalar(bracket(FB, "feed"), "rate")
PIPES = bracket(FB, "pipes")
D_X = float(re.search(r"\bX\s*\{[^}]*diameter\s+([-+0-9.eE]+)", PIPES).group(1))
A_X = math.pi * D_X * D_X / 4.0

PH = re.compile(r"    phases \{.*?\n    \}\n", re.S)
PH_BASE = bracket(body(BASE), "phases")
RHOL = scalar(PH_BASE, "rhoL") or RHO
RHOG = scalar(PH_BASE, "rhoG") or RHO
AIN = scalar(PH_BASE, "alphaInlet")
RHO_DECL = f"rhoL {RHOL}; rhoG {RHOG};"
ELEV = 3.0
G = 9.80665


def arm(phases_text=None, rate=None, feedback=False, elevation=False):
    txt = BASE
    if phases_text is not None:
        txt = PH.sub("    phases {\n" + phases_text + "\n    }\n", txt)
    if rate is not None:
        txt = re.sub(r"\brate\s+[-+0-9.eE]+\s*;", f"rate {rate};", txt,
                     count=1)
    if feedback:
        txt = txt.replace("maxOuterIterations 30;",
                          "maxOuterIterations 30;\n    feedback { alpha yes; }")
    if elevation:
        txt = txt.replace("diameter 0.02;", "diameter 0.02;  elevation 3.0;")
    return txt


def holdup_root(u, us):
    """Bisection root of alpha*u + u_s*alpha*(1-alpha) = alphaInlet*u.

    The refusal guard keeps |u_s| < 0.9*u, so F is strictly monotone on [0,1]
    and the bisection cannot jump branches.
    """
    f = lambda a: a * u + us * a * (1.0 - a) - AIN * u
    lo, hi = 1e-12, 1.0 - 1e-12
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run(txt, tag, exe=EXE):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([exe, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    out = {}
    for line in r.stdout.splitlines():
        if "coupled solved" in line:
            for key in ("dp", "q", "residual"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out[key] = float(m.group(1))
        elif "block vof seed" in line:
            for key in ("alphaInlet", "alphaMean", "alphaOutlet",
                        "fluxImbalance", "bodyDrop"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out["vof_" + key] = float(m.group(1))
        elif "coupled alpha-feedback seed" in line:
            for key in ("holdup3d", "rhoMix1d", "headPa", "rowDpPa", "dpPa",
                        "residual"):
                m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if m:
                    out["fb_" + key] = float(m.group(1))
    return out


with tempfile.TemporaryDirectory(prefix="cf_alpha_feedback_") as TD:
    U = Q_IN / A_X
    SLIP = -0.4
    ROOT_NEG = holdup_root(U, SLIP)
    ROOT_POS = holdup_root(U, -SLIP)
    ROOT_HI = holdup_root(2.0 * Q_IN / A_X, SLIP)
    # the flux-weighted outlet mean carries a near-wall profile footprint:
    # under a forward slip the wall band is pressed against the pure-liquid
    # clamp and the flux weighting shifts the mean ~2.3% below the 1D plug
    # root, backward slip ~1.2% above it -- the 2.5% band covers both.
    BAND = 2.5e-2

    ARMS = {
        "plain": arm(),
        # the bit-for-bit default: a DECLARED slipVelocity 0 must take the
        # exact no-slip path, byte for byte.
        "twin0": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                     "alphaInlet 0.7; slipVelocity 0;"),
        "slipNeg": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                       f"alphaInlet 0.7; slipVelocity {SLIP};"),
        "slipPos": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                       f"alphaInlet 0.7; slipVelocity {-SLIP};"),
        "hiRate": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                      f"alphaInlet 0.7; slipVelocity {SLIP};",
                      rate=2.0 * Q_IN),
        "feedback": arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
                        f"alphaInlet 0.7; slipVelocity {SLIP};",
                        feedback=True, elevation=True),
    }
    R = {name: run(txt, name) for name, txt in ARMS.items()}

    # ---- (1) the default path is bit-for-bit the no-slip solve -------------
    for key in ("dp", "q", "vof_alphaMean", "vof_alphaOutlet",
                "vof_fluxImbalance", "vof_bodyDrop"):
        close(f"twin0: slipVelocity 0 is byte-identical with no declaration",
              R["twin0"][key], R["plain"][key], 0.0, scale=1.0)
    close("plain: pure advection fills the duct with the inlet fraction",
          R["plain"]["vof_alphaOutlet"], AIN, 1e-7, scale=1.0)

    # ---- (2) every arm keeps the imposed rate ------------------------------
    for name in ARMS:
        close(f"arm {name}: the single path carries exactly the injected rate",
              R[name]["q"], Q_IN if name != "hiRate" else 2.0 * Q_IN, 1e-12)

    # ---- (3) the steady holdup is the Wallis root --------------------------
    for name, root in (("slipNeg", ROOT_NEG), ("slipPos", ROOT_POS),
                       ("hiRate", ROOT_HI), ("feedback", ROOT_NEG)):
        close(f"arm {name}: alphaOutlet sits on the Wallis root",
              R[name]["vof_alphaOutlet"], root, BAND)
        check(f"arm {name}: discrete alpha-flux conservation",
              R[name]["vof_fluxImbalance"] < 1e-9,
              f"imbalance={R[name]['vof_fluxImbalance']:.3e}")

    # ---- (4) the slip direction and the rate move the holdup ---------------
    check("a backward slip holds liquid, a forward slip sheds it",
          R["slipNeg"]["vof_alphaOutlet"] > AIN
          > R["slipPos"]["vof_alphaOutlet"])
    check("the holdup root moves with q (rate witness, same slip)",
          R["hiRate"]["vof_alphaOutlet"] < R["slipNeg"]["vof_alphaOutlet"]
          and ROOT_HI < ROOT_NEG)

    # ---- (5) the feedback arm: the row owns the holdup head ----------------
    fb = R["feedback"]
    check("the feedback arm reports the alpha-feedback ledger",
          all("fb_" + k in fb for k in
              ("holdup3d", "rhoMix1d", "headPa", "rowDpPa", "dpPa",
               "residual")))
    close("feedback: the row's holdup IS the block's outlet fraction",
          fb["fb_holdup3d"], fb["vof_alphaOutlet"], 1e-12)
    rho_mix = (fb["fb_holdup3d"] * RHOL
               + (1.0 - fb["fb_holdup3d"]) * RHOG)
    # rhoMix1d is the value the LAST exchange wrote -- one outer pass stale
    # against the reported alphaOutlet -- so the honest bound is the outer
    # residual scaled by the mixture-density slope and the head it feeds.
    stale = fb["fb_residual"] * 10.0
    close("feedback: rhoMix1d blends at the reported holdup",
          fb["fb_rhoMix1d"], rho_mix, stale, scale=1000.0)
    close("feedback: headPa = rhoMix*g*elevation, not fluid.rho*g*elevation",
          fb["fb_headPa"], rho_mix * G * ELEV, stale, scale=rho_mix * G * ELEV)
    check("feedback: the mixed head differs from the fluid.rho head",
          abs(rho_mix * G * ELEV - RHO * G * ELEV) > 1e-3
          * abs(rho_mix * G * ELEV))
    closure = (abs(fb["fb_rowDpPa"] - fb["fb_headPa"] - fb["fb_dpPa"])
               / max(abs(fb["fb_dpPa"]), 1.0))
    check("feedback: the row residual closes (dpTotal - head - dpBlock)",
          closure <= fb["fb_residual"] * (1.0 + 1e-6) + 1e-15,
          f"closure={closure:.3e} residual={fb['fb_residual']:.3e}")
    check("feedback: the partner owns no gravity head of its own",
          abs(fb["vof_bodyDrop"]) <= 1e-9,
          f"bodyDrop={fb['vof_bodyDrop']:.3e}")

    # ---- (6) loud refusals: never a silently ignored declaration -----------
    probes = [
        ("a slip at the monotonicity bound",
         arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
             "alphaInlet 0.7; slipVelocity 5.0;"),
         EXE, "not below 0.9x the plug"),
        ("slipVelocity on a frozen field",
         arm(f"        {RHO_DECL} alpha0 0.2; slipVelocity -0.4;"),
         EXE, "slipVelocity needs"),
        ("alpha feedback over a gravity-declaring partner",
         arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
             "alphaInlet 0.7; slipVelocity -0.4; gravity ( -2 0 0 );",
             feedback=True),
         EXE, "charge it twice"),
        ("alpha feedback over a frozen partner",
         arm(f"        {RHO_DECL} alpha0 0.2;", feedback=True),
         EXE, "no transported phase field"),
        ("an unknown key inside feedback{}",
         arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
             "alphaInlet 0.7; slipVelocity -0.4;", feedback=True).replace(
                 "feedback { alpha yes; }",
                 "feedback { alpha yes; density 5; }"),
         EXE, "unknown key 'density'"),
        ("alpha feedback on the transient interface",
         arm(f"        {RHO_DECL} alpha0 0.2; transport yes; "
             f"alphaInlet 0.7; slipVelocity {SLIP};", feedback=True)
         .replace("solve { maxIter 200; tol 1e-10; relax 1.0; }",
                  "time { dt 0.02; endTime 0.04; reportEvery 1; }")
         .replace("Src  {};", "Src  { volume 1.0; liquidFraction 0.5; }")
         .replace("J1   {};", "J1   { volume 1.0; liquidFraction 0.5; }")
         .replace("J2   {};", "J2   { volume 1.0; liquidFraction 0.5; }")
         .replace("Snk  { pressure 1.0e6; }", "Snk  { fixedPressure 1.0e6; }"),
         TEXE, "steady-interface exchange"),
    ]
    for tag, txt, exe, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([exe, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(
        f"coupledAlphaFeedback FAILED: {len(fails)} checks -> {fails}")
print("coupledAlphaFeedback OK: Wallis holdup root both slip directions,"
      " q-dependence witness, drift-flux conservation, row owns the holdup"
      " head with a closing residual, slipVelocity 0 twin bit-identical,"
      " 6 loud refusals")
