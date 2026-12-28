#!/usr/bin/env python3
"""5.665 (P1): N-phase granular Euler-Euler kernel (Gidaspow/Syamlal + KTGF).

The integrated witness is an equal-density N-phase plug flow (carrier fluid +
two solid species): with no buoyancy and a shared injected plug the coupling
must preserve the plug exactly, conserve each phase's mass, keep the fractions
sum = 1 and close mixture continuity to solver tolerance. The checker also
re-derives the KTGF solids pressure / viscosity ledger from the printed probe
granular temperature and the Syamlal drag ratio (slip-independent in the Stokes
limit), runs a two-phase Gidaspow variant, and probes loud refusals. The
analytic drag / KTGF closed forms are graded to round-off separately by
granularClosure.unit.

usage: check_granular_bed.py <granular-binary> <case.dict>
"""
import math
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


def run(txt, tag):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    frames = []
    for line in r.stdout.splitlines():
        if not line.startswith("GR "):
            continue
        d = {}
        for m in re.finditer(r"(\w+)\s+([-+0-9.eE]+)", line):
            d[m.group(1)] = float(m.group(2))
        frames.append(d)
    return frames


def g0(a):
    return (2.0 - a) / (2.0 * (1.0 - a) ** 3)


with tempfile.TemporaryDirectory(prefix="cf_granular_") as TD:
    frames = run(BASE, "main")
    check("the run reports multiple frames", len(frames) >= 3, f"{len(frames)} frames")
    last = frames[-1]

    # ---- (1) the N-phase plug is preserved exactly --------------------------
    UIN = 0.03
    close("fluid plug velocity preserved", last["Ufz"], UIN, 1e-8)
    close("sand plug velocity preserved", last["Us0z"], UIN, 1e-8)
    close("proppant plug velocity preserved", last["Us1z"], UIN, 1e-8)

    # ---- (2) phase fractions sum to 1 ---------------------------------------
    close("max phase-fraction sum = 1", last["alphaSumMax"], 1.0, 1e-9)
    close("min phase-fraction sum = 1", last["alphaSumMin"], 1.0, 1e-9)

    # ---- (3) each phase mass is conserved across the run --------------------
    for key in ("massFluid", "massS0", "massS1"):
        vals = [f[key] for f in frames]
        spread = max(vals) - min(vals)
        check(f"{key} conserved across the run", spread < 1e-9,
              f"spread {spread:.3g}")
    # analytic masses: fluid 0.5*1.2*V, sand 0.3*1.2*V, proppant 0.2*1.2*V
    VOL = 0.1 * 0.1 * 0.4
    close("fluid mass = alpha_f rho_f V", last["massFluid"], 0.5 * 1.2 * VOL, 1e-9)
    close("sand mass = alpha_s rho_s V", last["massS0"], 0.3 * 1.2 * VOL, 1e-9)
    close("proppant mass = alpha_p rho_p V", last["massS1"], 0.2 * 1.2 * VOL, 1e-9)

    # ---- (4) mixture continuity closes to solver tolerance ------------------
    check("mixture continuity error < 1e-8", last["cont"] < 1e-8,
          f"cont={last['cont']:.3g}")
    check("no spurious pressure gradient on the plug", abs(last["dpdz"]) < 1e-6,
          f"dpdz={last['dpdz']:.3g}")

    # ---- (5) KTGF solids-pressure ledger re-derived -------------------------
    # plug has zero strain rate -> theta = thetaMin floor; p_s from alpha0/theta
    THETA_MIN = 1e-8
    close("sand granular temperature at the quiescent floor", last["theta0"],
          THETA_MIN, 1e-12)
    ps0 = 0.3 * 1.2 * last["theta0"] * (1 + 2 * 1.9 * 0.3 * g0(0.3))
    close("sand solids pressure p_s = a rho Theta(1+2(1+e)a g0)", last["ps0"],
          ps0, 1e-9)
    ps1 = 0.2 * 1.2 * last["theta1"] * (1 + 2 * 1.85 * 0.2 * g0(0.2))
    close("proppant solids pressure re-derived", last["ps1"], ps1, 1e-9)
    # solids viscosity (Syamlal kinetic + collisional) at the floor temperature
    def mus(a, rho, d, theta, e):
        gg = g0(a)
        opE = 1 + e
        br = 1 + 0.8 * opE * a * gg
        kin = (10 * rho * d * math.sqrt(math.pi * theta)) / (96 * opE * gg) * br * br
        col = 0.8 * a * a * rho * d * gg * opE * math.sqrt(theta / math.pi)
        return kin + col
    close("sand solids viscosity re-derived", last["mus0"],
          mus(0.3, 1.2, 3e-4, last["theta0"], 0.9), 1e-9)
    close("proppant solids viscosity re-derived", last["mus1"],
          mus(0.2, 1.2, 5e-4, last["theta1"], 0.85), 1e-9)

    # ---- (6) Syamlal drag ratio (slip-independent Stokes limit) -------------
    # K ~ 17.28 alpha_s mu_f / (alpha_f^4.14 d^2); the ratio cancels the slip
    ratio_want = (0.3 / (3e-4 ** 2)) / (0.2 / (5e-4 ** 2))
    close("Syamlal drag ratio K_sand/K_proppant = (a_s/d^2) ratio",
          last["K0"] / last["K1"], ratio_want, 1e-6)

    # ---- (7) two-phase Gidaspow variant -------------------------------------
    gid = BASE.replace("model syamlal", "model gidaspow")
    gid = re.sub(r"\n    proppant \{[^}]*\}", "", gid)
    gid = gid.replace("alpha0 0.3", "alpha0 0.5")
    gid = gid.replace("U_proppant (0 0 0.03);", "")
    gid = gid.replace("alpha_proppant 0.2;", "")
    gid = gid.replace("alpha_sand 0.3;", "alpha_sand 0.5;")
    gframes = run(gid, "gidaspow")
    gl = gframes[-1]
    close("gidaspow two-phase fluid plug preserved", gl["Ufz"], UIN, 1e-8)
    close("gidaspow two-phase sand plug preserved", gl["Us0z"], UIN, 1e-8)
    close("gidaspow two-phase sum = 1", gl["alphaSumMax"], 1.0, 1e-9)
    check("gidaspow two-phase continuity closes", gl["cont"] < 1e-8,
          f"cont={gl['cont']:.3g}")
    # Gidaspow dense (alpha_f=0.5<0.8) Ergun viscous term, slip-independent:
    # K = 150 a_s^2 mu/(a_f d^2) (+ 1.75 a_s rho |slip|/d ~ 0 on the plug)
    Kergun = 150 * 0.5 ** 2 * 1.8e-5 / (0.5 * (3e-4) ** 2)
    close("gidaspow dense Ergun drag K = 150 a_s^2 mu/(a_f d^2)", gl["K0"],
          Kergun, 1e-6)

    # ---- (8) loud refusals --------------------------------------------------
    probes = [
        ("unknown drag model", BASE.replace("model syamlal", "model wenYu"),
         "is unknown"),
        ("no solid phase", re.sub(r"solids\s*\{.*?\n\}", "solids { }", BASE, flags=re.S),
         "at least one solid phase"),
        ("restitution out of range", BASE.replace("restitution 0.9", "restitution 1.5"),
         "restitution must lie in [0,1]"),
        ("non-positive diameter", BASE.replace("diameter 3e-4", "diameter 0"),
         "diameter must be positive"),
        ("alpha0 above packing", BASE.replace("alpha0 0.3", "alpha0 0.9"),
         "alpha0 must lie in [0, alphaMax]"),
        ("non-Euler ddt", BASE.replace("ddt Euler", "ddt backward"),
         "ddt must be Euler"),
        ("unknown ktgf key", BASE.replace("thetaMin 1e-8;", "thetaMin 1e-8; bogus 1;"),
         "unknown key"),
    ]
    for tag, txt, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(f"granularBed FAILED: {len(fails)} checks -> {fails}")
print("granularBed OK: N-phase plug preserved, per-phase mass conserved, sum=1,"
      " continuity closed, KTGF ledger + Syamlal/Gidaspow drag re-derived,"
      " 7 loud refusals")