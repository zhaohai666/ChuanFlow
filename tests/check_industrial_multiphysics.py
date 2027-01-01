#!/usr/bin/env python3
"""5.750 (P1 industrial-scale multiphysics registered case): chflow-piso-foam
on a 1,000,000-cell heated duct (200x100x50), coupling transient PISO +
k-epsilon RANS + thermal energy (Boussinesq buoyancy and wall heat flux) over
two time steps. Every physical anchor is re-derived independently from stdout.

usage: check_industrial_multiphysics.py <piso-foam> <case.dict> [ledger.tsv]
"""
import math
import re
import subprocess
import sys
import time

if len(sys.argv) not in (3, 4):
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1], sys.argv[2]
LEDGER = sys.argv[3] if len(sys.argv) == 4 else None
checks = 0
fails = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    print(("ok:   " if cond else "FAIL: ") + name + ((" " + detail) if detail else ""))
    if not cond:
        fails.append(name)


txt = open(CASE, encoding="utf-8").read()
m = re.search(r"cells\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)", txt)
nx, ny, nz = map(int, m.groups())
cells = nx * ny * nz
mn = [float(x) for x in re.search(r"min\s*\(([^)]*)\)", txt).group(1).split()]
mx = [float(x) for x in re.search(r"max\s*\(([^)]*)\)", txt).group(1).split()]
vol = math.prod(mx[i] - mn[i] for i in range(3))
nu = float(re.search(r"nu\s+([-+0-9.eE]+)\s*;", txt).group(1))
piso = re.search(r"piso\s*\{([^}]*)\}", txt, re.S).group(1)
dt = float(re.search(r"dt\s+([-+0-9.eE]+)\s*;", piso).group(1))
end_time = float(re.search(r"endTime\s+([-+0-9.eE]+)\s*;", piso).group(1))
turb = re.search(r"turbulence\s*\{([^}]*)\}", txt, re.S).group(1)
ener = re.search(r"energy\s*\{([^}]*)\}", txt, re.S).group(1)
intensity = float(re.search(r"intensity\s+([-+0-9.eE]+)\s*;", turb).group(1))
length_scale = float(re.search(r"lengthScale\s+([-+0-9.eE]+)\s*;", turb).group(1))
heat_flux = float(re.search(r"heatFlux\s+([-+0-9.eE]+)\s*;", txt).group(1))
u_ref = float(re.search(r"U\s+\(([-+0-9.eE]+)", txt).group(1))

ok("registered dict is 1,000,000 cells", cells == 1_000_000, f"{nx}x{ny}x{nz}={cells}")
ok("registered dict is the 200x100x50 duct", (nx, ny, nz) == (200, 100, 50))
ok("registered dict runs two steps (dt=0.02, endTime=0.04)",
   abs(dt - 0.02) < 1e-12 and abs(end_time - 0.04) < 1e-12)
ok("registered dict declares kEpsilon turbulence",
   re.search(r"model\s+kEpsilon\s*;", turb) is not None)
ok("registered dict declares buoyant thermal energy",
   "expansion" in ener and "gravity" in ener)
ok("registered dict heats both walls",
   len(re.findall(r"heatFlux\s+", txt)) == 2)

internal = (nx - 1) * ny * nz + nx * (ny - 1) * nz + nx * ny * (nz - 1)
boundary = 2 * (ny * nz) + 2 * (nx * nz) + 2 * (nx * ny)
t0 = time.perf_counter()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=600)
elapsed = time.perf_counter() - t0
blob = r.stdout + "\n" + r.stderr
ok("piso exits 0", r.returncode == 0, f"rc={r.returncode} in {elapsed:.2f}s")
ok("stderr clean", not r.stderr.strip(), r.stderr.strip()[-160:])

mm = re.search(r"mesh:\s*(\d+)\s+cells,\s*(\d+)\s+faces\s*\((\d+)\s+internal,\s*(\d+)\s+periodic\),\s*(\d+)\s+patches,\s*volume\s+([-+0-9.eE]+)", blob)
ok("mesh summary parsed", mm is not None)
if mm:
    mc, mf, mi, mp, mpat, mv = (int(mm.group(i)) if i < 6 else float(mm.group(i)) for i in range(1, 7))
    ok("mesh reports 1,000,000 cells", mc == cells, str(mc))
    ok("mesh reports analytic internal faces", mi == internal, f"{mi} vs {internal}")
    ok("mesh reports analytic total faces", mf == internal + boundary, f"{mf} vs {internal + boundary}")
    ok("mesh reports 6 patches, 0 periodic", mpat == 6 and mp == 0, f"patches={mpat} periodic={mp}")
    ok("mesh volume 0.25", abs(mv - vol) < 1e-9 * max(abs(vol), 1.0), f"{mv} vs {vol}")

# Independent closed-form turbulence initialisation (kEpsilon.cpp).
k0 = 1.5 * (u_ref * intensity) ** 2
eps0 = 0.09 ** 0.25 * k0 ** 1.5 / length_scale
mti = re.search(r"turbulence kEpsilon: uRef=([-+0-9.eE]+)\s+k0=([-+0-9.eE]+)\s+eps0=([-+0-9.eE]+)\s+lengthScale=([-+0-9.eE]+)", blob)
ok("turbulence init line parsed", mti is not None)
if mti:
    ur, k, e, ls = map(float, mti.groups())
    ok("k0 matches 1.5 (uRef*intensity)^2", abs(k - k0) < 1e-9 * k0, f"{k} vs {k0}")
    ok("eps0 matches Cmu^0.25 k0^1.5 / L", abs(e - eps0) < 1e-5 * eps0, f"{e} vs {eps0}")
    ok("lengthScale matches dict", abs(ls - length_scale) < 1e-12)

mei = re.search(r"energy: rho=([-+0-9.eE]+)\s+cp=([-+0-9.eE]+)\s+kappa=([-+0-9.eE]+)\s+alpha=([-+0-9.eE]+)\s+expansion=([-+0-9.eE]+).*thermalPatches=(\d+)", blob)
ok("energy init line parsed", mei is not None)
if mei:
    rho, cp, kappa, alpha, beta = (float(mei.group(i)) for i in range(1, 6))
    tp = int(mei.group(6))
    ok("energy alpha = kappa/(rho cp)", abs(alpha - kappa / (rho * cp)) < 1e-12)
    ok("thermalPatches = 4", tp == 4, str(tp))

steps = [(float(t), float(um), float(c), int(corr)) for t, um, c, corr in
         re.findall(r"\[\w+\]\s+t\s+([-+0-9.eE]+)\s+uMax\s+([-+0-9.eE]+)\s+cont\s+([-+0-9.eE]+)\s+correctors\s+(\d+)", blob)]
ok("two time-step lines", len(steps) == 2, str(steps))
if len(steps) == 2:
    ok("steps reach 0.02 and 0.04",
       abs(steps[0][0] - 0.02) < 1e-12 and abs(steps[1][0] - 0.04) < 1e-12)
    ok("uMax finite and plausible, accelerates under buoyancy",
       all(math.isfinite(s[1]) and 0.049 < s[1] < 0.06 for s in steps)
       and steps[1][1] > steps[0][1],
       f"{steps[0][1]:.9g} -> {steps[1][1]:.9g}")
    ok("worst continuity < 1e-8 each step",
       all(math.isfinite(s[2]) and s[2] < 1e-8 for s in steps))
    ok("correctors in [1, 2] each step", all(1 <= s[3] <= 2 for s in steps))

et = [(float(t), float(tmin), float(tmax)) for t, tmin, tmax in
      re.findall(r"energy t\s+([-+0-9.eE]+)\s+Tmin\s+([-+0-9.eE]+)\s+Tmax\s+([-+0-9.eE]+)", blob)]
ok("two energy temperature lines", len(et) == 2, str(et))
if len(et) == 2:
    ok("temperature bounded by inlet 350 and initial 300",
       all(math.isfinite(tmin) and math.isfinite(tmax)
           and 300 <= tmin <= tmax <= 350 + 1e-9
           for _, tmin, tmax in et) and et[1][2] > et[0][2],
       f"Tmax {et[0][2]:.9g} -> {et[1][2]:.9g}")

tw = re.search(r"turbulence: u_tau=([-+0-9.eE]+)\s+y\+\s+mean=([-+0-9.eE]+)\s+max=([-+0-9.eE]+)\s+wallFunctionFamily=(\w+)", blob)
ok("turbulence wall-layer line parsed", tw is not None)
if tw:
    utau, ypm, ypx, fam = float(tw.group(1)), float(tw.group(2)), float(tw.group(3)), tw.group(4)
    # Wall distance of the first cell centre is dy/2; y+ = u_tau (dy/2) / nu.
    dy = (mx[1] - mn[1]) / ny
    yp_expect = utau * (dy / 2) / nu
    ok("y+ mean matches u_tau*(dy/2)/nu",
       abs(ypm - yp_expect) < 1e-2 * yp_expect,
       f"{ypm:.9g} vs {yp_expect:.9g}")
    ok("y+ max >= y+ mean, wall function standard",
       ypx >= ypm and fam == "standard", f"max={ypx:.9g} fam={fam}")

qp = {name: float(q) for name, q in re.findall(r"heatPatch\s+(\w+)\s+Q\s+([-+0-9.eE]+)", blob)}
ok("four heatPatch lines", len(qp) == 4, str(qp))
if len(qp) == 4:
    wall_area = (mx[0] - mn[0]) * (mx[2] - mn[2])
    q_wall = heat_flux * wall_area
    ok("adiabatic outlet has Q = 0", abs(qp["right"]) < 1e-12, str(qp["right"]))
    ok("bottom/top wall Q matches heatFlux*area within 1%",
       abs(qp["bottom"] - q_wall) < 0.01 * q_wall
       and abs(qp["top"] - q_wall) < 0.01 * q_wall,
       f"{qp['bottom']:.9g}/{qp['top']:.9g} vs {q_wall:.9g}")
    ok("inlet Q positive", qp["left"] > 0, str(qp["left"]))

eb = re.search(r"energy: in\s+([-+0-9.eE]+)\s+source\s+([-+0-9.eE]+)\s+enthalpyOut\s+([-+0-9.eE]+)\s+balance\s+([-+0-9.eE]+)", blob)
ok("energy balance line parsed", eb is not None)
if eb:
    qin, src, hout, bal = map(float, eb.groups())
    if len(qp) == 4:
        ok("sum(heatPatch Q) equals energy in",
           abs(sum(qp.values()) - qin) < 1e-8 * max(abs(qin), 1.0),
           f"{sum(qp.values()):.10g} vs {qin:.10g}")
    ok("balance = in + source - enthalpyOut",
       abs(bal - (qin + src - hout)) < 1e-8 * max(abs(bal), 1.0),
       f"{bal:.10g} vs {qin + src - hout:.10g}")
    ok("energy in > 0, source = 0", qin > 0 and abs(src) < 1e-12)

pr = re.search(r"p range:\s*([-+0-9.eE]+)\s*\.\.\s*([-+0-9.eE]+)", blob)
ok("pressure range parsed", pr is not None)
if pr:
    pmin, pmax = map(float, pr.groups())
    ok("pressure finite and non-degenerate",
       math.isfinite(pmin) and math.isfinite(pmax) and pmax > pmin,
       f"{pmin:.6g}..{pmax:.6g}")

pd = re.search(r"piso done:\s*steps\s+(\d+)\s+endTime\s+([-+0-9.eE]+)\s+maxCorrectors\s+(\d+)\s+worstContinuity\s+([-+0-9.eE]+)", blob)
ok("piso done line parsed", pd is not None)
if pd:
    ok("exactly 2 steps to endTime 0.04",
       int(pd.group(1)) == 2 and abs(float(pd.group(2)) - 0.04) < 1e-12)
    ok("worst continuity < 1e-8 and matches time lines",
       float(pd.group(4)) < 1e-8
       and (len(steps) == 2 or abs(float(pd.group(4)) - steps[1][2]) < 1e-15),
       pd.group(4))

prof = [(float(a), float(b)) for a, b in
        re.findall(r"profile y\s+([-+0-9.eE]+)\s+u\s+([-+0-9.eE]+)", blob)]
ok("profile emitted at least ny samples", len(prof) >= ny, f"{len(prof)} vs {ny}")
last = prof[-ny:] if len(prof) >= ny else prof
ok("spanwise profile has ny=100 evenly spaced centres",
   len(last) == ny and all(abs(last[i][0] - (i + 0.5) * (mx[1] - mn[1]) / ny) < 1e-9
                           for i in range(len(last))))
ok("every profile velocity finite and bounded (0<u<0.06)",
   all(math.isfinite(u) and 0 < u < 0.06 for _, u in last))
pairs = [(i, last[ny - 1 - i][1] - last[i][1]) for i in (0, 10, 25, 40)]
ok("buoyancy breaks wall-normal symmetry (upper > lower near walls)",
   all(d > 0 for _, d in pairs),
   ",".join(f"i={i}:{d:.3e}" for i, d in pairs))
ok("asymmetry decays away from the walls",
   pairs[0][1] > pairs[1][1] > pairs[2][1] > pairs[3][1])
ok("no nan/inf token in stdout", not re.search(r"\b(nan|inf)\b", blob, re.I))
ok("industrial run within 600 s budget", elapsed < 600, f"{elapsed:.2f}s")

if LEDGER:
    with open(LEDGER, "w", encoding="utf-8") as f:
        f.write("case\tcells\tsteps\telapsed_s\tuMax_final\tworstContinuity\t"
                "Tmax_final\tyPlus_mean\tenergy_in\tenergy_balance\n")
        f.write("industrialMultiphysicsDuct\t%d\t%d\t%.2f\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\n"
                % (cells, int(pd.group(1)) if pd else -1, elapsed,
                   steps[-1][1] if steps else float("nan"),
                   float(pd.group(4)) if pd else float("nan"),
                   et[-1][2] if et else float("nan"),
                   float(tw.group(2)) if tw else float("nan"),
                   float(eb.group(1)) if eb else float("nan"),
                   float(eb.group(4)) if eb else float("nan")))
    ok("measured ledger written", True, LEDGER)

if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print(f"all {checks} industrial multiphysics judgments passed in {elapsed:.2f}s")
