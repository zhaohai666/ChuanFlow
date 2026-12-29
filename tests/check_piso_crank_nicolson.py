#!/usr/bin/env python3
"""5.678 (K3): Crank-Nicolson momentum arm in PISO (pisoFoamApp).

The review left CN only inside scalarTransportApp: `fvm::ddt` had no CN and
the PISO/SIMPLE time arm accepted Euler/backward only. This increment adds an
opt-in theta method on the PISO momentum equation:

    dU/dt + theta*div(phi,U) + theta*(-div(nu grad U))
          = -(1-theta)*(div(phi,U_old) - div(nu grad U_old)) - grad(p) + f

with `schemes { ddt CrankNicolson; }` (or ddtExceptions U=CrankNicolson) and
`piso { cnTheta 0.5; }` (default 0.5, allowed [0.5, 1.0]). The implicit half
rides the ordinary fvm::div / fvm::laplacian on theta*phi and theta*nu; the
explicit old half re-evaluates the same two-point convection and corrected
diffusion operators on UOld.

Checker (startedChannel analytic start-up diffusion, T_end = 0.2):
  A. BYTE GATE: cnTheta=1.0 must reproduce the Euler arm bit for bit (only the
     time-scheme banner line differs).
  B. ORDER: dt/2 ladder measures CN observed order ~2, Euler ~1.
  C. ACCURACY: at the coarsest dt the CN answer is closer to the analytic
     series than the Euler answer.
  D. ddtExceptions { U CrankNicolson; } with a global Euler default follows
     the same momentum arm and prints the same profile as global CN.
  E. LOUD REFUSALS: cnTheta outside [0.5,1,0], a deferred-correction div
     scheme, turbulence, energy, dualTime and a bad laplacian word all fail.

Usage: check_piso_crank_nicolson.py <piso-exe> <cases-dir>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE, CASES = sys.argv[1], sys.argv[2]
BASE = open(os.path.join(CASES, "startedChannel", "case.dict")).read()
BASE = BASE.replace("reportEvery 100;", "reportEvery 1;")
TURB = open(os.path.join(CASES, "turbulentChannel", "case.dict")).read()
TMP = tempfile.mkdtemp(prefix="chflow-piso-cn-")
FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL:", msg)


def mk(name, text):
    p = os.path.join(TMP, name + ".dict")
    open(p, "w").write(text)
    return p


def variant(ddt="CrankNicolson", dt=0.002, theta=0.5, end=0.02,
            div=None, laplacian=None, extra_piso="", exceptions=None,
            linear_tol=None):
    s = BASE
    s = re.sub(r"ddt\s+\w+;", "ddt %s;" % ddt, s)
    s = re.sub(r"dt\s+[\d.eE+-]+;", "dt %g;" % dt, s)
    s = re.sub(r"endTime\s+[\d.eE+-]+;", "endTime %g;" % end, s)
    if div is not None:
        s = re.sub(r"div\s+\w+;", "div %s;" % div, s)
    if laplacian is not None:
        s = re.sub(r"laplacian\s+\w+;", "laplacian %s;" % laplacian, s)
    if ddt == "CrankNicolson" or exceptions:
        s = s.replace("force       (0.1 0 0);",
                      "force       (0.1 0 0);\n    cnTheta     %g;" % theta)
    if extra_piso:
        s = s.replace("force       (0.1 0 0);",
                      "force       (0.1 0 0);\n" + extra_piso)
    if exceptions:
        s = s.replace("schemes\n{",
                      "schemes\n{\n    ddtExceptions { %s }" % exceptions)
    if linear_tol is not None:
        s = s.replace("reportEvery 1;",
                      "reportEvery 1;\n    linearTol %g;\n    continuityTol %g;"
                      % (linear_tol, linear_tol))
    return s


def run(name, text):
    p = mk(name, text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, timeout=300)
    return r


def uMax(r):
    m = re.findall(r"t (\S+) uMax (\S+)", r.stdout)
    if not m:
        fail("no uMax history line in output:\n" + r.stdout[-500:] + r.stderr[-500:])
        return float("nan")
    return float(m[-1][1])


def profile(r):
    return [(float(y), float(u)) for y, u in
            re.findall(r"profile y (\S+) u (\S+)", r.stdout)]


H, NU, FORCE, CELLS_Y = 0.2, 0.01, 0.1, 20
U_STEADY = FORCE * H * H / (2.0 * NU)
U_EXACT_STEADY = FORCE / (2.0 * NU)
DY = H / CELLS_Y
XI = 0.475  # centre cell of a 20-cell even profile


def exact(xi, t, nmax=400):
    y = xi * H
    s = U_EXACT_STEADY * (y * (H - y) + (DY / 2.0) ** 2)
    for n in range(1, nmax + 1):
        b = 4.0 * (1.0 - (-1.0) ** n) / (n * math.pi) ** 3
        s -= U_STEADY * b * math.sin(n * math.pi * xi) * math.exp(
            -n * n * math.pi * math.pi * NU * t / (H * H))
    return s


# ---- A. byte gate: cnTheta = 1.0 is the Euler arm bit for bit ----
print("A. byte gate cnTheta=1.0 vs Euler")
re_ = run("euler_gate", variant("Euler", 0.002, 1.0, 0.02))
rc = run("cn_gate", variant("CrankNicolson", 0.002, 1.0, 0.02))
if re_.returncode != 0 or rc.returncode != 0:
    fail("A: gate runs failed rc=%d/%d\n%s\n%s" % (re_.returncode, rc.returncode,
                                                   re_.stderr[-500:], rc.stderr[-500:]))
else:
    la = re_.stdout.splitlines()
    lb = rc.stdout.splitlines()
    diff = [(a, b) for a, b in zip(la, lb) if a != b]
    extra = (len(la) - len(lb))
    only_banner = all("time scheme" in a for a, _ in diff) and extra == 0
    if not only_banner:
        fail("A: cnTheta=1 output differs from Euler beyond the banner: %r" % diff[:2])
    else:
        print("   %d lines identical except the time-scheme banner" % len(la))

# ---- B. order ladder ----
T_END = 0.2
DTS = (0.02, 0.01, 0.005, 0.0025)
print("B. observed order over T_end=%g, dt=%s" % (T_END, DTS))


def ladder(ddt, theta):
    vals = []
    for dt in DTS:
        r = run("%s_%g" % (ddt, dt),
                variant(ddt, dt, theta, T_END, linear_tol=1e-12))
        if r.returncode != 0:
            fail("%s dt=%g failed rc=%d\n%s" % (ddt, dt, r.returncode,
                                                r.stdout[-800:] + r.stderr[-800:]))
            return vals
        vals.append(uMax(r))
    return vals


cn = ladder("CrankNicolson", 0.5)
eu = ladder("Euler", 0.0)
print("   CN   ", ["%.12g" % v for v in cn])
print("   Euler", ["%.12g" % v for v in eu])


def orders(vals):
    d = [abs(vals[i] - vals[i + 1]) for i in range(len(vals) - 1)]
    return d, [math.log2(d[i] / d[i + 1]) for i in range(len(d) - 1)]


if len(cn) == 4 and len(eu) == 4:
    dcn, pcn = orders(cn)
    deu, peu = orders(eu)
    print("   CN    diffs %.3e %.3e %.3e  orders %.3f %.3f"
          % (dcn[0], dcn[1], dcn[2], pcn[0], pcn[1]))
    print("   Euler diffs %.3e %.3e %.3e  orders %.3f %.3f"
          % (deu[0], deu[1], deu[2], peu[0], peu[1]))
    if not (1.85 < pcn[0] < 2.15 and 1.85 < pcn[1] < 2.15):
        fail("B: CN observed orders %.3f/%.3f not ~2" % (pcn[0], pcn[1]))
    if not (0.80 < peu[0] < 1.20 and 0.80 < peu[1] < 1.20):
        fail("B: Euler observed orders %.3f/%.3f not ~1" % (peu[0], peu[1]))

    # ---- C. accuracy at the coarsest dt against the analytic series ----
    ex = exact(XI, T_END)
    err_cn = abs(cn[0] - ex)
    err_eu = abs(eu[0] - ex)
    err_cn_fine = abs(cn[-1] - ex)
    print("C. analytic %.10f  |CN(coarse)-exact|=%.3e  |Euler(coarse)-exact|=%.3e"
          % (ex, err_cn, err_eu))
    if not (err_cn < err_eu):
        fail("C: CN coarse error %.3e not smaller than Euler %.3e" % (err_cn, err_eu))
    if err_cn_fine > 2.0e-4:
        fail("C: fine CN error %.3e above the spatial floor" % err_cn_fine)

# ---- D. ddtExceptions U = CrankNicolson ----
print("D. ddtExceptions { U CrankNicolson; } with global Euler")
r_gl = run("d_global", variant("CrankNicolson", 0.002, 0.5, 0.02))
r_ex = run("d_exc", variant("Euler", 0.002, 0.5, 0.02,
                            exceptions="U CrankNicolson;"))
if r_gl.returncode != 0 or r_ex.returncode != 0:
    fail("D: ddtExceptions run failed rc=%d/%d\n%s\n%s" % (
        r_gl.returncode, r_ex.returncode, r_gl.stderr[-500:], r_ex.stderr[-500:]))
elif profile(r_gl) != profile(r_ex):
    fail("D: ddtExceptions U=CrankNicolson profile differs from global CN")
else:
    print("   profile identical: %d cells" % len(profile(r_gl)))

# ---- E. loud refusals ----
print("E. loud refusals")
bad = []
bad.append(("cnTheta 0.4", variant("CrankNicolson", 0.002, 0.4, 0.02), "cnTheta"))
bad.append(("cnTheta 1.5", variant("CrankNicolson", 0.002, 1.5, 0.02), "cnTheta"))
bad.append(("div QUICK", variant("CrankNicolson", 0.002, 0.5, 0.02, div="QUICK"),
            "two-point"))
bad.append(("dualTime", variant("CrankNicolson", 0.002, 0.5, 0.02,
            extra_piso="    dualTime { innerTol 1e-6; maxInner 3; cfl 5;"
                       " localTimeScale false; }\n"), "dualTime"))
bad.append(("bad laplacian", variant("CrankNicolson", 0.002, 0.5, 0.02,
                                     laplacian="bogus"), ""))
# turbulence (and energy): take the turbulent channel case and switch ddt
t = TURB.replace("ddt       Euler;", "ddt       CrankNicolson;", 1)
t = re.sub(r"(piso\s*\{)", r"\1\n    cnTheta 0.5;", t, count=1)
bad.append(("turbulence", t, "does not carry turbulence"))
for name, text, msg in bad:
    r = run("refuse_" + re.sub(r"\W+", "_", name), text)
    out = r.stdout + r.stderr
    if r.returncode == 0:
        fail("E: '%s' was accepted (should refuse)" % name)
    elif msg and msg not in out:
        fail("E: '%s' refused without '%s': %s" % (name, msg, out[-400:]))
    else:
        print("   refused '%s' (exit %d)" % (name, r.returncode))

if FAILS:
    print("\n%d CHECK(S) FAILED" % len(FAILS))
    sys.exit(1)
print("\nALL PISO CRANK-NICOLSON CHECKS PASSED")