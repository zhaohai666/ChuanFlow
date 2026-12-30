#!/usr/bin/env python3
"""5.711 (K3): energy-equation Crank-Nicolson theta split witness.

Opt-in through `ddtExceptions { T CrankNicolson; }` (the PISO momentum arm
refuses a global CrankNicolson when energy coupling is present) plus
`energy { cnTheta ...; }` with cnTheta in [0.5, 1.0]. The equation advanced is

  V rho cp (T^n - T^old)/dt + theta L(T^n) = V src - (1-theta) L(T^old)

with L = div(phi, .) - lap(alphaEff, .). theta=1 is backward Euler on the
spatial operator (byte-identical to `ddt Euler`), theta=0.5 is pure
Crank-Nicolson (second order, A-stable).

On energyDecay's cosine mode in a closed box at rest, the cell-centred
Neumann Laplacian has the exact discrete eigenvalue
  lambda_d = 4 sin^2(pi / (2N)) / dx^2,
so each time step multiplies the mode amplitude by
  G(theta, dt) = (1 - (1-theta) dt alpha lambda_d)
               / (1 + theta dt alpha lambda_d).
This checker re-derives that factor independently of the C++ code and compares
it against the solver's reported Tmax; it also checks the observed time order,
the cnTheta=1 byte gate against Euler, and loud refusals.

Usage: check_energy_cn.py <chflow-piso-foam> <energyDecay/case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

EXE, CASE = sys.argv[1], sys.argv[2]
BASE = open(CASE).read()
TMP = tempfile.mkdtemp(prefix="chflow-energy-cn-", dir="/tmp")
T_END = 0.2
DTS = (0.02, 0.01, 0.005, 0.0025)
PI = math.pi
FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL:", msg)


def variant(dt=0.01, theta=0.5, cn=True, theta_set=True, exception="T",
            extra_energy="", div="upwind"):
    text = BASE
    if cn and exception:
        text = text.replace("ddt       Euler;",
                            "ddt       Euler;\n    ddtExceptions { %s CrankNicolson; }" % exception,
                            1)
    text = text.replace("div       upwind;", "div       " + div + ";", 1)
    text = text.replace("dt          1e-3;", "dt          %g;" % dt, 1)
    text = text.replace("endTime     0.2;", "endTime     %g;" % T_END, 1)
    text = text.replace("reportEvery 50;", "reportEvery 100000;\n    linearTol 1e-12;", 1)
    add = ("    cnTheta %g;\n" % theta) if theta_set else ""
    text = text.replace("    initialT 0;", add + extra_energy + "    initialT 0;", 1)
    return text


def run(text, tag, expect_zero=True):
    p = os.path.join(TMP, tag + ".dict")
    open(p, "w").write(text)
    r = subprocess.run([EXE, p], cwd=TMP, capture_output=True, text=True, timeout=120)
    if expect_zero and r.returncode != 0:
        fail("%s: exit %d\n%s" % (tag, r.returncode, r.stdout[-800:] + r.stderr[-800:]))
    return r


def tmax(r):
    vals = re.findall(r"energy: Tmin [\-\d.eE+]+ Tmax ([\-\d.eE+]+)", r.stdout)
    if not vals:
        fail("no final Tmax in output:\n" + r.stdout[-500:])
        return float("nan")
    return float(vals[-1])


def only_banner_diff(ra, rb):
    la, lb = ra.stdout.splitlines(), rb.stdout.splitlines()
    diff = [(a, b) for a, b in zip(la, lb) if a != b]
    return len(la) == len(lb) and all("time scheme" in a for a, _ in diff), diff, len(la)


# exact discrete-in-space decay rate of the cosine mode (N=40, dx=1/40)
N, DX, L, ALPHA = 40, 1.0 / 40.0, 1.0, 0.5
AMP = math.cos(PI / (2.0 * N))  # peak at cell-centre x0 = DX/2
LAMBDA_D = 4.0 * math.sin(PI / (2.0 * N)) ** 2 / (DX * DX)
A_RATE = ALPHA * LAMBDA_D
LIMIT = AMP * math.exp(-A_RATE * T_END)


def predicted(theta, dt):
    steps = int(round(T_END / dt))
    oc = 1.0 - theta
    g = (1.0 - oc * dt * A_RATE) / (1.0 + theta * dt * A_RATE)
    return AMP * g ** steps


# ---- A. byte gate: cnTheta = 1.0 reproduces the Euler arm bit for bit ----
print("A. byte gate cnTheta=1.0 vs Euler")
r_eu = run(variant(0.01, 1.0, cn=False), "euler_gate")
r_cn1 = run(variant(0.01, 1.0, cn=True, exception="T"), "cn1_gate")
if r_eu.returncode == 0 and r_cn1.returncode == 0:
    ok, diff, nlines = only_banner_diff(r_eu, r_cn1)
    if not ok:
        fail("A: cnTheta=1 differs from Euler beyond the banner: %r" % diff[:2])
    else:
        print("   %d lines identical except the time-scheme banner" % nlines)
        print("   Tmax=%.12f" % tmax(r_cn1))

# ---- B. CN theta=0.5 matches the exact theta-split amplification factor ----
print("B. CN theta=0.5 vs analytic discrete amplification (a=%.6f)" % A_RATE)
vals_cn = []
for dt in DTS:
    r = run(variant(dt, 0.5), "cn_%g" % dt)
    got, exp = tmax(r), predicted(0.5, dt)
    vals_cn.append(got)
    rel = abs(got - exp) / exp
    print("   dt=%-7g steps=%-4d Tmax=%.12f pred=%.12f rel=%.2e"
          % (dt, int(round(T_END / dt)), got, exp, rel))
    if rel > 2e-5:
        fail("B: dt=%g CN value %.10f vs predicted %.10f (rel %.2e)"
             % (dt, got, exp, rel))

# ---- C. observed order: CN ~2, theta=1 Euler ~1 against the semi-discrete limit ----
print("C. time order against semi-discrete limit %.12f" % LIMIT)
e_cn = [abs(v - LIMIT) for v in vals_cn]
p_cn = [math.log2(e_cn[i] / e_cn[i + 1]) for i in range(len(e_cn) - 1)]
print("   CN errors  %s  orders %s"
      % (["%.3e" % e for e in e_cn], ["%.3f" % p for p in p_cn]))
if not all(1.85 < p < 2.15 for p in p_cn):
    fail("C: CN orders %s not ~2" % (["%.3f" % p for p in p_cn]))

vals_eu = []
for dt in DTS:
    r = run(variant(dt, 1.0), "theta1_%g" % dt)
    got, exp = tmax(r), predicted(1.0, dt)
    vals_eu.append(got)
    if abs(got - exp) / exp > 2e-5:
        fail("C: dt=%g theta=1 value %.10f vs Euler prediction %.10f" % (dt, got, exp))
e_eu = [abs(v - LIMIT) for v in vals_eu]
p_eu = [math.log2(e_eu[i] / e_eu[i + 1]) for i in range(len(e_eu) - 1)]
print("   Euler errors %s  orders %s"
      % (["%.3e" % e for e in e_eu], ["%.3f" % p for p in p_eu]))
if not all(0.85 < p < 1.15 for p in p_eu):
    fail("C: Euler orders %s not ~1" % (["%.3f" % p for p in p_eu]))

# ---- D. the per-field exception actually changes the energy physics ----
print("D. ddtExceptions { T CrankNicolson; } drives the energy arm")
r_ex = run(variant(0.02, 0.5), "d_exception")
r_no = run(variant(0.02, 0.5, cn=False, theta_set=False), "d_no_cn")
line = "time scheme T CrankNicolson: quadratic 0 of %d" % int(round(T_END / 0.02))
if line not in r_ex.stdout:
    fail("D: missing '%s' in output" % line)
if abs(tmax(r_ex) - tmax(r_no)) < 1e-3:
    fail("D: CN exception did not change the temperature trajectory")
else:
    print("   Tmax CN=%.12f vs Euler=%.12f; banner '%s'" %
          (tmax(r_ex), tmax(r_no), line))
# The momentum arm's own CN guard remains intact when energy is present.
r_u = run(variant(0.02, 0.5, exception="U"), "d_momentum_guard", expect_zero=False)
if r_u.returncode == 0 or "CrankNicolson momentum does not carry the energy" not in (
        r_u.stdout + r_u.stderr):
    fail("D: PISO momentum CN guard with energy coupling was lost")

# ---- E. convection scheme combo: linear div still takes the theta split ----
print("E. cnTheta 0.5 with div linear")
r_lin = run(variant(0.01, 0.5, div="linear"), "e_linear")
got, exp = tmax(r_lin), predicted(0.5, 0.01)
print("   Tmax=%.12f (pure diffusion is div-independent: pred %.12f)" % (got, exp))
if abs(got - exp) / exp > 2e-5:
    fail("E: div linear value %.10f vs predicted %.10f" % (got, exp))

# ---- F. loud refusals ----
print("F. loud refusals")
phase = ("    phaseChange {\n        latentHeat 50000; solidusT 270;"
         " liquidusT 280; mushyConstant 10000; mushyEpsilon 0.001;\n    }\n")
bad = [
    ("cnTheta 0.4", variant(0.01, 0.4)),
    ("cnTheta 1.2", variant(0.01, 1.2)),
    ("cnTheta 0.4 rejected even under Euler",
     variant(0.01, 0.4, cn=False, theta_set=True)),
    ("phaseChange + CN theta 0.5",
     variant(0.01, 0.5, extra_energy=phase)),
]
for name, text in bad:
    r = run(text, "refuse_" + re.sub(r"\W", "_", name), expect_zero=False)
    if r.returncode == 0:
        fail("F: '%s' was accepted (should refuse)" % name)
    else:
        print("   refused '%s' (exit %d)" % (name, r.returncode))

if FAILS:
    print("\n%d CHECK(S) FAILED" % len(FAILS))
    sys.exit(1)
print("\nALL ENERGY CRANK-NICOLSON CHECKS PASSED")
