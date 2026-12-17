#!/usr/bin/env python3
"""5.427 (T30): the second-order limited (TVD) convection family on the implicit
Gauss div, as a bounded deferred correction.

The incompressible FVM's convection previously offered only the linear two-point
family: `upwind` (first order, diffusive), `linear` (central, second order but
unbounded/oscillatory across a discontinuity), and `blend`. This adds a limited
high-resolution family -- minmod / vanLeer / MC / superbee -- assembled as a
BOUNDED deferred correction: the implicit matrix keeps the first-order upwind
fluxes (an M-matrix, monotone) and the anti-diffusive MUSCL face excess is added
explicitly from the current iterate, so it lifts the scheme to second order where
the field is smooth and collapses back to upwind at an extremum (no new overshoot).
Because the correction is deferred, the transport apps re-assemble it until the
field settles; the two-point schemes take exactly one assembly and are unchanged.

Anchors (steady 1D convection-diffusion, Pe=10, analytic Tanh profile):
  A. DEFAULT BIT-EXACT. `div upwind` with no correction loop reproduces the standing
     advection answer; the limited branch never runs for it.
  B. SECOND ORDER. Every limited scheme shows an observed order near 2 under mesh
     doubling, versus upwind's ~1, and its error is far smaller at the same mesh.
  C. BOUNDED. Each limited scheme's min/max stays inside the physical Dirichlet
     range [0, 1] (+ a discretisation margin) -- high order without overshoot.
  D. REFUSAL. An unknown convection word is refused at parse (would silently be
     mistaken for upwind otherwise).

usage: check_limitedScheme.py <scalar-transport-bin> <advection-case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
WORK = tempfile.mkdtemp(prefix="chflow-lim-")
FAILURES = []
PASSES = 0


def ok(m):
    global PASSES
    PASSES += 1
    print("  ok: " + m)


def fail(m):
    FAILURES.append(m)
    print("  FAIL: " + m)


SRC = open(CASE).read()
U, L, D = 0.1, 1.0, 0.01
PE = U * L / D


def analytic(x):
    return (math.exp(PE * x / L) - math.exp(PE)) / (1.0 - math.exp(PE))


def with_div(text, div, cells):
    text = re.sub(r"cells \((\d+) (\d+) (\d+)\)", r"cells (%d \2 \3)" % cells, text, count=1)
    if div is None:
        return re.sub(r"\n\s*div\s+\w+;", "", text)
    return re.sub(r"div\s+\w+;", "div %s;" % div, text)


def run(text, tag):
    text = re.sub(r"vtk\s+\S+;", "vtk %s.vtu;" % tag, text, count=1)
    p = os.path.join(WORK, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr, os.path.join(WORK, tag + ".vtu")


def field(path):
    txt = open(path).read()
    return [float(v) for m in re.finditer(r'Name="T" format="ascii">\s*(.*?)</DataArray>',
                                          txt, re.S) for v in m.group(1).split()]


def solve(div, cells, tag):
    rc, out, vtu = run(with_div(SRC, div, cells), tag)
    if rc != 0:
        raise SystemExit("div=%s cells=%d failed:\n%s" % (div, cells, out[-400:]))
    v = field(vtu)
    n = len(v)
    xs = [(i + 0.5) * L / n for i in range(n)]
    err = max(abs(t - analytic(x)) for t, x in zip(v, xs))
    return err, min(v), max(v)


# ---------------------------------------------------------------- A default bit-exact
rc_a, out_a, _ = run(with_div(SRC, "upwind", 100), "a1")
rc_b, out_b, _ = run(with_div(SRC, None, 100), "a2")
norm = lambda s: "\n".join(l for l in s.splitlines() if "vtk: wrote" not in l)
if rc_a == 0 and rc_b == 0 and norm(out_a) == norm(out_b):
    ok("A: `div upwind` and an absent div word produce the identical solve (the "
       "default two-point path is bit-identical; the limited branch never runs)")
else:
    fail("A: default not identical to upwind")

# ---------------------------------------------------------------- B second order
LIMITS = ["minmod", "vanLeer", "MC", "superbee"]
e_u = [solve("upwind", c, "u%d" % c)[0] for c in (100, 200, 400)]
order_u = math.log(e_u[0] / e_u[1]) / math.log(2)
if 0.6 <= order_u <= 1.4:
    ok("B: upwind is first order (observed %.2f), the baseline to beat" % order_u)
else:
    fail("B: upwind order %.2f not ~1" % order_u)

all_second = True
for div in LIMITS:
    e = [solve(div, c, "%s%d" % (div, c))[0] for c in (100, 200, 400)]
    o1 = math.log(e[0] / e[1]) / math.log(2)
    o2 = math.log(e[1] / e[2]) / math.log(2)
    much_better = e[0] < e_u[0] / 5.0
    if o1 >= 1.6 and o2 >= 1.6 and much_better:
        ok("B: %s converges ~2nd order (%.2f/%.2f) and beats upwind by %.1fx at 100 cells"
           % (div, o1, o2, e_u[0] / e[0]))
    else:
        all_second = False
        fail("B: %s order %.2f/%.2f or error ratio %.2f not second-order-better"
             % (div, o1, o2, e_u[0] / e[0]))

# ---------------------------------------------------------------- C bounded (TVD)
bad = []
for div in LIMITS:
    _, lo, hi = solve(div, 100, "c_%s" % div)
    if lo < -1e-6 or hi > 1.0 + 1e-3:
        bad.append("%s=[%.4f,%.4f]" % (div, lo, hi))
if not bad:
    ok("C: every limited scheme stays inside the physical [0,1] Dirichlet range "
       "(TVD: second order with no new overshoot)")
else:
    fail("C: overshoot outside [0,1]: " + ", ".join(bad))

# ---------------------------------------------------------------- D refusal
rc_bad, out_bad, _ = run(with_div(SRC, "fourier", 100), "d")
if rc_bad != 0 or "is not a convection scheme" in out_bad:
    ok("D: an unknown convection word is refused at parse (would be mistaken for upwind)")
else:
    fail("D: unknown convection scheme accepted")

print("check_limitedScheme: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-limited-scheme: all anchors passed")
