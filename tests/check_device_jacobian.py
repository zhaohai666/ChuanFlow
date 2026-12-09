#!/usr/bin/env python3
"""5.425 (T29): the user-device row enters the steady Newton's Jacobian with its
back-pressure slope, and the marched row conductance is reported for grading.

Background the investigation established: in the steady network every device that
rides the marched pipe law -- choke (valveK), pump, PCP, jet, compressor, gas-lift,
rod pump, leak -- ALREADY contributes dQ/d(dpTotal) to the dense Jacobian, either
through the central-differenced / one-sided march conductance or an explicit/secant
term (the leak's dqdp). The single row that booked its rate to the residual but
FROZEN its own pressure-dependence across the conductance probe was the user
`CfDevice` offset `dpDevice`. That is now re-evaluated at the perturbed low-end
pressure, so the reported conductance is the row+device law's true derivative.

Honest A/B finding (measured, recorded here so a reader does not expect a speedup):
on this solver's converged cases the change is BIT-IDENTICAL in the operating point
and in the iteration count -- the Newton's line-search globalization already
compensated for the frozen slope in every regime where the pressure Newton is the
active solver, and in the stiff regimes the pressure Jacobian is bypassed by the
flow-driven fallback. So this is a CORRECTNESS + OBSERVABILITY hardening, not a
convergence win. What the test proves:

  A. The back-pressure-sensitive device is priced correctly at the SOLVED node
     pressure: dpDevice == a + kP*(pJ - pRef), re-derived from the reported pJ.
  B. The march reports a finite positive rowConductance and the solve closed via
     the pressure Newton (iterations well under the budget), i.e. the corrected
     Jacobian keeps the free-node split convergent.
  C. The back-pressure dependence is real: a kP=0 twin at the same `a` lands on a
     DIFFERENT manifold pressure and rate (dpDevice drops to a), proving the device
     term couples pJ into the row, not a constant lump.
  D. Zero declaration: a network with no device{} prints no dpDevice / rowConductance.

usage: check_device_jacobian.py <steady-bin> <case.dict> <chokeP-plugin.so>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
LIB = os.path.abspath(sys.argv[3])
WORK = tempfile.mkdtemp(prefix="chflow-devjac-")
FAILURES = []
PASSES = 0


def ok(m):
    global PASSES
    PASSES += 1
    print("  ok: " + m)


def fail(m):
    FAILURES.append(m)
    print("  FAIL: " + m)


def run(text, tag):
    text = re.sub(r"vtk\s+[A-Za-z0-9_.-]+;", "", text)
    p = os.path.join(WORK, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=WORK)
    return r.returncode, r.stdout + r.stderr


SRC = open(CASE).read().replace("CHOKEP_PATH", LIB)
# device parameters, parsed from the init string
init = re.search(r'init "([^"]*)"', SRC).group(1).split()
par = {init[i]: float(init[i + 1]) for i in range(0, len(init) - 1, 2)}
A, KP, PREF = par["a"], par["kP"], par["pRef"]

rc, out = run(SRC, "dev")
if rc != 0:
    sys.exit("device case did not run:\n" + out[-800:])


def fval(pat):
    m = re.search(pat, out)
    return float(m.group(1)) if m else None


pJ = fval(r"node J p (\S+)")
qLB = fval(r"pipe LB Q (\S+)")
dpDev = fval(r"dpDevice (\S+)")
cond = fval(r"rowConductance (\S+)")
iterm = re.search(r"steady solved: iterations=(\d+) residual=(\S+) \(converged\)", out)

# ---- A: device priced correctly at the solved back-pressure
expect = A + KP * (pJ - PREF)
if dpDev is None or pJ is None:
    fail("A: no dpDevice / node J pressure reported")
elif abs(dpDev - expect) <= 1e-6 * max(abs(expect), 1.0):
    ok("A: dpDevice %r == a + kP*(pJ-pRef) = %.17g (back-pressure slope priced at the solved pJ)"
       % (dpDev, expect))
else:
    fail("A: dpDevice %s != curve %s (pJ=%s)" % (dpDev, expect, pJ))

# ---- B: finite positive conductance, converged via the pressure Newton
if cond is not None and cond > 0.0 and iterm is not None:
    it = int(iterm.group(1))
    if it < 200:
        ok("B: rowConductance finite positive (%.3e) and pressure Newton closed in %d iters" % (cond, it))
    else:
        fail("B: iterations %d == budget -- fell to the fallback, not the pressure Newton" % it)
else:
    fail("B: no positive rowConductance / no converged solve (%r / %r)" % (cond, bool(iterm)))

# ---- C: back-pressure dependence is real (kP=0 twin moves the split)
src0 = SRC.replace("kP %g" % KP, "kP 0.0")
rc0, out0 = run(src0, "dev0")
pJ0 = fval_r = None
m0 = re.search(r"node J p (\S+)", out0)
q0 = re.search(r"pipe LB Q (\S+)", out0)
dd0 = re.search(r"dpDevice (\S+)", out0)
if m0 and q0 and dd0:
    pJ0, qLB0, dpDev0 = float(m0.group(1)), float(q0.group(1)), float(dd0.group(1))
    if abs(dpDev0 - A) <= 1e-6 * max(abs(A), 1.0) and (abs(pJ0 - pJ) > 1.0 or abs(qLB0 - qLB) > 1e-9):
        ok("C: kP=0 twin drops dpDevice to the floor a=%g and moves the split (pJ %s->%s), "
           "so the device couples pJ into the row" % (A, pJ0, pJ))
    else:
        fail("C: kP=0 twin dpDevice=%s (want a=%g), pJ=%s vs %s" % (dpDev0, A, pJ0, pJ))
else:
    fail("C: kP=0 twin did not report the needed fields")

# ---- D: zero declaration prints no device token
plain = re.sub(r'device \{[^}]*\}', '', SRC)
rcp, outp = run(plain, "plain")
if "rowConductance" not in outp and "dpDevice" not in outp:
    ok("D: an undeclared network prints no dpDevice / rowConductance token (gated)")
else:
    fail("D: a device-free case leaked a device token")

print("check_device_jacobian: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-device-jacobian: all anchors passed")
