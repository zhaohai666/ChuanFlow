#!/usr/bin/env python3
"""5.445: characteristic (Riemann-invariant) open boundaries for the 3D
compressible Euler app.

  A1  a uniform subsonic state whose far field equals it must be preserved to
      machine precision: mass/momentum/energy frozen, pmin == pmax, zero wall
      impulse. Any error in the invariant bookkeeping perturbs this.

  A2  a Sod diaphragm between open ends drains: by t = 4 (four acoustic
      crossings) the tube sits near the far field -- max|p - p_inf| small,
      |u| small, mass below the initial value (it left through the faces).

  A3  the wall twin of A2 keeps its mass exactly and still holds a trapped
      compression at the same time -- the pair is what makes A2 a statement
      about transmission rather than about slow relaxation.

  plus the refusals: an unknown patch name and an unknown far-field key.

usage: check_compressible_characteristic.py <compressible-binary>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 2:
    sys.exit("usage: check_compressible_characteristic.py <compressible-binary>")

EXE = os.path.abspath(sys.argv[1])
FAILURES = []
TMP = tempfile.mkdtemp(prefix="chflow-characteristic-")


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def case(diaphragm, rhoL, pL, rhoR, pR, uL, open_ends, endtypes):
    ffL = ("    left  { rho %s; p %s; velocity (%s 0 0); }\n" % (rhoR, pR, uL)) if open_ends else ""
    ffR = ("    right { rho %s; p %s; velocity (%s 0 0); }\n" % (rhoR, pR, uL)) if open_ends else ""
    return """
block
{{
    min   (0 0 0);
    max   (1 0.1 0.1);
    cells (50 1 1);
    xmin  {{ name left;   type {tl}; }}
    xmax  {{ name right;  type {tr}; }}
    ymin  {{ name bottom; type wall;   }}
    ymax  {{ name top;    type wall;   }}
    zmin  {{ name front;  type symmetry; }}
    zmax  {{ name back;   type symmetry; }}
}}
fluid {{ gamma 1.4; }}
initial
{{
    diaphragm {dia};
    left  {{ rho {rl}; p {pl}; u {ul}; }}
    right {{ rho {rr}; p {pr}; u 0.0; }}
}}
{charblock}time {{ dt 0.004; endTime {te}; reportEvery 200; }}
output {{ vtk out.vtu; }}
""".format(tl=endtypes[0], tr=endtypes[1], dia=diaphragm, rl=rhoL, pl=pL, ul=uL,
           rr=rhoR, pr=pR,
           charblock=("characteristic\n{\n%s%s}\n" % (ffL, ffR)) if open_ends else "",
           te=4.0 if open_ends or diaphragm < 0.9 else 0.5)


def run(tag, text, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-900:]))
        return None
    if not expect_zero and p.returncode == 0:
        fail("%s: should have been refused, exited 0" % tag)
    return blob


def last_report(blob):
    m = None
    for m in re.finditer(r"euler t (\S+) mass (\S+) mom (\S+) energy (\S+) impulse (\S+) "
                         r"pmin (\S+) pmax (\S+)", blob):
        pass
    return None if m is None else [float(g) for g in m.groups()]


def first_report(blob):
    m = re.search(r"euler start: cells \d+ mass (\S+) mom (\S+) energy (\S+)", blob)
    return [float(g) for g in m.groups()]


def fields(vtu):
    txt = open(vtu, encoding="utf-8").read()
    out = {}
    for name in ("rho", "p", "U"):
        m = re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, txt, re.S)
        if not m:
            fail("vtu: no field %s" % name)
            return None
        out[name] = [float(v) for v in m.group(1).split()]
    return out


def main():
    # ---- A1: the uniform fixed point ----
    blob = run("fixed", case(1e9, 1.0, 1.0, 1.0, 1.0, 0.3, True, ("inlet", "outlet")))
    if blob is not None:
        s0 = first_report(blob)
        r = last_report(blob)
        if r is not None:
            t, mass, mom, energy, impulse, pmin, pmax = r
            if abs(mass - s0[0]) > 1e-12 * s0[0] or abs(energy - s0[2]) > 1e-12 * s0[2]:
                fail("A1: the fixed point drifted: mass %r energy %r" % (mass, energy))
            elif abs(pmin - 1.0) > 1e-12 or abs(pmax - 1.0) > 1e-12:
                fail("A1: p left 1: [%r, %r]" % (pmin, pmax))
            elif abs(impulse) > 1e-12:
                fail("A1: wall impulse appeared: %r" % impulse)
            else:
                ok("A1: the uniform subsonic state is preserved to machine precision")

    # ---- A2: Sod between open ends drains to the far field ----
    blob = run("sodopen", case(0.3, 1.0, 1.0, 0.125, 0.1, 0.0, True, ("inlet", "outlet")))
    f2 = None
    if blob is not None:
        s0 = first_report(blob)
        r = last_report(blob)
        f2 = fields(os.path.join(TMP, "out.vtu"))
        if r is not None and f2 is not None:
            mass = r[1]
            pmax = max(f2["p"])
            pmin = min(f2["p"])
            umax = max(abs(v) for v in f2["U"][0::3])
            print("  A2: mass %.6f (start %.6f) p [%.4f, %.4f] umax %.4f"
                  % (mass, s0[0], pmin, pmax, umax))
            if mass >= s0[0] * (1.0 - 1e-9):
                fail("A2: the tube did not drain: mass %r" % mass)
            elif pmax > 0.20:
                fail("A2: a compression above 0.20 survived (reflection?): pmax %r" % pmax)
            elif abs(pmin - 0.1) > 0.06 or abs(pmax - 0.1) > 0.06:
                fail("A2: p did not settle near the far field: [%r, %r]" % (pmin, pmax))
            elif umax > 0.15:
                fail("A2: the tube is still moving: umax %r" % umax)
            else:
                ok("A2: the Sod wave passed out and the tube rests at the far field")

    # ---- A3: the wall twin keeps its mass and its compression ----
    blob = run("sodwall", case(0.3, 1.0, 1.0, 0.125, 0.1, 0.0, False, ("wall", "wall")))
    if blob is not None:
        s0 = first_report(blob)
        r = last_report(blob)
        f3 = fields(os.path.join(TMP, "out.vtu"))
        if r is not None and f3 is not None:
            mass = r[1]
            pmax = max(f3["p"])
            print("  A3: mass %.6f pmax %.4f" % (mass, pmax))
            if abs(mass - s0[0]) > 1e-9 * s0[0]:
                fail("A3: the closed tube lost mass: %r vs %r" % (mass, s0[0]))
            elif f2 is not None and pmax <= max(f2["p"]) * 1.5:
                fail("A3: the wall twin does not hold a trapped compression: pmax %r"
                     % pmax)
            else:
                ok("A3: the closed twin conserves mass and keeps the trapped wave")

    # ---- refusals ----
    blob = run("refuseName",
               case(0.3, 1.0, 1.0, 0.125, 0.1, 0.0, True, ("inlet", "outlet"))
               .replace("left  { rho 0.125; p 0.1; velocity",
                        "nope  { rho 0.125; p 0.1; velocity"),
               expect_zero=False)
    if blob is not None and "no patch named" not in blob:
        fail("refuseName: did not name the unknown patch")
    elif blob is not None:
        ok("unknown characteristic patch refused by name")

    blob = run("refuseKey",
               case(0.3, 1.0, 1.0, 0.125, 0.1, 0.0, True, ("inlet", "outlet"))
               .replace("velocity (0.0 0 0); }\n    right",
                        "velocity (0.0 0 0); temperature 9; }\n    right"),
               expect_zero=False)
    if blob is not None and "unknown key" not in blob:
        fail("refuseKey: did not name the unknown key")
    elif blob is not None:
        ok("unknown far-field key refused by name")

    if FAILURES:
        raise SystemExit("%d characteristic checks FAILED" % len(FAILURES))
    print("compressible characteristic verify: all checks pass")


if __name__ == "__main__":
    main()
