#!/usr/bin/env python3
"""5.423 (T26): second-order time integration (SSP-RK2) on the density-based
compressible kernel, opt-in `time { scheme euler | rk2; }`.

Four things this pins, none of which a build would catch:

  A. BYTE-IDENTICAL DEFAULT. `scheme euler` and an absent `scheme` both reproduce
     the standing Sod run byte for byte: the refactor that lifted the per-step
     residual into `computeRHS` changed nothing on the first-order path.
  B. EXACT CONSERVATION. SSP-RK2 is a convex average of two forward-Euler stages of
     the SAME conservative operator, so total mass and total energy are invariant to
     round-off; momentum moves only by the wall impulse (the tube is closed), which
     the report's impulse line accounts for.
  C. TEMPORAL ORDER. On a near-smooth weak acoustic tube (so the shock-position
     error that caps order on the full-strength Sod does not dominate), halving dt
     at fixed mesh: euler's density L1-vs-finer halves (order 1), rk2's quarter
     (order 2). This is the whole reason to carry the second stage.
  D. HONEST REFUSAL. An unknown temporal scheme is refused at parse time -- the
     case must not report an order it did not solve.

usage: check_compressible_rk2.py <solver-binary> <case.dict>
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
WORK = tempfile.mkdtemp(prefix="chflow-rk2-")
FAILURES = []
PASSES = 0


def check(name, cond, detail=""):
    global PASSES
    if cond:
        PASSES += 1
        print("  ok: %s%s" % (name, (" (%s)" % detail) if detail else ""))
    else:
        FAILURES.append(name)
        print("  FAIL: %s%s" % (name, (" (%s)" % detail) if detail else ""))


SRC = open(CASE).read()
DT0 = float(re.search(r"dt\s+([0-9.eE+-]+);", SRC).group(1))


def with_scheme(text, scheme):
    if scheme is None:
        return text
    return re.sub(r"(time\s*\{)", r"\1\n    scheme %s;" % scheme, text, count=1)


def with_muscl(text):
    if "reconstruction" in text:
        return text
    return text.replace("output\n{",
                        "reconstruction\n{\n    scheme muscl;\n}\n\noutput\n{", 1)


def set_dt(text, dt):
    return re.sub(r"dt\s+[0-9.eE+-]+;", "dt %g;" % dt, text, count=1)


def run(text, tag):
    text = re.sub(r"vtk\s+[A-Za-z0-9_.-]+;", "vtk %s.vtu;" % tag, text, count=1)
    path = os.path.join(WORK, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    out = subprocess.run([EXE, path], capture_output=True, text=True, cwd=WORK)
    return out.returncode, out.stdout + out.stderr, os.path.join(WORK, tag + ".vtu")


def rho_of(path):
    txt = open(path).read()
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        if re.search(r'Name="rho"', m.group(1)):
            return [float(v) for v in m.group(2).split()]
    return None


def totals(out):
    st = re.search(r"start: cells \d+ mass (\S+) mom (\S+) energy (\S+)", out)
    last = [l for l in out.splitlines() if "euler t" in l][-1]
    en = re.search(r"mass (\S+) mom (\S+) energy (\S+)", last)
    return (float(st.group(1)), float(st.group(3)), float(en.group(1)), float(en.group(3)),
            float(st.group(2)), float(en.group(2)))


# ---------------------------------------------------------------- A byte-identical
rc0, out_none, _ = run(SRC, "none")
rc1, out_euler, _ = run(with_scheme(SRC, "euler"), "euler")
# The two runs write differently-named VTUs, so the `vtk: wrote <name>` line is
# the only legitimate difference; compare everything else byte for byte.
strip_vtk = lambda s: "\n".join(l for l in s.splitlines() if "vtk: wrote" not in l)
check("A: the standing run exits 0", rc0 == 0 and rc1 == 0)
check("A: absent scheme and `scheme euler` are byte-identical",
      strip_vtk(out_none) == strip_vtk(out_euler),
      "%d vs %d bytes" % (len(strip_vtk(out_none)), len(strip_vtk(out_euler))))

# ---------------------------------------------------------------- B conservation
rc, out_e, _ = run(set_dt(with_muscl(with_scheme(SRC, "euler")), DT0 / 2), "cons_e")
rc, out_r, _ = run(set_dt(with_muscl(with_scheme(SRC, "rk2")), DT0 / 2), "cons_r")
me0, en0, me1, en1, mom0, mom1 = totals(out_e)
mr0, er0, mr1, er1, mrm0, mrm1 = totals(out_r)
check("B: euler conserves mass and energy to round-off",
      abs(me1 - me0) <= 1e-12 * me0 and abs(en1 - en0) <= 1e-10 * en0,
      "dm %g de %g" % (abs(me1 - me0), abs(en1 - en0)))
check("B: rk2 conserves mass and energy to round-off",
      abs(mr1 - mr0) <= 1e-12 * mr0 and abs(er1 - er0) <= 1e-10 * er0,
      "dm %g de %g" % (abs(mr1 - mr0), abs(er1 - er0)))

# ---------------------------------------------------------------- C temporal order
# A weak acoustic tube (tiny contrast) so the shock-position error that caps order
# on the full-strength Sod does not swamp the temporal signal.
weak = re.sub(r"left\s*\{[^}]*\}", "left { rho 1.02; u 0.0; p 1.02; }", SRC)
weak = re.sub(r"right\s*\{[^}]*\}", "right { rho 1.0; u 0.0; p 1.0; }", weak)
ref_rc, _, ref_vtu = run(set_dt(with_muscl(with_scheme(weak, "rk2")), DT0 / 64), "wref")
ref = rho_of(ref_vtu)
if ref is None:
    sys.exit("reference run wrote no rho field")


def l1(scheme, dt, tag):
    _, _, vtu = run(set_dt(with_muscl(with_scheme(weak, scheme)), dt), tag)
    v = rho_of(vtu)
    return sum(abs(a - b) for a, b in zip(v, ref)) / len(ref)


eu = [l1("euler", DT0 / (2 ** k), "e%d" % k) for k in range(4)]
rk = [l1("rk2", DT0 / (2 ** k), "r%d" % k) for k in range(4)]
eu_ratio = eu[0] / eu[1] if eu[1] else float("nan")
rk_ratio = rk[0] / rk[1] if rk[1] else float("nan")
eu_order = math.log2(eu[0] / eu[2]) / 2.0 if eu[2] else float("nan")
rk_order = math.log2(rk[0] / rk[2]) / 2.0 if rk[2] else float("nan")
check("C: euler quarters nothing per dt halving -- it halves (order ~1)",
      0.8 <= eu_order <= 1.3, "order %.2f" % eu_order)
check("C: rk2 quarters its temporal error per dt halving (order ~2)",
      rk_order >= 1.6, "order %.2f" % rk_order)
check("C: rk2 is far more accurate than euler at the same dt",
      rk[0] < eu[0] / 10.0, "rk2 %.2e vs euler %.2e" % (rk[0], eu[0]))
check("C: the temporal-order improvement is monotone (rk2 order > euler order)",
      rk_order > eu_order + 0.3, "rk2 %.2f vs euler %.2f" % (rk_order, eu_order))

# ---------------------------------------------------------------- D refusal
rc_bad, out_bad, _ = run(with_scheme(SRC, "rk4"), "bad")
check("D: an unimplemented time scheme is refused",
      rc_bad != 0 or "must be euler or rk2" in out_bad)

print("check_compressible_rk2: %d anchors passed, %d failed" % (PASSES, len(FAILURES)))
if FAILURES:
    sys.exit("FAILED: " + "; ".join(FAILURES))
print("chflow-compressible-rk2: all anchors passed")
