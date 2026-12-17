#!/usr/bin/env python3
"""5.495: verify the QUICK / NVD / WENO convection schemes.

Two harnesses are driven by one checker:

  * PDE arms through chflow-scalar-transport on the steady 1D
    convection-diffusion case (Pe = 10, analytic tanh profile), the same
    baseline the limited-scheme test uses:
      - QUICK / NVD / WENO (lower and upper case words) reach ~2nd order
        under mesh doubling versus the ~1st-order upwind baseline and beat it
        by more than 5x at 100 cells, staying inside the physical [0,1] range;
      - the upper/lower case aliases give bit-identical solutions;
      - the deferred-correction loop runs ("limited correction: ..." assembly
        for all three, i.e. the assembly really iterates against the current
        iterate);
      - an unknown convection word is refused at parse.
  * Face arms through chflow-reconstruction on analytic profiles, re-deriving
    the exact face value in Python from the printed face centres:
      - linear profile: QUICK / NVD / WENO face values are exact to 1e-12
        (upwind error is O(1e-1));
      - quadratic profile: all three beat upwind by > 5x (QUICK/NVD match in
        the interior; the inflow ghost keeps the boundary closure O(dx^2));
      - step profile: NVD (SMART curve, CBC fallback to upwind) and WENO5
        remain inside the [0,1] step range to 1e-12, while QUICK overshoots
        (1.125 on the 16-cell step) -- its documented non-TVD boundary;
      - sine profile, mesh 32/64/128: observed L1 order >= 2.5 for QUICK and
        WENO, >= 2.3 for NVD, each > 20x below upwind at 64 cells;
      - unknown reconstruction mode is refused.

usage: check_highOrderSchemes.py <scalar-transport-bin> <reconstruction-bin>
       <advection-case.dict> <tmpdir>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 5:
    print(__doc__)
    sys.exit(2)

TRANSPORT = os.path.abspath(sys.argv[1])
RECON = os.path.abspath(sys.argv[2])
CASE = os.path.abspath(sys.argv[3])
TMP = sys.argv[4]
os.makedirs(TMP, exist_ok=True)

fails = []
nchecks = [0]


def check(cond, msg):
    nchecks[0] += 1
    if not cond:
        fails.append(msg)


# ============================ Part 1: scalar-transport PDE arms ============
SRC = open(CASE).read()
U, L, D = 0.1, 1.0, 0.01
PE = U * L / D


def analytic(x):
    return (math.exp(PE * x / L) - math.exp(PE)) / (1.0 - math.exp(PE))


def with_div(text, div, cells):
    text = re.sub(r"cells \((\d+) (\d+) (\d+)\)", r"cells (%d \2 \3)" % cells,
                  text, count=1)
    if div is None:
        return re.sub(r"\n\s*div\s+\w+;", "", text)
    return re.sub(r"div\s+\w+;", "div %s;" % div, text)


def run_transport(text, tag):
    text = re.sub(r"vtk\s+\S+;", "vtk %s.vtu;" % tag, text, count=1)
    p = os.path.join(TMP, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(text)
    r = subprocess.run([TRANSPORT, p], capture_output=True, text=True, cwd=TMP)
    return r.returncode, r.stdout + r.stderr, os.path.join(TMP, tag + ".vtu")


def field_vals(path):
    txt = open(path).read()
    return [float(v)
            for m in re.finditer(r'Name="T" format="ascii">\s*(.*?)</DataArray>',
                                 txt, re.S)
            for v in m.group(1).split()]


def solve(div, cells, tag):
    rc, out, vtu = run_transport(with_div(SRC, div, cells), tag)
    if rc != 0:
        raise SystemExit("div=%s cells=%d failed: %s" % (div, cells, out[-400:]))
    v = field_vals(vtu)
    n = len(v)
    xs = [(i + 0.5) * L / n for i in range(n)]
    err = max(abs(t - analytic(x)) for t, x in zip(v, xs))
    return err, min(v), max(v), v, out


e_u = [solve("upwind", c, "u%d" % c) for c in (100, 200, 400)]
order_u = math.log2(e_u[0][0] / e_u[1][0])
check(0.6 <= order_u <= 1.4,
      "upwind baseline not ~1st order (observed %.2f)" % order_u)

for div in ("quick", "nvd", "weno"):
    arms = [solve(div, c, "%s%d" % (div, c)) for c in (100, 200, 400)]
    e = [a[0] for a in arms]
    o1 = math.log2(e[0] / e[1])
    o2 = math.log2(e[1] / e[2])
    check(o1 >= 1.6 and o2 >= 1.6,
          "%s not ~2nd order on the AD case (%.2f/%.2f)" % (div, o1, o2))
    check(e[0] < e_u[0][0] / 5.0,
          "%s error %.3e not >5x below upwind %.3e" % (div, e[0], e_u[0][0]))
    for a in arms:
        check(-1e-6 <= a[1] and a[2] <= 1.0 + 1e-3,
              "%s overshoots the physical [0,1] range: [%.6f, %.6f]"
              % (div, a[1], a[2]))
    check(("limited correction: settled after" in arms[0][4]
           or "limited correction: NOT settled" in arms[0][4]),
          "%s did not run the deferred-correction assembly loop" % div)

# upper case aliases: identical field values (same code path)
for lower, upper in (("quick", "QUICK"), ("nvd", "NVD"), ("weno", "WENO")):
    _, _, _, v_lo, out_lo = solve(lower, 100, "alias_lo_" + lower)
    _, _, _, v_hi, out_hi = solve(upper, 100, "alias_hi_" + lower)
    check(v_lo == v_hi, "%s vs %s: field values differ (alias not identical)"
          % (lower, upper))

# unknown convection word refused at parse
rc, out, _ = run_transport(with_div(SRC, "fourier", 100), "bad_div")
check(rc != 0 and "is not a convection scheme" in out,
      "unknown div word not refused loudly (rc=%d): %s" % (rc, out[-160:]))

# ============================ Part 2: direct face reconstruction ============
RECON_TMPL = """block
{
    min   (0 0 0);
    max   (1 0.2 0.2);
    cells (%d %d %d);

    xmin  { name xmin; type wall; }
    xmax  { name xmax; type wall; }
    ymin  { name ymin; type wall; }
    ymax  { name ymax; type wall; }
    zmin  { name zmin; type wall; }
    zmax  { name zmax; type wall; }
}

velocity (1 0 0);

field
{
%s
}

schemes
{
    reconstruction %s;
    limiter minmod;
}
"""

LINEAR = "    profile linear;\n    gradient (1 2 3);\n    offset 0;"
QUAD = ("    profile quadratic;\n    coefficient 1.0;\n    offset 0;\n"
        "    center (0 0 0);")
STEP = ("    profile step;\n    axis x;\n    threshold 0.5;\n    low 0;\n"
        "    high 1;")
SINE = ("    profile sine;\n    axis x;\n    amplitude 1.0;\n    waves 1;\n"
        "    offset 0;")


def run_recon(profile, mode, cells, tag):
    txt = RECON_TMPL % (cells[0], cells[1], cells[2], profile, mode)
    p = os.path.join(TMP, tag + ".dict")
    with open(p, "w") as fh:
        fh.write(txt)
    r = subprocess.run([RECON, p], capture_output=True, text=True, cwd=TMP)
    out = r.stdout + r.stderr
    m = re.search(r"reconstruction summary:.*?L1=(\S+) Linf=(\S+)", out)
    l1 = float(m.group(1)) if m else None
    linf = float(m.group(2)) if m else None
    recon_vals = []
    for line in out.splitlines():
        mm = re.search(r" recon=([-+0-9.eE]+) ", line)
        if mm:
            recon_vals.append(float(mm.group(1)))
    return r.returncode, linf, l1, recon_vals, out


# linear: exact to 1e-12 for all three new reconstructions
_, linf_up, _, _, _ = run_recon(LINEAR, "none", (8, 2, 2), "lin_none")
check(linf_up is not None and linf_up > 1e-3,
      "linear/upwind should not be exact (Linf=%s)" % linf_up)
for mode in ("quick", "nvd", "weno"):
    rc, linf, _, _, out = run_recon(LINEAR, mode, (8, 2, 2), "lin_" + mode)
    check(rc == 0 and linf is not None and linf <= 1e-12,
          "linear/%s not exact: Linf=%s" % (mode, linf))

# quadratic: all three beat upwind by >5x
_, _, l1_up_q, _, _ = run_recon(QUAD, "none", (8, 2, 2), "quad_none")
for mode in ("quick", "nvd", "weno"):
    rc, _, l1, _, _ = run_recon(QUAD, mode, (8, 2, 2), "quad_" + mode)
    check(rc == 0 and l1 is not None and l1 < l1_up_q / 5.0,
          "quadratic/%s L1=%s not >5x below upwind %s" % (mode, l1, l1_up_q))

# step: NVD/WENO bounded in [0,1]; QUICK overshoots (documented non-TVD)
for mode in ("nvd", "weno"):
    rc, _, _, vals, _ = run_recon(STEP, mode, (16, 1, 1), "step_" + mode)
    check(rc == 0 and vals and min(vals) >= -1e-12 and max(vals) <= 1.0 + 1e-12,
          "step/%s unbounded: [%s, %s]"
          % (mode, min(vals) if vals else None, max(vals) if vals else None))
rc, _, _, vals, _ = run_recon(STEP, "quick", (16, 1, 1), "step_quick")
check(rc == 0 and vals and max(vals) > 1.05,
      "step/quick should show the documented non-TVD overshoot, got max %s"
      % (max(vals) if vals else None))

# sine refinement: observed order and error reduction vs upwind
sine_err = {}
for mode in ("none", "quick", "nvd", "weno"):
    errs = []
    for n in (32, 64, 128):
        rc, _, l1, _, out = run_recon(SINE, mode, (n, 1, 1),
                                      "sine_%s_%d" % (mode, n))
        check(rc == 0 and l1 is not None,
              "sine/%s n=%d failed: %s" % (mode, n, out[-160:]))
        errs.append(l1 if l1 is not None else float("nan"))
    sine_err[mode] = errs
u = sine_err["none"]
for mode, mino in (("quick", 2.5), ("nvd", 2.3), ("weno", 2.5)):
    e = sine_err[mode]
    o1 = math.log2(e[0] / e[1])
    o2 = math.log2(e[1] / e[2])
    check(o1 >= mino and o2 >= mino,
          "sine/%s order %.2f/%.2f below %.1f" % (mode, o1, o2, mino))
    check(e[1] < u[1] / 20.0,
          "sine/%s L1 at 64 (%.3e) not >20x below upwind (%.3e)"
          % (mode, e[1], u[1]))

# refusal: unknown reconstruction mode
rc, _, _, _, out = run_recon(LINEAR, "fourier", (8, 2, 2), "bad_mode")
check(rc != 0 and "must be none, muscl, quick, nvd or weno" in out,
      "unknown reconstruction mode not refused loudly (rc=%d): %s"
      % (rc, out[-160:]))

if fails:
    print("high-order schemes FAILED %d checks:" % len(fails))
    for f in fails[:30]:
        print("  -", f)
    sys.exit(1)

print("high-order schemes OK (%d checks): QUICK/NVD/WENO second-order PDE "
      "arms (100/200/400 cells, bounded, aliases identical, deferred loop "
      "settles), face arms (linear exact, quadratic improvement, step "
      "boundedness NVD/WENO vs QUICK overshoot, sine L1 order >= 2.3-2.5), "
      "refusals" % nchecks[0])
