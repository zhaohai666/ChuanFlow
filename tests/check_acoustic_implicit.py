#!/usr/bin/env python3
"""5.432 (T34): implicit-in-time acoustic pressure (CFL-free) on the two-fluid
EOS acoustics layer (chflow-1d-twofluid).

usage: check_acoustic_implicit.py <exe> <case.dict>

The case is the E7c sealed gas bore (100 m, a = sqrt(gasR T) = sqrt(287*300),
uniform initialGauge vents at the outlet, hard-wall inlet, 2L/a reflection
period) plus acoustics{ implicit true; }. The acoustic layer is report-only, so
this whole feature cannot touch any non-acoustic anchor; this checker witnesses
the time-integration property itself:

  * behaviour-null flag: acoustics{ implicit false; } is byte-identical to the
    key being absent -- the explicit leapfrog of 5.183 is untouched;
  * the explicit arm is REFUSED at the coarse dt this case runs (the acoustic
    CFL a_max dt/dx_min exceeds cfl);
  * the implicit arm RUNS that same dt to endTime, all reported p' finite, and
    STAYS BOUNDED (max |p'| under 3x the initial gauge -- no blow-up), i.e. the
    acoustic CFL bound is genuinely removed;
  * the release wave still propagates and reflects: the hard-wall inlet p'
    changes sign (a reflected rarefaction) at least once over the run;
  * it is the same physics, not a new one: at a dt well inside the explicit
    limit, the implicit arm's peak |p'| agrees with the explicit arm's to a
    few percent (both are second-order for the linear system);
  * a non-boolean implicit value is refused loudly.
"""

import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1:3]

fails = []


def run_ok(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"case {path} failed rc={r.returncode}\n"
                         f"{r.stdout}\n{r.stderr}")
    return r.stdout


def expect_fatal(name, path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    msg = (r.stdout + r.stderr).lower()
    bad = r.returncode == 0 or ("fatal" not in msg and "error" not in msg)
    print(f"{'ok:  ' if not bad else 'FAIL:'} {name} refused "
          f"(rc={r.returncode})")
    if bad:
        fails.append(name)


def trace_wall_p(stdout):
    """[(t, pA)] for cell 0 (the hard-wall inlet), one per reported frame."""
    out, cur_t = [], None
    for ln in stdout.splitlines():
        tok = ln.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            cur_t = float(tok[1])
        elif tok[0] == "cell" and tok[1] == "0" and cur_t is not None:
            pa = None
            for w in tok:
                if w == "pA":
                    pa = tok[tok.index("pA") + 1]
            if pa is not None:
                out.append((cur_t, float(pa)))
                cur_t = None
    return out


def all_p_vals(stdout):
    vals = []
    for m in re.finditer(r"pA ([-0-9.e+]+)", stdout):
        try:
            vals.append(float(m.group(1)))
        except ValueError:
            vals.append(float("nan"))
    return vals


def sign_changes(vals):
    n = 0
    prev = None
    for v in vals:
        if v > 1e-6:
            s = 1
        elif v < -1e-6:
            s = -1
        else:
            continue
        if prev is not None and s != prev:
            n += 1
        prev = s
    return n


text = open(CASE).read()
if "implicit true;" not in text:
    raise SystemExit("case does not enable acoustics implicit true;")

with tempfile.TemporaryDirectory(prefix="cf_acim_") as td:
    def write(name, t):
        p = os.path.join(td, name)
        open(p, "w").write(t)
        return p

    p_imp = write("imp.dict", text)  # implicit true, coarse dt

    # ---- behaviour-null flag: implicit false == key absent, at a FINE dt ----
    # (at the case's coarse dt the explicit arm is legitimately refused, so the
    #  behaviour-null comparison is made where the explicit path actually runs)
    fine = text.replace("dt 0.05;", "dt 0.001;").replace(
        "reportEvery 1;", "reportEvery 5;")
    p_false = write("false.dict",
                    fine.replace("implicit true;", "implicit false;"))
    p_absent = write("absent.dict", re.sub(r"\s*implicit true;", "", fine))
    o_false = run_ok(p_false)
    o_absent = run_ok(p_absent)
    if o_false == o_absent:
        print("ok:   implicit false is byte-identical to omitting the key "
              "(explicit leapfrog of 5.183 untouched)")
    else:
        fails.append("implicit false differs from the key-absent twin")

    # ---- the explicit arm (false) is REFUSED at the case's coarse dt ----
    p_false_coarse = write("false_coarse.dict",
                           text.replace("implicit true;", "implicit false;"))
    expect_fatal("explicit arm at CFL-violating dt", p_false_coarse)

    # ---- implicit arm RUNS the same dt, finite + bounded ----
    o_imp = run_ok(p_imp)
    vals = all_p_vals(o_imp)
    finite = vals and all(v == v and abs(v) != float("inf") for v in vals)
    peak = max(abs(v) for v in vals) if vals else float("inf")
    # the initial gauge is 1e6; a bounded CFL-free solve keeps |p'| ~ p0
    if finite and peak < 3.0e6:
        print(f"ok:   implicit arm runs the refused dt to endTime, finite, "
              f"bounded: max |p'| = {peak:.4g} (< 3e6)")
    else:
        fails.append(f"implicit arm not finite/bounded: finite={finite} "
                     f"peak={peak:.4g}")

    # ---- the wave still propagates and reflects at the wall ----
    tr = trace_wall_p(o_imp)
    sc = sign_changes([v for (_t, v) in tr])
    if sc >= 1:
        print(f"ok:   release wave reaches and reflects at the wall: inlet p' "
              f"changes sign {sc}x over {len(tr)} frames")
    else:
        fails.append("inlet acoustic signal never changes sign (no reflection)")

    # ---- same physics: implicit ~ explicit at a fine, CFL-respecting dt ----
    fine = text.replace("dt 0.05;", "dt 0.001;").replace(
        "reportEvery 1;", "reportEvery 5;")
    p_imp_fine = write("imp_fine.dict", fine)
    p_exp_fine = write("exp_fine.dict",
                       re.sub(r"\s*implicit true;", "", fine))
    peak_imp = max(abs(v) for v in all_p_vals(run_ok(p_imp_fine)))
    peak_exp = max(abs(v) for v in all_p_vals(run_ok(p_exp_fine)))
    rel = abs(peak_imp - peak_exp) / peak_exp if peak_exp else float("inf")
    if rel < 0.08:
        print(f"ok:   implicit converges to the explicit physics at fine dt: "
              f"peak|p'| {peak_imp:.6g} vs {peak_exp:.6g} (rel {rel*100:.1f}%)")
    else:
        fails.append(f"implicit peak|p'| differs from explicit: "
                     f"{peak_imp:.6g} vs {peak_exp:.6g} ({rel*100:.1f}%)")

    # ---- non-boolean flag refused ----
    expect_fatal("non-boolean implicit", write(
        "bad.dict", text.replace("implicit true;", "implicit maybe;")))

print()
if fails:
    print(f"FAILED ({len(fails)}):")
    for f in fails:
        print("  -", f)
    raise SystemExit(1)
print("all implicit-acoustics judgments passed")
