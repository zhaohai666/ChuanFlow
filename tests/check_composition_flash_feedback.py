#!/usr/bin/env python3
"""5.431 (T35): the per-cell composition flash fed back into the two-fluid
equations as the no-slip homogeneous mixture density (the tested steady
liveFlash recipe, not a density override and not a mass source).

usage: check_composition_flash_feedback.py <exe> <case.dict>

The case is G1's pressure-driven line (fixedPressure 12 MPa in, 2 MPa out,
wallis slip 0 -> uniform stationary holdup) plus composition{ flashFeedback
true; }. The checker witnesses, without re-implementing the flash:

  * behaviour-null default: a run with flashFeedback false; is bit-identical,
    line for line, to a run where the key is absent entirely -- the flash stays
    a pure diagnostic and every existing case is untouched;
  * the feedback reaches the equations: the converged mixture velocity of the
    feedback run differs materially (>5%) from the diagnostic twin;
  * it is FINITE and STEADY: every frame of the feedback run is finite (no
    nan/inf/non-finite, no negative-gas-mass guard, no fatal) and the last 30%
    of frames are steady to a tight tolerance -- unlike the naive density
    override, which tripped the conservation guard on this same 6x front;
  * it is a genuine fixed point, not a dt artifact: halving dt reproduces the
    converged steady vm to a tight tolerance;
  * a non-boolean flashFeedback value is refused loudly.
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


def run(path):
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


def tvm_lines(stdout):
    """[(t, vm, dp)] in order from the [chflow] progress lines."""
    out = []
    for ln in stdout.splitlines():
        tok = ln.replace("[chflow]", "").split()
        if len(tok) >= 6 and tok[0] == "t" and tok[2] == "vm":
            out.append((float(tok[1]), float(tok[3]), float(tok[5])))
    return out


def final_vm(stdout):
    m = tvm_lines(stdout)
    return m[-1] if m else None


def all_finite(stdout):
    return not re.search(r"nan|inf|non-finite|negative|fatal|error:",
                         stdout, re.IGNORECASE)


text = open(CASE).read()
if "flashFeedback true;" not in text:
    raise SystemExit("case does not enable flashFeedback true;")

with tempfile.TemporaryDirectory(prefix="cf_ffb_") as td:
    def write(name, t):
        p = os.path.join(td, name)
        open(p, "w").write(t)
        return p

    fb_case = write("fb.dict", text)

    # ---- behaviour-null default: false == key absent ----
    p_false = write("false.dict", text.replace("flashFeedback true;",
                                               "flashFeedback false;"))
    p_absent = write("absent.dict",
                     re.sub(r"\s*flashFeedback true;", "", text))
    out_false = run(p_false)
    out_absent = run(p_absent)
    if out_false == out_absent:
        print("ok:   flashFeedback false is bit-identical to omitting the key "
              "(opt-in flag is behaviour-null off)")
    else:
        fails.append("flashFeedback false differs from the key-absent twin")
        a, b = out_false.splitlines(), out_absent.splitlines()
        for j in range(max(len(a), len(b))):
            x = a[j] if j < len(a) else "<eof>"
            y = b[j] if j < len(b) else "<eof>"
            if x != y:
                print(f"first diff line {j}:\n  false:  {x}\n  absent: {y}")
                break

    diag_final = final_vm(out_absent)  # diagnostic (no feedback) steady state

    # ---- feedback run: finite, steady, reaches equations ----
    out_fb = run(fb_case)
    if not all_finite(out_fb):
        fails.append("feedback run produced a non-finite value or a fatal")
    if "gas mass went negative" in out_fb:
        fails.append("feedback run tripped the conservation guard")
    else:
        print("ok:   feedback run stays finite and never trips the gas-mass "
              "guard (the naive density override could not)")

    m = tvm_lines(out_fb)
    if not m:
        fails.append("feedback run reported no progress frames")
    else:
        tail = m[int(len(m) * 0.7):]
        vms = [x[1] for x in tail]
        spread = (max(vms) - min(vms)) / max(abs(vms[-1]), 1e-30)
        if spread < 1e-9:
            print(f"ok:   feedback steady (last {len(tail)} frames, spread "
                  f"{spread:.2e}); final vm {vms[-1]:.6f}")
        else:
            fails.append(f"feedback not steady: last-frame spread {spread:.2e}")

        if diag_final is None:
            fails.append("diagnostic twin reported no frames")
        else:
            moved = abs(vms[-1] - diag_final[1]) / abs(diag_final[1])
            if moved > 0.05:
                print(f"ok:   feedback reaches the equations: steady vm moved "
                      f"{moved*100:.1f}% ({diag_final[1]:.4f} -> {vms[-1]:.4f})")
            else:
                fails.append(f"feedback did not move the answer materially: "
                             f"{moved*100:.2f}%")

    # ---- fixed point, not a dt artifact: halve dt ----
    p_half = write("half.dict",
                   text.replace("dt 0.1;", "dt 0.05;")
                       .replace("reportEvery 1;", "reportEvery 10;"))
    out_half = run(p_half)
    if not all_finite(out_half):
        fails.append("dt-refined feedback run non-finite")
    else:
        f_half = final_vm(out_half)
        f_full = m[-1][1] if m else None
        if f_half and f_full is not None:
            rel = abs(f_half[1] - f_full) / abs(f_full)
            if rel < 1e-6:
                print(f"ok:   steady is a fixed point: dt 0.1 -> {f_full:.8f}, "
                      f"dt 0.05 -> {f_half[1]:.8f} (rel {rel:.1e})")
            else:
                fails.append(f"steady not step-independent: dt 0.1 {f_full} vs "
                             f"dt 0.05 {f_half[1]} (rel {rel:.1e})")

    # ---- loud rejection of a non-boolean flag ----
    expect_fatal("non-boolean flashFeedback",
                 write("bad.dict",
                       text.replace("flashFeedback true;",
                                    "flashFeedback maybe;")))

print()
if fails:
    print(f"FAILED ({len(fails)}):")
    for f in fails:
        print("  -", f)
    raise SystemExit(1)
print("all composition-flash-feedback judgments passed")
