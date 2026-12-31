#!/usr/bin/env python3
"""5.737 (LOOP2P) checker: the declarative two-phase mixture on the
distributed loop.

Replays every printed frame from stdout alone (no kernel calls):

  hydraulics  With bulkModulus 1e14 the cell storage term is negligible, so
              every face flow of one pipe is the same q and the summed
              momentum rows collapse to one closed recursion
                I/dt (q - q_prev) + R q = dp,
              I = sum rho_k l_k / A, R = sum 32 mu_k l_k / (A D^2), the face
              properties frozen at the step's committed upwind-cell holdup
              (the same loopFaceProps rule: face 0 -> cell 0, face k -> cell
              k-1, face N -> cell N-1). The spans keep Re < 660, where the
              Churchill law the kernel prices is 64/Re to ~1e-13 relative, so
              the laminar closed form is the kernel's own law.
  transport   The implicit upwind shift at a uniform face flow
                a_j <- (a_j_old + C a_up_j) / (1 + C),  C = q dt / V,
              with a_up(-1) = the from-node's declared alpha, replayed cell
              by cell in flow order -- exactly what the kernel's one dense
              tridiagonal solve collapses to.
  refusals    The loader gate: twoFluid key whitelist, positive mixture
              properties, alpha0 in [0, 1], and the holdup keys (node alpha,
              pipe alpha0) refused outside loopDyn{ twoFluid{} }.
"""

import math
import re
import subprocess
import sys
from pathlib import Path

EXE = sys.argv[1]
CASE_DIR = Path(sys.argv[2])

RHO_L, RHO_G, MU_L, MU_G = 1000.0, 20.0, 0.01, 1e-5
FAILS = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("" if ok else " -- " + detail))
    if not ok:
        FAILS.append(name)


def rho_mix(a):
    return a * RHO_L + (1.0 - a) * RHO_G


def mu_mix(a):
    return a * MU_L + (1.0 - a) * MU_G


def run(case_file):
    p = subprocess.run([EXE, str(CASE_DIR / case_file)],
                       capture_output=True, text=True)
    return p.stdout + p.stderr, p.returncode


NUM = r"[-+0-9.eE]+"


def parse_frames(text):
    """-> list of (t, {pipe: (q_list, p_list)}, {pipe: alpha_list})."""
    frames = []
    cur_t = None
    q_p = {}
    al = {}
    for line in text.splitlines():
        line = re.sub(r"^\[chflow\] ", "", line)
        if line.startswith("t "):
            if cur_t is not None:
                frames.append((cur_t, q_p, al))
                q_p, al = {}, {}
            cur_t = float(line.split()[1])
        elif line.startswith("loopPipe "):
            m = re.match(r"loopPipe (\S+) sections (\d+) q((?: %s)+)"
                         r" p((?: %s)+)$" % (NUM, NUM), line)
            if m:
                vals = m.group(3).split()
                ps = m.group(4).split()
                q_p[m.group(1)] = ([float(v) for v in vals],
                                   [float(v) for v in ps])
        elif line.startswith("loopAlpha "):
            m = re.match(r"loopAlpha (\S+)((?: %s)+)$" % NUM, line)
            if m:
                al[m.group(1)] = [float(v) for v in m.group(2).split()]
    if cur_t is not None:
        frames.append((cur_t, q_p, al))
    return frames


def replay_case(case_file, secs, L, D, dp, alpha_in, pipe_alpha0, dt,
                end_time, report_every):
    """Independent closed-form replay of the whole march.

    Returns list of (t, q, [alpha_j]) at the frames the app prints (every
    report_every steps plus the final step, sample 0 = the initial state).
    """
    A = math.pi / 4.0 * D * D
    dx = L / secs
    V = A * dx
    n_steps = round(end_time / dt)
    q = 0.0  # initialFlow 0
    alpha = [pipe_alpha0] * secs
    frames = [(0.0, q, list(alpha))]
    for n in range(1, n_steps + 1):
        # hydraulics: frozen at the committed alpha (upwind-cell rule)
        Itot = 0.0
        Rtot = 0.0
        for k in range(secs + 1):
            l = 0.5 * dx if (k == 0 or k == secs) else dx
            a = alpha[0] if k == 0 else alpha[k - 1]
            Itot += rho_mix(a) * l / A
            Rtot += 32.0 * mu_mix(a) * l / (A * D * D)
        q = (Itot / dt * q + dp) / (Itot / dt + Rtot)
        # transport: implicit upwind shift at the uniform committed flow
        C = q * dt / V
        new_a = []
        for j in range(secs):
            up = alpha_in if j == 0 else new_a[j - 1]
            new_a.append((alpha[j] + C * up) / (1.0 + C))
        alpha = new_a
        if n % report_every == 0 or n == n_steps:
            frames.append((n * dt, q, list(alpha)))
    return frames


def battery(name, case_file, pipes, dp_by_pipe, alpha_in_by_pipe,
            alpha0_by_pipe, dt, end_time, report_every):
    out, rc = run(case_file)
    check(name + " exit 0", rc == 0, "rc=%d" % rc)
    if rc != 0:
        return
    frames = parse_frames(out)
    # the announcement line carries the declared mixture
    check(name + " twoFluid line",
          "loopDyn twoFluid: rhoL 1000 rhoG 20 muL 0.01" in out
          and "alpha0 0.9" in out)
    for pname, (secs, L, D) in pipes.items():
        want = replay_case(case_file, secs, L, D, dp_by_pipe[pname],
                           alpha_in_by_pipe[pname], alpha0_by_pipe[pname],
                           dt, end_time, report_every)
        got = [(t, qp, al) for (t, qp, al) in frames if pname in qp
               and pname in al]
        check(name + " " + pname + " frame count", len(got) == len(want),
              "%d vs %d" % (len(got), len(want)))
        n_cmp = min(len(got), len(want))
        q_bad = a_bad = None
        span_bad = None
        for k in range(n_cmp):
            t_w, q_w, aw = want[k]
            t_g, qps, als = got[k]
            qs, ps = qps[pname]
            ag = als[pname]
            if abs(t_w - t_g) > 1e-12:
                q_bad = "t %g vs %g @%d" % (t_w, t_g, k)
                break
            span = max(qs) - min(qs)
            if span > 1e-9 * max(1e-30, max(abs(v) for v in qs)):
                span_bad = "t %g span %.3g" % (t_g, span)
            if abs(qs[0] - q_w) > 1e-9 * max(1e-30, abs(q_w)):
                q_bad = "t %g q %.17g vs %.17g" % (t_g, qs[0], q_w)
                break
            for j in range(secs):
                if abs(ag[j] - aw[j]) > 1e-9:
                    a_bad = "t %g cell %d %.17g vs %.17g" % (
                        t_g, j, ag[j], aw[j])
                    break
            if q_bad or a_bad:
                break
        check(name + " " + pname + " q replay", q_bad is None, q_bad or "")
        check(name + " " + pname + " q span (storage pinned)",
              span_bad is None, span_bad or "")
        check(name + " " + pname + " alpha replay", a_bad is None,
              a_bad or "")


def refusal(name, case_file, needle):
    out, rc = run(case_file)
    check(name, rc != 0 and needle in out,
          "rc=%d needle=%r tail=%r" % (rc, needle, out[-200:]))


# ---- A: the single-pipe base case, every frame replayed --------------------
battery(
    "A base", "case.dict",
    {"MAIN": (8, 10.0, 0.05)},
    {"MAIN": 100010.0 - 100000.0},
    {"MAIN": 0.6},
    {"MAIN": 0.9},
    0.5, 1300.0, 50)

# ---- B: the two-pipe series case, each pipe replayed independently --------
battery(
    "B series", "caseTwo.dict",
    {"A": (6, 10.0, 0.05), "B": (6, 12.0, 0.05)},
    {"A": 100010.0 - 100005.0, "B": 100005.0 - 100000.0},
    {"A": 0.6, "B": 0.4},
    {"A": 0.9, "B": 0.5},
    0.5, 2200.0, 100)

# ---- C: determinism (three runs byte-identical) ----------------------------
runs = [run("case.dict")[0] for _ in range(3)]
check("C three runs byte-identical", runs[0] == runs[1] == runs[2])

# ---- D: the front really moves (the case is not a constant-alpha no-op) ----
frames = parse_frames(run("case.dict")[0])
first_a = frames[1][2]["MAIN"][0]
last_a = frames[-1][2]["MAIN"][-1]
check("D front enters (cell0 drops)", first_a < 0.899,
      "%.17g" % first_a)
check("D front reaches the far end", last_a < 0.65,
      "%.17g" % last_a)

# ---- E: refusals -----------------------------------------------------------
refusals = [
    ("E1 twoFluid missing rhoL", "rNoRhoL.dict",
     "twoFluid needs rhoL"),
    ("E2 twoFluid rhoL zero", "rZeroRhoL.dict",
     "rhoL/rhoG/muL/muG must"),
    ("E3 twoFluid alpha0 above 1", "rAlphaRange.dict",
     "alpha0 must be a holdup"),
    ("E4 twoFluid unknown key", "rBadKey.dict",
     "twoFluid declares unknown key 'rhoX'"),
    ("E5 node alpha without twoFluid", "rNodeAlphaNoTF.dict",
     "declares alpha without loopDyn{ twoFluid{} }"),
    ("E6 pipe alpha0 without twoFluid", "rPipeAlphaNoTF.dict",
     "declares alpha0 without loopDyn{ twoFluid{} }"),
    ("E7 pipe alpha0 without loopDyn", "rPipeAlphaNoLoopDyn.dict",
     "declares alpha0 without a top-level loopDyn"),
    ("E8 node alpha out of range", "rNodeAlphaRange.dict",
     "alpha must be a holdup in [0, 1]"),
]
for name, fn, needle in refusals:
    refusal(name, fn, needle)

print()
if FAILS:
    print("FAILED: %d" % len(FAILS))
    for f in FAILS:
        print("  " + f)
    sys.exit(1)
print("ALL PASS")
