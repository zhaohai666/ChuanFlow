#!/usr/bin/env python3
"""5.453 (J5): the flow-sign diagram on the partitioned 1D<->3D interface.

The partner law is a magnitude statement (lossAt(|q|) > 0), so an edge that
runs against its drawing used to be priced on the wrong side of it: the steady
interface compared a negative signed dpTotal against a positive dpBlock and
never closed, and the transient interface reported a zero-crossing level as a
step that barely moved. `couple{ flowSign true; }` (opt-in, byte-identical
undeclared) puts the q-dp statement on the side the flow actually runs.

Anchors:
  1. byte-identical twins: the steady forward deck with the diagram on equals
     the shipped coupled1d3d deck line for line once the " s 1" column is
     stripped; the transient crossing deck without the diagram equals the
     shipped transient deck's line shape, and its reported trajectory matches
     the flagged run's;
  2. mirror closes: the same steady network with the coupled edge DRAWN
     against its flow converges under the diagram (s -1 on every interface
     line) to the forward arm's q and dpBlock, arm by arm;
  3. mirror without the diagram fails: residual pinned near 2, NOT converged;
  4. the crossing: a transient series whose edge rate runs negative and turns
     positive latches the sign level by level (one flip), prices the crossing
     level's rate change as the full swing |q| + |qPrev|, and keeps the
     interface residual bounded;
  5. the thermal exchange on a mesh-fixed station grid refuses the combination
     loudly instead of reporting a one-sided upwind.
"""
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) not in (4, 5):
    raise SystemExit(__doc__)

STEADY, TRANSIENT, CASES = sys.argv[1], sys.argv[2], Path(sys.argv[3])
TMP = Path(sys.argv[4]) if len(sys.argv) == 5 else CASES / "_run"
ORIG = CASES.parent / "coupled1d3d" / "case.dict"

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    print("ok:  ", name) if cond else failures.append(name)
    if not cond:
        print("FAIL:", name, "|", detail)


def run(binary, deck):
    out = subprocess.run([binary, str(deck)], capture_output=True,
                         text=True, cwd=str(deck.parent))
    return out.returncode, out.stdout + out.stderr


def iface_lines(text, want_seed):
    return [l for l in text.splitlines()
            if l.startswith("[chflow] interface seed " + want_seed)]


def summary(text):
    """arm label -> (converged, q, dp, residual) from the `coupled seed` lines."""
    arms = {}
    for m in re.finditer(
            r"\[chflow\] coupled seed (\d+):.*q (\S+) dp (\S+) R \S+ "
            r"residual (\S+) \((converged|NOT converged)\)", text):
        arms[int(m.group(1))] = (m.group(5) == "converged", float(m.group(2)),
                                  float(m.group(3)), float(m.group(4)))
    return arms


def steps(text):
    """[(q, residual, s, dq)] per reported transient step, s/dq None without."""
    out = []
    for l in text.splitlines():
        m = re.match(r"\[chflow\] transient step \d+: t \S+ q (\S+)"
                     r".* residual (\S+) passes.*? M \S+"
                     r"(?: s (\S+) dq (\S+))?", l)
        if m:
            out.append((float(m.group(1)), float(m.group(2)),
                        None if m.group(3) is None else float(m.group(3)),
                        None if m.group(4) is None else float(m.group(4))))
    return out


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def main():
    tmp = TMP
    tmp.mkdir(parents=True, exist_ok=True)

    # ---- 1. the steady byte-identical twins ---------------------------------
    rc_o, out_o = run(STEADY, ORIG)
    ok("orig: shipped deck runs", rc_o == 0, out_o.splitlines()[-1])
    deck_fwd = tmp / "caseSteadyFwd.dict"
    deck_fwd.write_text((CASES / "caseSteadyFwd.dict").read_text())
    rc_f, out_f = run(STEADY, deck_fwd)
    ok("fwd: the flagged twin runs", rc_f == 0, out_f.splitlines()[-1])

    def steady_lines(text):
        return [l for l in text.splitlines()
                if " interface seed " in l or " coupled seed " in l]

    stripped = [re.sub(r" s 1$", "", l) for l in steady_lines(out_f)]
    ok("fwd: with the diagram on, the shipped lines are byte-identical",
       stripped == steady_lines(out_o),
       "lines moved")

    # ---- 2 + 3. the mirror arms ----------------------------------------------
    deck_m = tmp / "caseSteadyMirror.dict"
    deck_m.write_text((CASES / "caseSteadyMirror.dict").read_text())
    rc_m, out_m = run(STEADY, deck_m)
    ok("mirror: runs", rc_m == 0, out_m.splitlines()[-1])
    arms_m, arms_f = summary(out_m), summary(out_f)
    ok("mirror: all three seed arms converge",
       all(v[0] for v in arms_m.values()) and len(arms_m) == 3,
       str({k: v[0] for k, v in arms_m.items()}))
    iface_m = [l for l in out_m.splitlines() if " interface seed " in l]
    ok("mirror: every interface line names the reversed side (s -1)",
       iface_m and all(l.endswith(" s -1") for l in iface_m),
       next((l for l in iface_m if not l.endswith(" s -1")), "none"))
    worst = max(max(rel(arms_m[a][1], arms_f[a][1]),
                    rel(arms_m[a][2], arms_f[a][2])) for a in arms_m)
    ok("mirror: converges to the forward arm's q and dpBlock",
       worst <= 1e-9, f"worst rel {worst:.3e}")

    deck_n = tmp / "caseSteadyMirrorNoSign.dict"
    deck_n.write_text((CASES / "caseSteadyMirrorNoSign.dict").read_text())
    rc_n, out_n = run(STEADY, deck_n)
    # the app reports a NOT converged arm rather than refusing to finish:
    # the run is judged by its lines, not by the exit code
    ok("mirrorNoSign: runs to the end", "coupled solved" in out_n,
       out_n.splitlines()[-1] if "coupled solved" not in out_n else "")
    arms_n = summary(out_n)
    ok("mirrorNoSign: without the diagram every arm stays NOT converged",
       len(arms_n) == 3 and all(not v[0] for v in arms_n.values()),
       str({k: v[0] for k, v in arms_n.items()}))
    ok("mirrorNoSign: the residual is pinned near 2 (the wrong side)",
       all(v[3] > 1.5 for v in arms_n.values()),
       str([v[3] for v in arms_n.values()]))

    # ---- 4. the transient crossing --------------------------------------------
    deck_c = tmp / "caseCross.dict"
    deck_c.write_text((CASES / "caseCross.dict").read_text())
    rc_c, out_c = run(TRANSIENT, deck_c)
    ok("cross: the flagged reversal runs to the end", rc_c == 0,
       out_c.splitlines()[-1] if rc_c else "")
    st = steps(out_c)
    ok("cross: 60 reported steps", len(st) == 60, str(len(st)))
    sgn = [x[2] for x in st]
    flips = sum(1 for a, b in zip(sgn, sgn[1:]) if a != b)
    ok("cross: the sign latches +1 with the forward feed and -1 after the "
       "J2 reversal, exactly one flip",
       sgn[0] == 1 and sgn[-1] == -1 and flips == 1,
       f"first {sgn[0]} last {sgn[-1]} flips {flips}")
    worstDq = 0.0
    for k, (q, res, s, dq) in enumerate(st):
        qPrev = st[k - 1][0] if k > 0 else 0.0
        sPrev = sgn[k - 1] if k > 0 else 1.0
        want = q + qPrev if (s != sPrev and qPrev > 0) else q - qPrev
        worstDq = max(worstDq, rel(dq, want))
    ok("cross: dq is the two-sided swing on the crossing level, "
       "the plain difference elsewhere", worstDq <= 1e-9,
       f"worst rel {worstDq:.3e}")
    crossed = [k for k in range(1, len(st)) if sgn[k] != sgn[k - 1]][0]
    ok("cross: the crossing level reports the full swing",
       st[crossed][3] > st[crossed][0] and st[crossed][3] > st[crossed - 1][0],
       f"dq {st[crossed][3]} q {st[crossed][0]} qPrev {st[crossed-1][0]}")
    ok("cross: the interface residual stays bounded and closes at the end",
       all(x[1] < 0.5 for x in st) and st[-1][1] < 1e-3,
       f"max {max(x[1] for x in st):.3e} end {st[-1][1]:.3e}")

    # ---- 1b/5. the unflagged twin and the thermal refusal --------------------
    deck_cn = tmp / "caseCrossNoSign.dict"
    deck_cn.write_text((CASES / "caseCrossNoSign.dict").read_text())
    rc_cn, out_cn = run(TRANSIENT, deck_cn)
    ok("crossNoSign: the undeclared twin runs to the end", rc_cn == 0,
       out_cn.splitlines()[-1] if rc_cn else "")
    stn = steps(out_cn)
    ok("crossNoSign: the shipped line shape carries no diagram columns",
       stn and all(x[2] is None and x[3] is None for x in stn),
       "columns leaked")

    def step_lines(text):
        return [l for l in text.splitlines()
                if l.startswith("[chflow] transient step ")]

    stripped_c = [re.sub(r" s \S+ dq \S+", "", l) for l in step_lines(out_c)]
    ok("crossNoSign: the trajectory is byte-identical to the flagged run "
       "(the diagram columns are passive)",
       stripped_c == step_lines(out_cn), "lines moved")

    deck_th = tmp / "caseCrossThermal.dict"
    deck_th.write_text((CASES / "caseCrossThermal.dict").read_text())
    rc_th, out_th = run(TRANSIENT, deck_th)
    ok("thermal: flowSign with a thermal block exchange is refused loudly",
       rc_th != 0 and "flowSign with a thermal" in out_th,
       out_th.splitlines()[-1] if rc_th else "it ran")

    print(f"checks: {checks - len(failures)}/{checks}")
    if failures:
        print("failed:", ", ".join(failures))
        sys.exit(1)


main()
