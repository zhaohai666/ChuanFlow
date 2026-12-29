#!/usr/bin/env python3
"""5.680 (K7): 3D discrete-adjoint parameter sensitivity and minimal UQ
on chflow-scalar-transport.

usage: check_scalar_adjoint_uq.py <scalar-transport> <case.dict>

Checks:
  A  opt-in zero footprint: output without objective/adjoint/uq blocks is
     byte-identical to the same deck with those blocks stripped;
  B  objective and adjoint: A^{T} lambda = e_objective solves (reported
     lambdaResidual < 1e-9), rows/nnz match the assembled 100-cell system,
     and dJ/dD agrees with central finite differences of objective under a
     diffusivity perturbation to < 1e-4 relative;
  C  minimal UQ: 64 samples are reproducible across runs, each sample's
     diffusivity equals D (1 + relativeStddev z), four replayed samples
     match independent solver runs at that diffusivity, and the reported
     mean/stddev/min/p05/p50/p95/max equal the statistics recomputed in
     Python from the printed samples (type-7 percentiles, n-1 stddev);
  D  loud refusals: adjoint without objective, bad/duplicate objective
     cells, both/neither uq spread keys, non-positive spread, unknown keys,
     non-steady ddt, limited deferred div scheme.
"""
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = str(Path(sys.argv[1]).resolve())
CASE = Path(sys.argv[2])
TMP = Path(tempfile.mkdtemp(prefix="chflow-adjuq-"))

checks = 0
fails = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        fails.append(name)
        print("FAIL:", name, "|", detail)


def run_text(text, tag):
    p = TMP / (tag + ".dict")
    p.write_text(text)
    r = subprocess.run([EXE, str(p)], capture_output=True, text=True, cwd=str(TMP))
    return r.returncode, r.stdout + r.stderr


def parse(out):
    d = {"samples": []}
    for line in out.splitlines():
        m = re.search(r"objective: cells (\d+) value (\S+)", line)
        if m:
            d["objCells"] = int(m.group(1))
            d["obj"] = float(m.group(2))
        m = re.search(r"adjoint: rows (\d+) nnz (\d+) converged (\d+) "
                      r"lambdaResidual (\S+) lambdaMax (\S+) dJdD (\S+)", line)
        if m:
            d["rows"] = int(m.group(1))
            d["nnz"] = int(m.group(2))
            d["conv"] = int(m.group(3))
            d["lres"] = float(m.group(4))
            d["lmax"] = float(m.group(5))
            d["dJdD"] = float(m.group(6))
        m = re.search(r"uq: samples (\d+) mean (\S+) stddev (\S+) min (\S+) "
                      r"p05 (\S+) p50 (\S+) p95 (\S+) max (\S+) "
                      r"parameter diffusivity meanD (\S+) stddevD (\S+)", line)
        if m:
            for k, idx in (("samples", 1), ("mean", 2), ("stddev", 3),
                           ("min", 4), ("p05", 5), ("p50", 6), ("p95", 7),
                           ("max", 8), ("meanD", 9), ("stddevD", 10)):
                d["uq_" + k] = float(m.group(idx)) if idx > 1 else int(m.group(1))
        m = re.search(r"uq sample (\d+) z (\S+) d (\S+) objective (\S+)", line)
        if m:
            d["samples"].append((int(m.group(1)), float(m.group(2)),
                                 float(m.group(3)), float(m.group(4))))
    return d


def percentile(sorted_vals, p):
    n = len(sorted_vals)
    if n == 1:
        return sorted_vals[0]
    pos = p * (n - 1)
    lo = max(0, min(n - 1, int(pos)))
    hi = max(0, min(n - 1, lo + 1))
    w = pos - lo
    return sorted_vals[lo] * (1 - w) + sorted_vals[hi] * w


def main():
    base_all = CASE.read_text()
    lines = []
    for l in base_all.splitlines():
        if re.match(r"\s*(objective|adjoint|uq)\b", l):
            continue
        lines.append(l)
    base = "\n".join(lines) + "\n"
    # strip comments-only tail handled by keyword stripping above

    rc, out = run_text(base_all, "full")
    ok("A: full adjoint+UQ deck runs", rc == 0, out[-400:])
    p = parse(out)
    ok("A: objective reports 3 cells", p.get("objCells") == 3)
    ok("A: adjoint reports 100 rows and converged=1",
       p.get("rows") == 100 and p.get("conv") == 1, str(p)[:200])
    ok("A: lambda residual < 1e-9 (%.3e)" % p.get("lres", 1.0),
       p.get("lres", 1.0) < 1e-9)
    ok("B: matrix nnz is 298 (100-cell 1D convection-diffusion)",
       p.get("nnz") == 298, "nnz=%s" % p.get("nnz"))

    # A. zero footprint when the opt-in blocks are removed
    rc0, out0 = run_text(base, "base")
    strip = ("\n".join(l for l in out.splitlines()
                        if not re.search(r"objective|adjoint|uq", l)) + "\n")
    ok("A: opt-in blocks leave no output when stripped", rc0 == 0 and strip == out0,
       "rc0=%d" % rc0)

    # B. adjoint vs central finite difference
    D0 = 0.01
    eps = 1e-5
    ok("A: base runs", rc0 == 0)
    def run_D(D):
        txt = base_all.replace("diffusivity 0.01;", "diffusivity %.17g;" % D)
        # only objective+adjoint -> remove uq block to keep fast
        txt = re.sub(r"\nuq\s*\{[^}]*\}\n", "\n", txt)
        rc_, out_ = run_text(txt, "fd_%.17g" % D)
        return parse(out_)["obj"], parse(out_)["dJdD"], rc_
    Jp, sp, rcp = run_D(D0 + eps)
    Jm, sm, rcm = run_D(D0 - eps)
    fd = (Jp - Jm) / (2 * eps)
    rel = abs(p["dJdD"] - fd) / abs(fd)
    ok("B: adjoint dJ/dD %.10g matches central FD %.10g (rel %.3e)"
       % (p["dJdD"], fd, rel), rcp == 0 and rcm == 0 and rel < 1e-4,
       "adj=%.10g fd=%.10g rel=%.3e" % (p["dJdD"], fd, rel))
    ok("B: adjoint and FD both negative (diffusivity reduces mid-duct T)",
       p["dJdD"] < 0 and fd < 0)

    # C. UQ sample replay and statistics
    ss = p["samples"]
    ok("C: 64 sample lines printed", len(ss) == 64, "n=%d" % len(ss))
    ok("C: sample indices are 0..63 in order",
       [s[0] for s in ss] == list(range(64)))
    zrel = max(abs(d - D0 * (1.0 + 0.1 * z)) / d for _, z, d, _ in ss)
    ok("C: every sample d = D (1 + 0.1 z) (max rel %.3e)" % zrel, zrel < 1e-13)
    ok("C: reported meanD/stddevD", p.get("uq_meanD") == 0.01
       and abs(p.get("uq_stddevD", 0) - 0.001) < 1e-15,
       "%s %s" % (p.get("uq_meanD"), p.get("uq_stddevD")))

    vals = [s[3] for s in ss]
    import statistics
    mean = sum(vals) / len(vals)
    std = math.sqrt(sum((v - mean) ** 2 for v in vals) / (len(vals) - 1))
    sv = sorted(vals)
    exp = {"mean": mean, "stddev": std, "min": sv[0], "max": sv[-1],
           "p05": percentile(sv, 0.05), "p50": percentile(sv, 0.50),
           "p95": percentile(sv, 0.95)}
    worst = max(abs(p["uq_" + k] - v) / max(1.0, abs(v)) for k, v in exp.items())
    ok("C: reported UQ stats match recomputed sample stats (max rel %.3e)" % worst,
       worst < 1e-12, "worst=%.3e" % worst)

    # independent replay of 4 samples at their printed diffusivity
    replay_ok = True
    replay_worst = 0.0
    for idx in (0, 7, 31, 63):
        s = ss[idx]
        txt = base_all.replace("diffusivity 0.01;",
                               "diffusivity %.17g;" % s[2])
        txt = re.sub(r"\nuq\s*\{[^}]*\}\n", "\n", txt)
        rc_, out_ = run_text(txt, "replay_%d" % idx)
        pp = parse(out_)
        if rc_ != 0 or "obj" not in pp:
            replay_ok = False
            break
        replay_worst = max(replay_worst, abs(pp["obj"] - s[3]))
    ok("C: four UQ sample objectives replay at printed d (max |dJ| %.3e)"
       % replay_worst, replay_ok and replay_worst < 1e-9,
       "ok=%s worst=%.3e" % (replay_ok, replay_worst))

    # determinism across repeat runs
    rc2, out2 = run_text(base_all, "full2")
    ok("C: UQ samples deterministic across repeat runs",
       rc2 == 0 and parse(out2)["samples"] == ss)

    # D. loud refusals
    def expect_fatal(tag, txt, needle):
        rc_, out_ = run_text(txt, "rej_" + tag)
        ok("D: %s refused (%r)" % (tag, needle),
           rc_ != 0 and needle in out_, out_[-200:])

    nobj = re.sub(r"\nobjective\s*\{[^}]*\}\n", "\n", base_all)
    expect_fatal("adjoint without objective", nobj,
                 "adjoint/uq needs objective")
    expect_fatal("objective duplicate cell",
                 base_all.replace("cells (49 50 51);", "cells (49 49);"),
                 "duplicate objective cell")
    expect_fatal("objective out of range",
                 base_all.replace("cells (49 50 51);", "cells (49 100);"),
                 "objective cell out of range")
    expect_fatal("uq both spread keys",
                 base_all.replace("relativeStddev 0.1;",
                                  "relativeStddev 0.1; stddev 0.001;"),
                 "exactly one of relativeStddev")
    expect_fatal("uq neither spread key",
                 base_all.replace("relativeStddev 0.1;", ""),
                 "exactly one of relativeStddev")
    expect_fatal("uq zero spread",
                 base_all.replace("relativeStddev 0.1;", "relativeStddev 0;"),
                 "uq spread must be positive")
    expect_fatal("uq unknown key",
                 base_all.replace("samples 64;", "samples 64; bogus 1;"),
                 "unknown uq key 'bogus'")
    expect_fatal("adjoint unknown key",
                 base_all.replace("adjoint { }", "adjoint { bogus 1; }"),
                 "unknown adjoint key 'bogus'")
    euler = base_all.replace("ddt       steady;", "ddt       Euler;")
    expect_fatal("adjoint with ddt Euler", euler,
                 "adjoint/uq needs schemes ddt steady")
    lim = base_all.replace("div       upwind;", "div       QUICK;")
    expect_fatal("adjoint with limited div", lim,
                 "limited deferred")

    print("")
    print("checks: %d, failures: %d" % (checks, len(fails)))
    if fails:
        raise SystemExit(1)
    print("ALL GREEN")


if __name__ == "__main__":
    main()
