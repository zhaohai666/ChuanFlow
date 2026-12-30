#!/usr/bin/env python3
"""5.720 (K7-2): frozen-flow adjoint and Monte Carlo UQ on chflow-simple-foam.

usage: check_simple_adjoint_uq.py <simple-foam> <case.dict>

Checks:
  A  opt-in zero footprint: output without objective/adjoint/uq blocks is
     byte-identical to the same deck with those blocks (and every line they
     make the app print) stripped;
  B  anchors: the objective reports 4 cells over a 1200-row frozen system,
     the frozen re-solve reproduces the converged U (solveUError < 1e-3),
     the transpose solve converges (lambdaResidual < 1e-9), and dJ/dnu
     matches the app's own central difference of the frozen system
     (printed frozenFd) to < 1e-5 relative. The full-SIMPLE central
     difference is an order-of-magnitude-honesty check, not an anchor:
     re-converging the flow keeps the channel profile almost
     viscosity-independent (fixed inlet flux), so |dJ/dnu| collapses there
     -- recorded and banded, not matched;
  C  UQ: 64 samples are reproducible across runs, each sample's viscosity
     equals nu (1 + 0.05 z), the reported mean/stddev/min/p05/p50/p95/max
     equal the statistics recomputed in Python from the printed samples
     (type-7 percentiles, n-1 stddev), the mean sits within 3 standard
     errors of the unperturbed objective, the stddev matches the adjoint's
     |dJ/dnu| * sigma_nu within the 25% MC-noise band, and a 10%-spread run
     doubles the stddev (ratio within [1.5, 2.5]);
  D  loud refusals: turbulence, energy, properties instead of scalar nu,
     porous, rotatingFrame, body force, transient dt, pbm, adjoint without
     objective, empty/duplicate/out-of-range/unknown objective keys, bad
     component, adjoint/uq unknown keys, both/neither uq spread keys, zero
     spread, zero samples, bad seed, bad reportSamples, and a post-solve
     refusal when an absolute spread drives a sample viscosity negative.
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
TMP = Path(tempfile.mkdtemp(prefix="chflow-simple-adjuq-"))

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
        m = re.search(r"frozen: rows (\d+) nnz (\d+) solveUError (\S+)", line)
        if m:
            d["rows"] = int(m.group(1))
            d["nnz"] = int(m.group(2))
            d["uErr"] = float(m.group(3))
        m = re.search(r"adjoint: rows (\d+) nnz (\d+) converged (\d+) "
                      r"lambdaResidual (\S+) lambdaMax (\S+) dJdNu (\S+) "
                      r"frozenFd (\S+)", line)
        if m:
            d["arows"] = int(m.group(1))
            d["annz"] = int(m.group(2))
            d["conv"] = int(m.group(3))
            d["lres"] = float(m.group(4))
            d["lmax"] = float(m.group(5))
            d["dJdNu"] = float(m.group(6))
            d["frozenFd"] = float(m.group(7))
        m = re.search(r"uq: samples (\d+) mean (\S+) stddev (\S+) min (\S+) "
                      r"p05 (\S+) p50 (\S+) p95 (\S+) max (\S+) "
                      r"parameter viscosity meanNu (\S+) stddevNu (\S+)", line)
        if m:
            for k, idx in (("samples", 1), ("mean", 2), ("stddev", 3),
                           ("min", 4), ("p05", 5), ("p50", 6), ("p95", 7),
                           ("max", 8), ("meanNu", 9), ("stddevNu", 10)):
                d["uq_" + k] = float(m.group(idx)) if idx > 1 else int(m.group(1))
        m = re.search(r"uq sample (\d+) z (\S+) nu (\S+) objective (\S+)", line)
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


NU = 0.01


def set_nu(text, value):
    return re.sub(r"(?m)^nu\s+[-+0-9.eE]+\s*;", "nu %.17g;" % value, text)


def main():
    base_all = CASE.read_text()

    rc, out = run_text(base_all, "full")
    ok("A: full adjoint+UQ deck runs", rc == 0, out[-400:])
    p = parse(out)

    # ---- A. zero footprint when the opt-in blocks are removed ----------
    lines = []
    for l in base_all.splitlines():
        if re.match(r"\s*(objective|adjoint|uq)\b", l):
            continue
        lines.append(l)
    base = "\n".join(lines) + "\n"
    rc0, out0 = run_text(base, "base")
    strip = ("\n".join(l for l in out.splitlines()
                       if not re.search(r"objective|adjoint|uq|frozen", l)) + "\n")
    ok("A: opt-in blocks leave no output when stripped", rc0 == 0 and strip == out0,
       "rc0=%d" % rc0)
    ok("A: base run prints no objective line",
       rc0 == 0 and "objective:" not in out0)

    # ---- B. anchors ----------------------------------------------------
    ok("A: objective reports 4 cells", p.get("objCells") == 4,
       str(p.get("objCells")))
    ok("B: frozen system is 1200 rows / 5840 nnz",
       p.get("rows") == 1200 and p.get("nnz") == 5840,
       "rows=%s nnz=%s" % (p.get("rows"), p.get("nnz")))
    ok("B: frozen re-solve reproduces converged U (solveUError %.3e < 1e-3)"
       % p.get("uErr", 1.0), p.get("uErr", 1.0) < 1e-3)
    ok("B: adjoint reports 1200 rows and converged=1",
       p.get("arows") == 1200 and p.get("conv") == 1, str(p)[:200])
    ok("B: lambda residual < 1e-9 (%.3e)" % p.get("lres", 1.0),
       p.get("lres", 1.0) < 1e-9)
    rel = abs(p["dJdNu"] - p["frozenFd"]) / abs(p["frozenFd"])
    ok("B: adjoint dJ/dnu %.10g matches frozen central FD %.10g (rel %.3e)"
       % (p["dJdNu"], p["frozenFd"], rel), rel < 1e-5,
       "adj=%.10g fd=%.10g rel=%.3e" % (p["dJdNu"], p["frozenFd"], rel))
    ok("B: dJ/dnu is negative (viscosity throttles the channel)",
       p["dJdNu"] < 0 and p["frozenFd"] < 0)

    # full-SIMPLE honesty check: re-converging the flow holds the channel
    # profile nearly fixed, so the re-solved derivative is orders smaller
    # than the frozen one. Recorded, banded, never treated as an anchor.
    eps = NU * 1e-3
    fd_full_ok = True
    Js = {}
    for tag, v in (("m", NU - eps), ("p", NU + eps)):
        rc_, out_ = run_text(set_nu(re.sub(r"\nuq\s*\{[^}]*\}\n", "\n", base_all),
                                    v), "fullsim_" + tag)
        pp = parse(out_)
        if rc_ != 0 or "obj" not in pp:
            fd_full_ok = False
            break
        Js[tag] = pp["obj"]
    if fd_full_ok:
        fd_full = (Js["p"] - Js["m"]) / (2 * eps)
        collapse = abs(fd_full) / abs(p["dJdNu"])
        ok("B: full-SIMPLE central FD %.6g collapses vs frozen %.6g "
           "(ratio %.3e < 0.02)" % (fd_full, p["dJdNu"], collapse),
           collapse < 0.02, "fdFull=%.6g ratio=%.3e" % (fd_full, collapse))
    else:
        ok("B: full-SIMPLE central FD runs", False, "an FD arm failed")

    # ---- C. UQ ---------------------------------------------------------
    ss = p["samples"]
    ok("C: 64 sample lines printed", len(ss) == 64, "n=%d" % len(ss))
    ok("C: sample indices are 0..63 in order",
       [s[0] for s in ss] == list(range(64)))
    zrel = max(abs(v - NU * (1.0 + 0.05 * z)) / v for _, z, v, _ in ss)
    ok("C: every sample nu = 0.01 (1 + 0.05 z) (max rel %.3e)" % zrel,
       zrel < 1e-13)
    ok("C: reported meanNu/stddevNu", p.get("uq_meanNu") == NU
       and abs(p.get("uq_stddevNu", 0) - NU * 0.05) < 1e-15,
       "%s %s" % (p.get("uq_meanNu"), p.get("uq_stddevNu")))

    vals = [s[3] for s in ss]
    mean = sum(vals) / len(vals)
    std = math.sqrt(sum((v - mean) ** 2 for v in vals) / (len(vals) - 1))
    sv = sorted(vals)
    exp = {"mean": mean, "stddev": std, "min": sv[0], "max": sv[-1],
           "p05": percentile(sv, 0.05), "p50": percentile(sv, 0.50),
           "p95": percentile(sv, 0.95)}
    worst = max(abs(p["uq_" + k] - v) / max(1.0, abs(v)) for k, v in exp.items())
    ok("C: reported UQ stats match recomputed sample stats (max rel %.3e)" % worst,
       worst < 1e-12, "worst=%.3e" % worst)

    sem = p["uq_stddev"] / math.sqrt(p["uq_samples"])
    ok("C: mean %.6f within 3 standard errors of J %.6f (|d| %.4f < %.4f)"
       % (p["uq_mean"], p["obj"], abs(p["uq_mean"] - p["obj"]), 3 * sem),
       abs(p["uq_mean"] - p["obj"]) < 3 * sem)

    analytic = abs(p["dJdNu"]) * p["uq_stddevNu"]
    ratio = p["uq_stddev"] / analytic
    ok("C: stddev %.4f matches |dJ/dnu|*sigma_nu %.4f (ratio %.3f in [0.75, 1.25])"
       % (p["uq_stddev"], analytic, ratio), 0.75 < ratio < 1.25,
       "ratio=%.3f" % ratio)

    rc2, out2 = run_text(base_all, "full2")
    ok("C: UQ samples deterministic across repeat runs",
       rc2 == 0 and parse(out2)["samples"] == ss)

    spread2 = re.sub(r"relativeStddev 0\.05;", "relativeStddev 0.1;", base_all)
    rc3, out3 = run_text(spread2, "spread10")
    q = parse(out3)
    sratio = q.get("uq_stddev", 0) / p["uq_stddev"]
    ok("C: 10%%-spread run doubles stddev (ratio %.3f in [1.5, 2.5])" % sratio,
       rc3 == 0 and 1.5 < sratio < 2.5, "rc=%d ratio=%.3f" % (rc3, sratio))

    # ---- D. loud refusals ----------------------------------------------
    def expect_fatal(tag, txt, needle):
        rc_, out_ = run_text(txt, "rej_" + tag)
        ok("D: %s refused (%r)" % (tag, needle),
           rc_ != 0 and needle in out_, out_[-200:])

    expect_fatal("turbulence",
                 base_all.replace("nu 0.01;", "nu 0.01;\nturbulence "
                                  "{ model kEpsilon; }"),
                 "turbulence model")
    expect_fatal("energy",
                 base_all.replace("schemes\n{", "energy\n{\n    rho 1; cp 1;"
                                  " kappa 0.5; relaxation 1; initialT 200;\n}\n"
                                  "schemes\n{"),
                 "energy equation")
    nuprop = base_all.replace("nu 0.01;\n", "")
    expect_fatal("properties instead of nu",
                 nuprop.replace("patches\n{", "properties\n{\n    model"
                                " constant; nu 0.01; rho 1000;\n}\npatches\n{"),
                 "properties provider IS the viscosity")
    expect_fatal("porous",
                 base_all.replace("schemes\n{", "porous\n{\n    bed\n    {\n"
                                  "        box (0.4 0 0  0.6 0.1 0.1);\n"
                                  "        permeability 5e-7;\n    }\n}\n"
                                  "schemes\n{"),
                 "porous sink")
    expect_fatal("rotatingFrame",
                 base_all.replace("schemes\n{", "rotatingFrame\n{\n    rotor\n"
                                  "    {\n        box (0.4 0 0  0.6 0.1 0.1);\n"
                                  "        origin (0 0 0);\n        axis (0 0 1);\n"
                                  "        omega 1;\n    }\n}\nschemes\n{"),
                 "rotating-frame")
    expect_fatal("body force",
                 base_all.replace("maxIterations 300;",
                                  "maxIterations 300; force (0 -9.81 0);"),
                 "body force")
    # with ddt steady the transient arm is refused before the adjoint check
    # fires, so this arm flips ddt too; the app still names the transient arm
    expect_fatal("transient dt",
                 base_all.replace("maxIterations 300;", "maxIterations 300;"
                                  " dt 0.01;").replace("ddt       steady;",
                                                       "ddt       Euler;"),
                 "one-step transient arm")
    expect_fatal("pbm",
                 base_all.replace("schemes\n{", "pbmTransport\n{\n    d0 0.002;\n"
                                  "    alpha0 0.1; J 1; diffusivity 1e-5;\n"
                                  "    dt 0.01; steps 2;\n}\nschemes\n{"),
                 "population-balance")

    nobj = re.sub(r"\nobjective\s*\{[^}]*\}\n", "\n", base_all)
    expect_fatal("adjoint without objective", nobj,
                 "adjoint/uq needs objective")
    # `cells ();` is refused at the dictionary layer before the app's own
    # empty-list guard can run -- still a loud refusal of the same input
    expect_fatal("objective empty cells",
                 base_all.replace("cells ( 630 631 632 633 );", "cells ( );"),
                 "is not a numeric list")
    expect_fatal("objective duplicate cell",
                 base_all.replace("cells ( 630 631 632 633 );",
                                  "cells ( 630 630 632 633 );"),
                 "duplicate objective cell")
    expect_fatal("objective out of range",
                 base_all.replace("cells ( 630 631 632 633 );",
                                  "cells ( 630 1200 632 633 );"),
                 "objective cell out of range")
    expect_fatal("objective bad component",
                 base_all.replace("component x;", "component q;"),
                 "component must be x, y or z")
    expect_fatal("objective unknown key",
                 base_all.replace("objective { cells ( 630 631 632 633 );"
                                  " component x; }",
                                  "objective { cells ( 630 631 632 633 );"
                                  " component x; bogus 1; }"),
                 "unknown objective key 'bogus'")
    expect_fatal("adjoint unknown key",
                 base_all.replace("adjoint { }", "adjoint { bogus 1; }"),
                 "unknown adjoint key 'bogus'")
    expect_fatal("uq both spread keys",
                 base_all.replace("relativeStddev 0.05;",
                                  "relativeStddev 0.05; stddev 0.001;"),
                 "exactly one of relativeStddev")
    expect_fatal("uq neither spread key",
                 base_all.replace("relativeStddev 0.05;", ""),
                 "exactly one of relativeStddev")
    expect_fatal("uq zero spread",
                 base_all.replace("relativeStddev 0.05;", "relativeStddev 0;"),
                 "spread must be positive")
    expect_fatal("uq zero samples",
                 base_all.replace("samples 64;", "samples 0;"),
                 "samples must be a positive integer")
    expect_fatal("uq bad seed",
                 base_all.replace("seed 7;", "seed -1;"),
                 "seed must be a non-negative integer")
    expect_fatal("uq bad reportSamples",
                 base_all.replace("reportSamples true;", "reportSamples yes;"),
                 "reportSamples must be true or false")
    expect_fatal("uq unknown key",
                 base_all.replace("samples 64;", "samples 64; bogus 1;"),
                 "unknown uq key 'bogus'")

    # post-solve refusal: an absolute spread wider than nu drives samples
    # negative; deterministic because the seed is fixed
    neg = re.sub(r"\nuq\s*\{[^}]*\}\n",
                 "\nuq { samples 8; stddev 0.5; seed 1; }\n", base_all)
    expect_fatal("negative sample viscosity", neg,
                 "sample viscosity is non-positive")

    print("")
    print("checks: %d, failures: %d" % (checks, len(fails)))
    if fails:
        raise SystemExit(1)
    print("ALL GREEN")


if __name__ == "__main__":
    main()
