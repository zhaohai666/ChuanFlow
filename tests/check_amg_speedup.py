#!/usr/bin/env python3
"""5.670 (P2-AMG): wall-clock speed-up ledger for the aggregation AMG.

The ledger `tests/data/amg_speedup_ledger.tsv` is written by
run_amg_speedup_ledger.py: the same entry-channel PISO case run in two arms
that differ only in `piso{ linearSolver amg|diagonal; }`, same machine, one
process at a time. This checker does two independent things:

  1. grades the ledger: schema, complete groups (both arms, matching sizes),
     deterministic iteration counts across repetitions, the AMG iteration
     ratio per group (<= 0.25), and the measured wall-clock speed-up per group
     (>= 1.0; >= 1.1 on the 5-step 128000-cell run where the fixed per-run
     overhead is amortised). Setup/reuse counters are checked for honesty:
     the diagonal arm reports none, the AMG arm builds one hierarchy per step
     (`setups == steps`, `reuses == 0` across steps -- the hierarchy is shared
     by the 3 non-orthogonal passes within a step, not across steps).

  2. re-runs the 15360-cell 1-step case live in both arms (not taken from the
     ledger) and asserts: AMG linear iterations <= 0.25 x diagonal; both arms
     converge the projection to the same continuity floor (<= 1e-10); the two
     solutions agree -- max |p_amg - p_diag| / max|p| <= 1e-6 and the same for
     every velocity component -- and prints the live wall clock of both arms
     (recorded, not asserted: single-run wall clock is noisy).

usage: check_amg_speedup.py <chflow-piso-foam> <amg_speedup_ledger.tsv>
"""
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

CASE = """block
{{
    min   (0 0 0);
    max   (4 0.8 0.8);
    cells ({nx} {ny} {nz});
    xmin  {{ name inlet;   type inlet;    }}
    xmax  {{ name outlet;  type outlet;   }}
    ymin  {{ name bottom;  type wall;     }}
    ymax  {{ name top;     type wall;     }}
    zmin  {{ name front;  type symmetry; }}
    zmax  {{ name back;   type symmetry; }}
}}
nu 0.01;
patches
{{
    inlet  {{ U (0.1 0 0); UType fixedValue;  pType zeroGradient; }}
    outlet {{ UType zeroGradient; p 0;        pType fixedValue;   }}
    bottom {{ U (0 0 0);   UType fixedValue;  pType zeroGradient; }}
    top    {{ U (0 0 0);   UType fixedValue;  pType zeroGradient; }}
}}
schemes {{ ddt Euler; div upwind; laplacian corrected; grad corrected; }}
piso
{{
    dt 0.01;
    endTime {endTime};
    correctors 2;
    continuityTol 1e-10;
    linearTol 1e-10;
    linearMaxIter 8000;
    nonOrthCorrectors 2;
    linearSolver {solver};
    reportEvery {steps};
}}
output {{ vtk out_piso.vtu; }}
"""

HEADER = ["cells", "steps", "correctors", "arm", "rep", "wall_s",
          "linear_iterations", "setups", "reuses", "continuity"]


def read_vtu_fields(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r'Name="([A-Za-z_0-9]+)"([^>]*)>(.*?)</DataArray>', txt,
                         re.S):
        name, attrs, body = m.group(1), m.group(2), m.group(3)
        vals = [float(x) for x in body.split()]
        comps = re.search(r'NumberOfComponents="(\d+)"', attrs)
        nc = int(comps.group(1)) if comps else 1
        out[name] = vals if nc == 1 else [vals[i:i + nc] for i in range(0, len(vals), nc)]
    return out


def parse_log(out):
    iters = [int(m) for m in re.findall(
        r"^\[chflow\] (?:amg|diagonal): pass \d+/\d+ comp 0 iterations (\d+)",
        out, re.M)]
    cont = re.search(r"worstContinuity (\S+)", out)
    return (sum(iters), float(cont.group(1)) if cont else float("nan"))


def main():
    exe = os.path.abspath(sys.argv[1])
    ledger = sys.argv[2]
    fails = []

    def check(name, cond, detail=""):
        print("%s %s %s" % ("ok:  " if cond else "FAIL:", name, detail))
        if not cond:
            fails.append(name)

    # ---------------------------------------------------------- 1. the ledger
    lines = [l for l in open(ledger).read().splitlines() if l.strip()]
    check("ledger header", lines[0].split("\t") == HEADER)
    rows = []
    for l in lines[1:]:
        f = l.split("\t")
        if len(f) != len(HEADER):
            raise SystemExit("malformed ledger row: " + l)
        rows.append({
            "cells": int(f[0]), "steps": int(f[1]), "correctors": int(f[2]),
            "arm": f[3], "rep": int(f[4]), "wall": float(f[5]),
            "iters": int(f[6]), "setups": int(f[7]), "reuses": int(f[8]),
            "cont": float(f[9]),
        })
    groups = {}
    for r in rows:
        groups.setdefault((r["cells"], r["steps"]), {}).setdefault(r["arm"], []).append(r)
    check("ledger holds >= 4 groups and >= 3 sizes",
          len(groups) >= 4 and len({k[0] for k in groups}) >= 3,
          str(sorted(groups)))
    ratios = {}
    speedups = {}
    for key in sorted(groups):
        cells, steps = key
        g = groups[key]
        if set(g) != {"amg", "diagonal"}:
            check("group %s has both arms" % (key,), False, str(list(g)))
            continue
        check("group %s: both arms have %d reps" % (key, len(g["amg"])),
              len(g["amg"]) == len(g["diagonal"]) >= 2)
        a_it = {r["iters"] for r in g["amg"]}
        d_it = {r["iters"] for r in g["diagonal"]}
        check("group %s: iteration counts deterministic across reps" % (key,),
              len(a_it) == 1 and len(d_it) == 1, str((a_it, d_it)))
        ai, di = g["amg"][0]["iters"], g["diagonal"][0]["iters"]
        ir = ai / di
        ratios[key] = ir
        check("group %s: AMG iterations <= 0.25 x diagonal" % (key,),
              ir <= 0.25, "%d vs %d (ratio %.3f)" % (ai, di, ir))
        wa = statistics.median(r["wall"] for r in g["amg"])
        wd = statistics.median(r["wall"] for r in g["diagonal"])
        sp = wd / wa
        speedups[key] = sp
        need = 1.1 if steps >= 3 else 1.0
        check("group %s: recorded wall speed-up >= %.2f" % (key, need),
              sp >= need, "amg %.2fs vs diag %.2fs (%.3fx)" % (wa, wd, sp))
        for r in g["diagonal"]:
            check("group %s: diagonal arm reports no AMG counters" % (key,),
                  r["setups"] == 0 and r["reuses"] == 0)
        for r in g["amg"]:
            check("group %s: AMG builds exactly one hierarchy per step" % (key,),
                  r["setups"] == steps and r["reuses"] == 0,
                  "setups %d reuses %d steps %d" % (r["setups"], r["reuses"], steps))
        for r in g["amg"] + g["diagonal"]:
            check("group %s: continuity at the floor" % (key,), r["cont"] <= 1e-10,
                  "%.3g" % r["cont"])

    # ---------------------------------------------------------- 2. live rerun
    work = tempfile.mkdtemp(prefix="chflow_amg_speedup_")
    live = {}
    for arm in ("amg", "diagonal"):
        d = os.path.join(work, arm)
        os.makedirs(d)
        with open(os.path.join(d, "case.dict"), "w") as f:
            f.write(CASE.format(nx=60, ny=16, nz=16, solver=arm, steps=1,
                                endTime=0.01))
        t0 = time.perf_counter()
        r = subprocess.run([exe, "case.dict"], cwd=d, capture_output=True,
                           text=True)
        wall = time.perf_counter() - t0
        if r.returncode != 0:
            print(r.stdout[-1500:], r.stderr)
            raise SystemExit("live run failed: " + arm)
        it, cont = parse_log(r.stdout)
        live[arm] = {"wall": wall, "iters": it, "cont": cont,
                     "vtu": read_vtu_fields(os.path.join(d, "out_piso.vtu"))}
    a, dg = live["amg"], live["diagonal"]
    check("live: AMG iterations <= 0.25 x diagonal",
          a["iters"] <= 0.25 * dg["iters"],
          "%d vs %d" % (a["iters"], dg["iters"]))
    check("live: both arms reach the continuity floor",
          a["cont"] <= 1e-10 and dg["cont"] <= 1e-10,
          "%.3g / %.3g" % (a["cont"], dg["cont"]))
    pmax = max(abs(v) for v in dg["vtu"]["p"])
    perr = max(abs(x - y) for x, y in zip(a["vtu"]["p"], dg["vtu"]["p"]))
    check("live: p agrees between the arms (<= 1e-6 of max|p|)",
          perr <= 1e-6 * pmax, "%.3g (max|p| %.6g)" % (perr, pmax))
    ua, ud = a["vtu"]["U"], dg["vtu"]["U"]
    umax = max(abs(c) for u in ud for c in u)
    uerr = max(abs(x - y) for u, v in zip(ua, ud) for x, y in zip(u, v))
    check("live: U agrees between the arms (<= 1e-6 of max|U|)",
          uerr <= 1e-6 * umax, "%.3g (max|U| %.6g)" % (uerr, umax))
    print("live wall: amg %.2fs (%d it) vs diagonal %.2fs (%d it)" %
          (a["wall"], a["iters"], dg["wall"], dg["iters"]))
    shutil.rmtree(work, ignore_errors=True)

    if fails:
        print("AMG speed-up verification FAILED (%d)" % len(fails))
        raise SystemExit(1)
    print("AMG speed-up verification OK: ledger iter ratios %s, wall speed-ups %s" %
          ({"%d/%d" % k: round(v, 3) for k, v in ratios.items()},
           {"%d/%d" % k: round(v, 3) for k, v in speedups.items()}))


if __name__ == "__main__":
    main()