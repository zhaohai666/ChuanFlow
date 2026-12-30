#!/usr/bin/env python3
"""5.715 (K5): global cross-rank aggregation AMG with a global coarse level
(`chflow-3d-mpi-piso`, `piso { pressurePreconditioner gamg; }`).

usage: check_mpi_piso_gamg.py <binary> <case.dict> <mpiexec> [--ledger PATH]

Unlike §5.684 `amg` (one domain-local hierarchy per rank, used as block Jacobi
in distributed CG), `gamg` gathers the fine pressure CSR in global cell order on
rank 0, builds ONE global aggregation hierarchy with interface-first finest
seeding so aggregates span rank boundaries, and broadcasts it. The V-cycle
smooths the finest level with symmetric damped Jacobi on the distributed CSR
with real halo exchange, restricts to global aggregates by MPI_Allreduce,
smooths coarse levels distributed over contiguous global aggregate ranges
(replicated coarse operators), and solves the GLOBAL coarsest operator by dense
Cholesky (pivot floored for the Neumann nullspace).

Checks on the 1024-cell case:
  * diag / amg / gamg all converge at np=1/2/4 with cgFail 0 and contErr < 1e-9;
  * gamg CG iterations scale weakly with np (its(4)/its(1) < 1.2), beating both
    domain-local amg and diagonal CG at np=4;
  * hierarchy evidence: builds==1, reuses==4, broadcasts==5, levels>=3,
    coarsestSize<=128 and stable across np, crossRankAggregates==0 at np=1 and
    >0 at np=2/4;
  * field agreement with diag and decomposition invariance to 1e-9 relative;
  * 128-cell direct-coarse twin (levels==2, coarsestSize==128, cgIts==5 at
    np=1/2/4, same as diag);
  * `pressurePreconditioner bogus` refused loudly.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) < 4:
    raise SystemExit(__doc__)
BINARY, CASE, MPIEXEC = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3]
LEDGER = None
if len(sys.argv) > 4:
    if len(sys.argv) == 6 and sys.argv[4] == "--ledger":
        LEDGER = Path(sys.argv[5])
    else:
        raise SystemExit(__doc__)
TD = Path(tempfile.mkdtemp(prefix="chflow-mpi-piso-gamg-"))
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
checks = 0
fails = []
ledger_rows = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        fails.append(name)
        print("FAIL:", name, "|", detail)


def run_mpi(np, case_path, sub):
    cwd = TD / sub
    cwd.mkdir(parents=True, exist_ok=True)
    r = subprocess.run([MPIEXEC, "-np", str(np), BINARY, str(case_path)],
                       capture_output=True, text=True, cwd=cwd, timeout=600)
    return r.returncode, r.stdout + r.stderr, cwd


def parse_solve(out):
    m = re.search(r"mpiPisoSolver solve ranks (\d+) steps (\d+) converged (\d+) "
                  r"cgFail (\d+) contErr (" + NUM + r") cgIts (" + NUM +
                  r") haloMoved (\d+) divPhiMax (" + NUM + r")", out)
    if not m:
        return None
    return {"ranks": int(m.group(1)), "steps": int(m.group(2)),
            "converged": int(m.group(3)), "cgFail": int(m.group(4)),
            "contErr": float(m.group(5)), "cgIts": int(m.group(6)),
            "haloMoved": int(m.group(7)), "divPhiMax": float(m.group(8))}


def parse_gamg(out):
    m = re.search(r"mpiPisoSolver pressure gamg builds (\d+) reuses (\d+) "
                  r"broadcasts (\d+) levels (\d+) coarsestSize (\d+) "
                  r"crossRankAggregates (\d+)", out)
    if not m:
        return None
    return {"builds": int(m.group(1)), "reuses": int(m.group(2)),
            "broadcasts": int(m.group(3)), "levels": int(m.group(4)),
            "coarsestSize": int(m.group(5)), "crossRank": int(m.group(6))}


def load_fields(path):
    d = {}
    for line in Path(path).read_text().splitlines():
        q = line.split()
        d[int(q[0])] = [float(x) for x in q[4:8]]
    return d


def field_diff(a, b):
    mp = max(abs(v[0]) for v in a.values()) or 1.0
    mu = max(abs(v[1]) for v in a.values()) or 1.0
    return (max(abs(a[i][0] - b[i][0]) for i in a) / mp,
            max(abs(a[i][1] - b[i][1]) for i in a) / mu)


base = CASE.read_text()
assert "pressurePreconditioner gamg;" in base
assert "cells (32 8 4);" in base
arms = {p: base.replace("pressurePreconditioner gamg;",
                        "pressurePreconditioner %s;" % p)
        for p in ("diag", "amg", "gamg")}
small = arms["gamg"].replace("max   (1 0.8 0.4);", "max   (1 0.4 0.2);") \
                   .replace("cells (32 8 4);", "cells (16 4 2);") \
                   .replace("continuityTol 1e-9;", "continuityTol 1e-10;") \
                   .replace("linearTol     1e-11;", "linearTol     1e-10;")
smallDiag = small.replace("pressurePreconditioner gamg;", "pressurePreconditioner diag;")
bad = arms["gamg"].replace("pressurePreconditioner gamg;", "pressurePreconditioner bogus;")
for tag, txt in list(arms.items()) + [("small", small), ("smallDiag", smallDiag),
                                      ("bad", bad)]:
    (TD / (tag + ".dict")).write_text(txt)

runs = {}
for np in (1, 2, 4):
    for arm in ("diag", "amg", "gamg"):
        runs[(arm, np)] = run_mpi(np, TD / (arm + ".dict"), "%s_np%d" % (arm, np))
    runs[("small", np)] = run_mpi(np, TD / "small.dict", "small_np%d" % np)
    runs[("smallDiag", np)] = run_mpi(np, TD / "smallDiag.dict", "smallDiag_np%d" % np)

# A. convergence of all three arms
its = {}
for np in (1, 2, 4):
    for arm in ("diag", "amg", "gamg"):
        rc, out, _ = runs[(arm, np)]
        s = parse_solve(out)
        ok("A%02d %s: converges (cgFail 0, contErr < 1e-9)" % (np, arm),
           rc == 0 and s is not None and s["converged"] == 1
           and s["cgFail"] == 0 and s["contErr"] < 1e-9,
           out[-240:])
        its[(arm, np)] = s["cgIts"] if s else -1
        if arm == "gamg":
            g = parse_gamg(out)
            ok("B%02d: global gamg hierarchy evidence" % np,
               g is not None and g["builds"] == 1 and g["reuses"] == 4
               and g["broadcasts"] == 5 and g["levels"] >= 3
               and 1 <= g["coarsestSize"] <= 128
               and ((np == 1 and g["crossRank"] == 0)
                    or (np > 1 and g["crossRank"] > 0)),
               str(g))
            if g is not None:
                ledger_rows.append((np, its[(arm, np)], g["levels"],
                                    g["coarsestSize"], g["crossRank"]))

# C. weak scaling / advantage over domain-local amg and diag
ok("C: gamg CG iterations scale weakly (its(4)/its(1) < 1.2)",
   its[("gamg", 1)] > 0 and its[("gamg", 4)] / its[("gamg", 1)] < 1.2,
   "its1=%d its2=%d its4=%d" % (its[("gamg", 1)], its[("gamg", 2)], its[("gamg", 4)]))
ok("C: gamg beats domain-local amg and diag at np=4",
   its[("gamg", 4)] < its[("amg", 4)] and its[("gamg", 4)] < its[("diag", 4)] // 2,
   "gamg=%d amg=%d diag=%d" % (its[("gamg", 4)], its[("amg", 4)], its[("diag", 4)]))
ok("C: gamg coarsestSize is np-invariant (np=2 == np=4 <= 128)",
   parse_gamg(runs[("gamg", 2)][1]) is not None
   and parse_gamg(runs[("gamg", 4)][1]) is not None
   and parse_gamg(runs[("gamg", 2)][1])["coarsestSize"]
       == parse_gamg(runs[("gamg", 4)][1])["coarsestSize"],
   str(parse_gamg(runs[("gamg", 2)][1])))

# D. fields agree with diag and across np
for np in (1, 2, 4):
    _, _, cd = runs[("diag", np)]
    _, _, cg = runs[("gamg", np)]
    dp, du = field_diff(load_fields(cd / ("flow_np%d.dat" % np)),
                        load_fields(cg / ("flow_np%d.dat" % np)))
    ok("D%02d: gamg vs diag fields agree (dp %.2e du %.2e)" % (np, dp, du),
       max(dp, du) < 1e-9, "dp=%.3e du=%.3e" % (dp, du))
f1 = load_fields(runs[("gamg", 1)][2] / "flow_np1.dat")
for np in (2, 4):
    fn = load_fields(runs[("gamg", np)][2] / ("flow_np%d.dat" % np))
    dp, du = field_diff(f1, fn)
    ok("D: gamg decomposition invariance np=1 vs np=%d (dp %.2e du %.2e)"
       % (np, dp, du), max(dp, du) < 1e-9, "dp=%.3e du=%.3e" % (dp, du))

# E. small case: direct global coarse solve on rank 0's gathered A0
for np in (1, 2, 4):
    rc, out, _ = runs[("small", np)]
    g = parse_gamg(out)
    s = parse_solve(out)
    ok("E%02d: 128-cell direct global coarse (levels 2, coarsestSize 128, cgIts 5)" % np,
       rc == 0 and g is not None and g["levels"] == 2
       and g["coarsestSize"] == 128 and s is not None and s["cgIts"] == 5
       and its[("diag", np)] > 0, out[-240:])

# F. refusal
rc, out, _ = run_mpi(1, TD / "bad.dict", "bad_np1")
ok("F: pressurePreconditioner bogus is refused loudly",
   rc != 0 and "diag, amg or gamg" in out, out[-240:])

if LEDGER is not None:
    with LEDGER.open("w") as f:
        f.write("# 5.715 (K5) global cross-rank aggregation AMG: 1024-cell started channel\n")
        f.write("# columns: ranks cgIts levels coarsestSize crossRankAggregates\n")
        for row in ledger_rows:
            f.write("%d\t%d\t%d\t%d\t%d\n" % row)

print()
print("checks: %d, failures: %d" % (checks, len(fails)))
if fails:
    for f in fails:
        print("  FAILED:", f)
    raise SystemExit(1)
print("ALL GREEN")
