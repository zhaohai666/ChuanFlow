#!/usr/bin/env python3
"""5.684 (K5 AMG): domain-local AMG block-Jacobi preconditioner for the
distributed PISO pressure Poisson (`chflow-3d-mpi-piso`,
`piso { pressurePreconditioner amg; }`).

usage: check_mpi_piso_amg.py <binary> <case.dict> <mpiexec>

The default path is the existing distributed diagonal-preconditioned CG. The
opt-in `amg` arm builds one aggregation AMG hierarchy per rank on its owned
principal submatrix (owned rows/cols of LocalCSR; halo face coefficients stay
in the diagonal and are dropped from the off-diagonal block), applies one
local V-cycle as the block-Jacobi preconditioner inside the same distributed
CG, and reuses the aggregation/coarse modes across steps when the local
sparsity pattern is unchanged by refreshing smoothers + Galerkin operators
(`AmgPreconditioner::refreshValues`).

Checks:
  * explicit `diag` is byte-identical to the deleted key (default twin);
  * amg converges at np=1/2/4 with cgFail 0, contErr < 1e-10, and fewer CG
    iterations than diag (5 vs 179 at np1, 25 vs 179 at np2, 65 vs 179 at
    np4 on the started channel);
  * hierarchy evidence: builds == np (one per rank), reuses == refreshes ==
    4*np (steps 2..5 reuse the pattern);
  * gathered p/U fields agree with the diag twin to 1e-9 relative, and amg
    is decomposition-invariant across np=1/2/4 to 1e-9 relative;
  * `pressurePreconditioner bogus` is refused loudly.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
BINARY, CASE, MPIEXEC = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
TD = Path(tempfile.mkdtemp(prefix="chflow-mpi-piso-amg-"))
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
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


def parse_amg(out):
    m = re.search(r"mpiPisoSolver pressure amg builds (\d+) reuses (\d+) "
                  r"refreshes (\d+)", out)
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)), int(m.group(3)))


def load_fields(path):
    d = {}
    for line in Path(path).read_text().splitlines():
        q = line.split()
        d[int(q[0])] = [float(x) for x in q[4:8]]
    return d


def field_diff(a, b):
    mp = max(abs(v[0]) for v in a.values()) or 1.0
    mu = max(abs(v[1]) for v in a.values()) or 1.0
    dp = max(abs(a[i][0] - b[i][0]) for i in a) / mp
    du = max(abs(a[i][1] - b[i][1]) for i in a) / mu
    return dp, du


base = CASE.read_text()
# explicit diag twin and amg variant
diag_text = base.replace("reportEvery   1;",
                         "reportEvery   1;\n    pressurePreconditioner diag;")
amg_text = base.replace("reportEvery   1;",
                        "reportEvery   1;\n    pressurePreconditioner amg;")
for tag, txt in (("base", base), ("diag", diag_text), ("amg", amg_text)):
    (TD / (tag + ".dict")).write_text(txt)

runs = {}
for np in (1, 2, 4):
    for arm, path in (("diag", TD / "base.dict"),
                      ("explicit", TD / "diag.dict"),
                      ("amg", TD / "amg.dict")):
        rc, out, cwd = run_mpi(np, path, "%s_np%d" % (arm, np))
        runs[(arm, np)] = (rc, out, cwd)

# A. default twin
rc0, out0, _ = runs[("diag", 1)]
rc1, out1, _ = runs[("explicit", 1)]
ok("A: default diag twin exits 0 and is byte-identical to explicit diag",
   rc0 == 0 and rc1 == 0 and out0 == out1,
   "rc=%d/%d len=%d/%d" % (rc0, rc1, len(out0), len(out1)))
ok("A: default start line names diag and prints no amg build line",
   "pressurePreconditioner diag" in out0 and "pressure amg builds" not in out0)

# B. amg runs at 1/2/4
diag_its = {}
for np in (1, 2, 4):
    rc, out, _ = runs[("diag", np)]
    s = parse_solve(out)
    ok("B%02d: diag baseline converges at np=%d (cgIts %s)"
       % (np, np, s and s["cgIts"]),
       rc == 0 and s is not None and s["converged"] == 1 and s["cgFail"] == 0,
       out[-240:])
    diag_its[np] = s["cgIts"] if s else -1

    rcA, outA, _ = runs[("amg", np)]
    sA = parse_solve(outA)
    aA = parse_amg(outA)
    ok("B%02d: amg converges at np=%d with contErr < 1e-10 (cgFail %s)"
       % (np, np, sA and sA["cgFail"]),
       rcA == 0 and sA is not None and sA["converged"] == 1
       and sA["cgFail"] == 0 and sA["contErr"] < 1e-10,
       outA[-240:])
    ok("B%02d: pressurePreconditioner amg start line at np=%d" % (np, np),
       "pressurePreconditioner amg" in outA)
    ok("B%02d: amg CG iterations %s < diag %s at np=%d"
       % (np, sA and sA["cgIts"], diag_its[np], np),
       sA is not None and sA["cgIts"] < diag_its[np],
       "amg=%s diag=%s" % (sA and sA["cgIts"], diag_its[np]))
    ok("B%02d: hierarchy builds==%d (one/rank), reuses==refreshes==%d at np=%d"
       % (np, np, 4 * np, np),
       aA == (np, 4 * np, 4 * np), "got %s" % (aA,))

# C. fields agree diag vs amg and across np
for np in (1, 2, 4):
    _, _, cd = runs[("diag", np)]
    _, _, ca = runs[("amg", np)]
    fd = load_fields(cd / ("flow_np%d.dat" % np))
    fa = load_fields(ca / ("flow_np%d.dat" % np))
    dp, du = field_diff(fd, fa)
    ok("C%02d: amg vs diag fields agree at np=%d (dp %.2e du %.2e)"
       % (np, np, dp, du), max(dp, du) < 1e-9, "dp=%.3e du=%.3e" % (dp, du))

_, _, ca1 = runs[("amg", 1)]
f1 = load_fields(ca1 / "flow_np1.dat")
for np in (2, 4):
    _, _, can = runs[("amg", np)]
    fn = load_fields(can / ("flow_np%d.dat" % np))
    dp, du = field_diff(f1, fn)
    ok("C: amg decomposition invariance np=1 vs np=%d (dp %.2e du %.2e)"
       % (np, dp, du), max(dp, du) < 1e-9, "dp=%.3e du=%.3e" % (dp, du))

# D. refusal
bad = amg_text.replace("pressurePreconditioner amg;",
                       "pressurePreconditioner bogus;")
badd = TD / "bad.dict"
badd.write_text(bad)
rcB, outB, _ = run_mpi(1, badd, "bad_np1")
ok("D: pressurePreconditioner bogus is refused loudly",
   rcB != 0 and "pressurePreconditioner 'bogus' is not recognised" in outB,
   outB[-240:])

print()
print("checks: %d, failures: %d" % (checks, len(fails)))
if fails:
    for f in fails:
        print("  FAILED:", f)
    raise SystemExit(1)
print("ALL GREEN")
