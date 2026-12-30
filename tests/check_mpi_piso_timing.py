#!/usr/bin/env python3
"""5.713 (K5): opt-in per-phase wall-clock timing for the distributed PISO
launcher (`chflow-3d-mpi-piso`, `timing { ... }`).

usage: check_mpi_piso_timing.py <binary> <case.dict> <mpiexec> [--ledger PATH]

With no `timing` block the stdout, gathered fields and dumps are byte-for-byte
the historical path. `timing {}` enables four rank-local wall-clock buckets
around the solve loop only: `momentum` (momentum GS/domain iteration),
`poisson` (assemble + AMG setup/refresh + CG), `cg` (the CG solve itself, a
subset of poisson) and `halo` (Sendrecv/Allreduce exchanges), plus `wall` (the
whole solve loop). Rank 0 gathers the per-rank values, writes a TSV with
per-rank / SUM / MAX rows and logs one summary line. Load balance is visible
from MAX vs SUM across ranks and wallMax against wall/size.

Checks:
  * absent timing vs `timing { enabled false; }`: stdout byte-identical, no
    timing line, no TSV;
  * `timing {}` at np=1/2/4 (diag and amg): converged, timing line and TSV
    present, SUM/MAX rows consistent with the rank rows, positive phases,
    cg <= poisson and momentum + poisson + halo <= wall (+ tolerance);
  * physics invariant: `flow_np<N>.dat` byte-identical between timed and
    untimed runs at the same np;
  * `timing { file ...; }`, unknown key `bogus`, non-boolean `enabled`.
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
TD = Path(tempfile.mkdtemp(prefix="chflow-mpi-piso-timing-"))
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


def parse_timing(out):
    m = re.search(
        r"mpiPisoSolver timing ranks (\d+) steps (\d+) momentum (" + NUM +
        r") poisson (" + NUM + r") cg (" + NUM + r") halo (" + NUM +
        r") wall (" + NUM + r") wallMax (" + NUM + r")", out)
    if not m:
        return None
    return {"ranks": int(m.group(1)), "steps": int(m.group(2)),
            "momentum": float(m.group(3)), "poisson": float(m.group(4)),
            "cg": float(m.group(5)), "halo": float(m.group(6)),
            "wall": float(m.group(7)), "wallMax": float(m.group(8))}


def parse_solve(out):
    m = re.search(r"mpiPisoSolver solve ranks (\d+) steps (\d+) converged (\d+) "
                  r"cgFail (\d+) contErr (" + NUM + r") cgIts (" + NUM +
                  r") haloMoved (\d+) divPhiMax (" + NUM + r")", out)
    if not m:
        return None
    return {"converged": int(m.group(3)), "cgFail": int(m.group(4)),
            "cgIts": int(m.group(6))}


def read_tsv(path):
    lines = [l.split("\t") for l in path.read_text().splitlines() if l.strip()]
    hdr = lines[0]
    rows = {}
    for q in lines[1:]:
        rows[q[0]] = [int(q[1])] + [float(x) for x in q[2:]]
    return hdr, rows


def variant(text, extra):
    # insert right before the final '}' of the case (piso/output are last)
    return text.rstrip() + "\n" + extra + "\n"


base = CASE.read_text()
off = variant(base, "timing { enabled false; }")
on = variant(base, "timing {}")
on_amg = variant(base, "timing {}").replace(
    "reportEvery   1;", "reportEvery   1;\n    pressurePreconditioner amg;")
on_gamg = variant(base, "timing {}").replace(
    "reportEvery   1;", "reportEvery   1;\n    pressurePreconditioner gamg;")
custom = variant(base, 'timing { file custom_timing.tsv; }')
bad_key = variant(base, "timing { bogus 1; }")
bad_bool = variant(base, "timing { enabled maybe; }")
for tag, txt in (("base", base), ("off", off), ("on", on),
                 ("on_amg", on_amg), ("on_gamg", on_gamg), ("custom", custom),
                 ("bad_key", bad_key), ("bad_bool", bad_bool)):
    (TD / (tag + ".dict")).write_text(txt)

runs = {}
for np in (1, 2, 4):
    for arm in ("base", "on", "on_amg", "on_gamg"):
        runs[(arm, np)] = run_mpi(np, TD / (arm + ".dict"), "%s_np%d" % (arm, np))

# A. default byte gate
rc0, out0, c0 = runs[("base", 1)]
rc1, out1, c1 = run_mpi(1, TD / "off.dict", "off_np1")
ok("A: absent timing vs enabled false is stdout byte-identical",
   rc0 == 0 and rc1 == 0 and out0 == out1,
   "rc=%d/%d len=%d/%d" % (rc0, rc1, len(out0), len(out1)))
ok("A: no timing line or TSV without timing",
   "mpiPisoSolver timing" not in out0
   and not (c0 / "flow_timing_np1.tsv").exists()
   and not (c1 / "flow_timing_np1.tsv").exists())

# B. timing runs
for np in (1, 2, 4):
    for arm, tag in (("on", "diag"), ("on_amg", "amg"), ("on_gamg", "gamg")):
        rc, out, cwd = runs[(arm, np)]
        tm = parse_timing(out)
        s = parse_solve(out)
        tsv = cwd / ("flow_timing_np%d.tsv" % np)
        ok("B%02d %s: converges with a valid timing summary" % (np, tag),
           rc == 0 and s is not None and s["converged"] == 1
           and s["cgFail"] == 0 and tm is not None
           and tm["ranks"] == np and tm["steps"] == 5,
           out[-280:])
        if not tsv.exists():
            ok("B%02d %s: TSV written" % (np, tag), False, "missing " + str(tsv))
            continue
        hdr, rows = read_tsv(tsv)
        ok("B%02d %s: TSV header and rank rows" % (np, tag),
           hdr == ["rank", "steps", "momentum_s", "poisson_s", "cg_s",
                   "halo_s", "wall_s"]
           and len(rows) == np + 2
           and all(str(r) in rows for r in range(np))
           and "SUM" in rows and "MAX" in rows,
           str(hdr))
        rr = [rows[str(r)] for r in range(np)]
        sm, mx = rows["SUM"], rows["MAX"]
        # row = [steps, momentum_s, poisson_s, cg_s, halo_s, wall_s]
        sum_ok = all(abs(sm[q] - sum(r[q] for r in rr)) <= 1e-12
                     for q in range(1, 6))
        max_ok = all(abs(mx[q] - max(r[q] for r in rr)) <= 1e-12
                     for q in range(1, 6))
        ok("B%02d %s: SUM/MAX rows agree with per-rank rows" % (np, tag),
           sum_ok and max_ok, "SUM=%s MAX=%s" % (sm, mx))
        pos = all(r[q] > 0 for r in rr for q in (1, 3, 5))
        subset = all(r[3] <= r[2] * (1 + 1e-9)
                     and r[1] + r[2] + r[4] <= r[5] * (1 + 1e-6)
                     for r in rr)
        ok("B%02d %s: positive phases, cg <= poisson, sum <= wall" % (np, tag),
           pos and subset, "SUM=%s" % (sm,))
        ok("B%02d %s: log summary matches SUM and MAX wall" % (np, tag),
           tm is not None and abs(tm["wall"] - sm[5]) <= 1e-12
           and abs(tm["wallMax"] - mx[5]) <= 1e-12
           and abs(tm["momentum"] - sm[1]) <= 1e-12
           and abs(tm["poisson"] - sm[2]) <= 1e-12
           and abs(tm["cg"] - sm[3]) <= 1e-12
           and abs(tm["halo"] - sm[4]) <= 1e-12,
           str(tm))
        if tm is not None and s is not None:
            ledger_rows.append((np, tag, s["cgIts"], tm["momentum"],
                                tm["poisson"], tm["cg"], tm["halo"],
                                tm["wall"], tm["wallMax"],
                                tm["wallMax"] / max(tm["wall"] / np, 1e-300)))

# C. physics invariant
for np in (1, 2, 4):
    _, _, c0 = runs[("base", np)]
    _, _, c1 = runs[("on", np)]
    f0 = (c0 / ("flow_np%d.dat" % np)).read_bytes()
    f1 = (c1 / ("flow_np%d.dat" % np)).read_bytes()
    ok("C%02d: timed run gathers the identical field dump" % np,
       f0 == f1, "len=%d/%d" % (len(f0), len(f1)))

# D. file override and refusals
rc, out, cwd = run_mpi(2, TD / "custom.dict", "custom_np2")
ok("D: timing{ file custom_timing.tsv; } writes the requested TSV",
   rc == 0 and (cwd / "custom_timing.tsv").exists()
   and "mpiPisoSolver timing" in out, out[-240:])
for tag, needle in (("bad_key", "timing{ bogus } is not recognised"),
                    ("bad_bool", "is not boolean")):
    rc, out, _ = run_mpi(1, TD / (tag + ".dict"), tag + "_np1")
    ok("D: %s is refused loudly" % tag, rc != 0 and needle in out, out[-240:])

if LEDGER is not None:
    with LEDGER.open("w") as f:
        f.write("# 5.713 (K5) distributed PISO phase timing: wall-clock seconds, machine-dependent\n"
                "# columns: ranks preconditioner cgIts momentum_s poisson_s cg_s halo_s wall_s wallMax_s balance\n")
        for row in ledger_rows:
            f.write("%d\t%s\t%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.3f\n" % row)

print()
print("checks: %d, failures: %d" % (checks, len(fails)))
if fails:
    for f in fails:
        print("  FAILED:", f)
    raise SystemExit(1)
print("ALL GREEN")
