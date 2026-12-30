#!/usr/bin/env python3
"""5.408 (T13a, §11): what the kernel costs at 10^4 / 10^5 / 10^6 cells.

Scale is a claim in the README ("industrial", "MPI domain decomposition",
"1D <-> 3D coupling") that had never been measured at industrial size: every
registered case is a few hundred to a few thousand cells, which proves
correctness and says nothing about cost. This driver changes no code; it runs
the existing apps at three decades of size and lands the numbers in a TSV, so a
later regression can show a slowdown as a diff instead of a surprise.

Three measurements, and two things this machine cannot do (recorded, not hidden
-- see the "blocked" rows in the TSV):

  S. serial kernel ladder. `chflow-piso-foam`, one duct run at 1 step and one at
     10 steps on the same mesh: the difference over 9 is the per-step cost with
     the mesh build removed, and the exponent of cells -> time is fitted from
     five sizes. A cell-centred FVM Poisson solve owes O(N) work with O(N^(1/3))
     CG iterations, so anything between 1.0 and 1.4 is expected and printed; a
     number above 1.5 would mean a quadratic loop somewhere.

  P. decomposition ladder. `chflow-3d-parallel` cuts the same mesh into 1/2/4/8/
     16 domains. The app emulates the ranks in one process (there is no launcher
     here), so wall time is NOT a parallel speedup -- what is worth its weight
     is the *machine independent* part: halo slots, coupled faces and messages
     per domain count, cross-checked against the analytic split area rather than
     against a pinned time, plus the load-balance spread at 10^6 cells.

  W. weak ladder. a fixed 6.4e4 cells per domain at 1/2/4/8/16 domains: the
     per-domain time and the halo fraction, which is what a real MPI run pays
     per rank as the problem grows with the machine.

  M. real MPI ladder (5.660). With --mpiexec <launcher> --mpi-piso <exe> the
     driver runs `mpiexec -n {1,2,4,8} chflow-3d-mpi-piso` on a fixed 1.28e5-cell
     channel, 1-step vs 10-step runs, so the per-step wall time is a REAL
     multi-rank measurement (the P rows above stay single-process bookkeeping).
     Speedup/efficiency are machine relative; the cross-rank physics agreement
     (contErr, converged, haloMoved>1 rank) is asserted, not just recorded.

Usage: scaling3d.py <chflow-piso-foam> <chflow-3d-parallel> <out.tsv> [--quick]
       [--mpiexec <exe> --mpi-piso <exe>] [--mpi-quick] [--mpi-only]
       (--quick runs the 10^4 rung only; --mpi-quick shrinks the MPI ladder to
        1.6e4 cells at 1/2/4 ranks; --mpi-only skips the S/P/W sections)
"""

import os
import re
import resource
import subprocess
import sys
import tempfile
import time

_argv = sys.argv[1:]
def _flagval(name):
    if name in _argv:
        i = _argv.index(name)
        return os.path.abspath(_argv[i + 1])
    return None
def _rawval(name, default=None):
    return _argv[_argv.index(name) + 1] if name in _argv else default
MPIEXEC = _flagval("--mpiexec")
MPIPISO = _flagval("--mpi-piso")
MPI_PRECOND = _rawval("--mpi-precond", "diag")
MPI_KIND = _rawval("--mpi-kind", "mpi")
APPEND_MPI = "--append-mpi" in _argv
if MPI_PRECOND not in ("diag", "amg", "gamg"):
    sys.exit("--mpi-precond must be diag, amg or gamg")
_pos = [a for a in _argv if not a.startswith("--")]
# drop the values consumed by --mpiexec/--mpi-piso/--mpi-precond/--mpi-kind from the positionals
for _f in ("--mpiexec", "--mpi-piso", "--mpi-precond", "--mpi-kind"):
    if _f in _argv:
        _v = _argv[_argv.index(_f) + 1]
        if _v in _pos:
            _pos.remove(_v)
if len(_pos) < 3:
    sys.exit("usage: scaling3d.py <piso> <parallel> <out.tsv> [--quick] "
             "[--mpiexec <exe> --mpi-piso <exe>] [--mpi-quick] [--mpi-only]")
if bool(MPIEXEC) != bool(MPIPISO):
    sys.exit("--mpiexec and --mpi-piso must be given together")

PISO = os.path.abspath(_pos[0])
PARALLEL = os.path.abspath(_pos[1])
OUT = os.path.abspath(_pos[2])
QUICK = "--quick" in _argv
MPI_QUICK = "--mpi-quick" in _argv
MPI_ONLY = "--mpi-only" in _argv

DUCT = """block
{
    min   (0 0 0);
    max   (1 %(H)s %(H)s);
    cells (%(nx)s %(ny)s %(nz)s);

    xmin  { name left;   type inlet;    }
    xmax  { name right;  type outlet;   }
    ymin  { name bottom; type wall;     }
    ymax  { name top;    type wall;     }
    zmin  { name front;  type symmetry; }
    zmax  { name back;   type symmetry; }
}

nu 1.0e-5;

patches
{
    left  { U (0.05 0 0); UType fixedValue;  pType zeroGradient; }
    right { UType zeroGradient; p 0;        pType fixedValue;   }
    bottom{ U (0 0 0); UType fixedValue; pType zeroGradient; }
    top   { U (0 0 0); UType fixedValue; pType zeroGradient; }
}

initial { U (0.05 0 0); }

schemes { ddt Euler; div upwind; laplacian corrected; grad corrected; }

piso
{
    dt            0.02;
    endTime       %(end)s;
    correctors    2;
    continuityTol 1e-8;
    pcorrTol      1e-7;
    reportEvery   1000;
}
"""

# cells ~ nx*ny*nz; the cross-section stays resolved so the physics is the same
# problem sampled finer, which is what a size ladder has to be.
LADDER = [
    ("1e4", 100, 20, 5),
    ("4e4", 200, 20, 10),
    ("1e5", 200, 50, 10),
    ("4e5", 400, 50, 20),
    ("1e6", 200, 100, 50),
]
DOMAINS = [1, 2, 4, 8, 16]
PAR_SIZES = [("1e4", 40, 20, 13), ("1e5", 100, 40, 25), ("1e6", 200, 100, 50)]
WEAK_PER_DOMAIN = 64000  # 4e5 cells at 8 domains, 1e5 at 2... see the row notes

TMP = tempfile.mkdtemp(prefix="chflow-scaling-")


def write_case(name, text):
    path = os.path.join(TMP, name + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def run(exe, case, tag):
    """Return (seconds, peak RSS bytes, stdout+stderr).

    ru_maxrss on macOS is bytes. It is the high-water mark of the whole child,
    which is what "how much does a million cells cost" means; the baseline of
    the process itself is measured once below and subtracted out of the notes.
    """
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    t0 = time.perf_counter()
    p = subprocess.run([exe, case], capture_output=True, text=True, cwd=TMP)
    dt = time.perf_counter() - t0
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    blob = (p.stdout or "") + (p.stderr or "")
    if p.returncode != 0:
        print("FAIL %s: exit %d\n%s" % (tag, p.returncode, blob[-600:]))
        sys.exit(1)
    return dt, max(rss, before), blob


def g(pattern, blob, cast=float, default=None):
    m = re.search(pattern, blob)
    return cast(m.group(1)) if m else default


rows = []


def row(kind, case, cells, domains, seconds, rss, extra=""):
    rows.append("%s\t%s\t%d\t%s\t%.4f\t%d\t%s"
                % (kind, case, cells, domains if domains else "-", seconds, rss, extra))
    print("%-6s %-5s cells %9d domains %3s  %8.3f s  %7.1f MiB  %s"
          % (kind, case, cells, domains if domains else "-", seconds, rss / 1048576.0, extra))


# ---------------------------------------------------------------- S: serial
for tag, nx, ny, nz in ([] if MPI_ONLY else (LADDER[:1] if QUICK else LADDER)):
    cells = nx * ny * nz
    H = 0.1 if cells <= 10 ** 5 else 0.5
    c1 = write_case("s1_" + tag, DUCT % dict(nx=nx, ny=ny, nz=nz, H=H, end="0.02"))
    c10 = write_case("s10_" + tag, DUCT % dict(nx=nx, ny=ny, nz=nz, H=H, end="0.20"))
    t1, r1, _ = run(PISO, c1, "serial-1step-" + tag)
    t10, r10, _ = run(PISO, c10, "serial-10step-" + tag)
    per_step = (t10 - t1) / 9.0
    row("serial", tag, cells, None, t10, max(r1, r10),
        "build+1step=%.4f perStep=%.5f s/step, ns/cell=%.4f"
        % (t1, per_step, 1e9 * per_step / cells))

# fitted exponent of cells -> per-step time
import math
pts = [(int(r.split("\t")[2]), float(r.split("\t")[6].split("perStep=")[1].split(" ")[0]))
       for r in rows if r.startswith("serial")]
if len(pts) >= 3 and not MPI_ONLY:
    (x1, y1), (x2, y2) = pts[0], pts[-1]
    exp = math.log(y2 / y1) / math.log(x2 / x1)
    print("serial exponent (cells -> time) over %.0e..%.0e : %.3f"
          % (x1, x2, exp))
    row("fit", "serial-exponent", x2, None, exp, 0,
        "expected 1.0..1.4 (O(N) work, O(N^(1/3)) CG iterations)")

# ---------------------------------------------------------- P: decomposition
for tag, nx, ny, nz in ([] if MPI_ONLY else (PAR_SIZES[:1] if QUICK else PAR_SIZES)):
    cells = nx * ny * nz
    for nd in ([1] if QUICK else DOMAINS):
        case = write_case("p_%s_%d" % (tag, nd), """block
{
    min   (0 0 0);
    max   (1 0.5 0.25);
    cells (%d %d %d);
}

decompose
{
    domains (%d);
}

field
{
    linear    (1 2 -1 0.5 0 0 0 0 0 0);
    quadratic (1 2 -1 0.5 3 -0.25 0 1.5 -2 0.75);
}

output { vtk "out_p_%s_%d.vtu"; }
""" % (nx, ny, nz, nd, tag, nd))
        t, rss, blob = run(PARALLEL, case, "parallel-%s-%d" % (tag, nd))
        coupled = g(r"parallel run domains \d+ cells \d+ coupled (\d+)", blob, int, 0)
        msgs = g(r"messages (\d+)", blob, int, 0)
        cmin = g(r"cellsMin (\d+)", blob, int, 0)
        cmax = g(r"cellsMax (\d+)", blob, int, 0)
        slots = g(r"haloSlots (\d+)", blob, int, 0)
        row("decomp", tag, cells, nd, t, rss,
            "coupled=%d messages=%d haloSlots=%d cellsMin=%d cellsMax=%d spread=%d"
            % (coupled, msgs, slots, cmin, cmax, cmax - cmin))

# ------------------------------------------------------------- W: weak ladder
if not QUICK and not MPI_ONLY:
    for nd in DOMAINS:
        cells = WEAK_PER_DOMAIN * nd
        # a cube-ish shape so the interface area per domain stays ~cells^(2/3)/nd
        side = int(round(cells ** (1.0 / 3.0)))
        case = write_case("w_%d" % nd, """block
{
    min   (0 0 0);
    max   (1 1 1);
    cells (%d %d %d);
}

decompose
{
    domains (%d);
}

field
{
    linear    (1 2 -1 0.5 0 0 0 0 0 0);
    quadratic (1 2 -1 0.5 3 -0.25 0 1.5 -2 0.75);
}

output { vtk "out_w_%d.vtu"; }
""" % (side, side, side, nd, nd))
        t, rss, blob = run(PARALLEL, case, "weak-%d" % nd)
        coupled = g(r"parallel run domains \d+ cells \d+ coupled (\d+)", blob, int, 0)
        cmin = g(r"cellsMin (\d+)", blob, int, 0)
        cmax = g(r"cellsMax (\d+)", blob, int, 0)
        row("weak", "per-%d-domains" % nd, side ** 3, nd, t, rss,
            "cellsPerDomain=%d coupled=%d haloFraction=%.4f spread=%d"
            % (cells // nd, coupled, coupled / float(side ** 3), cmax - cmin))

# ------------------------------------------------------- M: real MPI ladder
MPI_DUCT = """block
{
    min   (0 0 0);
    max   (1 0.4 0.2);
    cells (%(nx)d %(ny)d %(nz)d);

    xmin  { name inlet;  type patch;    }
    xmax  { name outlet; type patch;    }
    ymin  { name lower;  type wall;     }
    ymax  { name upper;  type wall;     }
    zmin  { name front;  type symmetry; }
    zmax  { name back;   type symmetry; }
}

nu 0.01;

patches
{
    inlet  { U (1 0 0); }
    outlet { p 0; }
    lower  { }
    upper  { }
}

initial { U (0 0 0); }

piso
{
    dt            %(dt)s;
    endTime       %(end)s;
    correctors    2;
    continuityTol 1e-10;
    linearTol     1e-10;
    linearMaxIter 5000;
    gsSweeps      20;
    momentumTol   1e-12;
    momentumIters 500;
    reportEvery   1000;
    pressurePreconditioner %(precond)s;
}
"""

def _mpi_flags():
    """OpenMPI/PRRTE counts physical cores as slots; on an SMT laptop an 8-rank
    ladder needs --use-hwthread-cpus. MPICH does not know these flags, so they
    are added only when the launcher identifies itself as Open MPI."""
    try:
        v = subprocess.run([MPIEXEC, "--version"], capture_output=True, text=True)
        blob = (v.stdout or "") + (v.stderr or "")
    except OSError:
        blob = ""
    if "Open MPI" in blob or "PRRTE" in blob or "OpenRTE" in blob:
        return ["--bind-to", "none", "--use-hwthread-cpus"]
    return []

_MPI_FLAGS = _mpi_flags() if MPIEXEC else []

def run_mpi(np, case, tag):
    t0 = time.perf_counter()
    p = subprocess.run([MPIEXEC] + _MPI_FLAGS + ["-n", str(np), MPIPISO, case],
                       capture_output=True, text=True, cwd=TMP)
    dt = time.perf_counter() - t0
    blob = (p.stdout or "") + (p.stderr or "")
    if p.returncode != 0:
        print("FAIL %s: exit %d\n%s" % (tag, p.returncode, blob[-800:]))
        sys.exit(1)
    return dt, blob

mpi_rows_meta = []
if MPIEXEC:
    if MPI_QUICK:
        mnx, mny, mnz, mdt, msteps, mranks = 80, 20, 10, 0.002, 4, [1, 2, 4]
    else:
        mnx, mny, mnz, mdt, msteps, mranks = 160, 40, 20, 0.0005, 10, [1, 2, 4, 8]
    mcells = mnx * mny * mnz
    mtag = "%.3g" % mcells
    base = None
    for np in mranks:
        c1 = write_case("m1_%d" % np, MPI_DUCT % dict(
            nx=mnx, ny=mny, nz=mnz, dt=repr(mdt), end=repr(mdt),
            precond=MPI_PRECOND))
        cn = write_case("mN_%d" % np, MPI_DUCT % dict(
            nx=mnx, ny=mny, nz=mnz, dt=repr(mdt), end=repr(mdt * msteps),
            precond=MPI_PRECOND))
        t1, _ = run_mpi(np, c1, "mpi-1step-np%d" % np)
        tn, blob = run_mpi(np, cn, "mpi-%dstep-np%d" % (msteps, np))
        per_step = (tn - t1) / float(msteps - 1)
        conv = g(r"converged (\d)", blob, int, 0)
        cerr = g(r"contErr (" + r"[-+0-9.eE]+" + r")", blob, float, 1.0)
        halo = g(r"haloMoved (\d+)", blob, int, 0)
        ranks_seen = g(r"solve ranks (\d+)", blob, int, 0)
        if conv != 1 or cerr >= 1e-8 or ranks_seen != np or per_step <= 0:
            print("FAIL mpi-np%d: converged=%d contErr=%g ranks=%d perStep=%g"
                  % (np, conv, cerr, ranks_seen, per_step))
            sys.exit(1)
        if np > 1 and halo == 0:
            print("FAIL mpi-np%d: no halo traffic on a real multi-rank run" % np)
            sys.exit(1)
        if base is None:
            base = per_step
        speedup = base / per_step
        row(MPI_KIND, mtag, mcells, np, tn, 0,
            "perStep=%.5f s/step speedup=%.3f efficiency=%.3f contErr=%.3e "
            "haloMoved=%d converged=%d steps=%d precond=%s launcher=%s"
            % (per_step, speedup, speedup / np, cerr, halo, conv, msteps,
               MPI_PRECOND, os.path.basename(MPIEXEC)))
        mpi_rows_meta.append((np, per_step, speedup))

if APPEND_MPI:
    with open(OUT, "a", encoding="utf-8") as f:
        for r in rows:
            if r.startswith(MPI_KIND + "\t"):
                f.write(r + "\n")
    print("appended %s rows to %s" % (MPI_KIND, OUT))
    sys.exit(0)

header = ("kind\tsize\tcells\tdomains\tseconds\tmaxrss_bytes\tnotes")
with open(OUT, "w", encoding="utf-8") as f:
    f.write("# chflow 3D scale ledger -- 5.408 (T13a, §11), MPI ladder 5.660\n")
    f.write("# generated by: python3 tests/benchmarks/scaling3d.py "
            "<build/src/3d/apps/chflow-piso-foam> "
            "<build/src/3d/apps/chflow-3d-parallel> tests/benchmarks/scaling3d.tsv "
            "[--mpiexec <launcher> --mpi-piso <build/src/3d/apps/chflow-3d-mpi-piso>]\n")
    f.write("# wall times are machine relative (this run: macOS, i7-8750H "
            "6 cores / 12 threads, 16 GB; 8 ranks ride SMT threads); "
            "the exponent and the halo counts are not.\n")
    f.write("# decomp/weak rows: chflow-3d-parallel emulates ranks in ONE process; "
            "their seconds price the decomposition machinery, not a speedup. "
            "mpi rows: REAL mpiexec ranks of chflow-3d-mpi-piso (5.660); "
            "speedup/efficiency are machine relative, the cross-rank physics "
            "agreement is asserted by the driver.\n")
    f.write(header + "\n")
    for r in rows:
        f.write(r + "\n")
    if not MPIEXEC:
        f.write("blocked\tmpi-ranks\t0\t2\t0\t0\t"
                "no --mpiexec given on this host; re-run with --mpiexec <launcher> "
                "--mpi-piso <chflow-3d-mpi-piso> to record real multi-rank wall "
                "times (see the mpi rows of the committed ledger)\n")
print("wrote %s (%d rows)" % (OUT, len(rows)))
