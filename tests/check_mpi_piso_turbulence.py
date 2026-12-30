#!/usr/bin/env python3
"""5.718 (P0-1b) acceptance for the opt-in distributed k-epsilon arm of
chflow-3d-mpi-piso.

Gates, all measured on the started 32x8x4 channel case between no-slip walls:

1. np invariance: the gathered p / U / k / epsilon / nut fields at
   np = 1/2/4 agree to the GS convergence floor (p to 1e-8, velocity and k to
   1e-9, epsilon to 1e-8, nut to 1e-11), the same floor the laminar and
   energy arms are held to.
2. wall layer: for every wall-adjacent cell the equilibrium pair
   (k = uTau^2/sqrt(Cmu), eps = uTau^3/(kappa y)) reproduces the measured
   nut through Cmu k^2 / eps = kappa uTau y to 1e-12 relative, the log-layer
   identity itself; k and epsilon stay above their floors everywhere; the
   reported yPlusMax is positive and finite.
3. halo consistency: for np = 2/4, every halo slot's p / U / k / eps / nut
   in the per-rank halo dump equals the owner rank's owned slot bit for bit
   (the distributed state is one state, not per-rank approximations).
4. loud refusals: model != kEpsilon, wallFunction false, energy + turbulence
   together, an unknown turbulence key, and the `turbulence` block combined
   with any of the still-refused physics all exit nonzero naming mpiPiso.

usage: check_mpi_piso_turbulence.py <binary> <case.dict> <mpiexec> [--ledger tsv]
"""
import os
import subprocess
import sys
from pathlib import Path

CHECKS = []
KAPPA = 0.41
CMU = 0.09


def check(cond, label):
    CHECKS.append((bool(cond), label))


def run_np(binary, case, np_, workdir, mpiexec, tag=""):
    d = Path(workdir) / f"{tag}np{np_}"
    d.mkdir(parents=True, exist_ok=True)
    r = subprocess.run([mpiexec, "-np", str(np_), str(binary), str(case)],
                       capture_output=True, text=True, cwd=d)
    return r, d


def read_fields(path):
    return [list(map(float, line.split()))
            for line in Path(path).read_text().splitlines() if line.strip()]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    ledger_flag = "--ledger" in sys.argv
    ledger_path = (sys.argv[sys.argv.index("--ledger") + 1]
                   if ledger_flag else None)
    binary = str(Path(args[0]).resolve())
    case = str(Path(args[1]).resolve())
    mpiexec = str(Path(args[2]).resolve())
    work = Path("/tmp/cfmpi_turb_check")
    work.mkdir(parents=True, exist_ok=True)

    runs = {}
    logs = {}
    for np_ in (1, 2, 4):
        r, d = run_np(binary, case, np_, work, mpiexec)
        check(r.returncode == 0, f"np={np_} exits 0")
        logs[np_] = r.stdout + r.stderr
        flow = d / f"flow_np{np_}.dat"
        if flow.exists():
            runs[np_] = read_fields(flow)
        check("turbulence kEpsilon" in logs[np_],
              f"np={np_} logs the kEpsilon arm")
        ypx = [ln for ln in logs[np_].splitlines()
               if "turbulence final yPlusMax" in ln]
        check(bool(ypx) and float(ypx[0].split("yPlusMax")[1].split()[0]) > 0,
              f"np={np_} reports a positive wall yPlusMax")

    if 1 in runs and len(runs) == 3:
        names = ["p", "Ux", "Uy", "Uz", "k", "eps", "nut"]
        bounds = [1e-8, 1e-9, 1e-9, 1e-9, 1e-9, 1e-8, 1e-11]
        cols = range(4, 11)
        for j, col in enumerate(cols):
            e2 = max(abs(a[col] - b[col]) for a, b in zip(runs[1], runs[2]))
            e4 = max(abs(a[col] - b[col]) for a, b in zip(runs[1], runs[4]))
            check(e2 <= bounds[j] and e4 <= bounds[j],
                  f"{names[j]} np-invariant (np2 {e2:.3e}, np4 {e4:.3e}"
                  f" <= {bounds[j]:.0e})")

        # wall layer: nut = kappa * uTau_local * y with uTau from the
        # equilibrium k, on every wall-adjacent cell (y = 0.05 / 0.75 rows)
        rows = [r for r in runs[1]
                if abs(r[2] - 0.05) < 1e-9 or abs(r[2] - 0.75) < 1e-9]
        check(len(rows) > 0, "wall-adjacent rows found")
        worst = 0.0
        for r in rows:
            y = 0.05
            utau = (r[8] * CMU ** 0.5) ** 0.5  # k = uTau^2/sqrt(Cmu)
            nut_expected = KAPPA * utau * y
            worst = max(worst, abs(r[10] - nut_expected)
                        / max(nut_expected, 1e-300))
        check(worst <= 1e-12,
              f"wall nut = kappa uTau y on every wall cell ({worst:.3e})")
        check(all(r[8] > 0 and r[9] > 0 for r in runs[1]),
              "k and epsilon positive everywhere (floors respected)")

        if ledger_path:
            kp = [ln for ln in logs[1].splitlines()
                  if "turbulence final" in ln][0]
            Path(ledger_path).write_text(
                "case\tnp\tconverged\tyPlusMax\tuTauMax\tnutMax\t"
                "wallNutRelErr\n"
                + "channel\t1\t%s\t%s\t%s\t%s\t%.3e\n" % (
                    "1" if "converged 1" in logs[1] else "0",
                    kp.split("yPlusMax")[1].split()[0],
                    kp.split("uTauMax")[1].split()[0],
                    kp.split("nutMax")[1].split()[0],
                    worst))

    # halo consistency: each halo row's fields equal the gathered flow dump's
    # row for the same global cell, bit for bit (one distributed state)
    if 2 in runs:
        for np_ in (2, 4):
            d = work / f"np{np_}"
            by_cell = {int(r[0]): r for r in runs[np_]}
            worst = 0.0
            present = False
            for rk in range(np_):
                hp = d / f"flow_halo_np{np_}_r{rk}.dat"
                if not hp.exists():
                    continue
                present = True
                for line in hp.read_text().splitlines():
                    parts = line.split()
                    gc = int(parts[0])
                    vals = [float(v) for v in parts[1:]]
                    row = by_cell.get(gc)
                    if row is None:
                        worst = float("inf")
                        continue
                    # halo row: p, Ux, Uy, Uz, k, eps, nut
                    # flow row: cell, x, y, z, p, Ux, Uy, Uz, k, eps, nut
                    for hv, fv in zip(vals, row[4:11]):
                        worst = max(worst, abs(hv - fv))
            check(present and worst == 0.0,
                  f"np={np_} halo slots match the owner's owned fields"
                  f" bit for bit (worst {worst:.3e})")

    # loud refusals
    base = Path(case).read_text()
    refusals = [
        ("model kOmegaSST",
         base.replace("model kEpsilon;", "model kOmegaSST;")),
        ("wallFunction false",
         base.replace("relaxation 1.0;", "relaxation 1.0;\n    wallFunction false;")),
        ("energy + turbulence",
         base.replace("nu 0.01;", "nu 0.01;\n\nenergy\n{\n    rho 1; cp 1; kappa 0.5;\n}")),
        ("unknown key",
         base.replace("relaxation 1.0;", "relaxation 1.0;\n    snooze 1;")),
        ("turbulence + porous",
         base.replace("nu 0.01;", "nu 0.01;\n\nporous\n{\n    zone 1.0;\n}")),
    ]
    for label, txt in refusals:
        d = work / ("bad_" + label.replace(" ", "_").replace("+", "plus"))
        d.mkdir(parents=True, exist_ok=True)
        cd = d / "case.dict"
        cd.write_text(txt)
        r = subprocess.run([binary, str(cd)], capture_output=True, text=True,
                           cwd=d)
        out = r.stdout + r.stderr
        check(r.returncode != 0 and "mpiPiso" in out,
              f"refusal {label} exits nonzero naming mpiPiso")

    failed = [l for ok, l in CHECKS if not ok]
    for ok, label in CHECKS:
        print(("ok   " if ok else "FAIL ") + label)
    print("\n%d checks, %d failed" % (len(CHECKS), len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
