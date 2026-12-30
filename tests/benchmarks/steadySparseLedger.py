#!/usr/bin/env python3
"""5.711 (K2) ledger for the default row-sparse steady Newton.

Usage:
  python3 tests/benchmarks/steadySparseLedger.py \
      <build/src/1d/apps/chflow-1d-steady> tests/benchmarks/steadySparseLedger.tsv

For each network size n, runs three dictionaries:
  * default (no solve block -> row-sparse path, no ledger line)
  * explicit `sparseNewton true;` (row-sparse path + ledger line)
  * explicit `sparseNewton false;` (dense path + ledger line)
and records wall-clock seconds, printed iterations/residual, and jacobianNnz.
The checker `verify.steadySparseNewton` asserts the three trajectories agree
bit for bit; this ledger records the scaling of assembly/solve cost.
"""
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def make_case(n, sparse):
    lines = [
        "solver\n{\n    type steadyNetwork;\n}\n",
        "fluid\n{\n    rho 850;\n    mu 0.05;\n}\n",
    ]
    nodes = ["    N0 { pressure 5.0e6; }"]
    nodes += [f"    N{i} {{ }}" for i in range(1, n + 1)]
    nodes.append(f"    N{n + 1} {{ pressure 1.0e5; }}")
    pipes = [f"    P{i} {{ from N{i}; to N{i + 1}; length 10; diameter 0.05; }}"
             for i in range(0, n + 1)]
    for i in range(10, n, 10):
        nodes.append(f"    R{i} {{ pressure 2.5e6; }}")
        pipes.append(f"    L{i} {{ from N{i}; to R{i}; length 5; diameter 0.03; }}")
    lines.append("nodes\n{\n" + "\n".join(nodes) + "\n}\n")
    lines.append("pipes\n{\n" + "\n".join(pipes) + "\n}\n")
    if sparse is not None:
        lines.append(f"solve\n{{\n    sparseNewton {'true' if sparse else 'false'};\n}}\n")
    return "\n".join(lines)


def main():
    binary, out_path = sys.argv[1], Path(sys.argv[2])
    rows = ["n\tsolver\tdeclared\twall_s\titerations\tresidual\tjacobianNnz\tdense_entries"]
    with tempfile.TemporaryDirectory(prefix="steady_sparse_ledger_") as tmp:
        work = Path(tmp)
        for n in (150, 600, 1200, 3000):
            results = {}
            for tag, sparse in (("default", None), ("sparse", True), ("dense", False)):
                case = work / f"case_{n}_{tag}.dict"
                case.write_text(make_case(n, sparse))
                t0 = time.perf_counter()
                proc = subprocess.run([binary, str(case)], capture_output=True,
                                      text=True, timeout=600)
                wall = time.perf_counter() - t0
                it = re.search(r"iterations=(\d+) residual=(\S+)", proc.stdout)
                if it is None:
                    raise RuntimeError(f"n={n} {tag} failed (rc={proc.returncode}): "
                                       f"{proc.stderr[-400:]}")
                # Large chains can hit the 100-iteration budget; that is a
                # valid measurable trajectory as long as all three agree.
                nnz = re.search(r"jacobianNnz=(\d+)", proc.stdout)
                solver = re.search(r"steady newton solver=(\S+)", proc.stdout)
                rows.append("\t".join([
                    str(n),
                    solver.group(1) if solver else ("sparse" if tag != "dense" else "dense"),
                    "no" if sparse is None else "yes",
                    f"{wall:.4f}",
                    it.group(1) if it else "-",
                    it.group(2) if it else "-",
                    nnz.group(1) if nnz else "-",
                    str(n * n),
                ]))
                results[tag] = it.groups() if it else None
            if not (results["default"] == results["sparse"] == results["dense"]):
                raise RuntimeError(f"n={n}: trajectories differ across solvers")
    out_path.write_text("\n".join(rows) + "\n")
    print("\n".join(rows))


if __name__ == "__main__":
    main()
