#!/usr/bin/env python3
"""5.674 (K2) independent regression for the 1D sparse steady Newton.

The gap: the steady network pressure Newton always built a dense N x N
Jacobian and solved it with dense partial-pivoting Gauss elimination
(DenseSolve.h), i.e. O(N^2) memory and O(N^3) work per Newton step.  The
opt-in path `solve { sparseNewton true; }` keeps the exact same assembly and
elimination order but stores rows as ordered maps (SparseSolve.h) and
eliminates only nonzeros, creating fill on demand.

What is checked here, computed independently from the dictionary the checker
itself writes (nothing is read back from the binary's own summary except the
published residual / iteration / nnz fields that are the thing under test):

  1. A chain of `n = 150` free nodes between two fixed-pressure nodes plus a
     lateral fixed-pressure stub every 10 nodes (166 nodes, 165 pipes):
       * default run (sparse is now the DEFAULT linear path, 5.711), explicit
         sparse run and explicit dense run all print the SAME iteration count
         and the SAME relative residual string, and their full stdout is
         byte-for-byte identical once the sparse-only ledger line is removed
         (so every node pressure and pipe flow agrees to the last printed
         digit); the default run prints NO ledger line, preserving byte-for-
         byte compatibility with every case that does not mention the key;
       * the sparse ledger line exists and reports `solver=sparse` with
         `jacobianNnz == 448`, which is the structural count the checker
         derives itself: n diagonal entries + 2*(n-1) chain off-diagonals; the
         lateral stubs end on fixed-pressure nodes and add diagonal only.
  2. A larger chain (`n = 1200`): the sparse ledger reports
     `2*n <= jacobianNnz <= 5*n` (measured 3594) while a dense matrix of the
     same size has n^2 = 1,440,000 entries -- the sparse storage is at least
     100x smaller.  The run's stdout (minus the ledger line) is identical to
     the dense run on the same dictionary, including the non-converged final
     residual string when the 100-iteration budget runs out.
  3. Malformed input: `solve { sparseNewton maybe; }` is refused loudly with
     "is not boolean" and a non-zero exit status.

usage: check_sparse_newton.py <chflow-1d-steady>
"""
import re
import subprocess
import sys
import tempfile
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


def run(binary, text, workdir, tag):
    case = workdir / f"{tag}.dict"
    case.write_text(text)
    proc = subprocess.run([binary, str(case)], capture_output=True, text=True,
                          timeout=300)
    return proc


def split_ledger(out):
    kept, ledger = [], []
    for line in out.splitlines(True):
        if "steady newton solver=" in line:
            ledger.append(line.strip())
        else:
            kept.append(line)
    return "".join(kept), ledger


def main():
    binary = sys.argv[1]
    failures = []

    def check(cond, msg):
        print(("  ok   " if cond else "  FAIL ") + msg)
        if not cond:
            failures.append(msg)

    with tempfile.TemporaryDirectory(prefix="sparse_newton_") as tmp:
        work = Path(tmp)

        # --- 1. n = 150: byte-identical trajectory, structural nnz ---------
        n = 150
        p0 = run(binary, make_case(n, None), work, "default150")
        pd = run(binary, make_case(n, False), work, "dense150")
        ps = run(binary, make_case(n, True), work, "sparse150")
        check(p0.returncode == 0, f"default150 exit {p0.returncode}")
        check(pd.returncode == 0, f"dense150 exit {pd.returncode}")
        check(ps.returncode == 0, f"sparse150 exit {ps.returncode}")
        default_body, default_ledger = split_ledger(p0.stdout)
        dense_body, dense_ledger = split_ledger(pd.stdout)
        sparse_body, sparse_ledger = split_ledger(ps.stdout)
        check(default_ledger == [],
              "undeclared default prints no ledger line (byte-identical output)")
        check(len(dense_ledger) == 1 and "solver=dense" in dense_ledger[0],
              f"explicit dense run prints solver=dense ledger: {dense_ledger}")
        check(len(sparse_ledger) == 1,
              f"sparse run prints exactly one ledger line: {sparse_ledger}")
        check(default_body == dense_body == sparse_body,
              "default, dense and sparse stdout identical after dropping ledger")
        m_def = re.search(r"solver=(\S+) jacobianNnz=(\d+)",
                          sparse_ledger[0] if sparse_ledger else "")
        check(m_def is not None and m_def.group(1) == "sparse",
              "ledger reports solver=sparse")
        it_d = re.search(r"iterations=(\d+) residual=(\S+)", dense_body)
        it_s = re.search(r"iterations=(\d+) residual=(\S+)", sparse_body)
        check(it_d and it_s and it_d.groups() == it_s.groups(),
              f"same iterations/residual: {it_d and it_d.groups()} vs "
              f"{it_s and it_s.groups()}")
        expected_nnz = n + 2 * (n - 1)
        m = re.search(r"solver=sparse jacobianNnz=(\d+)", sparse_ledger[0] if sparse_ledger else "")
        check(m is not None and int(m.group(1)) == expected_nnz,
              f"jacobianNnz == {expected_nnz} (structural: n + 2(n-1)); got "
              f"{m.group(1) if m else None}")
        check("(converged)" in sparse_body,
              "n=150 case converged (a non-converged twin would not exercise "
              "the converged polish step)")

        # --- 2. n = 1200: sparsity ratio vs dense storage -------------------
        n2 = 1200
        big_default = run(binary, make_case(n2, None), work, "default1200")
        big_dense = run(binary, make_case(n2, False), work, "dense1200")
        big_sparse = run(binary, make_case(n2, True), work, "sparse1200")
        b0_body, b0_ledger = split_ledger(big_default.stdout)
        bd_body, bd_ledger = split_ledger(big_dense.stdout)
        bs_body, bs_ledger = split_ledger(big_sparse.stdout)
        check(b0_ledger == [] and len(bd_ledger) == 1
              and "solver=dense" in bd_ledger[0],
              "n=1200 default no ledger, explicit dense solver=dense ledger")
        check(b0_body == bd_body == bs_body,
              "n=1200 default, dense and sparse stdout identical after dropping ledger")
        m2 = re.search(r"jacobianNnz=(\d+)", bs_ledger[0] if bs_ledger else "")
        nnz2 = int(m2.group(1)) if m2 else -1
        check(2 * n2 <= nnz2 <= 5 * n2,
              f"n=1200 jacobianNnz {nnz2} within [2n, 5n] = [{2*n2}, {5*n2}]")
        check(n2 * n2 >= 100 * nnz2,
              f"dense full matrix ({n2*n2} entries) >= 100x sparse nnz ({nnz2})")

        # --- 3. malformed opt-in is refused loudly --------------------------
        bad = run(binary, make_case(10, False)
                  + "\nsolve\n{\n    sparseNewton maybe;\n}\n", work, "bad")
        check(bad.returncode != 0, "sparseNewton maybe -> non-zero exit")
        check("is not boolean" in bad.stderr or "is not boolean" in bad.stdout,
              "sparseNewton maybe -> loud 'is not boolean' refusal")

    if failures:
        print(f"FAILED ({len(failures)}): " + "; ".join(failures))
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
