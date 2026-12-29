#!/usr/bin/env python3
"""5.676 (K6) regression: checkpoint / restart on the 3D PISO transient solver.

For three representative PISO cases (plain incompressible, RANS turbulence,
energy equation) the checker builds, from the repository cases, a continuous
run and a split run that checkpoints at step 100 and restarts into the same
endTime. The two runs must agree on every physical output line (profile,
pressure range, energy, turbulence wall report, final step summary); only the
bookkeeping lines (checkpoint wrote/restarted and the per-run quadratic-step
counters) are dropped before the comparison.

Also checked:
  * the checkpoint files are written where the prefix says and carry the
    expected arrays (U/p/phi; + k/dissipation/nut for turbulence; + T for
    energy) and the CFCHECKPOINT 1 header;
  * malformed/unsupported declarations are refused loudly: unknown key,
    `every` without prefix, empty block, non-integer every, a ddt scheme
    mismatch against the saved file and a mesh-size mismatch.

usage: check_piso_checkpoint.py <chflow-piso-foam> <cases-dir>
"""
import subprocess
import sys
import tempfile
from pathlib import Path

failures = []


def check(cond, msg):
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        failures.append(msg)


def run(binary, case, cwd):
    return subprocess.run([str(binary), str(case)], cwd=str(cwd),
                          capture_output=True, text=True, timeout=300)


def physical(out):
    keep = []
    for line in out.splitlines():
        if ("checkpoint" in line or "restarted" in line
                or "time scheme" in line):
            continue
        keep.append(line)
    return "\n".join(keep)


def main():
    binary, cases = Path(sys.argv[1]), Path(sys.argv[2])
    with tempfile.TemporaryDirectory(prefix="piso_ckpt_") as tmp:
        work = Path(tmp)

        def base(name, reps):
            s = (cases / name / "case.dict").read_text()
            for a, b in reps:
                if a not in s:
                    raise SystemExit(f"{name}: pattern not found: {a!r}")
                s = s.replace(a, b)
            return s

        splits = []
        # 1. plain incompressible (startedChannel): 200 steps, checkpoint 100
        c1 = base("startedChannel",
                  [("endTime     12;", "endTime     0.4;"),
                   ("reportEvery 100;", "reportEvery 100000;")])
        splits.append(("plain", c1, "endTime     0.204;", "cp", {"U", "p", "phi"}))
        # 2. RANS turbulence (turbulentChannel): 102 steps, checkpoint 100
        c2 = base("turbulentChannel",
                  [("endTime       8;", "endTime       0.408;"),
                   ("reportEvery   250;", "reportEvery   100000;")])
        splits.append(("turb", c2, None, "tcp", {"U", "p", "phi", "k", "dissipation", "nut"}))
        # 3. energy equation (energyDecay): 200 steps, checkpoint 100
        c3 = base("energyDecay",
                  [("endTime     0.2;", "endTime     0.2;"),
                   ("reportEvery 50;", "reportEvery 100000;")])
        splits.append(("energy", c3, "endTime     0.104;", "ecp", {"U", "p", "phi", "T"}))

        for tag, fulltext, part1_end, prefix, expected_arrays in splits:
            d = work / tag
            d.mkdir()
            full = d / "full.dict"
            full.write_text(fulltext)
            if part1_end is None:
                part1_text = fulltext  # checkpoint fires at step 100, run goes on to 102
            else:
                part1_text = fulltext.replace("endTime     0.4;", part1_end)
            part1 = d / "part1.dict"
            part1.write_text(part1_text + f'\ncheckpoint {{ prefix "{prefix}"; every 100; }}\n')
            rfull = run(binary, full, d)
            rpart1 = run(binary, part1, d)
            check(rfull.returncode == 0 and rpart1.returncode == 0,
                  f"{tag}: full run rc={rfull.returncode}, part1 rc={rpart1.returncode}")
            chks = sorted(d.glob(f"{prefix}_*.chk"))
            chk100 = d / f"{prefix}_000100.chk"
            check(chk100.exists(), f"{tag}: checkpoint {chk100.name} written at step 100")
            if not chk100.exists():
                continue
            text = chk100.read_text()
            check(text.startswith("CFCHECKPOINT 1\n"), f"{tag}: CFCHECKPOINT 1 header")
            for arr in sorted(expected_arrays):
                kind = "vector" if arr == "U" else "scalar"
                check(f"\n{kind} {arr} " in ("\n" + text),
                      f"{tag}: checkpoint carries {kind} {arr}")
            part2 = d / "part2.dict"
            part2.write_text(fulltext + f'\ncheckpoint {{ restartFrom "{chk100.name}"; }}\n')
            rpart2 = run(binary, part2, d)
            check(rpart2.returncode == 0, f"{tag}: restart run rc={rpart2.returncode}")
            out2 = rpart2.stdout + rpart2.stderr
            phys_full = physical(rfull.stdout + rfull.stderr)
            phys_rest = physical(out2)
            same = phys_full == phys_rest
            if not same:
                fl = phys_full.splitlines()
                rl = phys_rest.splitlines()
                for i, (a, b) in enumerate(zip(fl, rl)):
                    if a != b:
                        print(f"    first diff line {i}: {a!r} vs {b!r}")
                        break
            check(same, f"{tag}: restarted run matches continuous run on every physical line")

        # ---------------- refusals ------------------------------------------
        bad_dir = work / "bad"
        bad_dir.mkdir()
        base_case = base("startedChannel",
                         [("endTime     12;", "endTime     0.01;")])
        chk = work / "plain" / "cp_000100.chk"
        checks = [
            ("unknown key", base_case + '\ncheckpoint { prefix "x"; bogus 1; }\n',
             "unknown key"),
            ("every without prefix", base_case + '\ncheckpoint { every 5; }\n',
             "every requires prefix"),
            ("empty block", base_case + '\ncheckpoint { }\n',
             "needs prefix or restartFrom"),
            ("non-integer every", base_case + '\ncheckpoint { prefix "x"; every 1.5; }\n',
             "positive integer"),
            ("ddt mismatch",
             base_case.replace("ddt       Euler;", "ddt       backward;")
             + f'\ncheckpoint {{ restartFrom "{chk}"; }}\n',
             "ddt scheme mismatch"),
            ("mesh mismatch",
             base_case.replace("cells (10 20 1);", "cells (8 20 1);")
             + f'\ncheckpoint {{ restartFrom "{chk}"; }}\n',
             "mesh mismatch"),
        ]
        for what, text, needle in checks:
            p = bad_dir / "case.dict"
            p.write_text(text)
            r = run(binary, p, bad_dir)
            out = r.stdout + r.stderr
            ok = r.returncode != 0 and needle in out
            check(ok, f"refusal [{what}]: rc={r.returncode}, expects {needle!r}"
                      + ("" if ok else f" got: {out.strip().splitlines()[-1:]}"))
        if skips := [c.name for c in bad_dir.glob("*.chk")]:
            print("  note: stray checkpoints", skips)

    if failures:
        print(f"FAILED ({len(failures)}): " + "; ".join(failures))
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
