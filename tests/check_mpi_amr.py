#!/usr/bin/env python3
"""5.672 independent regression for the distributed AMR (P2 / P1-16).

chflow-3d-mpi-amr runs the same box case (8x8x8 uniform block on [0,1]^3,
polyAmr box selecting the x <= 0.5 half: 256 of 512 cells) at np = 1, 2, 4.
What is genuinely distributed in the app: the owned-cell marking and the
work weight (a marked hexahedron costs 24 children -> weight 24, an unmarked
cell 1), the global Allgatherv of weights, the deterministic LPT greedy
assignment (heaviest first -> lightest rank, ties to the lowest rank), the
migration itself (MPI_Alltoallv of global cell ids) and the per-rank weight /
mark bookkeeping. The conforming refine operator (PolyhedralAmr::refine) is
run once on rank 0 on the assembled selection and the refined mesh is then
re-decomposed and re-distributed by MPI_Send/Recv so each rank aggregates its
partition's cell volumes locally before a final sum to root. That boundary is
declared here, not hidden: "partitioned aggregation" is distributed, the
refine operator is not.

Checks, nothing taken from the app's own summary:
  * np = 1: movedOut = movedIn = 0, imbalance 1 before and after, per-rank
    weight==totalWeight, refined block equals the serial reference
    (chflow-3d-poly-amr on the same dict) to 1e-9;
  * np = 2 / 4: imbalanceBefore = 24 (rank 0 owns all 256 selected cells,
    weight 6144 vs 256), imbalanceAfter <= 1.05, sum movedOut == sum movedIn
    > 0, sum ownedBefore == coarseCells, weightBefore/After == totalWeight /
    weightAfterAll (conservation), sum markedAfter == selected, per-rank
    ownedAfter == ownedBefore - movedOut + movedIn;
  * refined block (newCells/newPoints/newFaces/internalFaces/boundaryFaces/
    volume/volumeError/boundaryArea/minVolume) equal to the serial reference;
  * distributedAggregate refinedCells == serial newCells, |sum - serialVolume|
    <= 1e-9, and sum of per-rank partition volumes == sum;
  * a second case with `polyAmr { all true; }` (all 512 marked, uniform weight
    24): imbalanceBefore == imbalanceAfter == 1, movedOut == 0 at np = 2 (the
    app skips the greedy when all weights are equal, since it could only
    relabel owners);
  * refusals: np > nCells (5 ranks on a 2x2x1 mesh), a dropped polyAmr block,
    a box selecting nothing, and an unknown polyAmr key.

usage: check_mpi_amr.py <binary> <mpiexec> <serial-binary>
"""
import os
import re
import subprocess
import sys
import tempfile

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
nchecks = 0


def check(cond, msg):
    global nchecks
    nchecks += 1
    if not cond:
        fails.append(msg)


BINARY = os.path.abspath(sys.argv[1])
MPIEXEC = os.path.abspath(sys.argv[2])
SERIAL = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else ""
ENV = dict(os.environ, OMPI_MCA_rmaps_base_oversubscribe="1")


def run(cmd, cwd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, cwd=cwd,
                              timeout=300, env=ENV)
    except subprocess.TimeoutExpired:
        return None


def run_mpi(np, case_path, cwd):
    r = run([MPIEXEC, "-np", str(np), BINARY, case_path], cwd)
    return r


def fields(out, tag):
    return [dict((k, float(v) if re.match(r"^[-+0-9.eE]+$", v) else v)
                 for k, v in re.findall(r"(\w+) (" + NUM + r"|\S+)", m.group(1)))
            for m in re.finditer(tag + r" (.*)", out)]


def parse_run(out):
    """Return the app's printed bookkeeping as plain dicts."""
    ranks = {}
    for m in re.finditer(
            r"MPI_AMR rank (\d+): ownedBefore (\d+) marked (\d+) weightBefore ("
            + NUM + r") movedOut (\d+) movedIn (\d+) ownedAfter (\d+) markedAfter (\d+) weightAfter ("
            + NUM + r")", out):
        ranks[int(m.group(1))] = {
            "ownedBefore": int(m.group(2)), "marked": int(m.group(3)),
            "weightBefore": float(m.group(4)), "movedOut": int(m.group(5)),
            "movedIn": int(m.group(6)), "ownedAfter": int(m.group(7)),
            "markedAfter": int(m.group(8)), "weightAfter": float(m.group(9))}
    one = lambda pat: (lambda m: {k: (float(v) if re.match(NUM + "$", v) else v)
                                  for k, v in re.findall(r"(\w+) (" + NUM + r"|\S+)", m.group(1))})(
        re.search(pat, out))
    summary = one(r"MPI_AMR summary (.*)")
    refined = one(r"MPI_AMR refined (.*)")
    agg = one(r"MPI_AMR distributedAggregate (.*)")
    parts = {}
    for m in re.finditer(r"MPI_AMR partition rank (\d+): refinedOwned (\d+) volume (" + NUM + r")", out):
        parts[int(m.group(1))] = (int(m.group(2)), float(m.group(3)))
    return ranks, summary, refined, agg, parts


def parse_serial(out):
    m = re.search(r"POLY_AMR (.*)", out)
    if not m:
        return None
    d = {}
    for tok in m.group(1).split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = float(v) if re.match(NUM + "$", v) else v
    return d


CASE = """block
{
    min (0 0 0);
    max (1 1 1);
    cells (8 8 8);
    xmin { name west; type wall; }
    xmax { name east; type wall; }
    ymin { name south; type wall; }
    ymax { name north; type wall; }
    zmin { name bottom; type wall; }
    zmax { name top; type wall; }
}
polyAmr { box (0 0 0 0.5 1 1); }
"""

# app refined key -> serial chflow-3d-poly-amr key
REF_KEYS = {"newCells": "newCells", "newPoints": "points", "newFaces": "faces",
            "internalFaces": "internalFaces", "boundaryFaces": "boundaryFaces",
            "volume": "newVolume", "volumeError": "volumeError",
            "boundaryArea": "newBoundaryArea", "minVolume": "minVolume"}


def main():
    td = tempfile.mkdtemp(prefix="chflow_mpi_amr_")
    case = os.path.join(td, "case.dict")
    with open(case, "w") as f:
        f.write(CASE)

    # serial reference
    check(bool(SERIAL), "serial reference binary not given")
    sref = None
    if SERIAL:
        sr = run([SERIAL, case], td)
        check(sr is not None and sr.returncode == 0,
              "serial poly-amr failed: %s" % (sr.stderr[-300:] if sr else "timeout"))
        if sr:
            sref = parse_serial(sr.stdout + sr.stderr)
        check(sref is not None and sref.get("originalCells") == 512 and sref.get("selected") == 256,
              "serial reference must report 512 coarse / 256 selected cells")
    if sref:
        check(sref.get("newCells") == 6400 and sref.get("conforming") == 1,
              "serial reference: expected 6400 refined cells (256*(24-1)+512), got %s" % sref.get("newCells"))

    base = None
    for np in (1, 2, 4):
        r = run_mpi(np, case, td)
        check(r is not None and r.returncode == 0,
              "np=%d failed: %s" % (np, (r.stderr[-400:] if r else "timeout")))
        if r is None:
            continue
        out = r.stdout + r.stderr
        ranks, summary, refined, agg, parts = parse_run(out)
        check(len(ranks) == np, "np=%d: expected %d per-rank lines, got %d" % (np, np, len(ranks)))
        check(summary is not None and refined is not None and agg is not None,
              "np=%d: missing summary/refined/distributedAggregate line" % np)
        if summary is None or refined is None or agg is None or len(ranks) != np:
            continue
        check(summary.get("np") == np, "np=%d: summary np field %s" % (np, summary.get("np")))
        check(summary.get("coarseCells") == 512 and summary.get("selected") == 256,
              "np=%d: coarse/selected %s/%s" % (np, summary.get("coarseCells"), summary.get("selected")))
        check(summary.get("weightConserved") == 1, "np=%d: weight not conserved" % np)
        check(int(summary.get("markedAfterTotal", -1)) == 256,
              "np=%d: sum markedAfter %s != 256" % (np, summary.get("markedAfterTotal")))
        check(abs(float(summary.get("totalWeight", 0)) - 6400) < 1e-9,
              "np=%d: totalWeight %s != 256*24+256" % (np, summary.get("totalWeight")))
        check(abs(float(summary.get("weightAfterAll", 0)) - 6400) < 1e-9,
              "np=%d: weightAfterAll %s != 6400" % (np, summary.get("weightAfterAll")))
        # per-rank bookkeeping identities
        so = si = sob = soa = sma = 0
        swb = swa = 0.0
        for d in range(np):
            x = ranks[d]
            check(x["ownedAfter"] == x["ownedBefore"] - x["movedOut"] + x["movedIn"],
                  "np=%d rank %d: ownedAfter %d != %d-%d+%d" % (np, d, x["ownedAfter"], x["ownedBefore"], x["movedOut"], x["movedIn"]))
            check(x["movedOut"] >= 0 and x["movedIn"] >= 0, "np=%d rank %d: negative moved" % (np, d))
            so += x["ownedBefore"]; si += x["movedOut"]; sob += x["movedIn"]; soa += x["ownedAfter"]
            sma += x["markedAfter"]; swb += x["weightBefore"]; swa += x["weightAfter"]
        check(so == 512 and soa == 512, "np=%d: owned sum %d/%d != 512" % (np, so, soa))
        check(si == sob, "np=%d: sent %d != received %d" % (np, si, sob))
        check(si == int(summary.get("movedOut", -1)) and sob == int(summary.get("movedIn", -1)),
              "np=%d: summary moved totals disagree with per-rank sums" % np)
        check(sma == 256, "np=%d: sum markedAfter %d != 256" % (np, sma))
        check(abs(swb - 6400) < 1e-9 and abs(swa - 6400) < 1e-9,
              "np=%d: per-rank weights sum %s/%s != 6400" % (np, swb, swa))
        if np == 1:
            check(si == 0 and sob == 0, "np=1: nothing may move (got %d/%d)" % (si, sob))
            check(abs(float(summary.get("imbalBefore", 0)) - 1) < 1e-9
                  and abs(float(summary.get("imbalAfter", 0)) - 1) < 1e-9,
                  "np=1: imbalance must be 1 before and after")
            check(ranks[0]["weightAfter"] == 6400 and ranks[0]["ownedAfter"] == 512,
                  "np=1: single rank must keep all cells/weight")
        else:
            ib = float(summary.get("imbalBefore", 0)); ia = float(summary.get("imbalAfter", 0))
            check(ib >= 1.5, "np=%d: imbalanceBefore %s must mirror the skewed marking (24)" % (np, ib))
            check(ia <= 1.05, "np=%d: imbalanceAfter %s > 1.05" % (np, ia))
            check(si > 0 and sob > 0, "np=%d: migration must actually move cells" % np)
            # every rank keeps its count at np=2/4 here (256/128 cells and
            # 6400 total weight split evenly), and no rank keeps weight 0
            for d in range(np):
                check(abs(ranks[d]["weightAfter"] - 6400.0 / np) < 1e-9,
                      "np=%d rank %d: weightAfter %s != 6400/%d" % (np, d, ranks[d]["weightAfter"], np))
                check(ranks[d]["ownedAfter"] == 512 // np,
                      "np=%d rank %d: ownedAfter %d != %d" % (np, d, ranks[d]["ownedAfter"], 512 // np))
        # refined block vs serial reference and vs own earlier np
        if sref:
            for k, sk in REF_KEYS.items():
                check(k in refined, "np=%d: refined line missing %s" % (np, k))
                if k in refined:
                    tol = 1e-9 * max(1.0, abs(sref[sk]))
                    check(abs(refined[k] - sref[sk]) <= tol,
                          "np=%d: refined %s %s != serial %s" % (np, k, refined[k], sref[sk]))
        if base is None:
            base = refined
        else:
            for k in REF_KEYS:
                check(refined.get(k) == base.get(k),
                      "np=%d: refined %s differs from np=1 run (%s vs %s)" % (np, k, refined.get(k), base.get(k)))
        # partitioned aggregation
        ser_vol = sref["newVolume"] if sref else refined["volume"]
        check(int(agg.get("refinedCells", -1)) == int(sref["newCells"] if sref else refined["newCells"]),
              "np=%d: distributed refinedCells %s != %s" % (np, agg.get("refinedCells"), sref["newCells"] if sref else "?"))
        check(abs(float(agg.get("serialVolume", 0)) - ser_vol) < 1e-9,
              "np=%d: distributed serialVolume %s != %s" % (np, agg.get("serialVolume"), ser_vol))
        check(abs(float(agg.get("sum", 0)) - float(agg.get("serialVolume", 0))) <= 1e-9,
              "np=%d: partition sum %s != serial volume %s" % (np, agg.get("sum"), agg.get("serialVolume")))
        check(abs(float(agg.get("partitionError", 1)) - abs(float(agg.get("sum", 0)) - float(agg.get("serialVolume", 0)))) <= 1e-12,
              "np=%d: reported partitionError inconsistent" % np)
        check(len(parts) == np, "np=%d: expected %d partition lines, got %d" % (np, np, len(parts)))
        if len(parts) == np:
            check(sum(c for c, _ in parts.values()) == int(agg.get("refinedCells", -2)),
                  "np=%d: sum of partition cell counts %d != refinedCells %s" % (np, sum(c for c, _ in parts.values()), agg.get("refinedCells")))
            check(abs(sum(v for _, v in parts.values()) - float(agg.get("sum", 0))) <= 1e-12,
                  "np=%d: sum of partition volumes != distributed sum" % np)
            for d in range(np):
                check(parts[d][0] > 0, "np=%d: partition %d empty" % (np, d))

    # ---- `all true`: uniform weight, nothing to migrate ------------------
    all_case = os.path.join(td, "all.dict")
    with open(all_case, "w") as f:
        f.write("""block
{
    min (0 0 0);
    max (1 1 1);
    cells (8 8 8);
}
polyAmr { all true; }
""")
    r = run_mpi(2, all_case, td)
    check(r is not None and r.returncode == 0, "all-true np=2 failed: %s" % (r.stderr[-300:] if r else "timeout"))
    if r:
        ranks, summary, refined, agg, parts = parse_run(r.stdout + r.stderr)
        check(summary is not None and summary.get("selected") == 512, "all-true: selected != 512")
        if summary is not None:
            check(int(summary.get("movedOut", -1)) == 0 and int(summary.get("imbalBefore", 0)) == 1
                  and int(summary.get("imbalAfter", 0)) == 1,
                  "all-true: uniform weights must not trigger migration (got moved %s, imbal %s/%s)"
                  % (summary.get("movedOut"), summary.get("imbalBefore"), summary.get("imbalAfter")))
            check(int(summary.get("totalWeight", 0)) == 512 * 24,
                  "all-true: totalWeight %s != 512*24" % summary.get("totalWeight"))
            # every marked hexahedron becomes 24 tetrahedra
            check(refined.get("newCells") == 512 * 24,
                  "all-true: expected 512*24 refined cells, got %s" % refined.get("newCells"))

    # ---- refusals --------------------------------------------------------
    small = os.path.join(td, "small.dict")
    with open(small, "w") as f:
        f.write("""block
{
    min (0 0 0);
    max (1 1 1);
    cells (2 2 1);
}
polyAmr { all true; }
""")
    # 4 cells, 5 ranks: fits this host's slot count (6) and exceeds the mesh
    r = run_mpi(5, small, td)
    check(r is not None and r.returncode != 0,
          "refusal: 5 ranks on 4 cells must fail loudly")
    if r:
        check("mpiAmr" in (r.stdout + r.stderr), "refusal (np>nCells): missing mpiAmr message")

    def refuse(name, text, np=2):
        p = os.path.join(td, name)
        with open(p, "w") as f:
            f.write(text)
        r = run_mpi(np, p, td)
        ok = r is not None and r.returncode != 0
        check(ok, "refusal %s must fail loudly (rc=%s)" % (name, None if r is None else r.returncode))
        if ok:
            check("mpiAmr" in (r.stdout + r.stderr), "refusal %s: missing mpiAmr message" % name)

    refuse("noblock.dict", "polyAmr { all true; }\n")
    refuse("noamr.dict", "block { min (0 0 0); max (1 1 1); cells (4 4 4); }\n")
    refuse("emptybox.dict",
           "block { min (0 0 0); max (1 1 1); cells (4 4 4); }\npolyAmr { box (2 2 2 3 3 3); }\n")
    refuse("unknown.dict",
           "block { min (0 0 0); max (1 1 1); cells (4 4 4); }\npolyAmr { bogus 1; }\n")

    print("check_mpi_amr: %d checks, %d failures" % (nchecks, len(fails)))
    for f in fails:
        print("  FAIL:", f)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())