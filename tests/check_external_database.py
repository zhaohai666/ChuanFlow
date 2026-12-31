#!/usr/bin/env python3
"""5.722 (VALIDB): independent experimental validation database consistency.

The database lives in tests/external/ (manifest.tsv + README.md + datasets).
This checker is the guard that keeps it honest:

  A  manifest parse: header/columns exact, every row has all fields, unique
     lower-case ids, kind in {experiment, field}, delim in {csv, tsv}, every
     path exists inside the repository;
  B  dataset integrity: declared sha256 matches the committed bytes, declared
     rows matches the data-row count (header excluded), the file's column
     header matches the manifest columns in order, every data row has the
     declared field count;
  C  provenance: the dataset carries a leading comment block with an access
     route (URL / DOI / hdl / CORE / SOAR) and no synthetic/TODO placeholder
     anywhere in the file; source and license fields are non-empty;
  D  registration: the manifest's checker is a registered ctest name in
     tests/CMakeLists.txt (a dataset nobody runs is not in the database);
  E  refusals: mutated manifests (unknown kind, duplicate id, missing file,
     sha256 tamper, rows mismatch, column mismatch, unregistered checker,
     missing provenance header, placeholder word, field-count mismatch) must
     each fail with the matching message.

No synthetic data: the validator only checks the registry and the transcribed
files; every numeric anchor lives in the per-dataset checkers.

usage: check_external_database.py [repo_root]
"""
import hashlib
import re
import shutil
import sys
import tempfile
from pathlib import Path

FIELDS = ["id", "kind", "path", "rows", "columns", "delim", "checker",
          "sha256", "source", "license"]
KINDS = {"experiment", "field"}
DELIMS = {"csv": ",", "tsv": "\t"}
ACCESS_RE = re.compile(r"https?://|doi:|hdl\.handle\.net|\bCORE\b|\bSOAR\b", re.I)
PLACEHOLDER_RE = re.compile(r"synthetic|合成|\bTODO\b|\bFIXME\b", re.I)
ID_RE = re.compile(r"^[a-z0-9][a-z0-9_-]*$")
CHECKER_RE = re.compile(r"^verify\.[A-Za-z0-9_]+$")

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


def validate(manifest_text, repo_root):
    """Return (errors, records) for a manifest string against repo_root."""
    errs = []
    records = []
    for ln, line in enumerate(manifest_text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split("\t")
        if parts == FIELDS:
            continue
        if len(parts) != len(FIELDS):
            errs.append(f"manifest line {ln}: expected {len(FIELDS)} tab fields, got {len(parts)}")
            continue
        rec = dict(zip(FIELDS, parts))
        records.append((ln, rec))
    seen = set()
    out = []
    for ln, rec in records:
        tag = f"line {ln} ({rec.get('id', '?')})"
        if not ID_RE.match(rec["id"]):
            errs.append(f"{tag}: bad id (lower-case letters, digits, - _)")
        if rec["id"] in seen:
            errs.append(f"{tag}: duplicate id '{rec['id']}'")
        seen.add(rec["id"])
        if rec["kind"] not in KINDS:
            errs.append(f"{tag}: unknown kind '{rec['kind']}' (experiment|field)")
        if rec["delim"] not in DELIMS:
            errs.append(f"{tag}: unknown delim '{rec['delim']}' (csv|tsv)")
        if not rec["source"].strip() or not rec["license"].strip():
            errs.append(f"{tag}: source and license must be non-empty")
        if not CHECKER_RE.match(rec["checker"]):
            errs.append(f"{tag}: checker '{rec['checker']}' must look like verify.<name>")
        if not re.fullmatch(r"[0-9a-f]{64}", rec["sha256"]):
            errs.append(f"{tag}: sha256 must be 64 lower-case hex characters")
        if not rec["rows"].isdigit():
            errs.append(f"{tag}: rows must be a non-negative integer")
        p = Path(rec["path"])
        if p.is_absolute():
            errs.append(f"{tag}: path must be repo-relative")
            continue
        full = (repo_root / p).resolve()
        try:
            full.relative_to(repo_root.resolve())
        except ValueError:
            errs.append(f"{tag}: path escapes the repository")
            continue
        if not full.is_file():
            errs.append(f"{tag}: data file missing: {rec['path']}")
            continue
        raw = full.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        if actual_sha != rec["sha256"]:
            errs.append(f"{tag}: sha256 mismatch (file {actual_sha[:16]}.. != manifest {rec['sha256'][:16]}..)")
        text = raw.decode("utf-8", errors="replace")
        lines = text.splitlines()
        comments = [l for l in lines if l.lstrip().startswith("#")]
        if not comments:
            errs.append(f"{tag}: dataset has no provenance comment block")
        elif not any(ACCESS_RE.search(l) for l in comments):
            errs.append(f"{tag}: provenance block has no access route (URL/DOI/hdl/CORE/SOAR)")
        if any(PLACEHOLDER_RE.search(l) for l in lines):
            errs.append(f"{tag}: synthetic/TODO placeholder word in dataset")
        data = [l for l in lines if l.strip() and not l.lstrip().startswith("#")]
        cols = rec["columns"].split(",")
        if not data:
            errs.append(f"{tag}: dataset has no header row")
            continue
        sep = DELIMS[rec["delim"]]
        header = [c.strip() for c in data[0].split(sep)]
        if header != cols:
            errs.append(f"{tag}: column mismatch (file {header} != manifest {cols})")
        rows = data[1:]
        if rec["rows"].isdigit() and len(rows) != int(rec["rows"]):
            errs.append(f"{tag}: row count mismatch (file {len(rows)} != manifest {rec['rows']})")
        for i, row in enumerate(rows, 2):
            if len(row.split(sep)) != len(cols):
                errs.append(f"{tag}: data row {i} has {len(row.split(sep))} fields, expected {len(cols)}")
                break
        out.append(rec)

    cmake = repo_root / "tests" / "CMakeLists.txt"
    cmake_text = cmake.read_text() if cmake.is_file() else ""
    for rec in out:
        if not re.search(r"\bNAME\s+" + re.escape(rec["checker"]) + r"\b", cmake_text):
            errs.append(f"({rec['id']}): checker '{rec['checker']}' is not registered in tests/CMakeLists.txt")
    return errs, out


def main():
    repo = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
    manifest = repo / "tests" / "external" / "manifest.tsv"
    text = manifest.read_text(encoding="utf-8-sig")

    errs, records = validate(text, repo)
    ok("manifest validates clean", not errs, "; ".join(errs))
    ids = [r["id"] for r in records]
    ok("database holds at least the two historical datasets",
       {"nikuradse1933", "wasp1994-10bar"} <= set(ids), str(ids))
    ok("every kind is declared", all(r["kind"] in KINDS for r in records))
    ok("README.md exists beside the manifest",
       (repo / "tests" / "external" / "README.md").is_file())

    # -- E: refusals on mutated manifests --------------------------------
    def mutate(mut):
        lines = text.splitlines()
        for i, l in enumerate(lines):
            if l.startswith("nikuradse1933\t"):
                lines[i] = mut(l)
                break
        else:
            raise SystemExit("nikuradse1933 row not found")
        return "\n".join(lines) + "\n"

    def expect(name, mut, needle):
        e, _ = validate(mutate(mut), repo)
        ok(f"E: {name} is refused", any(needle in x for x in e),
           f"errors={e[:2]}")

    def with_field(idx, value):
        def f(l):
            parts = l.split("\t")
            parts[idx] = value
            return "\t".join(parts)
        return f

    expect("unknown kind", with_field(1, "simulated"), "unknown kind")
    expect("duplicate id", lambda l: l + "\n" + l, "duplicate id")
    expect("missing file", with_field(2, "tests/external/absent.csv"), "data file missing")
    expect("sha256 tamper", with_field(7, "0" * 64), "sha256 mismatch")
    expect("row count mismatch", with_field(3, "361"), "row count mismatch")
    expect("column mismatch", with_field(4, "r_k,log_Re"), "column mismatch")
    expect("unregistered checker", with_field(6, "verify.notRegistered"), "not registered")
    expect("empty source", with_field(8, ""), "source and license must be non-empty")
    expect("field count", lambda l: "\t".join(l.split("\t")[:-1]), "tab fields")

    # dataset-level refusals need a temp file inside the repo
    tmp = Path(tempfile.mkdtemp(prefix="_extdb_tmp_", dir=str(repo / "tests")))
    try:
        bad = tmp / "bare.csv"
        bad.write_text("a,b\n1,2\n")
        rel = bad.relative_to(repo).as_posix()
        sha = hashlib.sha256(bad.read_bytes()).hexdigest()
        base_row = text.splitlines()
        proto = [l for l in base_row if l.startswith("nikuradse1933\t")][0]

        def manifest_with(path, rows, cols, digest):
            r = "\t".join([proto.split("\t")[0], "experiment", path, str(rows), cols,
                           "csv", proto.split("\t")[6], digest, "src", "lic"])
            hdr = [l for l in base_row if l.startswith("id\t")][0]
            return hdr + "\n" + r + "\n"

        e, _ = validate(manifest_with(rel, 1, "a,b", sha), repo)
        ok("E: dataset without provenance block is refused",
           any("no provenance comment block" in x for x in e), str(e[:2]))
        bad2 = tmp / "synthetic.csv"
        bad2.write_text("# source https://example.org synthetic data\na,b\n1,2\n")
        rel2 = bad2.relative_to(repo).as_posix()
        sha2 = hashlib.sha256(bad2.read_bytes()).hexdigest()
        e, _ = validate(manifest_with(rel2, 1, "a,b", sha2), repo)
        ok("E: placeholder word (synthetic) is refused",
           any("placeholder" in x for x in e), str(e[:2]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    print(f"\n{checks - len(fails)}/{checks} checks passed")
    if fails:
        print("FAILURES:")
        for f in fails:
            print("  -", f)
        sys.exit(1)


if __name__ == "__main__":
    main()
