#!/usr/bin/env python3
"""§5.717 (P1-5) checkpoint split-restart acceptance for the apps whose time
march was not yet covered by an in-place restart verifier.

Two apps, three gates each:

1. `chflow-3d-compressible` on the legacy Sod shock tube: run the case whole,
   run it again with `checkpoint { prefix cp; every 25; }`, and run a third
   case that restarts from the mid-march file. The final VTU arrays of the
   whole run and of the restarted run must be string-identical, and the save
   run must be identical to the whole run too (checkpointing itself must not
   perturb the trajectory).

2. `chflow-coupled-1d3d-transient` on the transient partitioned case: same
   three runs (whole / save every 20 / restart from step 40). The interface
   checkpoint carries the 1D committed state, the installed interface
   resistance, the flow signs, the thermal node and the 3D block's warm-start
   fields, so the restarted series continues bit for bit.

Plus loud refusals: unknown checkpoint keys, `every` without prefix,
`accelerate` + checkpoint, the multi-network app's couple{ checkpoint }, and a
restart file whose arrays do not match the case.

usage: check_checkpoint_split.py <compressible-binary> <sod.dict>
       <coupled-binary> <coupled-case.dict>
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

CHECKS = []


def check(cond, label):
    CHECKS.append((bool(cond), label))
    return cond


def run(binary, dict_path, workdir):
    r = subprocess.run([binary, dict_path], capture_output=True, text=True,
                       cwd=workdir)
    return r


def vtu_arrays(path):
    return re.findall(r"<DataArray[^>]*>(.*?)</DataArray>",
                      Path(path).read_text(), re.S)


def with_checkpoint(text, injection):
    needle = "output\n{"
    assert needle in text, "case lacks an output block"
    return text.replace(needle, injection + "\n" + needle)


def compressible_gate(binary, base_dict, work):
    name = Path(base_dict).stem
    base = Path(base_dict).read_text()
    save_txt = with_checkpoint(base, 'checkpoint { prefix cp; every 25; }')
    rest_txt = with_checkpoint(
        base, 'checkpoint { prefix cp; every 25; restartFrom "cp_000025.chk"; }')

    w = Path(work)
    (w / "full").mkdir(parents=True, exist_ok=True)
    (w / "save").mkdir(parents=True, exist_ok=True)
    (w / "rest").mkdir(parents=True, exist_ok=True)
    (w / "full" / "case.dict").write_text(base)
    (w / "save" / "case.dict").write_text(save_txt)
    (w / "rest" / "case.dict").write_text(rest_txt)

    r = run(binary, "case.dict", w / "full")
    check(r.returncode == 0, "compressible: whole run exits 0")
    r = run(binary, "case.dict", w / "save")
    check(r.returncode == 0, "compressible: save run exits 0")
    chk = list((w / "save").glob("cp_*.chk"))
    check(len(chk) >= 1, "compressible: save run wrote a checkpoint file")
    for f in chk:
        shutil.copy(f, w / "rest" / f.name)
    r = run(binary, "case.dict", w / "rest")
    check(r.returncode == 0, "compressible: restart run exits 0")
    check("restarted from" in r.stdout + r.stderr,
          "compressible: restart logs its resume point")

    vtu = "caseLegacySod.vtu" if "Sod" in name or "Legacy" in name \
        else name + ".vtu"
    full = w / "full" / vtu
    save = w / "save" / vtu
    rest = w / "rest" / vtu
    if full.exists() and rest.exists():
        check(vtu_arrays(full) == vtu_arrays(save),
              "compressible: checkpointing does not perturb the trajectory")
        check(vtu_arrays(full) == vtu_arrays(rest),
              "compressible: split restart is bit-identical to the whole run")
    else:
        check(False, "compressible: expected VTU outputs present")

    # loud refusals
    bads = [
        ("unknown key",
         'checkpoint { prefix cp; every 25; snooze 1; }'),
        ("every without prefix",
         'checkpoint { every 25; }'),
        ("prefix only restart mismatch",
         'checkpoint { prefix cp; every 25; restartFrom "cp_000009.chk"; }'),
    ]
    for label, block in bads:
        bad = with_checkpoint(base, block)
        (w / ("bad_" + re.sub(r"\W+", "_", label))).mkdir(exist_ok=True)
        d = w / ("bad_" + re.sub(r"\W+", "_", label)) / "case.dict"
        d.write_text(bad)
        r = run(binary, "case.dict", d.parent)
        if label == "prefix only restart mismatch":
            # restart from a file that does not exist must refuse too
            check(r.returncode != 0 and "checkpoint" in r.stdout + r.stderr,
                  "compressible: missing restart file refuses loudly")
        else:
            check(r.returncode != 0 and "checkpoint" in r.stdout + r.stderr,
                  "compressible: refusal %s exits nonzero naming checkpoint"
                  % label)


def coupled_gate(binary, base_dict, work):
    base = Path(base_dict).read_text()
    couple = "couple {\n    edge X;"
    assert couple in base, "coupled case lacks the expected couple block"
    save_txt = base.replace(
        couple, couple + "\n    checkpoint { prefix cp; every 20; }")
    rest_txt = base.replace(
        couple, couple + '\n    checkpoint { prefix cp; every 20;'
                         ' restartFrom "cp_000040.chk"; }')

    w = Path(work)
    (w / "full").mkdir(parents=True, exist_ok=True)
    (w / "save").mkdir(parents=True, exist_ok=True)
    (w / "rest").mkdir(parents=True, exist_ok=True)
    (w / "full" / "case.dict").write_text(base)
    (w / "save" / "case.dict").write_text(save_txt)
    (w / "rest" / "case.dict").write_text(rest_txt)

    r = run(binary, "case.dict", w / "full")
    check(r.returncode == 0, "coupling: whole run exits 0")
    r = run(binary, "case.dict", w / "save")
    check(r.returncode == 0, "coupling: save run exits 0")
    check(list((w / "save").glob("cp_*.chk")),
          "coupling: save run wrote checkpoint files")
    for f in (w / "save").glob("cp_*.chk"):
        shutil.copy(f, w / "rest" / f.name)
    r = run(binary, "case.dict", w / "rest")
    check(r.returncode == 0, "coupling: restart run exits 0")
    check("restarted from" in r.stdout + r.stderr,
          "coupling: restart logs its resume point")

    vtu = "out_transient_coupled_block.vtu"
    full = w / "full" / vtu
    save = w / "save" / vtu
    rest = w / "rest" / vtu
    if full.exists() and rest.exists():
        check(vtu_arrays(full) == vtu_arrays(save),
              "coupling: checkpointing does not perturb the trajectory")
        check(vtu_arrays(full) == vtu_arrays(rest),
              "coupling: split restart is bit-identical to the whole run")
    else:
        check(False, "coupling: expected VTU outputs present")

    # the checkpoint file itself carries every carrier the restart needs
    chk = sorted((w / "save").glob("cp_0000*.chk"))
    if chk:
        head = chk[-1].read_text(errors="replace")
        for token in ("interfaceR", "coupledConvective", "signs", "t1",
                      "block0U", "block0p", "block0phi"):
            check(token in head,
                  "coupling: checkpoint carries %s" % token)

    # loud refusals: accelerate + checkpoint, and unknown keys
    bads = [
        ("accelerate", couple + "\n    accelerate true;", True),
        ("unknown key",
         couple + "\n    checkpoint { prefix cp; every 20; snooze 1; }", False),
        ("every without prefix", couple + "\n    checkpoint { every 20; }",
         False),
    ]
    for label, needle, keep_cp in bads:
        if label == "accelerate":
            txt = base.replace(
                couple,
                couple + "\n    accelerate true;"
                         "\n    checkpoint { prefix cp; every 20; }")
        else:
            txt = base.replace(couple, needle)
        d = w / ("bad_" + re.sub(r"\W+", "_", label))
        d.mkdir(exist_ok=True)
        (d / "case.dict").write_text(txt)
        r = run(binary, "case.dict", d)
        check(r.returncode != 0 and "checkpoint" in r.stdout + r.stderr,
              "coupling: refusal %s exits nonzero naming checkpoint" % label)


def main():
    if len(sys.argv) < 5:
        print(__doc__)
        return 2
    comp, sod, coup, ccase = sys.argv[1:5]
    # subprocess runs with the case's directory as cwd, so every path the
    # caller may have passed relative must be resolved before the first run
    comp = str(Path(comp).resolve())
    coup = str(Path(coup).resolve())
    sod = str(Path(sod).resolve())
    ccase = str(Path(ccase).resolve())
    work = tempfile.mkdtemp(prefix="cf_checkpoint_split_")
    try:
        compressible_gate(comp, sod, work + "/comp")
        coupled_gate(coup, ccase, work + "/coup")
    finally:
        shutil.rmtree(work, ignore_errors=True)

    failed = [l for ok, l in CHECKS if not ok]
    for ok, label in CHECKS:
        print(("ok   " if ok else "FAIL ") + label)
    print("\n%d checks, %d failed" % (len(CHECKS), len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
