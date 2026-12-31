#!/usr/bin/env python3
"""§5.731 (MULTICKPT) coupled multi-physics checkpoint acceptance.

The §5.717 gate carried the 1D committed state, interface coefficients and a
laminar block's warm-start fields, and refused turbulence / energy / phases /
compressibility. This checker covers the four physics arms now carried by the
block checkpoint:

  turbulence   kOmegaSST partner  -> block0k, block0diss, block0nut, block0turbInlet
  energy       thermal loop       -> block0T
  phases       transported alpha  -> block0alpha
  compressible isothermal duct    -> stateless (meta only)

Each arm runs the case whole, with `checkpoint { prefix cp; every K; }`, and a
third time restarted from the mid-run file. Requirements:

  1. save run writes the checkpoint files and does not perturb the trajectory
     (whole == save);
  2. the restarted run exits 0, logs its resume point, and its final VTU
     arrays are identical to the whole run's (bit-identical continuation);
  3. the last restarted step's logged state (network pressure/rate and the
     interface exchange, including the thermal columns) equals the whole
     run's final step;
  4. the checkpoint carries the declared physics: exact meta keys record the
     turbulence model / energy / phases / compressible state, the stored
     arrays have one entry per cell, and the stored final field equals the
     VTU field the save run printed (within VTU's 12 digit print precision);
  5. the restored state is really consumed: poisoning the saved k changes the
     restarted nut/U trajectory (turbulence) and poisoning alpha changes the
     restarted alpha/U trajectory (phases); a truncated block0T array and
     physics meta mismatches are refused loudly, as is a turbulence model
     whose auxiliary fields the checkpoint does not carry (v2f / gamma*).

usage: check_coupled_checkpoint_physics.py <coupled-transient-binary>
       <laminar.dict> <turbulent.dict> <thermal.dict> <phase.dict>
       <compressible.dict>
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


def run(binary, workdir):
    r = subprocess.run([binary, "case.dict"], capture_output=True, text=True,
                       cwd=workdir)
    return r


def inject_checkpoint(text, block):
    needle = "couple {\n    edge X;"
    assert needle in text, "case lacks the expected couple block"
    return text.replace(needle, needle + "\n    " + block, 1)


def vtu_named(path):
    """Named DataArrays of a VTU file as raw text, keyed by Name."""
    txt = Path(path).read_text()
    out = {}
    for m in re.finditer(
            r'<DataArray[^>]*Name="([^"]+)"[^>]*>(.*?)</DataArray>',
            txt, re.S):
        out[m.group(1)] = m.group(2)
    return out


def parse_checkpoint(path):
    """Parse the self-describing checkpoint text into (meta, arrays)."""
    lines = Path(path).read_text().splitlines()
    if not lines or not lines[0].startswith("CFCHECKPOINT "):
        raise ValueError("bad checkpoint header")
    meta = {}
    arrays = {}
    i = 1
    while i < len(lines):
        ln = lines[i]
        if ln == "end":
            break
        if ln.startswith("meta "):
            _, key, rest = ln.split(" ", 2)
            rest = rest.strip()
            if not (rest.startswith('"') and rest.endswith('"')):
                raise ValueError("malformed meta line: " + ln)
            meta[key] = rest[1:-1]
            i += 1
        elif ln.startswith("number "):
            _, key, val = ln.split(" ", 2)
            meta[key] = float(val)
            i += 1
        elif ln.startswith("integer "):
            _, key, val = ln.split(" ", 2)
            meta[key] = int(val)
            i += 1
        elif ln.startswith("scalar ") or ln.startswith("vector "):
            kind, name, count = ln.split(" ", 2)
            n = int(count)
            vals = []
            i += 1
            for j in range(n):
                toks = lines[i + j].split()
                if kind == "scalar":
                    if len(toks) != 1:
                        raise ValueError("malformed scalar record " + name)
                    vals.append(float(toks[0]))
                else:
                    if len(toks) != 3:
                        raise ValueError("malformed vector record " + name)
                    vals.append(tuple(float(x) for x in toks))
            arrays[name] = (kind, vals)
            i += n
        else:
            raise ValueError("unknown checkpoint record: " + ln)
    return meta, arrays


def rewrite_checkpoint(src, dst, array_fn=None, meta_set=None):
    """Rewrite a checkpoint text line-wise, editing scalar arrays/meta."""
    lines = Path(src).read_text().splitlines()
    out = []
    i = 0
    while i < len(lines):
        ln = lines[i]
        if meta_set and ln.startswith("meta "):
            _, key, _ = ln.split(" ", 2)
            if key in meta_set:
                out.append('meta %s "%s"' % (key, meta_set[key]))
                i += 1
                continue
        if array_fn and (ln.startswith("scalar ") or ln.startswith("vector ")):
            kind, name, count = ln.split(" ", 2)
            n = int(count)
            if kind == "scalar" and name in array_fn:
                vals = [float(lines[i + 1 + j]) for j in range(n)]
                out.append(ln)
                out += [repr(v) for v in array_fn[name](vals)]
                i += 1 + n
                continue
        out.append(ln)
        i += 1
    Path(dst).write_text("\n".join(out) + "\n")


def truncate_scalar_array(src, dst, name, new_count):
    """Keep only `new_count` values under the `name` scalar header."""
    lines = Path(src).read_text().splitlines()
    out = []
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("scalar " + name + " "):
            kind, nm, count = ln.split(" ", 2)
            old = int(count)
            out.append("scalar %s %d" % (nm, new_count))
            out += lines[i + 1:i + 1 + new_count]
            i += 1 + old
            continue
        out.append(ln)
        i += 1
    Path(dst).write_text("\n".join(out) + "\n")


def normalized_step_lines(stdout):
    """The per-step stdout lines with their step counter normalised away."""
    out = []
    for ln in stdout.splitlines():
        m = re.match(r"\[chflow\] (transient|nodes|pipes) step \d+:(.*)$", ln)
        if m:
            out.append(m.group(1) + ":" + m.group(2))
    return out


def near_print(a, b):
    """Equality within VTU's 12-significant-digit print precision."""
    return abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1e-12)


def prepare_arm(work, base_text, every, restart_step):
    w = Path(work)
    for sub in ("full", "save", "rest"):
        (w / sub).mkdir(parents=True, exist_ok=True)
    (w / "full" / "case.dict").write_text(base_text)
    save = inject_checkpoint(
        base_text, "checkpoint { prefix cp; every %d; }" % every)
    rest = inject_checkpoint(
        base_text,
        'checkpoint { prefix cp; every %d; restartFrom "cp_%06d.chk"; }'
        % (every, restart_step))
    (w / "save" / "case.dict").write_text(save)
    (w / "rest" / "case.dict").write_text(rest)
    return w


def finish_arm(binary, w, label, vtu_name, restart_step,
               meta_expected, arrays_present, arrays_absent):
    """Three-run arm: whole / save / restart, plus token and trajectory checks."""
    r_full = run(binary, w / "full")
    check(r_full.returncode == 0, "%s: whole run exits 0" % label)
    r_save = run(binary, w / "save")
    check(r_save.returncode == 0, "%s: save run exits 0" % label)
    ckpts = sorted((w / "save").glob("cp_*.chk"))
    check(len(ckpts) >= 1, "%s: save run wrote checkpoint files" % label)
    mid = w / "save" / ("cp_%06d.chk" % restart_step)
    check(mid.exists(), "%s: mid-run checkpoint exists" % label)
    if not mid.exists():
        return
    for f in ckpts:
        shutil.copy(f, w / "rest" / f.name)

    r_rest = run(binary, w / "rest")
    check(r_rest.returncode == 0, "%s: restart run exits 0" % label)
    check("restarted from" in r_rest.stdout + r_rest.stderr,
          "%s: restart logs its resume point" % label)

    vtu_full = w / "full" / vtu_name
    vtu_save = w / "save" / vtu_name
    vtu_rest = w / "rest" / vtu_name
    check(vtu_full.exists() and vtu_save.exists() and vtu_rest.exists(),
          "%s: expected VTU outputs present" % label)
    if vtu_full.exists() and vtu_save.exists() and vtu_rest.exists():
        full = vtu_named(vtu_full)
        save_v = vtu_named(vtu_save)
        rest_v = vtu_named(vtu_rest)
        check(full == save_v,
              "%s: checkpointing does not perturb the trajectory" % label)
        check(full == rest_v,
              "%s: split restart is bit-identical to the whole run" % label)

        # the last restarted step equals the whole run's final step
        full_steps = normalized_step_lines(r_full.stdout)
        rest_steps = normalized_step_lines(r_rest.stdout)
        check(bool(rest_steps) and bool(full_steps)
              and full_steps[-len(rest_steps):] == rest_steps,
              "%s: restarted final steps equal the whole run" % label)
    else:
        full = {}

    # the checkpoint carries the declared physics and the saved field is the
    # one the save run printed in its VTU (not a copy of the initial field)
    meta, arrays = parse_checkpoint(ckpts[-1])
    for key, want in meta_expected.items():
        check(meta.get(key) == want,
              "%s: checkpoint meta %s == %r (got %r)"
              % (label, key, want, meta.get(key)))
    for name, expect_len, vtu_name_field in arrays_present:
        if name not in arrays:
            check(False, "%s: checkpoint carries %s" % (label, name))
            continue
        kind, vals = arrays[name]
        check(kind == "scalar" and len(vals) == expect_len,
              "%s: checkpoint %s is a scalar array of %d entries"
              % (label, name, expect_len))
        if vtu_name_field and vtu_name_field in full:
            vtu_vals = [float(x) for x in full[vtu_name_field].split()]
            check(len(vtu_vals) == len(vals) and all(
                near_print(a, b) for a, b in zip(vals, vtu_vals)),
                "%s: checkpoint %s matches the final VTU %s field"
                % (label, name, vtu_name_field))
    for name in arrays_absent:
        check(name not in arrays,
              "%s: checkpoint omits %s" % (label, name))


def main():
    if len(sys.argv) != 7:
        print(__doc__)
        return 2
    binary = str(Path(sys.argv[1]).resolve())
    lam_path, turb_path, therm_path, phase_path, comp_path = (
        str(Path(p).resolve()) for p in sys.argv[2:7])
    work = Path(tempfile.mkdtemp(prefix="cf_ckpt_physics_"))
    try:
        # ---------------------------------------------------------- turbulence
        # The parent case accelerates the interface (secant history, which the
        # checkpoint refuses); drop it and single the seed so the executable
        # writes one cp stream, and shorten the series to 6 levels.
        turb = Path(turb_path).read_text()
        turb = turb.replace("seeds ( 1.0e7 2.2e7 );", "seeds ( 1.0e7 );")
        turb = turb.replace("    accelerate yes;\n", "")
        turb = turb.replace(
            "time { dt 0.06; endTime 1.62; reportEvery 1; }",
            "time { dt 0.06; endTime 0.36; reportEvery 1; }")
        check("accelerate yes" not in turb and "1.0e7 );" in turb,
              "turbulence: case prepared without accelerator, single seed")
        w = prepare_arm(work / "turb", turb, 3, 3)
        finish_arm(
            binary, w, "turbulence",
            "out_transient_coupled_turbulent_block.vtu", 3,
            {"block0Turbulence": "kOmegaSST",
             "block0Energy": "off",
             "block0Phases": "off",
             "block0Compressible": "off"},
            [("block0k", 320, None),
             ("block0diss", 320, None),
             ("block0nut", 320, "nut"),
             ("block0turbInlet", 2, None)],
            ["block0T", "block0alpha"])
        meta_t, arr_t = parse_checkpoint(
            w / "save" / "cp_000006.chk")
        if "block0k" in arr_t:
            check(min(arr_t["block0k"][1]) > 0 and
                  min(arr_t["block0diss"][1]) > 0 and
                  min(arr_t["block0nut"][1]) >= 0,
                  "turbulence: checkpoint k/diss/nut are non-negative")
        if "block0turbInlet" in arr_t:
            ik, idiss = arr_t["block0turbInlet"][1]
            check(ik > 0 and idiss > 0,
                  "turbulence: checkpoint carries the positive inlet values")
        # poisoning k proves the restored turbulence state drives the restart
        rewrite_checkpoint(
            w / "save" / "cp_000003.chk",
            w / "rest" / "cp_000003.chk",
            array_fn={"block0k": lambda v: [x * 1.2 for x in v]})
        r = run(binary, w / "rest")
        check(r.returncode == 0, "turbulence: poisoned-k restart exits 0")
        if r.returncode == 0 and (w / "full" / "out_transient_coupled_turbulent_block.vtu").exists():
            base_v = vtu_named(w / "full" /
                               "out_transient_coupled_turbulent_block.vtu")
            pois_v = vtu_named(w / "rest" /
                               "out_transient_coupled_turbulent_block.vtu")
            check(pois_v.get("nut") != base_v.get("nut")
                  and pois_v.get("U") != base_v.get("U"),
                  "turbulence: poisoned k changes the restarted trajectory")

        # -------------------------------------------------------------- energy
        therm = Path(therm_path).read_text()
        therm = therm.replace(
            "time { dt 0.02; endTime 0.2; reportEvery 1; }",
            "time { dt 0.02; endTime 0.08; reportEvery 1; }")
        check("endTime 0.08" in therm, "energy: case shortened to 4 levels")
        w = prepare_arm(work / "therm", therm, 2, 2)
        finish_arm(
            binary, w, "energy", "out_transient_coupled_block.vtu", 2,
            {"block0Turbulence": "laminar",
             "block0Energy": "on",
             "block0Phases": "off",
             "block0Compressible": "off"},
            [("block0T", 1000, "T")],
            ["block0k", "block0alpha"])
        # truncating the saved temperature must refuse loudly (the restore
        # path reads T as a 1000-entry scalar array)
        truncate_scalar_array(w / "save" / "cp_000002.chk",
                              w / "rest" / "cp_000002.chk",
                              "block0T", 999)
        r = run(binary, w / "rest")
        check(r.returncode != 0
              and "block0T" in r.stdout + r.stderr
              and "999" in r.stdout + r.stderr,
              "energy: truncated block0T refuses loudly with both sizes")
        # energy meta mismatch against a thermal checkpoint
        rewrite_checkpoint(
            w / "save" / "cp_000002.chk",
            w / "rest" / "cp_000002.chk",
            meta_set={"block0Energy": "off"})
        r = run(binary, w / "rest")
        check(r.returncode != 0
              and "Energy mismatch" in r.stdout + r.stderr
              and "checkpoint" in r.stdout + r.stderr,
              "energy: block0Energy meta mismatch refuses loudly")

        # -------------------------------------------------------------- phases
        phase = Path(phase_path).read_text()
        w = prepare_arm(work / "phase", phase, 3, 3)
        finish_arm(
            binary, w, "phases", "out_transient_coupled_block.vtu", 3,
            {"block0Turbulence": "laminar",
             "block0Energy": "off",
             "block0Phases": "transported",
             "block0Compressible": "off"},
            [("block0alpha", 1000, "alpha")],
            ["block0k", "block0T"])
        rewrite_checkpoint(
            w / "save" / "cp_000003.chk",
            w / "rest" / "cp_000003.chk",
            array_fn={"block0alpha":
                      lambda v: [min(1.0, max(0.0, x + 0.05)) for x in v]})
        r = run(binary, w / "rest")
        check(r.returncode == 0, "phases: poisoned-alpha restart exits 0")
        if r.returncode == 0:
            base_v = vtu_named(w / "full" / "out_transient_coupled_block.vtu")
            pois_v = vtu_named(w / "rest" / "out_transient_coupled_block.vtu")
            check(pois_v.get("alpha") != base_v.get("alpha")
                  and pois_v.get("U") != base_v.get("U"),
                  "phases: poisoned alpha changes the restarted trajectory")
        # phases meta mismatch
        rewrite_checkpoint(
            w / "save" / "cp_000003.chk",
            w / "rest" / "cp_000003.chk",
            meta_set={"block0Phases": "frozen"})
        r = run(binary, w / "rest")
        check(r.returncode != 0
              and "Phases mismatch" in r.stdout + r.stderr,
              "phases: block0Phases meta mismatch refuses loudly")

        # -------------------------------------------------------- compressible
        comp = Path(comp_path).read_text()
        w = prepare_arm(work / "comp", comp, 3, 3)
        finish_arm(
            binary, w, "compressible", "out_transient_coupled_block.vtu", 3,
            {"block0Turbulence": "laminar",
             "block0Energy": "off",
             "block0Phases": "off",
             "block0Compressible": "on"},
            [],
            ["block0k", "block0T", "block0alpha", "block0turbInlet"])
        rewrite_checkpoint(
            w / "save" / "cp_000003.chk",
            w / "rest" / "cp_000003.chk",
            meta_set={"block0Compressible": "off"})
        r = run(binary, w / "rest")
        check(r.returncode != 0
              and "Compressible mismatch" in r.stdout + r.stderr,
              "compressible: block0Compressible meta mismatch refuses loudly")

        # -------------------------------------------- unsupported turbulence
        # An auxiliary-field model (v2f transports v2 and f outside k/diss/nut)
        # is refused before any step runs, naming the model and the checkpoint.
        lam = Path(lam_path).read_text()
        lam = lam.replace(
            "time { dt 0.02; endTime 1.2; reportEvery 1; }",
            "time { dt 0.02; endTime 0.06; reportEvery 1; }")
        bad = lam.replace("    simple {",
                          "    turbulence { model v2f; intensity 0.05; }\n\n"
                          "    simple {")
        bad = inject_checkpoint(
            bad, "checkpoint { prefix cp; every 2; }")
        (work / "bad_turb").mkdir(parents=True, exist_ok=True)
        (work / "bad_turb" / "case.dict").write_text(bad)
        r = run(binary, work / "bad_turb")
        msg = r.stdout + r.stderr
        check(r.returncode != 0
              and "checkpoint" in msg
              and "v2f" in msg
              and "auxiliary" in msg,
              "refusal: v2f turbulence + checkpoint names the model")

    finally:
        shutil.rmtree(work, ignore_errors=True)

    failed = [l for ok, l in CHECKS if not ok]
    for ok, label in CHECKS:
        print(("ok   " if ok else "FAIL ") + label)
    print("\n%d checks, %d failed" % (len(CHECKS), len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
