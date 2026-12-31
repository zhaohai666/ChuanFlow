#!/usr/bin/env python3
"""5.721 (VOFTURB): makeTurbulence on the VOF surface-tension momentum branch.

The case's alpha plane sits outside the domain, so the field stays uniformly 1
and the CSF force is exactly zero: the vofApp momentum branch is then the same
solveTransientIncompressiblePiso the pisoFoamApp drives, which makes the two
apps byte-level twins on identical decks. The checker anchors that twin for
the turbulent and the laminar deck, the still-box trivial solution (uRef = 0
gives nut = 0 everywhere), the split/continuous checkpoint restart with its
meta guards, and the refusal set (prescribed-velocity transport, film, RSM
stress fields against the scalar-only checkpoint, Crank-Nicolson momentum).

usage: check_vof_turbulence.py <chflow-vof> <chflow-piso-foam> <case.dict>
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
VOF = str(Path(sys.argv[1]).resolve())
PISO = str(Path(sys.argv[2]).resolve())
CASE = Path(sys.argv[3]).read_text()
TMP = Path(tempfile.mkdtemp(prefix="chflow-vofturb-"))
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


def run(exe, txt, tag):
    p = TMP / (tag + ".dict")
    p.write_text(txt)
    r = subprocess.run([exe, str(p)], capture_output=True, text=True,
                       cwd=str(TMP))
    return r.returncode, r.stdout + r.stderr


def drop_block(s, key):
    """Drop a block: either a single line, or multi-line without nesting."""
    s2, n1 = re.subn(r"\n" + key + r"\s*\{[^\n{}]*\{[^{}]*\}\s*\}\n", "\n", s)
    s2, n2 = re.subn(r"\n" + key + r"\s*\{[^{}]*\}\n", "\n", s2)
    if n1 + n2 != 1:
        raise SystemExit(f"drop_block({key}): matched {n1 + n2} times")
    return s2


def piso_deck(vof_text, turb=True, prefix="cp_piso", model="kEpsilon"):
    """Build the piso-foam twin of a vofApp surface-tension momentum deck."""
    s = vof_text
    s = drop_block(s, "surfaceTension")
    s = drop_block(s, "alpha")
    s = re.sub(r"\nsolverTol\s+[^;\n]+;\n", "\n", s)
    s = re.sub(r"\nsolverMaxIter\s+[^;\n]+;\n", "\n", s)
    m = re.search(r"time\s*\{\s*dt\s+([^;]+);\s*endTime\s+([^;]+);", s)
    if not m:
        raise SystemExit("piso_deck: no time block")
    dt, end = m.group(1), m.group(2)
    s = re.sub(r"\ntime\s*\{[^}]*\}\n",
               "\npiso\n{\n    dt            %s;\n    endTime       %s;\n"
               "    correctors    2;\n    continuityTol 1e-10;\n"
               "    linearTol     1e-10;\n    linearMaxIter 2000;\n"
               "    reportEvery   10;\n}\n" % (dt, end), s)
    # the alpha patch keys are vof-only words; piso patches ignore nothing.
    # [^;\n] keeps the match inside one line: the header comments mention
    # alpha/endTime in prose and a greedy match would eat dict structure.
    s = re.sub(r"alphaType\s+[^;\n]+;\s*", "", s)
    s = re.sub(r"(?<![a-zA-Z])alpha\s+[^;\n]+;\s*", "", s)
    # laminar viscosity moves to the top level for piso
    s = s.replace("block\n", "nu 1e-6;\n\nblock\n", 1)
    if turb:
        s = re.sub(r"model\s+kEpsilon;", "model %s;" % model, s)
    else:
        s = drop_block(s, "turbulence")
    return s.replace("cp_vof", prefix)


def checkpoint_arrays(path):
    """Every vector/scalar array payload, per name, as exact payload lines."""
    out, cur = {}, None
    for line in Path(path).read_text().splitlines():
        tok = line.split()
        if len(tok) >= 3 and tok[0] in ("vector", "scalar") and tok[2].isdigit():
            cur = tok[1]
            out[cur] = []
            continue
        if cur is not None:
            if re.fullmatch(r"[0-9eE.+-]+( [0-9eE.+-]+)*", line.strip()):
                out[cur].append(line.strip())
            else:
                cur = None
    return out


def twin_compare(tag, va, pa):
    """The six shared fields must match as written text (full precision)."""
    a = checkpoint_arrays(TMP / "cp_vof_000010.chk")
    b = checkpoint_arrays(TMP / "cp_piso_000010.chk")
    allsame = True
    for name in ("U", "p", "phi", "k", "dissipation", "nut"):
        if name not in a and name not in b:
            continue  # a laminar twin carries no turbulence arrays on either side
        if name not in a or name not in b:
            ok(f"{tag}: array {name} present", False,
               f"missing on {'vof' if name not in a else 'piso'} side")
            allsame = False
            continue
        same = a[name] == b[name]
        allsame = allsame and same
        if not same:
            fa = [float(x) for row in a[name] for x in row.split()]
            fb = [float(x) for row in b[name] for x in row.split()]
            worst = max((abs(x - y) for x, y in zip(fa, fb)), default=0)
            ok(f"{tag}: {name} byte-identical", False, f"maxAbsDiff {worst:.3e}")
    ok(f"{tag}: twin arrays byte-identical (U p phi k dissipation nut)",
       allsame)


def main():
    base = CASE

    # -- A: the turbulent twin ------------------------------------------------
    rc_v, out_v = run(VOF, base, "vof_turb")
    rc_p, out_p = run(PISO, piso_deck(base), "piso_turb")
    ok("A: vof arm exits clean", rc_v == 0, out_v[-300:])
    ok("A: piso arm exits clean", rc_p == 0, out_p[-300:])
    ok("A: vof arm wrote cp_vof_000010.chk",
       (TMP / "cp_vof_000010.chk").exists())
    ok("A: piso arm wrote cp_piso_000010.chk",
       (TMP / "cp_piso_000010.chk").exists())
    if rc_v == 0 and rc_p == 0:
        twin_compare("A", out_v, out_p)
        ok("A: vof meta carries the model name",
           'meta turbulence "epsilon"' in (TMP / "cp_vof_000010.chk").read_text())
        ok("A: piso meta carries the model name",
           'meta turbulence "epsilon"' in (TMP / "cp_piso_000010.chk").read_text())

    # -- B: the laminar twin (no turbulence block on either side) -------------
    rc_v, out_v = run(VOF, drop_block(base, "turbulence"), "vof_lam")
    rc_p, out_p = run(PISO, piso_deck(base, turb=False), "piso_lam")
    ok("B: laminar vof arm exits clean", rc_v == 0, out_v[-300:])
    ok("B: laminar piso arm exits clean", rc_p == 0, out_p[-300:])
    if rc_v == 0 and rc_p == 0:
        twin_compare("B", out_v, out_p)

    # -- C: the still box (all no-slip walls) gives the trivial solution -----
    still = base
    still = re.sub(r"xmax\s*\{\s*name outlet;\s*type outlet;",
                   "xmax  { name outlet;  type wall;", still)
    still = re.sub(r"xmin\s*\{\s*name inlet;\s*type inlet;",
                   "xmin  { name inlet;   type wall;", still)
    still = re.sub(r"inlet\s*\{[^}]*\}",
                   "inlet  { U (0 0 0); pType zeroGradient; }", still)
    still = re.sub(r"outlet\s*\{[^}]*\}",
                   "outlet { U (0 0 0); pType zeroGradient; }", still)
    still = re.sub(r"bottom\s*\{[^}]*\}",
                   "bottom { U (0 0 0); p 0; pType zeroGradient; }", still)
    still = re.sub(r"endTime\s+[^;\n]+;", "endTime 2.44140625e-4;", still)
    still = re.sub(r"every\s+\d+;", "every 2;", still)
    rc_v, out_v = run(VOF, still, "vof_still")
    ok("C: still box exits clean", rc_v == 0, out_v[-300:])
    if rc_v == 0:
        ok("C: log reports k0 = 0 (uRef = 0)", "k0=0" in out_v,
           "turbulence line missing k0=0")
        arr = checkpoint_arrays(TMP / "cp_vof_000002.chk")
        for name in ("U", "p"):
            vals = [float(x) for row in arr[name] for x in row.split()]
            ok(f"C: still-box {name} is identically zero",
               all(v == 0.0 for v in vals), f"max {max(vals):.3e}")
        for name in ("nut", "k"):
            vals = [float(x) for row in arr[name] for x in row.split()]
            ok(f"C: still-box {name} stays at the k0 = 0 floor (<= 1e-10)",
               all(abs(v) <= 1e-10 for v in vals), f"max {max(vals):.3e}")

    # -- D: split/continuous restart ------------------------------------------
    cont = base
    rc_v, out_v = run(VOF, cont, "vof_cont")
    ok("D: continuous run exits clean", rc_v == 0, out_v[-300:])
    cont_report = [l for l in out_v.splitlines() if l.startswith("[chflow] vof t ")]
    split_a = re.sub(r"endTime\s+[^;\n]+;", "endTime 6.103515625e-4;", cont)
    rc_a, out_a = run(VOF, split_a, "vof_split_a")
    ok("D: split part 1 exits clean", rc_a == 0, out_a[-300:])
    split_b = cont + '\ncheckpoint { restartFrom "cp_vof_000005.chk"; }\n'
    rc_b, out_b = run(VOF, split_b, "vof_split_b")
    ok("D: split part 2 exits clean", rc_b == 0, out_b[-300:])
    if rc_v == 0 and rc_a == 0 and rc_b == 0:
        split_report = [l for l in out_b.splitlines()
                        if l.startswith("[chflow] vof t ")]
        ok("D: restarted report line equals the continuous one",
           split_report[-1] == cont_report[-1],
           f"\n  cont  : {cont_report[-1]}\n  split : {split_report[-1]}")
        a = checkpoint_arrays(TMP / "cp_vof_000010.chk")
        # split_b overwrote cp_vof_000010.chk; keep the continuous copy first
        # -- rerun the continuous arm to restore its file
        rc_r, out_r = run(VOF, cont, "vof_cont2")
        b = checkpoint_arrays(TMP / "cp_vof_000010.chk")
        same = all(a[k] == b[k] for k in a if k != "alpha") and \
            a.get("alpha") == b.get("alpha")
        ok("D: restart lands byte-identical on every array", same and rc_r == 0)
        ok("D: alpha history survives the restart",
           a.get("alpha") == b.get("alpha"))

    # D2: a restart against a different model must be refused
    wrong = cont.replace("model kEpsilon;", "model kOmegaSST;") + \
        '\ncheckpoint { restartFrom "cp_vof_000005.chk"; }\n'
    rc_w, out_w = run(VOF, wrong, "vof_meta_wrong")
    ok("D2: model-mismatch restart is refused", rc_w != 0,
       out_w[-200:])
    ok("D2: refusal names the turbulence mismatch",
       "turbulence mismatch" in out_w, out_w[-200:])

    # D3: a file stripped of the turbulence meta must be refused
    chk = TMP / "cp_vof_000005.chk"
    stripped = "\n".join(l for l in chk.read_text().splitlines()
                         if not l.startswith('meta turbulence')) + "\n"
    TMP / "stripped.chk"
    (TMP / "stripped.chk").write_text(stripped)
    bare = cont + '\ncheckpoint { restartFrom "stripped.chk"; }\n'
    rc_s, out_s = run(VOF, bare, "vof_meta_bare")
    ok("D3: meta-less checkpoint restart is refused", rc_s != 0, out_s[-200:])
    ok("D3: refusal names the turbulence mismatch",
       "turbulence mismatch" in out_s, out_s[-200:])

    # -- E: the refusal set ---------------------------------------------------
    # E1: prescribed-velocity transport + turbulence
    e1 = drop_block(base, "surfaceTension")
    e1 = drop_block(e1, "alpha")
    e1 = re.sub(r"\nsolverTol\s+[^;]+;\n", "\n", e1)
    e1 = re.sub(r"\nsolverMaxIter\s+[^;]+;\n", "\n", e1)
    e1 = re.sub(r"\ncheckpoint\s*\{[^{}]*\}\n", "\n", e1)
    e1 += "\nvelocity { type uniform; U (1 0 0); }\n"
    rc_e, out_e = run(VOF, e1, "e1_velocity_turb")
    ok("E1: transport + turbulence is refused", rc_e != 0, out_e[-200:])
    ok("E1: refusal names the priced diffusion",
       "turbulence{} prices the momentum diffusion" in out_e, out_e[-200:])

    # E2: film + turbulence
    film_case = Path(sys.argv[3]).parent.parent / "vofFilm" / "case.dict"
    if film_case.exists():
        e2 = film_case.read_text() + "\nturbulence { model kEpsilon; intensity 0.05; }\n"
        rc_e, out_e = run(VOF, e2, "e2_film_turb")
        ok("E2: film + turbulence is refused", rc_e != 0, out_e[-200:])
        ok("E2: refusal lists turbulence{} among the dropped blocks",
           "turbulence{}" in out_e, out_e[-200:])
    else:
        ok("E2: film case available", False, film_case)

    # E3: RSM stress fields against the scalar-only checkpoint
    e3 = base.replace("model kEpsilon;", "model lrr;") + \
        "\nrsm { k0 0.01; eps0 0.01; }\n"
    rc_e, out_e = run(VOF, e3, "e3_rsm_ckpt")
    ok("E3: RSM + checkpoint is refused", rc_e != 0, out_e[-200:])
    ok("E3: refusal names the unstored aux fields",
       "checkpoint does not" in out_e and "stress/aux" in out_e, out_e[-200:])

    # E4: Crank-Nicolson momentum + turbulence (the solver refuses it)
    e4 = base.replace("ddt       Euler;", "ddt       CrankNicolson;")
    rc_e, out_e = run(VOF, e4, "e4_cn_turb")
    ok("E4: CrankNicolson momentum + turbulence is refused", rc_e != 0,
       out_e[-200:])

    print(f"\n{checks - len(fails)}/{checks} checks passed")
    if fails:
        print("FAILURES:")
        for f in fails:
            print("  -", f)
        sys.exit(1)


if __name__ == "__main__":
    main()
