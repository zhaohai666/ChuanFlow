#!/usr/bin/env python3
"""5.682 (K6): checkpoint/restart for the VOF surface-tension momentum branch.

usage: check_vof_checkpoint.py <chflow-vof> <case.dict>
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE = str(Path(sys.argv[1]).resolve())
CASE = Path(sys.argv[2]).read_text()
TMP = Path(tempfile.mkdtemp(prefix="chflow-vofcp-"))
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


def run(txt, tag):
    p = TMP / (tag + ".dict")
    p.write_text(txt)
    r = subprocess.run([EXE, str(p)], capture_output=True, text=True, cwd=str(TMP))
    return r.returncode, r.stdout + r.stderr


def phys(out):
    keep = []
    for l in out.splitlines():
        if re.search(r"vof t |vof alpha history|vof phaseChange t |restarted|checkpoint wrote", l):
            if "restarted" in l or "checkpoint wrote" in l:
                continue
            keep.append(l)
    return keep


def deck(end, extra="", ddt="Euler", ddt_exc=""):
    s = CASE
    s = re.sub(r"endTime\s+[0-9.eE+-]+;", "endTime %s;" % end, s)
    s = re.sub(r"\noutput\s*\{[^}]*\}\n", "\n", s)
    s = re.sub(r"\n\s*ddt\s+\w+;", "\n    ddt       %s;" % ddt, s)
    if ddt_exc:
        s = s.replace("ddt       %s;" % ddt,
                      "ddt       %s;\n    ddtExceptions { %s }" % (ddt, ddt_exc))
    if extra:
        s = s + "\n" + extra + "\n"
    return s


def main():
    # ---------- A: Euler split vs continuous, alpha advected ----------
    base = deck("0.02")
    rc, outc = run(base, "cont")
    ok("A: continuous VOF deck runs", rc == 0, outc[-300:])
    lines_c = phys(outc)

    split1 = deck("0.01", extra='checkpoint { prefix "cp"; every 10; }')
    rc1, out1 = run(split1, "s1")
    ok("A: first half writes checkpoint at step 10", rc1 == 0
       and "vof: checkpoint wrote cp_000010.chk step 10" in out1, out1[-300:])
    ok("A: checkpoint file exists", (TMP / "cp_000010.chk").exists())
    split2 = deck("0.02", extra='checkpoint { prefix "cp"; every 10; restartFrom "cp_000010.chk"; }')
    rc2, out2 = run(split2, "s2")
    ok("A: restart from checkpoint runs", rc2 == 0
       and "vof: restarted from cp_000010.chk at step 10" in out2, out2[-300:])
    # run2 writes step 20 checkpoint, proves the restarted loop keeps counting
    ok("A: restarted run writes step 20 checkpoint",
       "vof: checkpoint wrote cp_000020.chk step 20" in out2, out2[-300:])
    joined = phys(out1) + phys(out2)
    ok("A: split+restart report lines equal continuous run byte-for-byte",
       joined == lines_c,
       "first diff: %r vs %r" % (
           next((a for a, b in zip(joined, lines_c) if a != b), ""),
           next((b for a, b in zip(joined, lines_c) if a != b), "")))
    ok("A: report lines non-trivial (%d lines)" % len(lines_c),
       len(lines_c) >= 15)

    # ---------- B: backward alpha history (alphaOldOld) ----------
    bbase = deck("0.02", ddt="Euler", ddt_exc="alpha backward;")
    rcb, outb = run(bbase, "bcont")
    if rcb == 0:
        lines_b = phys(outb)
        ok("B: backward alpha continuous runs", len(lines_b) >= 15)
        b1 = deck("0.01", extra='checkpoint { prefix "b"; every 10; }',
                  ddt="Euler", ddt_exc="alpha backward;")
        rb1, ob1 = run(b1, "b1")
        ok("B: backward first half runs", rb1 == 0, ob1[-200:])
        b2 = deck("0.02", extra='checkpoint { prefix "b"; every 10; restartFrom "b_000010.chk"; }',
                  ddt="Euler", ddt_exc="alpha backward;")
        rb2, ob2 = run(b2, "b2")
        ok("B: backward restart runs", rb2 == 0, ob2[-300:])
        ok("B: backward split+restart report lines equal continuous",
           phys(ob1) + phys(ob2) == lines_b,
           "diff=%r" % next((a for a, b in zip(phys(ob1) + phys(ob2), lines_b)
                             if a != b), ""))
    else:
        ok("B: backward alpha continuous runs", False, outb[-300:])

    # ---------- C: refusals ----------
    def rej(tag, txt, needle):
        rc, out = run(txt, "rej_" + tag)
        ok("C: %s refused (%r)" % (tag, needle), rc != 0 and needle in out,
           out[-200:])

    rej("unknown key", base + '\ncheckpoint { prefix "x"; every 2; bogus 1; }\n',
        "unknown key 'bogus'")
    rej("every without prefix", base + "\ncheckpoint { every 2; }\n",
        "every requires prefix")
    rej("empty checkpoint", base + "\ncheckpoint { }\n",
        "needs prefix or restartFrom")
    rej("non-integer every", base + '\ncheckpoint { prefix "x"; every 2.5; }\n',
        "positive integer")
    rej("transport branch checkpoint", base.replace("surfaceTension\n{", "//\n{") if False else
        deck("0.02").split("surfaceTension")[0] + "velocity { type uniform; U (0 0 0); }\n"
        + deck("0.02").split("time\n{")[1].join(["time\n{", ""]) if False else
        "block\n{\n min (0 0 0); max (1 0.1 0.1); cells (4 2 1);\n"
        " xmin { name inlet; type inlet; } xmax { name outlet; type outlet; }\n"
        " ymin { name bottom; type wall; } ymax { name top; type wall; }\n"
        " zmin { name front; type symmetry; } zmax { name back; type symmetry; }\n}\n"
        "velocity { type uniform; U (1 0 0); }\n"
        "alpha { plane { point (0.2 0.05 0.05); normal (1 0 0); } }\n"
        "patches { inlet { alphaType fixedValue; alpha 1; } outlet { alphaType zeroGradient; }"
        " bottom { alphaType zeroGradient; } top { alphaType zeroGradient; } }\n"
        "time { dt 0.01; endTime 0.02; reportEvery 1; }\n"
        "schemes { ddt Euler; div upwind; laplacian corrected; grad corrected; }\n"
        'checkpoint { prefix "x"; every 1; }\n',
        "supports only the surfaceTension")
    # film refuses checkpoint
    film = (Path(__file__).resolve().parent / "cases/vofFilm/case.dict")
    if film.exists():
        ftxt = film.read_text().replace("time\n{", 'checkpoint { prefix "x"; every 1; }\ntime\n{')
        rej("film checkpoint", ftxt, "film{} does not support checkpoint")
    # mesh/ddt/mass0 mismatch checks on real files
    rej("ddt scheme mismatch", deck("0.02", ddt="backward",
                                    extra='checkpoint { restartFrom "cp_000010.chk"; }'),
        "ddt scheme mismatch (file 'Euler'")
    rej("mass0 mismatch", deck("0.02").replace("radiusA 0.184;", "radiusA 0.170;")
        + '\ncheckpoint { restartFrom "cp_000010.chk"; }\n',
        "initial phase volume")

    print("")
    print("checks: %d, failures: %d" % (checks, len(fails)))
    if fails:
        raise SystemExit(1)
    print("ALL GREEN")


if __name__ == "__main__":
    main()
