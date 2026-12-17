#!/usr/bin/env python3
"""5.496 (RSTCHK): shared 3D/1D transient restart / checkpoint.

Checks the shared cf::Checkpoint file (round-trip-exact text snapshot,
staged write, strict parser), the 3D Euler-Euler app's checkpoint/restart
(Euler + backward history + thermal fields), the 1D transient app's
checkpoint/restart (plain blowdown, energy, tracers, CFL-adaptive stepping),
byte-identical continuation against the uninterrupted run, identical
re-written checkpoints, opt-in silence with no block, and the loud refusals
(unknown key, malformed/truncated/mismatched files, unsupported stateful
extensions, configuration mismatches).

usage: check_checkpoint.py <chflow-3d-euler-euler> <chflow-1d-transient>
       <3dEulerEuler/case.dict> <3dEulerEulerThermal/case.dict>
       <transientBlowdown/case.dict> <transientEnergy/caseHeater.dict>
       <transientAdaptiveCfl/case.dict> <tmpdir>
"""
import math
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 9:
    raise SystemExit(__doc__)

EE, TR = sys.argv[1], sys.argv[2]
CASE_EE = Path(sys.argv[3])
CASE_THERMAL = Path(sys.argv[4])
CASE_BLOW = Path(sys.argv[5])
CASE_ENERGY = Path(sys.argv[6])
CASE_ADAPT = Path(sys.argv[7])
TMP = Path(sys.argv[8])

nchecks = [0]
fails = []


def check(name, ok, note=""):
    nchecks[0] += 1
    if not ok:
        fails.append(name)
        print("FAIL:", name, ("- " + str(note)) if note else "")


def run(exe, text, name):
    d = TMP / "cases"
    d.mkdir(parents=True, exist_ok=True)
    p = d / (name + ".dict")
    p.write_text(text)
    return subprocess.run([exe, str(p)], capture_output=True, text=True)


def alltext(proc):
    return proc.stdout + "\n" + proc.stderr


def ee_lines(text):
    return [l for l in text.splitlines() if l.startswith("EE ")]


FRAME_PREFIXES = (
    "[chflow] node ",
    "[chflow] pipe ",
    "[chflow] tracerAge ",
    "[chflow] tracerOut ",
    "[chflow] branchOut ",
    "[chflow] volumeOut ",
    "[chflow] globalOut ",
    "[chflow] reservoir ",
    "[chflow] annulus ",
    "[chflow] bop ",
    "[chflow] pig ",
    "[chflow] ctrl",
)


def final_frame(text):
    """The semantic lines (node/pipe/...) of the last emitted 1D frame."""
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines) if l.startswith("[chflow] t ")]
    if not starts:
        return []
    out = []
    for l in lines[starts[-1] + 1:]:
        if l.startswith(FRAME_PREFIXES):
            out.append(l)
        else:
            break
    return out


def parse_chk(path):
    """Parse a checkpoint file; returns (meta dict, arrays dict, raw)."""
    lines = Path(path).read_text().splitlines()
    assert lines[0] == "CFCHECKPOINT 1", lines[0]
    assert lines[-1] == "end", lines[-1]
    meta, arrays = {}, {}
    i = 1
    while i < len(lines) - 1:
        line = lines[i]
        if line.startswith("meta "):
            m = re.match(r'^meta (\S+) "(.*)"$', line)
            assert m, line
            meta[m.group(1)] = m.group(2)
            i += 1
        elif line.startswith("number "):
            _, k, v = line.split(" ", 2)
            meta[k] = float(v)
            i += 1
        elif line.startswith("integer "):
            _, k, v = line.split(" ", 2)
            meta[k] = int(v)
            i += 1
        elif line.startswith("scalar ") or line.startswith("vector "):
            kind, name, n = line.split(" ")
            n = int(n)
            vals = []
            for _ in range(n):
                i += 1
                if kind == "scalar":
                    v = float(lines[i])
                    assert math.isfinite(v)
                    vals.append(v)
                else:
                    parts = lines[i].split()
                    assert len(parts) == 3, lines[i]
                    vals.append(tuple(float(x) for x in parts))
            arrays[name] = (kind, n, vals)
            i += 1
        else:
            raise AssertionError("bad record: " + line)
    return meta, arrays, "\n".join(lines)


def strip_output(text):
    return re.sub(r"output\s*\{[^}]*\}", "", text)


def add_block(text, block):
    return text + "\n" + block + "\n"


def set_steps(text, n):
    return re.sub(r"\bsteps\s+\d+\s*;", f"steps {n};", text)


def set_time(text, dt, end, report=1):
    return re.sub(r"time\s*\{[^}]*\}",
                  f"time {{ dt {dt}; endTime {end}; reportEvery {report}; }}",
                  text)


def expect_refusal(name, proc, needle):
    check(name, proc.returncode != 0 and needle in alltext(proc),
          f"rc={proc.returncode} missing '{needle}': {alltext(proc)[-260:]}")


# =========================================================================
# A. 3D Euler-Euler checkpoint / restart
# =========================================================================
ee_src = strip_output(CASE_EE.read_text())
ee_base_txt = set_steps(ee_src, 20)

base = run(EE, ee_base_txt, "ee_base")
check("3D: baseline run succeeds and prints frames", base.returncode == 0
      and len(ee_lines(base.stdout)) == 21, alltext(base)[-300:])
base_last = ee_lines(base.stdout)[-1]

# no block -> no checkpoint files and no checkpoint lines
for f in TMP.glob("*.chk"):
    f.unlink()
plain = run(EE, ee_base_txt, "ee_plain")
check("3D: no block leaves output byte-identical", plain.stdout == base.stdout)
check("3D: no block writes no checkpoint and no checkpoint log",
      not list(TMP.glob("*.chk")) and "checkpoint" not in alltext(plain))

prefix = TMP / "ee"
wproc = run(EE, add_block(ee_base_txt,
                          f'checkpoint {{ prefix "{prefix}"; every 5; }}'),
            "ee_write")
check("3D: checkpoint write run succeeds", wproc.returncode == 0,
      alltext(wproc)[-300:])
files = sorted(TMP.glob("ee_*.chk"))
check("3D: writes at every 5th step and the final step",
      [f.name for f in files] == [f"ee_{k:06d}.chk"
                                  for k in (5, 10, 15, 20)],
      str([f.name for f in files]))
check("3D: checkpointing does not perturb the solution",
      ee_lines(wproc.stdout)[-1] == base_last)
check("3D: checkpoint log lines", alltext(wproc).count(
    "eulerEuler: checkpoint wrote") == 4)

m10, a10, raw10 = parse_chk(TMP / "ee_000010.chk")
check("3D: file meta dimension/nCells/nFaces/step/time",
      m10.get("dimension") == "3" and m10.get("nCells") == 40
      and m10.get("nFaces") == 164 and m10.get("step") == 10
      and abs(m10.get("time", 0) - 0.01) < 1e-15 and m10.get("ddt") == "Euler"
      and m10.get("heat") == "none" and m10.get("phaseChange") == "none",
      str(m10))
check("3D: checkpoint carries alphaG/UG/UL/p arrays of nCells",
      a10.get("alphaG", (None, 0))[:2] == ("scalar", 40)
      and a10.get("UG", (None, 0))[:2] == ("vector", 40)
      and a10.get("UL", (None, 0))[:2] == ("vector", 40)
      and a10.get("p", (None, 0))[:2] == ("scalar", 40),
      str({k: v[:2] for k, v in a10.items()}))
check("3D: Euler checkpoint has no alphaPrevOld/TG/TL",
      "alphaPrevOld" not in a10 and "TG" not in a10 and "TL" not in a10)
check("3D: checkpoint write is staged through .tmp",
      not (TMP / "ee_000010.chk.tmp").exists())

# restart from step 10 and resume to 20
rproc = run(EE, add_block(ee_base_txt,
                          f'checkpoint {{ restartFrom "{TMP}/ee_000010.chk"; }}'),
            "ee_restart")
check("3D: restart run succeeds", rproc.returncode == 0, alltext(rproc)[-300:])
rl = ee_lines(rproc.stdout)
check("3D: restart skips the initial frame and resumes at step 11",
      len(rl) == 10 and abs(float(rl[0].split()[1]) - 0.011) < 1e-12,
      f"{len(rl)} {rl[:1]}")
check("3D: restarted final frame is byte-identical to uninterrupted",
      rl and rl[-1] == base_last)
check("3D: restart log states step and time",
      "restarted from" in alltext(rproc) and "at step 10" in alltext(rproc))

# restarting AND writing: the rewritten final checkpoint must match
rwproc = run(EE, add_block(ee_base_txt,
                           f'checkpoint {{ prefix "{TMP}/ee2"; every 5; '
                           f'restartFrom "{TMP}/ee_000010.chk"; }}'),
             "ee_restart_write")
check("3D: restart+write run succeeds and final frame matches",
      rwproc.returncode == 0 and ee_lines(rwproc.stdout)[-1] == base_last)
check("3D: restart+write writes steps 15 and 20",
      sorted(p.name for p in TMP.glob("ee2_*.chk"))
      == ["ee2_000015.chk", "ee2_000020.chk"],
      str(sorted(p.name for p in TMP.glob("ee2_*.chk"))))
check("3D: re-derived step-20 checkpoint is byte-identical to the original",
      (TMP / "ee2_000020.chk").read_text() == (TMP / "ee_000020.chk").read_text())

# restart from the final checkpoint: zero steps, no EE frame
rz = run(EE, add_block(ee_base_txt,
                       f'checkpoint {{ restartFrom "{TMP}/ee_000020.chk"; }}'),
         "ee_restart_end")
check("3D: restart at the final step runs zero steps cleanly",
      rz.returncode == 0 and len(ee_lines(rz.stdout)) == 0, alltext(rz)[-200:])

# backward scheme: the BDF2 history must travel in the checkpoint
back_txt = ee_base_txt.replace("ddt Euler;", "ddt backward;")
bbase = run(EE, back_txt, "ee_back_base")
bw = run(EE, add_block(back_txt,
                       f'checkpoint {{ prefix "{TMP}/eeb"; every 10; }}'),
         "ee_back_write")
br = run(EE, add_block(back_txt,
                       f'checkpoint {{ restartFrom "{TMP}/eeb_000010.chk"; }}'),
         "ee_back_restart")
check("3D backward: history run succeeds", bbase.returncode == 0,
      alltext(bbase)[-200:])
check("3D backward: restart final frame equals uninterrupted",
      br.returncode == 0 and ee_lines(br.stdout)[-1] == ee_lines(bbase.stdout)[-1],
      alltext(br)[-300:])
mb, ab, _ = parse_chk(TMP / "eeb_000010.chk")
check("3D backward: checkpoint stores alphaPrevOld + alphaPrevDt",
      ab.get("alphaPrevOld", (None, 0))[:2] == ("scalar", 40)
      and mb.get("ddt") == "backward" and mb.get("alphaPrevDt") == 0.001,
      str(mb))

# thermal case: TG/TL travel in the checkpoint
th_src = strip_output(CASE_THERMAL.read_text())
th_txt = set_steps(th_src, 12)
tbase = run(EE, th_txt, "ee_th_base")
tw = run(EE, add_block(th_txt,
                       f'checkpoint {{ prefix "{TMP}/eet"; every 6; }}'),
         "ee_th_write")
tr = run(EE, add_block(th_txt,
                       f'checkpoint {{ restartFrom "{TMP}/eet_000006.chk"; }}'),
         "ee_th_restart")
check("3D thermal: base/write/restart succeed",
      tbase.returncode == 0 and tw.returncode == 0 and tr.returncode == 0,
      alltext(tr)[-250:])
check("3D thermal: restart final frame (TG/TL/mdot) matches uninterrupted",
      ee_lines(tr.stdout)[-1] == ee_lines(tbase.stdout)[-1])
mt, at, _ = parse_chk(TMP / "eet_000006.chk")
_nth = mt.get("nCells")
check("3D thermal: checkpoint carries TG/TL and model meta",
      at.get("TG", (None, 0))[:2] == ("scalar", _nth)
      and at.get("TL", (None, 0))[:2] == ("scalar", _nth)
      and mt.get("heat") == "ranzMarshall",
      f"nCells={_nth} arrays={ {k: v[:2] for k, v in at.items()} }")
# same-mesh non-thermal variant: drop the heatTransfer block and TG0/TL0 fields
nth_txt = re.sub(r"heatTransfer\s*\{[^}]*\}", "", th_txt)
nth_txt = re.sub(r"\b(?:TG0|TL0)\s+[0-9.eE+-]+\s*;", "", nth_txt)
nth_w = run(EE, add_block(nth_txt,
                          f'checkpoint {{ prefix "{TMP}/eetn"; every 6; }}'),
            "ee_nth_write")
check("3D: same-mesh non-thermal variant runs and writes a checkpoint",
      nth_w.returncode == 0 and (TMP / "eetn_000006.chk").exists(),
      alltext(nth_w)[-250:])
expect_refusal("3D: thermal checkpoint refused by a non-thermal case",
               run(EE, add_block(nth_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/eet_000006.chk"; }}'),
                   "ee_th_mismatch1"),
               "thermal model mismatch")
expect_refusal("3D: non-thermal checkpoint refused by the thermal case",
               run(EE, add_block(th_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/eetn_000006.chk"; }}'),
                   "ee_th_mismatch2"),
               "thermal model mismatch")
expect_refusal("3D: back checkpoint refused by an Euler case",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/eeb_000010.chk"; }}'),
                   "ee_ddt_mismatch"),
               "dt scheme mismatch")

# malformed checkpoint files and loud loader refusals
bad = TMP / "bad"
bad.mkdir(exist_ok=True)
(bad / "header.chk").write_text("CFCHECKPOINT 2\nend\n")
expect_refusal("3D: wrong checkpoint version refused",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/header.chk"; }}'),
                   "ee_bad_hdr"), "not a version-1 checkpoint")
trunc = raw10.split("\n")
(bad / "trunc.chk").write_text("\n".join(trunc[:-1]) + "\n")
expect_refusal("3D: truncated checkpoint refused",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/trunc.chk"; }}'),
                   "ee_bad_trunc"), "truncated")
lines10 = raw10.split("\n")
idx = next(i for i, l in enumerate(lines10) if l.startswith("scalar alphaG"))
lines10[idx + 1] = "nan"
(bad / "nan.chk").write_text("\n".join(lines10))
expect_refusal("3D: non-finite value refused on read",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/nan.chk"; }}'),
                   "ee_bad_nan"), "non-finite")
lines10 = raw10.split("\n")
idx = next(i for i, l in enumerate(lines10) if l.startswith("scalar alphaG"))
lines10[idx + 1] = "abc"
(bad / "mal.chk").write_text("\n".join(lines10))
expect_refusal("3D: malformed number refused on read",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/mal.chk"; }}'),
                   "ee_bad_num"), "malformed number")
lines10 = raw10.split("\n")
lines10.insert(1, 'meta dimension "3"')
(bad / "dup.chk").write_text("\n".join(lines10))
expect_refusal("3D: duplicate metadata refused on read",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/dup.chk"; }}'),
                   "ee_bad_dup"), "duplicate metadata")
lines10 = raw10.split("\n")
for i, l in enumerate(lines10):
    if l.startswith("integer nCells "):
        lines10[i] = "integer nCells 41"
        break
(bad / "size.chk").write_text("\n".join(lines10))
expect_refusal("3D: mesh-size mismatch refused",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/size.chk"; }}'),
                   "ee_bad_size"), "mesh mismatch")
lines10 = raw10.split("\n")
for i, l in enumerate(lines10):
    if l.startswith("scalar UG "):
        lines10[i] = "scalar UG 39"
        break
# removing one vector triple leaves record misalignment; expect any loud error
(bad / "len.chk").write_text("\n".join(lines10[:-2] + ["end"]))
expect_refusal("3D: undersized array refused or parse fails loudly",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{bad}/len.chk"; }}'),
                   "ee_bad_len"), "checkpoint")
expect_refusal("3D: missing checkpoint file refused",
               run(EE, add_block(ee_base_txt,
                                 'checkpoint { restartFrom "/nonexistent/x.chk"; }'),
                   "ee_missing"), "cannot open")
expect_refusal("3D: unknown checkpoint key refused",
               run(EE, add_block(ee_base_txt, 'checkpoint { bogus 1; }'),
                   "ee_unk_key"), "unknown key")
expect_refusal("3D: every without prefix refused",
               run(EE, add_block(ee_base_txt, 'checkpoint { every 5; }'),
                   "ee_every_noprefix"), "every requires prefix")
expect_refusal("3D: empty checkpoint block refused",
               run(EE, add_block(ee_base_txt, 'checkpoint { }'),
                   "ee_empty"), "needs prefix or restartFrom")
expect_refusal("3D: non-positive every refused",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ prefix "{TMP}/x"; every 0; }}'),
                   "ee_every_zero"), "positive integer")
expect_refusal("3D: fractional every refused",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ prefix "{TMP}/x"; every 1.5; }}'),
                   "ee_every_frac"), "positive integer")
expect_refusal("3D: restart step beyond declared run refused",
               run(EE, add_block(set_steps(ee_src, 5),
                                 f'checkpoint {{ restartFrom "{TMP}/ee_000010.chk"; }}'),
                   "ee_step_beyond"), "outside the declared run")

# =========================================================================
# B. 1D transient checkpoint / restart
# =========================================================================
bl_src = CASE_BLOW.read_text()
bl_txt = re.sub(r"time\s*\{[^}]*\}",
                "time { dt 0.05; endTime 1.0; reportEvery 1; }", bl_src)
bl_base = run(TR, bl_txt, "tr_base")
check("1D: baseline blowdown succeeds",
      bl_base.returncode == 0 and "transient solved: steps=20" in bl_base.stdout,
      alltext(bl_base)[-250:])
bl_final = final_frame(bl_base.stdout)
check("1D: baseline final frame has node+pipe lines", len(bl_final) >= 4,
      str(bl_final))
bl_plain = run(TR, bl_txt, "tr_plain")
check("1D: no block leaves output byte-identical", bl_plain.stdout == bl_base.stdout)
check("1D: no block prints no checkpoint lines",
      "checkpoint" not in alltext(bl_plain))

bp = TMP / "tr"
bw1 = run(TR, add_block(bl_txt,
                        f'checkpoint {{ prefix "{bp}"; every 5; }}'),
          "tr_write")
check("1D: checkpoint write run succeeds", bw1.returncode == 0,
      alltext(bw1)[-250:])
check("1D: writes at every 5th step and final step",
      sorted(p.name for p in TMP.glob("tr_*.chk"))
      == [f"tr_{k:06d}.chk" for k in (5, 10, 15, 20)],
      str(sorted(p.name for p in TMP.glob("tr_*.chk"))))
check("1D: checkpointing does not perturb the final frame",
      final_frame(bw1.stdout) == bl_final)
m1, a1, raw1 = parse_chk(TMP / "tr_000010.chk")
check("1D: meta dimension/nNodes/nPipes/energy/tracer",
      m1.get("dimension") == "1" and m1.get("nNodes") == 2
      and m1.get("nPipes") == 1 and m1.get("energyOn") == 0
      and m1.get("tracerCount") == 0 and m1.get("stepsCommitted") == 10
      and abs(m1.get("time", 0) - 0.5) < 1e-14, str(m1))
check("1D: checkpoint carries p/q/node/pipe state arrays",
      all(a1.get(k, (None, 0))[0] == "scalar" for k in
          ("p", "q", "dpRate", "dvLRate", "nodePPrev", "nodeVL",
           "nodeVH", "nodeT", "pipeQPrev", "pipeTRest", "pipeHeld"))
      and a1["p"][1] == 2 and a1["q"][1] == 1 and a1["nodePPrev"][1] == 2,
      str({k: v[:2] for k, v in a1.items()}))

br1 = run(TR, add_block(bl_txt,
                        f'checkpoint {{ restartFrom "{TMP}/tr_000010.chk"; }}'),
          "tr_restart")
check("1D: restart run succeeds",
      br1.returncode == 0 and "transient solved: steps=20" in br1.stdout,
      alltext(br1)[-250:])
check("1D: restarted final frame is byte-identical",
      final_frame(br1.stdout) == bl_final)
check("1D: restart log reports checkpoint time and step count",
      "restarted from" in br1.stdout and "t 0.5 steps 10" in br1.stdout,
      alltext(br1)[-200:])
check("1D: restart skips earlier frames (final frame only after resume)",
      len([l for l in br1.stdout.splitlines() if l.startswith("[chflow] t ")])
      == 11, str(len([l for l in br1.stdout.splitlines()
                      if l.startswith("[chflow] t ")])))

brw = run(TR, add_block(bl_txt,
                        f'checkpoint {{ prefix "{TMP}/tr2"; every 5; '
                        f'restartFrom "{TMP}/tr_000010.chk"; }}'),
          "tr_restart_write")
check("1D: restart+write succeeds and final frame matches",
      brw.returncode == 0 and final_frame(brw.stdout) == bl_final)
check("1D: restart+write writes steps 15 and 20",
      sorted(p.name for p in TMP.glob("tr2_*.chk"))
      == ["tr2_000015.chk", "tr2_000020.chk"],
      str(sorted(p.name for p in TMP.glob("tr2_*.chk"))))
check("1D: re-derived step-20 checkpoint is byte-identical to the original",
      (TMP / "tr2_000020.chk").read_text() == (TMP / "tr_000020.chk").read_text(),
      "checkpoint bytes differ after restart")

# energy case: node T state travels in the checkpoint
en_src = set_time(CASE_ENERGY.read_text(), 1.0, 6.0, 1)
en_base = run(TR, en_src, "tr_en_base")
en_w = run(TR, add_block(en_src,
                         f'checkpoint {{ prefix "{TMP}/tre"; every 2; }}'),
           "tr_en_write")
en_r = run(TR, add_block(en_src,
                         f'checkpoint {{ restartFrom "{TMP}/tre_000004.chk"; }}'),
           "tr_en_restart")
check("1D energy: base/write/restart succeed",
      en_base.returncode == 0 and en_w.returncode == 0 and en_r.returncode == 0,
      alltext(en_r)[-250:])
check("1D energy: restarted final frame (with T column) matches",
      final_frame(en_r.stdout) == final_frame(en_base.stdout))
me, ae, _ = parse_chk(TMP / "tre_000004.chk")
check("1D energy: checkpoint records energyOn=1 and non-zero nodeT",
      me.get("energyOn") == 1 and ae.get("nodeT", (None, 0))[0] == "scalar"
      and max(ae["nodeT"][2]) > 300.0,
      f"energyOn={me.get('energyOn')} Tmax={max(ae.get('nodeT', (None,0,(0,)))[2])}")
expect_refusal("1D: energy checkpoint refused by a non-energy case",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/tre_000004.chk"; }}'),
                   "tr_en_mismatch"), "energy flag mismatch")

# tracer case: flattened multi-species state travels in the checkpoint
tr_src = (
    "fluid { rho 1000; mu 0.001; }\n"
    "tracers { count 2; names (T1 T2); }\n"
    "nodes { A { fixedPressure 5e6; volume 1.0; } "
    "B { fixedPressure 1e6; volume 1.0; } }\n"
    "pipes { P { from A; to B; length 100; diameter 0.1; "
    "tracerInjection { T1 1.0; T2 0.25; } } }\n"
    "time { dt 0.5; endTime 4.0; reportEvery 1; }\n"
)
tc_base = run(TR, tr_src, "tr_tc_base")
tc_w = run(TR, add_block(tr_src,
                         f'checkpoint {{ prefix "{TMP}/trt"; every 2; }}'),
           "tr_tc_write")
tc_r = run(TR, add_block(tr_src,
                         f'checkpoint {{ restartFrom "{TMP}/trt_000004.chk"; }}'),
           "tr_tc_restart")
check("1D tracer: base/write/restart succeed",
      tc_base.returncode == 0 and tc_w.returncode == 0 and tc_r.returncode == 0,
      alltext(tc_r)[-250:])
check("1D tracer: restarted final frame (tracerOut conc/age) matches",
      final_frame(tc_r.stdout) == final_frame(tc_base.stdout))
mtc, atc, _ = parse_chk(TMP / "trt_000004.chk")
check("1D tracer: checkpoint carries flattened node/pipe tracer arrays",
      mtc.get("tracerCount") == 2
      and atc.get("nodeTracerConc", (None, 0))[:2] == ("scalar", 4)
      and atc.get("nodeTracerAge", (None, 0))[:2] == ("scalar", 4)
      and atc.get("pipeTracerConc", (None, 0))[:2] == ("scalar", 2)
      and atc.get("pipeTracerAge", (None, 0))[:2] == ("scalar", 2),
      str({k: v[:2] for k, v in atc.items() if "Tracer" in k}))
expect_refusal("1D tracer: count mismatch refused",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/trt_000004.chk"; }}'),
                   "tr_tc_mismatch"), "tracer count mismatch")

# adaptive CFL case: next dt is re-asked of the restored state
ad_src = set_time(CASE_ADAPT.read_text(), 0.004, 1.0, 1)
ad_base = run(TR, ad_src, "tr_ad_base")
ad_w = run(TR, add_block(ad_src,
                         f'checkpoint {{ prefix "{TMP}/tra"; every 3; }}'),
           "tr_ad_write")
ad_files = sorted(TMP.glob("tra_*.chk"))
check("1D adaptive: write run writes several checkpoints",
      ad_w.returncode == 0 and len(ad_files) >= 2,
      alltext(ad_w)[-200:])
mid = TMP / "tra_000006.chk"
if mid.exists():
    ad_r = run(TR, add_block(ad_src,
                             f'checkpoint {{ restartFrom "{mid}"; }}'),
               "tr_ad_restart")
    check("1D adaptive: restart succeeds and final frame matches",
          ad_r.returncode == 0
          and final_frame(ad_r.stdout) == final_frame(ad_base.stdout),
          alltext(ad_r)[-300:])
    check("1D adaptive: restart resumes at the checkpoint clock",
          "restarted from" in ad_r.stdout and "steps 6" in ad_r.stdout,
          alltext(ad_r)[-200:])
else:
    check("1D adaptive: mid checkpoint exists", False, str(ad_files))

# network size mismatch
lines1 = raw1.split("\n")
for i, l in enumerate(lines1):
    if l.startswith("integer nNodes "):
        lines1[i] = "integer nNodes 3"
        break
(TMP / "tr_badn.chk").write_text("\n".join(lines1))
expect_refusal("1D: node-count mismatch refused",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/tr_badn.chk"; }}'),
                   "tr_badn"), "network size mismatch")
expect_refusal("1D: 3D checkpoint refused by the 1D app",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/ee_000010.chk"; }}'),
                   "tr_3d_cp"), "expected a 1D transient checkpoint")
expect_refusal("1D: unknown checkpoint key refused",
               run(TR, add_block(bl_txt, 'checkpoint { bogus 1; }'),
                   "tr_unk_key"), "unknown key")
expect_refusal("1D: every without prefix refused",
               run(TR, add_block(bl_txt, 'checkpoint { every 5; }'),
                   "tr_every_noprefix"), "every requires prefix")
expect_refusal("1D: empty checkpoint block refused",
               run(TR, add_block(bl_txt, 'checkpoint { }'),
                   "tr_empty"), "needs prefix or restartFrom")
expect_refusal("1D: non-positive every refused",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ prefix "{TMP}/y"; every 0; }}'),
                   "tr_every_zero"), "positive integer")
expect_refusal("1D: fractional every refused",
               run(TR, add_block(bl_txt,
                                 f'checkpoint {{ prefix "{TMP}/y"; every 2.5; }}'),
                   "tr_every_frac"), "positive integer")

# stateful extensions not covered by the v1 snapshot are refused loudly
sib = CASE_BLOW.parent.parent
ctrl_case = sib / "transientEndController" / "case.dict"
if ctrl_case.exists():
    expect_refusal("1D: controller case refused by checkpoint",
                   run(TR, add_block(ctrl_case.read_text(),
                                     f'checkpoint {{ prefix "{TMP}/y"; }}'),
                       "tr_ctrl_refuse"), "carries a controller")
    # no block: still runs normally (refusal is scoped to checkpoint use)
    check("1D: controller case without checkpoint still runs",
          run(TR, ctrl_case.read_text(), "tr_ctrl_plain").returncode == 0)
well_case = sib / "transientWellControl" / "case.dict"
if well_case.exists():
    expect_refusal("1D: reservoir case refused by checkpoint",
                   run(TR, add_block(well_case.read_text(),
                                     f'checkpoint {{ prefix "{TMP}/y"; }}'),
                       "tr_res_refuse"), "checkpoint")

# 3D checkpoint refused by the 1D app already covered; 1D file refused by 3D
expect_refusal("3D: 1D checkpoint refused by the 3D app",
               run(EE, add_block(ee_base_txt,
                                 f'checkpoint {{ restartFrom "{TMP}/tr_000010.chk"; }}'),
                   "ee_1d_cp"), "expected a 3D checkpoint")

if fails:
    print("checkpoint FAILED %d of %d checks:" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("checkpoint OK (%d checks): shared 3D/1D checkpoint format, EulerEuler "
      "restart (Euler/backward/thermal), 1D transient restart (blowdown/energy/"
      "tracer/adaptive), byte-identical continuation, refusals" % nchecks[0])
