#!/usr/bin/env python3
"""Increment 5c-3 (pigout): the pig OUTPUT surface on the 1D transient kernel.

The OLGA Pig group (output_variables.json, group=Pig) names 33 variables. The
single-phase lumped network honestly carries ten of them -- ZPIG, ZZPIG, UPIG,
UPIG_AVRG, REMDIST, REMTIME_AVRG, TSINCELAUNCH, PIGSTA, PIGM, DPPIG -- derived
at report time from the live pig state, the pipe's own declarations and the
committed node pressures; the multiphase / wax-plug family (ALGL/ALGR/HOL*/
ID*/PIGWX*/LIQC*/RPIG/PIG*FORCE/TSINCETRAP) has no counterpart in a single-
phase row and is recorded as a boundary, not faked. The app prints them on one
`pigOut <name> ...` line per declared pig per sample -- a different first word
from the pre-existing `pig` state line and the `pigEvent` journal, so both
stay byte-identical.

DPPIG is the committed drop across the pig's pipe only for the DYNAMIC pig
(mass > 0), whose momentum row actually reads it; the kinematic pig prescribes
v = u0(1 - beta H/C) and prices no force balance, so it reports dp 0 dyn 0.

usage: check_kernel_pigout.py <chflow-1d-steady> <chflow-1d-transient>
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY = sys.argv[1]
TRANSIENT = sys.argv[2]

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(exe, body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "c.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return subprocess.run([exe, path], capture_output=True, text=True)


def kv_of(toks):
    d = {}
    for i in range(0, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            d[toks[i]] = toks[i + 1]
    return d


def parse_pigouts(stdout):
    outs = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "pigOut":
            outs.setdefault(toks[1], []).append(kv_of(toks[2:]))
    return outs


def parse_pigs(stdout):
    """The pre-existing `pig <name> ...` state lines (regression witness)."""
    pigs = {}
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks and toks[0] == "pig":
            pigs.setdefault(toks[1], []).append(kv_of(toks[2:]))
    return pigs


def parse_frames(stdout):
    """[(t, {node: p})] from the `t ` / `node ` lines."""
    frames = []
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "t":
            frames.append((float(toks[1]), {}))
        elif toks[0] == "node" and frames:
            frames[-1][1][toks[1]] = float(toks[3])
    return frames


def transient_solved(proc):
    return proc.returncode == 0 and "transient solved" in proc.stdout


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


# ------------------------------------------------------------- kinematic pig
# 5.190's own case: tank 5e5 through LINE, pig walks 10 -> 30 m at u0 12.
# dt == reportEvery, so every frame is one step and the readouts are exact
# functions of the state the frame's own `pig` line reports.
KIN = """
fluid { rho 850; mu 0.02; }
nodes
{
    TANK { volume 5; bulkModulus 4.0e7; pressure 5.0e5; liquidFraction 1; }
    OUT  { fixedPressure 0; }
}
pipes
{
    LINE { from TANK; to OUT; length 200; diameter 0.08;
        pigging { startX 10; endX 30; u0 12.0; blockage 0.8;
                  pushEfficiency 0.35; frontCapacity 0.9;
                  liquidFraction 0.9; } }
}
time { dt 0.25; endTime 20; reportEvery 1; }
"""
kin = run(TRANSIENT, KIN)
check("kinematic: case converges", transient_solved(kin), kin.stdout[-160:])
ko = parse_pigouts(kin.stdout).get("LINE", [])
kp = parse_pigs(kin.stdout).get("LINE", [])
check("kinematic: one pigOut line per pig state line",
      len(ko) == len(kp) and len(ko) > 20, f"{len(ko)} vs {len(kp)}")
check("kinematic: frame 0 is the launch (status 1, zzpig 0, avg 0, u0 projects)",
      ko and ko[0]["status"] == 1 and near(ko[0]["zzpig"], 0)
      and near(ko[0]["upigavrg"], 0) and near(ko[0]["upig"], 12)
      and near(ko[0]["remtime"], 20.0 / 12.0)
      and near(ko[0]["tlaunched"], 0),
      str(ko[0]) if ko else "missing")
check("kinematic: zpig/upig mirror the pig state line, zzpig = zpig - 10",
      all(near(r["zpig"], s["x"]) and near(r["upig"], s["v"])
          and near(r["zzpig"], r["zpig"] - 10) for r, s in zip(ko, kp)))
check("kinematic: remdist = 30 - zpig and never negative",
      ko and all(near(r["remdist"], 30 - r["zpig"], 1e-9) and r["remdist"] >= 0
                 for r in ko))
check("kinematic: upigavrg = zzpig / tlaunched once t > 0",
      all(near(r["upigavrg"], r["zzpig"] / r["tlaunched"], 1e-9)
          for r in ko[1:]))
check("kinematic: status 1 -> 2 the frame the pig first moves, 2 while running",
      ko and ko[0]["status"] == 1
      and all(r["status"] == (2 if r["zzpig"] > 0 else 1)
              for r in ko if r["status"] != 3))
arr = [i for i, r in enumerate(ko) if r["status"] == 3]
check("kinematic: arrival flips status to 3 with remdist 0, remtime 0, upig 0",
      arr and all(near(ko[i]["remdist"], 0) and near(ko[i]["remtime"], 0)
                  and near(ko[i]["upig"], 0) and near(ko[i]["zpig"], 30)
                  for i in arr)
      and all(r["status"] == 3 for r in ko[arr[0]:]),
      str(ko[arr[0]]) if arr else "never arrived")
check("kinematic: zzpig monotone non-decreasing, remdist non-increasing",
      all(ko[i + 1]["zzpig"] >= ko[i]["zzpig"] - 1e-12
          and ko[i + 1]["remdist"] <= ko[i]["remdist"] + 1e-12
          for i in range(len(ko) - 1)))
check("kinematic: remtime = remdist / upigavrg once moving, 0 after arrival",
      all(near(r["remtime"],
               0.0 if r["status"] == 3 else
               (r["remdist"] / r["upigavrg"] if r["upigavrg"] > 0
                else r["remdist"] / 12.0), 1e-9) for r in ko))
check("kinematic: dp 0 dyn 0 everywhere (no force balance is priced)",
      ko and all(r["dp"] == 0 and r["dyn"] == 0 for r in ko))
check("kinematic: mass 0 (kinematic pig declares no mass)",
      ko and all(r["mass"] == 0 for r in ko))

# ---------------------------------------------------------------- dynamic pig
# 5.235's own case: mass 50, driveFraction 0.25, pig walks 5 -> 50 m. DPPIG is
# the committed pTANK - pOUT of the same frame (the number piggingStep
# integrated), PIGM the declared mass, dyn 1.
DYN = """
fluid { rho 850; mu 0.02; }
nodes
{
    TANK { volume 5; bulkModulus 4.0e7; pressure 5.0e5; liquidFraction 1; }
    OUT  { fixedPressure 0; }
}
pipes
{
    LINE { from TANK; to OUT; length 200; diameter 0.08;
        pigging { startX 5; endX 50; u0 2; blockage 0.8;
                  pushEfficiency 0.4; frontCapacity 0.9;
                  liquidFraction 0.9; mass 50; frictionForce 15;
                  frictionViscous 20; slugResistance 150;
                  driveFraction 0.25; } }
}
time { dt 0.2; endTime 40; reportEvery 1; }
"""
dyn = run(TRANSIENT, DYN)
check("dynamic: case converges", transient_solved(dyn), dyn.stdout[-160:])
do = parse_pigouts(dyn.stdout).get("LINE", [])
fr = parse_frames(dyn.stdout)
check("dynamic: pigOut lines present, one per frame",
      len(do) == len(fr) and len(do) > 20, f"{len(do)} vs {len(fr)}")
check("dynamic: mass 50 dyn 1 on every frame",
      do and all(near(r["mass"], 50) and r["dyn"] == 1 for r in do))
check("dynamic: frame 0 launches at u0 with status 1",
      do and near(do[0]["upig"], 2) and do[0]["status"] == 1
      and near(do[0]["zzpig"], 0),
      str(do[0]) if do else "missing")
check("dynamic: dp = pTANK - pOUT of the same frame",
      all(near(r["dp"], f[1]["TANK"] - f[1]["OUT"], 1e-6)
          for r, f in zip(do, fr)),
      str(do[1]) if len(do) > 1 else "missing")
check("dynamic: dp positive while the pig runs (the tank drives it)",
      any(r["dp"] > 0 for r in do[1:]))
arrd = [i for i, r in enumerate(do) if r["status"] == 3]
check("dynamic: arrival status 3 with remdist 0, then frozen",
      arrd and near(do[arrd[0]]["remdist"], 0)
      and near(do[arrd[0]]["upig"], 0)
      and all(r["status"] == 3 for r in do[arrd[0]:]),
      str(do[arrd[0]]) if arrd else "never arrived")
check("dynamic: zzpig = zpig - 5, upigavrg = zzpig / tlaunched",
      all(near(r["zzpig"], r["zpig"] - 5, 1e-9)
          and (r["tlaunched"] == 0 or
               near(r["upigavrg"], r["zzpig"] / r["tlaunched"], 1e-9))
          for r in do))
check("dynamic: zzpig reaches the full 45 m span after arrival",
      arrd and near(do[arrd[-1]]["zzpig"], 45, 1e-9))

# ------------------------------------------------- no pig: nothing new prints
NOP = """
fluid { rho 1000; mu 0.001; }
nodes { A { fixedPressure 5e6; } B { fixedPressure 1e6; } }
pipes { P { from A; to B; length 100; diameter 0.05; } }
time { dt 0.1; endTime 0.3; reportEvery 1; }
"""
nop = run(TRANSIENT, NOP)
check("no pig: transient converges and prints no pigOut line",
      transient_solved(nop) and "pigOut" not in nop.stdout
      and "pig " not in nop.stdout.replace("[chflow] ", ""))

# ------------------------------------------- steady kernel: no leak at all
st = run(STEADY, KIN.replace("time { dt 0.25; endTime 20; reportEvery 1; }", ""))
check("steady: no pigOut line leaks into the steady report",
      "pigOut" not in st.stdout)

failed = [c for c in checks if not c[1]]
for name, ok, note in checks:
    print(("ok:   " if ok else "FAIL: ") + name + (("  " + note) if note else ""))
print("%d checks, %d failed" % (len(checks), len(failed)))
if failed:
    print("PIGOUT VERIFICATION FAILED: %s" % [c[0] for c in failed])
    raise SystemExit(1)
