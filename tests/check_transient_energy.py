#!/usr/bin/env python3
"""5.452 (J4): the transient node network energy equation.

energy{ heatCapacity; ambientTemperature; wallUA; } (opt-in, byte-identical
undeclared) gives every free node a temperature state marched by an implicit
Euler lumped mixing balance on the committed flows of the step:

  cp (m/dt + sum_in w) T_i' = m cp/dt T_i + sum_in w T_up'
                              + sum_s w_s T_s + ua T_amb + Q_i

with m = rho volume, w = rho cp |q| per arriving stream (upwind node's new
temperature), sources/reservoirs entering at their declared temperature.
Fixed nodes are temperature Dirichlets. The system is linear in T' (the row
model's properties are T-independent), so the dense solve IS the implicit
step - unconditionally stable at any dt.

Anchors:
  1. mixing replay: the whole T trajectory re-derived frame by frame from
     the reported pipe rates and the previous reported temperature, to
     machine precision;
  2. mixing truths: the fixed point is the flow-weighted T* = 325 K, the
     relaxation time is the residence time V/(qA+qB) (T at t = tau_E within
     a band of the analytic 1 - 1/e), and the hydraulics are UNTOUCHED - the
     energy block is passive, so the no-energy twin's node/pressure and
     pipe/rate lines are byte-identical;
  3. heater step: a resting node with heatInput Q ramps T_k = T_0 +
     k dt Q/(rho V cp) - the implicit Euler answer for a constant source is
     the exact linear ramp, re-derived from the case text alone;
  4. loud refusals: missing heatCapacity, missing ambientTemperature,
     non-positive heatCapacity, unknown key, a free node without a volume.
"""
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE, TMP = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
CASE_DIR = CASE.parent

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    print("ok:  ", name) if cond else failures.append(name)
    if not cond:
        print("FAIL:", name, "|", detail)


def run(text_or_path):
    p = TMP / "run.dict"
    src = (text_or_path.read_text() if isinstance(text_or_path, Path)
           else text_or_path)
    p.write_text(src)
    out = subprocess.run([EXE, str(p)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"\[chflow\] t (\S+)", line)
        if m:
            cur = {"t": float(m.group(1)), "nodes": {}, "pipes": {}}
            frames.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] node (\S+) p (\S+) alpha (\S+) hydrate (\S+)"
                     r"(?: T (\S+))?", line)
        if m:
            cur["nodes"][m.group(1)] = (float(m.group(2)), float(m.group(3)),
                                         float(m.group(5)) if m.group(5)
                                         else None)
            continue
        m = re.match(r"\[chflow\] pipe (\S+) Q (\S+)", line)
        if m:
            cur["pipes"][m.group(1)] = float(m.group(2))
    return frames


RHO, CP, VOL = 850.0, 2000.0, 1.0


def main():
    TMP.mkdir(parents=True, exist_ok=True)

    # ---- 1 + 2. the mixing arm ---------------------------------------------
    rc, out = run(CASE)
    ok("mix: runs", rc == 0, out.splitlines()[-1] if rc else "")
    fr = parse(out)
    ok("mix: 1001 frames", len(fr) == 1001, f"{len(fr)}")
    dt, TA, TB = 1.0, 340.0, 310.0
    mc = RHO * CP * VOL
    worst = 0.0
    for k in range(len(fr) - 1):
        T = fr[k]["nodes"]["M"][2]
        # the energy march rides the flows THIS step's commit produced
        wA = RHO * CP * abs(fr[k + 1]["pipes"]["PA"])
        wB = RHO * CP * abs(fr[k + 1]["pipes"]["PB"])
        Tn = (mc / dt * T + wA * TA + wB * TB) / (mc / dt + wA + wB)
        worst = max(worst, abs(Tn - fr[k + 1]["nodes"]["M"][2]))
    ok("mix: the implicit Euler replay matches every frame",
       worst <= 1e-9, f"worst {worst:.3e}")

    qA = fr[-1]["pipes"]["PA"]
    qB = fr[-1]["pipes"]["PB"]
    tStar = (qA * TA + qB * TB) / (qA + qB)
    ok("mix: the fixed point is the flow-weighted mix (325 K)",
       abs(tStar - 325.0) < 1e-6 and abs(fr[-1]["nodes"]["M"][2] - 325.0) < 1.0,
       f"T* {tStar} end {fr[-1]['nodes']['M'][2]}")
    tauE = VOL / (qA + qB)
    kAtTau = int(round(tauE / dt))
    analytic = 300.0 + 25.0 * (1.0 - 1.0 / 2.718281828)
    ok("mix: the relaxation time is the residence time V/(qA+qB)",
       abs(fr[kAtTau]["nodes"]["M"][2] - analytic) < 0.5,
       f"tau {tauE:.1f}s T {fr[kAtTau]['nodes']['M'][2]:.3f} vs "
       f"{analytic:.3f}")

    # the Dirichlet arms never move
    ok("mix: the fixed nodes hold their declared temperatures",
       all(f["nodes"]["A"][2] == TA and f["nodes"]["B"][2] == TB
           for f in fr))

    # passive twin: hydraulics byte-identical without the block
    twin = CASE.read_text().replace(
        "energy { heatCapacity 2000; ambientTemperature 300; wallUA 0; }\n", "")
    rc, outT = run(twin)
    ok("twin: the no-energy deck runs", rc == 0,
       outT.splitlines()[-1] if rc else "")

    def hydrotxt(text):
        return [l for l in text.splitlines()
                if " node " in l or " pipe " in l]

    def strip_t(lines):
        return [re.sub(r" T \S+$", "", l) for l in lines]

    ok("twin: energy is passive - hydraulics byte-identical",
       strip_t(hydrotxt(out)) == hydrotxt(outT),
       "hydraulics moved")

    # ---- 3. the heater ramp --------------------------------------------------
    rc, out = run(CASE_DIR / "caseHeater.dict")
    ok("heater: runs", rc == 0, out.splitlines()[-1] if rc else "")
    fr = parse(out)
    slope = 1000.0 / (RHO * 2.0 * CP)
    worstH = max(abs(f["nodes"]["M"][2] - (300.0 + f["t"] * slope))
                 for f in fr)
    ok("heater: T_k = T_0 + k dt Q/(rho V cp) exactly", worstH <= 1e-9,
       f"worst {worstH:.3e}")
    ok("heater: the line stays at rest",
       all(v == 0.0 for f in fr for v in f["pipes"].values()))

    # ---- 4. refusals ----------------------------------------------------------
    base = CASE.read_text()
    e0 = "energy { heatCapacity 2000; ambientTemperature 300; wallUA 0; }"
    for tag, deck in (
        ("no heatCapacity", base.replace(e0, "energy { ambientTemperature 300; }")),
        ("no ambient", base.replace(e0, "energy { heatCapacity 2000; }")),
        ("cp 0", base.replace("heatCapacity 2000", "heatCapacity 0")),
        ("unknown key", base.replace("wallUA 0;", "wallUA 0; ramp 1;")),
        ("dry node", base.replace(
            "M { volume 1.0; bulkModulus 2.0e8;",
            "M { bulkModulus 2.0e8;")),
    ):
        rc, out = run(deck)
        need = "volume" if tag == "dry node" else "energy"
        ok(f"refusal: energy {tag} is loud",
           rc != 0 and need in out,
           out.splitlines()[-1] if rc else "it ran")

    print(f"checks: {checks - len(failures)}/{checks}")
    if failures:
        print("failed:", ", ".join(failures))
        sys.exit(1)


main()
